#!/usr/bin/env python3
"""
min_tile_cover.py
=================

Problem
-------
The plane is tiled monohedrally by a convex tile (every tile is a congruent
copy of the same shape). Each tile carries a "unit disk": a disk of radius r
(default 1) centred at a fixed reference point of the tile (by default the
tile's centroid).

Given a shape S, we may translate, rotate and reflect S anywhere on the tiled
plane. The goal is to find the minimum number of tiles whose unit disks
together cover S. Every tile that lies completely inside S is always counted
(its disk is part of the cover whether or not it is needed); this can be
switched off with --no-force-inside.

Method
------
1. Move the tiling, not the shape.
   Moving S over a fixed tiling is equivalent to moving the tiling under a
   fixed S. A placement of the tiling is described by
       (theta, flip, translation)
   i.e. a rotation angle, an optional reflection, and a shift.

2. Represent the tiling as a periodic pattern.
   A periodic tiling = a lattice (two basis vectors) + the list of disk
   centres inside one fundamental cell. Because the tiling repeats along the
   lattice, it is enough to search translations inside a single cell.

3. For a fixed placement, solve set cover exactly.
   Choosing the fewest disks that cover S is a set-cover problem, solved as an
   integer linear program (ILP) with HiGHS via scipy. Tiles that lie
   completely inside S are fixed to "chosen". We use "lazy constraints":
     a. Solve the ILP so that a finite set of sample points in S is covered.
     b. Check geometrically (with shapely) whether the union of the chosen
        disks really contains all of S.
     c. If not, add sample points from the uncovered region and solve again.
   So the answer for each placement is a true cover of S (not just of the
   samples) and it is minimal for that placement.

   Optional "no gaps" mode (--no-gaps): the chosen tiles must form solid
   patches. Tiles are neighbours when they share part of an edge (not just a
   corner). Then
     * an unchosen tile that overlaps S must be connected, through unchosen
       neighbours, to a tile outside S (outside its outline or inside one of
       its holes). So no unused tile is enclosed by used tiles, e.g. an unused
       triangle between three used triangles. Tiles at the edge of S usually
       have an outside neighbour, so the rule mainly affects the inside.
     * a chosen tile that lies completely inside S must share an edge with
       another chosen tile (no isolated tiles inside the shape).
   The simple case (an unchosen tile whose neighbours are all chosen) is part
   of the ILP from the start; larger enclosed gaps are cut off lazily, like
   the sample points.

4. Search over placements.
   Grid search over (theta, flip, translation), followed by random sampling
   and local refinement around the best placements found so far. The search
   stops when the time budget runs out or the lower bound is reached.

Guarantees
----------
The set of placements is continuous, so the outer search is heuristic. The
result is therefore a guaranteed UPPER bound (a placement with that many
disks really exists), and in most practical cases it is also the optimum.
If the result equals the area lower bound  ceil(area(S) / (pi * r^2)),
optimality is proven.

Building the tiling automatically from a tile
---------------------------------------------
  * Any triangle or convex quadrilateral -> tiled by 180-degree rotations
    about the midpoints of its edges.
  * A centrally symmetric hexagon        -> lattice tiling (translations only).
  * Any other tile (e.g. pentagons)       -> give the tiling manually:
    lattice + centres (and optionally the tile polygons, for plotting only).

Usage
-----
    python min_tile_cover.py config.json [--time-limit 60] [--plot out.png]

Config file
-----------
JSON, with optional // line comments. Example:

{
  "radius": 1.0,                                  // radius r of each unit disk
  "shape": {"type": "polygon",                    // the shape S to cover
            "points": [[0,0],[3,0],[3,2],[0,2]],
            "holes": []},                         // optional list of holes
  "tile":  {"points": [[1,0],[0.5,0.866],[-0.5,0.866],
                       [-1,0],[-0.5,-0.866],[0.5,-0.866]],
            "reference": "centroid"}              // or an explicit [x, y]
}

A circular shape:   "shape": {"type": "circle", "center": [0,0], "radius": 2.5}
A shape built from parts (applied in order; "sub" cuts a part away):
  "shape": {"type": "parts", "parts": [
              {"op": "add", "rings": [[[0,0],[4,0],[4,4],[0,4]]]},
              {"op": "sub", "rings": [[[1,1],[3,1],[3,3],[1,3]]]}]}
  (each part: first ring = outline, further rings = holes)
  Freehand pencil lines can be added to "parts" shapes:
  "strokes": [{"op": "add", "points": [[x,y], ...]}, ...]
  Every region enclosed by the lines belongs to the shape ("sub" lines cut
  their regions away); a loop inside a loop makes a hole. See pencil_region.

Instead of "tile" you can give the periodic tiling directly:
  "tiling": {"lattice": [[ax,ay],[bx,by]],    // two lattice basis vectors
             "centers": [[x,y], ...],         // disk centres in one cell
             "tiles":   [[[x,y], ...], ...]}  // optional, for plotting only
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix

import shapely
from shapely.geometry import Point, Polygon
from shapely.ops import unary_union


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Number of segments per quarter circle when a circular input shape is
# converted to a polygon.
QUAD_SEGS = 64

# Relative tolerance. The cover is guaranteed for disks of radius r * (1 + EPS).
# Without some tolerance, borderline cases cannot be verified numerically
# (e.g. a regular hexagon whose circumradius is exactly 1).
DEFAULT_EPS = 1e-4


# ---------------------------------------------------------------------------
# Basic geometry
# ---------------------------------------------------------------------------

def disk_resolution(eps: float) -> int:
    """
    Number of vertices n such that a regular n-gon inscribed in a circle of
    radius r*(1+eps) still contains the full disk of radius r.
    (Rounded up to a multiple of 4, at least 64.)
    """
    n = math.ceil(math.pi / math.acos(1.0 / (1.0 + eps)))
    return max(64, 4 * math.ceil(n / 4))


def polygon_area_signed(pts: np.ndarray) -> float:
    """Signed area (shoelace formula). Positive for counter-clockwise order."""
    x, y = pts[:, 0], pts[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def polygon_centroid(pts: np.ndarray) -> np.ndarray:
    """Centroid (centre of mass) of a polygon."""
    c = Polygon(pts).centroid
    return np.array([c.x, c.y])


def is_convex(pts: np.ndarray) -> bool:
    """True if the polygon is convex (collinear vertices are allowed)."""
    n = len(pts)
    sign = 0
    for i in range(n):
        a, b, c = pts[i], pts[(i + 1) % n], pts[(i + 2) % n]
        cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        if abs(cross) < 1e-12:
            continue
        s = 1 if cross > 0 else -1
        if sign == 0:
            sign = s
        elif s != sign:
            return False
    return True


def shape_parts(shape) -> list:
    """The polygons of a Polygon or MultiPolygon."""
    return list(getattr(shape, "geoms", [shape]))


def shape_rings(shape) -> list:
    """All boundary rings (outlines and holes) of a Polygon or MultiPolygon."""
    return [ring for p in shape_parts(shape) for ring in (p.exterior, *p.interiors)]


def polygonal(geom):
    """Only the polygonal part of a geometry, as a Polygon or MultiPolygon (may be empty)."""
    polys = [g for g in getattr(geom, "geoms", [geom])
             if g.geom_type in ("Polygon", "MultiPolygon") and not g.is_empty]
    return unary_union(polys) if polys else Polygon()


def pencil_region(strokes):
    """
    The region enclosed by freehand lines (each a list of [x, y] points).
    The lines are split where they cross or touch, and every closed loop they
    form encloses a face. Faces are filled by nesting depth: a face inside an
    odd number of loops belongs to the region, so a loop drawn inside another
    loop makes a hole. Loose line ends that enclose nothing are ignored.
    """
    lines = [shapely.LineString(np.asarray(p, float)) for p in strokes if len(p) >= 2]
    lines = [ln for ln in lines if ln.length > 0]
    if not lines:
        return Polygon()
    # Round to a fine grid, so that ends meeting up to rounding errors are joined.
    xmin, ymin, xmax, ymax = shapely.total_bounds(lines)
    grid = 1e-7 * max(xmax - xmin, ymax - ymin, 1e-9)
    lines = shapely.set_precision(lines, grid)
    noded = unary_union(lines)                       # split the lines at crossings
    faces = [f for f in shapely.get_parts(shapely.polygonize(shapely.get_parts(noded)))
             if f.area > 1e-12]
    if not faces:
        return Polygon()
    shells = [Polygon(f.exterior) for f in faces]
    for sh in shells:
        shapely.prepare(sh)
    filled = []
    for f in faces:
        p = f.representative_point()
        if sum(sh.contains(p) for sh in shells) % 2 == 1:
            filled.append(f)
    return polygonal(unary_union(filled)) if filled else Polygon()


def drawing_regions(strokes):
    """(added, cut) regions of a list of pencil strokes {"op", "points"}."""
    add = [s.get("points", []) for s in strokes if s.get("op", "add") != "sub"]
    sub = [s.get("points", []) for s in strokes if s.get("op", "add") == "sub"]
    return pencil_region(add), pencil_region(sub)


def shape_from_parts(parts, strokes=None) -> Polygon:
    """
    Build a shape from parts applied in order. Each part is
        {"op": "add" | "sub", "rings": [outline, hole, hole, ...]}
    where each ring is a list of [x, y] points. "add" parts are united with
    the shape so far, "sub" parts are cut away. Self-intersecting outlines
    are repaired: every region the outline encloses belongs to the part.

    Optional pencil strokes {"op": "add" | "sub", "points": [...]}: the
    regions enclosed by the "add" lines come first (so shapes can be added
    to them or cut out of them), and the regions enclosed by the "sub" lines
    are cut away at the end. See pencil_region.
    """
    pen_add, pen_sub = drawing_regions(strokes or [])
    result = pen_add
    for part in parts:
        rings = [np.asarray(r, float) for r in part.get("rings", [])]
        rings = [r for r in rings if len(r) >= 3]
        if not rings:
            continue
        poly = Polygon(rings[0], rings[1:])
        if not poly.is_valid:
            try:
                poly = shapely.make_valid(poly, method="structure")
            except (TypeError, ValueError):        # older GEOS / shapely
                poly = shapely.make_valid(poly)
        poly = polygonal(poly)
        if poly.is_empty:
            continue
        if part.get("op", "add") == "sub":
            result = result.difference(poly)
        else:
            result = result.union(poly)
    if not pen_sub.is_empty:
        result = result.difference(pen_sub)
    result = polygonal(result)
    if result.is_empty or result.area <= 1e-12:
        raise ValueError("The shape is empty (nothing left to cover).")
    return result


def disk_polygon(center, r: float, n: int = 256) -> Polygon:
    """Regular n-gon with circumradius r around `center` (approximates a disk)."""
    ang = np.linspace(0, 2 * math.pi, n, endpoint=False)
    return Polygon(np.c_[center[0] + r * np.cos(ang), center[1] + r * np.sin(ang)])


def transform_matrix(theta: float, flip: bool) -> np.ndarray:
    """
    2x2 matrix of the transformation: first reflect across the x-axis
    (only if `flip`), then rotate counter-clockwise by `theta` radians.
    """
    c, s = math.cos(theta), math.sin(theta)
    rotation = np.array([[c, -s], [s, c]])
    reflection = np.array([[1.0, 0.0], [0.0, -1.0]]) if flip else np.eye(2)
    return rotation @ reflection


# ---------------------------------------------------------------------------
# Periodic tiling
# ---------------------------------------------------------------------------

@dataclass
class PeriodicTiling:
    """
    A periodic tiling of the plane.

    Every disk centre in the plane has the form
        centers[j] + n * lattice[0] + m * lattice[1]
    for integers n, m and an index j into `centers`. The triple (n, m, j)
    identifies a single tile.
    """
    lattice: np.ndarray          # 2x2 array, each row is one lattice basis vector
    centers: np.ndarray          # k x 2 array, disk centres in the fundamental cell
    tiles: list | None = None    # optional: one polygon per centre, for plotting

    def __post_init__(self):
        self.lattice = np.asarray(self.lattice, float)
        self.centers = np.atleast_2d(np.asarray(self.centers, float))
        if abs(np.linalg.det(self.lattice)) < 1e-12:
            raise ValueError("The lattice vectors are linearly dependent")
        # If p = B @ (n, m) with B = lattice.T, then (n, m) = B^-1 @ p.
        self._B_inv = np.linalg.inv(self.lattice.T)
        # Tile polygons as one k x v x 2 array (when every tile has the same
        # number of vertices), for fast vectorized placement.
        self._tile_arr = None
        if self.tiles and len(self.tiles) == len(self.centers):
            arrs = [np.asarray(p, float) for p in self.tiles]
            if len({len(a) for a in arrs}) == 1:
                self._tile_arr = np.stack(arrs)

    def lattice_range(self, pts_tiling_coords: np.ndarray):
        """
        Range of lattice coefficients (n, m) that is large enough to reach
        every given point (points are in the tiling's own coordinates).
        Returns (lo, hi), each an integer pair, with a margin of 1 on each side.
        """
        lo = np.array([np.inf, np.inf])
        hi = -lo
        for c in self.centers:
            coef = (pts_tiling_coords - c) @ self._B_inv.T
            lo = np.minimum(lo, coef.min(axis=0))
            hi = np.maximum(hi, coef.max(axis=0))
        return np.floor(lo).astype(int) - 1, np.ceil(hi).astype(int) + 1

    def placed_items(self, theta, flip, t, bbox):
        """
        Place the tiling (reflect if `flip`, rotate by `theta`, translate by `t`)
        and return all disk centres that fall inside
        bbox = (xmin, ymin, xmax, ymax), given in the shape's coordinates.

        Returns:
            centers  - N x 2 array of placed disk centres
            indices  - N x 3 integer array of (n, m, j) for each centre,
                       used later to recover the corresponding tile
        """
        M = transform_matrix(theta, flip)
        t = np.asarray(t, float)
        xmin, ymin, xmax, ymax = bbox

        # Map the bbox corners back into the tiling's coordinates to find
        # which lattice cells can possibly land inside the bbox.
        corners = np.array([[xmin, ymin], [xmax, ymin], [xmax, ymax], [xmin, ymax]])
        back = (corners - t) @ M          # M is orthogonal, so M^-1 = M^T
        (n0, m0), (n1, m1) = self.lattice_range(back)

        # Enumerate every (n, m) cell in that range and every centre j in it.
        ns, ms = np.meshgrid(np.arange(n0, n1 + 1), np.arange(m0, m1 + 1), indexing="ij")
        nm = np.c_[ns.ravel(), ms.ravel()]
        shifts = nm @ self.lattice                       # L x 2
        k = len(self.centers)
        pts = (self.centers[None, :, :] + shifts[:, None, :]).reshape(-1, 2)
        idx = np.c_[np.repeat(nm, k, axis=0), np.tile(np.arange(k), len(nm))]

        # Apply the placement and keep only centres inside the bbox.
        placed = pts @ M.T + t
        inside = ((placed[:, 0] >= xmin) & (placed[:, 0] <= xmax) &
                  (placed[:, 1] >= ymin) & (placed[:, 1] <= ymax))
        return placed[inside], idx[inside]

    def placed_tile(self, theta, flip, t, n, m, j):
        """Polygon of tile (n, m, j) after placement, or None if no tile polygons are known."""
        if not self.tiles:
            return None
        M = transform_matrix(theta, flip)
        poly = np.asarray(self.tiles[j]) + n * self.lattice[0] + m * self.lattice[1]
        return poly @ M.T + np.asarray(t)

    def placed_tile_array(self, theta, flip, t, idx):
        """
        Placed polygons of the tiles idx (N x 3 array of (n, m, j)) as an
        N x v x 2 array, or None if the tile polygons are not known.
        """
        if self._tile_arr is None:
            return None
        idx = np.asarray(idx, int).reshape(-1, 3)
        M = transform_matrix(theta, flip)
        shift = idx[:, 0:1] * self.lattice[0] + idx[:, 1:2] * self.lattice[1]   # N x 2
        polys = self._tile_arr[idx[:, 2]] + shift[:, None, :]
        return polys @ M.T + np.asarray(t, float)


def tiling_from_tile(points, reference="centroid") -> PeriodicTiling:
    """
    Build a periodic tiling automatically from a single convex tile.

    Supported tiles:
      * triangle or convex quadrilateral (any shape)
      * centrally symmetric hexagon

    `reference` is the point of the tile where its disk is centred:
    either "centroid" or explicit coordinates [x, y].
    """
    P = np.asarray(points, float)
    if polygon_area_signed(P) < 0:
        P = P[::-1]                       # make vertex order counter-clockwise
    if not is_convex(P):
        raise ValueError("The tile is not convex")
    n = len(P)
    if isinstance(reference, str) and reference == "centroid":
        g = polygon_centroid(P)
    else:
        g = np.asarray(reference, float)

    if n in (3, 4):
        # Tile by 180-degree rotations about the edge midpoints. Composing two
        # half-turns about points p and q gives a translation by 2(p - q), so
        # the lattice is spanned by A-C and B-D (quadrilateral) or by A-C and
        # B-A (triangle). Each cell holds two tiles: the original and its
        # half-turn about the midpoint of edge AB.
        A, B, C = P[0], P[1], P[2]
        if n == 4:
            D = P[3]
            lattice = [A - C, B - D]
        else:
            lattice = [A - C, B - A]
        centers = [g, A + B - g]
        tiles = [P, A + B - P]
        return PeriodicTiling(np.array(lattice), np.array(centers), tiles)

    if n == 6:
        # A hexagon with opposite vertices symmetric about its centre tiles the
        # plane by translations alone; one tile per cell.
        c = P.mean(axis=0)
        if np.allclose(P[3:], 2 * c - P[:3], atol=1e-9 * (1 + np.abs(P).max())):
            lattice = [P[0] + P[1] - 2 * c, P[1] + P[2] - 2 * c]
            return PeriodicTiling(np.array(lattice), np.array([g]), [P])

    raise ValueError(
        "Cannot build a tiling automatically for this tile (supported: triangle, "
        "convex quadrilateral, centrally symmetric hexagon). Give the tiling "
        "manually in the 'tiling' field (lattice + centers)."
    )


# ---------------------------------------------------------------------------
# Minimum cover for a fixed placement
# ---------------------------------------------------------------------------

@dataclass
class CoverResult:
    """Result of covering the shape for one placement of the tiling."""
    count: float                         # number of disks used; math.inf if no cover exists
    centers: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))       # chosen disk centres
    indices: np.ndarray = field(default_factory=lambda: np.zeros((0, 3), int))  # their (n, m, j)
    inside: np.ndarray = field(default_factory=lambda: np.zeros(0, bool))       # chosen tile lies inside S
    exact: bool = True                   # False: count is only a lower bound (see CoverSolver.solve)

    @property
    def n_inside(self) -> int:
        """How many of the chosen tiles lie completely inside the shape."""
        return int(np.count_nonzero(self.inside))


class CoverSolver:
    """
    Finds the minimum number of disks that cover `shape` for a given placement
    of the tiling, using an ILP with lazily added sample points.
    """

    def __init__(self, shape, r=1.0, h=None, max_pool=20000, eps=DEFAULT_EPS,
                 force_inside=True, no_gaps=False):
        """
        shape        - shapely Polygon or MultiPolygon to cover
        r            - disk radius
        h            - spacing of the initial sample grid (default 0.3 * r)
        max_pool     - maximum number of sample points kept between placements
        eps          - relative tolerance (see DEFAULT_EPS)
        force_inside - always count every tile that lies completely inside the
                       shape (needs the tiling's tile polygons)
        no_gaps      - the chosen tiles must form solid patches (see the module
                       docstring; needs the tiling's tile polygons)
        """
        self.shape = shape
        self.r = r
        self.force_inside = force_inside
        self.no_gaps = no_gaps
        shapely.prepare(shape)
        # A tile "lies inside" S if it is covered by S grown by a tiny margin,
        # so tiles whose edges run exactly along the boundary of S still count.
        self._inside_region = shape.buffer(1e-7 * r, join_style="mitre")
        shapely.prepare(self._inside_region)
        # Polygon used for verification: it contains the true disk of radius r.
        self.r_ver = r * (1 + eps)
        self.n_ver = disk_resolution(eps)
        self.area_tol = 1e-9 * max(shape.area, 1e-12)
        self.max_pool = max_pool
        # Only disks whose centre is within r of the shape can matter.
        xmin, ymin, xmax, ymax = shape.bounds
        self.bbox = (xmin - r, ymin - r, xmax + r, ymax + r)
        self.samples = self._initial_samples(h or 0.3 * r)
        # Area lower bound: each disk covers at most pi * r^2.
        self.lower_bound = max(1, math.ceil(shape.area / (math.pi * r * r) - 1e-9))

    def _initial_samples(self, h):
        """Initial sample points: a grid of spacing h inside S plus points along its boundary."""
        xmin, ymin, xmax, ymax = self.shape.bounds
        xs = np.arange(xmin + h / 2, xmax, h)
        ys = np.arange(ymin + h / 2, ymax, h)
        X, Y = np.meshgrid(xs, ys)
        grid = np.c_[X.ravel(), Y.ravel()]
        if len(grid):
            grid = grid[shapely.contains_xy(self.shape, grid[:, 0], grid[:, 1])]
        boundary = []
        for ring in shape_rings(self.shape):
            for d in np.arange(0, ring.length, h / 2):
                p = ring.interpolate(d)
                boundary.append((p.x, p.y))
        return np.vstack([grid, np.array(boundary)]) if boundary else grid

    def candidates(self, tiling, theta, flip, t):
        """Disk centres of the placed tiling that are within distance r of the shape."""
        pts, idx = tiling.placed_items(theta, flip, t, self.bbox)
        if len(pts) == 0:
            return pts, idx
        d = shapely.distance(self.shape, shapely.points(pts))
        keep = d < self.r
        return pts[keep], idx[keep]

    def inside_mask(self, tiling, theta, flip, t, cand, idx):
        """Boolean mask: which candidate tiles lie completely inside the shape."""
        mask = np.zeros(len(cand), bool)
        if not self.force_inside or len(cand) == 0:
            return mask
        # A tile inside S has its centroid inside S: test those tiles only.
        maybe = np.flatnonzero(shapely.contains_xy(self._inside_region, cand[:, 0], cand[:, 1]))
        if len(maybe) == 0:
            return mask
        arr = tiling.placed_tile_array(theta, flip, t, idx[maybe])
        if arr is None:
            return mask                          # tile polygons unknown
        mask[maybe] = shapely.covers(self._inside_region, shapely.polygons(arr))
        return mask

    def gap_model(self, tiling, theta, flip, t, cand, idx):
        """
        Neighbour structure of the candidate tiles for the no-gaps rules:
          nbrs    - list of neighbour index arrays (tiles sharing part of an edge)
          border  - tile touches a tile that is not a candidate (those are
                    far from S, never chosen, and count as "outside")
          in_s    - tile overlaps the interior of S
          inner   - tile lies completely inside S
        """
        arr = tiling.placed_tile_array(theta, flip, t, idx)
        if arr is None:
            raise ValueError("The no-gaps mode needs the tile polygons of the tiling.")
        polys = shapely.polygons(arr)
        m = len(cand)
        tol = 1e-6 * self.r
        bnd = shapely.boundary(polys)
        fat = shapely.buffer(polys, tol, quad_segs=1)
        # Tiles lie inside their disks, so touching tiles have centres <= 2r apart.
        d2 = ((cand[:, None, :] - cand[None, :, :]) ** 2).sum(2)
        ii, jj = np.nonzero(np.triu(d2 <= (2 * self.r) ** 2 * (1 + 1e-9), 1))
        shared = shapely.length(shapely.intersection(bnd[jj], fat[ii]))
        keep = shared > 20 * tol                         # more than a corner
        ii, jj, shared = ii[keep], jj[keep], shared[keep]
        nbrs = [[] for _ in range(m)]
        total = np.zeros(m)
        for a, b, L in zip(ii.tolist(), jj.tolist(), shared.tolist()):
            nbrs[a].append(b)
            nbrs[b].append(a)
            total[a] += L
            total[b] += L
        border = shapely.length(bnd) - total > 1e-4 * self.r
        area = shapely.area(polys)
        in_s = shapely.area(shapely.intersection(polys, self.shape)) > 1e-7 * area
        inner = shapely.covers(self._inside_region, polys)
        return {"nbrs": [np.array(n, int) for n in nbrs], "border": border,
                "in_s": in_s, "inner": inner}

    @staticmethod
    def gap_rows(model):
        """The no-gaps rules that are part of the ILP from the start, as rows
        (coefficients, right-hand side) of  row @ x >= rhs."""
        rows = []
        for i, nb in enumerate(model["nbrs"]):
            if len(nb) == 0:
                continue
            # an unchosen tile in S may not have all its neighbours chosen:
            #   x_i + sum(1 - x_n) >= 1
            if model["in_s"][i] and not model["border"][i]:
                rows.append(({i: 1.0, **{int(n): -1.0 for n in nb}}, 1.0 - len(nb)))
            # a chosen tile inside S needs a chosen neighbour:  sum(x_n) - x_i >= 0
            if model["inner"][i]:
                rows.append(({i: -1.0, **{int(n): 1.0 for n in nb}}, 0.0))
        return rows

    @staticmethod
    def gap_violations(model, chosen_mask):
        """
        Check a solution against the no-gaps rules. Returns a list of cuts
        (coefficients, rhs), one per violation; empty if the solution is valid.
          * enclosed gap: a group K of unchosen tiles in S with no unchosen path
            to an outside tile. Cut: some tile of K is chosen or some tile
            around K is not:  sum_K x + sum_around (1 - x) >= 1
          * a chosen tile inside S without a chosen neighbour (cannot happen
            with the rows above; checked anyway).
        """
        nbrs, border, in_s = model["nbrs"], model["border"], model["in_s"]
        x = chosen_mask
        m = len(x)
        # Unchosen tiles reachable from outside, through unchosen tiles.
        seen = (~x) & (border | ~in_s)
        stack = list(np.flatnonzero(seen))
        while stack:
            i = stack.pop()
            for n in nbrs[i]:
                if not x[n] and not seen[n]:
                    seen[n] = True
                    stack.append(n)
        cuts = []
        left = (~x) & ~seen
        for s0 in np.flatnonzero(left):
            if not left[s0]:
                continue
            comp, around, stack = [s0], set(), [s0]
            left[s0] = False
            while stack:
                i = stack.pop()
                for n in nbrs[i]:
                    if x[n]:
                        around.add(int(n))
                    elif left[n]:
                        left[n] = False
                        comp.append(n)
                        stack.append(n)
            coef = {int(i): 1.0 for i in comp}
            coef.update({n: -1.0 for n in around})
            cuts.append((coef, 1.0 - len(around)))
        for i in range(m):
            if x[i] and model["inner"][i] and len(nbrs[i]) and not x[nbrs[i]].any():
                cuts.append(({i: -1.0, **{int(n): 1.0 for n in nbrs[i]}}, 0.0))
        return cuts

    def solve(self, tiling, theta, flip, t, max_rounds=50, cutoff=math.inf) -> CoverResult:
        """
        Minimum cover for a single placement (theta, flip, t).

        Each round: solve the set-cover ILP on the current sample points, then
        check the real geometry. If part of S is still uncovered, add points
        from that part and repeat. Tiles lying inside S are always chosen.

        cutoff: the caller only cares about covers with fewer than `cutoff`
        disks. The ILP on the samples gives a lower bound for this placement
        (covering all of S needs at least as many disks as covering the
        samples), so as soon as that bound reaches the cutoff the work stops
        and a result with exact=False and count = that lower bound is returned.
        """
        cand, idx = self.candidates(tiling, theta, flip, t)
        if len(cand) == 0:
            return CoverResult(math.inf)
        forced = self.inside_mask(tiling, theta, flip, t, cand, idx)
        if forced.sum() >= cutoff:
            return CoverResult(int(forced.sum()), exact=False)
        r2 = (self.r ** 2) * (1 + 1e-9)
        pts = self.samples
        m = len(cand)
        model, extra = None, []
        if self.no_gaps:
            model = self.gap_model(tiling, theta, flip, t, cand, idx)
            extra = self.gap_rows(model)
            max_rounds *= 2
        for _ in range(max_rounds):
            # A[i, j] = True if sample point i lies in candidate disk j.
            d2 = ((pts[:, None, :] - cand[None, :, :]) ** 2).sum(axis=2)
            A = d2 <= r2
            if not A.any(axis=1).all():
                return CoverResult(math.inf)     # some point is not in any disk

            # Points already covered by a forced disk need no constraint.
            if forced.any():
                A = A[~A[:, forced].any(axis=1)]
            if len(A) == 0 and not extra:
                x = forced.astype(float)
            else:
                x = self._set_cover(A, forced, cutoff, extra)
                if isinstance(x, CoverResult):
                    return x                     # infeasible, or pruned by the cutoff
            mask = (x > 0.5) | forced
            chosen = np.flatnonzero(mask)
            if len(chosen) >= cutoff:
                return CoverResult(len(chosen), exact=False)

            # No-gaps rules: cut off enclosed gaps and solve again.
            if model is not None:
                cuts = self.gap_violations(model, mask)
                if cuts:
                    extra = extra + cuts
                    continue

            # Geometric check: does the union of chosen disks contain all of S?
            union = unary_union([disk_polygon(c, self.r_ver, self.n_ver) for c in cand[chosen]])
            missing = self.shape.difference(union)
            if missing.area <= self.area_tol:
                return CoverResult(len(chosen), cand[chosen], idx[chosen], forced[chosen])

            # Not fully covered: add points from the uncovered region and retry.
            new_pts = self._points_in(missing)
            pts = np.vstack([pts, new_pts])
            # Keep these "hard" points for later placements too; this speeds
            # up the search a lot.
            if len(self.samples) < self.max_pool:
                self.samples = np.vstack([self.samples, new_pts])
        return CoverResult(math.inf)

    @staticmethod
    def _set_cover(A, forced, cutoff, extra=()):
        """
        Solve  minimise sum(x_j)  subject to  A @ x >= 1,  x_j in {0, 1},
        x_j = 1 for every forced tile, and the extra rows (coefficients, rhs)
        meaning  row @ x >= rhs  (the no-gaps rules). Returns x, or a
        CoverResult when there is no solution or the lower bound already
        reaches `cutoff`.

        The LP relaxation is solved first (about 3x faster than the ILP).
        ceil(LP optimum) is a lower bound for the ILP, so it can prune the
        placement; and when the LP solution is already integral it is the ILP
        optimum. Only otherwise is the ILP solved.
        """
        m = len(forced)
        Asp = csr_matrix(A.astype(float).reshape(-1, m))
        rhs = np.ones(Asp.shape[0])
        if extra:
            data, rows, cols = [], [], []
            for k, (coef, _) in enumerate(extra):
                for j, v in coef.items():
                    rows.append(k)
                    cols.append(j)
                    data.append(v)
            from scipy.sparse import vstack
            Asp = vstack([Asp, csr_matrix((data, (rows, cols)), shape=(len(extra), m))]).tocsr()
            rhs = np.r_[rhs, [b for _, b in extra]]
        lo = forced.astype(float)
        lp = linprog(np.ones(m), A_ub=-Asp, b_ub=-rhs,
                     bounds=np.c_[lo, np.ones(m)], method="highs")
        if lp.status == 2:                       # infeasible
            return CoverResult(math.inf)
        if lp.status == 0:
            bound = math.ceil(lp.fun - 1e-6)
            if bound >= cutoff:
                return CoverResult(bound, exact=False)
            if np.all(np.abs(lp.x - np.round(lp.x)) < 1e-7):
                return np.round(lp.x)
        res = milp(c=np.ones(m), constraints=LinearConstraint(Asp, lb=rhs, ub=np.inf),
                   integrality=np.ones(m), bounds=Bounds(lo, np.ones(m)))
        if res.status != 0 or res.x is None:
            return CoverResult(math.inf)
        return res.x

    @staticmethod
    def _points_in(geom):
        """A few points guaranteed to lie inside each part of `geom`."""
        parts = getattr(geom, "geoms", [geom])
        out = []
        for g in parts:
            if g.area <= 0:
                continue
            p = g.representative_point()
            out.append((p.x, p.y))
            c = g.centroid
            if g.contains(c):
                out.append((c.x, c.y))
        if not out:
            p = geom.representative_point()
            out.append((p.x, p.y))
        return np.array(out)


# ---------------------------------------------------------------------------
# Search over placements
# ---------------------------------------------------------------------------

@dataclass
class Placement:
    """One placement of the tiling relative to the shape."""
    theta: float       # rotation angle in radians
    flip: bool         # True = reflect across the x-axis before rotating
    u: float           # translation in lattice coordinates, in [0, 1)
    v: float           # (i.e. a point inside the fundamental cell)

    def translation(self, tiling):
        """Translation vector in the shape's coordinates."""
        M = transform_matrix(self.theta, self.flip)
        return M @ (self.u * tiling.lattice[0] + self.v * tiling.lattice[1])


@dataclass
class SearchState:
    """
    Progress of a placement search, so that it can be continued later with
    more time (search(..., state=...)) instead of starting over.
    """
    seed: int = 0
    rng: object = None
    grid: list | None = None           # phase-1 placements not evaluated yet
    top: list = field(default_factory=list)    # evaluated (count, placement), best first
    best: tuple = (math.inf, None, None)       # (count, placement, CoverResult)
    evals: int = 0

    def promise(self) -> tuple:
        """Sort key, smaller = more promising: best count, then the mean of the 5 best counts."""
        counts = sorted(c for c, _ in self.top)[:5]
        mean = sum(counts) / len(counts) if counts and not math.isinf(counts[-1]) else math.inf
        return (self.best[0], mean)


def search(shape, tiling, r=1.0, time_limit=60.0, n_theta=24, n_trans=5,
           allow_flip=True, theta_range=(0.0, 2 * math.pi), seed=0, verbose=True,
           eps=DEFAULT_EPS, solver=None, should_stop=None, target=None, state=None,
           force_inside=True, no_gaps=False):
    """
    Search over placements for the one needing the fewest disks.

    Phase 1: grid search over n_theta angles x flips x (n_trans x n_trans) shifts.
    Phase 2: until time runs out, alternate between random placements (1 in 4)
             and small perturbations of the best placements found so far.

    Optional arguments used when many tilings are compared on the same shape:
      solver       - an existing CoverSolver for this shape and radius (it keeps
                     the sample points it has learned, which speeds things up)
      should_stop  - function returning True to abort early (e.g. a Stop button)
      target       - stop as soon as a cover with this many disks (or fewer) is found
      state        - a SearchState from an earlier call: continue that search
                     (its seed is used instead of `seed`)

    Returns (count, placement, cover_result, solver).
    """
    st = state if state is not None else SearchState(seed)
    if st.rng is None:
        st.rng = np.random.default_rng(st.seed)
    rng = st.rng
    if solver is None:
        solver = CoverSolver(shape, r, eps=eps, force_inside=force_inside, no_gaps=no_gaps)
    goal = solver.lower_bound if target is None else max(target, solver.lower_bound)
    t_end = time.time() + time_limit
    flips = [False, True] if allow_flip else [False]
    top = st.top

    def evaluate(p: Placement):
        # Only placements that beat the best so far matter (cutoff).
        res = solver.solve(tiling, p.theta, p.flip, p.translation(tiling), cutoff=st.best[0])
        st.evals += 1
        top.append((res.count, p))
        if res.exact and res.count < st.best[0]:
            st.best = (res.count, p, res)
            if verbose:
                print(f"  [{st.evals:5d}] new best: {res.count} disks  "
                      f"(theta={math.degrees(p.theta):.2f} deg, flip={p.flip}, "
                      f"u={p.u:.3f}, v={p.v:.3f})", flush=True)
        return res.count

    def done():
        return (time.time() > t_end or st.best[0] <= goal
                or (should_stop is not None and should_stop()))

    if verbose:
        print(f"Shape area: {shape.area:.4f}   lower bound: {solver.lower_bound}")

    # Phase 1: grid search (in random order, so an early stop still samples evenly).
    th0, th1 = theta_range
    if st.grid is None:
        thetas = np.linspace(th0, th1, n_theta, endpoint=False)
        st.grid = [(float(th), fl, (i + 0.5) / n_trans, (j + 0.5) / n_trans)
                   for th in thetas for fl in flips
                   for i in range(n_trans) for j in range(n_trans)]
        rng.shuffle(st.grid)
        if verbose:
            print(f"Phase 1: grid search ({len(st.grid)} placements)")
    while st.grid and not done():
        th, fl, u, v = st.grid.pop()
        evaluate(Placement(float(th), bool(fl), float(u), float(v)))

    # Phase 2: random search + local refinement around the best placements.
    if verbose and not done():
        print("Phase 2: random search + local refinement")
    step_th = (th1 - th0) / n_theta
    step_uv = 1.0 / n_trans
    while not done():
        if st.evals % 4 == 0 or not top:
            # Fully random placement.
            p = Placement(float(rng.uniform(th0, th1)), bool(rng.choice(flips)),
                          float(rng.random()), float(rng.random()))
        else:
            # Perturb one of the 10 best placements with a random step size.
            top.sort(key=lambda x: x[0])
            del top[200:]
            base = top[int(rng.integers(0, min(10, len(top))))][1]
            scale = 0.5 ** rng.integers(0, 5)
            p = Placement(
                float(np.clip(base.theta + rng.normal(0, step_th * scale), th0, th1)),
                base.flip,
                float((base.u + rng.normal(0, step_uv * scale)) % 1.0),
                float((base.v + rng.normal(0, step_uv * scale)) % 1.0),
            )
        evaluate(p)

    count, placement, res = st.best
    if verbose:
        why = ("reached the lower bound - proven optimal" if count <= solver.lower_bound
               else "time limit reached")
        print(f"Finished after {st.evals} placements ({why}).")
    return count, placement, res, solver


# ---------------------------------------------------------------------------
# Input / output
# ---------------------------------------------------------------------------

def strip_json_comments(text: str) -> str:
    """Remove // line comments from JSON text (ignoring // inside strings)."""
    out = []
    in_string = False
    i = 0
    while i < len(text):
        ch = text[i]
        if in_string:
            out.append(ch)
            if ch == "\\" and i + 1 < len(text):
                out.append(text[i + 1])
                i += 1
            elif ch == '"':
                in_string = False
        elif ch == '"':
            in_string = True
            out.append(ch)
        elif text.startswith("//", i):
            while i < len(text) and text[i] != "\n":
                i += 1
            continue
        else:
            out.append(ch)
        i += 1
    return "".join(out)


def load_config(path: str) -> dict:
    """Read a JSON config file; // line comments are allowed."""
    with open(path, encoding="utf-8") as f:
        return json.loads(strip_json_comments(f.read()))


def shape_from_config(cfg) -> Polygon:
    """Build the shape S from the "shape" section of the config."""
    typ = cfg.get("type", "polygon")
    if typ == "parts":
        return shape_from_parts(cfg.get("parts", []), cfg.get("strokes"))
    if typ == "polygon":
        poly = Polygon(cfg["points"], cfg.get("holes", []))
    elif typ == "circle":
        cx, cy = cfg["center"]
        poly = Point(cx, cy).buffer(cfg["radius"], quad_segs=QUAD_SEGS)
    else:
        raise ValueError(f"Unknown shape type: {typ}")
    if not poly.is_valid or poly.area <= 0:
        raise ValueError("The shape is not a valid polygon")
    return poly


def tiling_from_config(cfg) -> PeriodicTiling:
    """Build the tiling from either the "tiling" or the "tile" section of the config."""
    if "tiling" in cfg:
        tc = cfg["tiling"]
        return PeriodicTiling(np.array(tc["lattice"]), np.array(tc["centers"]),
                              tc.get("tiles"))
    if "tile" in cfg:
        return tiling_from_tile(cfg["tile"]["points"], cfg["tile"].get("reference", "centroid"))
    raise ValueError("The config must contain either 'tile' or 'tiling'")


def plot_result(path, shape, tiling, placement, res, r):
    """Save a PNG showing the shape, the placed tiling and the chosen disks."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Polygon as MplPolygon

    fig, ax = plt.subplots(figsize=(8, 8))
    t = placement.translation(tiling)
    xmin, ymin, xmax, ymax = shape.bounds
    pad = 2 * r
    bbox = (xmin - pad, ymin - pad, xmax + pad, ymax + pad)

    # Tiles (chosen tiles are filled; tiles inside the shape in a darker colour).
    if tiling.tiles:
        wide_bbox = (bbox[0] - 3 * r, bbox[1] - 3 * r, bbox[2] + 3 * r, bbox[3] + 3 * r)
        _, idx = tiling.placed_items(placement.theta, placement.flip, t, wide_bbox)
        chosen = {tuple(x): bool(ins) for x, ins in zip(res.indices.tolist(), res.inside.tolist())}
        for n, m, j in idx:
            poly = tiling.placed_tile(placement.theta, placement.flip, t, n, m, j)
            sel = (n, m, j) in chosen
            color = "#e8913a" if chosen.get((n, m, j)) else "#f2c14e"
            ax.add_patch(MplPolygon(poly, closed=True, fill=sel, alpha=0.35 if sel else 1,
                                    facecolor=color, edgecolor="#999", lw=0.6))

    # All disk centres (grey dots).
    pts, _ = tiling.placed_items(placement.theta, placement.flip, t, bbox)
    ax.plot(pts[:, 0], pts[:, 1], ".", color="#bbb", ms=3)

    draw_shape(ax, shape)

    # Chosen disks (red).
    for c in res.centers:
        ax.add_patch(Circle(c, r, fill=False, edgecolor="#d1495b", lw=1.4, zorder=4))
        ax.plot(*c, "o", color="#d1495b", ms=3, zorder=5)

    ax.set_xlim(bbox[0], bbox[2])
    ax.set_ylim(bbox[1], bbox[3])
    ax.set_aspect("equal")
    ax.set_title(f"{res.count} tiles ({res.n_inside} inside the shape)  |  "
                 f"rotation={math.degrees(placement.theta):.2f}°, reflected={placement.flip}")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def draw_shape(ax, shape):
    """Draw the shape S (blue, holes left empty) on a matplotlib axis."""
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path
    verts, codes = [], []
    for ring in shape_rings(shape):
        xy = np.asarray(ring.coords)
        verts += xy.tolist()
        codes += [Path.MOVETO] + [Path.LINETO] * (len(xy) - 2) + [Path.CLOSEPOLY]
    if verts:
        path = Path(verts, codes)
        ax.add_patch(PathPatch(path, facecolor="#3d7dd8", alpha=0.35, lw=0, zorder=3))
        ax.add_patch(PathPatch(path, fill=False, edgecolor="#1d4f9c", lw=1.5, zorder=3))


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Minimum number of tiles whose unit disks cover a given shape")
    ap.add_argument("config", help="JSON config file with 'shape' and 'tile' or 'tiling'")
    ap.add_argument("--time-limit", type=float, default=60.0,
                    help="time budget in seconds (default 60)")
    ap.add_argument("--n-theta", type=int, default=24,
                    help="number of rotation angles in the grid search (default 24)")
    ap.add_argument("--n-trans", type=int, default=5,
                    help="translation grid resolution inside the cell, n x n (default 5)")
    ap.add_argument("--no-flip", action="store_true", help="do not try reflections")
    ap.add_argument("--theta-max", type=float, default=360.0,
                    help="maximum rotation angle in degrees (e.g. 60 for a regular hexagon)")
    ap.add_argument("--eps", type=float, default=DEFAULT_EPS,
                    help="relative tolerance: cover is guaranteed for disks of radius r(1+eps)")
    ap.add_argument("--seed", type=int, default=0, help="random seed")
    ap.add_argument("--no-force-inside", action="store_true",
                    help="do not automatically count the tiles that lie inside the shape")
    ap.add_argument("--no-gaps", action="store_true",
                    help="the chosen tiles must form solid patches (no unused tile enclosed "
                         "by used tiles, no isolated used tile inside the shape)")
    ap.add_argument("--plot", help="save a picture of the solution (PNG)")
    ap.add_argument("--json-out", help="save the solution as JSON")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    r = float(cfg.get("radius", 1.0))
    shape = shape_from_config(cfg["shape"])
    tiling = tiling_from_config(cfg)

    count, placement, res, solver = search(
        shape, tiling, r=r, time_limit=args.time_limit, n_theta=args.n_theta,
        n_trans=args.n_trans, allow_flip=not args.no_flip,
        theta_range=(0.0, math.radians(args.theta_max)), seed=args.seed, eps=args.eps,
        force_inside=not args.no_force_inside, no_gaps=args.no_gaps)

    if placement is None or math.isinf(count):
        print("\nNo cover found: the tiles' unit disks may not cover the plane "
              "(the tile is too large relative to the radius).")
        return 1

    t = placement.translation(tiling)
    print("\n=== Result ===")
    print(f"Minimum number of tiles found: {count}  ({res.n_inside} of them inside the shape)")
    print(f"Lower bound (area): {solver.lower_bound}")
    print(f"Tiling placement relative to the shape: rotation {math.degrees(placement.theta):.4f} deg, "
          f"reflected={placement.flip}, translation=({t[0]:.4f}, {t[1]:.4f})")
    print("Chosen disk centres (in shape coordinates):")
    for c in res.centers:
        print(f"  ({c[0]:.4f}, {c[1]:.4f})")

    if args.plot:
        plot_result(args.plot, shape, tiling, placement, res, r)
        print(f"Plot saved to {args.plot}")
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as f:
            json.dump({
                "count": int(count),
                "tiles_inside_shape": res.n_inside,
                "no_gaps": bool(args.no_gaps),
                "lower_bound": solver.lower_bound,
                "rotation_deg": math.degrees(placement.theta),
                "reflected": placement.flip,
                "translation": t.tolist(),
                "centers": res.centers.tolist(),
                "tile_indices_n_m_j": res.indices.tolist(),
            }, f, ensure_ascii=False, indent=2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
