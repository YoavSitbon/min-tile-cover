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
together cover S.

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
   integer linear program (ILP) with HiGHS via scipy. We use "lazy
   constraints":
     a. Solve the ILP so that a finite set of sample points in S is covered.
     b. Check geometrically (with shapely) whether the union of the chosen
        disks really contains all of S.
     c. If not, add sample points from the uncovered region and solve again.
   So the answer for each placement is a true cover of S (not just of the
   samples) and it is minimal for that placement.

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
from scipy.optimize import Bounds, LinearConstraint, milp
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


class CoverSolver:
    """
    Finds the minimum number of disks that cover `shape` for a given placement
    of the tiling, using an ILP with lazily added sample points.
    """

    def __init__(self, shape, r=1.0, h=None, max_pool=20000, eps=DEFAULT_EPS):
        """
        shape     - shapely Polygon to cover
        r         - disk radius
        h         - spacing of the initial sample grid (default 0.3 * r)
        max_pool  - maximum number of sample points kept between placements
        eps       - relative tolerance (see DEFAULT_EPS)
        """
        self.shape = shape
        self.r = r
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
        for ring in [self.shape.exterior, *self.shape.interiors]:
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

    def solve(self, tiling, theta, flip, t, max_rounds=50) -> CoverResult:
        """
        Minimum cover for a single placement (theta, flip, t).

        Each round: solve the set-cover ILP on the current sample points, then
        check the real geometry. If part of S is still uncovered, add points
        from that part and repeat.
        """
        cand, idx = self.candidates(tiling, theta, flip, t)
        if len(cand) == 0:
            return CoverResult(math.inf)
        r2 = (self.r ** 2) * (1 + 1e-9)
        pts = self.samples
        for _ in range(max_rounds):
            # A[i, j] = True if sample point i lies in candidate disk j.
            d2 = ((pts[:, None, :] - cand[None, :, :]) ** 2).sum(axis=2)
            A = d2 <= r2
            if not A.any(axis=1).all():
                return CoverResult(math.inf)     # some point is not in any disk

            # ILP: minimise sum(x_j) subject to A @ x >= 1, x_j in {0, 1}.
            m = len(cand)
            res = milp(
                c=np.ones(m),
                constraints=LinearConstraint(csr_matrix(A.astype(float)), lb=1, ub=np.inf),
                integrality=np.ones(m),
                bounds=Bounds(0, 1),
            )
            if res.status != 0 or res.x is None:
                return CoverResult(math.inf)
            chosen = np.flatnonzero(res.x > 0.5)

            # Geometric check: does the union of chosen disks contain all of S?
            union = unary_union([disk_polygon(c, self.r_ver, self.n_ver) for c in cand[chosen]])
            missing = self.shape.difference(union)
            if missing.area <= self.area_tol:
                return CoverResult(len(chosen), cand[chosen], idx[chosen])

            # Not fully covered: add points from the uncovered region and retry.
            new_pts = self._points_in(missing)
            pts = np.vstack([pts, new_pts])
            # Keep these "hard" points for later placements too; this speeds
            # up the search a lot.
            if len(self.samples) < self.max_pool:
                self.samples = np.vstack([self.samples, new_pts])
        return CoverResult(math.inf)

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


def search(shape, tiling, r=1.0, time_limit=60.0, n_theta=24, n_trans=5,
           allow_flip=True, theta_range=(0.0, 2 * math.pi), seed=0, verbose=True,
           eps=DEFAULT_EPS, solver=None, should_stop=None, target=None):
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

    Returns (count, placement, cover_result, solver).
    """
    rng = np.random.default_rng(seed)
    if solver is None:
        solver = CoverSolver(shape, r, eps=eps)
    goal = solver.lower_bound if target is None else max(target, solver.lower_bound)
    t_end = time.time() + time_limit
    flips = [False, True] if allow_flip else [False]
    best = (math.inf, None, None)              # (count, placement, CoverResult)
    top = []                                   # all evaluated (count, placement)
    evals = 0

    def evaluate(p: Placement):
        nonlocal best, evals
        res = solver.solve(tiling, p.theta, p.flip, p.translation(tiling))
        evals += 1
        top.append((res.count, p))
        if res.count < best[0]:
            best = (res.count, p, res)
            if verbose:
                print(f"  [{evals:5d}] new best: {res.count} disks  "
                      f"(theta={math.degrees(p.theta):.2f} deg, flip={p.flip}, "
                      f"u={p.u:.3f}, v={p.v:.3f})", flush=True)
        return res.count

    def done():
        return (time.time() > t_end or best[0] <= goal
                or (should_stop is not None and should_stop()))

    if verbose:
        print(f"Shape area: {shape.area:.4f}   lower bound: {solver.lower_bound}")

    # Phase 1: grid search (in random order, so an early stop still samples evenly).
    th0, th1 = theta_range
    thetas = np.linspace(th0, th1, n_theta, endpoint=False)
    grid = [(th, fl, (i + 0.5) / n_trans, (j + 0.5) / n_trans)
            for th in thetas for fl in flips
            for i in range(n_trans) for j in range(n_trans)]
    rng.shuffle(grid)
    if verbose:
        print(f"Phase 1: grid search ({len(grid)} placements)")
    for th, fl, u, v in grid:
        if done():
            break
        evaluate(Placement(float(th), bool(fl), float(u), float(v)))

    # Phase 2: random search + local refinement around the best placements.
    if verbose and not done():
        print("Phase 2: random search + local refinement")
    step_th = (th1 - th0) / n_theta
    step_uv = 1.0 / n_trans
    k = 0
    while not done():
        k += 1
        if k % 4 == 0:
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

    count, placement, res = best
    if verbose:
        why = ("reached the lower bound - proven optimal" if count <= solver.lower_bound
               else "time limit reached")
        print(f"Finished after {evals} placements ({why}).")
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

    # Tiles (chosen tiles are filled).
    if tiling.tiles:
        wide_bbox = (bbox[0] - 3 * r, bbox[1] - 3 * r, bbox[2] + 3 * r, bbox[3] + 3 * r)
        _, idx = tiling.placed_items(placement.theta, placement.flip, t, wide_bbox)
        chosen = {tuple(x) for x in res.indices.tolist()}
        for n, m, j in idx:
            poly = tiling.placed_tile(placement.theta, placement.flip, t, n, m, j)
            sel = (n, m, j) in chosen
            ax.add_patch(MplPolygon(poly, closed=True, fill=sel, alpha=0.35 if sel else 1,
                                    facecolor="#f2c14e", edgecolor="#999", lw=0.6))

    # All disk centres (grey dots).
    pts, _ = tiling.placed_items(placement.theta, placement.flip, t, bbox)
    ax.plot(pts[:, 0], pts[:, 1], ".", color="#bbb", ms=3)

    # The shape S (blue), with holes.
    xs, ys = shape.exterior.xy
    ax.fill(xs, ys, color="#3d7dd8", alpha=0.35, zorder=3)
    ax.plot(xs, ys, color="#1d4f9c", lw=1.5, zorder=3)
    for hole in shape.interiors:
        hx, hy = hole.xy
        ax.fill(hx, hy, color="white", zorder=3)
        ax.plot(hx, hy, color="#1d4f9c", lw=1.5, zorder=3)

    # Chosen disks (red).
    for c in res.centers:
        ax.add_patch(Circle(c, r, fill=False, edgecolor="#d1495b", lw=1.4, zorder=4))
        ax.plot(*c, "o", color="#d1495b", ms=3, zorder=5)

    ax.set_xlim(bbox[0], bbox[2])
    ax.set_ylim(bbox[1], bbox[3])
    ax.set_aspect("equal")
    ax.set_title(f"{res.count} tiles  |  rotation={math.degrees(placement.theta):.2f}°, "
                 f"reflected={placement.flip}")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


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
        theta_range=(0.0, math.radians(args.theta_max)), seed=args.seed, eps=args.eps)

    if placement is None or math.isinf(count):
        print("\nNo cover found: the tiles' unit disks may not cover the plane "
              "(the tile is too large relative to the radius).")
        return 1

    t = placement.translation(tiling)
    print("\n=== Result ===")
    print(f"Minimum number of tiles found: {count}")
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
