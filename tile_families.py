#!/usr/bin/env python3
"""
tile_families.py
================

Library of every family of CONVEX polygons that tiles the plane monohedrally
(all tiles congruent; mirror images allowed):

  * every triangle
  * every convex quadrilateral
  * the 15 types of convex pentagons (Reinhardt 1918, Kershner 1968,
    James 1975, Rice 1976-77, Stein 1985, Mann-McLoud-Von Derau 2015;
    Rao 2017 proved that the list is complete)
  * the 3 types of convex hexagons (Reinhardt 1918)

No convex polygon with 7 or more sides tiles the plane.

For every family this module can
  1. sample random members (polygons satisfying the family's conditions),
  2. build a periodic tiling of the plane by that polygon,
  3. verify the tiling (no overlaps, and the tiles fill the plane), and
  4. change a member a little while keeping it in the family (mutate), so
     the search can optimize the tile shape itself.

Every family except pentagon types 14 and 15 contains infinitely many
shapes. The three hexagon types are different families, but the regular
hexagon belongs to all three; so it is used only for type 1, and types 2
and 3 start from hexagons that belong to that type alone. A shape is never
used twice, not even by two different families.

Labelling convention
--------------------
Vertices are A, B, C, ... counter-clockwise. Angles are named after their
vertex.
  Pentagons (as on the Wikipedia "Pentagonal tiling" page):
      a = EA, b = AB, c = BC, d = CD, e = DE
      (so side a is opposite angle C, b opposite D, and so on).
  Hexagons:
      a = AB, b = BC, c = CD, d = DE, e = EF, f = FA

How the tilings are built
-------------------------
Each pentagon/hexagon tiling is described by a short "recipe":
  * glue steps: place a new copy of the tile so that the segment U->V of the
    new copy lies along the segment X->Y of an existing copy, on the outside
    (with or without reflection), and
  * optionally a half-turn of the whole cluster about the midpoint of two
    of its vertices.
The resulting cluster is one translational unit of the tiling; the two
lattice vectors are found automatically and the whole tiling is verified.
The recipes were found by a computer search over such gluings and are
checked again for every tile the program uses (see verify_tiling).
"""

from __future__ import annotations

import itertools
import math
import threading
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from scipy.optimize import minimize
from shapely import affinity
from shapely.geometry import Polygon
from shapely.ops import unary_union

from min_tile_cover import PeriodicTiling, tiling_from_tile

LETTERS = "ABCDEF"


# ---------------------------------------------------------------------------
# Isometries of the plane
# ---------------------------------------------------------------------------

class Iso:
    """Isometry p -> M p + t (M orthogonal, possibly a reflection)."""

    def __init__(self, M=None, t=None):
        self.M = np.eye(2) if M is None else np.asarray(M, float)
        self.t = np.zeros(2) if t is None else np.asarray(t, float)

    def __call__(self, p):
        return np.asarray(p) @ self.M.T + self.t

    def __matmul__(self, other):
        return Iso(self.M @ other.M, self.M @ other.t + self.t)


def segment_iso(p0, p1, q0, q1, reflect: bool) -> Iso:
    """Isometry mapping p0 -> q0 and the direction p0->p1 onto q0->q1.
    With reflect=True the map is orientation-reversing."""
    a = math.atan2(p1[1] - p0[1], p1[0] - p0[0])
    b = math.atan2(q1[1] - q0[1], q1[0] - q0[0])
    if not reflect:
        r = b - a
        M = np.array([[math.cos(r), -math.sin(r)], [math.sin(r), math.cos(r)]])
    else:
        phi = a + b
        M = np.array([[math.cos(phi), math.sin(phi)], [math.sin(phi), -math.cos(phi)]])
    return Iso(M, np.asarray(q0) - M @ np.asarray(p0))


def half_turn(c) -> Iso:
    """Rotation by 180 degrees about point c."""
    return Iso(-np.eye(2), 2 * np.asarray(c, float))


# ---------------------------------------------------------------------------
# Polygons from angles and side lengths
# ---------------------------------------------------------------------------

def polygon_from(angles, sides) -> np.ndarray:
    """
    Vertices of a polygon from its interior angles (degrees) and side lengths.
    angles[i] is the angle at vertex i; sides[i] is the edge from vertex i to i+1.
    Vertex 0 is at the origin and edge 0 points along +x.
    """
    n = len(angles)
    th, p = 0.0, np.zeros(2)
    pts = [p.copy()]
    for i in range(n - 1):
        p = p + sides[i] * np.array([math.cos(th), math.sin(th)])
        pts.append(p.copy())
        th += math.pi - math.radians(angles[i + 1])
    return np.array(pts)


def _closure(x, n):
    """Sum of the edge vectors (zero for a closed polygon)."""
    th, v = 0.0, np.zeros(2)
    for i in range(n):
        v += x[n + i] * np.array([math.cos(th), math.sin(th)])
        th += math.pi - math.radians(x[(i + 1) % n])
    return v


def _named(x, n):
    """Angles and sides of the vector x as dicts keyed by letter."""
    ang = {LETTERS[i]: x[i] for i in range(n)}
    lower = LETTERS.lower()
    if n == 5:   # pentagon convention: side a = E->A, b = A->B, ...
        sides = {lower[(i + 1) % n]: x[n + i] for i in range(n)}
    else:        # hexagon (and other) convention: side a = A->B, b = B->C, ...
        sides = {lower[i]: x[n + i] for i in range(n)}
    return ang, sides


def solve_polygon(n, constraints, x0) -> np.ndarray | None:
    """
    Find the polygon closest to the guess x0 = [angles..., sides...] that
    satisfies all `constraints` (functions (angles, sides) -> residual) and
    closes up. Returns the vertex array, or None if no valid polygon was found.
    """
    w = np.r_[np.full(n, 1 / 90), np.ones(n)]
    eqs = [
        lambda x: x[:n].sum() - (n - 2) * 180,
        lambda x: _closure(x, n)[0],
        lambda x: _closure(x, n)[1],
        lambda x: x[n:].sum() - n,                       # fixes the scale
    ] + [(lambda f: (lambda x: f(*_named(x, n))))(f) for f in constraints]
    res = minimize(lambda x: (((x - x0) * w) ** 2).sum(), x0, method="SLSQP",
                   constraints=[{"type": "eq", "fun": e} for e in eqs],
                   bounds=[(8, 172)] * n + [(0.05, 10)] * n,
                   options={"maxiter": 500, "ftol": 1e-15})
    x = res.x
    if max(abs(e(x)) for e in eqs) > 1e-9:
        return None
    P = polygon_from(x[:n], x[n:])
    if not Polygon(P).is_valid:
        return None
    return P


def polygon_params(P):
    """Interior angles (degrees) and side lengths of a convex polygon.
    angles[i] is the angle at vertex i; sides[i] is the edge from vertex i to i+1
    (the inverse of polygon_from)."""
    P = np.asarray(P, float)
    u = np.roll(P, 1, axis=0) - P
    v = np.roll(P, -1, axis=0) - P
    cos = (u * v).sum(1) / (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))
    return np.degrees(np.arccos(np.clip(cos, -1, 1))), np.linalg.norm(v, axis=1)


def shape_signature(P) -> np.ndarray:
    """Similarity-invariant fingerprint of a polygon (for spotting duplicates):
    sorted centroid distances (scaled to max 1) and sorted angles."""
    P = normalize(P, 1.0)
    ang, _ = polygon_params(P)
    return np.r_[np.sort(np.linalg.norm(P, axis=1)), np.sort(ang) / 180]


def normalize(P, r=1.0) -> np.ndarray:
    """Counter-clockwise, centroid at the origin, farthest vertex at distance r."""
    P = np.asarray(P, float)
    poly = Polygon(P)
    if poly.exterior.is_ccw is False:
        P = P[::-1]
    c = poly.centroid
    P = P - [c.x, c.y]
    return P * (r / np.linalg.norm(P, axis=1).max())


# ---------------------------------------------------------------------------
# Lattice detection and verification
# ---------------------------------------------------------------------------

def _union(polys):
    U = unary_union([Polygon(p).buffer(1e-7, join_style=2) for p in polys])
    U = U.buffer(-1e-7, join_style=2)
    if U.geom_type == "Polygon" and len(U.interiors):
        U = Polygon(U.exterior)
    return U


def overlaps(polys, tol=1e-6) -> bool:
    """True if any two polygons overlap by more than tol * (tile area)."""
    P = [Polygon(p) for p in polys]
    a = P[0].area
    for i, j in itertools.combinations(range(len(P)), 2):
        if P[i].intersects(P[j]) and P[i].intersection(P[j]).area > tol * a:
            return True
    return False


def verify_tiling(polys, lattice, R=1) -> bool:
    """
    A cluster of tiles plus two lattice vectors is a tiling of the plane iff
      (1) the cell area |det(lattice)| equals the total area of the cluster, and
      (2) no two tiles of the cluster or its translates overlap.
    (1)+(2) mean the translates fill the plane without gaps or overlaps.
    """
    area = sum(Polygon(p).area for p in polys)
    det = abs(np.linalg.det(np.asarray(lattice)))
    if abs(det - area) > 1e-5 * area:
        return False
    allp = [np.asarray(p) + n * lattice[0] + m * lattice[1]
            for n in range(-R, R + 1) for m in range(-R, R + 1) for p in polys]
    return not overlaps(allp)


def find_lattice(polys, max_pairs=20000):
    """
    Look for two lattice vectors under which the cluster tiles the plane by
    translation. Candidates are differences of tile vertices whose determinant
    equals the cluster area. Returns a 2x2 array or None.
    """
    U = _union(polys)
    if U.geom_type != "Polygon":
        return None
    area = sum(Polygon(p).area for p in polys)
    V = np.vstack(polys)
    D = (V[:, None, :] - V[None, :, :]).reshape(-1, 2)
    D = D[np.linalg.norm(D, axis=1) > 1e-6]
    D[(D[:, 0] < -1e-7) | ((abs(D[:, 0]) <= 1e-7) & (D[:, 1] < 0))] *= -1
    _, idx = np.unique(np.round(D, 5), axis=0, return_index=True)
    D = D[idx]
    D = D[np.argsort(np.linalg.norm(D, axis=1))]
    det = np.abs(D[:, None, 0] * D[None, :, 1] - D[:, None, 1] * D[None, :, 0])
    ii, jj = np.nonzero(np.abs(det - area) < 1e-5 * area)
    keep = ii < jj
    ii, jj = ii[keep], jj[keep]
    order = np.argsort(np.linalg.norm(D[ii], axis=1) + np.linalg.norm(D[jj], axis=1))
    for t in order[:max_pairs]:
        lat = np.array([D[ii[t]], D[jj[t]]])
        # cheap test first: the union must not overlap its nearest translates
        if any(U.intersection(affinity.translate(U, *lam)).area > 1e-6 * U.area
               for lam in (lat[0], lat[1], lat[0] + lat[1], lat[0] - lat[1])):
            continue
        if verify_tiling(polys, lat):
            return lat
    return None


# ---------------------------------------------------------------------------
# Recipes
# ---------------------------------------------------------------------------

def build_cluster(P, recipe):
    """
    Apply a recipe to tile P. recipe = (steps, halfturn):
      steps    - list of (parent, (U, V, X, Y, reflect)): a new copy whose vertex U
                 lies on vertex X of copy `parent`, with its edge U->V along X->Y.
      halfturn - None, or (k1, i1, k2, i2): add the half-turn of the whole
                 cluster about the midpoint of vertex i1 of copy k1 and
                 vertex i2 of copy k2.
    """
    steps, ht = recipe
    isos = [Iso()]
    for parent, (U, V, X, Y, refl) in steps:
        isos.append(isos[parent] @ segment_iso(P[U], P[V], P[X], P[Y], refl))
    polys = [g(P) for g in isos]
    if ht is not None:
        k1, i1, k2, i2 = ht
        h = half_turn((polys[k1][i1] + polys[k2][i2]) / 2)
        polys = polys + [h(p) for p in polys]
    return polys


# Recipes found by search (see module docstring). Vertex indices 0..n-1 = A, B, C, ...
# Example: (0, (3, 4, 1, 2, True)) = a reflected copy whose vertex D lies on vertex B
# of copy 0, with its edge D->E along B->C.
RECIPES = {
    # Type 1: the tile and its half-turn about the midpoint of BC form a
    # centrally symmetric hexagon, which tiles by translation.
    "P1": ([], (0, 1, 0, 2)),
    "P2": ([(0, (3, 4, 1, 2, True)), (1, (0, 4, 4, 0, False)), (2, (1, 2, 3, 4, True))],
           (0, 0, 0, 4)),
    # Type 3: three copies rotated by 120 degrees about vertex A.
    "P3": ([(0, (0, 4, 0, 1, False)), (0, (2, 3, 2, 1, False))], None),
    "P4": ([(0, (4, 3, 2, 3, False))], (0, 4, 1, 2)),
    "P5": ([(0, (0, 4, 0, 1, False)), (0, (1, 0, 4, 0, False))], (1, 1, 2, 4)),
    "P6": ([(0, (2, 1, 0, 1, False))], (1, 3, 1, 4)),
    "P7": ([(0, (3, 4, 0, 1, True)), (0, (4, 3, 1, 2, False)), (1, (4, 3, 1, 2, False))],
           (1, 2, 3, 2)),
    "P8": ([(0, (2, 1, 0, 1, False)), (0, (2, 3, 3, 4, True)), (1, (3, 4, 2, 3, True))],
           (3, 1, 3, 2)),
    "P9": ([(0, (2, 1, 0, 1, False)), (0, (3, 4, 2, 3, True)), (1, (2, 3, 3, 4, True))],
           (0, 3, 0, 4)),
    "P10": ([(0, (2, 1, 1, 0, True)), (0, (3, 4, 0, 1, True))], (0, 0, 2, 2)),
    "P11": ([(0, (0, 1, 0, 1, True)), (0, (4, 3, 2, 3, False)), (1, (4, 0, 3, 2, False))],
            (0, 3, 0, 4)),
    "P12": ([(0, (0, 1, 0, 1, True)), (0, (3, 4, 3, 2, False)), (1, (4, 0, 3, 2, False))],
            (0, 3, 0, 4)),
    "P13": ([(0, (0, 1, 0, 1, True)), (0, (0, 4, 3, 4, False)), (1, (4, 3, 4, 0, False))],
            (1, 2, 1, 3)),
    "P14": ([(0, (0, 1, 0, 1, True)), (0, (1, 2, 3, 4, True))], (1, 3, 1, 4)),
    # Hexagon type 1: tile + half-turn about the midpoint of FA.
    "H1": ([], (0, 0, 0, 5)),
    "H2": ([(0, (3, 4, 0, 1, True))], (1, 1, 1, 2)),
    # Hexagon type 3: three copies rotated by 120 degrees about vertex B.
    "H3": ([(0, (2, 1, 0, 1, False)), (0, (1, 0, 1, 2, False))], None),
}


def _type15_tiling():
    """
    The 12-tile translational unit of the type 15 tiling (Mann, McLoud &
    Von Derau 2015), following the construction in Mike Garrity's MATLAB post
    "Type 15 Convex Pentagon" (MathWorks graphics blog, 2015).
    Returns (list of 12 polygons, 2x2 lattice) in that post's coordinates.
    """
    s3 = math.sqrt(3)
    base = np.array([[0, 0], [-1 / 4, s3 / 4], [-(3 + s3) / 4, (1 + s3) / 4],
                     [-(4 + s3) / 4, 1 / 4], [-1, 0]])

    def rot(a):   # MATLAB post's convention: [cos sin; -sin cos]
        return np.array([[math.cos(a), math.sin(a)], [-math.sin(a), math.cos(a)]])

    def apply(M, t, P):
        return P @ M.T + t

    p1 = base
    p2 = apply(rot(math.pi / 6), np.array([s3 / 2, -1 / 2]), p1)
    refl_y = np.diag([1.0, -1.0])
    p3 = apply(rot(math.pi / 6) @ refl_y, np.array([(s3 - 1) / 4, (1 + s3) / 4]), p1)
    M4 = rot(-math.pi / 3) @ np.diag([-1.0, 1.0])
    t4 = np.array([-(5 + s3) / 4, (1 - s3) / 4])
    six = [p1, p2, p3] + [apply(M4, t4, p) for p in (p1, p2, p3)]
    M5, t5 = rot(math.pi), np.array([s3, -1 / 2])
    tiles = six + [apply(M5, t5, p) for p in six]
    lattice = np.array([[-(1 + s3) / 4, (3 + s3) / 4],
                        [(10 + 7 * s3) / 4, (3 + 2 * s3) / 4]])
    return tiles, lattice


def similarity_onto(src, dst, tol=1e-6):
    """
    Similarity (possibly with reflection) mapping polygon src onto polygon dst
    (same shape, any starting vertex / orientation). Returns a function
    p -> image, the linear part (2x2, including scale), or (None, None).
    """
    src, dst = np.asarray(src, float), np.asarray(dst, float)
    n = len(src)
    scale_ref = np.linalg.norm(dst[1] - dst[0])
    for order in (src, src[::-1]):
        for k in range(n):
            S = np.roll(order, -k, axis=0)
            for refl in (False, True):
                v, w = S[1] - S[0], dst[1] - dst[0]
                sc = np.linalg.norm(w) / np.linalg.norm(v)
                g = segment_iso(S[0], S[1], dst[0], dst[1], refl)
                L = g.M * sc
                img = (S - S[0]) @ L.T + dst[0]
                if np.abs(img - dst).max() < tol * scale_ref:
                    return (lambda p, L=L, a=S[0], b=dst[0]: (np.asarray(p) - a) @ L.T + b), L
    return None, None


# ---------------------------------------------------------------------------
# Families
# ---------------------------------------------------------------------------

@dataclass
class Family:
    key: str
    name: str                 # e.g. "Pentagon type 7"
    short: str                # label for compact UI lists
    group: str                # UI grouping
    conditions: str           # human-readable conditions
    n: int                    # number of sides
    constraints: list = field(default_factory=list)   # functions (angles, sides) -> residual
    seeds: list = field(default_factory=list)         # [angles..., sides...] guesses for nice members
    rigid: bool = False       # True if the shape is unique up to similarity

    def sample(self, rng, guess=None):
        """A random member of the family (vertex array, unnormalized) or None."""
        n = self.n
        for _ in range(30):
            if guess is not None:
                x0 = np.asarray(guess, float)
            else:
                x0 = np.r_[rng.uniform(60, 170, n), rng.uniform(0.4, 1.6, n)]
                x0[:n] *= (n - 2) * 180 / x0[:n].sum()
            x0[n:] *= n / x0[n:].sum()
            P = solve_polygon(n, self.constraints, x0)
            if P is not None:
                return P
            guess = None
        return None

    def tiling(self, P) -> PeriodicTiling | None:
        """Periodic tiling by tile P (disk centres at tile centroids), or None."""
        P = np.asarray(P, float)
        if self.n in (3, 4):
            T = tiling_from_tile(P, "centroid")
            if not verify_tiling(T.tiles, T.lattice):
                return None
            return T
        if self.key == "P15":
            tiles, lat = _type15_tiling()
            f, L = similarity_onto(tiles[0], P)
            if f is None:
                return None
            polys = [f(t) for t in tiles]
            lat = lat @ L.T
            if not verify_tiling(polys, lat):
                return None
        elif self.key in RECIPES:
            polys = build_cluster(P, RECIPES[self.key])
            lat = find_lattice(polys)
        else:
            return None
        if lat is None:
            return None
        centers = np.array([Polygon(p).centroid.coords[0] for p in polys])
        return PeriodicTiling(lat, centers, [np.asarray(p) for p in polys])


def _c(expr):
    """Turn 'A + B - 180' style text into a constraint function (angles, sides)."""
    code = compile(expr, expr, "eval")

    def f(ang, s):
        env = dict(ang)
        env.update(s)
        return eval(code, {}, env)
    return f


def _fam(key, name, short, group, conditions, n, exprs, seeds=(), rigid=False):
    return Family(key, name, short, group, conditions, n,
                  [_c(e) for e in exprs], list(seeds), rigid)


_REG = lambda n: [180.0 * (n - 2) / n] * n + [1.0] * n     # regular n-gon guess

FAMILIES: dict[str, Family] = {f.key: f for f in [
    _fam("TRI", "Triangle", "Triangle", "Triangles & quadrilaterals",
         "Every triangle tiles the plane.", 3, [],
         seeds=[_REG(3), [90, 45, 45, 1, 2 ** .5, 1]]),
    _fam("QUAD", "Convex quadrilateral", "Quadrilateral", "Triangles & quadrilaterals",
         "Every convex quadrilateral tiles the plane.", 4, [],
         seeds=[_REG(4)]),

    _fam("P1", "Pentagon type 1", "Type 1", "Pentagons",
         "B + C = 180° (Reinhardt 1918)", 5, ["B + C - 180"]),
    _fam("P2", "Pentagon type 2", "Type 2", "Pentagons",
         "c = e, B + D = 180° (Reinhardt 1918)", 5, ["c - e", "B + D - 180"]),
    _fam("P3", "Pentagon type 3", "Type 3", "Pentagons",
         "a = b, d = c + e, A = C = D = 120° (Reinhardt 1918)", 5,
         ["a - b", "d - c - e", "A - 120", "C - 120", "D - 120"]),
    _fam("P4", "Pentagon type 4", "Type 4", "Pentagons",
         "b = c, d = e, B = D = 90° (Reinhardt 1918)", 5,
         ["b - c", "d - e", "B - 90", "D - 90"],
         seeds=[[120, 90, 120, 90, 120, 1, 1, 1, 1, 1]]),   # the Cairo pentagon
    _fam("P5", "Pentagon type 5", "Type 5", "Pentagons",
         "a = b, d = e, A = 60°, D = 120° (Reinhardt 1918)", 5,
         ["a - b", "d - e", "A - 60", "D - 120"]),
    _fam("P6", "Pentagon type 6", "Type 6", "Pentagons",
         "a = d = e, b = c, B + D = 180°, 2B = E (Kershner 1968)", 5,
         ["a - d", "a - e", "b - c", "B + D - 180", "2*B - E"]),
    _fam("P7", "Pentagon type 7", "Type 7", "Pentagons",
         "b = c = d = e, B + 2E = 2C + D = 360° (Kershner 1968)", 5,
         ["b - c", "b - d", "b - e", "B + 2*E - 360", "2*C + D - 360"]),
    _fam("P8", "Pentagon type 8", "Type 8", "Pentagons",
         "b = c = d = e, 2B + C = D + 2E = 360° (Kershner 1968)", 5,
         ["b - c", "b - d", "b - e", "2*B + C - 360", "D + 2*E - 360"]),
    _fam("P9", "Pentagon type 9", "Type 9", "Pentagons",
         "b = c = d = e, 2A + C = D + 2E = 360° (Rice 1976)", 5,
         ["b - c", "b - d", "b - e", "2*A + C - 360", "D + 2*E - 360"]),
    _fam("P10", "Pentagon type 10", "Type 10", "Pentagons",
         "a = b = c + e, A = 90°, B + E = 180°, B + 2C = 360° (James 1975)", 5,
         ["a - b", "b - c - e", "A - 90", "B + E - 180", "B + 2*C - 360"]),
    _fam("P11", "Pentagon type 11", "Type 11", "Pentagons",
         "2a + c = d = e, A = 90°, C + E = 180°, 2B + C = 360° (Rice 1977)", 5,
         ["2*a + c - d", "d - e", "A - 90", "C + E - 180", "2*B + C - 360"]),
    _fam("P12", "Pentagon type 12", "Type 12", "Pentagons",
         "2a = d = c + e, A = 90°, C + E = 180°, 2B + C = 360° (Rice 1977)", 5,
         ["2*a - d", "d - c - e", "A - 90", "C + E - 180", "2*B + C - 360"]),
    _fam("P13", "Pentagon type 13", "Type 13", "Pentagons",
         "d = 2a = 2e, B = E = 90°, 2A + D = 360° (Rice 1977)", 5,
         ["d - 2*a", "d - 2*e", "B - 90", "E - 90", "2*A + D - 360"]),
    _fam("P14", "Pentagon type 14", "Type 14", "Pentagons",
         "2a = 2c = d = e, A = 90°, 2B + C = 360°, C + E = 180° (Stein 1985); unique shape", 5,
         ["2*a - d", "2*c - d", "d - e", "A - 90", "2*B + C - 360", "C + E - 180"],
         seeds=[[90, 145.34, 69.32, 124.66, 110.68, 1.3, .5, 1, 1, .5]], rigid=True),
    _fam("P15", "Pentagon type 15", "Type 15", "Pentagons",
         "a = c = e, b = 2a, A = 150°, B = 60°, C = 135°, D = 105°, E = 90° "
         "(Mann, McLoud & Von Derau 2015); unique shape", 5,
         ["a - c", "a - e", "A - 150", "B - 60", "C - 135", "D - 105"],   # b = 2a follows
         seeds=[[150, 60, 135, 105, 90, 1.44, .72, 1.39, .72, .72]], rigid=True),

    # The regular hexagon belongs to all three hexagon types, so only type 1
    # uses it. The other seeds belong to their own type only (checked over
    # every labelling of the vertices).
    _fam("H1", "Hexagon type 1", "Type 1", "Hexagons",
         "B + C + D = 360°, a = d (Reinhardt 1918). Tiles with half-turns: "
         "the tile and its half-turn form the period. Includes every centrally "
         "symmetric hexagon, e.g. the regular one.", 6, ["B + C + D - 360", "a - d"],
         seeds=[_REG(6), [150, 105, 120, 135, 105, 105, 1.3, .8, 1, 1.3, .8, .8]]),
    _fam("H2", "Hexagon type 2", "Type 2", "Hexagons",
         "B + C + E = 360°, a = d, c = e (Reinhardt 1918). Needs mirrored "
         "copies of the tile.", 6,
         ["B + C + E - 360", "a - d", "c - e"],
         seeds=[[120, 130, 120, 110, 110, 130, 1.1, .9, .8, 1.1, .8, 1.3],
                [115, 140, 110, 125, 110, 120, 1, 1.2, .8, 1, .8, 1.2]]),
    _fam("H3", "Hexagon type 3", "Type 3", "Hexagons",
         "B = D = F = 120°, a = b, c = d, e = f (Reinhardt 1918). Three copies "
         "turned by 120° around a vertex form the period.", 6,
         ["B - 120", "D - 120", "F - 120", "a - b", "c - d", "e - f"],
         seeds=[[110, 120, 130, 120, 120, 120, 1.15, 1.15, .7, .7, 1.15, 1.15],
                [100, 120, 140, 120, 120, 120, 1, 1, .75, .75, 1.25, 1.25]]),
]}


# ---------------------------------------------------------------------------
# Candidate tiles for the search
# ---------------------------------------------------------------------------

@dataclass
class Candidate:
    family: str
    tile: np.ndarray            # normalized tile (centroid at origin, circumradius r)
    tiling: PeriodicTiling


_LIBRARY: dict[str, list[Candidate]] = {}     # verified unit-radius tiles per family
_LIBRARY_EXHAUSTED: set[str] = set()
_LIBRARY_LOCK = threading.Lock()
_SEEN: list[tuple[str, np.ndarray]] = []      # (family, signature) of every library tile


def _duplicate(key: str, sig) -> str | None:
    """The family that already holds a tile with this signature, or None."""
    for k, s2 in _SEEN:
        if len(sig) == len(s2) and np.allclose(sig, s2, atol=2e-4):
            return k
    return None


def _extend_library(key: str, count: int, rng) -> list[Candidate]:
    """Make sure the library holds `count` verified unit-radius tiles of family `key`."""
    fam = FAMILIES[key]
    lib = _LIBRARY.setdefault(key, [])
    if len(lib) >= count or key in _LIBRARY_EXHAUSTED:
        return lib
    seeds = list(fam.seeds) if not lib else []
    attempts, limit = 0, 6 * (count - len(lib)) + 6
    while len(lib) < count and attempts < limit:
        attempts += 1
        guess = seeds.pop(0) if seeds else None
        P = fam.sample(rng, guess)
        if P is None:
            continue
        P = normalize(P, 1.0)
        sig = shape_signature(P)
        owner = _duplicate(key, sig)
        if owner is not None:                             # this shape is already used
            if fam.rigid and owner == key:
                _LIBRARY_EXHAUSTED.add(key)               # only one shape exists
                break
            continue
        T = fam.tiling(P)
        if T is None:
            continue
        _SEEN.append((key, sig))
        lib.append(Candidate(key, P, T))
    if fam.rigid and lib:
        _LIBRARY_EXHAUSTED.add(key)
    return lib


def _scaled(c: Candidate, r: float) -> Candidate:
    T = c.tiling
    return Candidate(c.family, c.tile * r,
                     PeriodicTiling(T.lattice * r, T.centers * r, [np.asarray(p) * r for p in T.tiles]))


def candidates(key: str, count: int, r: float, rng=None) -> list[Candidate]:
    """
    Up to `count` verified candidate tiles of family `key`, scaled so the
    farthest vertex is at distance r from the centroid. The family's "nice"
    seed shapes come first, then random members. Tiles are cached, so later
    calls are fast and return the same shapes.
    """
    with _LIBRARY_LOCK:
        lib = _extend_library(key, count, rng if rng is not None else np.random.default_rng(len(key)))
        return [_scaled(c, r) for c in lib[:count]]


def mutate(c: Candidate, r: float, rng, step: float = 1.0) -> Candidate | None:
    """
    A slightly changed tile of the same family as candidate c (scaled to r),
    with its verified tiling, or None (rigid family, or no valid change found).
    The angles and sides are perturbed (by about 8 degrees and 12 % times
    `step`), and the result is projected back onto the family's conditions.
    """
    fam = FAMILIES[c.family]
    if fam.rigid:
        return None
    n = fam.n
    unit = np.asarray(c.tile, float) / r
    ang, sides = polygon_params(unit)
    for _ in range(8):
        x0 = np.r_[ang + rng.normal(0, 8 * step, n), sides * np.exp(rng.normal(0, .12 * step, n))]
        x0[:n] = np.clip(x0[:n], 15, 165)
        x0[:n] *= (n - 2) * 180 / x0[:n].sum()
        x0[n:] *= n / x0[n:].sum()
        P = solve_polygon(n, fam.constraints, x0)
        if P is None:
            continue
        P = normalize(P, 1.0)
        if np.allclose(shape_signature(P), shape_signature(unit), atol=1e-3):
            continue                                      # (almost) no change
        T = fam.tiling(P)                                 # verified, or None
        if T is None:
            continue
        return _scaled(Candidate(c.family, P, T), r)
    return None


_PREVIEW: dict[str, list] = {}


def preview(key: str) -> list:
    """A typical tile of the family (unit circumradius), for pictures in the UI.
    The first library tile if it has been built, else the first seed shape."""
    if key in _LIBRARY and _LIBRARY[key]:
        return np.round(_LIBRARY[key][0].tile, 4).tolist()
    if key not in _PREVIEW:
        fam = FAMILIES[key]
        rng = np.random.default_rng(1)
        P = fam.sample(rng, fam.seeds[0] if fam.seeds else None)
        _PREVIEW[key] = [] if P is None else np.round(normalize(P, 1.0), 4).tolist()
    return _PREVIEW[key]


def warm_up(count: int = 4):
    """Build the tile library for every family (call in a background thread)."""
    rng = np.random.default_rng(12345)
    for key in FAMILIES:
        candidates(key, count, 1.0, rng)


if __name__ == "__main__":
    # Self-test: sample and verify every family.
    import sys
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    for key, fam in FAMILIES.items():
        cs = candidates(key, 5, 1.0, rng)
        print(f"{key:5s} {fam.name:28s} verified tilings: {len(cs)}"
              + (f"  (tiles per cell: {len(cs[0].tiling.centers)})" if cs else ""))
