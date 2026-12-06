#!/usr/bin/env python3
"""
free_cover.py
=============

"Free disks" cover: place disks of radius r anywhere (no tiling) so that
they cover the shape S, using as few disks as possible.

Method (an "anytime" search: it keeps improving until the time runs out)
-------------------------------------------------------------------------
1. Lower bound: ceil(area(S) / (pi r^2)). Reaching it proves optimality.
2. Starting cover: the best placement of the hexagonal disk lattice (the
   thinnest covering of the whole plane), found with the tile solver of
   min_tile_cover.py (regular hexagon tiles, no forced tiles).
3. With k disks found, try k - 1: start from the k-disk cover with one disk
   removed (the most redundant one, a random one, or two close disks merged
   into one), or from a fresh k-means start, and move the disks to close the
   gap. This is a continuous k-center problem: k disks cover S iff the
   covering radius (the largest distance from a point of S to its nearest
   centre) is at most r. Two steps:
     * spread: minimize  sum over sample points p of max(0, d(p) - rho)^2
       (d(p) = distance to the nearest centre, rho a hair less than r) with
       L-BFGS, which moves disks towards uncovered parts;
     * minimax steps: the covering radius is computed EXACTLY from the
       Voronoi cells of the centres clipped to S (the farthest point of a
       cell is one of its corners). Every centre moves to the centre of the
       smallest circle around its cell (Welzl's algorithm), which never
       increases the radius; the steps are over-relaxed to converge faster.
   When this gets stuck above r, a "jump" moves the most redundant disk to
   the farthest point, and the steps are repeated.
4. Every cover is also checked with shapely: the union of the disks must
   contain all of S.
5. Each success with k - 1 disks becomes the new best; repeat until the time
   runs out or the lower bound is reached.

Like the tile solver, a cover is guaranteed for disks of radius r * (1 + eps).

Usage:
    python free_cover.py config.json [--time-limit 60] [--plot out.png]
where config.json has "radius" and "shape" as in min_tile_cover.py.
"""

from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import ConvexHull, QhullError, cKDTree

import shapely
from shapely.ops import unary_union

from min_tile_cover import (DEFAULT_EPS, CoverSolver, disk_polygon, draw_shape, load_config, search, shape_from_config,
                            tiling_from_tile)

# The spreading step aims at covering the sample points with radius RHO * r.
RHO = 0.98


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def _circle2(a, b):
    c = (a + b) / 2
    return c, np.linalg.norm(a - c)


def _circle3(a, b, c):
    """Circumcircle of three points (or the circle on the farthest pair if collinear)."""
    bx, by = b - a
    cx, cy = c - a
    d = 2 * (bx * cy - by * cx)
    if abs(d) < 1e-14:
        pairs = [(a, b), (a, c), (b, c)]
        return max((_circle2(p, q) for p, q in pairs), key=lambda x: x[1])
    ux = (cy * (bx * bx + by * by) - by * (cx * cx + cy * cy)) / d
    uy = (bx * (cx * cx + cy * cy) - cx * (bx * bx + by * by)) / d
    ctr = a + np.array([ux, uy])
    return ctr, math.hypot(ux, uy)


def min_enclosing_circle(pts, rng):
    """Smallest circle containing all points (Welzl's algorithm, iterative form)."""
    P = np.unique(np.asarray(pts, float), axis=0)
    if len(P) == 1:
        return P[0].copy(), 0.0
    if len(P) > 3:
        # Only the convex hull matters: this keeps the loops below short.
        try:
            P = P[ConvexHull(P).vertices]
        except QhullError:                  # all points on a line
            pass
    P = P[rng.permutation(len(P))]
    c, R = P[0].copy(), 0.0
    tol = 1e-12
    for i in range(1, len(P)):
        if np.linalg.norm(P[i] - c) > R + tol:
            c, R = P[i].copy(), 0.0
            for j in range(i):
                if np.linalg.norm(P[j] - c) > R + tol:
                    c, R = _circle2(P[i], P[j])
                    for k in range(j):
                        if np.linalg.norm(P[k] - c) > R + tol:
                            c, R = _circle3(P[i], P[j], P[k])
    return c, R


# ---------------------------------------------------------------------------
# The solver
# ---------------------------------------------------------------------------

class FreeCover:
    def __init__(self, shape, r, eps=DEFAULT_EPS, seed=0):
        self.shape = shape
        self.r = r
        self.rho = RHO * r
        self.rng = np.random.default_rng(seed)
        self.eps = eps
        # A cover is accepted when the exact covering radius is at most
        # r * (1 + eps/2); the shapely check then uses disk polygons that
        # contain the disk of that radius (and lie inside radius r * (1 + eps)).
        self.accept = r * (1 + eps / 2)
        self.n_ver = max(64, math.ceil(math.pi / math.acos((1 + eps / 2) / (1 + eps))))
        self.area_tol = 1e-9 * max(shape.area, 1e-12)
        self.lower_bound = max(1, math.ceil(shape.area / (math.pi * r * r) - 1e-9))
        # Coarse sample points (a grid inside S plus points along its boundary)
        # used to spread the disks out; exact work uses the Voronoi cells.
        self.points = CoverSolver(shape, r, h=0.2 * r, force_inside=False).samples
        xmin, ymin, xmax, ymax = shape.bounds
        pad = 10 * (xmax - xmin + ymax - ymin + r)
        self.envelope = shapely.box(xmin - pad, ymin - pad, xmax + pad, ymax + pad)
        shapely.prepare(shape)

    # --- exact covering radius -------------------------------------------------------
    def cells(self, C):
        """Voronoi cells of the centres clipped to S, in the order of C (the
        part of S closest to each centre)."""
        if len(C) == 1:
            return np.array([self.shape])
        for _ in range(3):
            vor = shapely.voronoi_polygons(shapely.multipoints(C), extend_to=self.envelope,
                                           ordered=True)
            cells = shapely.get_parts(vor)
            if len(cells) == len(C):
                return shapely.intersection(cells, self.shape)
            C = C + self.rng.normal(0, 1e-9 * self.r, C.shape)   # coinciding centres
        raise RuntimeError("Voronoi diagram failed")

    def cell_corners(self, C):
        """Corners of the clipped cells: (points, index of their centre). The
        point of S farthest from its nearest centre is always one of them."""
        xy, idx = shapely.get_coordinates(self.cells(C), return_index=True)
        return xy, idx

    def cell_radii(self, C):
        """Exact distance from every centre to the farthest point of its cell."""
        xy, idx = self.cell_corners(C)
        R = np.zeros(len(C))
        if len(xy):
            np.maximum.at(R, idx, np.linalg.norm(xy - C[idx], axis=1))
        return R

    def cover_radius(self, C):
        """Smallest radius for which disks around C cover S (exact)."""
        return float(self.cell_radii(C).max())

    # --- spreading the disks out (coarse) -----------------------------------------------
    def _f(self, x, P):
        C = x.reshape(-1, 2)
        d, j = cKDTree(C).query(P)
        g = np.maximum(d - self.rho, 0.0)
        m = g > 0
        grad = np.zeros_like(C)
        if m.any():
            w = -2 * g[m] / np.maximum(d[m], 1e-12)
            np.add.at(grad, j[m], w[:, None] * (P[m] - C[j[m]]))
        return float((g * g).sum()), grad.ravel()

    def spread(self, C, iters=300):
        """Move the centres so that the sample points are covered (minimize F)."""
        res = minimize(self._f, C.ravel(), args=(self.points,), jac=True, method="L-BFGS-B",
                       options={"maxiter": iters, "gtol": 1e-12, "ftol": 1e-15})
        return res.x.reshape(-1, 2)

    # --- lowering the covering radius (exact) --------------------------------------------
    def minimax_step(self, C):
        """Move every centre to the centre of the smallest circle around its
        clipped cell. This never increases the covering radius (a k-center
        "Lloyd" step)."""
        xy, idx = self.cell_corners(C)
        C = C.copy()
        for i in range(len(C)):
            pts = xy[idx == i]
            if len(pts):
                C[i], _ = min_enclosing_circle(pts, self.rng)
        return C

    def refine(self, C, max_steps=200):
        """Lower the exact covering radius with minimax steps, over-relaxed: the
        step from C to minimax_step(C) is stretched by a factor w >= 1 that
        grows while stretching helps (this needs far fewer steps). Stops when
        the radius is small enough or no longer decreases. Returns (centres, radius)."""
        R = self.cover_radius(C)
        w = 1.0
        for _ in range(max_steps):
            if R <= self.accept:
                break
            L = self.minimax_step(C)
            best = (self.cover_radius(L), L, 1.0)
            for ww in {min(8.0, 1.5 * w), w}:
                if ww > 1:
                    X = C + ww * (L - C)
                    RX = self.cover_radius(X)
                    if RX < best[0]:
                        best = (RX, X, ww)
            RN, CN, w = best
            if RN >= R - 1e-9 * self.r:
                break
            C, R = CN, RN
        return C, R

    # --- moves out of a dead end ------------------------------------------------------
    def exclusive_counts(self, C):
        """For every centre: how many sample points it alone covers."""
        if len(C) < 2:
            return np.full(len(C), len(self.points))
        d, j = cKDTree(C).query(self.points, k=2)
        alone = (d[:, 0] <= self.rho) & (d[:, 1] > self.rho)
        return np.bincount(j[alone, 0], minlength=len(C))

    def jump(self, C):
        """Move the most redundant disk to the point of S farthest from all centres."""
        xy, idx = self.cell_corners(C)
        worst = xy[int(np.argmax(np.linalg.norm(xy - C[idx], axis=1)))]
        ex = self.exclusive_counts(C)
        cand = np.flatnonzero(ex <= ex.min() + 2)
        i = int(self.rng.choice(cand))
        C = C.copy()
        C[i] = worst + self.rng.normal(0, 0.05 * self.r, 2)
        return C

    # --- exact check ------------------------------------------------------------------
    def covers(self, C):
        """Shapely check: does the union of the disks contain S?"""
        union = unary_union([disk_polygon(c, self.r * (1 + self.eps), self.n_ver) for c in C])
        return self.shape.difference(union).area <= self.area_tol

    # --- one attempt with k disks ----------------------------------------------------
    def solve_k(self, C, deadline, stop):
        """Try to turn the start centres C into a cover. Returns the centres or None."""
        k = len(C)
        cur, cur_R = self.refine(self.spread(C))
        for jumps in range(2 * k + 6):
            if cur_R <= self.accept:
                return cur if self.covers(cur) else None
            if time.time() >= deadline or stop():
                return None
            C2, R2 = self.refine(self.spread(self.jump(cur)))
            if R2 < cur_R or self.rng.random() < 0.25:   # accept also some worse moves
                cur, cur_R = C2, R2
        return None

    def starts(self, best, k):
        """Start configurations with k disks, derived from the best cover (k + 1 disks)."""
        rng = self.rng
        kinds = ["redundant", "random", "merge", "fresh"]
        n = 0
        while True:
            kind = kinds[n % len(kinds)]
            n += 1
            C = best.copy()
            if kind == "redundant":
                ex = self.exclusive_counts(C)
                order = np.argsort(ex + rng.random(len(ex)) * 0.5)
                i = int(order[(n // len(kinds)) % len(order)])
                yield kind, np.delete(C, i, axis=0)
            elif kind == "random":
                yield kind, np.delete(C, int(rng.integers(len(C))), axis=0)
            elif kind == "merge":
                tree = cKDTree(C)
                d, j = tree.query(C, k=2)
                i = int(np.argsort(d[:, 1])[rng.integers(0, min(3, len(C)))])
                C[i] = (C[i] + C[j[i, 1]]) / 2
                yield kind, np.delete(C, j[i, 1], axis=0)
            else:   # fresh start: k-means on the sample points
                yield kind, self.kmeans(k)

    def kmeans(self, k, iters=15):
        P = self.points
        C = P[self.rng.choice(len(P), k, replace=False)].copy()
        for _ in range(iters):
            _, j = cKDTree(C).query(P)
            for i in range(k):
                m = j == i
                if m.any():
                    C[i] = P[m].mean(axis=0)
        return C


def hex_lattice_cover(shape, r, time_limit, should_stop=None):
    """Best placement of the hexagonal disk lattice (the starting cover)."""
    hexagon = [[r * math.cos(a), r * math.sin(a)] for a in np.arange(6) * math.pi / 3]
    tiling = tiling_from_tile(hexagon)
    count, placement, res, _ = search(shape, tiling, r=r, time_limit=time_limit, n_theta=6,
                                      n_trans=4, allow_flip=False,
                                      theta_range=(0, math.pi / 3), verbose=False,
                                      should_stop=should_stop, force_inside=False)
    if placement is None:
        return None
    return np.array(res.centers, float)


def free_cover(shape, r, time_limit=60.0, on_progress=None, should_stop=None, seed=0,
               verbose=False, eps=DEFAULT_EPS):
    """
    Cover `shape` with as few disks of radius r as possible, placed freely.
    Returns a dict with "count", "centers", "lower_bound", "optimal",
    "seconds" and "history" (list of (seconds, count)).
    on_progress(info) receives the same dict (plus "progress", "message")
    whenever the cover improves, and now and then while searching.
    """
    stop = should_stop or (lambda: False)
    notify = on_progress or (lambda info: None)
    t0 = time.time()
    deadline = t0 + time_limit
    fc = FreeCover(shape, r, eps=eps, seed=seed)
    lb = fc.lower_bound
    out = {"count": None, "centers": [], "lower_bound": lb, "optimal": False,
           "seconds": 0.0, "history": [], "r": r}

    def report(C, message):
        out.update(count=len(C), centers=np.round(C, 6).tolist(),
                   optimal=len(C) <= lb, seconds=round(time.time() - t0, 2))
        out["history"].append((out["seconds"], len(C)))
        notify({**out, "progress": min(1.0, (time.time() - t0) / time_limit),
                "message": message})
        if verbose:
            print(f"  {time.time() - t0:6.1f}s  {len(C)} disks ({message})")

    notify({**out, "progress": 0.0, "message": "placing the hexagonal disk lattice"})
    best = hex_lattice_cover(shape, r, min(10.0, max(1.0, 0.15 * time_limit)), stop)
    if best is None:
        raise RuntimeError("Could not cover the shape with the hexagonal lattice.")
    report(best, "hexagonal lattice")

    attempts = 0
    while len(best) > lb and time.time() < deadline and not stop():
        k = len(best) - 1
        found = False
        for kind, start in fc.starts(best, k):
            left = deadline - time.time()
            if left <= 0 or stop():
                break
            attempts += 1
            C = fc.solve_k(start, time.time() + min(left, max(2.0, 0.2 * left)), stop)
            if attempts % 3 == 0:
                notify({**out, "progress": min(1.0, (time.time() - t0) / time_limit),
                        "message": f"trying {k} disks (attempt {attempts})"})
            if C is not None and len(C) == k:
                best = C
                report(best, f"found with {k} disks ({kind} start)")
                found = True
                break
        if not found:
            break
    out["seconds"] = round(time.time() - t0, 2)
    msg = ("proven optimal (area lower bound reached)" if out["optimal"]
           else "stopped" if stop() else "time limit reached")
    notify({**out, "progress": 1.0, "message": msg, "done": True})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Cover a shape with as few freely placed disks as possible")
    ap.add_argument("config", help="JSON config with 'radius' and 'shape' (see min_tile_cover.py)")
    ap.add_argument("--time-limit", type=float, default=60.0, help="time budget in seconds")
    ap.add_argument("--seed", type=int, default=0, help="random seed")
    ap.add_argument("--plot", help="save a picture of the cover (PNG)")
    ap.add_argument("--json-out", help="save the cover as JSON")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    r = float(cfg.get("radius", 1.0))
    shape = shape_from_config(cfg["shape"])
    print(f"Shape area: {shape.area:.4f}   lower bound: "
          f"{max(1, math.ceil(shape.area / (math.pi * r * r) - 1e-9))}")
    res = free_cover(shape, r, time_limit=args.time_limit, seed=args.seed, verbose=True)
    print(f"\nFree disks: {res['count']} disks"
          + ("  (proven optimal)" if res["optimal"] else f"  (lower bound {res['lower_bound']})"))
    for c in res["centers"]:
        print(f"  ({c[0]:.4f}, {c[1]:.4f})")
    if args.plot:
        _plot(args.plot, shape, res)
        print(f"Plot saved to {args.plot}")
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2)
    return 0


def _plot(path, shape, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    fig, ax = plt.subplots(figsize=(8, 8))
    draw_shape(ax, shape)
    r = res["r"]
    for c in res["centers"]:
        ax.add_patch(Circle(c, r, fill=True, facecolor="#d1495b", alpha=.08, edgecolor="#d1495b",
                            lw=1.4, zorder=4))
        ax.plot(*c, "o", color="#d1495b", ms=3, zorder=5)
    xmin, ymin, xmax, ymax = shape.bounds
    ax.set_xlim(xmin - 1.3 * r, xmax + 1.3 * r)
    ax.set_ylim(ymin - 1.3 * r, ymax + 1.3 * r)
    ax.set_aspect("equal")
    ax.set_title(f"Free disks: {res['count']} disks (lower bound {res['lower_bound']})")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
