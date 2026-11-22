#!/usr/bin/env python3
"""
best_tile.py
============

Find the tile (among all convex monohedral tile families) whose unit disks
cover a given shape with the fewest tiles.

Every candidate tile is scaled so that its farthest vertex is exactly r from
its centroid (the disk centre). The tile then fits inside its own disk, and
the disks of any tiling by it cover the whole plane.

Search strategy (all candidates share one CoverSolver, so sample points that
proved hard for one tiling are reused by the others):
  Round 1  every candidate tile gets a short search.
  Round 2  the best tile of every family gets a longer search.
  Round 3  the leading families share the remaining time.
The search stops early if some tile reaches the area lower bound
ceil(area / (pi r^2)), because no tile can do better than that.

Can be used from the UI (app.py) or the command line:
    python best_tile.py config.json [--time-limit 120] [--plot best.png]
where config.json has "radius" and "shape" as in min_tile_cover.py.
"""

from __future__ import annotations

import argparse
import math
import time

import numpy as np
from shapely.geometry import Polygon

import tile_families as tf
from min_tile_cover import CoverSolver, load_config, plot_result, search, shape_from_config


def solution_drawing(shape, cand, placement, res, r):
    """Data for drawing one solution: nearby tiles (chosen ones marked) and disk centres."""
    tiling = cand.tiling
    t = placement.translation(tiling)
    xmin, ymin, xmax, ymax = shape.bounds
    pad = 2.5 * r
    bbox = (xmin - pad, ymin - pad, xmax + pad, ymax + pad)
    _, idx = tiling.placed_items(placement.theta, placement.flip, t, bbox)
    chosen = {tuple(x) for x in res.indices.tolist()}
    tiles = []
    for n, m, j in idx.tolist():
        poly = tiling.placed_tile(placement.theta, placement.flip, t, n, m, j)
        tiles.append({"poly": np.round(poly, 5).tolist(), "chosen": (n, m, j) in chosen})
    return {
        "r": r,
        "centers": np.round(res.centers, 5).tolist(),
        "tiles": tiles,
        "tile": np.round(cand.tile, 5).tolist(),
        "rotation_deg": math.degrees(placement.theta),
        "reflected": bool(placement.flip),
    }


def find_best_tile(shape, r, families, time_limit=90.0, samples_per_family=4,
                   on_progress=None, should_stop=None, seed=0, verbose=False):
    """
    Returns a dict  family -> {"count", "tried", "solution"}  and the best family key.
    on_progress(info) is called with progress updates (see app.py).
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    stop = should_stop or (lambda: False)
    notify = on_progress or (lambda info: None)
    solver = CoverSolver(shape, r)
    lb = solver.lower_bound

    def elapsed_frac():
        return min(1.0, (time.time() - t0) / time_limit)

    # --- build candidate tiles ----------------------------------------------
    cands = []
    results = {}
    for i, key in enumerate(families):
        if stop():
            break
        notify({"progress": 0.0, "message": f"building tilings: {tf.FAMILIES[key].name}"})
        cs = tf.candidates(key, samples_per_family, r)
        cands += cs
        results[key] = {"count": None, "tried": 0, "solution": None}
        notify({"family": key, "result": dict(results[key])})
        if verbose:
            print(f"{key:5s} {len(cs)} verified tiles")
    if not cands:
        return results, None

    best = {"count": math.inf, "family": None}
    cand_best = {id(c): math.inf for c in cands}

    def evaluate(c, budget, round_seed):
        """Search placements of candidate c for `budget` seconds."""
        count, placement, res, _ = search(
            shape, c.tiling, r=r, time_limit=budget, verbose=False, solver=solver,
            should_stop=stop, seed=round_seed)
        fam = results[c.family]
        fam["tried"] += 1
        cand_best[id(c)] = min(cand_best[id(c)], count)
        improved = placement is not None and not math.isinf(count) and (
            fam["count"] is None or count < fam["count"])
        if improved:
            fam["count"] = int(count)
            fam["solution"] = solution_drawing(shape, c, placement, res, r)
        if improved and count < best["count"]:
            best.update(count=count, family=c.family)
            if verbose:
                print(f"  new best: {count} tiles with {tf.FAMILIES[c.family].name}")
        info = {"family": c.family, "result": dict(fam), "progress": elapsed_frac(),
                "message": f"best so far {best['count'] if best['family'] else '-'} tiles"}
        if best["family"]:
            info["best_family"] = best["family"]
        notify(info)

    def done():
        return stop() or best["count"] <= lb or time.time() - t0 >= time_limit

    # --- round 1: every candidate, short search -----------------------------
    # Interleave families (1st shape of every family, then 2nd shapes, ...) so
    # that every family is tried even when the time budget is short.
    rank = {}
    order = []
    for c in cands:
        rank[c.family] = rank.get(c.family, -1) + 1
        order.append((rank[c.family], len(order), c))
    cands_r1 = [c for _, _, c in sorted(order, key=lambda x: (x[0], x[1]))]
    remaining = time_limit - (time.time() - t0)
    b1 = max(0.3, 0.4 * remaining / len(cands))
    for i, c in enumerate(cands_r1):
        if done():
            break
        evaluate(c, b1, 1000 + i)

    # --- round 2: best candidate of each family, longer search ---------------
    if not done():
        per_family = {}
        for c in cands:
            k = c.family
            if k not in per_family or cand_best[id(c)] < cand_best[id(per_family[k])]:
                per_family[k] = c
        leaders = sorted(per_family.values(), key=lambda c: cand_best[id(c)])
        remaining = time_limit - (time.time() - t0)
        b2 = max(0.5, 0.5 * remaining / len(leaders))
        for i, c in enumerate(leaders):
            if done():
                break
            evaluate(c, b2, 2000 + i)

        # --- round 3: leading families share the rest of the time -----------
        top = sorted(per_family.values(), key=lambda c: cand_best[id(c)])[:3]
        k = 0
        while not done():
            remaining = time_limit - (time.time() - t0)
            evaluate(top[k % len(top)], max(0.5, min(remaining, remaining / len(top))), 3000 + k)
            k += 1

    if best["family"]:
        notify({"best_family": best["family"], "progress": 1.0,
                "message": "proven optimal (area lower bound reached)" if best["count"] <= lb
                else ("stopped" if stop() else "time limit reached")})
    return results, best["family"]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Find the tile family that covers a shape with the fewest tiles")
    ap.add_argument("config", help="JSON config with 'radius' and 'shape' (see min_tile_cover.py)")
    ap.add_argument("--time-limit", type=float, default=120.0, help="total time budget in seconds")
    ap.add_argument("--samples", type=int, default=4, help="tile shapes tried per family")
    ap.add_argument("--families", default="all", help="comma-separated keys, e.g. TRI,QUAD,P1,H1 (default all)")
    ap.add_argument("--plot", help="save a picture of the best solution (PNG)")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    r = float(cfg.get("radius", 1.0))
    shape = shape_from_config(cfg["shape"])
    fams = list(tf.FAMILIES) if args.families == "all" else args.families.split(",")
    results, best = find_best_tile(shape, r, fams, time_limit=args.time_limit,
                                   samples_per_family=args.samples, verbose=True)
    print("\n=== Results (fewest tiles first) ===")
    for k, v in sorted(results.items(), key=lambda kv: kv[1]["count"] or 1e9):
        print(f"  {tf.FAMILIES[k].name:28s} {v['count'] if v['count'] else '-':>4}  ({v['tried']} searches)")
    if best:
        print(f"\nBest tile: {tf.FAMILIES[best].name} with {results[best]['count']} tiles")
        if args.plot:
            sol = results[best]["solution"]
            _plot_solution(args.plot, shape, sol, tf.FAMILIES[best].name)
            print(f"Plot saved to {args.plot}")
    return 0


def _plot_solution(path, shape, sol, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Polygon as MplPolygon
    fig, ax = plt.subplots(figsize=(8, 8))
    for t in sol["tiles"]:
        ax.add_patch(MplPolygon(t["poly"], closed=True, fill=t["chosen"], alpha=0.45 if t["chosen"] else 1,
                                facecolor="#f2c14e", edgecolor="#999", lw=0.6))
    xs, ys = shape.exterior.xy
    ax.fill(xs, ys, color="#3d7dd8", alpha=0.35, zorder=3)
    ax.plot(xs, ys, color="#1d4f9c", lw=1.5, zorder=3)
    for c in sol["centers"]:
        ax.add_patch(Circle(c, sol["r"], fill=False, edgecolor="#d1495b", lw=1.4, zorder=4))
    xmin, ymin, xmax, ymax = shape.bounds
    pad = 1.3 * sol["r"]
    ax.set_xlim(xmin - pad, xmax + pad)
    ax.set_ylim(ymin - pad, ymax + pad)
    ax.set_aspect("equal")
    ax.set_title(f"{title}: {len(sol['centers'])} tiles")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
