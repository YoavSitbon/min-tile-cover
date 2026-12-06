#!/usr/bin/env python3
"""
best_tile.py
============

Find the tile (among all convex monohedral tile families) whose unit disks
cover a given shape with the fewest tiles.

Every candidate tile is scaled so that its farthest vertex is exactly r from
its centroid (the disk centre). The tile then fits inside its own disk, and
the disks of any tiling by it cover the whole plane. Tiles that lie
completely inside the shape are always counted (see min_tile_cover.py).

Search strategy ("successive halving"; all candidates share one CoverSolver,
so sample points that proved hard for one tiling are reused by the others):
  * Every candidate tile gets a short search.
  * The less promising half of the candidates is dropped, and the rest get
    a longer search, continuing where their previous search stopped.
  * This repeats until 3 candidates are left (this takes the first half of
    the time).
  * Tile-shape optimization: the remaining time alternates between
    continuing the searches of the 3 leaders and trying slightly changed
    versions of their tile shapes (same family; tiles.mutate). A changed
    shape replaces the leader when its search does better.
Every family except pentagon types 14 and 15 contains infinitely many tile
shapes; the results report how many shapes of each family were tried.
The time goes to the most promising tiles, and selecting many families
does not starve the good ones. The time budget counts search time only
(building the tilings comes first).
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

import tile_families as tf
from min_tile_cover import (CoverSolver, SearchState, draw_shape, load_config, search,
                            shape_from_config)

# Number of candidates that share the time in the final round.
FINAL_CANDIDATES = 3
# Share of the time used to narrow the candidates down to FINAL_CANDIDATES;
# the rest goes to the final round (searches plus tile-shape optimization).
HALVING_SHARE = 0.5


def solution_drawing(shape, cand, placement, res, r):
    """Data for drawing one solution: nearby tiles (chosen ones marked) and disk centres."""
    tiling = cand.tiling
    t = placement.translation(tiling)
    xmin, ymin, xmax, ymax = shape.bounds
    pad = 2.5 * r
    bbox = (xmin - pad, ymin - pad, xmax + pad, ymax + pad)
    _, idx = tiling.placed_items(placement.theta, placement.flip, t, bbox)
    chosen = {tuple(x): bool(ins) for x, ins in zip(res.indices.tolist(), res.inside.tolist())}
    tiles = []
    for n, m, j in idx.tolist():
        poly = tiling.placed_tile(placement.theta, placement.flip, t, n, m, j)
        key = (n, m, j)
        tiles.append({"poly": np.round(poly, 5).tolist(), "chosen": key in chosen,
                      "inside": chosen.get(key, False)})
    return {
        "r": r,
        "centers": np.round(res.centers, 5).tolist(),
        "n_inside": res.n_inside,
        "tiles": tiles,
        "tile": np.round(cand.tile, 5).tolist(),
        "rotation_deg": math.degrees(placement.theta),
        "reflected": bool(placement.flip),
    }


def find_best_tile(shape, r, families, time_limit=90.0, samples_per_family=4,
                   on_progress=None, should_stop=None, seed=0, verbose=False,
                   force_inside=True, no_gaps=False, optimize_shapes=True):
    """
    Returns a dict  family -> {"count", "inside", "seconds", "shapes", "solution"}
    and the best family key ("shapes" = number of tile shapes tried).
    on_progress(info) is called with progress updates (see app.py).
    time_limit is the search time; building the tilings comes on top of it.
    """
    stop = should_stop or (lambda: False)
    notify = on_progress or (lambda info: None)
    rng = np.random.default_rng(seed + 7)
    solver = CoverSolver(shape, r, force_inside=force_inside, no_gaps=no_gaps)
    lb = solver.lower_bound

    # --- build candidate tiles ----------------------------------------------
    cands = []
    results = {}
    for i, key in enumerate(families):
        if stop():
            break
        notify({"progress": 0.0, "message": f"building tilings ({i + 1}/{len(families)}): "
                                            f"{tf.FAMILIES[key].name}"})
        cs = tf.candidates(key, samples_per_family, r)
        cands += cs
        results[key] = {"count": None, "inside": None, "seconds": 0.0, "shapes": len(cs),
                        "solution": None}
        notify({"family": key, "result": dict(results[key])})
        if verbose:
            print(f"{key:5s} {len(cs)} verified tiles")
    if not cands:
        return results, None

    t0 = time.time()                       # the time budget starts now
    best = {"count": math.inf, "family": None}
    states = {id(c): SearchState(seed + 1000 + i) for i, c in enumerate(cands)}
    n_states = [len(cands)]

    def new_state(c, parent=None):
        """A fresh search for candidate c. For a changed tile shape, the search
        starts at the parent's best placements: a small change of the shape
        changes the tiling only a little, so they are good guesses."""
        n_states[0] += 1
        st = SearchState(seed + 1000 + n_states[0])
        if parent is not None:
            top = sorted(states[id(parent)].top, key=lambda x: x[0])[:12]
            st.grid = [(p.theta, p.flip, p.u, p.v) for _, p in reversed(top)]
        states[id(c)] = st

    def elapsed():
        return time.time() - t0

    def evaluate(c, budget):
        """Continue the search of candidate c for `budget` seconds."""
        ts = time.time()
        count, placement, res, _ = search(
            shape, c.tiling, r=r, time_limit=budget, verbose=False, solver=solver,
            should_stop=stop, state=states[id(c)])
        fam = results[c.family]
        fam["seconds"] = round(fam["seconds"] + time.time() - ts, 2)
        improved = placement is not None and not math.isinf(count) and (
            fam["count"] is None or count < fam["count"])
        if improved:
            fam["count"] = int(count)
            fam["inside"] = res.n_inside
            fam["solution"] = solution_drawing(shape, c, placement, res, r)
        if improved and count < best["count"]:
            best.update(count=count, family=c.family)
            if verbose:
                print(f"  {elapsed():6.1f}s  new best: {count} tiles with {tf.FAMILIES[c.family].name}")
        phase = ("optimizing the leading tile shapes" if len(active) <= FINAL_CANDIDATES
                 and optimize_shapes else f"{len(active)} tile shapes in the running")
        info = {"family": c.family, "result": dict(fam),
                "progress": min(1.0, elapsed() / time_limit),
                "message": f"{phase} · best so far "
                           f"{best['count'] if best['family'] else '-'} tiles"}
        if best["family"]:
            info["best_family"] = best["family"]
        notify(info)

    def done():
        return stop() or best["count"] <= lb or elapsed() >= time_limit

    # Start with the first ("nicest") shape of every family, then the second
    # shapes, ..., so that every family is tried even with a short budget.
    rank, order = {}, []
    for c in cands:
        rank[c.family] = rank.get(c.family, -1) + 1
        order.append((rank[c.family], len(order), c))
    active = [c for _, _, c in sorted(order, key=lambda x: (x[0], x[1]))]
    position = {id(c): i for i, c in enumerate(active)}

    def rank(c):
        return (*states[id(c)].promise(), position.get(id(c), len(position)))

    # --- successive halving ---------------------------------------------------
    halving_end = HALVING_SHARE * time_limit if len(active) > FINAL_CANDIDATES else 0.0
    while not done() and len(active) > FINAL_CANDIDATES:
        rounds_left = max(1, math.ceil(math.log2(len(active) / FINAL_CANDIDATES)))
        budget = max(0.1, (halving_end - elapsed()) / (rounds_left * len(active)))
        for c in active:
            if done():
                break
            evaluate(c, min(budget, max(0.05, time_limit - elapsed())))
        keep = max(FINAL_CANDIDATES, math.ceil(len(active) / 2))
        active = sorted(active, key=rank)[:keep]

    # --- final round: continue the leaders, and optimize their tile shapes ---
    while not done():
        slice_ = max(0.5, min(4.0, (time_limit - elapsed()) / (6 * len(active))))
        for i, c in enumerate(list(active)):
            if done():
                break
            evaluate(c, min(slice_, max(0.05, time_limit - elapsed())))
            if not optimize_shapes or done():
                continue
            m = tf.mutate(c, r, rng, step=0.5 ** int(rng.integers(0, 3)))
            if m is None:                       # rigid family: just keep searching
                continue
            new_state(m, parent=c)
            results[m.family]["shapes"] += 1
            evaluate(m, min(slice_, max(0.05, time_limit - elapsed())))
            if rank(m) < rank(c):               # the changed shape does better
                active[i] = m
                if verbose:
                    print(f"  {elapsed():6.1f}s  {tf.FAMILIES[m.family].name}: better tile shape "
                          f"({states[id(m)].best[0]} vs {states[id(c)].best[0]})")

    if best["family"]:
        notify({"best_family": best["family"], "progress": 1.0,
                "message": "proven optimal (area lower bound reached)" if best["count"] <= lb
                else ("stopped" if stop() else "time limit reached")})
    return results, best["family"]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Find the tile family that covers a shape with the fewest tiles")
    ap.add_argument("config", help="JSON config with 'radius' and 'shape' (see min_tile_cover.py)")
    ap.add_argument("--time-limit", type=float, default=120.0, help="search time budget in seconds")
    ap.add_argument("--samples", type=int, default=4, help="tile shapes tried per family")
    ap.add_argument("--families", default="all", help="comma-separated keys, e.g. TRI,QUAD,P1,H1 (default all)")
    ap.add_argument("--no-force-inside", action="store_true",
                    help="do not automatically count the tiles that lie inside the shape")
    ap.add_argument("--no-gaps", action="store_true",
                    help="the chosen tiles must form solid patches (see min_tile_cover.py)")
    ap.add_argument("--no-shape-optimization", action="store_true",
                    help="only try the sampled tile shapes, do not change them")
    ap.add_argument("--plot", help="save a picture of the best solution (PNG)")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    r = float(cfg.get("radius", 1.0))
    shape = shape_from_config(cfg["shape"])
    fams = list(tf.FAMILIES) if args.families == "all" else args.families.split(",")
    unknown = [k for k in fams if k not in tf.FAMILIES]
    if unknown:
        ap.error(f"unknown families: {', '.join(unknown)} (choose from {', '.join(tf.FAMILIES)})")
    results, best = find_best_tile(shape, r, fams, time_limit=args.time_limit,
                                   samples_per_family=args.samples, verbose=True,
                                   force_inside=not args.no_force_inside, no_gaps=args.no_gaps,
                                   optimize_shapes=not args.no_shape_optimization)
    print("\n=== Results (fewest tiles first) ===")
    for k, v in sorted(results.items(), key=lambda kv: kv[1]["count"] or 1e9):
        count = v["count"] if v["count"] else "-"
        inside = f"{v['inside']} inside" if v["count"] else ""
        print(f"  {tf.FAMILIES[k].name:28s} {count:>4}  {inside:>10}  "
              f"({v['shapes']} tile shapes, {v['seconds']:.1f}s searched)")
    if best:
        b = results[best]
        print(f"\nBest tile: {tf.FAMILIES[best].name} with {b['count']} tiles "
              f"({b['inside']} inside the shape)")
        if args.plot:
            _plot_solution(args.plot, shape, b["solution"], tf.FAMILIES[best].name)
            print(f"Plot saved to {args.plot}")
    return 0


def _plot_solution(path, shape, sol, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Polygon as MplPolygon
    fig, ax = plt.subplots(figsize=(8, 8))
    for t in sol["tiles"]:
        color = "#e8913a" if t.get("inside") else "#f2c14e"
        ax.add_patch(MplPolygon(t["poly"], closed=True, fill=t["chosen"], alpha=0.45 if t["chosen"] else 1,
                                facecolor=color, edgecolor="#999", lw=0.6))
    draw_shape(ax, shape)
    for c in sol["centers"]:
        ax.add_patch(Circle(c, sol["r"], fill=False, edgecolor="#d1495b", lw=1.4, zorder=4))
    xmin, ymin, xmax, ymax = shape.bounds
    pad = 1.3 * sol["r"]
    ax.set_xlim(xmin - pad, xmax + pad)
    ax.set_ylim(ymin - pad, ymax + pad)
    ax.set_aspect("equal")
    ax.set_title(f"{title}: {len(sol['centers'])} tiles ({sol['n_inside']} inside the shape)")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
