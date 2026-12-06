"""Test full shared chords for infinite chains in the explorer's periodic tilings."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import Polygon


def catalog():
    source = (Path(__file__).parent / "visuals/tile-explorer-patterns.js").read_text(encoding="utf-8")
    return json.loads(source.split("const tileExplorerPatterns = ", 1)[1].strip().rstrip(";"))


def contact_edges(tile, tol=1e-7):
    polygon = Polygon(tile)
    center = np.array(shapely.minimum_bounding_circle(polygon).centroid.coords[0])
    radius = shapely.minimum_bounding_radius(polygon)
    on = np.abs(np.linalg.norm(tile - center, axis=1) / radius - 1) <= tol
    short = np.linalg.norm(np.roll(tile, -1, axis=0) - tile, axis=1) / radius < 1 - tol
    return on & np.roll(on, -1) & short


def matching_edges(tiles, basis, tol=1e-7):
    """Find full-edge matches modulo translation, including reflected tiles."""
    inv = np.linalg.inv(basis)
    records = [(k, i, a, tile[(i + 1) % len(tile)]) for k, tile in enumerate(tiles)
               for i, a in enumerate(tile)]
    matches = []
    for (k, i, a, b), (m, j, c, d) in itertools.combinations(records, 2):
        for start, end in ((c, d), (d, c)):
            shift = np.rint((a - start) @ inv).astype(int)
            if max(np.linalg.norm(a - start - shift @ basis),
                   np.linalg.norm(b - end - shift @ basis)) <= tol:
                matches.append((k, i, m, j, tuple(map(int, shift))))
                break
    return matches


def winding(matches, masks):
    """Nonzero lattice offsets of closed walks generate all period displacements."""
    graph = [[] for _ in masks]
    for k, i, m, j, (x, y) in matches:
        if masks[k][i] and masks[m][j]:
            graph[k].append((m, x, y))
            graph[m].append((k, -x, -y))
    positions = {}
    periods = set()
    for root in range(len(graph)):
        if root in positions:
            continue
        positions[root] = (0, 0)
        stack = [root]
        while stack:
            k = stack.pop()
            for m, dx, dy in graph[k]:
                p = (positions[k][0] + dx, positions[k][1] + dy)
                if m not in positions:
                    positions[m] = p
                    stack.append(m)
                elif p != positions[m]:
                    v = (p[0] - positions[m][0], p[1] - positions[m][1])
                    periods.add(max(v, (-v[0], -v[1])))
    return sorted(periods)


def check(cell, tol=1e-7):
    tiles = np.asarray(cell["tiles"])
    basis = np.asarray(cell["basis"])
    masks = [contact_edges(tile, tol) for tile in tiles]
    scale = shapely.minimum_bounding_radius(Polygon(tiles[0]))
    return winding(matching_edges(tiles, basis, tol * scale), masks)


def minimal_masks(cell):
    """Minimal sets of eligible sides sufficient for this edge-matching pattern.

    Requires identical vertex indexing on each isometric copy, as in the catalog.
    Geometry still determines whether a tile can realize a particular mask.
    """
    tiles = np.asarray(cell["tiles"])
    n = len(tiles[0])
    matches = matching_edges(tiles, np.asarray(cell["basis"]))
    minimal = []
    for size in range(2, n + 1):
        for sides in itertools.combinations(range(n), size):
            if any(set(previous).issubset(sides) for previous in minimal):
                continue
            if winding(matches, [[i in sides for i in range(n)]] * len(tiles)):
                minimal.append(sides)
    return minimal


def constructed_examples():
    """Yield the family membership, tile in recipe order, and verified period cell."""
    import tile_families as tf
    from scipy.optimize import brentq

    a, b, t = np.sqrt(15) / 4, .25, .75
    house = np.array([[-a, -b], [a, -b], [a, b], [0, t], [-a, b]])
    hexagon = np.insert(house, 1, [0, -t], axis=0)
    s = np.sqrt(2) - 1
    h = np.sqrt(3) / 2
    type5 = np.array([[0, 0], [1, 0], [.5, h], [.5-s, h], [.5-1.5*s, h*(1-s)]])
    def sine(degrees):
        return np.sin(np.deg2rad(degrees))

    # A,B,C,E on the unit circle; CD parallel to AB and equal in length to EA.
    # The signed cross product fixing angle E at 92 degrees changes sign here.
    delta = brentq(lambda d: sine(d/2)*sine(148.5+d/2) - sine(88+d/2)*sine(176), 20, 30)
    angles = np.deg2rad([0, 121, 176, -delta])
    A, B, C, E = np.column_stack((np.cos(angles), np.sin(angles)))
    D = C - np.linalg.norm(E-A)*(B-A)/np.linalg.norm(B-A)
    type2 = np.array([A, B, C, D, E])
    a = .1
    b = np.sqrt(1-a*a)
    zigzag = np.array([[-a, -b], [a, -b], [a, b], [0, 1], [-a, b]])
    # Membership order can differ from the order needed for the tiling recipe.
    for label, family, recipe, tile, order in [
        ("pentagon strip", "P1", "P1", np.roll(house, 1, axis=0), range(5)),
        ("pentagon zigzag", "P1", "P1", np.roll(zigzag, 1, axis=0), range(5)),
        ("type 2 in type 1 arrangement", "P2", "P1", type2, [1, 2, 3, 4, 0]),
        ("type 5 in type 1 arrangement", "P5", "P1", type5, [1, 0, 4, 3, 2]),
        ("hexagon strip", "H1", "H1", hexagon, range(6)),
        ("type 2 hexagon strip", "H2", "H2", np.roll(hexagon, 1, axis=0), range(6)),
    ]:
        for key, polygon in [(family, tile[list(order)]), (recipe, tile)]:
            params = np.concatenate(tf.polygon_params(polygon))
            named = tf._named(params, len(polygon))
            if any(abs(f(*named)) > 1e-7 for f in tf.FAMILIES[key].constraints):
                raise ValueError(f"Failed family constraints for {label}")
        tiling = tf.FAMILIES[recipe].tiling(tile)
        if tiling is None:
            raise ValueError(f"Failed tiling verification for {label}")
        yield label, {"tiles": tiling.tiles, "basis": tiling.lattice}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-sets", action="store_true", help="List minimal masks for each catalog arrangement (AB=0, BC=1, etc.).")
    parser.add_argument("--cell", type=Path, help="Test a JSON period cell with tiles and basis arrays.")
    args = parser.parse_args()
    if args.cell:
        print(check(json.loads(args.cell.read_text(encoding="utf-8"))))
        raise SystemExit
    for family, cells in catalog().items():
        hits = [(i, check(cell)) for i, cell in enumerate(cells, 1)]
        print(f"{family:3}  {len(cells)} tested   infinite: {[(i, v) for i, v in hits if v]}")
        if args.edge_sets:
            for i, cell in enumerate(cells, 1):
                print(f"  variant {i}: {minimal_masks(cell)}")
    for name, cell in constructed_examples():
        periods = check(cell)
        if not periods:
            raise ValueError(f"Missing infinite chain for {name}")
        print(f"{name}: {periods}")
