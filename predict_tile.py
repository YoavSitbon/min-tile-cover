"""Rank sampled tiles by a geometric cover bound, optionally checking the ranking."""

import argparse
from itertools import product
import math

import numpy as np
import shapely

import tile_families as tf
from min_tile_cover import Placement, load_config, search, shape_from_config, shape_parts


def boundary_areas(shape, radius):
    """Bracket the interior and all touching tiles using their maximum diameter."""
    # Sweeping this square along each boundary segment encloses every point
    # within two radii of the segment, including points near its endpoints.
    offsets = 2 * radius * np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]])
    bands = []
    for part in shape_parts(shape):
        for ring in (part.exterior, *part.interiors):
            points = np.asarray(ring.coords)[:, :2]
            ends = np.stack([points[:-1], points[1:]], axis=1)
            corners = (ends[:, :, None, :] + offsets).reshape(-1, 8, 2)
            bands.extend(shapely.convex_hull(shapely.multipoints(corners)))
    band = shapely.union_all(bands)
    return shape.difference(band).area, shape.union(band).area


def cover_bound(shape, candidate, radius):
    """Fewest intersecting tiles over a coarse grid of placements."""
    tiling = candidate.tiling
    x0, y0, x1, y1 = shape.bounds
    bbox = (x0 - radius, y0 - radius, x1 + radius, y1 + radius)
    origin = np.array(shape.centroid.coords[0])
    best = math.inf
    for angle, flip, u, v in product(range(0, 180, 30), (False, True),
                                     (0, 0.5), (0, 0.5)):
        placement = Placement(math.radians(angle), flip, u, v)
        shift = origin + placement.translation(tiling)
        _, indices = tiling.placed_items(placement.theta, flip, shift, bbox)
        vertices = tiling.placed_tile_array(placement.theta, flip, shift, indices)
        polygons = shapely.polygons(vertices)
        count = np.count_nonzero(shapely.intersects(shape, polygons))
        best = min(best, count)
    return int(best)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", help="Target shape and disk radius")
    parser.add_argument("--families", default="all", help="Comma-separated keys or all")
    parser.add_argument("--samples", type=int, default=1, help="Tiles per family")
    parser.add_argument("--area-bounds", action="store_true",
                        help="Predict from target size with fully interior tiles forced")
    parser.add_argument("--check-seconds", type=float, default=0,
                        help="Run the disk solver for this many seconds per candidate")
    args = parser.parse_args()
    config = load_config(args.config)
    shape = shape_from_config(config["shape"])
    radius = float(config.get("radius", 1))
    families = list(tf.FAMILIES) if args.families == "all" else args.families.split(",")
    if set(families) - tf.FAMILIES.keys():
        parser.error("Unknown family. Choose from " + ", ".join(tf.FAMILIES))
    if (not math.isfinite(radius) or radius <= 0 or args.samples < 1
            or not math.isfinite(args.check_seconds) or args.check_seconds < 0):
        parser.error("Radius and samples must be positive, check time finite and nonnegative")
    rows = []
    shapely.prepare(shape)
    if args.area_bounds:
        inner, outer = boundary_areas(shape, radius)
    for key in families:
        for i, tile in enumerate(tf.candidates(key, args.samples, radius), 1):
            if args.area_bounds:
                area = shapely.Polygon(tile.tile).area
                # Round outwards near integer boundaries to allow for floating point.
                lower = max(1, math.ceil(inner / area * (1 - 1e-9)))
                upper = math.floor(outer / area * (1 + 1e-9))
                rows.append((shape.area / area, f"{key}/{i}", tile, lower, upper))
                continue
            bound = cover_bound(shape, tile, radius)
            rows.append((bound, f"{key}/{i}", tile))
    if args.area_bounds:
        if not rows:
            parser.error("No sampled tiles available")
        cutoff = min(row[4] for row in rows)
        print("sample      area estimate     lower     upper   status")
        for estimate, label, tile, lower, upper in sorted(rows, key=lambda row: row[:2]):
            status = "ruled out" if lower > cutoff else "contender"
            if args.check_seconds and lower <= cutoff:
                count, _, _, _ = search(shape, tile.tiling, r=radius, verbose=False,
                                        time_limit=args.check_seconds)
                if math.isfinite(count):
                    status += f" (search found {int(count)})"
            print(f"{label:10} {estimate:13.1f} {lower:9} {upper:9}   {status}")
        return
    print("candidate   tile-cover bound   solver best")
    for bound, label, tile in sorted(rows, key=lambda row: row[:2]):
        checked = "-"
        if args.check_seconds:
            count, _, _, _ = search(shape, tile.tiling, r=radius, verbose=False,
                                    time_limit=args.check_seconds)
            checked = str(int(count)) if math.isfinite(count) else "no result"
        print(f"{label:10} {bound:17}   {checked}")


if __name__ == "__main__":
    main()
