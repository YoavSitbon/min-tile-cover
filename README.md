# Min Tile Cover

Given a shape S and a disk radius r: tile the plane with copies of one convex
tile, attach a disk of radius r to every tile (centred at the tile's
centroid), and place S anywhere on the tiling (translated, rotated or
reflected). **How few tiles' disks are needed to cover S, and which tile is best?**

Every candidate tile is scaled so that its farthest vertex is exactly r from
its centroid. Each tile then fits inside its own disk, so the disks always
cover the whole plane.

## Setup

Requires Python 3.10 or newer.

```bash
git clone https://github.com/YoavSitbon/min-tile-cover.git
cd min-tile-cover
python3 -m venv venv
venv/bin/pip install -r requirements.txt      # Windows: venv\Scripts\pip install -r requirements.txt
```

## Interactive UI

```bash
venv/bin/python app.py            # opens http://localhost:8000 (use --port to change, --no-browser to not open it)
```

1. Draw the shape: **Polygon** (click the vertices, then click the first one
   again or press Enter), **Rectangle** or **Circle** (drag). **Move vertices**
   lets you adjust it. Scroll to zoom, Shift+drag to pan.
2. Set the disk radius r, the time budget and how many tile shapes to try per family.
3. Choose the tile families (all are selected by default) and press **Find best tile**.

The results table updates live. Click a row to see that family's best cover.
The winner box says whether the result is proven optimal, i.e. whether it
matches the area lower bound ceil(area / (pi r^2)).

## Tile families

Every convex polygon that tiles the plane by itself belongs to one of these families:

| Family | Conditions |
|---|---|
| Triangle | every triangle |
| Quadrilateral | every convex quadrilateral |
| Pentagon types 1-15 | Reinhardt 1918 (1-5), Kershner 1968 (6-8), James 1975 (10), Rice 1976-77 (9, 11-13), Stein 1985 (14), Mann-McLoud-Von Derau 2015 (15); Rao (2017) proved the list complete |
| Hexagon types 1-3 | Reinhardt 1918 |

No convex polygon with 7 or more sides tiles the plane. Types 14 and 15 have a
single fixed shape. Every other family has free parameters, so the program
samples several random members of it.

Every tiling the program uses is checked before use: the tiles of one period
cell plus their translates must not overlap, and their total area must equal
the cell area, so they fill the plane exactly.

## Files

| File | Purpose |
|---|---|
| `app.py` | local web server for the UI (`static/index.html`) |
| `best_tile.py` | search over all tile families (also usable from the command line) |
| `tile_families.py` | the tile families: conditions, random sampling, tilings, verification |
| `min_tile_cover.py` | the core solver: minimum cover for one given tile or tiling |
| `examples/*.json` | example configs for the command-line tools |

## Command line

```bash
# one specific tile or tiling (see examples/)
venv/bin/python min_tile_cover.py examples/triangle_L.json --time-limit 30 --plot out.png

# try all tile families on a shape (only "radius" and "shape" are read from the config)
venv/bin/python best_tile.py examples/square_disk.json --time-limit 120 --plot best.png

# self-test: sample and verify every family's tiling
venv/bin/python tile_families.py
```
