# Min Tile Cover

Given a shape S and a disk radius r, cover S with as few disks of radius r as
possible. There are two cover types:

* **Tile cover**: tile the plane with copies of one convex tile, attach a disk
  of radius r to every tile (centred at the tile's centroid), and place S
  anywhere on the tiling (translated, rotated or reflected). **How few tiles'
  disks are needed to cover S, and which tile is best?**
* **Free disks**: no tiles. The disks may be placed anywhere.

In a tile cover, every tile that lies completely inside S is always counted:
its disk is part of the cover even where other disks already cover it. (This
can be switched off in the UI, or with `--no-force-inside` on the command
line.) An optional **no-gaps** mode also requires the chosen tiles to form
solid patches (see below).

Every candidate tile is scaled so that its farthest vertex is exactly r from
its centroid. Each tile then fits inside its own disk, so the disks always
cover the whole plane.

## Setup

Requires Python 3.10 or newer. The virtual environment lives **next to** the
project folder, not inside it:

```
zulti/
├── venv/              <- virtual environment
└── min-tile-cover/    <- this repository
```

Windows (PowerShell), run from the folder that contains `min-tile-cover`:

```powershell
python -m venv venv
venv\Scripts\pip install -r min-tile-cover\requirements.txt
```

macOS / Linux:

```bash
python3 -m venv venv
venv/bin/pip install -r min-tile-cover/requirements.txt
```

All commands below are run from inside `min-tile-cover`, so the interpreter is
`..\venv\Scripts\python` on Windows and `../venv/bin/python` on macOS / Linux.

## Interactive UI

```powershell
..\venv\Scripts\python app.py      # opens http://localhost:8000 (--port to change, --no-browser to not open it)
```

### Drawing the shape

The ribbon at the top holds the drawing tools as icons. Hover over an icon to
see its name and keyboard shortcut.

| Group | Tools (shortcut) |
|---|---|
| Draw | Pencil (P), Polygon (L) |
| Shapes | Rectangle (R), Circle (C), Ellipse (E), Regular polygon (G), Star (S), Ring (O), Half disk (H), Cross (X) |
| Combine | Replace (N), Add (A), Cut out (U) |
| Edit & view | Move corners (M), Undo (Ctrl+Z or Backspace), Clear (Delete), Snap to grid (Shift+S), Fit view (F) |

* **Pencil** draws lines. Lift the pencil and draw again as often as you like;
  the lines stay until **Clear** (Undo removes the last one). Every region
  enclosed by the lines is part of the shape, including loops formed by
  several lines that cross or touch. A loop drawn inside another loop makes a
  hole. A line end that comes within about 10 pixels of another line (or of
  its own start) snaps onto it, so loops close even if you miss slightly.
  Lines that enclose nothing are shown but ignored.
* **Polygon**: click the corners, then click the first corner again,
  double-click or press Enter.
* **Shapes** are drawn by dragging. When a shape has options (sides, points,
  inner radius, hole size, arm width), an extra *options* group appears at the
  end of the ribbon.
* **Move corners**: drag a corner to move it; double-click a corner to delete
  it. (Pencil lines cannot be edited.)
* **Combine**: **Replace** (the default) makes the next shape replace the
  shapes drawn so far, **Add** joins it, and **Cut out** removes it. For
  example: a rectangle, then *Cut out* a circle, gives a rectangle with a
  hole. Pencil lines follow the mode they were drawn in: regions of lines drawn
  in *Cut out* mode are cut away, and *Replace* never removes pencil lines.
  (In order: regions of the pencil lines, then the shapes in order, then the
  regions of the cut-out lines.)

Scroll to zoom, and Shift+drag or drag with the middle mouse button to pan.

### Running

1. Choose the **cover type**: *Tile cover* or *Free disks*.
2. Set the disk radius r and the search time. For tile covers, also set how
   many tile shapes to start with per family, whether tiles inside the shape
   are always counted, and whether the **no-gaps** rule applies. Then choose
   the tile families (all are selected by default; the small pictures show a
   typical tile, and the tooltips give each family's conditions).
3. Press **Find best tile** (or **Place disks**).

The results update live. In tile mode, click a row to see that family's best
cover. Orange tiles lie inside the shape, yellow tiles are the other chosen
tiles. The *Shapes* column says how many tile shapes of the family were
tried. The winner box says whether the result is proven optimal, i.e. whether
it matches the area lower bound ceil(area / (pi r^2)).

### The no-gaps rule (tile cover)

Tiles are neighbours when they share part of an edge (not just a corner).
With no-gaps on:

* an unused tile that overlaps the shape must be connected, through unused
  neighbours, to a tile outside the shape (outside its outline or inside one
  of its holes). So no unused tile can be enclosed by used tiles, for example
  an unused triangle between three used triangles. Tiles at the edge of the
  shape usually have an outside neighbour, so the rule mainly affects the
  inside;
* a used tile that lies completely inside the shape must share an edge with
  another used tile (no isolated tiles inside the shape).

## How the search works

**Tile cover.** For one placement of the tiling (rotation, reflection, shift),
the fewest disks are found exactly. This is a set-cover problem solved by
linear and integer programming (HiGHS, via scipy), and every cover is checked
against the real geometry. The no-gaps rules are extra constraints of the same
program: the simple case (an unused tile whose neighbours are all used) from
the start, larger enclosed gaps as cuts added when a solution has them. The
placements form a continuous space, so they are searched heuristically: a grid
first, then random placements and refinement around the best ones.

When several tile shapes are compared, every candidate gets a short search
first. The less promising half is then dropped, and the rest continue their
searches with more time, until three candidates are left (this takes half the
time). The other half alternates between continuing those three searches and
**optimizing their tile shapes**: a slightly changed tile of the same family
(angles and sides perturbed, then projected back onto the family's
conditions, and the tiling verified again) is tried, starting from its
parent's best placements, and replaces the parent when it does better. The
time budget is search time only; building the tilings (a few seconds, cached
while the server runs) comes before it.

**Free disks** (`free_cover.py`). Starts from the best placement of the
hexagonal disk lattice, then repeatedly tries to do with one disk less: one
disk is removed (or two are merged, or a fresh k-means start is used), and the
disks are moved to close the gap. Whether k disks cover S is decided exactly:
the covering radius (the largest distance from a point of S to its nearest
centre) is computed from the Voronoi cells of the centres clipped to S. The
disks are moved by a penalty optimization (L-BFGS) and by minimax steps, in
which every centre moves to the centre of the smallest circle around its
clipped cell (Welzl's algorithm), with over-relaxation. When this gets stuck,
the most redundant disk jumps to the farthest point. Every cover is also
checked with shapely.

Both cover types guarantee the cover for disks of radius r(1 + 1e-4) (a tiny
numerical tolerance).

## Tile families

Every convex polygon that tiles the plane by itself belongs to one of these families:

| Family | Conditions |
|---|---|
| Triangle | every triangle |
| Quadrilateral | every convex quadrilateral |
| Pentagon types 1-15 | Reinhardt 1918 (1-5), Kershner 1968 (6-8), James 1975 (10), Rice 1976-77 (9, 11-13), Stein 1985 (14), Mann-McLoud-Von Derau 2015 (15); Rao (2017) proved the list complete |
| Hexagon types 1-3 | Reinhardt 1918 |

No convex polygon with 7 or more sides tiles the plane.

Pentagon types 14 and 15 have a single fixed shape. Every other family
(including all triangles and all quadrilaterals) contains **infinitely many**
shapes, so the program starts with a few members (the "tile shapes per
family" setting) and then changes the best ones during the search; the
results report how many shapes were tried.

The **three hexagon types** are different families:

| Type | Conditions (vertices A-F, sides a = AB, b = BC, ...) | Tiling |
|---|---|---|
| 1 | B + C + D = 360°, a = d | tile and its half-turn |
| 2 | B + C + E = 360°, a = d, c = e | needs mirrored copies |
| 3 | B = D = F = 120°, a = b, c = d, e = f | three copies turned by 120° |

The regular hexagon satisfies all three, which made the types look identical.
Now only type 1 uses it; types 2 and 3 start from hexagons that belong to
their own type only, and no tile shape is ever tried twice (not even by two
different families).

Every tiling the program uses is checked before use: the tiles of one period
cell plus their translates must not overlap, and their total area must equal
the cell area, so they fill the plane exactly.

## Files

| File | Purpose |
|---|---|
| `app.py` | local web server for the UI (`static/index.html`) |
| `best_tile.py` | tile cover: search over all tile families (also usable from the command line) |
| `free_cover.py` | free disks cover (also usable from the command line) |
| `tile_families.py` | the tile families: conditions, sampling, mutation, tilings, verification |
| `min_tile_cover.py` | the core solver: minimum cover for one given tile or tiling; shapes and pencil regions |
| `examples/*.json` | example configs for the command-line tools |
| [`visuals/`](visuals/README.md) | standalone tile explorer and interactive demonstrations |

## Command line

```powershell
# one specific tile or tiling (see examples/)
..\venv\Scripts\python min_tile_cover.py examples\triangle_L.json --time-limit 30 --plot out.png

# try all tile families on a shape (only "radius" and "shape" are read from the config)
..\venv\Scripts\python best_tile.py examples\square_disk.json --time-limit 120 --plot best.png

# only some families, without forcing the tiles inside the shape, with the no-gaps rule
..\venv\Scripts\python best_tile.py examples\square_disk.json --families TRI,QUAD,H1 --no-force-inside --no-gaps

# only the sampled tile shapes (no tile-shape optimization)
..\venv\Scripts\python best_tile.py examples\square_disk.json --no-shape-optimization

# free disks
..\venv\Scripts\python free_cover.py examples\square_disk.json --time-limit 60 --plot free.png

# self-test: sample and verify every family's tiling
..\venv\Scripts\python tile_families.py
```

A config's shape can be a `"polygon"` (with optional `"holes"`), a `"circle"`,
or `"parts"`: shapes added or cut out in order, the same way the UI combines
them, plus optional pencil `"strokes"` (lines; the regions they enclose count):

```json
"shape": {"type": "parts",
  "parts": [
    {"op": "add", "rings": [[[0,0],[6,0],[6,4],[0,4]]]},
    {"op": "sub", "rings": [[[2,1],[4,1],[4,3],[2,3]]]}
  ],
  "strokes": [
    {"op": "add", "points": [[7,0],[9,0],[9,2]]},
    {"op": "add", "points": [[9,2],[7,2],[7,0]]}
  ]}
```

The docstring at the top of `min_tile_cover.py` describes all config fields.
