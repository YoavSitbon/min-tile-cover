"use strict";

// Conditions and assembly recipes follow min-tile-cover/tile_families.py.
// Angles here are measured in half-turns. Lengths are relative to the mean edge.
const familyEquations = {
  RECT: ([A, B, C, D], [a, b, c, d]) => [A - .5, B - .5, C - .5, D - .5, a - c, b - d],
  P1: ([, B, C]) => [B + C - 1],
  P2: ([, B, , D], [a, b, c, d, e]) => [c - e, B + D - 1],
  P3: ([A, , C, D], [a, b, c, d, e]) => [a - b, d - c - e, A - 2 / 3, C - 2 / 3, D - 2 / 3],
  P4: ([, B, , D], [, b, c, d, e]) => [b - c, d - e, B - .5, D - .5],
  P5: ([A, , , D], [a, b, , d, e]) => [a - b, d - e, A - 1 / 3, D - 2 / 3],
  P6: ([, B, , D, E], [a, b, c, d, e]) => [a - d, a - e, b - c, B + D - 1, 2 * B - E],
  P7: ([, B, C, D, E], [, b, c, d, e]) => [b - c, b - d, b - e, B + 2 * E - 2, 2 * C + D - 2],
  P8: ([, B, C, D, E], [, b, c, d, e]) => [b - c, b - d, b - e, 2 * B + C - 2, D + 2 * E - 2],
  P9: ([A, , C, D, E], [, b, c, d, e]) => [b - c, b - d, b - e, 2 * A + C - 2, D + 2 * E - 2],
  P10: ([A, B, C, , E], [a, b, c, , e]) => [a - b, b - c - e, A - .5, B + E - 1, B + 2 * C - 2],
  P11: ([A, B, C, , E], [a, , c, d, e]) => [2 * a + c - d, d - e, A - .5, C + E - 1, 2 * B + C - 2],
  P12: ([A, B, C, , E], [a, , c, d, e]) => [2 * a - d, d - c - e, A - .5, C + E - 1, 2 * B + C - 2],
  P13: ([A, B, , D, E], [a, , , d, e]) => [d - 2 * a, d - 2 * e, B - .5, E - .5, 2 * A + D - 2],
  H1: ([, B, C, D], [a, , , d]) => [B + C + D - 2, a - d],
  H2: ([, B, C, , E], [a, , c, d, e]) => [B + C + E - 2, a - d, c - e],
  H3: ([, B, , D, , F], [a, b, c, d, e, f]) => [
    B - 2 / 3, D - 2 / 3, F - 2 / 3, a - b, c - d, e - f,
  ],
};

// Glue entries are [parent, source start, source end, target start, target end, reflect].
const familyAssemblies = {
  P1: [[], [0, 1, 0, 2]],
  P2: [[[0, 3, 4, 1, 2, true], [1, 0, 4, 4, 0], [2, 1, 2, 3, 4, true]], [0, 0, 0, 4]],
  P3: [[[0, 0, 4, 0, 1], [0, 2, 3, 2, 1]]],
  P4: [[[0, 4, 3, 2, 3]], [0, 4, 1, 2]],
  P5: [[[0, 0, 4, 0, 1], [0, 1, 0, 4, 0]], [1, 1, 2, 4]],
  P6: [[[0, 2, 1, 0, 1]], [1, 3, 1, 4]],
  P7: [[[0, 3, 4, 0, 1, true], [0, 4, 3, 1, 2], [1, 4, 3, 1, 2]], [1, 2, 3, 2]],
  P8: [[[0, 2, 1, 0, 1], [0, 2, 3, 3, 4, true], [1, 3, 4, 2, 3, true]], [3, 1, 3, 2]],
  P9: [[[0, 2, 1, 0, 1], [0, 3, 4, 2, 3, true], [1, 2, 3, 3, 4, true]], [0, 3, 0, 4]],
  P10: [[[0, 2, 1, 1, 0, true], [0, 3, 4, 0, 1, true]], [0, 0, 2, 2]],
  P11: [[[0, 0, 1, 0, 1, true], [0, 4, 3, 2, 3], [1, 4, 0, 3, 2]], [0, 3, 0, 4]],
  P12: [[[0, 0, 1, 0, 1, true], [0, 3, 4, 3, 2], [1, 4, 0, 3, 2]], [0, 3, 0, 4]],
  P13: [[[0, 0, 1, 0, 1, true], [0, 0, 4, 3, 4], [1, 4, 3, 4, 0]], [1, 2, 1, 3]],
  H1: [[], [0, 0, 0, 5]],
  H2: [[[0, 3, 4, 0, 1, true]], [1, 1, 1, 2]],
  H3: [[[0, 2, 1, 0, 1], [0, 1, 0, 1, 2]]],
};

const fixedAngles = {
  RECT: [0, 1, 2, 3], P3: [0, 2, 3], P4: [1, 3], P5: [0, 3],
  P10: [0], P11: [0], P12: [0], P13: [1, 4], H3: [1, 3, 5],
};
const rigidFamily = family => family === "P14" || family === "P15";
const innerProduct = (a, b) => a.reduce((total, value, i) => total + value * b[i], 0);

function shapeParameters(tile) {
  const edges = tile.map((point, i) => subtract(tile[(i + 1) % tile.length], point));
  const lengths = edges.map(edge => Math.hypot(...edge));
  const mean = lengths.reduce((a, b) => a + b, 0) / lengths.length;
  const angles = edges.map((edge, i) => {
    const previous = edges[(i + edges.length - 1) % edges.length];
    return 1 - Math.atan2(Math.abs(cross(previous, edge)), innerProduct(previous, edge)) / Math.PI;
  });
  return [...angles, ...lengths.map(length => length / mean)];
}

function polygonEdges(angles, lengths, heading = 0, winding = 1) {
  return lengths.map((length, i) => {
    const edge = [length * Math.cos(heading), length * Math.sin(heading)];
    heading += winding * Math.PI * (1 - angles[(i + 1) % angles.length]);
    return edge;
  });
}

function shapeResiduals(family, values) {
  const n = values.length / 2;
  const angles = values.slice(0, n);
  const lengths = values.slice(n);
  const closure = polygonEdges(angles, lengths).reduce(sum, [0, 0]);
  const namedLengths = n === 5 ? [lengths.at(-1), ...lengths.slice(0, -1)] : lengths;
  return [
    angles.reduce((a, b) => a + b, 0) - (n - 2),
    lengths.reduce((a, b) => a + b, 0) - n,
    ...closure,
    ...(familyEquations[family]?.(angles, namedLengths) ?? []),
  ];
}

function validParameters(values) {
  const n = values.length / 2;
  return values.every((value, i) => Number.isFinite(value) &&
    (i < n ? value > .0001 && value < .9999 : value > .0001));
}

// Compute a minimum-length linear correction using independent constraint rows.
function linearCorrection(rows, residuals, dimensions) {
  const orthogonal = [];
  const correction = Array(dimensions).fill(0);
  rows.forEach((row, i) => {
    for (const basis of orthogonal) {
      const component = innerProduct(row, basis);
      row = row.map((value, j) => value - component * basis[j]);
    }
    const norm = Math.hypot(...row);
    if (norm < 1e-7) return;
    const basis = row.map(value => value / norm);
    const adjustment = (-residuals[i] - innerProduct(rows[i], correction)) / norm;
    correction.forEach((value, j) => { correction[j] = value + adjustment * basis[j]; });
    orthogonal.push(basis);
  });
  return correction;
}

function fitParameters(family, start, edits) {
  const residuals = values => [
    ...edits.map(([index, value]) => values[index] - value),
    ...shapeResiduals(family, values),
  ];
  let values = [...start];
  let residual = residuals(values);
  for (let iteration = 0; iteration < 64; iteration++) {
    const error = Math.hypot(...residual);
    if (error < 2e-10) return values;
    const columns = values.map((_, i) => {
      const up = [...values];
      const down = [...values];
      up[i] += 1e-5;
      down[i] -= 1e-5;
      const below = residuals(down);
      return residuals(up).map((value, j) => (value - below[j]) / 2e-5);
    });
    const rows = residual.map((_, i) => columns.map(column => column[i]));
    const correction = linearCorrection(rows, residual, values.length);
    let accepted = false;
    for (let step = 1; step >= 1 / 1024; step /= 2) {
      const next = values.map((value, i) => value + step * correction[i]);
      if (!validParameters(next)) continue;
      const trial = residuals(next);
      if (Math.hypot(...trial) >= error) continue;
      values = next;
      residual = trial;
      accepted = true;
      break;
    }
    if (!accepted) break;
  }
  return null;
}

function editedVertices(family, original, edits) {
  const start = shapeParameters(original);
  let values = fitParameters(family, start, edits);
  if (!values) {
    values = start;
    // Smaller steps can reach valid shapes when the direct correction stalls.
    for (let step = 1; step <= 16; step++) {
      const intermediate = edits.map(([index, target]) => [index, start[index] + (target - start[index]) * step / 16]);
      values = fitParameters(family, values, intermediate);
      if (!values) return null;
    }
  }
  const n = original.length;
  const heading = Math.atan2(...subtract(original[1], original[0]).reverse());
  const mean = original.reduce((length, point, i) => length + Math.hypot(...subtract(original[(i + 1) % n], point)), 0) / n;
  let vertex = original[0];
  return polygonEdges(values.slice(0, n), values.slice(n), heading, Math.sign(polygonArea(original))).map(edge => {
    const point = vertex;
    vertex = sum(vertex, edge.map(component => component * mean));
    return point;
  });
}

function assembleFamilyTile(family, tile) {
  const [glues, turn] = familyAssemblies[family];
  const tiles = [tile];
  const mirrors = [false];
  for (const [parent, u, v, x, y, reflect] of glues) {
    const target = tiles[parent];
    const direction = subtract(tile[v], tile[u]);
    const goal = subtract(target[y], target[x]);
    const mirrored = Boolean(reflect) !== mirrors[parent];
    mirrors.push(mirrored);
    const angle = Math.atan2(goal[1], goal[0]) - (mirrored ? -1 : 1) * Math.atan2(direction[1], direction[0]);
    const cos = Math.cos(angle);
    const sin = Math.sin(angle);
    tiles.push(tile.map(point => {
      const [dx, dy] = subtract(point, tile[u]);
      const height = mirrored ? -dy : dy;
      return sum(target[x], [dx * cos - height * sin, dx * sin + height * cos]);
    }));
  }
  if (turn) {
    const [a, i, b, j] = turn;
    const pivot = sum(tiles[a][i], tiles[b][j]);
    tiles.push(...tiles.map(copy => copy.map(point => subtract(pivot, point))));
  }
  return tiles;
}

function validPeriodicCell(cell) {
  const { tiles, basis } = cell;
  const area = tiles.reduce((total, tile) => total + Math.abs(polygonArea(tile)), 0);
  const det = Math.abs(cross(...basis));
  if (!(area > 0 && Math.abs(det - area) < 2e-7 * area)) return false;
  const polys = tiles.map(tile => polygonArea(tile) > 0 ? tile : [...tile].reverse());
  const boxes = polys.map(bounds);
  const [a, b] = basis;
  const [minI, minJ, maxI, maxJ] = bounds(tiles.flat().map(point =>
    [cross(point, b) / det, cross(a, point) / det]));
  const spanI = Math.ceil(maxI - minI);
  const spanJ = Math.ceil(maxJ - minJ);
  const [[ax, ay], [bx, by]] = basis;
  for (let i = -spanI; i <= spanI; i++) {
    for (let j = -spanJ; j <= spanJ; j++) {
      const shift = [i * ax + j * bx, i * ay + j * by];
      for (let k = 0; k < polys.length; k++) {
        const [left, top, right, bottom] = boxes[k];
        const box = [left + shift[0], top + shift[1], right + shift[0], bottom + shift[1]];
        const translated = polys[k].map(point => sum(point, shift));
        for (let m = i === 0 && j === 0 ? k + 1 : 0; m < polys.length; m++) {
          if (overlaps(box, boxes[m]) && clipArea(translated, polys[m]) > 1e-8 * area) return false;
        }
      }
    }
  }
  return true;
}

function assembleEditedCell(family, tile, original) {
  if (family === "TRI" || family === "QUAD") return freePolygonCell(tile);
  if (family === "RECT") {
    return { tiles: [tile], basis: [subtract(tile[1], tile[0]), subtract(tile[3], tile[0])] };
  }
  const tiles = assembleFamilyTile(family, tile);
  const points = tiles.flat();
  const source = original.tiles.flat();
  const known = original.basis.map(vector => {
    const matches = new Map();
    source.forEach((a, i) => source.forEach((b, j) => {
      if (Math.hypot(...subtract(subtract(b, a), vector)) > 1e-7) return;
      const difference = subtract(points[j], points[i]);
      matches.set(difference.map(value => value.toFixed(8)).join(","), difference);
    }));
    return [...matches.values()];
  });
  for (const a of known[0]) {
    for (const b of known[1]) {
      const cell = { tiles, basis: [a, b] };
      if (validPeriodicCell(cell)) return cell;
    }
  }
  // A different lattice basis may be needed when a special starting shape
  // has coincident vertices that separate under deformation.
  const vectors = new Map();
  points.forEach(a => points.forEach(b => {
    const difference = subtract(b, a);
    if (difference[0] < -1e-8 || (Math.abs(difference[0]) < 1e-8 && difference[1] < 1e-8)) return;
    vectors.set(difference.map(value => value.toFixed(8)).join(","), difference);
  }));
  const candidates = [...vectors.values()].sort((a, b) => squaredLength(a) - squaredLength(b));
  for (let i = 0; i < candidates.length; i++) {
    for (let j = i + 1; j < candidates.length; j++) {
      const cell = { tiles, basis: [candidates[i], candidates[j]] };
      if (validPeriodicCell(cell)) return cell;
    }
  }
  return null;
}
