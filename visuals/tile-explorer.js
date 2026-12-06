"use strict";

const ui = Object.fromEntries([...document.querySelectorAll("[id]")].map(element => [element.id, element]));
const configurations = new Map();
const picksByPattern = new Map();
const editedCells = new Map();
const pinsByPattern = new Map();
const compact = new Intl.NumberFormat("en", { maximumFractionDigits: 2 });
const areaFormat = new Intl.NumberFormat("en", { minimumFractionDigits: 2, maximumFractionDigits: 2 });
const subtract = ([x, y], [a, b]) => [x - a, y - b];
const sum = ([x, y], [a, b]) => [x + a, y + b];
const cross = ([x, y], [a, b]) => x * b - y * a;

function polygonArea(points) {
  return points.reduce((area, point, i) => area + cross(point, points[(i + 1) % points.length]), 0) / 2;
}

function centroid(points) {
  let x = 0;
  let y = 0;
  let weight = 0;
  points.forEach((point, i) => {
    const next = points[(i + 1) % points.length];
    const product = cross(point, next);
    x += (point[0] + next[0]) * product;
    y += (point[1] + next[1]) * product;
    weight += product;
  });
  return [x / (3 * weight), y / (3 * weight)];
}

function squaredLength([x, y]) {
  return x * x + y * y;
}

function enclosingCircle(points) {
  // The smallest enclosing circle is supported by two or three vertices.
  let best = { center: points[0], radius2: Infinity };
  function consider(center, boundaryPoint) {
    const radius2 = squaredLength(subtract(boundaryPoint, center));
    if (radius2 >= best.radius2) return;
    const farthest2 = Math.max(...points.map(point => squaredLength(subtract(point, center))));
    if (farthest2 < best.radius2 && farthest2 <= radius2 * (1 + 1e-12)) {
      best = { center, radius2: farthest2 };
    }
  }
  for (let i = 0; i < points.length; i++) {
    const a = points[i];
    for (let j = i + 1; j < points.length; j++) {
      const b = points[j];
      consider([(a[0] + b[0]) / 2, (a[1] + b[1]) / 2], a);
      const u = subtract(b, a);
      const u2 = squaredLength(u);
      for (let k = j + 1; k < points.length; k++) {
        const v = subtract(points[k], a);
        const determinant = 2 * cross(u, v);
        const v2 = squaredLength(v);
        if (Math.abs(determinant) <= 1e-12 * Math.sqrt(u2 * v2)) continue;
        consider(sum(a, [(v[1] * u2 - u[1] * v2) / determinant, (u[0] * v2 - v[0] * u2) / determinant]), a);
      }
    }
  }
  return { center: best.center, radius: Math.sqrt(best.radius2) };
}

// Same half-turn construction as tiling_from_tile in min_tile_cover.py.
function freePolygonCell(tile) {
  const [a, b, c, d] = tile;
  const pivot = sum(a, b);
  return {
    basis: [subtract(a, c), subtract(b, d ?? a)],
    tiles: [tile, tile.map(vertex => subtract(pivot, vertex))],
  };
}

function startingCell(family, options) {
  if (family === "TRI") {
    return freePolygonCell([[0, 0], [2, 0], [options.apex, -options.rise]]);
  }
  if (family === "RECT") {
    const w = options.stretch;
    return { basis: [[w, 0], [0, 1]], tiles: [[[0, 0], [w, 0], [w, 1], [0, 1]]] };
  }
  if (family === "QUAD") {
    return freePolygonCell([[0, 0], [2, 0], [2 + options.right, -1.4], [options.left, -options.rise]]);
  }
  return tileExplorerPatterns[family][options.variant ?? 0];
}

// A common affine edit preserves congruence for copies related by half-turns.
const affineFamilies = new Set(["TRI", "QUAD", "P1", "H1"]);

function deformCell(cell, family, { stretch, slant }, inverse = false) {
  if (!affineFamilies.has(family) || (stretch === 1 && slant === 0)) return cell;
  const transform = inverse
    ? ([x, y]) => [(x - y * slant) / stretch, y]
    : ([x, y]) => [x * stretch + y * slant, y];
  return { basis: cell.basis.map(transform), tiles: cell.tiles.map(tile => tile.map(transform)) };
}

function patternKey(family = ui.family.value, options = configurations.get(family)) {
  return `${family}:${options?.variant ?? 0}`;
}

function currentCell(family, options) {
  const base = editedCells.get(patternKey(family, options)) ?? startingCell(family, options);
  return deformCell(base, family, options);
}

function makeCell(family, options) {
  const { tiles, basis } = currentCell(family, options);
  const origin = centroid(tiles[0]);
  const circles = tiles.map(enclosingCircle);
  const angle = options.rotation * Math.PI / 180;
  const scale = options.radius / circles[0].radius;
  const cos = Math.cos(angle) * scale;
  const sin = Math.sin(angle) * scale;
  const place = ([x, y]) => [cos * x - sin * y, sin * x + cos * y];
  return {
    basis: basis.map(place),
    tiles: tiles.map(tile => tile.map(point => place(subtract(point, origin)))),
    circles: circles.map(circle => ({
      center: place(subtract(circle.center, origin)),
      radius: circle.radius * scale,
    })),
  };
}

function controlsFor(family) {
  const controls = [];
  const variants = tileExplorerPatterns[family]?.length ?? 0;
  if (variants > 1) controls.push(["variant", "Shape variant", 0, variants - 1, 1, 0, value => `${value + 1} / ${variants}`]);
  if (family === "TRI") {
    controls.push(["apex", "Apex position", 0, 2, .05, 1, value => `${Math.round(value * 50)}%`]);
    controls.push(["rise", "Height / base", .45, 2.8, .01, 1.73, value => compact.format(value / 2)]);
  }
  if (family === "QUAD") {
    controls.push(["left", "Top left offset", -.5, .5, .05, -.2]);
    controls.push(["right", "Top right offset", -.5, .5, .05, .3]);
    controls.push(["rise", "Top left height", .85, 1.95, .05, 1.15]);
  }
  if (family === "RECT" || affineFamilies.has(family)) {
    controls.push(["stretch", family === "RECT" ? "Width / height" : "Horizontal stretch", .45, 3, .05, family === "RECT" ? 1.7 : 1, value => `${compact.format(value)}×`]);
  }
  if (affineFamilies.has(family)) controls.push(["slant", "Shear", -.6, .6, .05, 0]);
  controls.push(["radius", "Disk radius", .65, 2, .05, 1]);
  controls.push(["rotation", "Rotation", -180, 180, 1, 0, value => `${value}°`]);
  return controls;
}

function buildControls() {
  const family = ui.family.value;
  const controls = controlsFor(family);
  if (!configurations.has(family)) {
    configurations.set(family, Object.fromEntries(controls.map(([id, , , , , initial]) => [id, initial])));
  }
  const options = configurations.get(family);
  ui.sliders.replaceChildren();
  controls.forEach(([id, name, min, max, step, , format = value => compact.format(value)]) => {
    const row = document.createElement("div");
    row.className = "control";
    const top = document.createElement("div");
    top.className = "control-top";
    const label = document.createElement("label");
    label.htmlFor = `tile-${id}`;
    label.textContent = name;
    const input = document.createElement("input");
    Object.assign(input, { id: label.htmlFor, type: "range", min, max, step, value: options[id] });
    const output = document.createElement("output");
    output.htmlFor.add(input.id);
    output.textContent = format(options[id]);
    input.addEventListener("input", () => {
      options[id] = input.valueAsNumber;
      output.textContent = format(options[id]);
      if (isBasicShapeControl(id) || id === "variant") buildGeometryControls();
      workspaceChanged();
    });
    top.append(label, output);
    row.append(top, input);
    ui.sliders.append(row);
  });
  const count = tileExplorerPatterns[family]?.length;
  ui["family-note"].textContent = count === 1
    ? "This type has one shape. Adjust its size or rotation."
    : count > 1 ? "Shape variants are verified examples from this family." : "";
  ui["family-note"].hidden = !count;
  buildGeometryControls();
  requestRender();
}

const vertexLetters = "ABCDEF";
const isBasicShapeControl = id => !["variant", "radius", "rotation"].includes(id);

function buildGeometryControls() {
  const family = ui.family.value;
  const options = configurations.get(family);
  const custom = editedCells.has(patternKey(family, options));
  const lockedControls = new Set(controlsFor(family).map(([id]) => id).filter(id =>
    custom && isBasicShapeControl(id) &&
    !(affineFamilies.has(family) && (id === "stretch" || id === "slant"))
  ));
  const pins = pinsByPattern.get(patternKey(family, options)) ?? new Set();
  const rigid = rigidFamily(family);
  const fields = ui["geometry-fields"];
  for (const input of ui.sliders.querySelectorAll("input")) {
    input.disabled = lockedControls.has(input.id.slice(5));
  }
  ui["geometry-reset"].disabled = !custom;
  ui["geometry-apply"].disabled = rigid;
  ui["geometry-status"].textContent = "";
  ui["geometry-help"].textContent = rigid
    ? "This family has one shape. You can change its disk radius and rotation above."
    : "Edit one or more values and check the boxes for values you want to keep fixed. Side lengths are relative to the mean side length." +
      (lockedControls.size ? " Reset geometry to re-enable the shape sliders that are disabled." : "");
  fields.replaceChildren();
  for (const heading of ["Angle (°)", "Side length"]) {
    const title = document.createElement("h3");
    title.textContent = heading;
    fields.append(title);
  }
  const tile = currentCell(family, options).tiles[0];
  const values = shapeParameters(tile);
  for (let i = 0; i < tile.length; i++) {
    for (const angle of [true, false]) {
      const index = angle ? i : i + tile.length;
      const name = angle ? vertexLetters[i] : vertexLetters[i] + vertexLetters[(i + 1) % tile.length];
      const field = document.createElement("div");
      field.className = "geometry-field";
      const label = document.createElement("label");
      label.textContent = name;
      label.htmlFor = `parameter-${index}`;
      const input = document.createElement("input");
      input.id = label.htmlFor;
      input.type = "number";
      input.step = "any";
      input.required = true;
      input.min = .0001;
      input.max = angle ? 179.9999 : tile.length;
      input.defaultValue = Number((values[index] * (angle ? 180 : 1)).toFixed(angle ? 6 : 8));
      input.readOnly = rigid || (angle && Boolean(fixedAngles[family]?.includes(i)));
      input.dataset.parameter = index;
      input.setAttribute("aria-label", `${angle ? "Angle" : "Side"} ${name}`);
      field.append(label, input);
      if (!input.readOnly) {
        const pin = document.createElement("input");
        pin.type = "checkbox";
        pin.checked = pins.has(index);
        pin.title = `Pin ${angle ? "angle" : "side"} ${name}`;
        pin.setAttribute("aria-label", pin.title);
        pin.addEventListener("change", () => {
          if (pin.checked) pins.add(index);
          else pins.delete(index);
          pinsByPattern.set(patternKey(), pins);
          saveWorkspace();
        });
        field.append(pin);
      }
      fields.append(field);
    }
  }
}

ui["geometry-form"].addEventListener("submit", event => {
  event.preventDefault();
  const family = ui.family.value;
  if (rigidFamily(family)) return;
  const options = configurations.get(family);
  const original = currentCell(family, options);
  const n = original.tiles[0].length;
  const inputs = [...ui["geometry-fields"].querySelectorAll("input[data-parameter]")]
    .filter(input => !input.readOnly);
  const changes = inputs.filter(input => input.value !== input.defaultValue);
  if (!changes.length) {
    ui["geometry-status"].textContent = "Change an angle or side length first.";
    return;
  }
  const edits = new Map(changes.map(input => {
    const i = Number(input.dataset.parameter);
    return [i, input.valueAsNumber / (i < n ? 180 : 1)];
  }));
  const originalValues = shapeParameters(original.tiles[0]);
  for (const index of pinsByPattern.get(patternKey()) ?? []) {
    if (!edits.has(index) && index < originalValues.length) edits.set(index, originalValues[index]);
  }
  const tile = editedVertices(family, original.tiles[0], [...edits]);
  const cell = tile && assembleEditedCell(family, tile, original);
  if (!cell || !validPeriodicCell(cell)) {
    ui["geometry-status"].textContent = "No valid tiling found for those values. Try a smaller change or edit fewer values together.";
    return;
  }
  editedCells.set(patternKey(family, options), deformCell(cell, family, options, true));
  buildGeometryControls();
  ui["geometry-status"].textContent = "Geometry updated.";
  workspaceChanged();
});

ui["geometry-reset"].addEventListener("click", () => {
  editedCells.delete(patternKey());
  pinsByPattern.delete(patternKey());
  buildGeometryControls();
  workspaceChanged();
});

const presetStorageKey = "tile-explorer.presets.v1";
const workspaceStorageKey = "tile-explorer.workspace.v1";
const families = new Set([...ui.family.options].map(option => option.value));
const viewInputs = ["target", "width", "height", "ring-radius", "ring-band", "disks", "zoom", "offset-a", "offset-b"];

function ringExample(stretch, outer, band, a, b, zoom, ids) {
  return {
    family: "RECT",
    configurations: { RECT: { stretch, radius: 1, rotation: 0 } },
    view: {
      target: "ring", "ring-radius": outer, "ring-band": band,
      disks: "pick", "offset-a": a, "offset-b": b, zoom,
    },
    picks: { "RECT:0": { ids } },
    presetsOpen: true,
    placementOpen: true,
  };
}

// Columns meeting the band, in grid rows −5 through 4.
const squareRingColumns = [
  [-3, -2, -1, 0, 1, 2], [-4, -3, 2, 3], [-5, -4, 3, 4], [-5, 4], [-5, 4],
  [-5, 4], [-5, 4], [-5, -4, 3, 4], [-4, -3, 2, 3], [-3, -2, -1, 0, 1, 2],
];

function pentagonChainExample(a, b, tip, ids, zoom, offsetB) {
  // The cell contains a house pentagon and its half-turn across the base.
  // The next row is staggered by half a house width.
  return {
    family: "P1",
    configurations: { P1: { radius: 1, rotation: 180 } },
    view: { target: "none", disks: "pick", zoom, "offset-b": offsetB },
    geometry: {
      "P1:0": {
        tile: [[-a, b], [-a, -b], [a, -b], [a, b], [0, tip]],
        basis: [[2 * a, 0], [a, 3 * b + tip]],
      },
    },
    picks: { "P1:0": { ids } },
    presetsOpen: true,
  };
}

const zigzagChainIds = Array.from({ length: 8 }, (_, index) => index - 4)
  .flatMap(column => [`${column},-1,0`, `${column},0,1`])
  .concat("4,-1,0");

const examples = new Map([
  ["example:ring-squares", {
    name: "Ring · 36 squares",
    workspace: ringExample(1, "7", "0.6", "0.45", "0.5", "1",
      squareRingColumns.flatMap((columns, row) => columns.map(column => `${column},${row - 5},0`))),
  }],
  ["example:ring-rectangles", {
    name: "Small ring · 2 rectangles (optimal)",
    workspace: ringExample(2, "0.88", "0.25", "0", "0.5", "2.4", ["0,-1,0", "0,0,0"]),
  }],
  ["example:pentagon-straight-chain", {
    name: "Type 1 pentagon · Straight chain",
    workspace: pentagonChainExample(Math.sqrt(15) / 4, .25, .75,
      ["-2,0,0", "-1,0,0", "0,0,0", "1,0,0", "2,0,0"], "2", "0"),
  }],
  ["example:pentagon-zigzag-chain", {
    name: "Type 1 pentagon · Zigzag chain",
    workspace: pentagonChainExample(.1, Math.sqrt(.99), 1, zigzagChainIds, "2.4", "0.75"),
  }],
]);

function tileSettings(family, settings) {
  return Object.fromEntries(controlsFor(family).map(([id, , min, max, step, initial]) => {
    const value = settings?.[id];
    if (!Number.isFinite(value) || value < min || value > max) return [id, initial];
    const tick = Math.round((value - min) / step);
    return [id, Number((min + tick * step).toFixed(8))];
  }));
}

function captureWorkspace() {
  return {
    family: ui.family.value,
    configurations: Object.fromEntries(configurations),
    view: Object.fromEntries(viewInputs.map(id => [id, ui[id].value])),
    picks: Object.fromEntries([...picksByPattern].map(([key, { ids, current }]) => [
      key, { ids: [...ids], current },
    ])),
    // Workspace records store the visible geometry with the sliders applied.
    geometry: Object.fromEntries([...editedCells].map(([key, base]) => {
      const family = key.split(":")[0];
      const { tiles, basis } = deformCell(base, family, configurations.get(family));
      return [key, { tile: tiles[0], basis }];
    })),
    pins: Object.fromEntries([...pinsByPattern].map(([key, pins]) => [key, [...pins]])),
    geometryOpen: ui.geometry.open,
    presetsOpen: ui.presets.open,
    placementOpen: ui.placement.open,
  };
}

function restoreWorkspace(workspace) {
  if (!families.has(workspace?.family)) throw new Error("Invalid workspace");
  configurations.clear();
  for (const [family, settings] of Object.entries(workspace.configurations ?? {})) {
    if (families.has(family)) configurations.set(family, tileSettings(family, settings));
  }
  editedCells.clear();
  pinsByPattern.clear();
  for (const [key, pins] of Object.entries(workspace.pins ?? {})) {
    if (families.has(key.split(":")[0]) && Array.isArray(pins)) {
      pinsByPattern.set(key, new Set(pins.filter(index => Number.isInteger(index) && index >= 0 && index < 12)));
    }
  }
  const isPoint = point => Array.isArray(point) && point.length === 2 && point.every(Number.isFinite);
  for (const [key, entry] of Object.entries(workspace.geometry ?? {})) {
    const [family, variant] = key.split(":");
    if (!families.has(family) || rigidFamily(family) || !entry) continue;
    const { tile, basis } = entry;
    const settings = tileSettings(family, { ...configurations.get(family), variant: Number(variant) });
    const seed = startingCell(family, settings);
    if (!Array.isArray(tile) || tile.length !== seed.tiles[0].length || !tile.every(isPoint) ||
        !Array.isArray(basis) || basis.length !== 2 || !basis.every(isPoint)) continue;
    const params = shapeParameters(tile);
    if (!validParameters(params) || Math.hypot(...shapeResiduals(family, params)) > 1e-7) continue;
    const cell = familyAssemblies[family]
      ? { tiles: assembleFamilyTile(family, tile), basis }
      : assembleEditedCell(family, tile, seed);
    if (validPeriodicCell(cell)) editedCells.set(key, deformCell(cell, family, settings, true));
  }
  picksByPattern.clear();
  const isTileId = id => typeof id === "string" && /^-?\d+,-?\d+,\d+$/.test(id);
  for (const [key, picks] of Object.entries(workspace.picks ?? {})) {
    if (!families.has(key.split(":")[0]) || !Array.isArray(picks?.ids)) continue;
    picksByPattern.set(key, {
      ids: new Set(picks.ids.filter(isTileId)),
      current: isTileId(picks.current) ? picks.current : null,
    });
  }
  for (const id of viewInputs) {
    const input = ui[id];
    const value = workspace.view?.[id];
    const valid = input.options
      ? [...input.options].some(option => option.value === value)
      : typeof value === "string" && value !== "" && Number.isFinite(Number(value));
    input.value = valid ? value : input.options
      ? ([...input.options].find(option => option.defaultSelected) ?? input.options[0]).value
      : input.defaultValue;
  }
  ui.family.value = workspace.family;
  ui.geometry.open = Boolean(workspace.geometryOpen);
  ui.presets.open = Boolean(workspace.presetsOpen);
  ui.placement.open = Boolean(workspace.placementOpen);
  buildControls();
}

function saveWorkspace() {
  try {
    localStorage.setItem(workspaceStorageKey, JSON.stringify(captureWorkspace()));
    return true;
  } catch {
    setPresetStatus("This browser could not save your current setup automatically.");
    return false;
  }
}

function workspaceChanged() {
  requestRender();
  saveWorkspace();
}

function restoreLastWorkspace() {
  try {
    const saved = localStorage.getItem(workspaceStorageKey);
    if (saved !== null) {
      restoreWorkspace(JSON.parse(saved));
      return;
    }
  } catch {
    setPresetStatus("This browser could not restore your last setup.");
  }
  buildControls();
}

function readPresets() {
  const records = JSON.parse(localStorage.getItem(presetStorageKey) ?? "[]");
  if (!Array.isArray(records)) throw new Error("Invalid presets");
  return records.filter(record => record && typeof record.name === "string" &&
    record.name.trim() && (families.has(record.workspace?.family) ||
      (families.has(record.family) && record.settings)));
}

function updatePresetSaveLabel() {
  const name = ui["preset-name"].value.trim().toLowerCase();
  const exists = name && [...ui["preset-list"].options].some(option => option.value.toLowerCase() === `saved:${name}`);
  ui["preset-save"].textContent = exists ? "Update" : "Save";
}

function updatePresetActions() {
  const key = ui["preset-list"].value;
  ui["preset-load"].disabled = !key;
  ui["preset-delete"].disabled = !key.startsWith("saved:");
}

function showPresets(records, selected = ui["preset-list"].value) {
  const list = ui["preset-list"];
  const builtin = document.createElement("optgroup");
  builtin.label = "Examples";
  for (const [id, { name }] of examples) builtin.append(new Option(name, id));
  const saved = document.createElement("optgroup");
  saved.label = "Your presets";
  for (const { name } of records) saved.append(new Option(name, `saved:${name}`));
  list.replaceChildren(builtin);
  if (records.length) list.append(saved);
  if ([...list.options].some(option => option.value === selected)) list.value = selected;
  updatePresetActions();
  updatePresetSaveLabel();
}

function setPresetStatus(message) {
  ui["preset-status"].textContent = message;
}

function savePresets(records, selected) {
  localStorage.setItem(presetStorageKey, JSON.stringify(records));
  showPresets(records, selected);
}

function refreshPresets() {
  try {
    showPresets(readPresets());
  } catch {
    showPresets([]);
    setPresetStatus("Saved presets could not be read in this browser.");
  }
}

ui["preset-form"].addEventListener("submit", event => {
  event.preventDefault();
  const field = ui["preset-name"];
  const name = field.value.trim();
  if (!name) {
    setPresetStatus("Enter a preset name.");
    field.focus();
    return;
  }
  try {
    const records = readPresets();
    const index = records.findIndex(record => record.name.toLowerCase() === name.toLowerCase());
    if (index >= 0 && ui["preset-save"].textContent !== "Update") {
      showPresets(records);
      setPresetStatus("That name is already in use. Use Update to replace the preset.");
      return;
    }
    records[index < 0 ? records.length : index] = { name, workspace: captureWorkspace() };
    const workspaceSaved = saveWorkspace();
    field.value = "";
    savePresets(records, `saved:${name}`);
    if (workspaceSaved) setPresetStatus(`${index < 0 ? "Saved" : "Updated"} “${name}”.`);
  } catch {
    setPresetStatus("This browser could not save the preset.");
  }
});

ui["preset-name"].addEventListener("input", updatePresetSaveLabel);
ui["preset-list"].addEventListener("change", updatePresetActions);

ui["preset-load"].addEventListener("click", () => {
  try {
    const key = ui["preset-list"].value;
    const records = examples.has(key) ? [] : readPresets();
    const record = examples.get(key) ?? records.find(({ name }) => `saved:${name}` === key);
    if (!record) {
      showPresets(records);
      setPresetStatus("That preset is no longer available.");
      return;
    }
    if (record.workspace) {
      restoreWorkspace(record.workspace);
    } else {
      configurations.set(record.family, tileSettings(record.family, record.settings));
      ui.family.value = record.family;
      editedCells.delete(patternKey());
      pinsByPattern.delete(patternKey());
      for (const id of ["offset-a", "offset-b"]) ui[id].value = ui[id].defaultValue;
      buildControls();
    }
    if (saveWorkspace()) setPresetStatus(`Loaded “${record.name}”.`);
  } catch {
    setPresetStatus("This browser could not load the preset.");
  }
});

ui["preset-delete"].addEventListener("click", () => {
  try {
    const key = ui["preset-list"].value;
    if (!key.startsWith("saved:")) return;
    const name = key.slice("saved:".length);
    savePresets(readPresets().filter(record => record.name !== name));
    setPresetStatus(`Deleted “${name}”.`);
  } catch {
    setPresetStatus("This browser could not delete the preset.");
  }
});

window.addEventListener("storage", event => {
  if (event.key === presetStorageKey || event.key === null) refreshPresets();
});

function bounds(points) {
  return points.reduce(([left, top, right, bottom], [x, y]) => [
    Math.min(left, x), Math.min(top, y), Math.max(right, x), Math.max(bottom, y),
  ], [Infinity, Infinity, -Infinity, -Infinity]);
}

function overlaps(a, b) {
  return a[0] < b[2] && a[2] > b[0] && a[1] < b[3] && a[3] > b[1];
}

function filledTarget(diskRadius) {
  const kind = ui.target.value;
  if (kind === "none") return null;
  if (kind === "ring") {
    const outer = ui["ring-radius"].valueAsNumber;
    const thickness = ui["ring-band"].valueAsNumber * Math.min(diskRadius, outer);
    return { ring: { outer, inner: outer - thickness, thickness }, rect: [-outer, -outer, outer, outer] };
  }
  const w = ui.width.valueAsNumber;
  const h = ui.height.valueAsNumber;
  const rect = [-w / 2, -h / 2, w / 2, h / 2];
  let outline;
  let pieces;
  if (kind === "rect") {
    outline = [[rect[0], rect[1]], [rect[2], rect[1]], [rect[2], rect[3]], [rect[0], rect[3]]];
  } else if (kind === "ellipse") {
    outline = Array.from({ length: 96 }, (_, i) => {
      const angle = 2 * Math.PI * i / 96;
      return [w / 2 * Math.cos(angle), h / 2 * Math.sin(angle)];
    });
  } else {
    const guide = Array.from({ length: 49 }, (_, i) => [
      w * (i / 48 - .5), .32 * h * Math.sin(2 * Math.PI * i / 48),
    ]);
    const top = guide.map(([x, y]) => [x, y - .18 * h]);
    const bottom = guide.map(([x, y]) => [x, y + .18 * h]);
    outline = top.concat([...bottom].reverse());
    pieces = top.slice(1).map((point, i) => [top[i], point, bottom[i + 1], bottom[i]]);
  }
  return { outline, rect, pieces: (pieces ?? [outline]).map(points => ({ points, rect: bounds(points) })) };
}

// Clip the tile against a convex target piece, counting positive-area intersections.
function clipArea(subject, clip) {
  let points = subject;
  for (let i = 0; i < clip.length && points.length; i++) {
    const a = clip[i];
    const edge = subtract(clip[(i + 1) % clip.length], a);
    const input = points;
    points = [];
    let prev = input.at(-1);
    let prevDistance = cross(edge, subtract(prev, a));
    for (const next of input) {
      const distance = cross(edge, subtract(next, a));
      if ((prevDistance >= 0) !== (distance >= 0)) {
        const f = prevDistance / (prevDistance - distance);
        points.push([prev[0] + f * (next[0] - prev[0]), prev[1] + f * (next[1] - prev[1])]);
      }
      if (distance >= 0) points.push(next);
      prev = next;
      prevDistance = distance;
    }
  }
  return Math.abs(polygonArea(points));
}

function setupCanvas(canvas) {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  const dpr = window.devicePixelRatio || 1;
  const backingWidth = Math.round(width * dpr);
  const backingHeight = Math.round(height * dpr);
  if (canvas.width !== backingWidth || canvas.height !== backingHeight) {
    canvas.width = backingWidth;
    canvas.height = backingHeight;
  }
  const context = canvas.getContext("2d");
  context.setTransform(dpr, 0, 0, dpr, 0, 0);
  context.clearRect(0, 0, width, height);
  context.translate(width / 2, height / 2);
  return { context, width, height };
}

function polygonPath(context, points) {
  context.moveTo(...points[0]);
  for (let i = 1; i < points.length; i++) context.lineTo(...points[i]);
  context.closePath();
}

function circlePath(context, [x, y], radius) {
  context.moveTo(x + radius, y);
  context.arc(x, y, radius, 0, 2 * Math.PI);
}

function drawSpecimen(tile, { center, radius }) {
  const { context, width, height } = setupCanvas(ui.specimen);
  const scale = Math.max(1, Math.min(width, height) / 2 - 15) / radius;
  context.scale(scale, scale);
  context.beginPath();
  circlePath(context, [0, 0], radius);
  context.strokeStyle = "#9ac5b5";
  context.lineWidth = 1 / scale;
  context.setLineDash([4 / scale, 4 / scale]);
  context.stroke();
  context.setLineDash([]);
  context.beginPath();
  polygonPath(context, tile.map(point => subtract(point, center)));
  context.fillStyle = "#8fd2bd";
  context.fill();
  context.lineWidth = 1.5 / scale;
  context.strokeStyle = "#d3f0e4";
  context.stroke();
  context.beginPath();
  circlePath(context, [0, 0], 2.5 / scale);
  context.fillStyle = "#153e36";
  context.fill();
  if (ui.geometry.open) {
    const middle = centroid(tile);
    context.font = `600 ${11 / scale}px "Segoe UI", sans-serif`;
    context.textAlign = "center";
    context.textBaseline = "middle";
    context.fillStyle = "#f4fcf7";
    tile.forEach((point, i) => {
      const offset = subtract(point, middle);
      const length = Math.hypot(...offset);
      const label = sum(subtract(point, center), offset.map(value => value * 9 / (scale * length)));
      context.fillText(vertexLetters[i], ...label);
    });
  }
}

function latticeRange(rect, basis, tiles) {
  const [a, b] = basis;
  const determinant = cross(a, b);
  const toLattice = p => [cross(p, b) / determinant, cross(a, p) / determinant];
  const [x, y, right, bottom] = rect;
  const view = bounds([[x, y], [right, y], [right, bottom], [x, bottom]].map(toLattice));
  const motif = bounds(tiles.flat().map(toLattice));
  return [
    Math.floor(view[0] - motif[2]), Math.floor(view[1] - motif[3]),
    Math.ceil(view[2] - motif[0]), Math.ceil(view[3] - motif[1]),
  ];
}

let visibleTiles = [];
let planeScale = 1;

function patternPicks() {
  const key = patternKey();
  if (!picksByPattern.has(key)) picksByPattern.set(key, { ids: new Set(), current: null });
  return picksByPattern.get(key);
}

function containsPoint(tile, point) {
  if (point[0] < tile.rect[0] || point[1] < tile.rect[1] ||
      point[0] > tile.rect[2] || point[1] > tile.rect[3]) return false;
  const orientation = Math.sign(polygonArea(tile.points));
  return tile.points.every((a, i) => {
    const b = tile.points[(i + 1) % tile.points.length];
    return orientation * cross(subtract(b, a), subtract(point, a)) >= -1e-9;
  });
}

function intersectsRing(points, rect, { inner, outer }) {
  const outer2 = outer ** 2;
  const tolerance = 16 * Number.EPSILON * outer2;
  const farthest = Math.max(...points.map(squaredLength));
  if (farthest <= inner ** 2 + tolerance) return false;
  if (containsPoint({ points, rect }, [0, 0])) return true;
  // The least distance occurs at a vertex or at the projection onto an edge.
  return points.some((a, i) => {
    const edge = subtract(points[(i + 1) % points.length], a);
    const t = Math.max(0, Math.min(1, -innerProduct(a, edge) / squaredLength(edge)));
    return squaredLength([a[0] + t * edge[0], a[1] + t * edge[1]]) < outer2 - tolerance;
  });
}

function drawPlane(cell, target) {
  const { context, width, height } = setupCanvas(ui.plane);
  const scale = Math.max(1, Math.min(width / 32, height / 21) * ui.zoom.valueAsNumber);
  planeScale = scale;
  visibleTiles = [];
  context.scale(scale, scale);
  const view = [-width / (2 * scale), -height / (2 * scale), width / (2 * scale), height / (2 * scale)];
  const drawDisks = ui.disks.value === "all";
  const picking = ui.disks.value === "pick";
  const pad = drawDisks || picking ? Math.max(...cell.circles.map(circle => circle.radius)) : 0;
  const paddedView = [view[0] - pad, view[1] - pad, view[2] + pad, view[3] + pad];
  const envelope = target ? [
    Math.min(paddedView[0], target.rect[0]), Math.min(paddedView[1], target.rect[1]),
    Math.max(paddedView[2], target.rect[2]), Math.max(paddedView[3], target.rect[3]),
  ] : paddedView;
  const [[ax, ay], [bx, by]] = cell.basis;
  const u = ui["offset-a"].valueAsNumber;
  const v = ui["offset-b"].valueAsNumber;
  const shiftX = u * ax + v * bx;
  const shiftY = u * ay + v * by;
  const shiftedEnvelope = [envelope[0] - shiftX, envelope[1] - shiftY, envelope[2] - shiftX, envelope[3] - shiftY];
  const [minI, minJ, maxI, maxJ] = latticeRange(shiftedEnvelope, cell.basis, cell.tiles);
  const barLength = scale < 14 ? 2 : 1;
  ui["scale-bar"].style.width = `${barLength * scale}px`;
  ui["scale-label"].textContent = barLength === 1 ? "1 unit" : "2 units";
  const tooDense = (maxI - minI + 1) * (maxJ - minJ + 1) * cell.tiles.length > 120_000;
  ui["plane-notice"].hidden = !tooDense;
  if (tooDense) return null;
  const colors = target
    ? ["#e7eee6", "#edf2e9", "#dfe9e0", "#a9d2bd", "#bbdac9", "#98c6b1"]
    : ["#c1dacf", "#dbe9de", "#b3d2c4"];
  const layers = colors.map(() => new Path2D());
  const disks = new Path2D();
  const pickedDisks = new Path2D();
  const pickedOutlines = new Path2D();
  const pickedIds = patternPicks().ids;
  const base = cell.tiles.map((points, i) => ({
    points, circle: cell.circles[i], rect: bounds(points), centroid: centroid(points),
  }));
  let count = 0;
  for (let i = minI; i <= maxI; i++) {
    for (let j = minJ; j <= maxJ; j++) {
      const dx = i * ax + j * bx + shiftX;
      const dy = i * ay + j * by + shiftY;
      base.forEach(({ points, circle, rect, centroid: [cx, cy] }, k) => {
        const placedRect = [rect[0] + dx, rect[1] + dy, rect[2] + dx, rect[3] + dy];
        const visible = overlaps(placedRect, view);
        const nearTarget = target && overlaps(placedRect, target.rect);
        if (!nearTarget && !overlaps(placedRect, paddedView)) return;
        const placed = points.map(([x, y]) => [x + dx, y + dy]);
        const selected = nearTarget && (target.ring
          ? intersectsRing(placed, placedRect, target.ring)
          : target.pieces.some(piece =>
            overlaps(placedRect, piece.rect) && clipArea(placed, piece.points) > 1e-9));
        if (selected) count++;
        const color = ((i + 2 * j + k) % 3 + 3) % 3;
        if (visible) polygonPath(layers[color + (selected ? 3 : 0)], placed);
        const id = `${i},${j},${k}`;
        const center = [circle.center[0] + dx, circle.center[1] + dy];
        if (visible) visibleTiles.push({ id, points: placed, center: [cx + dx, cy + dy], rect: placedRect });
        if (drawDisks && overlaps(placedRect, paddedView)) circlePath(disks, center, circle.radius);
        if (picking && pickedIds.has(id)) {
          circlePath(pickedDisks, center, circle.radius);
          polygonPath(pickedOutlines, placed);
        }
      });
    }
  }
  layers.forEach((layer, i) => {
    context.fillStyle = colors[i];
    context.fill(layer);
  });
  context.lineWidth = .85 / scale;
  context.strokeStyle = "#668a7e";
  layers.forEach(layer => context.stroke(layer));
  if (target) {
    context.beginPath();
    if (target.ring) {
      circlePath(context, [0, 0], target.ring.outer);
      circlePath(context, [0, 0], target.ring.inner);
    } else {
      polygonPath(context, target.outline);
    }
    context.fillStyle = "#f4b97d45";
    context.fill("evenodd");
  }
  if (drawDisks) {
    context.strokeStyle = "#185a4eb3";
    context.lineWidth = 1.05 / scale;
    context.setLineDash([4 / scale, 3 / scale]);
    context.stroke(disks);
    context.setLineDash([]);
  }
  if (target) {
    context.strokeStyle = "#8f4b27";
    context.lineWidth = 2.3 / scale;
    context.stroke();
  }
  if (picking && pickedIds.size) {
    context.fillStyle = "#20826b35";
    context.fill(pickedDisks);
    context.strokeStyle = "#124e43";
    context.lineWidth = 2.5 / scale;
    context.stroke(pickedDisks);
    context.stroke(pickedOutlines);
  }
  return count;
}

function pickTile(id, toggle = false) {
  const picks = patternPicks();
  picks.current = id;
  if (toggle && picks.ids.has(id)) picks.ids.delete(id);
  else picks.ids.add(id);
  ui.disks.value = "pick";
  workspaceChanged();
}

ui.plane.addEventListener("click", event => {
  const rect = ui.plane.getBoundingClientRect();
  const point = [
    (event.clientX - rect.left - rect.width / 2) / planeScale,
    (event.clientY - rect.top - rect.height / 2) / planeScale,
  ];
  const tile = visibleTiles.find(item => containsPoint(item, point));
  if (tile) pickTile(tile.id, true);
});

const directions = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] };
ui.plane.addEventListener("keydown", event => {
  const direction = directions[event.key];
  if (event.key !== "Escape" && event.key !== " " && !direction) return;
  event.preventDefault();
  const picks = patternPicks();
  if (event.key === "Escape") {
    picks.ids.clear();
    picks.current = null;
    workspaceChanged();
  } else if (event.key === " ") {
    if (picks.current !== null) pickTile(picks.current, true);
  } else {
    const current = visibleTiles.find(tile => tile.id === picks.current);
    let nearestTile;
    let nearestScore = Infinity;
    for (const tile of visibleTiles) {
      const [dx, dy] = subtract(tile.center, current?.center ?? [0, 0]);
      const along = current ? dx * direction[0] + dy * direction[1] : 1;
      if (along <= 1e-9) continue;
      const score = (dx * dx + dy * dy) / along;
      if (score < nearestScore) {
        nearestScore = score;
        nearestTile = tile;
      }
    }
    if (nearestTile) pickTile(nearestTile.id);
  }
});

let scheduled = false;
function requestRender() {
  if (scheduled) return;
  scheduled = true;
  requestAnimationFrame(() => {
    scheduled = false;
    const options = configurations.get(ui.family.value);
    const cell = makeCell(ui.family.value, options);
    const target = filledTarget(cell.circles[0].radius);
    const area = Math.abs(polygonArea(cell.tiles[0]));
    ui.area.textContent = `${areaFormat.format(area)} units²`;
    ui.efficiency.textContent = `${(100 * area / (Math.PI * cell.circles[0].radius ** 2)).toFixed(1)}%`;
    ui["width-value"].textContent = compact.format(ui.width.valueAsNumber);
    ui["height-value"].textContent = compact.format(ui.height.valueAsNumber);
    for (const id of ["offset-a", "offset-b"]) {
      ui[`${id}-value`].textContent = `${Math.round(ui[id].valueAsNumber * 100)}%`;
    }
    const ring = target?.ring;
    for (const id of ["width-control", "height-control"]) ui[id].hidden = !target || Boolean(ring);
    for (const id of ["ring-radius-control", "ring-band-control", "ring-note"]) ui[id].hidden = !ring;
    if (ring) {
      ui["ring-radius-value"].textContent = compact.format(ring.outer);
      ui["ring-band-value"].textContent = compact.format(ring.thickness);
      ui["ring-inner-value"].textContent = `Inner radius ${compact.format(ring.inner)}.`;
      ui["ring-band"].setAttribute("aria-valuetext", `${compact.format(ring.thickness)} units`);
    }
    drawSpecimen(cell.tiles[0], cell.circles[0]);
    const count = drawPlane(cell, target);
    ui["target-note"].hidden = !target || count === null;
    if (count !== null) ui["target-count"].textContent = `${count} ${count === 1 ? "tile" : "tiles"}`;
  });
}

ui.family.addEventListener("change", () => {
  buildControls();
  saveWorkspace();
});
for (const id of ["width", "height", "ring-radius", "ring-band", "zoom", "offset-a", "offset-b"]) {
  ui[id].addEventListener("input", workspaceChanged);
}
for (const id of ["target", "disks"]) ui[id].addEventListener("change", workspaceChanged);
ui.presets.addEventListener("toggle", saveWorkspace);
ui.geometry.addEventListener("toggle", workspaceChanged);
ui.placement.addEventListener("toggle", saveWorkspace);
const observer = new ResizeObserver(requestRender);
observer.observe(ui.plane);
observer.observe(ui.specimen);
restoreLastWorkspace();
refreshPresets();
