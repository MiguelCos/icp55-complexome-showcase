#!/usr/bin/env node

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const repository = process.argv[2] || path.resolve(__dirname, "..");
const sourcePath = path.join(repository, "data_viewer/shared/viewer-core.js");
const source = fs.readFileSync(path.toNamespacedPath(sourcePath), "utf8");
const context = vm.createContext({ TextEncoder, queueMicrotask: () => {} });
vm.runInContext(source.replace(/^import .*\r?\n/gm, "").replace(/^export /gm, ""), context);
const plain = value => JSON.parse(JSON.stringify(value));

const fractions = [
  { sample: "A1", condition: "resting", fraction_order: 1, profile_column: "A1|1", value_index: 0 },
  { sample: "A1", condition: "resting", fraction_order: 2, profile_column: "A1|2", value_index: 1 },
  { sample: "B1", condition: "stimulated", fraction_order: 1, profile_column: "B1|1", value_index: 2 },
  { sample: "B1", condition: "stimulated", fraction_order: 2, profile_column: "B1|2", value_index: 3 }
];

const makePeptide = (id, fields = {}) => ({
  entity_key: `peptide::${id}`, entity_id: id, peptide_id: id,
  entity_type: "peptide", protein_id: "P1", peptide_sequence: id,
  modified_sequence: id, proteoform_id: "P1_1", values: [1, 3, 2, 4],
  proteoform_ids_by_sample: JSON.stringify({ A1: "P1_1", B1: "P1_2" }),
  ...fields
});
const peptides = [
  makePeptide("PHOSPHO", { modified_sequence: "PHOS(UniMod:21)PHO" }),
  makePeptide("SEMI", { is_semi_specific: true, semi_specific_side: "N" }),
  makePeptide("REGULAR", { proteoform_id: "P1_0", proteoform_ids_by_sample: JSON.stringify({ A1: "P1_0", B1: "P1_0" }) }),
  makePeptide("BOTH", { modified_sequence: "BOTH(UniMod:21)", is_semi_specific: true, semi_specific_side: "C" })
];
const originalRows = JSON.stringify(peptides);
const proteinColors = new Map([["P1", "#246810"]]);
const peptideStatusColors = {
  phosphoEnabled: true, phosphoColor: "#ff0088",
  semiSpecificEnabled: true, semiSpecificColor: "#8844aa"
};

assert.deepEqual(plain(context.profileColorSettings("conditions", "peptide")), {
  colorByCondition: true, showPeptideColorMode: true, peptideColorMode: "condition"
});
assert.deepEqual(plain(context.profileColorSettings("conditions", "peptide", "category")), {
  colorByCondition: false, showPeptideColorMode: true, peptideColorMode: "category"
});
assert.equal(context.profileColorSettings("conditions", "peptide", "invalid").colorByCondition, true);
for (const [view, level, conditionColors] of [
  ["profiles", "peptide", false], ["profiles", "protein", false],
  ["conditions", "protein", true], ["conditions", "proteoform", true],
  ["contrast", "peptide", true], ["contrast", "protein", true]
]) {
  const settings = context.profileColorSettings(view, level, "category");
  assert.equal(settings.colorByCondition, conditionColors, `${view}/${level} must retain its existing color behavior.`);
  assert.equal(settings.showPeptideColorMode, false, `${view}/${level} must not show the peptide comparison toggle.`);
}

const options = mode => ({
  ...context.profileColorSettings("conditions", "peptide", mode),
  fractions, proteinColors, peptideStatusColors,
  excludedPeptideKeys: new Set([context.peptideProfileKey(peptides[2])])
});
const conditionOptions = options("condition");
const categoryOptions = options("category");

const firstTag = (html, expression) => {
  const result = html.match(expression);
  assert.ok(result, `Missing rendered control matching ${expression}`);
  return result[0];
};
const buttonTag = (html, mode) => firstTag(html, new RegExp(`<button\\b[^>]*data-peptide-color-mode="${mode}"[^>]*>`));
const statusInput = (html, name) => firstTag(html, new RegExp(`<input\\b[^>]*data-peptide-color-toggle="${name}"[^>]*>`));
const controlRows = html => [...html.matchAll(/<tr data-peptide-inventory-row>[\s\S]*?<\/tr>/g)].map(match => match[0]);
const rowFor = (html, id) => {
  const row = controlRows(html).find(row => row.includes(`>${id}</td>`));
  assert.ok(row, `Missing inventory row for ${id}`);
  return row;
};

const conditionControls = context.peptideTraceControls(peptides, conditionOptions);
const categoryControls = context.peptideTraceControls(peptides, categoryOptions);
for (const mode of ["condition", "category"]) {
  assert.match(buttonTag(conditionControls, mode), new RegExp(`aria-pressed="${mode === "condition"}"`));
  assert.match(buttonTag(categoryControls, mode), new RegExp(`aria-pressed="${mode === "category"}"`));
}
for (const status of ["phospho", "semi"]) {
  assert.match(statusInput(conditionControls, status), / disabled/);
  assert.doesNotMatch(statusInput(categoryControls, status), / disabled/);
  assert.match(statusInput(conditionControls, status), / checked/);
  assert.match(statusInput(categoryControls, status), / checked/);
}
for (const settings of [
  context.profileColorSettings("profiles", "peptide", "category"),
  context.profileColorSettings("contrast", "peptide", "category"),
  context.profileColorSettings("conditions", "protein", "category")
]) {
  assert.ok(!context.peptideTraceControls(peptides, { ...categoryOptions, ...settings }).includes("data-peptide-color-mode="));
}
for (const html of [conditionControls, categoryControls]) {
  assert.match(html, /3 of 4 visible/);
  assert.equal((html.match(/data-peptide-visibility=/g) || []).length, 4);
  assert.match(html, /data-peptide-inventory-search/);
  assert.match(html, /Peptide group line style/);
}

// A raw peptide row has no condition color_index. Each native assignment key
// must nevertheless match the plotted condition, rather than its table ordinal.
for (const row of controlRows(conditionControls)) {
  assert.match(row, /stroke="var\(--cv-series-1\)"[^>]*>[\s\S]*?A1 ·/);
  assert.match(row, /stroke="var\(--cv-series-2\)"[^>]*>[\s\S]*?B1 ·/);
}
assert.match(conditionControls, /resting/);
assert.match(conditionControls, /stimulated/);
const expectedCategories = { PHOSPHO: "#ff0088", SEMI: "#8844aa", REGULAR: "#246810", BOTH: "#ff0088" };
for (const [id, color] of Object.entries(expectedCategories)) {
  const row = rowFor(categoryControls, id);
  assert.equal((row.match(new RegExp(`stroke="${color}"`, "g")) || []).length, 2, `${id} should have the same category color for both native samples.`);
}

const aliasedFractions = fractions.map(fraction => ({ ...fraction, sample: `display-${fraction.sample}` }));
const aliasControls = context.peptideTraceControls(peptides, { ...conditionOptions, fractions: aliasedFractions });
for (const row of controlRows(aliasControls)) {
  assert.match(row, /stroke="var\(--cv-series-1\)"[^>]*>[\s\S]*?A1 ·/);
  assert.match(row, /stroke="var\(--cv-series-2\)"[^>]*>[\s\S]*?B1 ·/);
}
const legacy = { ...peptides[0] };
delete legacy.proteoform_ids_by_sample;
assert.match(rowFor(context.peptideTraceControls([legacy], conditionOptions), "PHOSPHO"), /stroke="currentColor"/,
  "Legacy assignments without a native sample must not invent a condition color.");

// Exercise the actual mode-button binding with a small DOM event surface.
// Palette changes must keep the user's trace selection, search and scroll.
const modeButtons = ["condition", "category"].map(mode => ({
  dataset: { peptideColorMode: mode },
  addEventListener(event, callback) { this[event] = callback; }
}));
const search = { value: "", addEventListener() {} };
const inventory = { scrollTop: 0 };
const inventoryRows = [{ textContent: "PHOSPHO phospho", hidden: false }, { textContent: "REGULAR", hidden: false }];
const scope = {
  querySelector(selector) {
    return selector === "[data-peptide-inventory-search]" ? search
      : selector === ".cv-peptide-inventory" ? inventory : null;
  },
  querySelectorAll(selector) {
    return selector === "[data-peptide-color-mode]" ? modeButtons
      : selector === "[data-peptide-inventory-row]" ? inventoryRows : [];
  }
};
const state = {
  conditionPeptideColorMode: "condition",
  peptideInventoryQuery: "phospho", peptideInventoryScrollTop: 47,
  excludedPeptideKeys: new Set(categoryOptions.excludedPeptideKeys),
  peptideStatusColors: { ...peptideStatusColors }
};
const savedPreferences = JSON.stringify({
  excluded: [...state.excludedPeptideKeys], query: state.peptideInventoryQuery,
  colors: state.peptideStatusColors
});
let redraws = 0;
context.bindPeptideTraceControls(scope, peptides, state, () => { redraws += 1; });
assert.equal(search.value, "phospho");
assert.equal(inventory.scrollTop, 47);
assert.equal(inventoryRows[1].hidden, true);
inventory.scrollTop = 123;
modeButtons[1].click();
assert.equal(state.conditionPeptideColorMode, "category");
assert.equal(state.peptideInventoryScrollTop, 123);
modeButtons[0].click();
assert.equal(state.conditionPeptideColorMode, "condition");
assert.equal(redraws, 2);
assert.equal(JSON.stringify({
  excluded: [...state.excludedPeptideKeys], query: state.peptideInventoryQuery,
  colors: state.peptideStatusColors
}), savedPreferences);

for (const displayMode of ["condition_mean", "individual"]) {
  const series = context.buildProfileSeries(peptides, fractions, displayMode);
  assert.equal(series.length, 8);
  for (const [index, row] of series.entries()) {
    const conditionColor = row.condition === "resting" ? "var(--cv-series-1)" : "var(--cv-series-2)";
    assert.equal(context.traceColor(row, index, conditionOptions), conditionColor);
    assert.equal(context.traceColor(row, index, categoryOptions), expectedCategories[row.peptide_id]);
  }
  const render = settings => context.profileChart(series, 0, null, () => {}, {}, settings);
  const conditionChart = render(conditionOptions);
  const categoryChart = render(categoryOptions);
  const chartStructure = html => ({
    lineDashes: [...html.matchAll(/<polyline\b[^>]*stroke-dasharray="([^"]*)"/g)].map(match => match[1]),
    points: [...html.matchAll(/<(circle|rect|path)\b[^>]*data-evidence-point="([^"]*)"[^>]*>/g)].map(match => ({
      element: match[1],
      attributes: match[0].replace(/\s(?:fill|stroke)="[^"]*"/g, "")
    }))
  });
  assert.deepEqual(chartStructure(conditionChart), chartStructure(categoryChart), "Changing the palette must preserve dashes, marker shapes, coordinates and native evidence targets.");
  assert.ok(chartStructure(conditionChart).points.length > 0);
  assert.match(categoryChart, /stroke="#ff0088"/);
  assert.match(categoryChart, /stroke="#8844aa"/);
  assert.match(categoryChart, /stroke="#246810"/);
}

const noPhospho = { ...categoryOptions, peptideStatusColors: { ...peptideStatusColors, phosphoEnabled: false } };
assert.equal(context.traceColor(peptides[0], 0, noPhospho), "#246810");
assert.equal(context.traceColor(peptides[3], 0, noPhospho), "#8844aa", "Semi-specific coloring takes over when phospho highlighting is disabled.");
const noCategories = { ...categoryOptions, peptideStatusColors: { ...peptideStatusColors, phosphoEnabled: false, semiSpecificEnabled: false } };
assert.ok(peptides.every((row, index) => context.traceColor(row, index, noCategories) === "#246810"));
assert.equal(JSON.stringify(peptides), originalRows, "Color controls must preserve the original scientific rows and native assignments.");
assert.deepEqual([...categoryOptions.excludedPeptideKeys], [...conditionOptions.excludedPeptideKeys]);

console.log("viewer_peptide_colors_smoke_ok");
