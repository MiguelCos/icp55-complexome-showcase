#!/usr/bin/env node

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const repository = process.argv[2] || path.resolve(__dirname, "..");
const sourcePath = path.join(repository, "data_viewer/shared/viewer-core.js");
const source = fs.readFileSync(path.toNamespacedPath(sourcePath), "utf8");
const context = vm.createContext({ TextEncoder });
vm.runInContext(source.replace(/^import .*\r?\n/gm, "").replace(/^export /gm, ""), context);
const plain = value => JSON.parse(JSON.stringify(value));
const conditions = ["unstim", "stim"];

// A retained split can be available for plotting without any network feature.
// Static exports use a string map; the portal materializer uses an object.
for (const counts of ["unstim:0;stim:2", { unstim: 0, stim: 2 }]) {
  const protein = {
    protein_id: "A6NFI3", gene_name: "ZNF316", n_proteoforms: 2,
    called_proteoform_count: 2, called_proteoform_counts: counts
  };
  const snapshot = JSON.stringify(protein);
  assert.equal(context.proteoformCountLabel(protein, conditions), "unstim:0 · stim:2");
  for (const featureCapability of [false, true]) {
    assert.equal(context.passesProteoformCount(protein, "either", conditions, featureCapability), true);
    assert.equal(context.passesProteoformCount(protein, "both", conditions, featureCapability), false);
    assert.equal(context.passesProteoformCount(protein, "unstim", conditions, featureCapability), false);
    assert.equal(context.passesProteoformCount(protein, "stim", conditions, featureCapability), true);
  }
  assert.equal(JSON.stringify(protein), snapshot);
}

const bothConditions = { n_proteoforms: 3, called_proteoform_counts: { unstim: 2, stim: 3 } };
assert.equal(context.passesProteoformCount(bothConditions, "both", conditions, false), true);
assert.equal(context.proteoformCountLabel(bothConditions, conditions), "unstim:2 · stim:3");
const noSplits = { n_proteoforms: 0, called_proteoform_counts: { unstim: 0, stim: 0 } };
assert.equal(context.passesProteoformCount(noSplits, "either", conditions, false), false);
assert.equal(context.proteoformCountLabel(noSplits, conditions), "unstim:0 · stim:0");

// A missing lane stays unavailable. It cannot satisfy a condition-specific
// request or Both, even when the legacy aggregate is two.
const partial = { n_proteoforms: 2, called_proteoform_counts: "stim:2" };
assert.equal(context.passesProteoformCount(partial, "either", conditions, false), true);
assert.equal(context.passesProteoformCount(partial, "both", conditions, false), false);
assert.equal(context.passesProteoformCount(partial, "unstim", conditions, false), false);
assert.equal(context.proteoformCountLabel(partial, conditions), "2");
assert.equal(Object.hasOwn(context.parseConditionCounts(partial.called_proteoform_counts), "unstim"), false);

const invalidCounts = { stim: "2", unstim: null, empty: "", space: " ", negative: -1, fractional: 1.5, bool: false, bad: "unknown" };
assert.deepEqual(plain(context.parseConditionCounts(invalidCounts)), { stim: 2 });
assert.deepEqual(plain(context.parseConditionCounts("stim:2;unstim:;bad:unknown;negative:-1;fractional:1.5;broken")), { stim: 2 });
assert.deepEqual(plain(context.parseConditionCounts("condition:long name:2;other:0")), { "condition:long name": 2, other: 0 });
assert.equal(context.proteoformCountLabel({ called_proteoform_counts: { unstim: null, stim: 0 } }, conditions), "-");

// Older bundles without condition counts keep their aggregate behavior. The
// same retained-profile aggregate supplies the label and filter.
for (const missingMap of [undefined, "", {}, { stim: null }]) {
  const legacy = { n_proteoforms: 2, called_proteoform_count: 0, called_proteoform_counts: missingMap };
  assert.equal(context.proteoformCountLabel(legacy, conditions), "2");
  assert.equal(context.passesProteoformCount(legacy, "both", conditions, false), true);
}
const explicitZero = { n_proteoforms: 0, called_proteoform_count: 2 };
assert.equal(context.proteoformCountLabel(explicitZero, conditions), "0");
assert.equal(context.passesProteoformCount(explicitZero, "either", conditions, false), false);
const countFallback = { n_proteoforms: null, called_proteoform_count: "2" };
assert.equal(context.proteoformCountLabel(countFallback, conditions), "2");
assert.equal(context.passesProteoformCount(countFallback, "either", conditions, false), true);
assert.equal(context.proteoformCountLabel({}, conditions), "-");
assert.equal(context.passesProteoformCount({}, "either", conditions, false), false);
assert.equal(context.passesProteoformCount(bothConditions, "both", [], false), true);

// The outlier peptide pool cannot turn a single split into two plotted groups.
const fractions = [{ condition: "stim", sample: "stim1", value_index: 0 }];
const parent = { entity_key: "protein::P1", entity_type: "protein", protein_id: "P1", values: [4] };
const group = id => ({ entity_key: `proteoform::${id}`, entity_type: "proteoform", protein_id: "P1", proteoform_id: id, values: [2] });
const withOutliers = [parent, group("P1_1"), group("P1_0")];
const fallback = context.selectProfileRowsForConditions(withOutliers, fractions, "proteoform");
assert.equal(fallback.length, 1);
assert.equal(fallback[0].entity_key, "protein::P1");
const twoSplits = context.selectProfileRowsForConditions([...withOutliers, group("P1_2")], fractions, "proteoform");
assert.deepEqual(Array.from(twoSplits, row => row.proteoform_id), ["P1_1", "P1_2"]);
assert.equal(context.selectProfileRowsForConditions([group("P1_0")], fractions, "proteoform").length, 0);

console.log("viewer_proteoform_counts_smoke_ok");
