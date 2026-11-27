#!/usr/bin/env node

import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import vm from "node:vm";
import {
  acceptedProteoformRows,
  buildProfileSeries,
  loadProfilePointEvidence,
  profileCoordinateModel,
  profilePointEvidenceSelection,
  profileRowsForAbundance,
  profileRowsForDisplay,
  selectProfileRowsForConditions
} from "../data_viewer/shared/viewer-core.js";

const fractions = [
  { condition: "unstim", sample: "unstim1", fraction_order: 1, original_fraction: 1, profile_column: "unstim1|1", calibrated_mw: 900 },
  { condition: "unstim", sample: "unstim1", fraction_order: 2, original_fraction: 2, profile_column: "unstim1|2", calibrated_mw: 100 },
  { condition: "stim", sample: "stim1", fraction_order: 1, original_fraction: 1, profile_column: "stim1|1", calibrated_mw: 1200 },
  { condition: "stim", sample: "stim1", fraction_order: 2, original_fraction: 2, profile_column: "stim1|2", calibrated_mw: 400 },
  { condition: "stim", sample: "stim1", fraction_order: 3, original_fraction: 3, profile_column: "stim1|3", calibrated_mw: 80 }
].map((row, value_index) => ({ ...row, value_index }));
const unstimFractions = fractions.filter(row => row.condition === "unstim");
const stimFractions = fractions.filter(row => row.condition === "stim");
const cd44Parent = {
  protein_id: "P16070", gene_name: "CD44", entity_type: "protein",
  entity_key: "protein::P16070", entity_id: "P16070", values: [7, 11, 13, 17, 19]
};
const cd44Forms = acceptedProteoformRows([
  { protein_id: "P16070", entity_type: "proteoform", entity_key: "proteoform::P16070", proteoform_id: "P16070", values: [7, 11, null, null, null] },
  { protein_id: "P16070", entity_type: "proteoform", entity_key: "proteoform::P16070_1", proteoform_id: "P16070_1", values: [null, null, 1, 2, 3] },
  { protein_id: "P16070", entity_type: "proteoform", entity_key: "proteoform::P16070_2", proteoform_id: "P16070_2", values: [null, null, 4, 5, 6] }
]);
const cd44Rows = [cd44Parent, ...cd44Forms];

const selected = selectProfileRowsForConditions(cd44Rows, fractions, "proteoform");
assert.equal(selected.length, 3);
assert.deepEqual(selected.find(row => row.entity_key === cd44Parent.entity_key).profile_conditions, ["unstim"]);
assert.match(selected.find(row => row.entity_key === cd44Parent.entity_key).profile_label, /protein-level fallback/);
assert.deepEqual(selected.filter(row => row.entity_key !== cd44Parent.entity_key).map(row => row.profile_conditions), [["stim"], ["stim"]]);
assert.ok(cd44Rows.every(row => !Object.hasOwn(row, "profile_conditions")), "Display selection must preserve canonical input rows.");
assert.equal(cd44Parent.entity_type, "protein");

for (const mode of ["condition_mean", "individual"]) {
  const series = buildProfileSeries(selected, fractions, mode);
  assert.equal(series.length, 3);
  assert.deepEqual(series.filter(row => row.condition === "unstim").map(row => row.values), [[7, 11]]);
  assert.deepEqual(series.filter(row => row.condition === "stim").map(row => row.values), [[1, 2, 3], [4, 5, 6]]);
  const coordinate = profileCoordinateModel(series);
  assert.equal(coordinate.distinctCalibrations, true);
  assert.equal(coordinate.maxMw, 1200);
  assert.equal(coordinate.minMw, 80);
  const parentSeries = series.find(row => row.condition === "unstim");
  assert.deepEqual(profilePointEvidenceSelection(parentSeries, parentSeries.fractions[0]).entityKeys, ["protein::P16070"]);
  const splitSeries = series.find(row => row.proteoform_id === "P16070_1");
  const evidence = profilePointEvidenceSelection(splitSeries, splitSeries.fractions[0]);
  assert.deepEqual(evidence.entityKeys, ["proteoform::P16070_1"]);
  assert.deepEqual(evidence.profileColumns, ["stim1|1"]);
}

const proteinRows = selectProfileRowsForConditions(cd44Rows, fractions, "protein");
assert.equal(proteinRows.length, 1);
assert.equal(proteinRows[0].entity_type, "protein");
assert.deepEqual(proteinRows[0].values, cd44Parent.values, "Protein mode must use the independently exported parent values.");
assert.deepEqual(buildProfileSeries(proteinRows, fractions).map(row => row.values), [[7, 11], [13, 17, 19]]);

const cd101Parent = { ...cd44Parent, protein_id: "Q93033", gene_name: "CD101", entity_key: "protein::Q93033", entity_id: "Q93033" };
const cd101Split = { ...cd44Forms[1], protein_id: "Q93033", entity_key: "proteoform::Q93033_1", proteoform_id: "Q93033_1" };
const oneSplit = selectProfileRowsForConditions([cd101Parent, cd101Split], fractions, "proteoform");
assert.equal(oneSplit.length, 1);
assert.equal(oneSplit[0].entity_key, cd101Parent.entity_key);
assert.deepEqual(oneSplit[0].profile_conditions, ["unstim", "stim"]);
assert.deepEqual(oneSplit[0].values, cd101Parent.values, "A single retained split must not substitute for the independent parent profile.");

const oldBundle = selectProfileRowsForConditions(cd44Forms, fractions, "proteoform");
assert.equal(oldBundle.length, 3);
assert.match(oldBundle.find(row => row.profile_conditions.includes("unstim")).profile_label, /legacy exported profile; independent protein profile unavailable/);
assert.equal(selectProfileRowsForConditions(cd44Forms, fractions, "protein").length, 0, "Historical proteoform rows cannot fabricate an independent protein profile.");
const missingUnstim = selectProfileRowsForConditions(cd44Forms.slice(1), fractions, "proteoform");
assert.equal(missingUnstim.length, 2);
assert.ok(buildProfileSeries(missingUnstim, fractions).every(row => row.condition === "stim"));
const oneHistoricalForm = selectProfileRowsForConditions([cd44Forms[1]], fractions, "proteoform");
assert.match(oneHistoricalForm[0].profile_label, /single exported group; independent protein profile unavailable/);
assert.deepEqual(oneHistoricalForm[0].values, cd44Forms[1].values);
assert.equal(selectProfileRowsForConditions([cd44Forms[1]], unstimFractions, "proteoform").length, 0);

const zeroParent = { ...cd44Parent, values: [0, 0, 0, 0, 0] };
assert.equal(selectProfileRowsForConditions([zeroParent], fractions, "protein").length, 1);
assert.deepEqual(buildProfileSeries([zeroParent], fractions).map(row => row.values), [[0, 0], [0, 0, 0]]);
const stringProfile = { ...cd44Parent, values: "[null,null,0,0,0]" };
assert.deepEqual(selectProfileRowsForConditions([stringProfile], fractions, "protein")[0].profile_conditions, ["stim"]);
for (const mode of ["condition_mean", "individual"]) {
  assert.deepEqual(buildProfileSeries([stringProfile], fractions, mode).map(row => row.values), [[0, 0, 0]]);
  assert.equal(buildProfileSeries([{ ...cd44Parent, values: [null, null, null, null, null] }], fractions, mode).length, 0);
  assert.deepEqual(buildProfileSeries([{ ...cd44Parent, values: [null, 1, 5, null, 7] }], fractions, mode).map(row => row.values), [[null, 1], [5, null, 7]]);
}
assert.equal(selectProfileRowsForConditions([{ ...cd44Parent, values: [1e-12, 0, null, null, null] }], fractions, "protein").length, 1);
assert.equal(buildProfileSeries([{ ...cd44Parent, values: "invalid JSON" }], fractions).length, 0);

const absentFirst = { ...cd44Parent, protein_id: "ABSENT", entity_key: "protein::ABSENT", values: [null, null, null, null, null] };
const limited = profileRowsForDisplay(selectProfileRowsForConditions([absentFirst, cd44Parent], unstimFractions, "protein"), "protein", 1);
assert.equal(limited[0].protein_id, "P16070", "Missing profiles must be excluded before applying the entity limit.");
const peptide = { ...cd44Parent, entity_type: "peptide", entity_key: "peptide::PEPTIDE", values: [null, null, 0, 2, 0] };
assert.deepEqual(selectProfileRowsForConditions([peptide], fractions, "peptide")[0].profile_conditions, ["stim"]);

const replicateFractions = [
  { sample: "A1", condition: "A", fraction_order: 1, profile_column: "A1|1", calibrated_mw: 900 },
  { sample: "A1", condition: "A", fraction_order: 2, profile_column: "A1|2", calibrated_mw: 100 },
  { sample: "A2", condition: "A", fraction_order: 1, profile_column: "A2|1", calibrated_mw: 900 },
  { sample: "A2", condition: "A", fraction_order: 2, profile_column: "A2|2", calibrated_mw: 100 }
];
const replicateRow = { ...cd44Parent, values: [null, 0, 10, 10] };
const mean = buildProfileSeries([replicateRow], replicateFractions)[0];
assert.deepEqual(mean.values, [10, 5], "A missing replicate must be omitted from a mean, while an explicit zero contributes.");
assert.deepEqual(mean.fractions[0].source_profile_columns, ["A1|1", "A2|1"]);
assert.equal(buildProfileSeries([{ ...replicateRow, values: [null, null, 10, 0] }], replicateFractions, "individual").length, 1);

const stats = [
  { entity_key: "proteoform::P16070", profile_column: "unstim1|1", raw_intensity: 0, normalized_intensity: 0 },
  { entity_key: "protein::P16070", profile_column: "unstim1|1", raw_intensity: 99, normalized_intensity: 9 },
  { entity_key: "protein::P16070", profile_column: "unstim1|2", raw_intensity: 40, normalized_intensity: 4 },
  { entity_key: "protein::P16070", profile_column: "stim1|1", raw_intensity: 100, normalized_intensity: 10 },
  { entity_key: "other", profile_column: "unstim1|1", raw_intensity: 999, normalized_intensity: 999 }
];
const client = { loadShard: async () => stats };
for (const [mode, expected] of [["raw", [0, 40]], ["normalized", [0, 4]]]) {
  const values = await profileRowsForAbundance([oldBundle.find(row => row.profile_conditions.includes("unstim"))], fractions, mode, client);
  assert.deepEqual(buildProfileSeries(values, fractions)[0].values, expected);
  assert.equal(values[0].abundance_fallback, false);
  const specific = await profileRowsForAbundance([missingUnstim[0]], fractions, mode, client);
  assert.deepEqual(specific[0].values, cd44Forms[1].values, "Split profiles must not borrow parent point statistics.");
  assert.equal(specific[0].abundance_fallback, true);
}
const parentRaw = await profileRowsForAbundance([selected.find(row => row.entity_key === cd44Parent.entity_key)], fractions, "raw", client);
assert.deepEqual(buildProfileSeries(parentRaw, fractions).map(row => row.values), [[99, 40]], "Parent fallback must use the independent parent's exact source keys.");
const noStats = await profileRowsForAbundance([stringProfile], fractions, "raw", { loadShard: async () => [] });
assert.deepEqual(noStats[0].values, [null, null, 0, 0, 0]);
for (const mode of ["raw", "normalized"]) {
  const partialStats = await profileRowsForAbundance(proteinRows, fractions, mode, { loadShard: async () => [
    { entity_key: cd44Parent.entity_key, profile_column: "unstim1|1", raw_intensity: 0, normalized_intensity: 0 }
  ] });
  assert.deepEqual(partialStats[0].values, [0, null, 13, 17, 19], "A missing statistic within an available condition must stay missing, while an entirely unavailable condition can use its exported fallback.");
  assert.deepEqual(partialStats[0].abundance_fallback_conditions, ["stim"]);
  assert.equal(partialStats[0].abundance_fallback, true);
  for (const displayMode of ["condition_mean", "individual"]) {
    const partialSeries = buildProfileSeries(partialStats, fractions, displayMode);
    assert.deepEqual(partialSeries[0].values, [0, null]);
    assert.ok(!partialSeries[0].display_label.includes("exported profile fallback"));
    assert.match(partialSeries[1].display_label, /exported profile fallback/);
  }
}
const twoPeptides = { ...peptide, source_entity_keys: ["peptide::one", "peptide::two"] };
const sharedBucket = { loadShard: async () => [
  { entity_key: "peptide::one", profile_column: "stim1|1", raw_intensity: 2 },
  { entity_key: "peptide::two", profile_column: "stim1|1", raw_intensity: 3 }
] };
assert.equal((await profileRowsForAbundance([twoPeptides], fractions, "raw", sharedBucket))[0].values[2], 5, "Entities in the same shard must contribute once each.");
const mappedEvidence = { ...peptide, evidence_entity_keys: ["peptide::one"] };
assert.equal((await profileRowsForAbundance([mappedEvidence], fractions, "raw", sharedBucket))[0].values[2], 2);

const parentSeries = buildProfileSeries(selected, fractions).find(row => row.entity_key === cd44Parent.entity_key);
const evidenceSelection = profilePointEvidenceSelection(parentSeries, parentSeries.fractions[0]);
const loaded = await loadProfilePointEvidence({ loadShard: async name => name === "evidence_shards" ? [
  { entity_key: cd44Parent.entity_key, profile_column: "unstim1|1", peptide_id: "MATCH" },
  { entity_key: cd44Parent.entity_key, profile_column: "stim1|1", peptide_id: "OTHER_CONDITION" }
] : stats }, evidenceSelection);
assert.deepEqual(loaded.evidence.map(row => row.peptide_id), ["MATCH"]);
assert.deepEqual(selectProfileRowsForConditions([cd44Parent], stimFractions, "protein")[0].profile_conditions, ["stim"]);

// Exercise the renderer that also supplies the native SVG download. Missing
// fractions split paths and have no clickable evidence point; explicit 0 stays.
const coreSource = await readFile(new URL("../data_viewer/shared/viewer-core.js", import.meta.url), "utf8");
const context = vm.createContext({ queueMicrotask: () => {} });
vm.runInContext(coreSource.replace(/^import .*\r?\n/gm, "").replace(/^export /gm, ""), context);

// The displayed count includes a protein fallback alongside split groups.
// It must describe selected profiles rather than claim three proteoforms.
const profileNoteSource = coreSource.match(/        panel\.querySelector\("\[data-role='profile-note'\]"\)\.textContent = combinedConditionMode[\s\S]*?;\r?\n        const activeConditions/)[0]
  .replace(/\r?\n        const activeConditions$/, "");
const comparisonColorNoteSource = coreSource.match(/        const comparisonColorNote = peptideMode[\s\S]*?;\r?\n        panel\.querySelector\("\.cv-view-intro span"\)/)[0]
  .replace(/\r?\n        panel\.querySelector\("\.cv-view-intro span"\)$/, "");
const renderProfileNote = () => vm.runInContext(`{ ${comparisonColorNoteSource}\n${profileNoteSource} }`, context);
const profileNote = { textContent: "" };
Object.assign(context, {
  panel: { querySelector: () => profileNote },
  combinedConditionMode: true,
  visibleProfileRows: selected,
  allRows: selected,
  state: { entityLevel: "proteoform", protein: "P16070", condition: "stim" },
  findProtein: () => ({ gene_name: "CD44" }),
  conditionComparisonMode: true,
  peptideMode: false,
  colorOptions: { colorByCondition: true },
  fallbackCount: 0,
  proteinOnly: false,
  selectedIds: ["P16070"]
});
for (const combinedConditionMode of [true, false]) {
  context.combinedConditionMode = combinedConditionMode;
  renderProfileNote();
  assert.match(profileNote.textContent, /^3 of 3 selected profiles /);
  assert.match(profileNote.textContent, /in the proteoform view\./);
  assert.ok(!profileNote.textContent.includes("proteoform entities"));
}

context.combinedConditionMode = true;
context.peptideMode = true;
context.state.entityLevel = "peptide";
context.colorOptions.colorByCondition = false;
renderProfileNote();
assert.match(profileNote.textContent, /Colors highlight peptide categories; use hover readouts to identify conditions and samples\./);
assert.match(profileNote.textContent, /Line styles identify exported peptide groups; marker shapes retain specificity\./);
assert.ok(!profileNote.textContent.includes("Conditions use distinct colors"));
context.colorOptions.colorByCondition = true;
renderProfileNote();
assert.match(profileNote.textContent, /Colors identify conditions\./);
assert.match(profileNote.textContent, /Line styles identify exported peptide groups/);

// Run the actual mount-local legacy derivation with two groups per condition.
// Groups from the first condition must not exhaust a global two-group cap.
const derivationSource = coreSource.match(/    const deriveProteoformRows = data => \{[\s\S]*?\n    \};/)[0];
context.state = { maxProteoformsPerProtein: 2 };
context.findProtein = () => ({ gene_name: "LEGACY" });
context.derivationData = {
  proteinId: "LEGACY",
  profiles: [],
  peptideProfiles: Array.from({ length: 4 }, (_, groupIndex) => ["a", "b"].map(member => ({
    protein_id: "LEGACY", entity_key: `peptide::group-${groupIndex + 1}-${member}`,
    proteoform_id: `LEGACY_${groupIndex + 1}`,
    values: groupIndex < 2 ? [groupIndex + 1, 2, null, null, null] : [null, null, groupIndex + 1, 4, 5]
  }))).flat()
};
const derivedInventory = vm.runInContext(`(() => { ${derivationSource}; return deriveProteoformRows(derivationData); })()`, context);
assert.equal(derivedInventory.length, 4, "Legacy derivation must retain the full group inventory before condition selection.");
const legacyParent = { ...cd44Parent, protein_id: "LEGACY", entity_key: "protein::LEGACY", entity_id: "LEGACY" };
const selectedLegacyStim = selectProfileRowsForConditions([legacyParent, ...derivedInventory], stimFractions, "proteoform");
assert.deepEqual(Array.from(selectedLegacyStim, row => row.proteoform_id), ["LEGACY_3", "LEGACY_4"]);
assert.ok(selectedLegacyStim.every(row => row.entity_key.startsWith("proteoform::")), "The full observed inventory must determine split status before the display limit.");
assert.equal(profileRowsForDisplay(selectedLegacyStim, "proteoform", 1)[0].proteoform_id, "LEGACY_3");
assert.deepEqual(Array.from(derivedInventory[2].values), [null, null, 6, 8, 10]);

context.gapSeries = [{
  ...cd44Parent,
  values: [2, null, 0, 4, null, 6],
  fractions: Array.from({ length: 6 }, (_, index) => ({
    condition: "A", sample: "A1", fraction_order: index + 1,
    profile_column: `A1|${index + 1}`, calibrated_mw: 1200 / (index + 1)
  }))
}];
for (const abundanceMode of ["exported", "relative"]) {
  for (const scaleMode of ["linear", "log10"]) {
    const html = vm.runInContext(`profileChart(gapSeries, 0, null, () => {}, {}, ${JSON.stringify({ abundanceMode, scaleMode, plotStyle: "line_points" })})`, context);
    const polylines = [...html.matchAll(/<polyline class="cv-series[^>]+points="([^"]+)"/g)];
    assert.deepEqual(polylines.map(match => match[1].trim().split(/\s+/).length), [1, 2, 1]);
    assert.equal((html.match(/data-evidence-point=/g) || []).length, 4);
    assert.match(html, /<circle class="cv-point"[^>]*cy="337"/, "An explicit 0 must keep its plotted marker.");
    assert.ok(!html.includes('fraction 2"') && !html.includes('fraction 5"'), "Missing fractions must not expose zero-valued evidence buttons.");
    assert.match(html, /data-svg-export-id=/, "The gap-preserving SVG is the exported figure source.");
  }
}
assert.deepEqual(JSON.parse(vm.runInContext('JSON.stringify(gaussianSmooth([0, null, 10], 1))', context)).map(value => value == null), [false, true, false]);
const lineOnlyHtml = vm.runInContext('profileChart(gapSeries, 0, null, () => {}, {}, {plotStyle:"line"})', context);
assert.equal((lineOnlyHtml.match(/class="cv-point"/g) || []).length, 2, "Isolated observations must remain visible when line segments cannot represent them.");

console.log("viewer_condition_profiles_smoke_ok");
