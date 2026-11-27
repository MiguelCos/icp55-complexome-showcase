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

const fractions = [
  { sample: "unstim1", condition: "unstim", fraction_order: 1, profile_column: "unstim1|1", value_index: 0 },
  { sample: "unstim1", condition: "unstim", fraction_order: 2, profile_column: "unstim1|2", value_index: 1 },
  { sample: "stim1", condition: "stim", fraction_order: 1, profile_column: "stim1|1", value_index: 2 },
  { sample: "stim1", condition: "stim", fraction_order: 2, profile_column: "stim1|2", value_index: 3 },
  { sample: "stim1", condition: "stim", fraction_order: 3, profile_column: "stim1|3", value_index: 4 }
];
const peptide = {
  entity_key: "peptide::AFGKEM(UniMod:35)TEIEK", entity_id: "AFGKEM(UniMod:35)TEIEK",
  entity_type: "peptide", protein_id: "Q9NRK6", peptide_id: "AFGKEM(UniMod:35)TEIEK",
  proteoform_id: "Q9NRK6_0", values: [2, 4, 6, 8, 10],
  proteoform_ids_by_sample: JSON.stringify({ unstim1: "Q9NRK6_0", stim1: "Q9NRK6_1" })
};
const second = {
  ...peptide, entity_key: "peptide::KLLGLAYPER", entity_id: "KLLGLAYPER", peptide_id: "KLLGLAYPER",
  proteoform_id: "Q9NRK6_1",
  proteoform_ids_by_sample: JSON.stringify({ unstim1: "Q9NRK6_1", stim1: "Q9NRK6_2" })
};
const original = JSON.stringify([peptide, second]);

// A map union can contain a different assignment for each native lane. Its last
// annotation must not replace the shared profile's condition or identifiers.
assert.match(source, /return mergePeptideProfileAnnotation\(row, annotation\)/);
const sharedProfiles = Array.from({ length: 33 }, (_, index) => ({
  ...peptide,
  entity_key: `peptide::${index}`,
  entity_id: index === 0 ? peptide.entity_id : index === 1 ? second.entity_id : `PEPTIDE${index}`,
  peptide_id: index === 0 ? peptide.peptide_id : index === 1 ? second.peptide_id : `PEPTIDE${index}`,
  proteoform_id: index === 0 ? "Q9NRK6_0" : "Q9NRK6_1",
  condition: "",
  values: index === 32 ? [null, null, 0, 2, 3] : [0, index + 1, 0, index + 2, index + 3],
  proteoform_ids_by_sample: JSON.stringify(index === 32
    ? { stim1: "Q9NRK6_0" }
    : { unstim1: index === 0 ? "Q9NRK6_0" : "Q9NRK6_1", stim1: index === 0 ? "Q9NRK6_1" : "Q9NRK6_2" })
}));
const profileSnapshot = JSON.stringify(sharedProfiles);
for (const hasSampleAssignments of [true, false]) {
  const profileRows = sharedProfiles.map(row => {
    const profile = { ...row };
    if (!hasSampleAssignments) delete profile.proteoform_ids_by_sample;
    return profile;
  });
  for (const conditionOrder of [["unstim", "stim"], ["stim", "unstim"]]) {
    const annotations = conditionOrder.flatMap(condition => sharedProfiles.map(row => ({
      entity_key: row.entity_key,
      peptide_id: row.peptide_id,
      protein_id: row.protein_id,
      proteoform_id: condition === "unstim" ? "Q9NRK6_1" : "Q9NRK6_2",
      condition,
      source_conditions: condition,
      cleavage_specificity_class: "semi-specific",
      is_semi_specific: true,
      identified_ptm_class: "phospho",
      peptide_sequence: row.peptide_id,
      values: [999]
    })));
    const annotationByKey = new Map(annotations.map(row => [row.entity_key, row]));
    const joined = profileRows.map(row => context.mergePeptideProfileAnnotation(row, annotationByKey.get(row.entity_key)));
    joined.forEach((row, index) => {
      assert.equal(row.condition, "");
      assert.equal(row.proteoform_id, profileRows[index].proteoform_id);
      assert.equal(row.entity_key, profileRows[index].entity_key);
      assert.equal(row.values, profileRows[index].values);
      assert.equal(Object.hasOwn(row, "source_conditions"), false);
      assert.equal(Object.hasOwn(row, "Condition"), false);
      assert.equal(Object.hasOwn(row, "proteoform_ids_by_sample"), hasSampleAssignments);
      assert.equal(row.proteoform_ids_by_sample, profileRows[index].proteoform_ids_by_sample);
      assert.equal(row.is_semi_specific, true);
      assert.equal(row.identified_ptm_class, "phospho");
    });
    for (const condition of ["unstim", "stim"]) {
      const activeFractions = fractions.filter(row => row.condition === condition);
      const filtered = context.conditionEvidenceRows(joined, condition);
      const selected = context.selectProfileRowsForConditions(filtered, activeFractions, "peptide");
      const expectedRows = profileRows.filter(row => condition === "stim" || row.values[0] !== null);
      assert.equal(selected.length, condition === "unstim" ? 32 : 33);
      assert.deepEqual(plain(selected.map(row => row.peptide_id)), expectedRows.map(row => row.peptide_id));
      const series = context.buildProfileSeries(selected, activeFractions, "individual");
      const offset = condition === "unstim" ? 0 : 2;
      series.forEach((row, index) => {
        assert.deepEqual(plain(row.values), expectedRows[index].values.slice(offset, offset + activeFractions.length));
      });
      const controls = context.peptideTraceControls(selected, { fractions: activeFractions });
      assert.ok(controls.includes(peptide.peptide_id));
      assert.ok(controls.includes(second.peptide_id));
      assert.equal((controls.match(/data-peptide-visibility=/g) || []).length, expectedRows.length);
    }
  }
}
assert.equal(JSON.stringify(sharedProfiles), profileSnapshot);
const explicitProfile = { ...peptide, condition: "unstim", Condition: "unstim", source_conditions: "unstim;stim" };
const explicitMerged = context.mergePeptideProfileAnnotation(explicitProfile, { condition: "stim", Condition: "stim", source_conditions: "stim" });
assert.equal(explicitMerged.condition, "unstim");
assert.equal(explicitMerged.Condition, "unstim");
assert.equal(explicitMerged.source_conditions, "unstim;stim");
const mappedSites = [
  { condition: "unstim", start: 81, end: 90, preceding_residue: "R" },
  { condition: "stim", start: 36, end: 45, preceding_residue: "N" },
  { condition: "stim", start: 36, end: 45, preceding_residue: "N" }
];
const mappedTrace = context.mergePeptideProfileAnnotation(peptide, mappedSites);
const stimSites = context.visiblePeptideMappings(mappedTrace, ["stim"]);
assert.equal(context.precedingResidueLabel(stimSites), "N");
assert.equal(context.precedingResidueLabel(mappedSites), "Ambiguous");
assert.equal(context.precedingResidueLabel([{ start: 1 }]), "Protein start");
assert.equal(context.precedingResidueLabel([{ start: 36 }]), "Unavailable");
assert.equal(context.precedingResidueLabel([{ start: 36, preceding_residue: "NA" }]), "Unavailable");
assert.equal(context.peptidePositionLabel(stimSites), "36\u201345");
assert.equal(context.peptidePositionLabel(mappedSites), "36\u201345, 81\u201390");
assert.equal(context.peptidePositionLabel(context.visiblePeptideMappings(mappedTrace, ["other"])), "Unavailable");
assert.equal(context.peptidePositionLabel([{ start: "1", end: "1" }, {}]), "1\u20131, Unavailable");
for (const site of [{}, { start: 3 }, { start: 0, end: 3 }, { start: 3, end: 2 },
  { start: 1.5, end: 4 }, { start: 1, end: 5, protein_length: 4 }]) {
  assert.equal(context.peptidePositionLabel([site]), "Unavailable");
}
const mappedTable = context.peptideTraceControls([mappedTrace], { fractions: fractions.filter(fraction => fraction.condition === "stim") });
assert.match(mappedTable, /Preceding residue<\/th><th>Sequence<\/th><th[^>]*>Protein position \(aa\)<\/th>/);
assert.match(mappedTable, /<td>N<\/td><td[^>]*>[^<]*<\/td><td>36\u201345<\/td>/);
const withoutAnnotation = context.mergePeptideProfileAnnotation(peptide);
assert.equal(withoutAnnotation.values, peptide.values);
assert.equal(withoutAnnotation.proteoform_ids_by_sample, peptide.proteoform_ids_by_sample);

for (const mode of ["individual", "condition_mean"]) {
  const series = plain(context.buildProfileSeries([peptide, second], fractions, mode));
  assert.deepEqual(series.map(row => row.proteoform_id), ["Q9NRK6_0", "Q9NRK6_1", "Q9NRK6_1", "Q9NRK6_2"]);
  assert.deepEqual(series.map(row => row.values), [[2, 4], [6, 8, 10], [2, 4], [6, 8, 10]]);
  assert.equal(series[1].style_index, series[2].style_index, "The same exported group ID must use the same line style.");
  assert.deepEqual(series.map(row => row.style_index), [0, 0, 0, 1]);
  // A group keeps its style when plotted alone and when rows arrive in reverse order.
  for (const type of ["proteoform", "peptide"]) {
    for (const [id, style] of [["P1_2", 1], ["P1_1", 0], ["P1_3", 0]]) {
      const row = { entity_type: type, protein_id: "P1", proteoform_id: id, values: [1, 2, 3, 4, 5] };
      assert.ok(context.buildProfileSeries([row], fractions, mode).every(trace => trace.style_index === style));
    }
  }
  assert.match(context.profileHoverLabel(series[0]), /Unassigned\/outlier peptides \(Q9NRK6_0\)/);
  assert.match(context.profileHoverLabel(series[1]), /Peptide assignment Q9NRK6_1/);
  const selection = plain(context.profilePointEvidenceSelection(series[1], series[1].fractions[0]));
  assert.deepEqual(selection.entityKeys, [peptide.entity_key]);
  assert.deepEqual(selection.profileColumns, ["stim1|1"]);
}
assert.equal(JSON.stringify([peptide, second]), original, "Presentation must preserve the exported arrays and identifiers.");
const aliasedFractions = fractions.map(fraction => ({ ...fraction, sample: `display-${fraction.sample}` }));
assert.deepEqual(plain(context.buildProfileSeries([peptide], aliasedFractions)).map(row => row.proteoform_id), ["Q9NRK6_0", "Q9NRK6_1"]);
const displayFraction = {
  sample: "friendly mean", profile_column: "mean|friendly|1",
  source_profile_columns: ["unstim1|1", "stim1|1"], source_value_index: [0, 2]
};
assert.deepEqual(plain(context.peptideGroupAssignments(peptide, [displayFraction])).map(row => row.id), ["Q9NRK6_0", "Q9NRK6_1"]);

const stimFractions = fractions.filter(row => row.condition === "stim");
const stimControls = context.peptideTraceControls([peptide, second], { fractions: stimFractions });
assert.match(stimControls, /stim1 · Q9NRK6_1/);
assert.match(stimControls, /stim1 · Q9NRK6_2/);
assert.ok(!stimControls.includes("Unassigned/outlier peptides"), "A first-source unassigned label must not leak into the stimulated inventory.");
const allControls = context.peptideTraceControls([peptide, second], { fractions });
assert.match(allControls, /unstim1 · Unassigned\/outlier peptides \(Q9NRK6_0\)/);
assert.equal((allControls.match(/data-peptide-visibility=/g) || []).length, 2);

const explicitEmpty = { ...peptide, proteoform_ids_by_sample: JSON.stringify({ unstim1: "Q9NRK6_0", stim1: "" }) };
const missing = { ...peptide, proteoform_ids_by_sample: JSON.stringify({ unstim1: "Q9NRK6_0" }) };
assert.equal(context.buildProfileSeries([explicitEmpty], fractions)[1].peptide_group_label, "Unassigned peptides");
assert.equal(context.buildProfileSeries([missing], fractions)[1].peptide_group_label, "Assignment unavailable");
const legacy = { ...peptide };
delete legacy.proteoform_ids_by_sample;
assert.deepEqual(plain(context.buildProfileSeries([legacy], fractions)).map(row => row.proteoform_id), ["Q9NRK6_0", "Q9NRK6_0"]);

// Legacy metadata omission must not assert a biological assignment or specificity.
for (const scalar of [undefined, null, "", "   "]) {
  for (const nativeMap of [undefined, null, "", "invalid-json"]) {
    const row = { ...legacy, proteoform_id: scalar, proteoform_ids_by_sample: nativeMap };
    const snapshot = JSON.stringify(row);
    assert.equal(context.peptideGroupAssignments(row)[0].id, null);
    assert.equal(context.peptideGroupAssignments(row)[0].label, "Assignment unavailable");
    assert.match(context.peptideTraceControls([row], { fractions }), /Assignment unavailable/);
    assert.match(context.profileHoverLabel(row), /Assignment unavailable/);
    assert.equal(JSON.stringify(row), snapshot);
  }
}
for (const id of ["Q9NRK6", "Q9NRK6_1", "Q9NRK6_0"]) {
  const row = { ...legacy, proteoform_id: id };
  const expected = id.endsWith("_0") ? `Unassigned/outlier peptides (${id})` : id;
  assert.equal(context.peptideGroupAssignments(row)[0].label, expected);
  assert.ok(context.profileHoverLabel(row).includes(expected));
}
for (const specificity of [undefined, null, "", "   ", "unknown"]) {
  const row = { ...legacy, cleavage_specificity_class: specificity, is_semi_specific: false };
  assert.equal(context.peptideSpecificityLabel(row), "unknown");
  assert.match(context.peptideTraceControls([row], { fractions }), /<td>unknown<\/td>/);
  assert.ok(context.profileHoverLabel(row).includes(" | unknown;"));
}
for (const specificity of ["specific", "fully_specific", "Fully specific"]) {
  assert.equal(context.peptideSpecificityLabel({ cleavage_specificity_class: specificity }), "Fully specific");
}
assert.equal(context.peptideSpecificityLabel({ cleavage_specificity_class: "non_specific" }), "non specific");
assert.equal(context.peptideSpecificityLabel({ is_semi_specific: true }), "Semi-specific");
assert.equal(context.peptideSpecificityLabel({ semi_specific_side: "N" }), "N-semi-specific");
assert.equal(context.peptideSpecificityLabel({ cleavage_specificity_class: "semi-specific", semi_specific_side: "C" }), "C-semi-specific");
assert.match(context.peptideTraceControls([explicitEmpty], { fractions: stimFractions }), /Unassigned peptides/);
assert.equal(context.buildProfileSeries([explicitEmpty], fractions)[1].peptide_group_label, "Unassigned peptides");

const replicateFractions = ["A1", "A2"].flatMap((sample, index) => [1, 2].map(fraction => ({
  sample, condition: "A", fraction_order: fraction, profile_column: `${sample}|${fraction}`, value_index: index * 2 + fraction - 1
})));
const replicatePeptide = { ...peptide, values: [2, 4, 6, 8], proteoform_ids_by_sample: JSON.stringify({ A1: "Q9NRK6_1", A2: "Q9NRK6_2" }) };
const mean = context.buildProfileSeries([replicatePeptide], replicateFractions)[0];
assert.deepEqual(plain(mean.values), [4, 6]);
assert.equal(mean.proteoform_id, "");
assert.match(mean.peptide_group_label, /A1 \(Q9NRK6_1\).*A2 \(Q9NRK6_2\)/);

const mapRows = ["unstim", "stim"].flatMap(condition => ["Q9NRK6_1", "Q9NRK6_2"].map((id, index) => ({
  protein_id: "Q9NRK6", peptide_id: `${condition}-${id}`, peptide_sequence: "PEPTIDE", proteoform_id: id,
  condition, start: index * 15 + 1, end: index * 15 + 7, protein_length: 720
})));
const retained = ["Q9NRK6_1", "Q9NRK6_2"].map(id => ({
  entity_type: "proteoform", protein_id: "Q9NRK6", proteoform_id: id, values: [null, null, 1, 2, 3]
}));
const map = context.peptideMap(mapRows, [], 1, [], ["unstim", "stim"], { profiles: retained, fractions });
assert.match(map, /Q9NRK6_1 · unstim · Candidate assignment/);
assert.match(map, /Q9NRK6_1 · stim · Retained group/);
const laneLabels = [...map.matchAll(/class="cv-map-label cv-map-group-label"[^>]*>([^<]+)</g)].map(match => match[1]);
assert.deepEqual(laneLabels, [
  "Q9NRK6_1 · unstim · Candidate assignment", "Q9NRK6_1 · stim · Retained group",
  "Q9NRK6_2 · unstim · Candidate assignment", "Q9NRK6_2 · stim · Retained group"
]);
const stimSite = { source: "identified", condition: "stim", site_position: 3, ptm_class: "phospho" };
const bothConditions = context.peptideMap(mapRows, [stimSite], 1, [], ["unstim", "stim"]);
assert.equal((bothConditions.match(/class="cv-peptide-ptm-mark cv-ptm-phospho"/g) || []).length, 1);
assert.ok(!context.peptideMap(mapRows, [], 1).includes("Candidate assignment"), "Legacy callers without profile context must keep assignment-only labels.");

console.log("viewer_peptide_assignments_smoke_ok");
