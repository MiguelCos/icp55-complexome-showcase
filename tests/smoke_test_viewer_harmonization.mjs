#!/usr/bin/env node

import {
  acceptedProteoformRows,
  buildProfileSeries,
  evidenceRowsForSelection,
  loadProfilePointEvidence,
  panProfileRange,
  peptideMap,
  profileCoordinateModel,
  profilePointEvidenceSelection
} from "../data_viewer/shared/viewer-core.js";

function assert(condition, message) {
  if (!condition) throw new Error(message);
}

const selection = profilePointEvidenceSelection(
  {
    entity_key: "derived::PF1",
    evidence_entity_keys: ["peptide::A", "peptide::B"],
    source_entity_keys: ["peptide::A", "peptide::B"],
    display_label: "PF1 mean",
    condition: "WT"
  },
  {
    profile_column: "mean|WT|7",
    source_profile_columns: ["WT_1|7", "WT_2|7"],
    original_fraction: 9,
    calibrated_mw: 232
  }
);

assert(selection.entityKeys.join(",") === "peptide::A,peptide::B", "Explicit evidence mappings must retain their real source entity keys.");
assert(selection.profileColumns.join(",") === "WT_1|7,WT_2|7", "Condition means must retain every source profile column.");

const mirroredSeries = buildProfileSeries(
  [{ entity_key: "protein::P1", entity_type: "protein", values: [10, 20, 30] }],
  [
    { sample: "WS001", condition: "WS001", fraction_order: 1, original_fraction: 1, profile_column: "WS001|1", calibrated_mw: 900, value_index: 0 },
    { sample: "WS001", condition: "WS001", fraction_order: 2, original_fraction: 2, profile_column: "WS001|2", calibrated_mw: 400, value_index: 1 },
    { sample: "WS001", condition: "WS001", fraction_order: 3, original_fraction: 3, profile_column: "WS001|3", calibrated_mw: 100, value_index: 2 }
  ],
  "individual",
  {
    profile_x_axis: {
      display_direction: "high_mw_left",
      source_coordinate: "fraction_order",
      derived_coordinate: "calibrated_mw_kda",
      behavior_when_mw_unavailable: "increasing_fraction_left_to_right",
      mirror_profiles: true
    }
  }
);
assert(mirroredSeries.length === 1, "Mirrored profile fixture must generate one individual trace.");
assert(mirroredSeries[0].fractions.map(row => row.profile_column).join(",") === "WS001|1,WS001|2,WS001|3", "High-MW-left display labels must retain their calibrated-axis order.");
assert(mirroredSeries[0].values.join(",") === "30,20,10", "Mirrored profile vectors must reverse against the display axis.");
assert(mirroredSeries[0].fractions.map(row => row.source_profile_columns[0]).join(",") === "WS001|3,WS001|2,WS001|1", "Mirrored points must retain their source-profile evidence keys.");

assert(panProfileRange([0.2, 0.6], -0.25).every((value, index) => Math.abs(value - [0.1, 0.5][index]) < 1e-12), "Panning left must preserve the zoom width while moving toward the early-profile boundary.");
assert(panProfileRange([0.2, 0.6], 0.25).every((value, index) => Math.abs(value - [0.3, 0.7][index]) < 1e-12), "Panning right must preserve the zoom width while moving toward the late-profile boundary.");

const distinctAxes = profileCoordinateModel([
  { fractions: [{ calibrated_mw: 1000 }, { calibrated_mw: 100 }] },
  { fractions: [{ calibrated_mw: 2000 }, { calibrated_mw: 500 }, { calibrated_mw: 50 }] }
]);
assert(distinctAxes.mode === "calibrated_mw", "Complete per-lane MW vectors must activate calibrated coordinates.");
assert(distinctAxes.distinctCalibrations, "Different lane MW vectors must be detected as distinct calibrations.");
assert(distinctAxes.maxMw === 2000 && distinctAxes.minMw === 50, "The shared MW coordinate must span every plotted lane.");

const incompleteAxis = profileCoordinateModel([
  { fractions: [{ calibrated_mw: 1000 }, { calibrated_mw: null }] }
]);
assert(incompleteAxis.mode === "fraction_index", "An incomplete lane calibration must use the declared fraction-order fallback.");

const evidence = evidenceRowsForSelection([
  { entity_key: "peptide::A", profile_column: "WT_1|7", peptide_id: "A1" },
  { entity_key: "peptide::B", profile_column: "WT_2|7", peptide_id: "B1" },
  { entity_key: "peptide::A", profile_column: "WT_1|8", peptide_id: "wrong-fraction" },
  { entity_key: "peptide::C", profile_column: "WT_1|7", peptide_id: "wrong-entity" }
], selection);
assert(evidence.length === 2, "Evidence selection must use both exact source entity and source-fraction identities.");

const aggregate = acceptedProteoformRows([{
  entity_type: "proteoform", entity_key: "proteoform::O06944",
  entity_id: "O06944", protein_id: "O06944", proteoform_id: "O06944"
}])[0];
const aggregateSelection = profilePointEvidenceSelection(aggregate, {
  profile_column: "native|2", fraction_order: 2
});
const parentEvidence = [
  { entity_key: "protein::O06944", profile_column: "native|2", peptide_id: "MATCH", raw_intensity: 12 },
  { entity_key: "protein::O06944", profile_column: "other|2", peptide_id: "OTHER_CONDITION", raw_intensity: 99 }
];
const client = { loadShard: async name => name === "evidence_shards" ? parentEvidence : [] };
const recovered = await loadProfilePointEvidence(client, aggregateSelection);
assert(recovered.evidence.length === 1 && recovered.evidence[0].peptide_id === "MATCH",
  "A protein-level proteoform export must resolve its parent evidence at the exact source fraction.");
const split = acceptedProteoformRows([{ ...aggregate, proteoform_id: "O06944_1", entity_key: "proteoform::O06944_1" }])[0];
const splitSelection = profilePointEvidenceSelection(split, { profile_column: "native|2" });
assert(!(await loadProfilePointEvidence(client, splitSelection)).evidence.length,
  "A genuine split must retain its specific evidence scope.");
const primary = { entity_key: "proteoform::O06944", profile_column: "native|2", peptide_id: "PRIMARY" };
const preferred = await loadProfilePointEvidence({
  loadShard: async name => name === "evidence_shards" ? [...parentEvidence, primary] : []
}, aggregateSelection);
assert(preferred.evidence.length === 1 && preferred.evidence[0].peptide_id === "PRIMARY",
  "Explicit evidence must take precedence over the aggregate alias without double counting.");

const mapHtml = peptideMap([
  {
    protein_id: "P1",
    proteoform_id: "P1;1",
    peptide_id: "PEPTIDE",
    peptide_sequence: "PEPTIDE",
    modified_sequence: "PEP[Phospho]TIDE",
    start: 10,
    end: 16,
    protein_length: 40,
    protein_sequence: "M".repeat(40)
  }
], [
  {
    source: "identified",
    ptm_class: "phosphorylation",
    site_label: "S12",
    site_position: 12,
    modified_sequence: "PEP[Phospho]TIDE"
  },
  {
    source: "reference",
    ptm_class: "formylation",
    site_label: "N30",
    site_position: 30,
    annotation: "N-formyl residue"
  }
]);

assert((mapHtml.match(/cv-peptide-ptm-mark/g) || []).length === 1, "An identified PTM inside its source peptide must render one peptide lollipop.");
assert(mapHtml.includes("cv-peptide-ptm-mark cv-ptm-phospho"), "Identified phosphosites must use the quant phospho lollipop class.");
assert((mapHtml.match(/cv-reference-ptm-mark/g) || []).length === 1, "A nonidentified reference site must render one sequence lollipop.");
assert(mapHtml.includes("cv-reference-ptm-mark cv-ptm-formyl"), "Reference formyl sites must use the formyl lollipop class.");

const sharedConditionMapHtml = peptideMap([
  {
    protein_id: "P_SHARED",
    proteoform_id: "pf1",
    peptide_id: "SHARED_PEPTIDE",
    modified_sequence: "SHARED_PEPTIDE",
    start: 2,
    end: 8,
    protein_length: 20,
    protein_sequence: "M".repeat(20),
    condition: "",
    source_conditions: "stim;unstim"
  },
  {
    protein_id: "P_SHARED",
    proteoform_id: "pf1",
    peptide_id: "STIM_ONLY",
    modified_sequence: "STIM_ONLY",
    start: 10,
    end: 14,
    protein_length: 20,
    protein_sequence: "M".repeat(20),
    condition: "stim",
    source_conditions: "stim"
  },
  {
    protein_id: "P_SHARED",
    proteoform_id: "pf1",
    peptide_id: "UNSTIM_ONLY",
    modified_sequence: "UNSTIM_ONLY",
    start: 15,
    end: 19,
    protein_length: 20,
    protein_sequence: "M".repeat(20),
    condition: "unstim",
    source_conditions: "unstim"
  }
], [], 1, [], ["unstim", "stim"]);
assert(sharedConditionMapHtml.includes(">pf1 · unstim</div>"), "Shared peptides must render in the unstim proteoform group.");
assert(sharedConditionMapHtml.includes(">pf1 · stim</div>"), "Shared peptides must render in the stim proteoform group.");
assert(!sharedConditionMapHtml.includes(">pf1</div>"), "A shared peptide must not create a blank-condition proteoform group.");
assert((sharedConditionMapHtml.match(/SHARED_PEPTIDE/g) || []).length === 4, "One shared canonical row must render one track in each of two source conditions.");

const clippedMapHtml = peptideMap([
  {
    protein_id: "P2",
    proteoform_id: "P2;1",
    peptide_id: "OUT_OF_RANGE",
    peptide_sequence: "PEPTIDE",
    start: -4,
    end: 70,
    protein_length: 40,
    protein_sequence: "M".repeat(40)
  }
], [
  { source: "identified", ptm_class: "phosphorylation", site_label: "S55", site_position: 55 },
  { source: "reference", ptm_class: "formylation", site_label: "N41", site_position: 41 }
]);
assert(clippedMapHtml.includes("1-40"), "Peptide coordinates must be clipped to an authoritative protein-length frame.");
assert(!clippedMapHtml.includes("S55") && !clippedMapHtml.includes("N41"), "Out-of-frame PTM marks must not be rendered beyond the protein sequence frame.");

console.log("viewer_harmonization_smoke_ok");

const mapPeptide = [{ protein_id: "P", peptide_id: "MST", start: 1, end: 3 }];
const mapSites = [
  { source: "identified", ptm_class: "other", annotation: "Oxidation (UniMod:35) M1; Phospho (UniMod:21) S2", site_label: "M1", site_position: 1 },
  { source: "identified", ptm_class: "other", annotation: "Oxidation (UniMod:35) M1; Phospho (UniMod:21) S2", site_label: "S2", site_position: 2 },
  { source: "reference", ptm_class: "formyl", site_position: 1 }
];
const highlights = { unimod_ids: ["21"], semi_specific: true };
const focusedMap = peptideMap(mapPeptide, mapSites, 1, [], [], { highlights });
const allMarks = peptideMap(mapPeptide, mapSites, 1, [], [], { highlights, showAllPtms: true });
assert(focusedMap.includes("1 identified marks") && !focusedMap.includes("Formyl lollipop"), "Phospho-focused map must hide oxidation and formyl.");
assert(allMarks.includes("2 identified marks") && allMarks.includes("Formyl lollipop"), "Show all must restore identified and reference sites.");
