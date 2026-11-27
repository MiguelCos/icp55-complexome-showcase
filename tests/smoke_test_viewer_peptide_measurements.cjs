#!/usr/bin/env node

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const repository = process.argv[2] || path.resolve(__dirname, "..");
const source = fs.readFileSync(path.toNamespacedPath(path.join(repository, "data_viewer/shared/viewer-core.js")), "utf8");
const context = vm.createContext({ TextEncoder, queueMicrotask: () => {} });
vm.runInContext(source.replace(/^import .*\r?\n/gm, "").replace(/^export /gm, ""), context);
const plain = value => JSON.parse(JSON.stringify(value));

const fractions = [
  ["A1", "A", 1, 900], ["A1", "A", 2, 100],
  ["A2", "A", 1, 900], ["A2", "A", 2, 100],
  ["B1", "B", 1, 1200], ["B1", "B", 2, 400], ["B1", "B", 3, 80]
].map(([sample, condition, fraction_order, calibrated_mw], value_index) => ({
  sample, condition, fraction_order, calibrated_mw, value_index,
  profile_column: `${sample}|${fraction_order}`, original_fraction: fraction_order + 20
}));
const peptide = {
  entity_type: "peptide", entity_key: "peptide::PEPTIDE", peptide_id: "PEPTIDE",
  protein_id: "P1", proteoform_id: "P1_1", modified_sequence: "PEP(UniMod:21)TIDE",
  values: [10, 9, 30, 11, 2, 3, 4],
  proteoform_ids_by_sample: JSON.stringify({ A1: "P1_1", A2: "P1_1", B1: "P1_2" })
};
const secondPeptide = { ...peptide, entity_key: "peptide::OTHER", peptide_id: "OTHER" };
const protein = { ...peptide, entity_type: "protein", entity_key: "protein::P1" };
const initial = JSON.stringify(peptide);
const stats = [
  { entity_key: peptide.entity_key, profile_column: "A1|1", n_identified_peptides: 1, raw_intensity: 120, normalized_intensity: 100 },
  { entity_key: peptide.entity_key, profile_column: "A1|2", n_identified_peptides: 1, raw_intensity: 0, normalized_intensity: 0 },
  { entity_key: peptide.entity_key, profile_column: "A2|2", n_identified_peptides: 0, raw_intensity: 6, normalized_intensity: 5 },
  { entity_key: peptide.entity_key, profile_column: "B1|1", n_identified_peptides: 1, raw_intensity: 2, normalized_intensity: null },
  { entity_key: peptide.entity_key, profile_column: "B1|3", n_identified_peptides: 1, raw_intensity: 50, normalized_intensity: 40 },
  { entity_key: secondPeptide.entity_key, profile_column: "A1|1", n_identified_peptides: 1, raw_intensity: 999, normalized_intensity: 999 }
];
let loads = 0;
const client = {
  manifest: { sharding: { bucket_count: 1 } },
  loadShard: async name => {
    assert.equal(name, "point_stat_shards");
    loads += 1;
    return stats;
  }
};
const options = {
  plotStyle: "line_points", abundanceMode: "exported", colorByCondition: true,
  peptideStatusColors: { phosphoEnabled: true, phosphoColor: "#c2255c" }
};
const render = (rows, settings = {}) => context.profileChart(rows, 0, null, () => {}, {}, { ...options, ...settings });
const geometry = html => [...html.matchAll(/<polyline class="cv-series[^>]+points="([^"]+)"/g)].map(match => match[1]);

(async () => {
  const defaultRows = [peptide, protein];
  assert.equal(await context.profileRowsForPeptideMeasurements(defaultRows, fractions, "processed", client), defaultRows);
  assert.equal(loads, 0, "The default mode must retain lazy evidence loading.");
  const supported = await context.profileRowsForPeptideMeasurements([peptide, secondPeptide, protein], fractions, "support", client);
  assert.equal(loads, 1, "Colliding shard buckets must load and decode only once per request.");
  assert.equal(supported[2], protein, "The measurement overlay must not change non-peptide rows.");
  assert.deepEqual(plain(supported[0].values), peptide.values);
  assert.equal(supported[0].peptide_measurement_records["A1|1"].normalized_intensity, 100, "Other entities in a shared bucket must not contribute.");
  assert.equal(supported[0].peptide_measurement_records["A1|2"].supported, true, "A recorded measured zero is still a measurement.");
  assert.equal(supported[0].peptide_measurement_records["A2|2"].supported, false, "Finite intensity without an identified peptide count must not invent support.");
  const supportedSeries = context.buildProfileSeries([supported[0]], fractions, "condition_mean");
  const a = supportedSeries.find(row => row.condition === "A");
  const partial = context.peptidePointMeasurement(a, a.fractions[0]);
  assert.deepEqual(plain({ ...partial, text: "" }), {
    status: "partial", measured: 1, recorded: 1, total: 2,
    contributors: 2, measuredContributors: 1, text: ""
  });
  assert.match(partial.text, /Source support 1\/2 source fractions; 1\/2 curve contributors/);
  assert.match(partial.text, /A2\|1: no exported measurement record/);
  const b = supportedSeries.find(row => row.condition === "B");
  const unknown = context.peptidePointMeasurement(b, b.fractions[1]);
  assert.equal(unknown.status, "unknown");
  assert.match(unknown.text, /no exported measurement record/);
  assert.doesNotMatch(unknown.text, /imputed|not identified/);

  for (const mode of ["condition_mean", "individual"]) {
    const ordinarySeries = context.buildProfileSeries([peptide], fractions, mode);
    const supportSeries = context.buildProfileSeries([supported[0]], fractions, mode);
    for (const colorByCondition of [true, false]) {
      const settings = { colorByCondition, proteinColors: new Map([["P1", "#102030"]]) };
      const standardHtml = render(ordinarySeries, settings);
      const supportHtml = render(supportSeries, { ...settings, measurementMode: "support" });
      assert.deepEqual(geometry(supportHtml), geometry(standardHtml), "Support mode must preserve scientific coordinates and values.");
      assert.deepEqual([...supportHtml.matchAll(/stroke-dasharray="([^"]*)" points=/g)].map(x => x[1]), [...standardHtml.matchAll(/stroke-dasharray="([^"]*)" points=/g)].map(x => x[1]));
      assert.match(supportHtml, /data-source-support="measured"/);
      assert.match(supportHtml, /data-source-support="unknown"/);
      assert.match(supportHtml, /stroke-opacity:0.45/);
      assert.match(supportHtml, colorByCondition ? /style="fill:var\(--cv-series-1\)/ : /style="fill:#c2255c/);
      assert.match(supportHtml, /Missing records do not establish imputation/);
    }
  }

  const measured = await context.profileRowsForPeptideMeasurements([peptide], fractions, "measured", client);
  assert.equal(loads, 1, "Switching modes should reuse the reduced per-entity cache.");
  assert.deepEqual(plain(measured[0].values), [100, 0, null, null, null, null, 40]);
  const scrambled = await context.profileRowsForPeptideMeasurements([peptide], [fractions[6], fractions[0]], "measured", client);
  assert.deepEqual(plain(scrambled[0].values), [100, null, null, null, null, null, 40], "Native value indexes must survive reordered or subset fraction arguments.");
  assert.equal(context.peptidePointMeasurement(scrambled[0], fractions[6]).contributors, 1);
  const measuredMeans = context.buildProfileSeries(measured, fractions, "condition_mean");
  assert.deepEqual(plain(measuredMeans.map(row => row.values)), [[100, 0], [null, null, 40]], "Means must omit absent source measurements rather than zero-fill.");
  const measuredPoint = context.peptidePointMeasurement(measuredMeans[0], measuredMeans[0].fractions[0]);
  assert.equal(measuredPoint.contributors, 1);
  assert.equal(measuredPoint.measuredContributors, 1);
  assert.equal(measuredPoint.total, 2);
  const measuredHtml = render(measuredMeans, { measurementMode: "measured", abundanceMode: "normalized" });
  assert.match(measuredHtml, /condition means average available measurements/);
  assert.match(measuredHtml, /No smoothing is applied/);
  assert.match(measuredHtml, /cy="337"/, "A measured zero must retain its visible point.");

  for (const side of ["N", "C", ""]) {
    const semi = { ...supported[0], is_semi_specific: true, semi_specific_side: side };
    const html = render(context.buildProfileSeries([semi], fractions, "individual"), { measurementMode: "support" });
    assert.match(html, side === "C" ? /<rect class="cv-point cv-semi-point"/ : /<path class="cv-point cv-semi-point"/);
    assert.match(html, /stroke-dasharray="8 3"/);
    assert.match(html, /data-source-support="measured" style="fill:var\(--cv-series-1\)/);
  }

  const noStatsClient = { loadShard: async () => [] };
  const legacy = await context.profileRowsForPeptideMeasurements([peptide], fractions, "support", noStatsClient);
  assert.deepEqual(plain(legacy[0].values), peptide.values);
  const legacyHtml = render(context.buildProfileSeries(legacy, fractions), { measurementMode: "support" });
  assert.match(legacyHtml, /data-source-support="unknown"/);
  assert.doesNotMatch(legacyHtml, /stroke-opacity:0.45/, "Entirely unavailable provenance must keep legacy marker appearance.");
  const noMeasurements = await context.profileRowsForPeptideMeasurements([peptide], fractions, "measured", noStatsClient);
  assert.ok(noMeasurements[0].values.every(value => value === null));
  assert.match(render(context.buildProfileSeries(noMeasurements, fractions), { measurementMode: "measured" }), /No exported normalized source measurements/);

  const aliased = fractions.map(row => ({ ...row, sample: `display-${row.sample}` }));
  const mirrored = context.buildProfileSeries([supported[0]], aliased, "individual", { profile_x_axis: { mirror_profiles: true, display_direction: "high_mw_left" } });
  for (const series of mirrored) for (const fraction of series.fractions) {
    const result = context.peptidePointMeasurement(series, fraction);
    const column = fraction.source_profile_columns[0];
    assert.equal(result.measured, supported[0].peptide_measurement_records[column]?.supported ? 1 : 0);
    assert.match(result.text, new RegExp(column.replace("|", "\\|")), "Hover provenance must use the mapped native fraction, including mirrored axes.");
  }

  const controls = context.peptideTraceControls([peptide], { showPeptideMeasurements: true, peptideMeasurementMode: "support" });
  assert.match(controls, /aria-label="Source measurements"/);
  assert.match(controls, /value="support" selected/);
  assert.match(controls, /Measured values \(normalized\)/);
  assert.doesNotMatch(context.peptideTraceControls([peptide], {}), /data-peptide-measurement-mode/);
  assert.match(source, /showPeptideMeasurements: peptideMode && \["profiles", "conditions"\]\.includes\(viewMode\)/);
  assert.match(source, /profileChart\(series, measuredOnly \? 0 : state\.sigma/);
  assert.equal(JSON.stringify(peptide), initial, "The canonical input row and numeric arrays must remain unchanged.");
  console.log("viewer_peptide_measurements_smoke_ok");
})().catch(error => {
  console.error(error);
  process.exitCode = 1;
});
