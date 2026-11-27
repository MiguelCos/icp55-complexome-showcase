import assert from "node:assert/strict";
import { acceptedProteoformRows, conditionEvidenceRows, peptideTraceControls,
  profileRowsForDisplay, profilePointEvidenceSelection } from "../data_viewer/shared/viewer-core.js";
import { ComplexomeDataClient } from "../data_viewer/shared/data-client.js";

const rows = [
  { peptide_id: "mito", condition: "Mito" },
  { peptide_id: "shared", source_conditions: "Mito;Soluble" },
  { peptide_id: "legacy" }
];
assert.deepEqual(conditionEvidenceRows(rows, "Soluble").map(row => row.peptide_id), ["shared", "legacy"]);
assert.equal(conditionEvidenceRows(rows, "all").length, 3);
const profile = { entity_type: "proteoform", protein_id: "P1", proteoform_id: "P1", values: [2, 5] };
assert.deepEqual(acceptedProteoformRows([profile])[0].values, [2, 5]);
assert.match(acceptedProteoformRows([profile])[0].profile_label, /protein-level export/);
const peptides = Array.from({ length: 280 }, (_, index) => ({
  entity_type: "peptide", entity_key: `peptide::${index}`, peptide_sequence: `SEQ${index}`
}));
assert.equal(profileRowsForDisplay(peptides, "peptide", 12).length, 280);
assert.equal((peptideTraceControls(peptides).match(/data-peptide-visibility=/g) || []).length, 280);
assert.deepEqual(profilePointEvidenceSelection({
  entity_key: "proteoform::P1_1", source_entity_keys: ["peptide::one"]
}, { profile_column: "Soluble1|4" }).entityKeys, ["proteoform::P1_1"]);
globalThis.window = { location: { href: "http://localhost/" } };
const client = new ComplexomeDataClient("/bundle/viewer_manifest.json");
assert.equal(client.resolve("browser/proteins.json"), "http://localhost/bundle/browser/proteins.json");
client.manifest = { checksums: { "browser/proteins.json": "sha256:abc" } };
assert.equal(new URL(client.resolve("browser/proteins.json")).searchParams.get("cv"), "abc");
console.log("ch005_viewer_smoke_ok");
