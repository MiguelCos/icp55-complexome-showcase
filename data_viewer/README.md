# Standardized complexome data viewer

`data_viewer/` is the single source of truth for the pipeline's browser-based
viewers, including the static browser code and its R exporter/adapters. All
modes are static HTML/CSS/JavaScript and read the same
`complexome-viewer-v1` manifest. No R, Python, database, or Shiny process is
required after a bundle has been exported.

Start with [ARCHITECTURE.md](ARCHITECTURE.md). The similarly named folders
under `test_project_folders/*/data/output/` are generated project bundles, not
additional implementations to edit.

The public v0.1 workflow contract exposes `minimal_viewer/` and
`quant_viewer/`. `extended_viewer/` remains a power-user test surface.

## Modes

Build `cv-20261126.2` displays cleavage features in a continuous table. Each row shows native Manhattan and CCprofiler effects with adjusted p-values; peak-level tests retain their apex. Expand multiple peptide rows to compare their measured replicate profiles vertically. Each row opens and closes independently. The downloads retain the complete evidence tables.

Build `cv-20261125.2` adds **Cleavage features** after **Peptide map**. Enable
`cleavage_migration.enabled` for scientific processing and
`data_viewer.cleavage_features.enabled` for the static export. Open a row to
inspect its terminal bond, physical fractions, replicates, measured intensity,
native tests and peak partners. Double-click a row or use **Add to shortlist**
to follow that exact peptide into Profiles, Conditions and Peptide map.

In Network, a black line represents a prioritized potential cleavage-derived association.
A filled midpoint marks absence of a scored counterpart in the complete
conventional comparison for that condition and peak region. Select the line
to inspect the replicate scores, independent-parent comparison, matched
background, and original candidate-complex membership.

Build `cv-20261125.1` reads the optional top-level `peptide_highlights` manifest settings. The peptide map can show the configured PTMs or all exported sites. Historical manifests open with all sites visible.

Build `cv-20261124.1` adds **Protein position (aa)** after Sequence in the
peptide-traces table in Profiles and Conditions, including shortlisted peptides.
Positions are 1-based and include both ends. Each distinct range from the
displayed conditions appears once. Missing positions show **Unavailable**.

Build `cv-20261123.4` shows the **Preceding residue** beside the sequence
in the peptide-traces table. It is the amino acid immediately upstream of
the mapped peptide N-terminus in TermineR. A peptide starting at residue 1
shows **Protein start**. The table shows **Unavailable** for missing evidence
and **Ambiguous** when displayed peptide mappings have different known flanks.

Build `cv-20261123.3` draws group 1 with a solid line and group 2 with a
dashed line across peptide and proteoform profiles. Other assignments use
the default solid line and retain their exported labels.

Build `cv-20261123.2` opens multi-condition peptide maps with all conditions visible.
Condition lanes for each exported group appear together on the same sequence axis.

Build `cv-20261123.1` adds peptide-map shortlisting for Profiles and Conditions.

Build `cv-20261117.1` labels absent peptide specificity as `unknown` and legacy
peptide assignments without usable metadata as `Assignment unavailable` in
inventories, legends and hover readouts. Explicit native-lane unassigned entries,
the `_0` unassigned/outlier pool and declared specificity retain their meanings.
This renderer-only correction preserves scientific data and existing contracts.

Build `cv-20261116.1` compacts the dataset title, related links, tab buttons and
introductory sections through shared styles used across viewer tabs. The portal
wrapper reserves space for its footer and releases the application content
shell's full-screen minimum while the Complexome viewer is open. This gives the
embedded viewer one vertical content scrollbar with the application footer in
view. The wrapper restores the previous shell sizing when leaving the viewer.

Build `cv-20261112.2` fits the empirical network to the screen space below its
controls. The canvas uses the available width and height, with compact controls,
legend and SVG download. Resizing preserves relative node positions; dragging
and focus remain available. SVG exports retain the current canvas dimensions
and explicit external-editor styling. The application wrapper must also bound
its iframe to the outer viewport rather than expand to the iframe's content.
This is a presentation change; network membership, scores and data contracts
are unchanged. Very short or narrow windows can still require scrolling when
the controls themselves occupy the available space.

Build `cv-20261112.1` counts retained split abundance profiles separately in
each native condition. A split is available when at least one of its native
profile values is finite, including zero. Parent profiles and the `_0` peptide
pool do not increase split counts. Complete condition counts drive the protein
table and the greater-than-one filter independently of network-feature tables.
Legacy bundles without condition counts retain their aggregate display.
Existing portal uploads can acquire corrected counts by rebuilding their
runtime with the updated application materializer.

Build `cv-20261111.4` adds **Source measurements** to the peptide trace controls
in Profiles and Conditions. Standard profile keeps the existing lazy-loading
behavior. Mark source support leaves the curve unchanged and distinguishes
points with peptide-specific source records from points without an exported
record. Measured values (normalized) plots the actual normalized source values
with gaps, without display smoothing or processed-profile fallback. Measured
zeros remain zero. Condition means use available measurements and report their
native fraction contributors. Colors, peptide-group line styles and specificity
shapes retain their existing meanings.

Source records are optional. Missing records or sidecars do not establish that
a point was imputed; the UI labels the unavailable provenance explicitly.
Source support also does not establish direct identifying MS/MS acquisition.
See [Peptide measurement provenance](../docs/PEPTIDE_MEASUREMENT_PROVENANCE.md)
for preprocessing, the frozen WS001 source chain and the additional masks needed
for definitive imputation labels. This display uses existing point statistics;
it does not change scientific values or require a new evidence/data export.

Build `cv-20261111.3` adds **Color by: Condition / Peptide category** only in
the Conditions tab at Peptide level. Condition is the default; Peptide category
enables the existing phospho/semi-specific highlights and custom colors. Other
peptides use the selected protein's base color. The color key and inventory
swatches follow the active mode. Group line styles, specificity markers, visible
trace selection, search, zoom and numerical data are preserved. SVG exports use
the selected trace colors. Profiles and quantitative Contrast retain their
existing color behavior.

Build `cv-20261111.2` preserves peptide-group assignments for each native sample
in optional `proteoform_ids_by_sample` metadata. Peptide traces, inventories and
hover labels use the displayed lane's assignment. `_0` is labelled as the
unassigned/outlier pool. Peptide-map lanes distinguish exported group profiles
from candidate assignments. The source peptide memberships remain available
when a proposed split fails the pipeline's retention criteria.

The annotation merge uses the exported profile's identifiers, values and condition
metadata while adding chemistry and coordinate details from the peptide map.
Peptide visibility follows each native lane's profile observations.

For a renderer-only update to a completed bundle, use
[`scripts/rebuild_static_viewer_assets.py`](../scripts/rebuild_static_viewer_assets.py)
from the repository root. Bump the canonical cache/build identifiers first.
Both output and report directories must be new:

```bash
python scripts/rebuild_static_viewer_assets.py \
  --source-bundle /path/to/completed/data_viewer \
  --output-dir /path/to/new_run/data_viewer \
  --reports-dir /path/to/new_run/reports \
  --source-root . \
  --run-id viewer_assets_YYYYMMDD_r1 \
  --viewer-build cv-20261112.2 \
  --parent-receipt /path/to/parent/reports/viewer_export_provenance.json
```

The rebuild verifies byte-identical scientific/browser data against the parent
checksums, installs canonical runtime assets and records both source revisions.
It preserves dataset identifiers and relative data URLs. Optional `viewer_build`
and `viewer_rebuild` manifest metadata and `upstream_manifest.json` identify the
renderer derivation; readers may ignore that metadata. The parent's portal ZIP
remains a separate data artifact. The real application upload/materialization
path and installed shared-viewer version still require release acceptance.

Build `cv-20261110.4` displays full-width profile charts with a compact height,
widens the desktop sidebar by 10%, and reduces header and profile-control
spacing. The profile summary, legend, hover readout, SVG export, zoom controls
and peptide inventory appear below the chart. Narrow screens show the main
view before the protein browser.

This build selects parent or split profiles separately in each condition.
Protein level uses the independent pre-calling protein product when supplied.
Proteoform level uses multiple retained splits, or an explicitly labelled parent
fallback when at most one split is available. Missing measurements remain gaps
and missing lanes are omitted. Numeric zero retains its measured value.

Integration build `cv-20261104.1` includes condition-aware peptide maps,
complete searchable peptide inventories, explicit exported-profile precedence,
protein-only presentation and SVG export. Optional `presentation.entity_level`
set to `protein` selects protein profiles and protein migration-feature networks.
Set `proteoform_calling.enabled: false` in the standard pipeline configuration
to produce this mode directly. Native peptide maps retain condition provenance
and each profile column retains its lane's calibration. Network tooltips label
peak confidence and edge confidence separately.

Build `cv-20261102.3` resolves fraction evidence for legacy protein-level exports
shown in the proteoform selector through their matching parent evidence key.
Explicit proteoform evidence takes precedence. Peptide-map headers put the
proteoform ID first and use the full row width for the condition label.
Combined viewers can import condition-labelled `profile_point_stats_tsvs` and
`fraction_peptide_evidence_tsvs` sources. Legacy fraction indices are mapped
within each declared source condition before those tables are combined.

Build `cv-20261103.1` describes peptide-map lanes as exported group assignments.
The exporter and coordinated portal consumer count retained split abundance
profiles. Parent aggregates and candidate-only peptide assignments contribute
zero to the split-profile count. Peptide assignments remain available for inspection.

After committing a reviewed build, `python scripts/sync_viewer_assets.py
<portal-repository>` installs the canonical assets and records their commit and
SHA-256 hashes in the portal's `upstream_manifest.json`.

Build `cv-20261104.1` keeps the profile hover readout at a fixed height. Long
condition and peptide labels remain scrollable and no longer move the plotted
points during evidence clicks.

- `minimal_viewer/` and `quant_viewer/` are thin compatibility/default-mode
  routes over the same shared shell and components. Network mode opens the
  network first; quantitative mode opens Contrast first when that capability
  is present.
- Both routes share Profiles with exact-source peptide evidence, the
  sequence-aware peptide/PTM map, the draggable score-labelled network, the
  quantitative node palette, responsive behavior, and application styling.
- Quantitative-capable datasets additionally expose the single-protein
  Contrast workflow with Manhattan/CCprofiler metrics.
- `extended_viewer/` includes the quant-focus workflows and adds PTM
  exploration, called-feature browsing, feature inspection, empirical-network
  diagnostics, and optional complex tables. It is explicitly outside the
  public v0.1 workflow-manager handoff.

The public integration API is:

```js
import { mountComplexomeViewer } from "./shared/viewer-core.js";

await mountComplexomeViewer(document.querySelector("#viewer"), {
  manifestUrl: "./viewer_manifest.json",
  mode: "minimal", // or "quant"
  initialProtein: "P12345",
  initialTab: "profiles" // use "contrast" for quant
});
```

All CSS selectors are scoped below `.complexome-viewer`. Assets and manifest
paths are relative, so a generated bundle can be hosted below any base path or
embedded in an iframe.

## Portable profile interactions

The shared Profiles implementation provides the same interactions in minimal,
quant, and extended modes:

- Double-click a peptide track in **Peptide map** to add its exported trace
  to **Shortlisted peptides**. Keyboard users can focus the track and press
  Enter. **Profiles** shows the shortlist in the selected condition, and
  **Conditions** compares the available conditions. Each badge identifies
  the peptide and its parent protein. Click the badge to remove it.
  The shortlist lasts for the current viewer session.
- Peptide traces are labelled as sequence | modifications | specificity.
  Their checkboxes can hide individual traces without changing the bundle.
- Proteoform membership is encoded by line style. Optional category colors
  highlight phosphopeptides and semi-specific peptides; condition-comparison
  views continue to reserve color for condition.
- Drag across the chart background repeatedly to select progressively narrower
  intervals. Mouse-wheel/trackpad movement and double-click zoom around the
  cursor; Shift+double-click, **Out**, **In**, pan buttons, arrow keys, and
  **Reset** provide reversible navigation.
- Peptide maps retain horizontal inspection at high scale and provide **Fit
  whole sequence** to show the complete sequence coordinate span at once.
  Residue letters are condensed in this overview when they would overlap;
  increasing Map scale restores residue-level labels.

These controls are implemented entirely in shared/viewer-core.js and
shared/viewer.css. They consume existing complexome-viewer-v1 peptide fields
(peptide_sequence, modified_sequence, proteoform_id, is_semi_specific, and
semi_specific_side), so a hosting portal can adopt them without changing the
manifest or exported data.

## SVG figure export

Every rendered scientific graphic exposes a **Download SVG** control. Profiles,
point-level peptide-evidence plots, and empirical networks download native SVG
with the current displayed geometry and browser-computed styling embedded for
portable editing in publication workflows. The peptide/PTM map is emitted as a
native SVG of its lanes, tracks, PTM markers, ticks, and labels, so it opens in
vector editors that do not support SVG `foreignObject`. Exports intentionally
omit transient profile zoom-selection overlays; the current zoom range, network
node positions, and active visual styling are kept.

## Smallest supported input

The exporter accepts one wide TSV, or a list of independently produced wide
TSVs, containing an entity identifier and one or more profile columns. In a
multi-source export, rows are outer-joined by `feature_type` plus the configured
identifier and profile columns are appended in source order. Profile columns default to
`^[^|]+\\|[1-9][0-9]*$`. Optional
identity columns are `protein_id`, `entity_type`, `gene_name`, `protein_name`,
`proteoform_id`, and `peptide_id`. Missing `protein_id` and `entity_type`
default to the entity identifier and `protein`.

`protein_name` is the long human-readable protein name or description, not a
UniProt entry name such as `ADA10_HUMAN`. When it is absent from the profile
table and a configured FASTA is available, the exporter reads the description
from the matched FASTA header and preserves any explicitly supplied value.

Optional peptide, PTM, point-evidence, feature, differential-result, edge, and
complex sidecars turn on the corresponding capabilities. Missing capabilities
hide cleanly in the front end, so existing v1 bundles remain valid.

Fraction rows expose `sample`, `condition`, `replicate`,
`fraction_order`, and `profile_column`. The exporter reads those fields
from a fraction-axis/annotation TSV when supplied and otherwise infers
condition and replicate from the configured conditions and sample name.

The normalized differential contract is keyed by method, entity level/entity,
protein, contrast, and optional feature/apex. Its canonical columns include
raw and adjusted p-values, method-specific effect values, `log2fc`,
`profile_area_log2FC`, and Manhattan between/within/delta/ratio metrics.
Differential filtering is opt-in so the initial protein list is not silently
restricted by the default significance and effect thresholds.

The wide input is normalized to a long canonical `profiles.parquet` with
`entity_key`, `profile_column`, `value_type`, and numeric `value`. Browser
profile shards retain aligned value arrays for compact interactive delivery.

## Pipeline configuration

```yaml
data_viewer:
  enabled: true
  output_dir: data/output/<project>/data_viewer
  contract_version: complexome-viewer-v1
  shard_count: 256
  presentation:
    profile_x_axis:
      display_direction: high_mw_left
      source_coordinate: fraction_order
      derived_coordinate: calibrated_mw_kda
      calibration_scope: profile_column
      behavior_when_mw_unavailable: increasing_fraction_left_to_right
      mirror_profiles: false
  input:
    profile_tsv: null
    # Use this instead of profile_tsv for independently calibrated lanes.
    profile_sources:
      - path: data/output/<unstim>/viewer/combined_profiles.tsv
        metadata_json: data/output/<unstim>/viewer/combined_meta.json
        condition: unstim
      - path: data/output/<stim>/viewer/combined_profiles.tsv
        metadata_json: data/output/<stim>/viewer/combined_meta.json
        condition: stim
    # Backward-compatible profile-only list; use profile_sources whenever MW
    # calibration metadata differ between sources.
    profile_tsvs: []
    # Network-focused experiments with one lane/replicate per condition use a
    # condition-neutral union map while retaining source-condition provenance.
    peptide_map_sources:
      - path: data/output/<unstim>/minimal_viewer/peptide_map.tsv
        condition: unstim
      - path: data/output/<stim>/minimal_viewer/peptide_map.tsv
        condition: stim
    # Use explicit condition labels when independent edge files have generic
    # names that cannot safely identify their source condition.
    interaction_edges_tsvs:
      - path: data/output/<unstim>/interaction_feature_network_edges.tsv
        condition: unstim
      - path: data/output/<stim>/interaction_feature_network_edges.tsv
        condition: stim
    called_features_tsvs:
      - path: data/output/<unstim>/interaction_feature_table.tsv
        condition: unstim
      - path: data/output/<stim>/interaction_feature_table.tsv
        condition: stim
    metadata_json: null
    fraction_axis_tsv: null
    differential_results_tsv: null
    condition_proteoform_features_tsv: null
    profile_column_pattern: "^[^|]+\\|[1-9][0-9]*$"
    id_column: null
    profile_value_type: processed
  minimal:
    enabled: true
    max_network_edges: 10000
  quant:
    enabled: true
  extended:
    # Power-user mode; excluded from the public v0.1 bundle.
    enabled: false
  related_viewers: []
```

Run only the viewer export with:

```powershell
Rscript main/run_standardized_pipeline.R --config path/to/project.yaml --stages data_viewer
```

The deprecated stage names `minimal_viewer` and `explorer_app` invoke only
the corresponding static target. The latter no longer writes an RDS or launches
Shiny.

When a network-mode bundle contains at least two inferred/configured
conditions, the shared minimal viewer exposes a **Conditions** tab. It plots a
single selected protein across all conditions with condition colors and optional
individual-replicate lines. It does not add or imply a differential-abundance
table.

`profile_sources` and the backward-compatible `profile_tsvs` form are
outer-joined by `feature_type` plus the configured `id_column`; original
profile-column order is retained within each source and the sources are
appended in configured order. A `profile_sources[].metadata_json` file must
contain one finite positive `MW` value per profile column in that source. When
one source declares calibration metadata, every source must declare it. Values
are joined by exact `profile_column`, never recycled by fraction number, so
independent BN lanes may use different fraction counts and calibrations. The
profile prefix must still resolve to a condition through the project
`conditions` mapping or a fraction-axis table. For `interaction_edges_tsvs`,
use the object form above whenever the pathname itself does not state the
condition. The exporter preserves that explicit association in
condition-qualified network nodes and edges. Pair multi-condition edge inputs
with called-feature sources carrying the same explicit conditions so edge
endpoint feature IDs and called-feature IDs share one qualification rule.

For an automatically selected network focus with more than one condition (the
standard case is one replicate/BN lane per condition), the analysis-focus v0.2
contract requires the `peptide_map` output and the static manifest requires
`capabilities.peptide_map = true`. Configure `peptide_map_sources` with one
explicitly labelled source per condition. The exporter collapses exact duplicate
map records into one visual track and writes their sorted semicolon-separated
provenance to `source_conditions`; records with different coordinates,
proteoform assignments, modifications, or annotations remain distinct. This
enables the same **Peptide map** tab used by the single-condition viewer and
does not imply differential abundance.

At render time, a condition-neutral canonical row is displayed once in every
condition listed by `source_conditions`, within the corresponding proteoform
track. This is a display-only expansion: it does not duplicate the exported
canonical union, and the viewer must not create an extra unlabeled peptide-map
track for shared rows.

## Hosting

Serve the generated `data_viewer/` directory over HTTP(S). For example:

```powershell
python -m http.server 8000 --directory path/to/data_viewer
```

Then open `http://localhost:8000/`. Direct `file://` loading is unsupported
because browsers block module and data fetches from local files.

The canonical Parquet tables are retained for provenance and future API use.
The static front end fetches only small bootstrap JSON files and deterministic
JSON shards. Protein/proteoform profiles load after protein selection; peptide
profile and result shards load after protein selection. The compact
differential filter index is a separate browser sidecar used by the protein
list filters.

The default is 256 hash buckets. Large projects can raise `shard_count`; if a
single hot bucket still exceeds `max_shard_uncompressed_bytes`, the exporter
writes numbered part files and records their counts in the manifest. The data
client combines those parts transparently, and every individual browser file
still remains below the configured ceiling.

Public NV000 builds can set `capabilities.cleavage_network` to `false`. In that mode the molecular evidence table and peptide-map links remain available. The reader exposes the conventional Network tab when the bundle supplies conventional edges. [ICP55 showcase build](../docs/RUNNING.md#rebuild-the-public-interactive-viewer)
