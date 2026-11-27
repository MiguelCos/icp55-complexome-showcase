# Extended Complexome Viewer Pipeline Data Contract

## Native-condition follow-up integration

The standard producer preserves sample-specific calibrated MW values in profile
column order. Peptide-map rows carry optional condition provenance. The adapter
retains identical peptides observed in different conditions until their union
is formed with explicit source-condition metadata.

Empirical network pair tables carry peak q-values. The exporter stores those
as optional `source_peak_qvalue` and `target_peak_qvalue` fields. The runtime and
portal preserve `qvalue` as edge confidence only when the source supplies an
edge-specific value. Optional endpoint apex, MW and feature-status fields survive
portal packaging and materialization. Older tables can omit these fields.
The dictionary identity remains version 1.0.0.

Network feature IDs use protein, group membership and migration coordinates.
Reordering the source rows preserves these IDs. Exact duplicate calls collapse
to one feature and conflicting calls for the same identity fail explicitly.
Edge IDs use both endpoint feature identities so different peak pairs with the
same parent proteins and mean apex remain separate.

Status: implemented pipeline-side transfer contract  
Contract version: `1.0`  
Applies to: complexome pipeline terminal exports and portal-ready viewer bundles

## 1. Purpose

### Retained-profile counts

The static exporter and portal materializer derive browser protein-index counts
from retained primary abundance profiles and native sample-to-condition mapping.
`n_proteoforms` counts distinct available split IDs across the dataset.
`called_proteoform_counts` provides the count in each known condition, including
explicit zero. `called_proteoform_count` is the largest condition count when a
complete native mapping is available and uses the aggregate count otherwise.
Parent IDs and the `_0` peptide pool are excluded. Availability requires at
least one finite abundance value in the condition, with zero remaining valid.
Network-feature admission and peptide-map assignments do not determine these
counts. Missing condition metadata retains aggregate counts with unavailable
condition detail.

These existing browser-index fields are generated from transferred profiles.
This correction uses portal transfer `1.0` and dictionary `1.0.0` with their
existing identity. Rebuilt indexes and runtimes receive a new derived revision
linked to their original scientific runs.

### Independent protein abundance

The standard producer retains two internal protein-level products.
`protein_traces_independent.rds` quantifies `pep_traces_filtered` with the
configured protein-level top-N settings before proteoform-related filtering.
`protein_traces_list.rds` retains the post-calling peptide-pool quantification
used by existing downstream analyses. Both products keep native sample axes.

Terminal viewer exports prefer the independent product for `protein` rows and
retain the supplied called-group profiles for `proteoform` rows. The optional
input path is `paths.protein_traces_independent_rds`. Historical exports without
this artifact remain readable. Their terminal export records the actual source
in `protein_abundance_source.tsv` and the existing metadata comments.

These products use the existing entity types and profile columns. The portal
dictionary identity stays at version `1.0.0`. A reader cannot infer the peptide
eligibility basis from `entity_type` alone, so provenance must accompany exports.
The shared viewer selects split profiles separately per condition, using the
available parent profile when at most one split is retained. Missing lanes and
points remain distinct from measured zero abundance.

### Protein-only presentation extension

Integration build `cv-20261102.1` adds the optional manifest field
`presentation.entity_level` with the single supported value `protein`. The
producer preserves it when repackaging a static bundle, and the coordinated
portal consumer carries it into the browser runtime. Protein-only packages
must contain zero proteoform profile entities. Omission retains legacy behavior.
Network capability and condition identities remain independently declared.

This additive manifest extension uses dictionary `1.0.0` with its existing
normalized-byte identity. The producer and consumer updates must be released
together because older strict consumers reject the additional manifest field.

This document defines what the complexome analysis pipeline must produce so that
an extended complexome dataset can be validated, transferred, registered, and
rendered by the Proteomics Viewer.

The contract separates four concerns:

1. the three-file core needed by every dataset;
2. the experiment mode, `network` or `quantitative`;
3. independently declared viewer capabilities;
4. the transport package used to move the resulting artifacts into the portal.

The contract is deliberately capability-based. It does not require every
experiment to generate meaningless empty tables merely to satisfy a fixed file
count. A complete dataset can contain seven or more logical artifacts, while a
valid core dataset always starts with three.

The words **MUST**, **MUST NOT**, **SHOULD**, **SHOULD NOT**, and **MAY** are
normative requirements in this document.

### 1.1 Relationship to the static viewer bundle

The repository has two deliberately different physical contracts:

| Contract | Purpose | Layout |
| --- | --- | --- |
| `complexome-viewer-v1` | Self-contained static browser bundle | Canonical Parquet, browser JSON/shards, and thin application entrypoints. |
| Portal transfer `1.0` | Validated data ingestion by a server-owned shared viewer | Flat TSV/JSON payload, optional evidence-shard directory, and data-only ZIP. |

The transfer exporter adapts canonical static-bundle tables; it does not replace
the working static viewer. The two manifests MUST retain different contract
identifiers.

The machine-readable transfer-manifest schema is
`data_viewer/portal_bundle.schema.json`. The complete artifact data dictionary
is `data_viewer/schema/portal_data_dictionary_v1.0.0.json`, validated by
`data_viewer/schema/portal_data_dictionary.schema.json`. The dictionary is the
authoritative machine-readable definition of artifact paths, mode presence,
columns and metadata fields, primitive types, nullability, allowed values,
ranges, keys, and foreign-key relationships. Cross-file or scientific semantic
checks that JSON Schema cannot express remain mandatory in the R validator and
at server ingestion.

The pipeline writer and package validator MUST load the same dictionary. Every
new transfer manifest MUST record its dictionary ID, semantic version, and
SHA-256. Changing a required field or its meaning requires a dictionary version
change and, when compatibility changes, a transfer-contract version change.

### 1.2 Implementation status (2026-08-06)

Implemented pipeline-side:

- explicit `network` and `quantitative` presentation metadata in new static
  manifests;
- capability-derived mode validation;
- SHA-256 generation and verification for new static bundles;
- a separate flat portal exporter from in-memory canonical tables or an
  existing complete `complexome-viewer-v1` canonical Parquet layer;
- general TSV sanitation, LF output, deterministic network identity repair,
  JavaScript UTF-16 evidence sharding, cross-file validation, manifest-last
  writing, atomic promotion, validation/admin reports, and root-level ZIP;
- separation of abundance and profile-distance differential results;
- versioned data dictionary consumption by both writer and validator;
- Draft 2020-12 validation of both manifest schemas and the dictionary
  meta-schema, plus dictionary-driven required-field, type, key, and
  relationship mutation tests;
- package artifact-manifest size and SHA-256 verification.
- one harmonized shared static application for network and quantitative
  presentations, with quantitative visual styling as the common baseline;
- exact-source peptide evidence under profile-point selection;
- persistent network focus, coupled node dragging, and visible interaction
  scores; and
- regenerated NV000 and WS001 static bundles with paired browser evidence at
  desktop, mobile, and both sides of the responsive breakpoint.
- analysis-focus contract `complexome-analysis-focus-v0.2`, which selects the
  network path for multi-condition designs below quantitative replicate depth,
  activates interaction scoring, and requires a condition-union peptide map
  for the resulting static viewer.

Historical bundles do not become compliant automatically. The July NV000 and
WS001 monolithic/static fronts are retained only as `legacy v2` visual
comparison fixtures. The pre-v0.4 NV000 and WS001 static bundles were
regenerated from byte-identical shared application assets on 2026-08-05. The
current source adds the v0.4 orientation, light-theme, peptide-boundary, and
multi-condition changes; it requires artifact regeneration as recorded in the
v0.4 report. The unchanged NV000 portal package and schema validation remain recorded in
`docs/work_reports/2026-08-04_viewer_export_schema_corroboration_v0_2.md`;
application implementation and browser evidence are recorded separately in
`docs/work_reports/2026-08-05_viewer_gui_harmonization_v0_3.md`, with current
source/transfer status in
`docs/work_reports/2026-08-05_viewer_multicondition_and_display_v0_4.md`.

The internal static-bundle manifest also permits a transient `calibration`
presentation for uncalibrated first-pass review. `calibration` is not a portal
transfer mode; the portal exporter accepts final `network` and `quantitative`
datasets only.

## 2. Design decision: one viewer, two dataset modes

The web application MUST use one extended complexome viewer implementation.
`network` and `quantitative` are dataset modes and default presentations, not
separate applications. The existing static-bundle directories `minimal_viewer`
and `quant_viewer` are compatibility entrypoints, not transfer-mode names.

The manifest MUST declare:

```json
{
  "dataset_mode": "network",
  "presentation": {
    "default_view": "network",
    "application": "shared_web_viewer",
    "compatibility_entrypoint": "minimal_viewer"
  },
  "capabilities": {
    "profiles": true,
    "network": true,
    "differential_abundance": false
  }
}
```

The mode defines the minimum meaningful feature set for an experiment. The
capability map declares what is actually present and is authoritative for UI
visibility and validation.

### 2.1 `network` mode

`network` is intended for experiments whose primary collaborator-facing view is
the derived interaction/co-complex network. It does not require differential-
abundance results.

A valid `network` package MUST provide:

- the three core artifacts;
- `network_edges.tsv`;
- `capabilities.profiles = true`;
- `capabilities.network = true`.

Differential results are not required for network mode. When they are genuinely
available they MAY be included and declared; the current WS001 datasets do not
provide them.

`network` mode MAY contain two or more independently processed conditions. In
that case, the package MUST preserve condition-qualified profile prefixes and
sample metadata. A shared viewer MAY expose a condition-comparison profile
workspace when the bundle contains at least two condition groups; that
workspace MUST NOT be labelled or interpreted as differential abundance unless
the quantitative artifacts and capability are present.

Peptide maps, point statistics, peptide evidence, and enriched node metadata MAY
be present.

### 2.2 `quantitative` mode

`quantitative` is intended for experiments with profiles and differential-
abundance results for one or more declared contrasts. A network is useful but
optional. This permits quantitative experiments such as NV000 to be transferred
without inventing or requiring an interaction network.

A valid `quantitative` package MUST provide:

- the three core artifacts;
- `differential_abundance.tsv`;
- at least one contrast in `metadata.json`;
- `capabilities.differential_abundance = true`.

Other evidence capabilities remain optional. When a real network is present,
the quantitative package SHOULD include it and declare `capabilities.network =
true`; its absence does not invalidate quantitative mode.

### 2.3 Mode and capabilities are not interchangeable

The following combinations are invalid:

- `dataset_mode = quantitative` without a DA table;
- `dataset_mode = quantitative` without a declared contrast;
- either mode without profiles;
- `dataset_mode = network` without a network edge table.

Mode selects the collaborator-facing initial view. Capabilities remain
authoritative for every additional tab. A network-focused package MAY contain
differential results, and a quantitative package MAY contain a network, when
those artifacts are real and declared.

## 3. Artifact layers and file counts

### 3.1 Universally required core: three files

Every package MUST contain:

```text
viewer_manifest.json
metadata.json
profiles.tsv
```

These files provide discovery, provenance/calibration, and the main profile
matrix.

### 3.2 Mode-required artifacts

| Mode | Additional required artifact | Minimum physical files |
| --- | --- | ---: |
| `network` | `network_edges.tsv` | 4 |
| `quantitative` | `differential_abundance.tsv` | 4 |

`network_nodes.tsv` is not mode-required because the current browser can derive
nodes from edge endpoints. It is an optional enrichment artifact.

### 3.3 Optional capabilities

| Capability | Artifact | Purpose |
| --- | --- | --- |
| `peptide_map` | `peptide_map.tsv` | Sequence coordinates, proteoform membership, processing features, and PTMs. |
| `point_stats` | `profile_point_stats.tsv` | Raw intensity and peptide-count detail for a selected profile point. |
| `peptide_evidence` | evidence shards | Peptide-level evidence behind a selected profile/fraction. A monolithic table MAY remain outside the portal payload as an analysis/archive artifact. |
| `network_nodes` | `network_nodes.tsv` | Rich labels and feature-count metadata for network nodes. |
| `sample_annotations` | `sample_annotations.tsv` | Structured sample/replicate/condition information when inline metadata is insufficient. |
| `differential_profile` | `profile_differential.tsv` | Exploratory profile-shape tests, including Manhattan distance results; not abundance fold changes. |

These capabilities remain optional for generic third-party packages. The
standardized analysis-focus network export defined in section 8.2.1 is more
specific: when it contains more than one condition, `peptide_map` is required.

### 3.4 Full current-feature package

A fully detailed network dataset normally contains these seven logical data roles:

```text
viewer_manifest.json
metadata.json
profiles.tsv
network_edges.tsv
peptide_map.tsv
profile_point_stats.tsv
profile_peptide_evidence_shards/
```

It MAY additionally contain `network_nodes.tsv`. A quantitative dataset requires
`differential_abundance.tsv` and MAY include `profile_differential.tsv` and a
network. The shard directory is one logical artifact even though it contains
multiple physical files.

The contract does not define “valid” by an exact total file count. Validity is
determined by core requirements, mode requirements, and declared capabilities.

## 4. Standard directory and naming layout

The portal payload MUST have a flat root plus explicitly named subdirectories:

```text
viewer_manifest.json
metadata.json
profiles.tsv
network_edges.tsv
differential_abundance.tsv                 # quantitative only
profile_differential.tsv                   # optional exploratory profile-shape tests
peptide_map.tsv                             # optional
profile_point_stats.tsv                    # optional
network_nodes.tsv                          # optional
sample_annotations.tsv                     # optional
profile_peptide_evidence_shards/            # optional
  profile_peptide_evidence_000.tsv
  profile_peptide_evidence_001.tsv
  ...
```

Rules:

- Names MUST be lowercase snake case, with the exact reserved names above.
- The package MUST NOT add a wrapping `minimal_viewer/` directory.
- The pipeline-generated standalone `index.html` MUST NOT be included in the
  portal payload. The portal serves a shared viewer application.
- Paths in `viewer_manifest.json.files` MUST be relative to the package root.
- File paths MUST use `/`, including when generated on Windows.
- Paths MUST NOT contain `..`, a drive letter, a URI scheme, or a leading `/`.
- Source provenance MAY record external paths, but runtime `files` entries MUST
  remain portable and relative.

## 5. Text and separator standard

All TSV files MUST use the same serialization rules:

- Encoding: UTF-8 without a byte-order mark.
- Column delimiter: one literal tab character (`U+0009`).
- Record delimiter: LF (`U+000A`). CRLF input MUST be normalized to LF.
- Header: exactly one header line.
- Decimal separator: `.`.
- Thousands separators: forbidden in numeric fields.
- Boolean values: lowercase `true` or `false`.
- Missing values: empty field, unless a column explicitly defines another
  representation.
- Every logical record MUST occupy exactly one physical line.
- Field values MUST NOT contain tabs, carriage returns, or line feeds.
- Human-readable multiline text MUST be flattened with ` | ` before writing.
- Quoting MUST NOT be relied on to preserve embedded tabs or newlines. The
  current browser parser is a delimiter splitter, not an RFC CSV/TSV parser.

A historical AW001 test bundle violated this rule in `network_nodes.tsv`: most
`label` values contained a literal newline. The pipeline writer MUST sanitize
all character fields, not only the known label column.

JSON files MUST use:

- UTF-8 without a byte-order mark;
- standard JSON, not JSON5;
- double-quoted property names and strings;
- finite numeric values only; `NaN` and `Infinity` are forbidden;
- an object as the top-level value.

## 6. Identifier and coordinate conventions

### 6.1 Stable identifiers

`Viewer_ID` is the canonical feature identifier for the exported package.

It MUST be:

- non-empty;
- unique within `profiles.tsv`;
- stable when the same pipeline result is repackaged;
- free of tabs and line breaks;
- used consistently by point statistics, evidence, and DA results.

The pipeline MUST NOT generate an ID solely from output row position.

Recommended conventions:

- protein: canonical protein/accession ID;
- proteoform: `<protein_id>_<stable_proteoform_number>`;
- peptide: a stable peptide feature ID, not only the unmodified sequence when
  sequence/modification/charge combinations can differ.

`protein_id`, `proteoform_id`, `peptide_id`, and `node_id` MUST have one meaning
throughout the package. Producers MUST NOT alternate between accession, gene,
and display label in the same identifier column.

### 6.2 Coordinates and indexes

- Protein sequence coordinates MUST be one-based and inclusive.
- A peptide MUST satisfy `1 <= start <= end <= protein_length`.
- `profile_index` MUST be one-based and refer to the ordered profile columns in
  `profiles.tsv`.
- Fraction numbers in profile column names MUST be positive integers.
- Array positions in JSON are naturally zero-based internally, but JSON metadata
  MUST describe biological fractions by their explicit fraction number.

## 7. `viewer_manifest.json`

### 7.1 Required top-level fields

```json
{
  "viewer": "extended_complexome_viewer",
  "contract_version": "1.0",
  "data_dictionary": {
    "id": "https://complexome.dev/schema/portal-data-dictionary/1.0.0",
    "version": "1.0.0",
    "sha256": "sha256:<64 lowercase hexadecimal characters>"
  },
  "dataset_id": "nv000_icp55_quant_v1",
  "dataset_mode": "quantitative",
  "presentation": {
    "default_view": "quantitative",
    "application": "shared_web_viewer",
    "compatibility_entrypoint": "quant_viewer"
  },
  "created_at": "2026-08-04T14:00:00+02:00",
  "files": {},
  "capabilities": {},
  "id_column": "Viewer_ID",
  "profile_columns": [],
  "rows": {},
  "checksums": {}
}
```

Definitions:

| Field | Requirement | Meaning |
| --- | --- | --- |
| `viewer` | MUST | Exact viewer family identifier. |
| `contract_version` | MUST | Data contract version, initially `1.0`. |
| `data_dictionary` | MUST | Exact dictionary ID, version, and SHA-256 used by the writer and validator. |
| `dataset_id` | MUST | Stable machine-readable dataset slug. |
| `dataset_mode` | MUST | `network` or `quantitative`. |
| `presentation` | MUST | Default shared-viewer presentation and optional compatibility entrypoint. |
| `created_at` | MUST | ISO 8601 timestamp with timezone. |
| `files` | MUST | Runtime artifact map. |
| `capabilities` | MUST | Explicit capability booleans. |
| `id_column` | MUST | Canonical profile identifier column. |
| `profile_columns` | MUST | Ordered profile columns, matching the TSV header. |
| `rows` | MUST | Logical data row counts per artifact. |
| `checksums` | MUST | SHA-256 per physical data file. |

### 7.1 Profile x-axis presentation

`presentation.profile_x_axis` is an additive contract 1.0 extension for new
packages. It defines how a viewer renders profiles without changing the source
matrix, profile-column order, profile indexes, point-stat joins, or peptide
evidence joins. Older compliant 1.0 packages may omit it; new pipeline exports
write it.

```json
{
  "presentation": {
    "default_view": "network",
    "application": "shared_web_viewer",
    "compatibility_entrypoint": "minimal_viewer",
    "profile_x_axis": {
      "display_direction": "high_mw_left",
      "source_coordinate": "fraction_order",
      "derived_coordinate": "calibrated_mw_kda",
      "calibration_scope": "profile_column",
      "behavior_when_mw_unavailable": "increasing_fraction_left_to_right",
      "mirror_profiles": true
    }
  }
}
```

Rules:

- `display_direction` is currently `high_mw_left`.
- `source_coordinate` is always `fraction_order`; this remains the stable
  source key for profile, point-stat, and peptide-evidence joins.
- `derived_coordinate` is `calibrated_mw_kda`, represented by the aligned
  `metadata.MW` values in portal packages.
- `calibration_scope = profile_column` states that each MW value belongs to
  exactly one ordered profile column. Consumers MUST NOT assume that two
  samples or conditions share an MW value merely because their
  `fraction_order` values are equal.
- Independent BN lanes MAY have different fraction counts and calibration
  curves. Their MW vectors are concatenated in exact `profile_columns` order;
  every lane that declares a calibration MUST provide a complete finite,
  positive vector for its own profile columns.
- `behavior_when_mw_unavailable` preserves increasing source fraction order;
  it prevents an uncalibrated first pass from claiming a molecular-weight
  orientation it cannot support.
- `mirror_profiles = true` maps the source profile vector in reverse across the
  display axis. Consumers MUST keep the original source profile column with
  each rendered point, and MUST query point statistics and peptide evidence by
  that source column.
- The declaration is a rendering transform, not permission to reorder
  `profiles.tsv`, `profile_columns`, `metadata.MW`, or `profile_index`.

### 7.2 Standard `files` keys

```json
{
  "files": {
    "metadata": "metadata.json",
    "profiles": "profiles.tsv",
    "network_edges": "network_edges.tsv",
    "differential_abundance": "differential_abundance.tsv",
    "profile_differential": "profile_differential.tsv",
    "peptide_map": "peptide_map.tsv",
    "profile_point_stats": "profile_point_stats.tsv",
    "profile_peptide_evidence_shards": {
      "0": "profile_peptide_evidence_shards/profile_peptide_evidence_000.tsv",
      "1": "profile_peptide_evidence_shards/profile_peptide_evidence_001.tsv"
    },
    "profile_peptide_evidence_shard_count": 64,
    "network_nodes": "network_nodes.tsv",
    "sample_annotations": "sample_annotations.tsv"
  }
}
```

Rules:

- The manifest MUST omit unused scalar file keys rather than name nonexistent
  files.
- Empty evidence buckets MUST be omitted from the shard map.
- The declared shard count MUST remain the modulus used for every bucket,
  including absent buckets.
- `files.index` and `files.manifest` are unnecessary for portal packages and
  SHOULD be omitted.

### 7.3 Capabilities

The initial capability vocabulary is:

```json
{
  "capabilities": {
    "profiles": true,
    "network": true,
    "network_nodes": true,
    "differential_abundance": true,
    "differential_profile": true,
    "peptide_map": true,
    "point_stats": true,
    "peptide_evidence": true,
    "sample_annotations": false
  }
}
```

For every `true` value, its required artifact MUST exist. A file MAY NOT be
silently missing when the capability is true. A present artifact SHOULD have a
true capability; validation SHOULD reject ambiguous packages.

`presentation.default_view` MUST equal `dataset_mode`. Portal servers MUST use
that field only to select the initial workspace. They MUST continue to gate
network, differential, evidence, and annotation panels from `capabilities`.

### 7.4 Checksums

Checksums SHOULD be keyed by relative physical path:

```json
{
  "checksums": {
    "metadata.json": "sha256:<hex>",
    "profiles.tsv": "sha256:<hex>",
    "profile_peptide_evidence_shards/profile_peptide_evidence_000.tsv": "sha256:<hex>"
  }
}
```

The checksum MUST be computed after final serialization and before ZIP creation.

## 8. `metadata.json`

### 8.1 Required common metadata

```json
{
  "MAINTITLE": "AW001 Biology Main – proteoform-aware complexome",
  "SHORT": "AW001_BIOLOGY_MAIN_V03",
  "COMMENTS": "Project and processing summary.",
  "LEGEND": "MS intensity per fraction versus fraction number.",
  "VERSION": "pipeline-v0.3",
  "SPECIES": "Synechocystis sp. PCC 6803",
  "TAXONOMY_ID": 1148,
  "PIPELINE": "proteoform-aware complexome pipeline",
  "SOURCE_LEVEL": "combined",
  "ID_COLUMN": "Viewer_ID",
  "FEATURE_TYPE_COLUMN": "feature_type",
  "PROFILE_COLUMN_PATTERN": "^[^|]+\\|[1-9][0-9]*$",
  "MW": [2919.27, 2874.01, 2829.44]
}
```

Rules:

- `ID_COLUMN` MUST equal the manifest `id_column`.
- `TAXONOMY_ID` MUST be a positive integer.
- `PROFILE_COLUMN_PATTERN` MUST identify exactly the manifest profile columns.
- `MW` MUST contain exactly one finite positive numeric value per profile
  column.
- MW order MUST match profile-column order directly. Separate profile prefixes
  MAY therefore contribute different calibration sequences and different
  numbers of fractions in one package.
- `SOURCE_LEVEL` MUST describe the exported table level, for example `combined`,
  `protein`, or `proteoform`.
- Metadata SHOULD include software versions, configuration hash, source checksums,
  and creation timestamps for reproducibility.

### 8.2 Sample structure

For multi-condition or replicated experiments, metadata MUST describe how profile
columns relate to biological samples:

```json
{
  "samples": [
    {
      "sample_id": "WT_R1",
      "condition": "WT",
      "replicate": 1,
      "profile_prefix": "WT_R1",
      "batch": "batch_1"
    },
    {
      "sample_id": "TREAT_R1",
      "condition": "TREAT",
      "replicate": 1,
      "profile_prefix": "TREAT_R1",
      "batch": "batch_1"
    }
  ]
}
```

`profile_prefix` is the portion before the final `|fraction` suffix. It MUST
match at least one profile column.

If sample metadata is too large or tabular, the pipeline MAY emit
`sample_annotations.tsv` and set `capabilities.sample_annotations = true`.

### 8.2.1 Multi-condition network-viewer package

A network-mode package MAY contain profiles from more than one independently
processed condition. This is a comparison package, not a quantitative analysis
package: it MUST retain each source profile prefix and source fraction order,
MUST expose the condition for every sample/fraction, and MUST NOT set or imply
`differential_results` merely because more than one condition is present.

The static-viewer capability `multi_condition_profiles = true` means at least
two non-empty condition values occur in the exported fraction axis. It enables
the non-statistical condition-comparison profile workspace. A valid package may
therefore have all of the following at once:

```json
{
  "presentation": {
    "dataset_mode": "network",
    "default_view": "network",
    "application_entrypoint": "minimal_viewer"
  },
  "capabilities": {
    "profiles": true,
    "multi_condition_profiles": true,
    "network": true,
    "peptide_map": true,
    "differential_results": false
  }
}
```

The standardized pipeline classifies a design with at least two conditions but
fewer than two replicates per condition as `network` by default. For a final
calibrated export in that path, the machine-readable analysis-focus v0.2
contract MUST declare `viewer.require_peptide_map = true`, MUST list
`peptide_map` as a required expected output, and the static manifest MUST set
`capabilities.peptide_map = true`. Static bundle validation MUST fail if that
analysis-focus requirement is present but the capability/data are absent.

When those profiles originate from independently run BN lanes, each source
MAY provide its own MW calibration. Static bundles store the resulting value
on the exact `fractions.profile_column` row; portal packages concatenate the
source vectors into `metadata.MW` in manifest `profile_columns` order. A viewer
MUST position each series from its own calibrated values. If several calibrated
lanes are drawn together, it SHOULD use one shared MW coordinate and MUST NOT
label one lane's fraction numbers as though they applied to every lane.

When separate interaction-edge sources use generic filenames or do not contain
a condition field, exporter configuration MUST declare the source condition
explicitly. Pathname inference is allowed only when the condition name is
unambiguous. This prevents an edge source from being silently assigned an
invented filename-derived condition.

### 8.3 Quantitative metadata

A quantitative dataset MUST declare at least one contrast:

```json
{
  "quantitative_analysis": {
    "abundance_measure": "normalized profile abundance",
    "normalization": "loess followed by sample scaling",
    "missing_value_policy": "no imputation",
    "statistical_methods": ["limma moderated t-test"],
    "multiple_testing_method": "BH",
    "significance_defaults": {
      "adjusted_p_value": 0.05,
      "absolute_log2_fold_change": 1.0
    },
    "contrasts": [
      {
        "contrast_id": "TREAT_vs_WT",
        "numerator": "TREAT",
        "denominator": "WT",
        "label": "Treatment versus wild type"
      }
    ]
  }
}
```

The numerator/denominator direction MUST agree with the sign of
`log2_fold_change` in `differential_abundance.tsv`.

## 9. `profiles.tsv`

### 9.1 Required columns

```text
feature_type
Viewer_ID
<one or more profile columns>
```

Recommended annotations:

```text
Accession
Uniprot_ID
Gene
Protein name
Pred. Protein MW [kDa]
protein_id
proteoform_id
peptide_id
```

The pipeline SHOULD retain the current display columns for backward
compatibility while adding explicit lowercase identifier columns where needed.
`Protein name`/`protein_name` denotes the long human-readable protein name or
description. A database entry name such as `ADA10_HUMAN` is a distinct
identifier and MUST NOT be substituted for the long description. When the
field is not supplied, an exporter MAY populate it from the exact matched
FASTA header and SHOULD record that annotation source in bundle metadata.

`Pred. Protein MW [kDa]` is the monomeric molecular mass used for the protein
table display. The exporter preserves a finite supplied value. When it is
missing, it MUST calculate the value from the exact matched protein sequence in
`data_viewer.input.protein_fasta`, `paths.fasta_file`, or `input.files.fasta`
(in that order), using average residue masses plus water and reporting kDa.
Sequences containing unsupported or ambiguous residues MUST remain missing;
they must not be assigned an estimated value. The canonical and browser protein
indexes MUST contain the same resulting value.

### 9.2 Feature types

Allowed contract 1.0 values are:

```text
protein
proteoform
peptide
```

Additional values require a contract revision because UI selection and fallback
behavior depend on feature type.

### 9.2.1 Optional peptide assignments for each sample

`proteoform_ids_by_sample` MAY carry a JSON object on a peptide profile row.
Each key is the native profile-column prefix before its final `|`, and each
value is that peptide's exported group-ID string in that sample. For example,
`{"unstim1":"P1_0","stim1":"P1_1"}` preserves the memberships from two
independently processed lanes. An empty string records unassigned peptides.
A missing key records unavailable assignment information.

When merging profile sources, producers MUST preserve these assignments and
reject conflicting known IDs for the same peptide and sample. The legacy
`proteoform_id` column remains available to existing readers. Updated readers
MUST use the assignment for the displayed native sample, including the source
samples of a condition mean. A mean with differing assignments MUST identify
those sample assignments explicitly. Metadata on a combined row MUST NOT
restrict its values to the first source condition when it spans several.

This optional metadata column uses the existing dictionary's
`additional_columns = true` support for profiles. Application materializers
must preserve the column when producing canonical/browser rows. Schema
acceptance alone does not establish that an installed reader supports it.
The field preserves exported peptide memberships. It does not establish that
a proposed group has a retained abundance profile. Peptide maps SHOULD state
whether each group has an exported group profile in that condition.

### 9.3 Profile columns

Each intensity column MUST be named:

```text
<profile_prefix>|<fraction_number>
```

Examples:

```text
WT_R1|1
WT_R1|2
TREAT_R1|1
TREAT_R1|2
```

Rules:

- Exactly one final `|` separates prefix and fraction.
- The prefix MUST NOT contain `|`.
- Fraction numbers MUST be positive integers without padding requirements.
- Columns MUST be grouped deterministically by sample and ordered by fraction.
- This order is the source/acquisition order. A presentation-layer
  `profile_x_axis` transform MAY change rendered placement, but MUST NOT change
  this header order or the profile-index/evidence relationship.
- All profile prefixes SHOULD have the same fraction set. Missing fractions MUST
  be documented and represented explicitly if unavoidable.
- Intensities MUST be numeric, non-negative, or empty.
- Contract 1.0 transfer profiles MUST NOT contain negative values. Support for
  a signed transformed scale requires a future dictionary and contract revision
  with an explicit scale declaration.

## 10. `peptide_map.tsv`

Required columns:

```text
protein_id
peptide_sequence
start
end
modified_sequence
peptide_id
proteoform_id
protein_length
```

Recommended columns:

```text
peptide_feature_id
gene_name
protein_name
proteoform_label
protein_sequence
preceding_residue
cleavage_specificity_class
is_semi_specific
semi_specific_side
n_terminal_feature
modification_class
terminer_feature_type
identified_ptm_summary
identified_ptm_class
has_identified_ptm
overlaps_uniprot_processing_feature
overlapping_processing_features
contains_uniprot_modification_site
contained_uniprot_modification_sites
reference_uniprot_modification_sites
reference_uniprot_modification_classes
terminer_formylation_context
annotation_warnings
source_conditions
```

Additional rules:

- `protein_id` MUST resolve to at least one profile feature.
- Non-empty `proteoform_id` SHOULD resolve to a proteoform profile feature.
- `protein_length` MUST be a positive integer and MUST NOT be null in a portal
  package. The exporter preserves a supplied valid length; otherwise it MUST
  derive the value from the exact `protein_id` match in
  `data_viewer.input.protein_fasta`, `paths.fasta_file`, or
  `input.files.fasta` (in that order). Packaging MUST fail when a required
  length remains unresolved.
- Optional `preceding_residue` carries the one-letter amino acid immediately
  before the mapped peptide start. The viewer exporter matches TermineR
  `aa_before` (pipeline column `terminer_aa_before`) on protein ID, peptide ID,
  start and end. Protein starts, missing evidence and conflicting residues
  have no value. Older exports can omit this column. The portal peptide-map
  dictionary permits additional columns.
- Coordinate validation MUST happen after peptide-to-protein mapping.
- Modified-sequence notation MUST be documented in metadata.
- Multiple annotations within a field SHOULD use `; `, never a tab or newline.
- Missing proteoform assignments MUST be empty. Literal strings such as `NA`,
  `null`, and `undefined` SHOULD NOT be mixed.
- For `peptide_map_sources` from more than one condition, the exporter MUST
  construct one condition-neutral union. It MUST collapse only otherwise exact
  duplicate records and MUST write their sorted, semicolon-separated source
  conditions to `source_conditions`. Condition-specific coordinates,
  proteoform assignments, modifications, or annotations MUST remain separate
  rows. The portal 1.0 dictionary accepts this additive column through the
  peptide-map `additional_columns = true` rule.
- Before grouping peptide-map tracks by condition and proteoform, a viewer MUST
  expand each canonical row whose `condition` is empty into one display row per
  non-empty token in `source_conditions`. This display-only expansion MUST NOT
  create an additional unlabeled condition lane and MUST NOT modify or
  duplicate the canonical exported table. Rows with an explicit `condition`
  remain in that condition only.

## 11. `profile_point_stats.tsv`

Required columns:

```text
profile_id
profile_col
n_identified_peptides
raw_intensity
normalized_intensity
profile_intensity
```

The tuple `(profile_id, profile_col)` MUST be unique.

- `profile_id` MUST resolve to `profiles.tsv.Viewer_ID`.
- `profile_col` MUST exactly equal a profile column header.
- `n_identified_peptides` MUST be a non-negative integer.
- Intensities MUST be numeric or empty.
- `profile_intensity` MUST equal the final value shown in `profiles.tsv` for
  the same feature and profile column, including missingness and within the
  validator's documented floating-point tolerance.
- `raw_intensity` and `normalized_intensity` describe the peptide-evidence
  aggregate before downstream representative-peptide, top-N, or other trace
  selection. They MAY differ from `profile_intensity`; this is a semantic
  distinction, not a failed profile join.
- Consumers MUST use `profiles.tsv` or `profile_intensity` for the final profile
  trace. They MAY use `raw_intensity` and `normalized_intensity` for an explicit
  evidence-stage abundance view and for point drill-down.

The separate `profile_intensity` field resolves a prior ambiguity in which
`normalized_intensity` was both described as an evidence aggregate and expected
to reproduce a downstream selected trace. The field is additive for contract
1.0 consumers because portal TSV readers must tolerate registered additional
columns.

## 12. Peptide evidence

### 12.1 Row schema

Each evidence file MUST contain:

```text
profile_id
profile_index
peptide_id
peptide_sequence
modified_sequence
raw_intensity
normalized_intensity
q_value
```

Recommended additional columns include charge, run ID, PEP, and source-engine
identifier when they can be exported consistently.

### 12.2 Sharding

Shards are the preferred portal representation.

The bucket function used by contract version 1.0 MUST match the current browser:

```text
bucket = sum(character_code(profile_id)) modulo shard_count
```

For ASCII identifiers, character code is the ASCII/Unicode code point. If the
pipeline permits non-ASCII IDs, it MUST reproduce JavaScript UTF-16 `charCodeAt`
semantics exactly or the contract must adopt a new hash algorithm and update the
browser at the same time.

Rules:

- Every row MUST occur in exactly one shard.
- Shard headers MUST be identical.
- Shard count MUST be greater than zero and fixed for the whole dataset.
- File names MUST be zero-padded to at least three digits.
- The union of shard rows MUST match the manifest evidence row count.
- The portal package SHOULD NOT contain the monolithic evidence TSV when shards
  are declared; it duplicates the largest payload.

The pipeline MAY retain the monolithic table outside the portal payload as an
analysis/archive output.

The current ZIP implementation uses the Linux `zip` utility supplied by the
pipeline container. Windows users therefore create transfer packages through
the Docker CLI rather than a native host-R runtime.

## 13. `network_edges.tsv`

Required columns:

```text
edge_id
source
target
score
```

Recommended columns:

```text
source_protein
target_protein
source_gene
target_gene
complex_id
apex
apex_mw
qvalue
edge_resolution_class
complex_calling_mode
edge_feature_type
```

Rules:

- `edge_id` MUST be unique.
- `source` and `target` MUST be non-empty and different.
- Self-edges SHOULD be removed unless their interpretation is explicitly
  supported by the viewer.
- Duplicate undirected pairs SHOULD be aggregated or disambiguated explicitly.
- `score` MUST be numeric and normalized to `[0, 1]`.
- `qvalue`, when present, MUST be in `[0, 1]`.
- Edge capping MUST be deterministic and described in metadata.
- If only the top N edges are exported, node degree in the optional node table
  MUST refer to the exported network or clearly use a separate column name for
  uncapped degree.

## 14. `network_nodes.tsv`

This artifact is optional but recommended for a full package.

Columns:

```text
protein_id
node_id
gene_name
node_feature_type
degree
n_called_features
n_protein_features
n_proteoform_features
label
```

Rules:

- `node_id` MUST be unique.
- Every edge endpoint MUST resolve to a node when the file is present.
- A feature-level `node_id` does not need to equal a profile `Viewer_ID` when
  `network_nodes.protein_id` resolves to `profiles.tsv.protein_id`. The web
  viewer MUST use that explicit fallback for profile selection and MUST NOT
  infer accessions by parsing `node_id`.
- `node_feature_type` SHOULD be `protein`, `proteoform`, or `shared`.
- Count and degree fields MUST be non-negative integers.
- `degree` counts distinct exported edges across all conditions in the package;
  feature counts count distinct feature identifiers, not edge incidences.
- `label` MUST be a single-line value. Recommended format:

  ```text
  <gene_name> | <protein_id>
  ```

## 15. `differential_abundance.tsv`

This artifact is required for `quantitative` mode and MUST use long format.
It contains abundance tests only. Profile-shape tests such as Manhattan distance
MUST be written to `profile_differential.tsv` and MUST NOT be relabeled as
abundance log2 fold changes.

### 15.1 Required columns

```text
result_id
analysis_unit_id
profile_id
contrast_id
log2_fold_change
p_value
adjusted_p_value
```

### 15.2 Recommended columns

```text
feature_type
protein_id
proteoform_id
gene_name
method
apex
effect_name
effect_value
condition_numerator
condition_denominator
mean_numerator
mean_denominator
n_numerator
n_denominator
standard_error
statistic
degrees_of_freedom
significant
direction
analysis_status
```

### 15.3 Semantics

- `result_id` MUST be stable, non-empty, and unique.
- `profile_id` MUST resolve to `profiles.tsv.Viewer_ID`.
- `analysis_unit_id` identifies the tested peak/feature within that profile. It
  MUST be stable across repackaging and MUST NOT be derived from output row
  position.
- `contrast_id` MUST resolve to a contrast declared in metadata.
- The tuple `(analysis_unit_id, contrast_id)` MUST be unique. Multiple tested
  apex features MAY therefore resolve to the same `profile_id` and contrast.
- `log2_fold_change` MUST mean `log2(numerator / denominator)`.
- `p_value` and `adjusted_p_value` MUST be numeric in `[0, 1]` or empty when no
  valid test was possible.
- `significant` MUST be derived from the thresholds recorded in metadata.
- `direction` SHOULD be one of `up`, `down`, `not_significant`, or `not_tested`.
- `analysis_status` SHOULD distinguish tested rows from filtered, insufficient,
  all-missing, or model-failure rows.
- The pipeline MUST NOT replace unavailable p-values with `1` merely to avoid
  missing values.
- A statistical row whose source profile was excluded from the final exported
  profile matrix MUST be omitted from the portal artifact and counted in
  `viewer_manifest.json.omissions` and the validation warnings. It MUST NOT be
  transferred with a broken `profile_id` join.
- Multiple contrasts MUST be represented as additional rows, not additional
  groups of dynamically named columns.

Long format allows the viewer to add contrast filtering without changing the
schema for each experiment.

### 15.4 `profile_differential.tsv`

This optional artifact carries profile-shape statistics that are not abundance
fold changes. It uses the same `result_id`, `analysis_unit_id`, `profile_id`,
`contrast_id`, `method`, p-value, status, and uniqueness rules. Method-specific
columns MAY include:

```text
mean_between
mean_within
distance_delta
distance_ratio
log2_distance_ratio
effect_name
effect_value
```

For the current NV000 output, CCprofiler rows belong in
`differential_abundance.tsv`; exploratory Manhattan rows belong in
`profile_differential.tsv`.

## 16. Optional `sample_annotations.tsv`

When used, required columns are:

```text
sample_id
profile_prefix
condition
replicate
```

Recommended columns:

```text
batch
biological_replicate
technical_replicate
fraction_count
organism
notes
```

Every `profile_prefix` MUST resolve to profile columns. A prefix MUST map to only
one sample row.

## 17. Pipeline-stage responsibilities

The existing pipeline structure uses `stage_terminal_exports()` and
`stage_data_viewer()`. The deprecated `stage_minimal_viewer()` name is only a
compatibility alias. Responsibilities are assigned as follows.

### 17.1 Terminal export stage

The terminal export stage MUST:

- resolve stable feature IDs;
- produce the wide profile matrix;
- finalize sample/fraction ordering;
- finalize molecular-weight calibration;
- produce quantitative contrasts when configured;
- record source and software provenance;
- expose standardized intermediate tables to the packaging stage.

### 17.2 Viewer packaging stage

The viewer packaging stage MUST:

- select the requested dataset mode;
- determine available capabilities from real upstream outputs;
- standardize and sanitize every artifact;
- write only declared artifacts;
- shard peptide evidence when enabled;
- calculate row counts and checksums;
- validate all files and joins;
- write the manifest last;
- create a data-only portal ZIP with files at archive root;
- fail atomically, leaving no apparently valid partial package.

The stage SHOULD also be able to write a standalone static viewer bundle, but
standalone and portal packaging MUST be distinct modes.

## 18. Recommended pipeline configuration

The following configuration uses the implemented pipeline-side portal exporter:

```yaml
data_viewer:
  enabled: true
  output_dir: data/output/nv000/data_viewer
  quant:
    enabled: true
  portal_package:
    enabled: true
    contract_version: "1.0"
    dataset_id: nv000_icp55_quant_v1
    dataset_mode: quantitative
    output_dir: data/output/nv000/portal_bundle
    source_level: combined
    taxonomy_id: 9606
    create_zip: true
    evidence:
      shard_count: 64
    significance:
      adjusted_p_value: 0.05
      absolute_log2_fold_change: 0
    contrasts:
      - contrast_id: ICP55.vs.WT
        numerator: ICP55
        denominator: WT
        label: ICP55 versus wild type
```

Capabilities are derived from actual nonempty output tables and MUST NOT be
forced true in configuration.

## 19. Required validation gates

The packaging stage MUST fail if any of these checks fail.

### 19.1 Package and manifest

- Required core and mode files exist.
- Every declared file exists and every undeclared reserved artifact is reported.
- Runtime paths are safe and relative.
- Contract version and dataset mode are recognized.
- The manifest dictionary ID, version, and SHA-256 match the installed
  version-controlled dictionary.
- Capability/file combinations are consistent.
- Checksums match.
- Row counts match physical logical records.

### 19.2 Serialization

- Every TSV line has the header field count.
- No field contains forbidden control characters.
- JSON parses strictly and contains no non-finite values.
- Numeric fields parse using `.` as decimal separator.

### 19.3 Profiles and metadata

- Canonical IDs are present and unique.
- Feature types are recognized.
- Profile columns match the declared regex and manifest order.
- MW length equals profile-column length.
- Sample prefixes resolve correctly.

### 19.4 Cross-file integrity

- Point-stat and evidence IDs resolve to profiles.
- Point-stat columns resolve to profile columns.
- Point-stat `profile_intensity` values and missingness reproduce the
  corresponding cells in `profiles.tsv`.
- Evidence indexes are in range and shard buckets are correct.
- Peptide coordinates are valid.
- Every peptide-map `protein_id` resolves to `profiles.tsv.protein_id`.
- Network edges have valid endpoints.
- Optional nodes cover every endpoint.
- Differential profile IDs and contrast IDs resolve.
- Differential result IDs and analysis-unit/contrast tuples are unique, and
  p-values are in range.

## 20. Validation report

The pipeline SHOULD write `validation_report.json` beside, but not necessarily
inside, the portal payload:

```json
{
  "contract_version": "1.0",
  "dataset_id": "aw001_biology_main_v0_3",
  "valid": true,
  "errors": [],
  "warnings": [],
  "summary": {
    "profiles": 27018,
    "profile_columns": 268,
    "network_edges": 10000,
    "differential_abundance": 54036,
    "peptide_map": 23190,
    "profile_point_stats": 1523492,
    "profile_peptide_evidence": 2191703
  }
}
```

The admin application SHOULD rerun the safety and integrity subset of these
checks and MUST NOT blindly trust a producer-supplied report.

## 21. Portal parameter file and ZIP

The pipeline SHOULD generate a companion admin parameter file outside the data
ZIP:

```json
{
  "MAINTITLE": "AW001 Biology Main – proteoform-aware complexome",
  "SHORT": "AW001_BIOLOGY_MAIN_V03",
  "COMMENTS": "Synechocystis complexome experiment.",
  "LEGEND": "MS intensity per fraction versus fraction number.",
  "VIEWER_FOLDER": "aw001_biology_main_v0_3"
}
```

The data ZIP MUST contain the payload contents at archive root. `DATA_ID`/FID and
access roles remain portal-administration decisions and MUST NOT be hard-coded by
the pipeline.

## 22. Acceptance criteria

Pipeline-side contract 1.0 is complete when:

1. both `network` and `quantitative` test projects produce valid manifests;
2. the three core artifacts validate identically in both modes;
3. network mode includes a working network;
4. quantitative mode includes at least one DA contrast and validates with or
   without a network;
5. every optional capability can independently be enabled or omitted;
6. a full evidence package contains shards but no duplicate monolith in the
   portal ZIP;
7. each TSV record occupies exactly one physical line, and no field contains an
   embedded tab, carriage return, or line-feed character;
8. validation detects the historical multiline network-label defect;
9. all cross-file joins pass;
10. every manifest is validated by a standards-compliant Draft 2020-12 engine;
11. dictionary-driven mutations detect every required field, primitive type,
    primary/unique key, and foreign-key violation;
12. the generated ZIP is accepted by the portal ingestion contract without
    manual file renaming or directory rearrangement.

## 23. Application baseline: harmonized shared GUI

GUI harmonization is implemented as an application-layer baseline. The
additive `presentation.profile_x_axis` extension is validated by the static and
portal manifest schemas but does not change portal transfer contract 1.0 or
dictionary 1.0.0.

The implemented baseline is:

1. quantitative-mode typography, spacing, controls, navigation, tables, and
   chart presentation are shared by both presentations;
2. Profiles exposes exact-source peptide evidence for a selected plotted point,
   including raw and normalized intensities;
3. network nodes retain the established dragging interaction, moving direct
   and second-order neighbors while attached edges and midpoint interaction
   scores update;
4. network categories use the quantitative palette in both modes;
5. peptide/proteoform lanes retain the quantitative peptide-map coordinate
   system, with identified PTMs on peptide tracks and reference-only
   phospho/formyl lollipops on the reference sequence; and
6. mode metadata selects the initial/available views without selecting a
   separately branded or styled application;
7. calibrated profile presentation can explicitly retain high MW at left while
   mirroring a run whose fraction-collection direction is opposite that display
   coordinate; and
8. a multi-condition network bundle exposes a condition-comparison profile
   workspace without creating a differential-abundance capability; and
9. a standardized multi-condition network bundle also exposes the shared
   peptide-map workspace from the exact-record union of its condition sources.

The canonical shared assets are:

- `data_viewer/shared/viewer-core.js`, SHA-256
  `384332e2e6e00ae34a840195836acac84b51d01b8516098b843f116a8bb7fc6f`;
- `data_viewer/shared/viewer.css`, SHA-256
  `bf402e7a873d00304e76c4efb392b0241c826de97ae8d2aab5470d3ca8ff8d32`;
- thin compatibility routes `data_viewer/minimal_viewer/` and
  `data_viewer/quant_viewer/`; and
- ownership/build rules in `data_viewer/ARCHITECTURE.md`.

Current generated comparison paths:

- NV000 quantitative:
  `test_project_folders/test_nv000_icp55/data/output/nv000_icp55_existing_pcp/data_viewer/quant_viewer/`;
- WS001 network:
  `test_project_folders/test_ws001_tcell/data/output/ws001_unstim_v1/data_viewer/minimal_viewer/`.

Legacy-v2 visual references are separate from those current bundles:

- NV000 old shell:
  `test_project_folders/test_nv000_icp55/data/output/nv000_icp55_existing_pcp/data_viewer_legacy_v2_quantitative/`;
- WS001 actual historical content:
  `test_project_folders/test_ws001_tcell/data/output/ws001_unstim_v1/minimal_viewer/`;
- WS001 Linux convenience alias:
  `minimal_viewer_legacy_v2_network -> minimal_viewer`.

The WS001 alias may not survive a Windows/network copy; the historical
`minimal_viewer/` directory is the real artifact. `legacy v2` is a comparison
label, not a contract-version change.

Chromium browser corroboration covers NV000 and WS001 at 1440 x 1000,
390 x 844, 821 x 900, and 820 x 900, plus real-data profile evidence, coupled
network dragging/score geometry, deep linking, and peptide-map lollipop
geometry. The implementation record and historical screenshots are in v0.3;
the current source, regeneration boundary, and work-PC transfer instructions
are in `docs/work_reports/2026-08-05_viewer_multicondition_and_display_v0_4.md`
and `docs/follow_up/viewer_transfer_follow_up_v0_4_2026-08-05.md`.

## Optional cleavage migration evidence

The parallel `cleavage_migration` stage consumes positive source measurements,
the physical fraction design and conventional peak calls. Its evidence directory
contains mapped cleavage boundaries, paired endpoints, condition-level support,
measured profiles, sample-level native group membership, migration peaks, native
differential tests and potential cleavage-derived associations. Peak calls require
replicate support. Detection counts include every biological lane in the condition.
Native CCprofiler results keep the tested apex. Manhattan results keep their
original contrast, support and adjustment.

The optional `capabilities.cleavage_features` flag requires both the scientific
and viewer opt-ins and a populated evidence index. The canonical exporter ships
downloadable TSVs and JSON file descriptors with the existing columnar and
hash-bucket conventions. Readers load the lightweight index first, then use the
exact feature key to request condition, peak, pair, measurement, differential,
membership and partner evidence. The shared physical axis identifies condition,
replicate, apparent mass and native fraction by sample. A missing source cell is
a gap. The underlying molecular peptide ID is shared across viewer tabs.

`files.cleavage_prioritized_network` contains the oriented, prioritized associations.
Compare a site peak with eligible conventional parent peaks in the same condition
and gel region and match the exact partner peak when the partner is conventional.
Only `baseline_status = no_counterpart` with a complete comparison and an explicit
`exclusive` flag qualifies for the midpoint dot. Membership of the original pair
in a candidate-complex group is an independent field. Display caps apply after the
scientific comparison. Older manifests omit these optional descriptors.
