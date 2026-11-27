# Standardized viewer architecture

`data_viewer/` is the canonical source tree for every reproducible static
complexome viewer. A project-specific pipeline run converts its results into a
generated bundle; it does not create another viewer implementation.

## Source versus generated output

| Location | Role | Edit it? |
| --- | --- | --- |
| `data_viewer/shared/` | Shared browser client, rendering core, and styles | Yes |
| `data_viewer/minimal_viewer/` | Thin shared-app route with network/default compatibility mode | Yes |
| `data_viewer/quant_viewer/` | Thin shared-app route with quantitative/default compatibility mode | Yes |
| `data_viewer/extended_viewer/` | Extended/power-user HTML entry scaffold | Yes |
| `data_viewer/R/exporter.R` | R exporter that builds the manifest, canonical tables, and browser shards | Yes |
| `data_viewer/R/legacy_minimal_adapter.R` | Compatibility adapter for legacy AW001-style source tables and prototype behaviour | Yes, only when changing the adapter |
| `test_project_folders/<project>/data/output/<run>/data_viewer/` | Generated, dataset-specific static bundle | No - regenerate it |
| `test_project_folders/<project>/data/output/<run>/minimal_viewer/` | Historical standalone prototype bundle | No - reference/compare only |

The two primary entrypoints do not own separate components or styling. Both
mount `shared/viewer-core.js` and `shared/viewer.css`; manifest presentation and
capabilities choose the initial and available tabs.

Current paired fixtures are:

| Role | Path |
| --- | --- |
| NV000 harmonized quantitative | `test_project_folders/test_nv000_icp55/data/output/nv000_icp55_existing_pcp/data_viewer/` |
| WS001 harmonized network | `test_project_folders/test_ws001_tcell/data/output/ws001_unstim_v1/data_viewer/` |
| NV000 legacy-v2 old UI shell | `test_project_folders/test_nv000_icp55/data/output/nv000_icp55_existing_pcp/data_viewer_legacy_v2_quantitative/` |
| WS001 legacy-v2 actual content | `test_project_folders/test_ws001_tcell/data/output/ws001_unstim_v1/minimal_viewer/` |
| WS001 legacy-v2 Linux alias | `.../minimal_viewer_legacy_v2_network -> minimal_viewer` |

`legacy v2` is only a comparison label. The WS001 alias is a relative symlink
and may be lost during a Windows/network copy; the target directory is the real
artifact.

`main/support_scripts/data_viewer.R` and
`main/support_scripts/minimal_viewer.R` are deliberately tiny compatibility
shims. They preserve existing pipeline imports while delegating to this
directory; they are not second implementations.

## Build flow

```text
Pipeline results + project YAML
             |
             v
data_viewer/R/exporter.R
             |
             +-- canonical/*.parquet       (provenance)
             +-- browser/*.json + shards/  (lazy browser data)
             +-- shared/                   (copied UI runtime)
             +-- minimal_viewer/           (entry point)
             +-- quant_viewer/             (entry point)
             +-- extended_viewer/          (entry point)
             +-- viewer_manifest.json
```

The exact same source is used for AW001, NV000, and future projects. Dataset
differences belong in the project YAML and pipeline outputs, not in copied
HTML/JavaScript.

## Rebuild a project bundle

```powershell
Rscript main/run_standardized_pipeline.R `
  --config test_project_folders/<project>/pipeline_config_<project>.yaml `
  --stages data_viewer
```

Then serve the generated `data_viewer/` directory over HTTP(S). For AW001,
for example, serve
`test_project_folders/test_aw001_fragpipe/data/output/aw001_biology_main_v0_3/data_viewer/`.
Use `/quant_viewer/` for the quantitative-default compatibility route,
`/minimal_viewer/` for the network-default compatibility route, and
`/extended_viewer/` for the power-user view. The first two still use the same
shared application assets.

## Migration rule

Do not copy a change from an AW001 or NV000 output folder back into the
repository. Make it in this source tree, rebuild the relevant project bundle,
and compare the regenerated output to the historical prototype when needed.

Do not transfer or serve `.data_viewer.staging-*` or
`data_viewer.previous-*` recovery directories. A successful exporter validates
the staging bundle and atomically promotes only the canonical `data_viewer/`.
