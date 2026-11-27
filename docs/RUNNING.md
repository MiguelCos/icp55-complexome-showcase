# Running and developing the pipeline

## Native R environment

The tested R version is 4.4.3. The pipeline uses compiled CRAN and Bioconductor dependencies, CCprofiler and TermineR. Use a Linux compute server for a full NV000 run. The showcase-only script runs with base R on a workstation. For native installation, start with R 4.4.3, a compiler toolchain and the system libraries listed in [the environment helper](../scripts/setup_linux_r_env.sh). The lockfile and [upstream Git pins](../dependencies/upstream-pins.yaml) identify the intended library.

From the repository root, one Linux setup using a dedicated library is:

```sh
mkdir -p reproduction/R-library
export R_LIBS_USER="$PWD/reproduction/R-library"
Rscript --vanilla -e 'if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv", repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'renv::restore(lockfile="renv.lock", library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
Rscript --vanilla scripts/run_native.R . --list-stages
Rscript --vanilla tests/smoke_test_calibration_first_pass_v2.R
```

The smoke test runs synthetic peptide inputs through preparation, the uncalibrated first pass and viewer export. The snapshot was tested with an existing native R library. Restoration of a new Linux library is an additional release check.

## Re-run the historical NV000 conventional analysis

The R5 execution recorded jsonlite 1.8.8. The source lockfile specifies 2.0.0. For an environment matching the historical run, use a separate native R library, restore the lock there as above, then run `Rscript --vanilla -e 'renv::install("jsonlite@1.8.8", library=Sys.getenv("R_LIBS_USER"))'`. The other packages listed in the [R5 runtime receipt](../examples/NV000/reports/NV000/r5-runtime.json) agree with the lockfile.

The archive contains the R5 API, runtime and shared viewer from the producing commit. The staging command checks the original bytes of **all six** inputs after decompression. Allow space for intermediates and viewer exports in addition to the inputs. From the repository root:

```sh
python examples/NV000/scripts/stage_inputs.py reproduction/r5
tar -xzf examples/NV000/config/runtime-r5.tar.gz -C reproduction/r5
export COMPLEXOME_RUNTIME_COMMIT=c3144d9fb24ba5943731e3abf0b78186e6440d78
Rscript --vanilla scripts/run_native.R reproduction/r5/runtime-r5 --config reproduction/r5/runs/nv000_20261123_r5/pipeline.yaml --validate
Rscript --vanilla scripts/run_native.R reproduction/r5/runtime-r5 --config reproduction/r5/runs/nv000_20261123_r5/pipeline.yaml --stages contracts,analysis_decision,annotation_qc,prepare_data,apply_fraction_exclusions,cross_run_normalization,trace_processing,proteoform_calling,differential_abundance,interaction_scoring,terminal_exports
Rscript --vanilla examples/NV000/scripts/NV000/build_r5_viewer.R reproduction/r5/runtime-r5 reproduction/r5/runs/nv000_20261123_r5 reproduction/r5-viewer
unset COMPLEXOME_RUNTIME_COMMIT
```

The configuration selects LOESS normalization (span 0.1), native apparent-mass calibration, seed 101 and four cores. The mitochondrial inclusion file contains 947 accessions. The measured input contains 945 of them. The original R5 completed all scientific stages, then its first viewer bootstrap reached 10,759,747 bytes against a 10 MB limit. The commands above finish at the terminal exports and build the viewer separately using the successful R5v1 limit of 4,000 display edges. This preserves the complete scientific network table. The independent protein profile and each peptide profile can be inspected separately in the viewer. Serve `reproduction/r5-viewer/data_viewer` on localhost using `python -m http.server 8000 --bind 127.0.0.1 --directory PATH_TO_DATA_VIEWER`, then open `http://localhost:8000/`.

To regenerate the showcase measurements directly from the full R5 terminal exports and normalized source table, use:

```sh
python examples/NV000/scripts/NV000/extract_profiles.py reproduction/r5/runs/nv000_20261123_r5 reproduction/re-extracted.tsv
Rscript --vanilla examples/NV000/scripts/showcase.R reproduction/from-r5 reproduction/re-extracted.tsv
```

## Run the current optional cleavage analysis

This recipe uses the current native inputs and adds the paired ICP55 cleavage stage and its viewer tab. The display uses the successful 4,000-edge limit. The historical cv02 benchmark read two frozen pilot arms. Use the archived showcase evidence for comparison.

```sh
python examples/NV000/scripts/stage_inputs.py --native-cleavage reproduction/nv-native
Rscript --vanilla scripts/run_native.R . --config reproduction/nv-native/runs/nv000_native_cleavage/pipeline.yaml --validate
Rscript --vanilla scripts/run_native.R . --config reproduction/nv-native/runs/nv000_native_cleavage/pipeline.yaml
```

With a completed run, use `--viewer` for a viewer-only rebuild in a separate copy of that run. A stage can be selected using `--stage NAME` or `--stages A,B`. Stages read upstream artifacts and a compatible project configuration. Use a fresh work directory for changes to scientific settings. Paired differential inference requires genuine biological pairs.

## Start a different dataset

Copy either the [uncalibrated first-pass example](../examples-repository/projects/synthetic-first-pass) or the [calibrated example](../examples-repository/projects/synthetic-calibrated) to a fresh project directory. Set the project ID, species, sample/condition/replicate/fraction mapping, input mode and data paths in its YAML. Supply the reference FASTA used for peptide coordinates. The [full template](../main/config/pipeline_config_template.yaml) shows the FragPipe PSM, DIA-NN report and existing PCP routes. For multi-channel searches, resolve the channels before using the existing PCP route.

```sh
Rscript --vanilla scripts/run_native.R . --config my-project/pipeline_config.yaml --validate
Rscript --vanilla scripts/run_native.R . --config my-project/pipeline_config.yaml
```

Use the native first pass to obtain protein profiles for calibration. Once standards are available, configure the calibrated pass in a separate project/run directory. For replicated contrasts, verify the biological replicate and condition assignments before selecting differential analysis.

## Working on the pipeline

| Question | Source |
|---|---|
| What can I ask the runner to do? | [R API](../R), [stage registry](../main/support_scripts/pipeline/registry.R), [configuration template](../main/config/pipeline_config_template.yaml) |
| Where are peptides selected or scored? | [Scientific functions by stage](../main/support_scripts/science). Start with `abundance`, `peptide_group_discovery`, `migration_features` or `networks`. |
| How are stages connected? | [Pipeline stage scripts](../main/support_scripts/pipeline/stages) handle configuration, scheduling and artifacts. [General helpers](../main/support_scripts/helpers) handle table I/O and values. |
| How do changes reach the viewer? | [Canonical exporter](../data_viewer/R), [shared viewer](../data_viewer/shared) and [data contract](contracts/complexome_pipeline_data_contract.md) |
| How can I exercise a change? | [Synthetic input projects](../examples-repository/projects) and [focused tests](../tests). Choose the test covering the affected scientific decision. |

For a scientific edit, trace one peptide from its source and lane through selection, abundance and peak assignment, and compare with its previous run. For a viewer edit, rebuild from fixed scientific tables and verify the figures or traces against the same values.

## Rebuild the public interactive viewer

The shared reader and the NV000 publication build are in this checkout. The frozen input for this command is the completed `nv000_cv06_20261126/data_viewer` export. Its manifest SHA-256 is `399b70b53b0a12eb632154d1824213493dc1d93efbe4c1d9bd115829335d2aa8`. The public build retains 904 proteins, the quantitative contrasts, conventional network, peptide maps, adjacent pairs and native cleavage measurements.

```sh
python examples/NV000/scripts/pages/build.py /path/to/nv000_cv06_20261126/data_viewer reproduction/site
python -m http.server 8000 --directory reproduction/site
```

Open http://localhost:8000/ and choose a mature peptide. To check the four deep links, all eight native lanes per hit, the peptide map and the conventional network, run the following in a second terminal with Node 22 or newer.

```sh
node examples/NV000/scripts/pages/check_browser.cjs http://localhost:8000/ /path/to/chromium
```

GitHub Pages serves the contents of the public repository's `gh-pages` branch. That branch also provides a ready-to-serve copy for readers reproducing the published display. The public build omits the experimental cleavage-derived edge tables, sharded downloads and their contribution to feature priority. The public JSON and TSV index use the same molecular evidence and family order. The analysis and its native fraction axes are identified by [the release record](../release.json).
