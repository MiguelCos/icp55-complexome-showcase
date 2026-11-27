# Peptide measurements and profile values

The static viewer can display two values at the same fraction. The source value records a retained search-derived measurement in that sample. The processed peptide value comes from the exported native profile after the run’s normalization, trace filtering and profile preparation. A measurement can survive in the evidence inventory even when the processed profile is unavailable.

NV000 illustrates the distinction. For an N-terminal peptide, the showcase counts a lane only when it contains a positive normalized source measurement. For plotting, the code keeps explicit zeros, preserves missing positions and averages available lane profiles within a condition. The independent total-protein profile has a separate peptide selection. [Example data](../examples/NV000/data/NV000/showcase/lane_profiles.tsv) · [Plot calculation](../examples/NV000/scripts/showcase.R)

The WS001 source-evidence work introduced optional per-fraction support records for interpreting this difference. An absent sidecar leaves provenance unknown. Assigning point-level labels such as imputed or zero-filled requires masks from the producer. [Evidence exporter](../scripts/build_full_profile_evidence.R) · [Viewer contract](contracts/complexome_pipeline_data_contract.md)
