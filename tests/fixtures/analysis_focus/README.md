# Analysis-focus decision fixtures

These fixtures exercise the v0.1 experiment-design router independently of a
specific workflow manager.

## Scenarios

- `quantitative_2x2/benchmark_config.yaml`: two conditions with two biological
  replicates per condition. It reuses the complete portable inputs in
  `tests/fixtures/v0_1_contract_benchmark/input/`. The expected final focus is
  `quantitative`, with CCprofiler differential abundance, Manhattan profile
  distances, and condition-wise empirical networks built from replicate-mean
  profiles.
- `network_2x1/benchmark_config.yaml`: two conditions with one replicate per
  condition. This is a self-contained input set. The expected final focus is
  `network`; differential analysis is disabled and empirical networks are
  constructed separately for each condition.

For either scenario, remove or point `paths.calibration_table` at a nonexistent
file to test the uncalibrated first pass. The viewer handoff focus then becomes
`calibration`, while `final_focus` preserves the experiment's eventual
`quantitative` or `network` destination.

Every runnable scenario contains the four mandatory v0.1 inputs:

1. standardized search output (`existing_pcp.tsv`);
2. fraction annotation with `filename`, `fraction_number`, `condition`, and
   `replicate`;
3. FASTA;
4. protein annotation.

Run `Rscript tests/smoke_test_analysis_focus_decision.R` to compare the router
against the expected decisions.
