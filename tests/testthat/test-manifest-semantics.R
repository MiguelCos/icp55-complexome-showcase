test_that("timestamped and compressed exports receive stable semantic keys", {
  semantic_key <- getFromNamespace(
    ".complexome_semantic_key",
    "complexProteoformTerminomics"
  )

  expect_equal(
    semantic_key("output/mw_calibration_protein_fraction_profiles.tsv.gz"),
    "wide_profile_matrix"
  )
  expect_equal(
    semantic_key("output/mw_calibration_protein_fraction_profiles_metadata.json"),
    "viewer_metadata"
  )
  expect_equal(
    semantic_key("output/mw_calibration_protein_fraction_profiles_fraction_axis.tsv"),
    "fraction_axis"
  )
  expect_equal(
    semantic_key("output/mw_calibration_protein_fraction_profiles_peptide_evidence.tsv.gz"),
    "fraction_peptide_evidence"
  )
  expect_equal(
    semantic_key(
      "output/df_project_ccprofiler_combined_peptide_protein_proteoform_profiles_for_viewer_20260724.tsv"
    ),
    "wide_profile_matrix"
  )
  expect_equal(
    semantic_key("output/project_ccprofiler_combined_metadata_20260724.json"),
    "viewer_metadata"
  )
  expect_equal(
    semantic_key("output/manhattan_pairwise_distances.tsv.gz"),
    "manhattan_pairwise_distances"
  )
  expect_equal(
    semantic_key("output/data_viewer/canonical/fraction_peptide_evidence.parquet"),
    "fraction_peptide_evidence"
  )
  expect_equal(
    semantic_key("output/interaction_scoring/interaction_feature_table.tsv"),
    "interaction_feature_network_nodes"
  )
})

test_that("canonical evidence and the single-condition feature registry satisfy required outputs", {
  skip_if_not_installed("arrow")

  project <- make_test_project()

  canonical <- file.path(project$path, "output", "data_viewer", "canonical")

  network <- file.path(project$path, "output", "interaction_scoring")

  dir.create(
    canonical,
    recursive = TRUE
  )
  dir.create(
    network,
    recursive = TRUE
  )
  dir.create(file.path(project$path, "reports"))

  arrow::write_parquet(
    data.frame(
      entity_key = "protein::P001",
      profile_column = "RUN|1",
      peptide_id = "PEP1",
      raw_intensity = 10
    ),
    file.path(canonical, "fraction_peptide_evidence.parquet")
  )
  utils::write.table(
    data.frame(
      feature_entity_id = "P001||CF1",
      protein_id = "P001",
      apex = 1
    ),
    file.path(network, "interaction_feature_table.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  utils::write.table(
    data.frame(
      output_key = c("fraction_peptide_evidence", "interaction_feature_network_nodes"),
      required = TRUE
    ),
    file.path(project$path, "reports", "analysis_focus_expected_outputs.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  manifest_path <- complexome_artifact_manifest(project$config)

  validation <- complexome_validate_artifacts(project$config, manifest_path)

  expect_true(validation$valid)
  expect_length(validation$missing, 0L)
  expect_length(validation$integrity_issues, 0L)

  entries <- validation$manifest$artifacts

  evidence <- Filter(
    function(entry) identical(entry$semantic_key, "fraction_peptide_evidence"),
    entries
  )

  nodes <- Filter(
    function(entry) identical(entry$semantic_key, "interaction_feature_network_nodes"),
    entries
  )

  expect_equal(evidence[[1L]]$relative_path, "output/data_viewer/canonical/fraction_peptide_evidence.parquet")
  expect_equal(nodes[[1L]]$relative_path, "output/interaction_scoring/interaction_feature_table.tsv")
})

