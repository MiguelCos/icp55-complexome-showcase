test_that("subprocess execution writes provenance and a portable manifest", {
  project <- make_test_project()
  runtime <- make_fake_runtime()
  withr::local_options(complexProteoformTerminomics.executor = make_fake_executor(project, 0L))

  result <- complexome_run(
    project$config,
    stages = "contracts",
    runtime_root = runtime,
    project_dir = project$path
  )

  expect_s3_class(result, "complexome_run")
  expect_equal(result$status, "complete")
  expect_true(file.exists(result$provenance))
  expect_true(file.exists(result$artifact_manifest))
  expect_true(file.exists(file.path(project$path, "reports", "resolved_pipeline_config.yaml")))

  provenance <- jsonlite::read_json(result$provenance, simplifyVector = TRUE)
  expect_equal(provenance$status, "complete")
  expect_equal(provenance$exit_status, 0L)
  expect_true(nzchar(provenance$config_sha256))

  artifact_check <- complexome_validate_artifacts(project$config)
  expect_true(artifact_check$valid)
  expect_length(artifact_check$missing, 0L)
})

test_that("non-zero child exits are recorded and propagated", {
  project <- make_test_project()
  runtime <- make_fake_runtime()
  withr::local_options(complexProteoformTerminomics.executor = make_fake_executor(project, 7L))

  expect_error(
    complexome_run(
      project$config,
      stages = "contracts",
      runtime_root = runtime,
      project_dir = project$path
    ),
    "status 7"
  )

  provenance_path <- file.path(project$path, "reports", "run_provenance.json")
  provenance <- jsonlite::read_json(provenance_path, simplifyVector = TRUE)
  expect_equal(provenance$status, "failed")
  expect_equal(provenance$exit_status, 7L)
  expect_true(file.exists(file.path(
    project$path,
    "reports",
    "run_artifact_manifest.json"
  )))
})

test_that("unknown stages are rejected before launching R", {
  project <- make_test_project()
  runtime <- make_fake_runtime()

  expect_error(
    complexome_run(
      project$config,
      stages = "not_a_stage",
      runtime_root = runtime,
      project_dir = project$path
    ),
    "Unknown pipeline stages"
  )
})

