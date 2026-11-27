test_that("valid project configs resolve all mandatory inputs", {
  project <- make_test_project()
  validation <- complexome_validate_config(project$config)

  expect_s3_class(validation, "complexome_validation")
  expect_true(validation$valid)
  expect_length(validation$errors, 0L)
  expect_equal(validation$resolved$mode, "existing_pcp")
  expect_true(all(vapply(
    validation$resolved$input_paths[c(
      "search_output", "fraction_annotation", "fasta", "protein_annotation"
    )],
    file.exists,
    logical(1)
  )))
})

test_that("write targets cannot escape the project boundary", {
  project <- make_test_project()
  project$value$paths$output_dir <- "../escaped-output"
  yaml::write_yaml(project$value, project$config)

  validation <- complexome_validate_config(project$config)

  expect_false(validation$valid)
  expect_true(any(grepl("outside the project boundary", validation$errors)))
})

test_that("unsupported input modes fail before execution", {
  project <- make_test_project()
  project$value$input$mode <- "mystery_engine"
  yaml::write_yaml(project$value, project$config)

  validation <- complexome_validate_config(project$config)

  expect_false(validation$valid)
  expect_true(any(grepl("Unsupported input.mode", validation$errors, fixed = TRUE)))
})

test_that("stage registry is stable and ordered", {
  stages <- complexome_list_stages()
  expect_equal(stages$stage[[1L]], "contracts")
  expect_equal(tail(stages$stage, 1L), "data_viewer")
  expect_true(all(c("analysis_decision", "trace_processing") %in% stages$stage))
  expect_equal(anyDuplicated(stages$stage), 0L)
})

