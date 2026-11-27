test_that("validation-only CLI returns meaningful status", {
  project <- make_test_project()

  expect_equal(
    complexome_cli(c("--config", project$config, "--validate")),
    0L
  )

  unlink(file.path(project$path, "input", "proteins.fasta"))
  expect_equal(
    complexome_cli(c("--config", project$config, "--validate")),
    2L
  )
})

