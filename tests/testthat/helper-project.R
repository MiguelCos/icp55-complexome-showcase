make_test_project <- function(path = tempfile("complexome-project-")) {
  dir.create(path, recursive = TRUE)
  dir.create(file.path(path, "input"), recursive = TRUE)
  writeLines(
    c(
      "protein_id\tpeptide_id\tfilename\tintensity\tpeptide_sequence",
      "P001\tPEP1\tRUN_F01\t10\tPEPTIDE"
    ),
    file.path(path, "input", "pcp.tsv")
  )
  writeLines(
    c(
      "filename\tfraction_number\tcondition\treplicate",
      "RUN_F01\t1\tCTRL\t1"
    ),
    file.path(path, "input", "fractions.tsv")
  )
  writeLines(
    c(
      "Entry\tGene Names (primary)\tProtein names\tMass",
      "P001\tGENE1\tSynthetic protein\t50000"
    ),
    file.path(path, "input", "proteins.tsv")
  )
  writeLines(
    c(">sp|P001|GENE1_SYNTH Synthetic protein", "MPEPTIDEQQ"),
    file.path(path, "input", "proteins.fasta")
  )

  config <- list(
    version = "v0.1",
    root_dir = ".",
    project = list(id = "test_project", name = "Test project"),
    input = list(
      mode = "existing_pcp",
      files = list(
        existing_pcp = "input/pcp.tsv",
        fasta = "input/proteins.fasta"
      )
    ),
    paths = list(
      existing_pcp = "input/pcp.tsv",
      fraction_annotation = "input/fractions.tsv",
      protein_annotation = "input/proteins.tsv",
      fasta_file = "input/proteins.fasta",
      calibration_table = NULL,
      output_dir = "output",
      reports_dir = "reports",
      prepared_dir = "output/prepared"
    ),
    cache = list(dir = "cache_rds"),
    artifacts = list(dir = "rds"),
    data_viewer = list(output_dir = "output/data_viewer")
  )
  config_path <- file.path(path, "pipeline_config.yaml")
  yaml::write_yaml(config, config_path)
  list(path = path, config = config_path, value = config)
}

make_fake_runtime <- function() {
  runtime <- tempfile("complexome-runtime-")
  dir.create(file.path(runtime, "main"), recursive = TRUE)
  writeLines(
    "# Runtime marker used by the package subprocess contract.",
    file.path(runtime, "main", "run_standardized_pipeline.R")
  )
  runtime
}

make_fake_executor <- function(project, exit_status = 0L) {
  force(project)
  force(exit_status)
  function(command, args, stdout, stderr) {
    reports <- file.path(project$path, project$value$paths$reports_dir)
    output <- file.path(project$path, project$value$paths$output_dir)
    dir.create(reports, recursive = TRUE, showWarnings = FALSE)
    dir.create(output, recursive = TRUE, showWarnings = FALSE)
    writeLines(
      "project: test_project",
      file.path(reports, "parameter_report_20260724_120000.yaml")
    )
    writeLines(
      c(
        paste("output_key", "required", sep = "\t"),
        paste("fraction_axis", "TRUE", sep = "\t")
      ),
      file.path(reports, "analysis_focus_expected_outputs.tsv")
    )
    writeLines(
      c(
        paste("sample", "fraction_order", sep = "\t"),
        paste("CTRL1", "1", sep = "\t")
      ),
      file.path(output, "fraction_axis.tsv")
    )
    as.integer(exit_status)
  }
}
