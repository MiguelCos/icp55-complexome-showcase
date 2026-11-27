test_that("container build revision is preferred over an absent git directory", {
  git_commit <- getFromNamespace(".complexome_git_commit", "complexProteoformTerminomics")
  withr::local_envvar(COMPLEXOME_RUNTIME_COMMIT = "0123456789abcdef")

  expect_equal(
    git_commit(tempdir()),
    "0123456789abcdef"
  )
})

test_that("repository and linked worktree revisions are recorded", {
  git <- Sys.which("git")

  skip_if(!nzchar(git), "Git is required for worktree provenance.")

  withr::local_envvar(COMPLEXOME_RUNTIME_COMMIT = NA_character_)

  fixture_root <- withr::local_tempdir()

  repository <- file.path(fixture_root, "repository")

  worktree <- file.path(fixture_root, "linked worktree")

  git_command <- function(arguments) {
    result <- suppressWarnings(system2(
      git,
      vapply(arguments, shQuote, character(1)),
      stdout = TRUE,
      stderr = TRUE
    ))

    expect_true(is.null(attr(result, "status")), info = paste(result, collapse = "\n"))

    result
  }

  git_command(c("init", "--quiet", repository))
  git_command(c(
    "-C", repository,
    "-c", "user.name=Provenance test",
    "-c", "user.email=provenance@example.invalid",
    "commit", "--quiet", "--allow-empty", "-m", "Provenance fixture"
  ))
  git_command(c("-C", repository, "worktree", "add", "--quiet", "--detach", worktree, "HEAD"))

  expected_commit <- git_command(c("-C", repository, "rev-parse", "HEAD"))[[1L]]

  git_commit <- getFromNamespace(".complexome_git_commit", "complexProteoformTerminomics")

  expect_true(file.exists(file.path(worktree, ".git")))
  expect_false(dir.exists(file.path(worktree, ".git")))
  expect_equal(git_commit(repository), expected_commit)
  expect_equal(git_commit(worktree), expected_commit)
  expect_true(is.na(git_commit(fixture_root)))
})

