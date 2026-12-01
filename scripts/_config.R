# Shared local-data configuration. Run scripts from the repository root.
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = "")
if (!nzchar(PROJECT_ROOT)) {
  stop("Set PROJECT_ROOT to a separate local analysis directory before running this script.")
}
dir.create(PROJECT_ROOT, recursive = TRUE, showWarnings = FALSE)
PROJECT_ROOT <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = TRUE)
repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (identical(tolower(PROJECT_ROOT), tolower(repo_root))) {
  stop("PROJECT_ROOT must be outside the public code repository to keep local-level data out of version control.")
}
