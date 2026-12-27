##============================================================================##
## Cycle 1 full-manual R CMD check -------------------------------------------
##============================================================================##

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L) {
  stop(
    "Usage: Rscript run_rcmdcheck.R packages/<package> <check-log>",
    call. = FALSE
  )
}

package_root <- normalizePath(arguments[[1L]], mustWork = TRUE)
check_log <- normalizePath(arguments[[2L]], mustWork = FALSE)
dir.create(dirname(check_log), recursive = TRUE, showWarnings = FALSE)
package_name <- read.dcf(file.path(package_root, "DESCRIPTION"))[1L, "Package"]

check_directory <- file.path(
  dirname(check_log),
  paste0(package_name, "-check")
)
if (dir.exists(check_directory)) {
  stop("Check directory already exists; preserve the prior run: ", check_directory)
}
dir.create(check_directory, recursive = TRUE, showWarnings = FALSE)

## Keep TeX deterministic and prevent a pre-installed MiKTeX from shadowing
## TinyTeX on Windows.  The workflow also removes MiKTeX from PATH before
## this script starts, but this process-local guard protects direct calls.
Sys.setenv(R_TEXI2DVICMD = if (.Platform$OS.type == "windows") "false" else "emulation")
if (.Platform$OS.type == "windows") {
  path_parts <- strsplit(Sys.getenv("PATH"), .Platform$path.sep, fixed = TRUE)[[1L]]
  path_parts <- path_parts[!grepl("MiKTeX", path_parts, ignore.case = TRUE)]
  Sys.setenv(PATH = paste(path_parts, collapse = .Platform$path.sep))
}

## build_args = character() deliberately retains manual PDF/HTML generation;
## --as-cran retains vignette rebuilding.  error_on = "never" is safe only
## because the strict own-package parser runs after this complete log exists.
check_result <- tryCatch(
  rcmdcheck::rcmdcheck(
    path = package_root,
    args = c("--as-cran"),
    build_args = character(),
    error_on = "never",
    check_dir = check_directory,
    quiet = FALSE
  ),
  error = function(error_condition) {
    structure(list(error = error_condition), class = "cycle1_rcmdcheck_error")
  }
)
saveRDS(check_result, paste0(check_log, ".rds"))

check_logs <- list.files(
  check_directory,
  pattern = "00check\\.log$",
  recursive = TRUE,
  full.names = TRUE
)
if (!length(check_logs)) {
  stop(
    "R CMD check produced no recursive 00check.log under ",
    check_directory,
    call. = FALSE
  )
}
check_log_info <- file.info(check_logs)
actual_check_log <- check_logs[[which.max(check_log_info$mtime)]]
if (!file.copy(actual_check_log, check_log, overwrite = TRUE)) {
  stop("Could not copy actual R CMD check log to ", check_log, call. = FALSE)
}
if (inherits(check_result, "cycle1_rcmdcheck_error")) {
  stop(
    "rcmdcheck failed before a valid check result: ",
    conditionMessage(check_result$error),
    call. = FALSE
  )
}

## Do not let a successful rcmdcheck return hide a route that suppressed a
## required manual or vignette stage.  The exact E/W/N verdict remains the
## responsibility of check_gate.py.
check_lines <- readLines(check_log, warn = FALSE, encoding = "UTF-8")
required_markers <- c(
  "checking PDF version of manual",
  "checking HTML version of manual",
  "vignette"
)
marker_present <- vapply(
  required_markers,
  function(marker) any(grepl(marker, check_lines, fixed = TRUE)),
  logical(1L)
)
if (!all(marker_present)) {
  stop(
    "Full manual/vignette evidence is missing from the check log for ",
    package_name,
    ": ",
    paste(required_markers[!marker_present], collapse = ", "),
    call. = FALSE
  )
}

cat("Complete check log written: ", check_log, "\n", sep = "")
