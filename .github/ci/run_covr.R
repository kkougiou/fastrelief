##============================================================================##
## Cycle 1 coverage report ----------------------------------------------------
##============================================================================##

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 3L) {
  stop(
    "Usage: Rscript run_covr.R packages/<package> <coverage-log> <coverage-html>",
    call. = FALSE
  )
}

package_root <- normalizePath(arguments[[1L]], mustWork = TRUE)
coverage_log <- normalizePath(arguments[[2L]], mustWork = FALSE)
coverage_html <- normalizePath(arguments[[3L]], mustWork = FALSE)
dir.create(dirname(coverage_log), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(coverage_html), recursive = TRUE, showWarnings = FALSE)

coverage_result <- tryCatch(
  {
    coverage <- covr::package_coverage(path = package_root, type = "tests")
    covr::report(coverage, file = coverage_html)
    coverage
  },
  error = function(error_condition) {
    structure(list(error = error_condition), class = "cycle1_covr_error")
  }
)
saveRDS(coverage_result, paste0(coverage_log, ".rds"))
if (inherits(coverage_result, "cycle1_covr_error")) {
  stop(
    "Coverage raised an R condition: ",
    conditionMessage(coverage_result$error),
    call. = FALSE
  )
}
cat("Coverage report written: ", coverage_html, "\n", sep = "")
