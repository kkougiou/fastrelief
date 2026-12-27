##============================================================================##
## Cycle 1 deterministic compiled-kernel corpus ------------------------------
##============================================================================##

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L) {
  stop(
    "Usage: Rscript run_kernel_corpus.R packages/<package> <hash-csv>",
    call. = FALSE
  )
}

package_root <- normalizePath(arguments[[1L]], mustWork = TRUE)
hash_csv <- normalizePath(arguments[[2L]], mustWork = FALSE)
dir.create(dirname(hash_csv), recursive = TRUE, showWarnings = FALSE)
description <- read.dcf(file.path(package_root, "DESCRIPTION"))
package_name <- description[1L, "Package"]
fixture_path <- file.path(
  package_root,
  "tests",
  "testthat",
  "fixtures",
  "kernel-corpus.R"
)
if (!file.exists(fixture_path)) {
  stop("Missing deterministic kernel fixture: ", fixture_path, call. = FALSE)
}

if (!requireNamespace(package_name, quietly = TRUE)) {
  stop("Installed package is unavailable: ", package_name, call. = FALSE)
}
loadNamespace(package_name)

fixture_environment <- new.env(parent = globalenv())
sys.source(fixture_path, envir = fixture_environment)
fixture_name <- paste0("cycle1_", package_name, "_kernels")
if (!exists(fixture_name, envir = fixture_environment, inherits = FALSE)) {
  stop("Fixture function not found: ", fixture_name, call. = FALSE)
}
fixture_function <- get(fixture_name, envir = fixture_environment, inherits = FALSE)

serial_payload <- fixture_function(n_threads = 1L)
parallel_payload <- fixture_function(n_threads = 8L)
if (!identical(serial_payload, parallel_payload)) {
  stop(
    "Kernel corpus is not identical between n_threads = 1 and 8 for ",
    package_name,
    call. = FALSE
  )
}
if (!is.list(serial_payload) || is.null(names(serial_payload))) {
  stop("Kernel fixture must return a named list: ", fixture_name, call. = FALSE)
}

## Recover the generated RcppExports inventory from the package source and
## require an exact name match.  This prevents a passing hash file from
## silently omitting a newly compiled wrapper.
exports_path <- file.path(package_root, "R", "RcppExports.R")
if (!file.exists(exports_path)) {
  stop("Missing compiled-wrapper inventory: ", exports_path, call. = FALSE)
}
exports_lines <- readLines(exports_path, warn = FALSE, encoding = "UTF-8")
wrapper_lines <- grep("<- function\\(", exports_lines, value = TRUE)
compiled_wrapper_names <- unique(sub(
  "\\s*<- function\\(.*$",
  "",
  trimws(wrapper_lines)
))
missing_wrappers <- setdiff(compiled_wrapper_names, names(serial_payload))
extra_wrappers <- setdiff(names(serial_payload), compiled_wrapper_names)
if (length(missing_wrappers) || length(extra_wrappers)) {
  stop(
    "Kernel fixture inventory mismatch; missing = ",
    paste(missing_wrappers, collapse = ", "),
    "; extra = ",
    paste(extra_wrappers, collapse = ", "),
    call. = FALSE
  )
}

## Hash serialized semantic payloads, never external-pointer addresses.
## Hardware/SIMD metadata is retained but marked pending for cross-platform
## comparison; all computational wrapper rows remain ordinary hash rows.
csv_escape <- function(value) {
  paste0('"', gsub('"', '""', as.character(value), fixed = TRUE), '"')
}
wrapper_names <- names(serial_payload)
hash_payload <- function(payload) {
  vapply(
    wrapper_names,
    function(wrapper_name) {
      serialized_payload <- serialize(
        payload[[wrapper_name]],
        connection = NULL,
        version = 2L
      )
      digest::digest(
        serialized_payload,
        algo = "sha256",
        serialize = FALSE
      )
    },
    character(1L)
  )
}
hashes_1 <- hash_payload(serial_payload)
hashes_8 <- hash_payload(parallel_payload)
cross_platform_pending <- grepl(
  "hardware|simd|openmp|cpu|architecture",
  wrapper_names,
  ignore.case = TRUE
)

csv_lines <- c(
  "package,wrapper,sha256_1,sha256_8,identical_1_8,cross_platform_pending",
  vapply(
    seq_along(wrapper_names),
    function(index) paste(
      csv_escape(c(
        package_name,
        wrapper_names[[index]],
        hashes_1[[index]],
        hashes_8[[index]],
        "TRUE",
        if (cross_platform_pending[[index]]) "TRUE" else "FALSE"
      )),
      collapse = ","
    ),
    character(1L)
  )
)
writeLines(csv_lines, hash_csv, useBytes = TRUE)
cat("Kernel hash CSV written: ", hash_csv, "\n", sep = "")
