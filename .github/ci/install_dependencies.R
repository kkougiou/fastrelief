##============================================================================##
## Cycle 1 dependency installation -------------------------------------------
##============================================================================##

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1L) {
  stop("Usage: Rscript install_dependencies.R packages", call. = FALSE)
}

packages_root <- normalizePath(arguments[[1L]], mustWork = TRUE)
package_names <- c("bivrfexact", "fastesm", "fastbiodiv", "fastrelief")
local_install_order <- c("bivrfexact", "fastrelief", "fastbiodiv", "fastesm")

## Parse all dependency fields from all four DESCRIPTION files.  Sibling
## packages are excluded here and installed from the checked-out private
## directories below, never through a public remotes/GitHub specification.
dependency_fields <- c("Depends", "Imports", "LinkingTo", "Suggests", "Enhances")
parse_dependency_names <- function(description_path) {
  description <- read.dcf(description_path)
  present_fields <- intersect(dependency_fields, colnames(description))
  if (!length(present_fields)) {
    return(character())
  }
  field_text <- unname(description[1L, present_fields, drop = TRUE])
  tokens <- unlist(strsplit(field_text, ",", fixed = TRUE), use.names = FALSE)
  tokens <- trimws(tokens)
  tokens <- sub("\\s*\\(.*$", "", tokens)
  tokens[nzchar(tokens)]
}

description_paths <- file.path(packages_root, package_names, "DESCRIPTION")
missing_descriptions <- description_paths[!file.exists(description_paths)]
if (length(missing_descriptions)) {
  stop(
    "Missing checked-out DESCRIPTION files: ",
    paste(missing_descriptions, collapse = ", "),
    call. = FALSE
  )
}

external_dependencies <- unique(unlist(
  lapply(description_paths, parse_dependency_names),
  use.names = FALSE
))
external_dependencies <- setdiff(
  external_dependencies,
  c(package_names, "R", rownames(installed.packages(priority = "base")))
)

# CI tooling is not required to be declared by every package.  It remains
# an ordinary external package installation through pak, not a local remote.
external_dependencies <- unique(c(
  external_dependencies,
  "pak",
  "rcmdcheck",
  "covr",
  "digest",
  "tinytex"
))

options(repos = c(CRAN = Sys.getenv("CRAN_REPO", "https://cloud.r-project.org")))
if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages("pak")
}
pak::pkg_install(
  external_dependencies,
  ask = FALSE,
  upgrade = FALSE
)

## Install local siblings sequentially so each compiled dependency is
## available before the next package is built.  This order is intentional:
## bivrfexact -> fastrelief -> fastbiodiv -> fastesm.
for (package_name in local_install_order) {
  local_package <- file.path(packages_root, package_name)
  if (!dir.exists(local_package)) {
    stop("Missing local sibling directory: ", local_package, call. = FALSE)
  }
  install.packages(
    local_package,
    repos = NULL,
    type = "source",
    INSTALL_opts = "--no-multiarch"
  )
}

cat("External dependencies installed through pak; local siblings installed sequentially.\n")
