# Bootstrap with base R. CI has no installed development tools at this point.
##============================================================================##
# 1. Read package requirements and trusted refs ----
##============================================================================##

#' Parse DESCRIPTION fields into named minimum versions, preserving repeated constraints.
read_dependencies <- function(record, fields) {
  fields <- intersect(fields, colnames(record))
  entries <- unlist(strsplit(record[1L, fields], ",", fixed = TRUE), use.names = FALSE)
  entries <- trimws(gsub("[\r\n]+", " ", entries))
  entries <- entries[nzchar(entries)]
  if (!length(entries)) {
    return(character())
  }

  # Fail explicitly if a future DESCRIPTION needs a different comparison.
  pattern <- "^([A-Za-z][A-Za-z0-9.]*)(?:\\s*\\(\\s*>=\\s*([0-9.-]+)\\s*\\))?$"
  entries <- sub("^kkougiou/esmversetemplate$", "esmversetemplate", entries)
  invalid <- !grepl(pattern, entries, perl = TRUE)
  if (any(invalid)) {
    stop("Unsupported dependency constraint: ", paste(entries[invalid], collapse = ", "))
  }
  packages <- sub(pattern, "\\1", entries, perl = TRUE)
  versions <- sub(pattern, "\\2", entries, perl = TRUE)
  versions[!nzchar(versions)] <- "0.0"
  stats::setNames(versions, packages)
}

#' Automatic events always use main. Private rehearsals use an explicit branch.
sibling_ref <- function(
  event = Sys.getenv("GITHUB_EVENT_NAME"),
  ref = Sys.getenv("ESMVERSE_SIBLING_REF", "main")
) {
  if (nzchar(event) && event != "workflow_dispatch") {
    return("main")
  }
  if (!ref %in% c("main", "feat/v240-prelaunch-hardening")) {
    stop("Unsupported sibling_ref: ", ref)
  }
  ref
}

#' Return each sibling's strongest floor in installation order, excluding the target.
sibling_closure <- function(requirements, package) {
  # Hard sibling edges mirror Depends, Imports and LinkingTo in the suite.
  edges <- list(
    bivrfexact = character(),
    fastnulls = character(),
    fastrelief = character(),
    fastbiodiv = character(),
    fastesm = c(bivrfexact = "1.1.0", fastnulls = "1.2.0"),
    fastcons = c(fastbiodiv = "2.3.0"),
    esmverse = c(
      bivrfexact = "1.1.0",
      fastnulls = "1.2.0",
      fastrelief = "2.2.0",
      fastbiodiv = "2.3.0",
      fastesm = "2.4.0",
      fastcons = "1.3.0"
    ),
    esmversetemplate = character()
  )
  for (name in rev(names(edges))) {
    if (name %in% names(requirements)) {
      requirements <- c(requirements, edges[[name]])
    }
  }
  selected <- setdiff(intersect(names(edges), names(requirements)), package)
  vapply(
    selected,
    function(name) {
      versions <- requirements[names(requirements) == name]
      as.character(max(numeric_version(versions)))
    },
    character(1)
  )
}

##============================================================================##

##============================================================================##
# 2. Resolve local, indexed and source installations ----
##============================================================================##

#' Resolve a single sibling and retain the evidence needed to diagnose a failed solve.
resolve_sibling <- function(name, minimum, available, local_root, ref) {
  local <- file.path(local_root, name)
  path <- file.path(local, "DESCRIPTION")
  local_version <- "absent"
  indexed <- "absent"
  if (name %in% rownames(available)) {
    indexed <- available[name, "Version"]
  }
  if (file.exists(path)) {
    record <- read.dcf(path)
    stopifnot(record[1, "Package"] == name)
    local_version <- record[1, "Version"]
  }

  # An explicit rehearsal ref must not be superseded by a published release.
  remote <- paste0("kkougiou/", name, "@", ref)
  spec <- remote
  use_index <- ref == "main" && name != "esmversetemplate"
  if (use_index && indexed != "absent" && utils::compareVersion(indexed, minimum) >= 0L) {
    spec <- name
  }
  if (local_version != "absent" && utils::compareVersion(local_version, minimum) >= 0L) {
    spec <- paste0("local::", normalizePath(local, winslash = "/"))
  }
  message(
    name,
    " >= ",
    minimum,
    " | local ",
    local_version,
    " | R-universe ",
    indexed,
    " | GitHub ",
    remote,
    " | selected ",
    spec
  )
  spec
}

#' Assemble a single pak solve for the target, its closure and the job tools.
resolve_hygiene_plan <- function(
  description,
  mode,
  available,
  local_root = Sys.getenv("ESMVERSE_SIBLINGS_DIR", ".."),
  remote_ref = sibling_ref()
) {
  stopifnot(
    mode %in% c("check", "integration", "website", "sanitizer"),
    "Version" %in% colnames(available)
  )
  package <- description[1L, "Package"]
  hard <- read_dependencies(description, c("Depends", "Imports", "LinkingTo"))
  optional <- read_dependencies(description, "Suggests")
  required <- hard
  # Use compatible suggested siblings in ordinary jobs if they are available.
  # The separate integration job also requires the unindexed ones.
  if (mode == "check") {
    suggested <- sibling_closure(optional, package)
    visible <- names(suggested) %in%
      rownames(available) |
      file.exists(file.path(local_root, names(suggested), "DESCRIPTION"))
    required <- c(hard, suggested[visible])
  }

  # Combined tests must see declared Enhances even before repository indexing.
  if (mode == "integration") {
    required <- c(hard, optional, read_dependencies(description, "Enhances"))
  }
  tools <- if (mode == "sanitizer") "testthat" else "rcmdcheck"
  if (mode == "website") {
    website <- read_dependencies(description, "Config/Needs/website")
    # Quarto articles are precomputed. Only the theme and hard siblings are
    # needed from GitHub to render a standalone checkout and its Rmd.
    required <- c(hard, esmversetemplate = "0.1.0", pkgdown = "2.2.0", bslib = "0.8.0")
    optional <- c(optional, website)
    tools <- c("pkgdown", "bslib", "quarto")
  }
  # The Rmd and precomputed articles can render before the entire suite is public.
  # Keep the complete website dependency set on the normal public branch.
  standalone_preview <- remote_ref != "main" && package %in% c("bivrfexact", "fastnulls", "fastesm")
  if (mode == "website" && !standalone_preview) {
    required <- c(required, website)
  }
  minimum <- sibling_closure(required, package)
  specs <- vapply(
    names(minimum),
    function(name) {
      resolve_sibling(name, minimum[[name]], available, local_root, remote_ref)
    },
    character(1)
  )

  # Keep the lightweight checks separate from the strict integration run.
  extras <- unique(names(optional))
  siblings <- names(sibling_closure(optional, package))
  external <- setdiff(extras, c(siblings, package))
  if (mode == "sanitizer") {
    # Integration checks the full set. Keep the native jobs focused on package code.
    heavy_optional <- c(
      "ecospat",
      "landscapemetrics",
      "nullcat",
      "phyloregion",
      "phylospatial",
      "prioritizr",
      "openxlsx",
      "patchwork",
      "ragg",
      "knitr",
      "rmarkdown",
      "rangeModelMetadata"
    )
    external <- setdiff(external, heavy_optional)
  }
  missing <- setdiff(external, rownames(available))
  if (mode != "integration") {
    external <- setdiff(external, missing)
  }
  list(
    package = package,
    minimum = minimum,
    sibling_specs = specs,
    missing = missing,
    integration_deps = if (mode == "integration") {
      c(optional, read_dependencies(description, "Enhances"))
    } else {
      character()
    },
    install_specs = unique(c("local::.", specs, external, tools))
  )
}

##============================================================================##

##============================================================================##
# 3. Install and confirm the resolved versions ----
##============================================================================##

#' Fail on a missing or too-old installation, even if the package manager returned success.
verify_siblings <- function(plan, installed = utils::installed.packages()) {
  for (name in names(plan$minimum)) {
    minimum <- plan$minimum[[name]]
    if (
      !name %in% rownames(installed) ||
        utils::compareVersion(installed[name, "Version"], minimum) < 0L
    ) {
      stop(
        name,
        " >= ",
        minimum,
        " unavailable after checking local, R-universe and GitHub. ",
        "Selected source: ",
        plan$sibling_specs[[name]]
      )
    }
    message(
      "Installed ",
      name,
      " ",
      installed[name, "Version"],
      " from ",
      plan$sibling_specs[[name]]
    )
  }
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(arguments) == 1L)
  ref <- sibling_ref()
  repos <- getOption("repos")
  repos <- repos[repos != "@CRAN@"]
  if (!"CRAN" %in% names(repos)) {
    repos <- c(repos, CRAN = "https://cloud.r-project.org")
  }
  # Private rehearsals resolve the explicit sibling branch without querying a public suite index.
  if (ref == "main") {
    repos <- c(ESMverse = "https://kkougiou.r-universe.dev", repos)
  }
  options(repos = repos)
  available <- utils::available.packages(type = "source")
  plan <- resolve_hygiene_plan(read.dcf("DESCRIPTION"), arguments, available, remote_ref = ref)
  if (length(plan$missing)) {
    message("Optional packages missing from index: ", paste(plan$missing, collapse = ", "))
  }

  # Include the dependency trace on failure. Never print authentication values.
  if (!requireNamespace("pak", quietly = TRUE)) {
    # Prefer r-lib's static binary repository so R-devel runners need no libcurl headers.
    pak_repo <- sprintf(
      "https://r-lib.github.io/p/pak/stable/%s/%s/%s",
      .Platform$pkgType,
      R.Version()$os,
      R.Version()$arch
    )
    tryCatch(
      utils::install.packages("pak", repos = pak_repo),
      error = function(e) message("Static pak unavailable: ", conditionMessage(e))
    )
    if (!requireNamespace("pak", quietly = TRUE)) {
      utils::install.packages("pak")
    }
  }
  tryCatch(
    pak::pkg_install(plan$install_specs, dependencies = NA, ask = FALSE, upgrade = FALSE),
    error = function(error) {
      detail <- paste(names(plan$minimum), ">=", plan$minimum, "via", plan$sibling_specs)
      stop(
        "Installation failed for ",
        plan$package,
        ". Local, R-universe and GitHub plan: ",
        paste(detail, collapse = ", "),
        "\n",
        conditionMessage(error)
      )
    }
  )
  verify_siblings(plan)
  # A dependency may be installed but fail to load or be too old for its tests.
  for (i in seq_along(plan$integration_deps)) {
    name <- names(plan$integration_deps)[i]
    minimum <- plan$integration_deps[[i]]
    if (!requireNamespace(name, quietly = TRUE) || utils::packageVersion(name) < minimum) {
      stop("Integration requires ", name, " >= ", minimum)
    }
  }
  if (arguments == "website") {
    stopifnot(
      utils::packageVersion("pkgdown") >= "2.2.0",
      utils::packageVersion("bslib") >= "0.8.0"
    )
  }
}

##============================================================================##
