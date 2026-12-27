# Internal helper: resolve projected linear unit (metres per CRS unit), rejecting missing/unresolved units
.fb_projected_linear_unit_m <- function(r, context = "Projected SpatRaster") {
  if (isTRUE(terra::is.lonlat(r))) return(NA_real_)
  crs_s <- tryCatch(as.character(terra::crs(r))[1L], error = function(e) "")
  if (is.na(crs_s) || !nzchar(trimws(crs_s))) {
    stop(sprintf(
      "%s has an empty CRS; cannot resolve metric linear units. Assign a valid projected CRS with explicit linear units.",
      context
    ), call. = FALSE)
  }
  lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r))[1L], error = function(e) NA_real_))
  if (!is.finite(lu) || lu <= 0) {
    stop(sprintf(
      "%s has unresolved or non-positive linear units (%s); assign a projected CRS with explicit metric linear units.",
      context, as.character(lu)
    ), call. = FALSE)
  }
  lu
}

# Grid geometry, linear units and cell areas
.fb_grid_metrics <- function(r,
                             valid_cells = NULL,
                             cell_area_km2 = NULL,
                             context = "SpatRaster",
                             compute_area = TRUE) {
  r1 <- r[[1L]]
  H <- terra::nrow(r1)
  W <- terra::ncol(r1)
  nc_tot <- terra::ncell(r1)
  ext_v <- as.vector(terra::ext(r1))
  crs_s <- terra::crs(r1)
  res_v <- as.numeric(terra::res(r1))
  is_ll <- isTRUE(terra::is.lonlat(r1))

  if (is_ll) {
    y_rows <- terra::yFromRow(r1, seq_len(H))
    dy_m <- res_v[2L] * 111320.0
    dx_row_m <- res_v[1L] * 111320.0 * pmax(0.05, cos(y_rows * pi / 180.0))
    lu <- NA_real_
  } else if (is.null(cell_area_km2)) {
    lu <- .fb_projected_linear_unit_m(r1, context = context)
    dy_m <- res_v[2L] * lu
    dx_row_m <- rep(res_v[1L] * lu, H)
  } else {
    lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r1))[1L], error = function(e) NA_real_))
    if (!is.finite(lu) || lu <= 0) lu <- NA_real_
    dy_m <- if (is.finite(lu)) res_v[2L] * lu else NA_real_
    dx_row_m <- if (is.finite(lu)) rep(res_v[1L] * lu, H) else rep(NA_real_, H)
  }

  area_vec <- NULL
  area_mode <- NULL
  if (isTRUE(compute_area)) {
    n_out <- if (is.null(valid_cells)) nc_tot else length(valid_cells)
    if (is.null(cell_area_km2)) {
      if (is_ll) {
        cs <- terra::values(terra::cellSize(r1, unit = "km"), mat = FALSE)
        area_vec <- if (is.null(valid_cells)) as.numeric(cs) else as.numeric(cs[valid_cells])
        area_mode <- "geographic_per_cell"
      } else {
        a_one <- (dx_row_m[1L] * dy_m) / 1e6
        area_vec <- rep(a_one, n_out)
        area_mode <- "projected_constant"
      }
    } else if (length(cell_area_km2) == 1L) {
      area_vec <- rep(as.numeric(cell_area_km2), n_out)
      area_mode <- "user_scalar"
    } else if (length(cell_area_km2) == n_out) {
      area_vec <- as.numeric(cell_area_km2)
      area_mode <- "user_vector"
    } else {
      stop(sprintf(
        "`cell_area_km2` length (%d) must be 1 or match target cell count (%d).",
        length(cell_area_km2), n_out
      ), call. = FALSE)
    }
    if (any(!is.finite(area_vec) | area_vec <= 0)) {
      stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
    }
  }

  list(
    H             = as.integer(H),
    W             = as.integer(W),
    ncell         = as.numeric(nc_tot),
    ext           = ext_v,
    crs           = crs_s,
    res_xy        = res_v,
    is_lonlat     = is_ll,
    linear_unit_m = lu,
    dx_row_m      = as.numeric(dx_row_m),
    dy_m          = as.numeric(dy_m),
    area_km2      = area_vec,
    area_mode     = area_mode
  )
}

# Internal boolean env-var parser (rejects "", "false", "0", "no", "off")
.frel_env_truthy <- function(val) {
  v <- tolower(trimws(as.character(val)[1L]))
  nzchar(v) && !(v %in% c("false", "0", "no", "off"))
}

# Detect PSOCK workers without relying on private parallel functions.
.frel_is_psock_worker <- function() {
  if (.frel_env_truthy(Sys.getenv("ESMVERSE_PSOCK_WORKER", ""))) return(TRUE)
  args <- commandArgs()
  any(grepl("RSOCK", args, fixed = TRUE)) || any(startsWith(args, "MASTER="))
}

# Internal helper: enforce PSOCK 1-thread clamp and CRAN <= 2-core thread ceiling
.frel_resolve_threads <- function(n_threads = 1L) {
  if (!is.numeric(n_threads) || length(n_threads) != 1L || !is.finite(n_threads) ||
      n_threads < 1 || n_threads != floor(n_threads)) {
    stop("`n_threads` must be a positive integer.", call. = FALSE)
  }
  nt <- as.integer(n_threads)
  if (.frel_is_psock_worker()) {
    return(1L)
  }
  if (.frel_env_truthy(Sys.getenv("_R_CHECK_LIMIT_CORES_", "")) &&
      !identical(Sys.getenv("NOT_CRAN"), "true")) {
    nt <- min(nt, 2L)
  }
  nt
}

