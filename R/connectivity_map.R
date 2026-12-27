#' Publication Relief Map for Connectivity, Current Density & Corridors
#'
#' Renders circuit current density, Omniscape normalized current (`norm_current`),
#' least-cost corridors, patch importance (`dPC`), or landscape resistance over
#' an optional Swiss-style Imhof topographic relief base (`biodiv_relief`) with
#' layer-aware, unit-invariant stretches and color palettes.
#'
#' @details
#' - Accepts either a duck-typed `"biodiv_connectivity"` object (without
#'   requiring \pkg{fastcons} to be installed or loaded) or a standalone
#'   `terra::SpatRaster`.
#' - **Layer-aware scale & palette defaults (`stretch = "auto"`, `palette = NULL`):**
#'   - `"current"`: unit-invariant positive-floor `log10` stretch (floor set at
#'     the lower positive quantile `quantile_limits[1]`) with sequential
#'     `"batlow"` (base R HCL approximation; Crameri et al., 2020).
#'   - `"norm_current"`: `log2` ratio stretch with a symmetric diverging palette
#'     centred at `0` (`norm_current = 1`, distinguishing impeded flow `< 1` from
#'     channelized flow `> 1`).
#'   - `"corridor"`: quantile stretch with **reversed** sequential `"batlow"` so
#'     low-cost optimal corridors stand out clearly.
#'   - `"dpc"` / `"resistance"`: quantile stretch with sequential `"batlow"`.
#' - **Caption-Carried Metadata:** `title` and `subtitle` default to `""` so
#'   publication canvases stay uncluttered and full metadata lives in the figure
#'   caption.
#'
#' @param x A `"biodiv_connectivity"` object (or duck-typed list with matching
#'   slots) or a `terra::SpatRaster`.
#' @param layer Layer to map: `"auto"` (default; selects `current` >
#'   `norm_current` > `corridor` > `dpc` > `resistance`), `"current"`,
#'   `"norm_current"`, `"corridor"`, `"dpc"`, or `"resistance"`.
#' @param stretch Numeric transformation before color mapping: `"auto"`
#'   (default; layer-aware), `"log10"`, `"quantile"`, or `"none"`.
#' @param quantile_limits Length-2 numeric vector `c(q_low, q_high)` in `[0, 1]`
#'   with `q_low < q_high` used for quantile clipping and the `log10` positive
#'   floor (default `c(0.01, 0.99)`).
#' @param relief Optional `"biodiv_relief"` object for Imhof hypsometric
#'   hillshade compositing.
#' @param palette Optional palette name (`"batlow"`, `"spectral_diverging"`,
#'   etc.) or vector of hex colors. If `NULL` (default), selected automatically
#'   per layer.
#' @param limits Optional length-2 numeric limits on the plotted (post-stretch)
#'   scale.
#' @param overlay_alpha Overlay opacity over terrain relief (default `0.82`).
#' @param overlay_lcp Logical; when `x` contains a least-cost path
#'   (`$corridor$lcp_xy`), overlay it as a crisp line (default `TRUE`).
#' @param lcp_colour,lcp_linewidth Line colour and width for overlaid LCP.
#' @param title,subtitle Optional map title and subtitle (default `""` for clean
#'   caption-carried publication canvases).
#' @param legend_title Optional colorbar heading; if `NULL`, derived cleanly from
#'   `layer` and `stretch`.
#' @param boundary,overlay_polys,rivers Optional vector overlays.
#' @param waterlines,waterline_km,place_labels,locator_inset,locator_loc Optional
#'   cartographic overlays and inset options (see [biodiv_map_continuous()]).
#' @param scalebar,north_arrow,graticule,furniture_loc,font_family,n_threads Map
#'   furniture, optional graticule, typography, and OpenMP thread count.
#' @param barwidth_mm,barheight_mm Colorbar dimensions in millimetres.
#'
#' @return An object of class `"biodiv_map"` with `$plot`, `$composite`,
#'   `$family = "connectivity"`, `$layer`, `$stretch`, `$source_raster`, and
#'   `esmverse_meta` recorded metadata attached.
#' @references
#' Crameri, F., Shephard, G. E. & Heron, P. J. (2020). The misuse of colour in
#' science communication. *Nature Communications*, 11(1), 5444.
#' <https://doi.org/10.1038/s41467-020-19160-7>. (Base R HCL `"Batlow"`
#' approximation via `grDevices::hcl.colors()`.)
#'
#' Imhof, E. (1982). *Cartographic Relief Presentation*. Walter de Gruyter.
#' <https://doi.org/10.1515/9783110844016>.
#'
#' McRae, B. H., Dickson, B. G., Keitt, T. H. & Shah, V. B. (2008). Using
#' circuit theory to model connectivity in ecology, evolution, and conservation.
#' *Ecology*, 89(10), 2712-2724. <https://doi.org/10.1890/07-1861.1>.
#'
#' Landau, V., Shah, V., Anantharaman, R. & Hall, K. (2021).
#' Omniscape.jl: Software to compute omnidirectional landscape connectivity.
#' *Journal of Open Source Software*, 6(57), 2829.
#' <https://doi.org/10.21105/joss.02829>.
#' @export
biodiv_map_connectivity <- function(x,
                                    layer = c("auto", "current", "norm_current", "corridor", "dpc", "resistance"),
                                    stretch = c("auto", "log10", "quantile", "none"),
                                    quantile_limits = c(0.01, 0.99),
                                    relief = NULL,
                                    palette = NULL,
                                    limits = NULL,
                                    overlay_alpha = 0.82,
                                    overlay_lcp = TRUE,
                                    lcp_colour = "#111111",
                                    lcp_linewidth = 0.75,
                                    title = "",
                                    subtitle = "",
                                    legend_title = NULL,
                                    boundary = NULL,
                                    overlay_polys = NULL,
                                    rivers = NULL,
                                    waterlines = FALSE,
                                    waterline_km = NULL,
                                    place_labels = NULL,
                                    locator_inset = NULL,
                                    locator_loc = c("tr", "tl", "br", "bl"),
                                    scalebar = TRUE,
                                    north_arrow = TRUE,
                                    graticule = FALSE,
                                    furniture_loc = "bl",
                                    font_family = "sans",
                                    n_threads = 1L,
                                    barwidth_mm = 84,
                                    barheight_mm = 5.6) {
  layer <- match.arg(layer)
  stretch <- match.arg(stretch)
  locator_loc <- match.arg(locator_loc)

  if (!is.numeric(quantile_limits) || length(quantile_limits) != 2L ||
      any(!is.finite(quantile_limits)) || quantile_limits[1L] < 0 ||
      quantile_limits[2L] > 1 || quantile_limits[1L] >= quantile_limits[2L]) {
    stop("`quantile_limits` must be a length-2 numeric vector `c(q_low, q_high)` with `0 <= q_low < q_high <= 1`.",
         call. = FALSE)
  }

  r_sel <- NULL
  resolved_layer <- layer
  lcp_xy <- NULL

  if (inherits(x, "SpatRaster")) {
    nms_low <- tolower(names(x))
    if (terra::nlyr(x) == 1L) {
      r_sel <- x[[1L]]
      if (layer == "auto") {
        nm1 <- nms_low[1L]
        resolved_layer <- if (grepl("norm_current", nm1, fixed = TRUE)) {
          "norm_current"
        } else if (grepl("current|flow_potential", nm1)) {
          "current"
        } else if (grepl("corridor", nm1, fixed = TRUE)) {
          "corridor"
        } else if (grepl("dpc", nm1, fixed = TRUE)) {
          "dpc"
        } else if (grepl("resist", nm1)) {
          "resistance"
        } else {
          "current"
        }
      }
    } else {
      if (layer == "auto") {
        pref <- c("current", "norm_current", "corridor", "dpc", "resistance")
        hit <- match(pref, nms_low)
        ok_h <- which(!is.na(hit))
        if (length(ok_h) > 0L) {
          resolved_layer <- pref[ok_h[1L]]
          r_sel <- x[[hit[ok_h[1L]]]]
        } else {
          resolved_layer <- "current"
          r_sel <- x[[1L]]
        }
      } else {
        idx <- match(layer, nms_low)
        if (is.na(idx)) {
          stop(sprintf("Layer '%s' not found in multi-layer `SpatRaster` `x` (available: %s).",
                       layer, paste(names(x), collapse = ", ")), call. = FALSE)
        }
        r_sel <- x[[idx]]
      }
    }
  } else if (inherits(x, "biodiv_connectivity") || is.list(x)) {
    cur_r  <- x[["current"]]
    corr_o <- x[["corridor"]]
    corr_r <- if (is.list(corr_o)) corr_o[["raster"]] else NULL
    dpc_r  <- x[["dpc_raster"]]
    res_r  <- x[["resistance"]]

    has_current <- inherits(cur_r, "SpatRaster") &&
      ("current" %in% names(cur_r) || terra::nlyr(cur_r) >= 1L)
    has_norm    <- inherits(cur_r, "SpatRaster") && ("norm_current" %in% names(cur_r))
    has_corr    <- inherits(corr_r, "SpatRaster") && ("corridor" %in% names(corr_r))
    has_dpc     <- inherits(dpc_r, "SpatRaster")
    has_res     <- inherits(res_r, "SpatRaster")

    if (layer == "auto") {
      if (has_current) {
        resolved_layer <- "current"
      } else if (has_norm) {
        resolved_layer <- "norm_current"
      } else if (has_corr) {
        resolved_layer <- "corridor"
      } else if (has_dpc) {
        resolved_layer <- "dpc"
      } else if (has_res) {
        resolved_layer <- "resistance"
      } else {
        stop("No mappable connectivity raster (`current`, `norm_current`, `corridor`, `dpc_raster`, or `resistance`) found in `x`.",
             call. = FALSE)
      }
    }

    r_sel <- switch(resolved_layer,
      current = {
        if (!has_current) stop("Object `x` has no `$current` raster; run `biodiv_connectivity(method = 'circuit' | 'omniscape')`.", call. = FALSE)
        if ("current" %in% names(cur_r)) cur_r[["current"]] else cur_r[[1L]]
      },
      norm_current = {
        if (!has_norm) stop("Object `x` has no `norm_current` layer; run `biodiv_connectivity(method = 'omniscape', compute_null = TRUE)`.", call. = FALSE)
        cur_r[["norm_current"]]
      },
      corridor = {
        if (!has_corr) stop("Object `x` has no `$corridor$raster[['corridor']]` layer.", call. = FALSE)
        corr_r[["corridor"]]
      },
      dpc = {
        if (!has_dpc) stop("Object `x` has no `$dpc_raster` layer.", call. = FALSE)
        dpc_r[[1L]]
      },
      resistance = {
        if (!has_res) {
          stop("Object `x` has no stored `$resistance` raster; pass the resistance `SpatRaster` directly or compute with `fastcons::biodiv_connectivity()`.",
               call. = FALSE)
        }
        res_r[[1L]]
      }
    )

    if (isTRUE(overlay_lcp) && is.list(corr_o) && !is.null(corr_o[["lcp_xy"]]) &&
        is.matrix(corr_o[["lcp_xy"]]) && nrow(corr_o[["lcp_xy"]]) >= 2L &&
        resolved_layer %in% c("corridor", "current", "resistance")) {
      lcp_xy <- corr_o[["lcp_xy"]]
    }
  } else {
    stop("`x` must be a `biodiv_connectivity` object (or compatible list) or a `terra::SpatRaster`.", call. = FALSE)
  }

  v_raw <- as.numeric(terra::values(r_sel, mat = FALSE))
  fin <- is.finite(v_raw)
  if (!any(fin)) stop("Selected connectivity layer contains no finite values.", call. = FALSE)

  stretch_used <- if (stretch == "auto") {
    switch(resolved_layer,
      current      = "log10",
      norm_current = "log2_ratio",
      "quantile"
    )
  } else {
    stretch
  }

  v_tr <- v_raw
  lims_use <- limits

  if (stretch_used == "log10") {
    pos <- v_raw[fin & v_raw > 0]
    pos_floor <- if (length(pos) > 0L) {
      q_lo <- as.numeric(stats::quantile(pos, probs = quantile_limits[1L], names = FALSE))
      max(q_lo, min(pos), .Machine$double.xmin)
    } else {
      1e-12
    }
    v_tr <- ifelse(!fin, NA_real_, log10(pmax(v_raw, pos_floor)))
    if (is.null(lims_use)) {
      qs <- as.numeric(stats::quantile(v_tr[fin], probs = quantile_limits, names = FALSE))
      if (!is.finite(qs[1L]) || !is.finite(qs[2L]) || qs[1L] >= qs[2L]) {
        qs <- range(v_tr[fin])
        if (qs[1L] >= qs[2L]) qs <- qs + c(-0.5, 0.5)
      }
      lims_use <- qs
    }
  } else if (stretch_used == "log2_ratio") {
    pos <- v_raw[fin & v_raw > 0]
    pos_floor <- if (length(pos) > 0L) max(min(pos), 1e-6) else 1e-6
    v_tr <- ifelse(!fin, NA_real_, log2(pmax(v_raw, pos_floor)))
    if (is.null(lims_use)) {
      q_abs <- as.numeric(stats::quantile(abs(v_tr[fin]), probs = quantile_limits[2L], names = FALSE))
      half_span <- if (is.finite(q_abs) && q_abs > 1e-6) max(q_abs, 0.25) else 1.0
      lims_use <- c(-half_span, half_span)
    }
  } else if (stretch_used == "quantile") {
    if (is.null(lims_use)) {
      qs <- as.numeric(stats::quantile(v_raw[fin], probs = quantile_limits, names = FALSE))
      if (!is.finite(qs[1L]) || !is.finite(qs[2L]) || qs[1L] >= qs[2L]) {
        qs <- range(v_raw[fin])
        if (qs[1L] >= qs[2L]) qs <- qs + c(-0.5, 0.5)
      }
      lims_use <- qs
    }
  }

  r_plot <- terra::rast(r_sel)
  terra::values(r_plot) <- v_tr
  names(r_plot) <- resolved_layer

  pal_use <- if (!is.null(palette)) {
    palette
  } else {
    switch(resolved_layer,
      norm_current = rev(biodiv_palette("spectral_diverging", 256L)),
      corridor     = rev(biodiv_palette("batlow", 256L)),
      biodiv_palette("batlow", 256L)
    )
  }

  leg_ttl <- if (!is.null(legend_title)) {
    legend_title
  } else {
    switch(resolved_layer,
      current      = if (stretch_used == "log10") "Current density (log10)" else "Current density",
      norm_current = if (stretch_used == "log2_ratio") "Normalized current (log2 ratio)" else "Normalized current",
      corridor     = "Least-cost corridor cost",
      dpc          = "Patch importance (dPC %)",
      resistance   = "Landscape resistance"
    )
  }

  sub_arg <- if (is.character(subtitle) && length(subtitle) == 1L && nzchar(subtitle)) subtitle else NULL

  mp <- biodiv_map_continuous(
    raster        = r_plot,
    title         = title,
    relief        = relief,
    palette       = pal_use,
    limits        = lims_use,
    overlay_alpha = overlay_alpha,
    legend_title  = leg_ttl,
    subtitle      = sub_arg,
    boundary      = boundary,
    overlay_polys = overlay_polys,
    rivers        = rivers,
    waterlines    = waterlines,
    waterline_km  = waterline_km,
    place_labels  = place_labels,
    locator_inset = locator_inset,
    locator_loc   = locator_loc,
    scalebar      = scalebar,
    north_arrow   = north_arrow,
    graticule     = graticule,
    furniture_loc = furniture_loc,
    font_family   = font_family,
    n_threads     = n_threads,
    barwidth_mm   = barwidth_mm,
    barheight_mm  = barheight_mm
  )

  if (!is.null(lcp_xy)) {
    .data <- ggplot2::.data
    lcp_df <- data.frame(x = as.numeric(lcp_xy[, 1L]), y = as.numeric(lcp_xy[, 2L]))
    mp$plot <- mp$plot + ggplot2::geom_path(
      data = lcp_df,
      ggplot2::aes(x = .data[["x"]], y = .data[["y"]]),
      colour = lcp_colour, linewidth = lcp_linewidth, lineend = "round",
      inherit.aes = FALSE
    )
  }

  mp$family        <- "connectivity"
  mp$layer         <- resolved_layer
  mp$stretch       <- stretch_used
  mp$palette_used  <- pal_use
  mp$limits_used   <- mp$composite$limits
  mp$source_raster <- r_sel

  nt_resolved <- .frel_resolve_threads(n_threads)
  attr(mp, "esmverse_meta") <- list(
    schema        = "esmverse_meta_v1",
    package       = "fastrelief",
    pkg_version   = as.character(utils::packageVersion("fastrelief")),
    function_name = "biodiv_map_connectivity",
    r_version     = as.character(getRversion()),
    platform      = R.version$platform,
    n_threads     = nt_resolved,
    family        = "connectivity",
    relief_style  = if (!is.null(relief)) relief$relief_style else NA_character_,
    palette_name  = if (is.null(palette)) {
      switch(resolved_layer, norm_current = "spectral_diverging", "batlow")
    } else if (is.character(palette) && length(palette) == 1L) palette else "custom",
    source_class  = if (inherits(x, "biodiv_connectivity")) "biodiv_connectivity" else class(x)[1L],
    layer         = resolved_layer,
    stretch       = stretch_used,
    timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  mp
}
