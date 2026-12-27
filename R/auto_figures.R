#' Region-Agnostic One-Call Figure & Summary Bundle Export
#'
#' Automatically exports high-DPI PNG maps (`out_dir/maps/`), diagnostic charts
#' (`out_dir/plots/`), and structured summary tables (`out_dir/tables/`, CSVs
#' plus optional multi-sheet Excel workbook) from any supplied combination of
#' `fastbiodiv` (`alpha`, `beta`, `canape`, `ses`, `bioregions`, `zeta`, `rsr`)
#' and `fastcons` (`priority`, `vocc`, `connectivity`, `refugia`) outputs.
#' Existing files with matching names inside `out_dir` are overwritten.
#'
#' @param out_dir Output directory path (created recursively if needed).
#' @param alpha Optional `"biodiv_alpha"` object (computed with `as_raster = TRUE`).
#' @param beta Optional `"biodiv_beta"` object (with `$raster`).
#' @param canape Optional `"biodiv_canape"` object (with `$raster`).
#' @param ses Optional `"biodiv_ses"` object (with `$raster`).
#' @param bioregions Optional `"biodiv_bioregions"` object (with `$raster`).
#' @param priority Optional `"biodiv_priority"` object (with `$raster`).
#' @param vocc Optional `"biodiv_vocc"` object (with `$raster`).
#' @param connectivity Optional `"biodiv_connectivity"` object (with `$dpc_raster`
#'   and optional `$corridor`).
#' @param refugia Optional `"biodiv_refugia"` object (with `SpatRaster` `$index`).
#' @param zeta Optional `"biodiv_zeta"` object.
#' @param rsr Optional `"biodiv_rsr"` object.
#' @param relief Optional shared `"biodiv_relief"` object.
#' @param boundary,overlay_polys,rivers,place_labels,locator_inset Optional
#'   shared cartographic overlays passed to every exported map.
#' @param waterlines Logical; draw offshore coastal waterlines (default `TRUE`).
#' @param graticule Logical; draw degree/coordinate frame ticks (default `FALSE`).
#' @param write_xlsx Logical; write combined multi-sheet Excel summary workbook
#'   when `openxlsx` is installed (default `TRUE`).
#' @param xlsx_filename File name inside `out_dir/tables/` for the optional
#'   combined Excel workbook (default `"esmverse_summary_tables.xlsx"`).
#' @param dpi Raster resolution in DPI for PNG map exports (default `600L`).
#'   Uses `ragg::agg_png()` when `ragg` is installed, falling back to `ggplot2`'s
#'   default PNG device otherwise.
#' @param n_threads Integer OpenMP threads for relief compositing (default `1L`).
#' @param title,subtitle Optional labels applied to each exported figure.
#'
#' @return Invisibly returns a list with `$out_dir`, `$maps`, `$plots`, and
#'   `$tables`.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#'
#' Pedersen, T. L. & Shemanarev, M. (2026). *ragg: Graphic Devices Based on
#' AGG*. R package version 1.6.0. <https://doi.org/10.32614/CRAN.package.ragg>.
#'
#' Schauberger, P. & Walker, A. (2026). *openxlsx: Read, Write and Edit xlsx
#' Files*. R package version 4.2.9.
#' <https://doi.org/10.32614/CRAN.package.openxlsx>.
#' @export
biodiv_auto_figures <- function(out_dir,
                                alpha = NULL,
                                beta = NULL,
                                canape = NULL,
                                ses = NULL,
                                bioregions = NULL,
                                priority = NULL,
                                vocc = NULL,
                                connectivity = NULL,
                                refugia = NULL,
                                zeta = NULL,
                                rsr = NULL,
                                relief = NULL,
                                boundary = NULL,
                                overlay_polys = NULL,
                                rivers = NULL,
                                place_labels = NULL,
                                locator_inset = NULL,
                                waterlines = TRUE,
                                graticule = FALSE,
                                write_xlsx = TRUE,
                                dpi = 600L,
                                n_threads = 1L,
                                title = "",
                                subtitle = "",
                                xlsx_filename = "esmverse_summary_tables.xlsx") {
  if (!is.character(out_dir) || length(out_dir) != 1L || !nzchar(out_dir)) {
    stop("`out_dir` must be a non-empty directory path.", call. = FALSE)
  }
  map_dir   <- file.path(out_dir, "maps")
  plot_dir  <- file.path(out_dir, "plots")
  table_dir <- file.path(out_dir, "tables")
  dir.create(map_dir,   recursive = TRUE, showWarnings = FALSE)
  dir.create(plot_dir,  recursive = TRUE, showWarnings = FALSE)
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  written_maps   <- character(0)
  written_plots  <- character(0)
  written_tables <- character(0)
  xlsx_sheets    <- list()

  save_gg <- function(p, dir_p, nm, width = 6.5, height = 5.5, is_map = TRUE) {
    p <- p + ggplot2::labs(title = .fr_opt_label(title), subtitle = .fr_opt_label(subtitle))
    fp <- file.path(dir_p, paste0(nm, ".png"))
    if (requireNamespace("ragg", quietly = TRUE)) {
      ggplot2::ggsave(fp, plot = p, device = ragg::agg_png, width = width, height = height,
                      units = "in", dpi = as.integer(dpi), bg = "white")
    } else {
      ggplot2::ggsave(fp, plot = p, width = width, height = height,
                      units = "in", dpi = as.integer(dpi), bg = "white")
    }
    if (is_map) written_maps[nm] <<- fp else written_plots[nm] <<- fp
  }

  save_tbl <- function(df, nm) {
    if (!is.data.frame(df) || nrow(df) == 0L) return(invisible(NULL))
    fp <- file.path(table_dir, paste0(nm, ".csv"))
    utils::write.csv(df, fp, row.names = FALSE)
    written_tables[nm] <<- fp
    xlsx_sheets[[substr(nm, 1L, 31L)]] <<- df
  }

  # Pre-align shared sf vector overlays once when relief CRS is shared across all panels
  if (!is.null(relief) && inherits(relief, "biodiv_relief") && nzchar(relief$crs)) {
    boundary      <- .fb_align_sf(boundary, relief$crs)
    overlay_polys <- .fb_align_sf(overlay_polys, relief$crs)
    rivers        <- .fb_align_sf(rivers, relief$crs)
    if (!is.null(locator_inset) && !inherits(locator_inset, "grob")) {
      locator_inset <- biodiv_locator_inset(
        context_poly = locator_inset,
        focal_ext    = relief$ext,
        focal_crs    = relief$crs
      )
    }
  }

  mk_cont <- function(r, ttl, pal = "batlow") {
    biodiv_map_continuous(
      raster = r, legend_title = ttl, relief = relief, palette = pal,
      boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
      waterlines = waterlines, place_labels = place_labels,
      locator_inset = locator_inset, graticule = graticule, n_threads = n_threads
    )
  }

  if (!is.null(alpha) && inherits(alpha, "biodiv_alpha")) {
    alpha_sum <- if (!is.null(alpha[["summary"]]) && is.data.frame(alpha[["summary"]])) {
      alpha[["summary"]]
    } else if (!is.null(alpha[["metrics"]]) && is.data.frame(alpha[["metrics"]]) && ncol(alpha[["metrics"]]) > 0L) {
      df_a <- alpha[["metrics"]]
      data.frame(
        metric  = names(df_a),
        median  = vapply(df_a, function(z) if (any(is.finite(z))) stats::median(z, na.rm = TRUE) else NA_real_, numeric(1)),
        iqr     = vapply(df_a, function(z) if (any(is.finite(z))) stats::IQR(z, na.rm = TRUE) else NA_real_, numeric(1)),
        mean    = vapply(df_a, function(z) if (any(is.finite(z))) mean(z, na.rm = TRUE) else NA_real_, numeric(1)),
        max     = vapply(df_a, function(z) if (any(is.finite(z))) max(z, na.rm = TRUE) else NA_real_, numeric(1)),
        n_valid = vapply(df_a, function(z) sum(is.finite(z)), integer(1)),
        stringsAsFactors = FALSE, row.names = NULL
      )
    } else {
      NULL
    }
    if (!is.null(alpha_sum)) save_tbl(alpha_sum, "alpha_summary")
    if (!is.null(alpha[["raster"]])) {
      r_al <- alpha[["raster"]]
      for (lyr in intersect(c("SR", "CWE", "PD", "PE"), names(r_al))) {
        mp <- mk_cont(r_al[[lyr]], ttl = lyr)
        save_gg(mp$plot, map_dir, paste0("map_alpha_", lyr))
      }
      if (all(c("SR", "PE") %in% names(r_al))) {
        mb <- biodiv_map_bivariate(
          r_al[["SR"]], r_al[["PE"]], xlab = "SR", ylab = "PE",
          relief = relief,
          boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
          waterlines = waterlines, place_labels = place_labels,
          locator_inset = locator_inset, graticule = graticule, n_threads = n_threads
        )
        save_gg(mb$plot, map_dir, "map_bivariate_SR_PE")
      }
    }
  }

  if (!is.null(beta) && inherits(beta, "biodiv_beta")) {
    if (!is.null(beta[["summary"]])) save_tbl(beta[["summary"]], "beta_summary")
    if (!is.null(beta[["raster"]])) {
      r_bt <- beta[["raster"]]
      lyr <- names(r_bt)[1L]
      mp <- mk_cont(r_bt[[lyr]], ttl = lyr)
      save_gg(mp$plot, map_dir, paste0("map_beta_", lyr))
    }
  }

  if (!is.null(canape) && inherits(canape, "biodiv_canape")) {
    save_tbl(canape[["summary"]], "canape_summary")
    if (!is.null(canape[["raster"]])) {
      mp <- biodiv_map_canape(
        canape, relief = relief,
        boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
        waterlines = waterlines, place_labels = place_labels,
        locator_inset = locator_inset, graticule = graticule, n_threads = n_threads
      )
      save_gg(mp$plot, map_dir, "map_canape")
    }
  }

  if (!is.null(ses) && inherits(ses, "biodiv_ses") && !is.null(ses[["raster"]])) {
    r_ses <- ses[["raster"]]
    ses_lyrs <- grep("^SES_", names(r_ses), value = TRUE)
    for (lyr in ses_lyrs) {
      mp <- mk_cont(r_ses[[lyr]], ttl = lyr, pal = "spectral_diverging")
      save_gg(mp$plot, map_dir, paste0("map_", lyr))
    }
  }

  if (!is.null(bioregions) && inherits(bioregions, "biodiv_bioregions")) {
    save_tbl(bioregions[["bioregion_summary"]], "bioregion_summary")
    save_tbl(bioregions[["k_diagnostics"]], "bioregion_k_diagnostics")
    if (!is.null(bioregions[["indval"]])) save_tbl(bioregions[["indval"]], "bioregion_indval")
    if (!is.null(bioregions[["raster"]])) {
      mp <- biodiv_map_bioregions(
        bioregions, relief = relief,
        boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
        waterlines = waterlines, place_labels = place_labels,
        locator_inset = locator_inset, graticule = graticule, n_threads = n_threads
      )
      save_gg(mp$plot, map_dir, "map_bioregions")
    }
  }

  if (!is.null(priority) && inherits(priority, "biodiv_priority")) {
    if (!is.null(priority[["curves"]])) save_tbl(priority[["curves"]], "priority_30x30_curve")
    if (!is.null(priority[["raster"]])) {
      mp <- mk_cont(priority[["raster"]][[1L]], ttl = "Conservation Priority Rank")
      save_gg(mp$plot, map_dir, "map_priority_rank")
    }
  }

  if (!is.null(vocc) && inherits(vocc, "biodiv_vocc")) {
    save_tbl(vocc[["summary"]], "vocc_summary")
    if (!is.null(vocc[["raster"]]) && "velocity_km_yr" %in% names(vocc[["raster"]])) {
      mp <- mk_cont(vocc[["raster"]][["velocity_km_yr"]], ttl = "Climate Velocity (km/yr)")
      save_gg(mp$plot, map_dir, "map_climate_velocity")
    }
  }

  if (!is.null(connectivity) && inherits(connectivity, "biodiv_connectivity")) {
    if (!is.null(connectivity[["patches"]]) && nrow(connectivity[["patches"]]) > 0L) {
      save_tbl(connectivity[["patches"]], "connectivity_patches_dPC")
    }
    if (!is.null(connectivity[["dpc_raster"]])) {
      mp <- mk_cont(connectivity[["dpc_raster"]], ttl = "Patch Importance (dPC %)")
      save_gg(mp$plot, map_dir, "map_connectivity_dPC")
    }
    if (!is.null(connectivity[["corridor"]]) && !is.null(connectivity[["corridor"]][["raster"]]) &&
        "corridor" %in% names(connectivity[["corridor"]][["raster"]])) {
      mp <- mk_cont(connectivity[["corridor"]][["raster"]][["corridor"]], ttl = "Least-Cost Corridor",
                    pal = rev(biodiv_palette("batlow", 256L)))
      save_gg(mp$plot, map_dir, "map_corridor")
    }
    if (!is.null(connectivity[["current"]]) && inherits(connectivity[["current"]], "SpatRaster")) {
      if ("current" %in% names(connectivity[["current"]]) || terra::nlyr(connectivity[["current"]]) >= 1L) {
        mp <- biodiv_map_connectivity(
          connectivity, layer = "current", relief = relief,
          boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
          waterlines = waterlines, place_labels = place_labels,
          locator_inset = locator_inset, graticule = graticule, n_threads = n_threads
        )
        save_gg(mp$plot, map_dir, "map_connectivity_current")
      }
      if ("norm_current" %in% names(connectivity[["current"]])) {
        mp <- biodiv_map_connectivity(
          connectivity, layer = "norm_current", relief = relief,
          boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
          waterlines = waterlines, place_labels = place_labels,
          locator_inset = locator_inset, graticule = graticule, n_threads = n_threads
        )
        save_gg(mp$plot, map_dir, "map_connectivity_norm_current")
      }
    }
  }

  if (!is.null(refugia) && inherits(refugia, "biodiv_refugia") && inherits(refugia[["index"]], "SpatRaster")) {
    mp <- mk_cont(refugia[["index"]], ttl = "Composite Refugia Index")
    save_gg(mp$plot, map_dir, "map_refugia_index")
  }

  if (!is.null(zeta) && inherits(zeta, "biodiv_zeta")) {
    save_tbl(zeta[["decay"]], "zeta_decay")
    if (!is.null(zeta[["fits"]])) save_tbl(zeta[["fits"]], "zeta_model_fits")
    .data <- ggplot2::.data
    pz <- ggplot2::ggplot(zeta[["decay"]], ggplot2::aes(x = .data[["order"]], y = .data[["zeta_val"]])) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = pmax(0, .data[["zeta_val"]] - .data[["zeta_sd"]]),
                                        ymax = .data[["zeta_val"]] + .data[["zeta_sd"]]),
                           fill = "#90CDF4", alpha = 0.45) +
      ggplot2::geom_line(colour = "#2B6CB0", linewidth = 0.9) +
      ggplot2::geom_point(colour = "#1A365D", size = 2.0) +
      ggplot2::labs(x = "Zeta Order (k sites)", y = "Shared Species (Zeta_k)") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
        panel.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA)
      )
    save_gg(pz, plot_dir, "plot_zeta_decay", width = 6.5, height = 4.5, is_map = FALSE)
  }

  if (!is.null(rsr) && inherits(rsr, "biodiv_rsr")) {
    if (!is.null(rsr[["bioregion_summary"]])) save_tbl(rsr[["bioregion_summary"]], "rsr_bioregion_summary")
  }

  if (isTRUE(write_xlsx) && length(xlsx_sheets) > 0L && requireNamespace("openxlsx", quietly = TRUE)) {
    xf <- file.path(table_dir, basename(as.character(xlsx_filename)[1L]))
    wb <- openxlsx::createWorkbook()
    for (sn in names(xlsx_sheets)) {
      openxlsx::addWorksheet(wb, sn)
      openxlsx::writeData(wb, sn, xlsx_sheets[[sn]])
    }
    openxlsx::saveWorkbook(wb, xf, overwrite = TRUE)
    written_tables["xlsx_workbook"] <- xf
  }

  invisible(list(out_dir = out_dir, maps = written_maps, plots = written_plots, tables = written_tables))
}
