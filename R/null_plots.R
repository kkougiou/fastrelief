# White background for null-model diagnostics
.fr_null_theme <- function(base_size = 10, font_family = "sans") {
  ggplot2::theme_minimal(base_size = base_size, base_family = font_family) +
    ggplot2::theme(
      plot.background    = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      panel.background   = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      strip.background   = ggplot2::element_rect(fill = "#F5F7FA", colour = "#D9E1E8", linewidth = 0.35),
      strip.text         = ggplot2::element_text(face = "bold", colour = "#1F2933", size = base_size * 0.92),
      axis.line          = ggplot2::element_line(colour = "#222222", linewidth = 0.45),
      axis.text          = ggplot2::element_text(colour = "#222222"),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "#EAECEF", linewidth = 0.35),
      panel.grid.major.x = ggplot2::element_blank(),
      legend.position    = "bottom",
      legend.title       = ggplot2::element_blank()
    )
}

# Internal helper: attach bounded esmverse_meta_v1 for biodiv_plot_null (NO relief-shading tags!)
.fr_attach_null_plot_meta <- function(p, src_classes, src_meta = NULL, src_obj = NULL) {
  cls_v <- as.character(src_classes)
  m_meta <- if (is.list(src_obj) && is.list(src_obj$metadata)) src_obj$metadata else NULL
  src_method <- if (is.list(src_meta) && !is.null(src_meta$method)) {
    as.character(src_meta$method)[1L]
  } else if (!is.null(m_meta$method)) {
    as.character(m_meta$method)[1L]
  } else if (is.list(src_obj) && !is.null(src_obj$method)) {
    as.character(src_obj$method)[1L]
  } else {
    NA_character_
  }
  src_null <- if (is.list(src_meta) && !is.null(src_meta$null_method)) {
    as.character(src_meta$null_method)[1L]
  } else if (!is.null(m_meta$null_model)) {
    as.character(m_meta$null_model)[1L]
  } else if (is.list(src_obj) && !is.null(src_obj$null_model)) {
    as.character(src_obj$null_model)[1L]
  } else {
    NA_character_
  }
  src_pairwise <- if (is.list(src_meta) && !is.null(src_meta$pairwise)) {
    isTRUE(src_meta$pairwise)
  } else if (!is.null(m_meta$pairwise)) {
    isTRUE(m_meta$pairwise)
  } else if (is.list(src_obj) && !is.null(src_obj$pairwise)) {
    TRUE
  } else {
    NA
  }
  src_sampler <- if (is.list(src_meta) && !is.null(src_meta$sampler)) {
    as.character(src_meta$sampler)[1L]
  } else if (!is.null(m_meta$sampler)) {
    as.character(m_meta$sampler)[1L]
  } else {
    NA_character_
  }
  attr(p, "esmverse_meta") <- list(
    schema             = "esmverse_meta_v1",
    package            = "fastrelief",
    version            = as.character(utils::packageVersion("fastrelief")),
    function_name      = "biodiv_plot_null",
    source_class       = cls_v[1L],
    source_classes     = cls_v,
    source_function    = if (is.list(src_meta) && !is.null(src_meta$function_name)) as.character(src_meta$function_name)[1L] else NA_character_,
    source_method      = src_method,
    source_null_method = src_null,
    source_pairwise    = src_pairwise,
    source_sampler     = src_sampler,
    engine_used        = "ggplot2_null_diagnostic"
  )
  p
}

.fr_opt_label <- function(s) {
  if (!is.null(s) && length(s) >= 1L && !is.na(s[1L]) && nzchar(as.character(s[1L]))) as.character(s[1L]) else NULL
}

# Internal helper: build standardized multi-metric null-distribution diagnostic ggplot
# Strictly handles draws-not-retained, B_valid = 0, B_valid = 1, 2 <= B_valid < 10 (raw strip),
# invariant_by_design / constant_in_null point-mass, and full distributions (B_valid >= 10)
.fr_plot_draws_panel <- function(draw_list, obs_vec, status_vec, tail_vec,
                                 palette, title, subtitle, base_size, font_family,
                                 xlab = "Statistic value", ylab = "Null density",
                                 pval_vec = NULL, has_draws_vec = NULL, null_mean_vec = NULL) {
  mets <- names(obs_vec)
  col_null <- if (!is.null(palette) && length(palette) >= 1L) palette[1L] else "#5B7C99"
  col_obs  <- if (!is.null(palette) && length(palette) >= 2L) palette[2L] else "#C0392B"
  col_band <- if (!is.null(palette) && length(palette) >= 3L) palette[3L] else "#DCE6F0"

  dens_rows  <- list()
  small_rows <- list()
  pts_rows   <- list()
  obs_rows   <- list()
  band_rows  <- list()
  note_rows  <- list()

  for (m in mets) {
    ov <- as.numeric(obs_vec[[m]])
    has_dr <- if (!is.null(has_draws_vec) && m %in% names(has_draws_vec)) isTRUE(has_draws_vec[[m]]) else TRUE
    dv <- if (has_dr && m %in% names(draw_list)) as.numeric(draw_list[[m]]) else numeric(0)
    dv <- dv[is.finite(dv)]
    st <- if (!is.null(status_vec) && m %in% names(status_vec)) as.character(status_vec[[m]]) else "ok"
    tl <- if (!is.null(tail_vec) && m %in% names(tail_vec)) as.character(tail_vec[[m]]) else "two.sided"
    pv <- if (!is.null(pval_vec) && m %in% names(pval_vec)) as.numeric(pval_vec[[m]]) else NA_real_
    nm_val <- if (!is.null(null_mean_vec) && m %in% names(null_mean_vec)) as.numeric(null_mean_vec[[m]]) else NA_real_
    bv <- length(dv)
    sdv <- if (bv > 1L) stats::sd(dv) else 0.0
    tol <- 1e-12 * max(1.0, abs(if (is.finite(ov)) ov else 0.0), if (bv > 0L) max(abs(dv)) else 0.0)
    is_point_mass <- (st %in% c("invariant_by_design", "constant_in_null")) ||
      (bv >= 1L && (bv == 1L || sdv <= tol || length(unique(dv)) <= 1L))

    obs_rows[[m]] <- data.frame(
      metric = m, observed = ov, b_valid = bv, status = st,
      stringsAsFactors = FALSE
    )

    p_tag <- if (is.finite(pv)) sprintf(" | p (%s) = %.3g", tl, pv) else ""

    if (!has_dr) {
      # Distinguish unretained draws from an empty set of valid draws.
      # Draw a point mass only for a known finite null mean.
      if (st %in% c("invariant_by_design", "constant_in_null")) {
        if (is.finite(nm_val)) {
          pts_rows[[m]] <- data.frame(metric = m, value = nm_val, stringsAsFactors = FALSE)
          lbl <- if (identical(st, "invariant_by_design")) {
            "Invariant by design (draws not retained)"
          } else {
            "Constant null (draws not retained)"
          }
          note_rows[[m]] <- data.frame(metric = m, x = nm_val, y = 0.65, label = lbl, stringsAsFactors = FALSE)
        } else {
          x_lbl <- if (is.finite(ov)) ov else 0.0
          lbl <- if (identical(st, "invariant_by_design")) {
            "Invariant by design (null location unknown; draws not retained)"
          } else {
            "Constant null (null location unknown; draws not retained)"
          }
          note_rows[[m]] <- data.frame(metric = m, x = x_lbl, y = 0.5, label = lbl, stringsAsFactors = FALSE)
        }
      } else {
        x_lbl <- if (is.finite(nm_val)) nm_val else if (is.finite(ov)) ov else 0.0
        note_rows[[m]] <- data.frame(
          metric = m, x = x_lbl, y = 0.5,
          label = paste0("Draws not retained", p_tag),
          stringsAsFactors = FALSE
        )
      }
    } else if (bv == 0L) {
      x_pos <- if (is.finite(ov)) ov else 0.0
      note_rows[[m]] <- data.frame(
        metric = m, x = x_pos, y = 0.5,
        label = "No valid null draws (B_valid = 0)",
        stringsAsFactors = FALSE
      )
    } else if (is_point_mass) {
      nv0 <- dv[1L]
      pts_rows[[m]] <- data.frame(metric = m, value = nv0, stringsAsFactors = FALSE)
      lbl <- if (identical(st, "invariant_by_design")) {
        sprintf("Invariant by design (B = %d)", bv)
      } else if (bv == 1L) {
        "Single null draw (B_valid = 1)"
      } else if (sdv == 0.0 || length(unique(dv)) <= 1L) {
        sprintf("Point-mass null (SD = 0, B = %d)", bv)
      } else {
        sprintf("Near-constant null (SD <= tol, B = %d)", bv)
      }
      note_rows[[m]] <- data.frame(
        metric = m, x = nv0, y = 0.65, label = lbl,
        stringsAsFactors = FALSE
      )
    } else if (bv < 10L) {
      # Show individual draws when fewer than ten are valid.
      small_rows[[m]] <- data.frame(metric = m, value = dv, stringsAsFactors = FALSE)
      note_rows[[m]] <- data.frame(
        metric = m, x = mean(dv), y = 0.65,
        label = sprintf("Small null sample (B = %d < 10; raw draws)%s", bv, p_tag),
        stringsAsFactors = FALSE
      )
    } else {
      dens_rows[[m]] <- data.frame(metric = m, value = dv, stringsAsFactors = FALSE)
      # Label the tail used for the null reference region.
      if (identical(tl, "greater")) {
        qs <- c(min(dv), stats::quantile(dv, 0.95, names = FALSE))
        ilbl <- "95% one-sided null reference region (upper)"
      } else if (identical(tl, "less")) {
        qs <- c(stats::quantile(dv, 0.05, names = FALSE), max(dv))
        ilbl <- "95% one-sided null reference region (lower)"
      } else {
        qs <- stats::quantile(dv, c(0.025, 0.975), names = FALSE)
        ilbl <- "95% two-sided null reference interval"
      }
      band_rows[[m]] <- data.frame(
        metric = m, xmin = qs[1L], xmax = qs[2L],
        interval_label = ilbl,
        stringsAsFactors = FALSE
      )
      if (is.finite(pv)) {
        note_rows[[m]] <- data.frame(
          metric = m, x = stats::median(dv), y = Inf,
          label = sprintf("p (%s) = %.3g", tl, pv),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  df_dens  <- if (length(dens_rows))  do.call(rbind, dens_rows)  else data.frame(metric = character(0), value = numeric(0))
  df_small <- if (length(small_rows)) do.call(rbind, small_rows) else data.frame(metric = character(0), value = numeric(0))
  df_pts   <- if (length(pts_rows))   do.call(rbind, pts_rows)   else data.frame(metric = character(0), value = numeric(0))
  df_obs   <- do.call(rbind, obs_rows)
  df_band  <- if (length(band_rows))  do.call(rbind, band_rows)  else data.frame(metric = character(0), xmin = numeric(0), xmax = numeric(0), interval_label = character(0))
  df_note  <- if (length(note_rows))  do.call(rbind, note_rows)  else data.frame(metric = character(0), x = numeric(0), y = numeric(0), label = character(0))

  # Lock factor order cleanly across all layers
  df_obs$metric <- factor(df_obs$metric, levels = mets)
  if (nrow(df_dens))  df_dens$metric  <- factor(df_dens$metric,  levels = mets)
  if (nrow(df_small)) df_small$metric <- factor(df_small$metric, levels = mets)
  if (nrow(df_pts))   df_pts$metric   <- factor(df_pts$metric,   levels = mets)
  if (nrow(df_band))  df_band$metric  <- factor(df_band$metric,  levels = mets)
  if (nrow(df_note))  df_note$metric  <- factor(df_note$metric,  levels = mets)

  .data <- ggplot2::.data
  density <- NULL
  p <- ggplot2::ggplot()

  if (nrow(df_band) > 0L) {
    u_lbls <- unique(df_band$interval_label)
    fill_vals <- stats::setNames(rep(col_band, length(u_lbls)), u_lbls)
    p <- p + ggplot2::geom_rect(
      data = df_band,
      ggplot2::aes(xmin = .data[["xmin"]], xmax = .data[["xmax"]], ymin = 0, ymax = Inf,
                   fill = .data[["interval_label"]]),
      inherit.aes = FALSE, alpha = 0.45
    ) +
      ggplot2::scale_fill_manual(values = fill_vals)
  }

  if (nrow(df_dens) > 0L) {
    # Trim the density to the observed range of null draws.
    p <- p +
      ggplot2::geom_histogram(
        data = df_dens,
        ggplot2::aes(x = .data[["value"]], y = ggplot2::after_stat(density)),
        bins = 20L, fill = col_null, colour = "#FFFFFF", alpha = 0.55, linewidth = 0.25
      ) +
      ggplot2::geom_density(
        data = df_dens,
        ggplot2::aes(x = .data[["value"]]),
        colour = col_null, linewidth = 0.75, trim = TRUE
      )
  }

  if (nrow(df_small) > 0L) {
    p <- p +
      ggplot2::geom_rug(
        data = df_small,
        ggplot2::aes(x = .data[["value"]]),
        colour = col_null, linewidth = 0.65, alpha = 0.85
      ) +
      ggplot2::geom_point(
        data = df_small,
        ggplot2::aes(x = .data[["value"]], y = 0.25),
        shape = 21, size = 2.6, fill = col_null, colour = "#FFFFFF", alpha = 0.85
      )
  }

  if (nrow(df_pts) > 0L) {
    p <- p +
      ggplot2::geom_segment(
        data = df_pts,
        ggplot2::aes(x = .data[["value"]], xend = .data[["value"]], y = 0, yend = 0.45),
        colour = col_null, linewidth = 1.1, linetype = "solid"
      ) +
      ggplot2::geom_point(
        data = df_pts,
        ggplot2::aes(x = .data[["value"]], y = 0.45),
        shape = 21, size = 3.0, fill = "#FFFFFF", colour = col_null, stroke = 1.0
      )
  }

  df_obs_fin <- df_obs[is.finite(df_obs$observed), , drop = FALSE]
  if (nrow(df_obs_fin) > 0L) {
    p <- p + ggplot2::geom_vline(
      data = df_obs_fin,
      ggplot2::aes(xintercept = .data[["observed"]]),
      colour = col_obs, linewidth = 0.9, linetype = "solid"
    )
  }

  if (nrow(df_note) > 0L) {
    df_note_top <- df_note[is.infinite(df_note$y), , drop = FALSE]
    df_note_mid <- df_note[is.finite(df_note$y), , drop = FALSE]
    if (nrow(df_note_mid) > 0L) {
      p <- p + ggplot2::geom_text(
        data = df_note_mid,
        ggplot2::aes(x = .data[["x"]], y = .data[["y"]], label = .data[["label"]]),
        colour = "#334E68", size = base_size * 0.28, fontface = "italic"
      )
    }
    if (nrow(df_note_top) > 0L) {
      p <- p + ggplot2::geom_text(
        data = df_note_top,
        ggplot2::aes(x = .data[["x"]], y = .data[["y"]], label = .data[["label"]]),
        vjust = 1.35, colour = "#334E68", size = base_size * 0.28, fontface = "italic"
      )
    }
  }

  if (length(mets) > 1L) {
    p <- p + ggplot2::facet_wrap(~metric, scales = "free")
  }

  p +
    ggplot2::labs(
      x = xlab, y = ylab,
      title = .fr_opt_label(title),
      subtitle = .fr_opt_label(subtitle)
    ) +
    .fr_null_theme(base_size = base_size, font_family = font_family)
}

#' Publication-Grade Null-Model Diagnostic Plotter (`biodiv_plot_null`)
#'
#' Produces clean white-canvas, Caption-Carried Metadata diagnostic charts for
#' ESM-verse null-model objects without requiring producer packages (`fastnulls`,
#' `fastesm`, `fastbiodiv`) to be installed or loaded.
#'
#' Dispatches across `"esm_null_test"`, `"esm_geo_null"`, `"esm_rangebreak"`
#' (and `"esm_rangebreak_test"`), `"esm_ellipsoid_overlap"`,
#' `"null_cooccurrence"`, `"null_pam"`, `"null_community_test"`,
#' `"biodiv_ses"`, and `"biodiv_ses_functional"`.
#'
#' @details
#' Enforces strict statistical honesty:
#' \itemize{
#'   \item Shaded intervals are labelled explicitly as *95% null reference
#'     intervals* (never confidence intervals for observed values).
#'   \item Density curves are drawn only when raw null replicates were retained
#'     with positive variance; `B_valid = 0`, `B_valid = 1`, point-mass draws,
#'     and `"invariant_by_design"` statistics are rendered explicitly without
#'     fabricating smooth densities.
#'   \item For `"esm_geo_null"`, discrimination (`AUC`, `cAUC`,
#'     `cAUC_unclamped`) and Spatial Sorting Bias (`SSB`) are plotted in
#'     separate facets with free scales, preserving negative or `> 1`
#'     calibrated AUC values without truncation.
#'   \item For moment-only cellwise SES objects (`"biodiv_ses"`,
#'     `"biodiv_ses_functional"`), plots cross-cell SES summaries against a
#'     shaded `+/- 1.96` normal approximation band without fabricating per-site
#'     null densities.
#' }
#'
#' @param x A supported ESM-verse null-model result object.
#' @param metric Optional character vector restricting which metric(s) to plot.
#' @param palette Optional character vector of 1--3 hex colours (`c(null_fill,
#'   observed_line, reference_band)`).
#' @param title Optional figure title (default `""`, omitted for
#'   Caption-Carried Metadata).
#' @param subtitle Optional figure subtitle (default `""`, omitted by default).
#' @param base_size Base typography size (default `10`).
#' @param font_family Typography family (default `"sans"`).
#' @param ... Optional class-specific plotting overrides. In particular,
#'   `alternative` (`"less"`, `"greater"`, or `"two.sided"`) selects the
#'   displayed null reference tail for `"esm_rangebreak"` /
#'   `"esm_rangebreak_test"` (default `"less"`) and `"esm_ellipsoid_overlap"`
#'   with null draws (default `"two.sided"`).
#'
#' @return A `ggplot` object carrying `esmverse_meta_v1` (without unrelated
#'   relief-shading citations).
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @examples
#' obj <- structure(
#'   list(
#'     summary = data.frame(
#'       metric = "C_score", observed = 1.4, null_mean = 1.0,
#'       status = "ok", p_two_sided = 0.08, stringsAsFactors = FALSE
#'     ),
#'     null_dist = data.frame(C_score = seq(0.7, 1.3, length.out = 15L))
#'   ),
#'   class = "null_cooccurrence"
#' )
#' p <- biodiv_plot_null(obj)
#' inherits(p, "ggplot")
#' @export
biodiv_plot_null <- function(x,
                             metric = NULL,
                             palette = NULL,
                             title = "",
                             subtitle = "",
                             base_size = 10,
                             font_family = "sans",
                             ...) {
  if (is.null(x)) stop("`x` cannot be NULL.", call. = FALSE)
  cls <- class(x)
  src_meta <- attr(x, "esmverse_meta")
  col_null <- if (!is.null(palette) && length(palette) >= 1L) palette[1L] else "#5B7C99"
  col_obs  <- if (!is.null(palette) && length(palette) >= 2L) palette[2L] else "#C0392B"

  # 1. Plot each algorithm supplied by esm_null_test.
  if (inherits(x, "esm_null_test")) {
    algs_list <- if (!is.null(x$by_algorithm) && length(x$by_algorithm) > 0L) {
      x$by_algorithm
    } else {
      list(single = x)
    }
    multi_alg <- length(algs_list) > 1L
    obs_v <- numeric(0); st_v <- character(0); tl_v <- character(0)
    pv_v <- numeric(0); hd_v <- logical(0); nm_v <- numeric(0); dr_l <- list()
    for (anm in names(algs_list)) {
      obj <- algs_list[[anm]]
      sm <- obj$summary
      nd <- obj$null_dist
      mets <- as.character(sm$metric)
      if (!is.null(metric)) mets <- intersect(mets, metric)
      for (m in mets) {
        idx <- match(m, sm$metric)
        lbl <- if (multi_alg) paste0(anm, ": ", m) else m
        obs_v[[lbl]] <- as.numeric(sm$observed[idx])
        st_raw <- if ("status" %in% names(sm) && !is.na(sm$status[idx]) && nzchar(as.character(sm$status[idx]))) {
          as.character(sm$status[idx])
        } else {
          "ok"
        }
        st_v[[lbl]] <- st_raw
        pdir <- if ("p_direction" %in% names(sm) && !is.na(sm$p_direction[idx])) {
          as.character(sm$p_direction[idx])
        } else if (m == "OR10") {
          "lower"
        } else {
          "upper"
        }
        tl_v[[lbl]] <- switch(
          pdir,
          lower     = "less",
          less      = "less",
          upper     = "greater",
          greater   = "greater",
          two.sided = "two.sided",
          stop(sprintf(
            "Unsupported `p_direction` value '%s' in `esm_null_test` summary; expected 'lower', 'upper', 'less', 'greater', or 'two.sided'.",
            pdir
          ), call. = FALSE)
        )
        pv_v[[lbl]]  <- if ("p_value" %in% names(sm)) as.numeric(sm$p_value[idx]) else NA_real_
        nm_v[[lbl]]  <- if ("null_mean" %in% names(sm)) as.numeric(sm$null_mean[idx]) else NA_real_
        has_d <- is.data.frame(nd) && m %in% names(nd)
        hd_v[[lbl]]  <- has_d
        dr_l[[lbl]]  <- if (has_d) as.numeric(nd[[m]]) else numeric(0)
      }
    }
    if (!length(obs_v)) stop("Requested `metric` not found in `esm_null_test` object.", call. = FALSE)
    p <- .fr_plot_draws_panel(dr_l, obs_v, st_v, tl_v, palette, title, subtitle, base_size, font_family,
                              xlab = "Model evaluation metric", ylab = "Null density",
                              pval_vec = pv_v, has_draws_vec = hd_v, null_mean_vec = nm_v)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  # 2. esm_geo_null: separate AUC/cAUC vs SSB facets, NEVER truncating negative or >1 cAUC!
  if (inherits(x, "esm_geo_null")) {
    sm <- x$summary
    if (!is.data.frame(sm) || nrow(sm) == 0L) stop("`esm_geo_null` object has empty `$summary`.", call. = FALSE)
    disc_cols <- intersect(c("AUC_model", "AUC_geo", "cAUC", "cAUC_unclamped"), names(sm))
    if (!is.null(metric)) {
      disc_cols <- intersect(disc_cols, metric)
      show_ssb <- "SSB" %in% metric
    } else {
      show_ssb <- "SSB" %in% names(sm)
    }
    rows <- list()
    for (i in seq_len(nrow(sm))) {
      alg <- as.character(sm$algorithm[i])
      for (dc in disc_cols) {
        rows[[length(rows) + 1L]] <- data.frame(
          panel = "Discrimination (AUC / cAUC)",
          item  = if (nrow(sm) > 1L) paste0(alg, ": ", dc) else dc,
          value = as.numeric(sm[[dc]][i]),
          group = dc,
          stringsAsFactors = FALSE
        )
      }
      if (show_ssb && is.finite(sm$SSB[i])) {
        rows[[length(rows) + 1L]] <- data.frame(
          panel = "Spatial Sorting Bias (SSB)",
          item  = if (nrow(sm) > 1L) paste0(alg, ": SSB") else "SSB",
          value = as.numeric(sm$SSB[i]),
          group = "SSB",
          stringsAsFactors = FALSE
        )
      }
    }
    if (!length(rows)) stop("No plottable metrics found in `esm_geo_null` object.", call. = FALSE)
    df_g <- do.call(rbind, rows)
    df_g <- df_g[is.finite(df_g$value), , drop = FALSE]
    if (nrow(df_g) == 0L) stop("No finite metric values found in `esm_geo_null` object.", call. = FALSE)
    df_g$panel <- factor(df_g$panel, levels = unique(df_g$panel))
    df_g$item  <- factor(df_g$item,  levels = rev(unique(df_g$item)))

    ref_df <- data.frame(
      panel = factor(c("Discrimination (AUC / cAUC)", "Spatial Sorting Bias (SSB)"),
                     levels = levels(df_g$panel)),
      xref  = c(0.5, 1.0)
    )
    ref_df <- ref_df[!is.na(ref_df$panel), , drop = FALSE]

    .data <- ggplot2::.data
    p <- ggplot2::ggplot(df_g, ggplot2::aes(x = .data[["value"]], y = .data[["item"]])) +
      ggplot2::geom_vline(data = ref_df, ggplot2::aes(xintercept = .data[["xref"]]),
                          linetype = "dashed", colour = "#7B8794", linewidth = 0.5) +
      ggplot2::geom_segment(ggplot2::aes(x = ifelse(.data[["panel"]] == "Spatial Sorting Bias (SSB)", 1.0, 0.5),
                                         xend = .data[["value"]],
                                         y = .data[["item"]], yend = .data[["item"]]),
                            colour = col_null, linewidth = 0.85) +
      ggplot2::geom_point(size = 3.0, colour = col_obs, fill = "#FFFFFF", shape = 21, stroke = 1.0) +
      ggplot2::facet_wrap(~panel, scales = "free") +
      ggplot2::labs(
        x = "Metric value", y = NULL,
        title = .fr_opt_label(title),
        subtitle = .fr_opt_label(subtitle)
      ) +
      .fr_null_theme(base_size = base_size, font_family = font_family)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  # 3. esm_rangebreak / esm_rangebreak_test
  if (inherits(x, "esm_rangebreak") || inherits(x, "esm_rangebreak_test")) {
    sm <- x$summary
    nd <- x$null_dist
    stat_choice <- if (!is.null(metric) && "I" %in% toupper(metric)) "I" else "D"
    dots <- list(...)
    tail_choice <- if (!is.null(dots$alternative)) match.arg(dots$alternative, c("less", "greater", "two.sided")) else "less"
    contrasts <- as.character(sm$contrast)
    obs_col <- paste0("obs_", stat_choice)
    p_lo_col <- paste0("p_", stat_choice, "_lower")
    p_hi_col <- paste0("p_", stat_choice, "_upper")
    pv_v <- if (tail_choice == "greater") {
      if (p_hi_col %in% names(sm)) stats::setNames(as.numeric(sm[[p_hi_col]]), contrasts) else NULL
    } else if (tail_choice == "less") {
      if (p_lo_col %in% names(sm)) stats::setNames(as.numeric(sm[[p_lo_col]]), contrasts) else NULL
    } else {
      if (p_lo_col %in% names(sm) && p_hi_col %in% names(sm)) {
        plo <- as.numeric(sm[[p_lo_col]])
        phi <- as.numeric(sm[[p_hi_col]])
        p2  <- ifelse(is.finite(plo) & is.finite(phi), pmin(1.0, 2.0 * pmin(plo, phi)), NA_real_)
        stats::setNames(p2, contrasts)
      } else NULL
    }
    col_map <- c(
      sp1_sp2        = paste0(stat_choice, "_12"),
      sp1_ribbon     = paste0(stat_choice, "_1r"),
      sp2_ribbon     = paste0(stat_choice, "_2r"),
      outside_ribbon = paste0(stat_choice, "_or")
    )
    resolve_rb_col <- function(ct) {
      if (ct %in% names(col_map)) {
        unname(col_map[[ct]])
      } else if (is.data.frame(nd) && ct %in% names(nd)) {
        ct
      } else {
        NULL
      }
    }
    obs_v <- stats::setNames(as.numeric(sm[[obs_col]]), contrasts)
    st_v  <- stats::setNames(rep("ok", length(contrasts)), contrasts)
    tl_v  <- stats::setNames(rep(tail_choice, length(contrasts)), contrasts)
    hd_v  <- stats::setNames(vapply(contrasts, function(ct) {
      cn <- resolve_rb_col(ct)
      !is.null(cn) && is.data.frame(nd) && cn %in% names(nd)
    }, logical(1)), contrasts)
    dr_l  <- stats::setNames(lapply(contrasts, function(ct) {
      cn <- resolve_rb_col(ct)
      if (!is.null(cn) && is.data.frame(nd) && cn %in% names(nd)) as.numeric(nd[[cn]]) else numeric(0)
    }), contrasts)
    p <- .fr_plot_draws_panel(dr_l, obs_v, st_v, tl_v, palette, title, subtitle, base_size, font_family,
                              xlab = sprintf("Niche overlap (%s)", stat_choice), ylab = "Null density",
                              pval_vec = pv_v, has_draws_vec = hd_v)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  # 4. esm_ellipsoid_overlap
  if (inherits(x, "esm_ellipsoid_overlap")) {
    ov <- x$overlap
    if (!is.null(x$null_test) && (!is.null(x$null_test$null_jaccard) || !is.null(x$null_test$null_sorensen))) {
      dots <- list(...)
      tail_choice <- if (!is.null(dots$alternative)) match.arg(dots$alternative, c("two.sided", "less", "greater")) else "two.sided"
      use_s <- !is.null(metric) && identical(tolower(metric[1L]), "sorensen")
      nm <- if (use_s) "Sorensen" else "Jaccard"
      dr_raw <- if (use_s) x$null_test$null_sorensen else x$null_test$null_jaccard
      dr_num <- if (is.null(dr_raw)) numeric(0) else as.numeric(dr_raw)
      dr_fin <- dr_num[is.finite(dr_num)]
      n_val  <- length(dr_fin)
      n_fail <- if (!is.null(x$null_test$n_failed) && length(x$null_test$n_failed) == 1L && is.finite(x$null_test$n_failed)) {
        as.integer(x$null_test$n_failed)
      } else {
        sum(!is.finite(dr_num))
      }
      ov_val <- as.numeric(if (use_s) ov$sorensen else ov$jaccard)
      if (!use_s && !is.null(x$null_test$p_divergence) && !is.null(x$null_test$p_conservatism) &&
          is.finite(x$null_test$p_divergence) && is.finite(x$null_test$p_conservatism)) {
        p_div <- as.numeric(x$null_test$p_divergence)
        p_con <- as.numeric(x$null_test$p_conservatism)
      } else if (n_val > 0L && is.finite(ov_val)) {
        tol_e <- 1e-12 * max(1.0, abs(ov_val), max(abs(dr_fin)))
        p_div <- (sum(dr_fin <= ov_val + tol_e) + 1.0) / (n_val + 1.0)
        p_con <- (sum(dr_fin >= ov_val - tol_e) + 1.0) / (n_val + 1.0)
      } else {
        p_div <- NA_real_
        p_con <- NA_real_
      }
      pv_val <- if (!is.finite(p_div) || !is.finite(p_con) || n_val == 0L) {
        NA_real_
      } else if (tail_choice == "less") {
        p_div
      } else if (tail_choice == "greater") {
        p_con
      } else {
        min(1.0, 2.0 * min(p_div, p_con))
      }
      sub_use <- subtitle
      if ((is.null(sub_use) || !nzchar(as.character(sub_use)[1L])) && n_fail > 0L) {
        sub_use <- sprintf("Valid null draws: %d (failed: %d)", n_val, n_fail)
      }
      p <- .fr_plot_draws_panel(
        stats::setNames(list(dr_fin), nm),
        stats::setNames(ov_val, nm),
        stats::setNames("ok", nm),
        stats::setNames(tail_choice, nm),
        palette, title, sub_use, base_size, font_family,
        xlab = sprintf("Ellipsoid overlap (%s)", nm), ylab = "Background null density",
        pval_vec = stats::setNames(pv_val, nm), has_draws_vec = stats::setNames(!is.null(dr_raw), nm)
      )
      return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
    }
    # No ecological null run -> honest observed overlap summary with QMC integration SE!
    df_ov <- data.frame(
      metric = factor(c("Jaccard", "Sorensen", "Contain 1 in 2", "Contain 2 in 1"),
                      levels = rev(c("Jaccard", "Sorensen", "Contain 1 in 2", "Contain 2 in 1"))),
      value  = c(ov$jaccard, ov$sorensen, ov$contain_1_in_2, ov$contain_2_in_1),
      se     = c(ov$integration_se, NA_real_, ov$contain_se, ov$contain_se),
      stringsAsFactors = FALSE
    )
    df_ov$lo <- pmax(0.0, df_ov$value - 1.96 * ifelse(is.finite(df_ov$se), df_ov$se, 0.0))
    df_ov$hi <- pmin(1.0, df_ov$value + 1.96 * ifelse(is.finite(df_ov$se), df_ov$se, 0.0))
    df_ov_se <- df_ov[is.finite(df_ov$se), , drop = FALSE]
    .data <- ggplot2::.data
    p <- ggplot2::ggplot(df_ov, ggplot2::aes(x = .data[["value"]], y = .data[["metric"]])) +
      ggplot2::geom_segment(data = df_ov_se,
                            ggplot2::aes(x = .data[["lo"]], xend = .data[["hi"]],
                                         y = .data[["metric"]], yend = .data[["metric"]]),
                            colour = col_null, linewidth = 0.85) +
      ggplot2::geom_point(size = 3.0, colour = col_obs) +
      ggplot2::labs(
        x = "Observed ellipsoid overlap (+/- 1.96 QMC SE where finite)", y = NULL,
        title = .fr_opt_label(title),
        subtitle = .fr_opt_label(subtitle)
      ) +
      .fr_null_theme(base_size = base_size, font_family = font_family)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  # 5. null_cooccurrence
  if (inherits(x, "null_cooccurrence")) {
    sm <- x$summary
    nd <- x$null_dist
    mets <- as.character(sm$metric)
    if (!is.null(metric)) mets <- intersect(mets, metric)
    if (!length(mets)) stop("Requested `metric` not found in `null_cooccurrence` object.", call. = FALSE)
    idx <- match(mets, sm$metric)
    obs_v <- stats::setNames(as.numeric(sm$observed[idx]), mets)
    st_v  <- stats::setNames(as.character(sm$status[idx]), mets)
    tl_v  <- stats::setNames(rep("two.sided", length(mets)), mets)
    pv_v  <- if ("p_two_sided" %in% names(sm)) stats::setNames(as.numeric(sm$p_two_sided[idx]), mets) else NULL
    nm_v  <- if ("null_mean" %in% names(sm)) stats::setNames(as.numeric(sm$null_mean[idx]), mets) else NULL
    hd_v  <- stats::setNames(vapply(mets, function(m) is.data.frame(nd) && m %in% names(nd), logical(1)), mets)
    dr_l  <- stats::setNames(lapply(mets, function(m) {
      if (is.data.frame(nd) && m %in% names(nd)) as.numeric(nd[[m]]) else numeric(0)
    }), mets)
    p <- .fr_plot_draws_panel(dr_l, obs_v, st_v, tl_v, palette, title, subtitle, base_size, font_family,
                              xlab = "Co-occurrence statistic", ylab = "Null density",
                              pval_vec = pv_v, has_draws_vec = hd_v, null_mean_vec = nm_v)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  # 6. null_pam
  if (inherits(x, "null_pam")) {
    sm <- x$summary
    nd <- x$null_global
    mets <- as.character(sm$metric)
    if (!is.null(metric)) mets <- intersect(mets, metric)
    if (!length(mets)) stop("Requested `metric` not found in `null_pam` object.", call. = FALSE)
    idx <- match(mets, sm$metric)
    obs_v <- stats::setNames(as.numeric(sm$observed[idx]), mets)
    st_v  <- stats::setNames(as.character(sm$status[idx]), mets)
    tl_v  <- stats::setNames(rep("two.sided", length(mets)), mets)
    pv_v  <- if ("p_value" %in% names(sm)) stats::setNames(as.numeric(sm$p_value[idx]), mets) else NULL
    nm_v  <- if ("null_mean" %in% names(sm)) stats::setNames(as.numeric(sm$null_mean[idx]), mets) else NULL
    hd_v  <- stats::setNames(vapply(mets, function(m) is.data.frame(nd) && m %in% names(nd), logical(1)), mets)
    dr_l  <- stats::setNames(lapply(mets, function(m) {
      if (is.data.frame(nd) && m %in% names(nd)) as.numeric(nd[[m]]) else numeric(0)
    }), mets)
    p <- .fr_plot_draws_panel(dr_l, obs_v, st_v, tl_v, palette, title, subtitle, base_size, font_family,
                              xlab = "PAM statistic", ylab = "Null density",
                              pval_vec = pv_v, has_draws_vec = hd_v, null_mean_vec = nm_v)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  # 7. null_community_test
  if (inherits(x, "null_community_test")) {
    sm <- x$summary
    nd <- x$null_dist
    mets <- as.character(sm$statistic)
    if (!is.null(metric)) mets <- intersect(mets, metric)
    if (!length(mets)) stop("Requested `metric` not found in `null_community_test` object.", call. = FALSE)
    idx <- match(mets, sm$statistic)
    obs_v <- stats::setNames(as.numeric(sm$observed[idx]), mets)
    st_v  <- stats::setNames(ifelse(is.finite(sm$null_sd[idx]) & sm$null_sd[idx] == 0, "constant_in_null", "ok"), mets)
    alt   <- if (!is.null(x$metadata$alternative)) x$metadata$alternative else "two.sided"
    tl_v  <- stats::setNames(rep(alt, length(mets)), mets)
    pv_v  <- if ("p_value" %in% names(sm)) stats::setNames(as.numeric(sm$p_value[idx]), mets) else NULL
    nm_v  <- if ("null_mean" %in% names(sm)) stats::setNames(as.numeric(sm$null_mean[idx]), mets) else NULL
    hd_v  <- stats::setNames(vapply(mets, function(m) is.data.frame(nd) && m %in% names(nd), logical(1)), mets)
    dr_l  <- stats::setNames(lapply(mets, function(m) {
      if (is.data.frame(nd) && m %in% names(nd)) as.numeric(nd[[m]]) else numeric(0)
    }), mets)
    p <- .fr_plot_draws_panel(dr_l, obs_v, st_v, tl_v, palette, title, subtitle, base_size, font_family,
                              xlab = "Statistic value", ylab = "Null density",
                              pval_vec = pv_v, has_draws_vec = hd_v, null_mean_vec = nm_v)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  # 8. Moment-only cellwise SES objects: biodiv_ses & biodiv_ses_functional
  # These summaries describe SES variation among cells.
  if (inherits(x, "biodiv_ses") || inherits(x, "biodiv_ses_functional")) {
    df_m <- x$metrics
    ses_cols <- grep("^SES_", names(df_m), value = TRUE)
    if (!is.null(x$cwm) && is.data.frame(x$cwm)) {
      cwm_ses <- grep("^SES_", names(x$cwm), value = TRUE)
      if (length(cwm_ses) > 0L) {
        df_m <- cbind(df_m, x$cwm[, cwm_ses, drop = FALSE])
        ses_cols <- c(ses_cols, cwm_ses)
      }
    }
    if (!is.null(metric)) {
      want <- unique(c(metric, paste0("SES_", metric)))
      ses_cols <- intersect(ses_cols, want)
    }
    if (!length(ses_cols)) stop("No `SES_*` columns found in object.", call. = FALSE)
    ses_labels <- gsub("_", " ", ses_cols, fixed = TRUE)
    rows <- lapply(seq_along(ses_cols), function(i) {
      sc <- ses_cols[i]
      v <- as.numeric(df_m[[sc]])
      v <- v[is.finite(v)]
      if (!length(v)) return(NULL)
      data.frame(metric = ses_labels[i], ses = v, stringsAsFactors = FALSE)
    })
    df_s <- do.call(rbind, rows)
    if (is.null(df_s) || nrow(df_s) == 0L) {
      df_s <- data.frame(metric = ses_labels[1L], ses = 0.0, stringsAsFactors = FALSE)
      empty_flag <- TRUE
    } else {
      empty_flag <- FALSE
    }
    df_s$metric <- factor(df_s$metric, levels = rev(ses_labels))

    .data <- ggplot2::.data
    p <- ggplot2::ggplot(df_s, ggplot2::aes(x = .data[["ses"]], y = .data[["metric"]])) +
      ggplot2::annotate("rect", xmin = -1.96, xmax = 1.96, ymin = -Inf, ymax = Inf,
                        fill = "#DCE6F0", alpha = 0.45) +
      ggplot2::geom_vline(xintercept = c(-1.96, 0, 1.96),
                          linetype = c("dashed", "solid", "dashed"),
                          colour = c("#7B8794", "#334E68", "#7B8794"), linewidth = 0.45)
    if (!empty_flag) {
      p <- p +
        ggplot2::geom_boxplot(width = 0.35, fill = "#FFFFFF", colour = col_null,
                              outlier.size = 1.1, outlier.alpha = 0.45) +
        ggplot2::geom_jitter(height = 0.12, width = 0, size = 1.0, alpha = 0.35, colour = col_obs)
    }
    p <- p +
      ggplot2::labs(
        x = "Standardized Effect Size across sites (SES; shaded +/-1.96 normal approximation)",
        y = NULL,
        title = .fr_opt_label(title),
        subtitle = .fr_opt_label(subtitle)
      ) +
      .fr_null_theme(base_size = base_size, font_family = font_family)
    return(.fr_attach_null_plot_meta(p, cls, src_meta, x))
  }

  stop(sprintf("Unsupported object class '%s' for `biodiv_plot_null()`.", paste(cls, collapse = "/")),
       call. = FALSE)
}
