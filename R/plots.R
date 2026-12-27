# Internal helper: attach lightweight esmverse_meta_v1 provenance to diagnostic plots
.fr_attach_diag_plot_meta <- function(p, fn_name, source_class = NA_character_,
                                      extra = list()) {
  meta <- c(
    list(
      schema        = "esmverse_meta_v1",
      package       = "fastrelief",
      version       = as.character(utils::packageVersion("fastrelief")),
      function_name = fn_name,
      source_class  = source_class,
      engine_used   = "ggplot2_diagnostic"
    ),
    extra
  )
  attr(p, "esmverse_meta") <- meta
  p
}

# The parent supplies violin widths and density scaling. Draw each density
# on the positive side of its anchor, with the flat side at the anchor.
# Independent GeomViolin subclass following the one-sided raincloud convention
# of Allen et al. (2021) and prior ggplot2 extensions (e.g., gghalves, ggdist).
.fr_geom_half_violin <- ggplot2::ggproto(
  "GeomHalfViolin", ggplot2::GeomViolin,
  draw_group = function(data, panel_params, coord, ...) {
    inner <- data[order(data$y), , drop = FALSE]
    outer <- inner[rev(seq_len(nrow(inner))), , drop = FALSE]
    outer$x <- outer$x + outer$violinwidth * (outer$xmax - outer$x)
    polygon <- rbind(inner, outer, inner[1L, , drop = FALSE])
    ggplot2::GeomPolygon$draw_panel(polygon, panel_params, coord)
  }
)

#' Raincloud plot with individual observations and group summaries
#'
#' Groups with sufficient distinct observations show an offset half-density,
#' a white boxplot with coloured outline, and all observed points. Sparse or
#' heavily tied groups show the observed points and their median.
#'
#' @param data A `data.frame`.
#' @param x Name of grouping column (character).
#' @param y Name of numeric response column (character).
#' @param fill Optional colour grouping column (defaults to `x`).
#' @param palette Optional named or unnamed character vector of group colours.
#' @param xlab,ylab,title,subtitle Optional labels.
#' @param hline Optional horizontal reference line value (e.g., `0`).
#' @param base_size Base typography size (default `10`).
#' @param font_family Typography family (default `"sans"`).
#'
#' @return A `ggplot` object. Boxplots show the median, hinges and
#'   1.5 IQR whiskers; half-densities are trimmed to the observed range.
#' @references
#' Allen, M., Poggiali, D., Whitaker, K., Marshall, T. R., van Langen, J. &
#' Kievit, R. A. (2021). Raincloud plots: a multi-platform tool for robust data
#' visualization. *Wellcome Open Research*, 4, 63.
#' <https://doi.org/10.12688/wellcomeopenres.15191.2>.
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @export
biodiv_plot_raincloud <- function(data,
                                  x,
                                  y,
                                  fill = x,
                                  palette = NULL,
                                  xlab = NULL,
                                  ylab = y,
                                  title = "",
                                  hline = NULL,
                                  base_size = 10,
                                  font_family = "sans",
                                  subtitle = "") {
  if (!all(c(x, y, fill) %in% names(data))) {
    stop("Specified `x`, `y`, or `fill` column not found in `data`.", call. = FALSE)
  }
  df <- data[is.finite(data[[y]]) & !is.na(data[[x]]), , drop = FALSE]
  if (!nrow(df)) stop("No finite observations have a defined group.", call. = FALSE)
  df$.x <- factor(df[[x]])
  df$.y <- as.numeric(df[[y]])
  df$.f <- addNA(factor(df[[fill]]), ifany = TRUE)
  df$.group <- interaction(df$.x, df$.f, drop = TRUE)
  count <- stats::ave(as.integer(df$.f), df$.x, FUN = function(ids) length(unique(ids)))
  order <- stats::ave(as.integer(df$.f), df$.x, FUN = function(ids) match(ids, sort(unique(ids))))
  lane_width <- 0.94 / max(count)
  df$.center <- as.numeric(df$.x) + (order - (count + 1.0) / 2.0) * lane_width
  df$.cloud <- df$.center + 0.11 * lane_width

  enough <- stats::ave(df$.y, df$.group, FUN = function(values) {
    length(values) >= 15L && length(unique(values)) >= max(5L, ceiling(length(values) / 2))
  }) > 0
  rich <- df[enough, , drop = FALSE]
  rare <- df[!enough, , drop = FALSE]
  if (nrow(rare)) {
    rare$.y <- stats::ave(rare$.y, rare$.group, FUN = stats::median)
    rare <- rare[!duplicated(rare$.group), , drop = FALSE]
  }

  .data <- ggplot2::.data
  plot <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[".center"]], y = .data[[".y"]],
                                         group = .data[[".group"]]))
  if (!is.null(hline)) {
    plot <- plot + ggplot2::geom_hline(yintercept = hline, linetype = "dashed",
                                       colour = "#666666", linewidth = 0.4)
  }
  if (nrow(rich)) {
    plot <- plot +
      ggplot2::layer(
        data = rich, mapping = ggplot2::aes(x = .data[[".cloud"]], fill = .data[[".f"]]),
        stat = "ydensity", geom = .fr_geom_half_violin, position = "identity",
        show.legend = FALSE, inherit.aes = TRUE,
        params = list(trim = TRUE, width = 0.55 * lane_width, orientation = "x",
                      alpha = 0.60, colour = NA)
      ) +
      ggplot2::geom_boxplot(data = rich, ggplot2::aes(colour = .data[[".f"]]),
                           orientation = "x", position = "identity", fill = "#FFFFFF",
                           width = 0.13 * lane_width, linewidth = 0.45, outlier.shape = NA)
  }
  if (nrow(rare)) {
    plot <- plot + ggplot2::geom_point(data = rare, ggplot2::aes(colour = .data[[".f"]]),
                                       shape = 21, size = 2.1, fill = "#FFFFFF")
  }
  plot <- plot +
    ggplot2::geom_point(
      ggplot2::aes(x = .data[[".center"]] - 0.21 * lane_width, colour = .data[[".f"]]),
      position = ggplot2::position_jitter(width = 0.085 * lane_width, height = 0, seed = 0L),
      size = 1.1, alpha = 0.55, show.legend = FALSE
    ) +
    ggplot2::scale_x_continuous(breaks = seq_along(levels(df$.x)), labels = levels(df$.x))
  if (!is.null(palette)) {
    plot <- plot + ggplot2::scale_fill_manual(values = palette) +
      ggplot2::scale_colour_manual(values = palette)
  }

  p_out <- plot +
    ggplot2::labs(x = xlab, y = ylab, title = .fr_opt_label(title), subtitle = .fr_opt_label(subtitle)) +
    ggplot2::theme_minimal(base_size = base_size, base_family = font_family) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      panel.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      legend.position = "none",
      axis.line = ggplot2::element_line(colour = "#222222", linewidth = 0.45),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", colour = "#111111")
    )
  .fr_attach_diag_plot_meta(p_out, "biodiv_plot_raincloud")
}

#' Plot Temporal Beta Diversity Partitioning (Replacement vs. Richness Difference)
#'
#' @param beta_obj A `"biodiv_beta"` object from `fastbiodiv::biodiv_beta_temporal()`,
#'   or a long-format `data.frame` containing `metric` (`"Brepl_TD"`, `"Brich_TD"`,
#'   and optional `"Brepl_PD"`, `"Brich_PD"`) and `median` columns, plus an optional
#'   `scenario` column used for faceting. Duplicate rows for the same dimension,
#'   component, and scenario are rejected so medians are never silently summed.
#' @param title,subtitle Optional plot title and subtitle.
#' @param base_size Base font size (default `10`).
#' @param base_family Optional font family; auto-detects `"Palatino Linotype"`
#'   on Windows when available.
#' @param palette Optional named or length-2 hex vector for `Replacement` and
#'   `Richness difference` (defaults to `c("Replacement" = "#1B4F72",
#'   "Richness difference" = "#D9822B")`).
#'
#' @return A `ggplot` object carrying `esmverse_meta_v1`.
#' @references
#' Carvalho, J. C., Cardoso, P. & Gomes, P. (2012). Determining the relative
#' roles of species replacement and species richness differences in generating
#' beta-diversity patterns. *Global Ecology and Biogeography*, 21(7), 760-771.
#' <https://doi.org/10.1111/j.1466-8238.2011.00694.x>.
#'
#' Podani, J. & Schmera, D. (2011). A new conceptual and methodological
#' framework for exploring and explaining pattern in presence-absence data.
#' *Oikos*, 120(11), 1625-1638.
#' <https://doi.org/10.1111/j.1600-0706.2011.19451.x>.
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @export
biodiv_plot_beta <- function(beta_obj,
                             title = "",
                             base_size = 10,
                             base_family = NULL,
                             subtitle = "",
                             palette = NULL) {
  src_cls <- if (inherits(beta_obj, "biodiv_beta")) "biodiv_beta" else class(beta_obj)[1L]
  df <- if (inherits(beta_obj, "biodiv_beta")) beta_obj$summary else as.data.frame(beta_obj)
  if (!all(c("metric", "median") %in% names(df))) {
    stop("Pass a `biodiv_beta` object or its long-format `$summary` data.frame (`metric`, `median`).", call. = FALSE)
  }
  keep <- df$metric %in% c("Brepl_TD", "Brich_TD", "Brepl_PD", "Brich_PD")
  sub <- df[keep, , drop = FALSE]
  if (!nrow(sub)) {
    stop("No `Brepl_TD`, `Brich_TD`, `Brepl_PD`, or `Brich_PD` rows found in `beta_obj`.", call. = FALSE)
  }
  sub$dimension <- ifelse(grepl("_PD$", sub$metric), "Phylogenetic (PBD)", "Taxonomic (TBD)")
  sub$component <- factor(
    ifelse(grepl("^Brepl", sub$metric), "Replacement", "Richness difference"),
    levels = c("Replacement", "Richness difference")
  )
  has_scen <- "scenario" %in% names(sub) && any(!is.na(sub$scenario))
  if (has_scen) {
    sub$scenario <- factor(as.character(sub$scenario), levels = unique(as.character(sub$scenario)))
    dup_key <- paste(sub$scenario, sub$dimension, sub$component, sep = "||")
  } else {
    dup_key <- paste(sub$dimension, sub$component, sep = "||")
  }
  if (anyDuplicated(dup_key)) {
    stop(
      "Duplicate beta rows detected per dimension and component; pass one row per component or include a distinguishing `scenario` column.",
      call. = FALSE
    )
  }
  sub$lbl <- ifelse(is.finite(sub$median) & sub$median >= 0.03, sprintf("%.2f", sub$median), "")
  pal_use <- if (is.null(palette)) {
    c("Replacement" = "#1B4F72", "Richness difference" = "#D9822B")
  } else {
    if (!is.character(palette) || length(palette) != 2L) {
      stop("`palette` must be NULL or a length-2 character vector of hex colours.", call. = FALSE)
    }
    if (is.null(names(palette))) {
      stats::setNames(palette, c("Replacement", "Richness difference"))
    } else {
      palette
    }
  }
  fam <- if (!is.null(base_family) && nzchar(base_family)) {
    base_family
  } else if (.Platform$OS.type == "windows" && file.exists("C:/Windows/Fonts/pala.ttf")) {
    "Palatino Linotype"
  } else {
    ""
  }

  .data <- ggplot2::.data
  p_out <- ggplot2::ggplot(sub, ggplot2::aes(x = .data[["dimension"]], y = .data[["median"]], fill = .data[["component"]])) +
    ggplot2::geom_col(width = 0.50, colour = "#FFFFFF", linewidth = 0.55) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data[["lbl"]]),
      position = ggplot2::position_stack(vjust = 0.5),
      colour = "#FFFFFF", fontface = "bold", size = 3.2, family = fam
    ) +
    ggplot2::scale_fill_manual(values = pal_use) +
    ggplot2::labs(x = NULL, y = "Median beta component", fill = NULL,
                  title = .fr_opt_label(title), subtitle = .fr_opt_label(subtitle)) +
    ggplot2::theme_minimal(base_size = base_size, base_family = fam) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      panel.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#CBD5E1", linewidth = 0.45),
      plot.title = ggplot2::element_text(colour = "#0F172A", face = "bold"),
      axis.title = ggplot2::element_text(colour = "#0F172A", face = "bold"),
      legend.position = "bottom"
    )
  if (has_scen && length(levels(sub$scenario)) > 1L) {
    p_out <- p_out + ggplot2::facet_wrap(ggplot2::vars(.data[["scenario"]]))
  }
  .fr_attach_diag_plot_meta(p_out, "biodiv_plot_beta", source_class = src_cls)
}

#' Plot Per-Species Gradient / Elevation Shifts Under Minimal vs. Unconstrained Dispersal
#'
#' @param shift_obj Output of `biodiv_gradient_shift()`, or a list with
#'   `$per_species` containing `Shift_MinDisp` and `Shift_Uncon`.
#' @param ylab Y-axis label (default `"Gradient Shift"`; specify units such as
#'   `"Mean elevation shift (m)"` when known).
#' @param title,subtitle Optional plot title and subtitle.
#' @param base_size Base font size (default `10`).
#' @param palette Optional named or length-2 hex vector for `"Minimal dispersal"`
#'   and `"Unconstrained dispersal"`.
#'
#' @return A `ggplot` object carrying `esmverse_meta_v1`.
#' @references
#' Allen, M., Poggiali, D., Whitaker, K., Marshall, T. R., van Langen, J. &
#' Kievit, R. A. (2021). Raincloud plots: a multi-platform tool for robust data
#' visualization. *Wellcome Open Research*, 4, 63.
#' <https://doi.org/10.12688/wellcomeopenres.15191.2>. (Raincloud plot
#' geometry.)
#'
#' Lenoir, J., Gégout, J. C., Marquet, P. A., de Ruffray, P. & Brisse, H.
#' (2008). A significant upward shift in plant species optimum elevation during
#' the 20th century. *Science*, 320(5884), 1768-1771.
#' <https://doi.org/10.1126/science.1156831>. (Ecological motivation for
#' climate-driven elevational shifts.)
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @export
biodiv_plot_elev_shift <- function(shift_obj,
                                   ylab = "Gradient Shift",
                                   title = "",
                                   base_size = 10,
                                   subtitle = "",
                                   palette = NULL) {
  sp <- shift_obj$per_species
  long <- rbind(
    data.frame(dispersal = "Minimal dispersal",      shift = sp$Shift_MinDisp, stringsAsFactors = FALSE),
    data.frame(dispersal = "Unconstrained dispersal", shift = sp$Shift_Uncon,   stringsAsFactors = FALSE)
  )
  pal_use <- if (is.null(palette)) {
    c("Minimal dispersal" = "#007C8A", "Unconstrained dispersal" = "#C8102E")
  } else {
    if (!is.character(palette) || length(palette) != 2L) {
      stop("`palette` must be NULL or a length-2 character vector of hex colours.", call. = FALSE)
    }
    if (is.null(names(palette))) {
      stats::setNames(palette, c("Minimal dispersal", "Unconstrained dispersal"))
    } else {
      palette
    }
  }
  p_out <- biodiv_plot_raincloud(
    long, x = "dispersal", y = "shift",
    palette = pal_use,
    ylab = ylab, title = title, subtitle = subtitle, hline = 0, base_size = base_size
  )
  .fr_attach_diag_plot_meta(p_out, "biodiv_plot_elev_shift", source_class = class(shift_obj)[1L])
}
