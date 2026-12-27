#' Plot Complementarity Conservation Representation Curves
#'
#' @param prio_obj A `"biodiv_priority"` object from `fastcons::biodiv_prioritize()`.
#' @param target_pct Reference protected-area target vertical line (default `30`
#'   for Kunming-Montreal `30x30`).
#' @param base_size Base font size (default `11`).
#' @param title,subtitle Optional plot title and subtitle.
#' @param palette Optional length-3 character vector of hex colours for mean,
#'   median, and minimum range representation curves (default
#'   `c("#1A365D", "#2B6CB0", "#D69E2E")`).
#' @return A `ggplot` object carrying `esmverse_meta_v1`.
#' @references
#' Moilanen, A., Franco, A. M. A., Early, R. I., Fox, R., Wintle, B. & Thomas,
#' C. D. (2005). Prioritizing multiple-use landscapes for conservation: methods
#' for large multi-species planning problems. *Proceedings of the Royal Society
#' B: Biological Sciences*, 272(1575), 1885-1891.
#' <https://doi.org/10.1098/rspb.2005.3164>.
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @export
biodiv_plot_prioritize <- function(prio_obj, target_pct = 30, base_size = 11,
                                  title = "", subtitle = "", palette = NULL) {
  if (!inherits(prio_obj, "biodiv_priority")) {
    stop("`prio_obj` must be a `biodiv_priority` object.", call. = FALSE)
  }
  pal_use <- if (is.null(palette)) {
    c("#1A365D", "#2B6CB0", "#D69E2E")
  } else {
    if (!is.character(palette) || length(palette) != 3L) {
      stop("`palette` must be NULL or a length-3 character vector of hex colours.", call. = FALSE)
    }
    palette
  }
  cv <- prio_obj$curves
  df_long <- rbind(
    data.frame(pct = cv$pct_protected, rep = 100 * cv$mean_prop,   stat = "Mean species range",   stringsAsFactors = FALSE),
    data.frame(pct = cv$pct_protected, rep = 100 * cv$median_prop, stat = "Median species range", stringsAsFactors = FALSE),
    data.frame(pct = cv$pct_protected, rep = 100 * cv$min_prop,    stat = "Minimum species range", stringsAsFactors = FALSE)
  )
  df_long$stat <- factor(df_long$stat, levels = c("Mean species range", "Median species range", "Minimum species range"))
  .data <- ggplot2::.data
  p_out <- ggplot2::ggplot(df_long, ggplot2::aes(x = .data[["pct"]], y = .data[["rep"]], colour = .data[["stat"]])) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dotted", colour = "grey55") +
    ggplot2::geom_vline(xintercept = target_pct, linetype = "dashed", colour = "#C53030", linewidth = 0.6) +
    ggplot2::geom_line(linewidth = 0.95) +
    ggplot2::scale_colour_manual(values = pal_use, name = NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 100), ylim = c(0, 100)) +
    ggplot2::labs(
      x = "Top-Ranked Protected Landscape Area (%)",
      y = "Species Range Represented (%)",
      title = title,
      subtitle = subtitle
    ) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      legend.position = "bottom",
      plot.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      panel.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA)
    )
  .fr_attach_diag_plot_meta(p_out, "biodiv_plot_prioritize", source_class = "biodiv_priority")
}
