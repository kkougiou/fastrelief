NOAN_GREY <- "#CFCFCF"

.frel_scale <- function(x, limits, transform, param, breaks, locked) {
  type <- match.arg(transform, c("identity", "sqrt", "pow", "signed_pow", "signed_asinh"))
  if (!is.logical(locked) || length(locked) != 1L || is.na(locked)) stop("Invalid frame lock.")
  if (type %in% c("identity", "sqrt") && !is.null(param)) stop("This transform takes no parameter.")
  if (is.null(param)) param <- if (type == "signed_asinh") 0.05 else 0.5
  if (!is.numeric(param) || length(param) != 1L || !is.finite(param) || param <= 0) {
    stop("Supply a finite positive transform parameter.")
  }
  finite <- x[is.finite(x)]
  if (is.null(limits)) {
    limits <- if (length(finite)) range(finite) else c(0, 1)
    if (diff(limits) == 0) limits[2] <- limits[1] + max(1e-9, abs(limits[1]) * 1e-9)
  }
  if (!is.numeric(limits) || length(limits) != 2L || any(!is.finite(limits)) || diff(limits) <= 0) {
    stop("Supply two increasing finite limits.")
  }
  if (type %in% c("sqrt", "pow") && (limits[1] < 0 || any(finite < 0))) {
    stop("Unsigned transforms cannot display negative values.")
  }
  stretch <- switch(type, identity = identity, sqrt = sqrt, pow = function(z) z^param,
                    signed_pow = function(z) sign(z) * abs(z)^param,
                    signed_asinh = function(z) asinh(z / param))
  span <- stretch(limits)
  if (any(!is.finite(span)) || !is.finite(diff(span)) || diff(span) <= 0) stop("Invalid display span.")
  if (is.null(breaks)) {
    target <- seq(span[1], span[2], length.out = 6L)
    breaks <- switch(type, identity = target, sqrt = target^2, pow = target^(1 / param),
                     signed_pow = sign(target) * abs(target)^(1 / param),
                     signed_asinh = sinh(target) * param)
    breaks[c(1, 6)] <- limits
    if (limits[1] < 0 && limits[2] > 0) breaks[1 + which.min(abs(target[2:5]))] <- 0
  }
  if (!is.numeric(breaks) || !length(breaks) || any(!is.finite(breaks)) ||
      is.unsorted(breaks, strictly = TRUE) || any(breaks < limits[1] | breaks > limits[2])) {
    stop("Use increasing original-unit breaks within limits.")
  }
  display <- x
  display[is.finite(x)] <- stretch(finite)
  if (any(!is.finite(display[is.finite(x)]))) stop("Non-finite transformed data.")
  list(type = type, parameter = if (!type %in% c("sqrt", "identity")) param,
       limits = limits, breaks = breaks, positions = (stretch(breaks) - span[1]) / diff(span),
       locked = locked, display = display, span = span)
}

.frel_no_analogue <- function(comp, raster, mask, colour) {
  if (is.null(mask)) return(comp)
  if (!.frel_same_grid(raster, mask) || !identical(comp$nrow, as.integer(terra::nrow(mask))) ||
      !identical(comp$ncol, as.integer(terra::ncol(mask))) ||
      !isTRUE(all.equal(as.numeric(comp$ext), unname(as.vector(terra::ext(mask))), tolerance = 0))) {
    stop("no_analogue_mask must match the source and display grid.")
  }
  v <- terra::values(mask, mat = FALSE)
  if (any(!is.na(v) & !v %in% c(0, 1))) stop("Use a binary no-analogue mask.")
  idx <- which(v %in% 1 & is.finite(comp$overlay_vals))
  rgb <- grDevices::col2rgb(colour)
  if (ncol(rgb) != 1L) stop("Supply one no-analogue colour.")
  comp$native[idx] <- as.integer(sum(rgb * c(1, 256, 65536)) - 16777216)
  comp$no_analogue <- idx
  comp$no_analogue_colour <- colour
  comp
}

# Express original breaks in a declared power of ten without moving ticks.
.frel_ticks <- function(breaks, exponent) {
  if (!is.numeric(exponent) || length(exponent) != 1L || !is.finite(exponent) ||
      abs(exponent) > 308 || exponent != trunc(exponent)) {
    stop("Use one integer tick exponent between -308 and 308.")
  }
  scaled <- breaks / 10^exponent
  if (any(!is.finite(scaled))) stop("Non-finite scaled breaks.")
  labels <- formatC(scaled, format = "f", digits = 2, drop0trailing = TRUE, decimal.mark = ".")
  if (anyDuplicated(labels) || any(breaks != 0 & as.numeric(labels) == 0)) {
    stop("Choose an exponent that preserves distinct breaks and non-zero values.")
  }
  # Build the suffix at draw time, including on installations built in the C locale.
  digits <- utf8ToInt(as.character(abs(as.integer(exponent)))) - 48L
  superscripts <- c(8304L, 185L, 178L, 179L, 8308:8313)
  suffix <- intToUtf8(c(32L, 40L, 215L, 49L, 48L, if (exponent < 0) 8315L,
                        superscripts[digits + 1L], 41L))
  list(labels = labels, suffix = suffix)
}

# One physical row in the panel column keeps both bar edges tied to the neatline.
.frel_bar <- function(scale, palette, title, family, height, noan) {
  mm <- function(x) grid::unit(x, "mm")
  x <- scale$positions
  y <- mm(6 + height / 2)
  label <- format(signif(scale$breaks, 4), trim = TRUE, scientific = FALSE)
  if (anyDuplicated(label)) label <- format(scale$breaks, trim = TRUE, digits = 12)
  if (!is.null(scale$tick_labels)) label <- scale$tick_labels
  if (scale$type != "identity") title <- paste0(title, " (", scale$type, " scale)")
  ink <- grid::gpar(col = "black", fontfamily = family, fontsize = 9)
  key <- if (!is.null(noan)) grid::grobTree(
    grid::rectGrob(x = 0.36, y = mm(2), width = mm(4), height = mm(3),
                   gp = grid::gpar(fill = noan, col = "black")),
    grid::textGrob("No analogue", x = 0.39, y = mm(2), just = "left", gp = ink)
  )
  offset <- if (is.null(noan)) 0 else 5
  body <- grid::grobTree(
    grid::rasterGrob(grDevices::as.raster(matrix(palette, nrow = 1)), y = y, width = 1,
                     height = mm(height), interpolate = FALSE),
    # Match the visible half of the clipped panel stroke on high-resolution devices.
    grid::rectGrob(y = y, height = mm(height), gp = grid::gpar(fill = NA, col = "#2B2B2B", lwd = .6)),
    grid::segmentsGrob(x, mm(6), x, mm(5), gp = ink),
    grid::textGrob(label, x = x, y = mm(2.7), hjust = ifelse(x == 0, 0, ifelse(x == 1, 1, .5)), gp = ink),
    grid::textGrob(title, y = mm(9.5 + height),
                   gp = grid::gpar(fontfamily = family, fontface = "bold", fontsize = 10)),
    vp = grid::viewport(y = mm(offset), just = "bottom", height = mm(height + 14))
  )
  list(grob = grid::grobTree(body, key), height = mm(height + 14 + offset))
}

.frel_panels <- function(p, bar = NULL) {
  p$facet <- ggplot2::ggproto("FacetRelief", ggplot2::FacetNull,
    draw_panels = function(panels, layout, x_scales, y_scales, ranges, coord, data, theme, params) {
      # At this point even layers appended by the caller have drawn their grobs.
      order <- panels[[1]]$childrenOrder
      inset <- grepl("^fastrelief-(bivariate|locator|north)", order)
      panels[[1]]$childrenOrder <- c(order[!inset], order[inset])
      table <- ggplot2::FacetNull$draw_panels(panels, layout, x_scales, y_scales,
                                             ranges, coord, data, theme, params)
      if (is.null(bar)) return(table)
      # Retain the single-panel layout expected by patchwork and by ggplot2.
      axis <- which(table$layout$name == "axis-b")
      row <- table$layout$t[axis]
      axis_height <- table$heights[row]
      nested <- gtable::gtable(widths = grid::unit(1, "null"),
                               heights = grid::unit.c(axis_height, bar$height))
      nested <- gtable::gtable_add_grob(nested, table$grobs[[axis]], t = 1, l = 1, name = "ticks")
      table$grobs[[axis]] <- gtable::gtable_add_grob(nested, bar$grob, t = 2, l = 1,
                                                     clip = "off", name = "fastrelief-bar")
      table$heights[row] <- axis_height + bar$height
      table
    })
  p
}
