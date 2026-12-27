# Prefer the least occupied available corner. Never share a reserved inset corner.
.frel_corner <- function(comp, preferred, avoid, labels) {
  choices <- setdiff(c("bl", "br", "tl", "tr"), avoid)
  if (!preferred %in% c(choices, avoid, "auto")) stop("Unknown furniture corner.")
  if (preferred %in% choices) return(preferred)
  e <- comp$ext
  occupied <- matrix(is.finite(comp$overlay_vals), comp$nrow, byrow = TRUE)
  score <- vapply(choices, function(loc) {
    left <- endsWith(loc, "l")
    bottom <- startsWith(loc, "b")
    rows <- seq_len(ceiling(comp$nrow * .12))
    cols <- seq_len(ceiling(comp$ncol * .26))
    if (bottom) rows <- comp$nrow + 1 - rows
    if (!left) cols <- comp$ncol + 1 - cols
    penalty <- 0
    if (!is.null(labels)) {
      x <- (labels$x - e[1]) / (e[2] - e[1])
      y <- (labels$y - e[3]) / (e[4] - e[3])
      penalty <- sum((if (left) x < .3 else x > .7) & (if (bottom) y < .15 else y > .85),
                     na.rm = TRUE)
    }
    mean(occupied[rows, cols]) + penalty
  }, numeric(1))
  choices[which.min(score)]
}

.frel_symbols <- function(p, comp, location, scalebar, north_arrow, family) {
  if (!scalebar && !north_arrow) return(p)
  e <- unname(comp$ext)
  crs <- sf::st_crs(comp$crs)
  if (is.na(crs)) stop("Map furniture requires a known CRS.")
  left <- endsWith(location, "l")
  bottom <- startsWith(location, "b")
  sx <- if (left) 1 else -1
  sy <- if (bottom) 1 else -1
  dx <- e[2] - e[1]
  dy <- e[4] - e[3]
  x <- if (left) e[1] else e[2]
  y <- if (bottom) e[3] else e[4]
  start <- c(x + sx * .02 * dx, y + sy * .025 * dy)
  distance <- function(width) {
    pts <- sf::st_sfc(sf::st_point(start), sf::st_point(start + c(sx * width, 0)), crs = crs)
    ll <- sf::st_transform(pts, 4326)
    as.numeric(sf::st_distance(ll[1], ll[2]))
  }
  guess <- distance(dx * .16)
  if (!is.finite(guess) || guess <= 0) stop("Undefined local ground scale.")
  unit <- 10^floor(log10(guess))
  target <- max(c(1, 2, 2.5, 5, 10) * unit * (c(1, 2, 2.5, 5, 10) * unit <= guess))
  width <- stats::uniroot(function(w) distance(w) - target, c(0, .24 * dx), tol = dx * 1e-12)$root
  verified <- distance(width)
  if (abs(verified - target) > 1) stop("Scale calibration exceeds one metre.")
  end <- start + c(sx * width, 0)
  if (scalebar) {
    edges <- seq(min(start[1], end[1]), max(start[1], end[1]), length.out = 5)
    for (i in list(c(1, 3), c(2, 4))) {
      p <- p + ggplot2::annotate("rect", xmin = edges[i], xmax = edges[i + 1],
                                 ymin = start[2] - .005 * dy, ymax = start[2] + .005 * dy,
                                 fill = if (i[1] == 1) "white" else "black",
                                 colour = "black", linewidth = .18)
    }
    label <- if (target >= 1000) paste(target / 1000, "km") else paste(target, "m")
    p <- p + ggplot2::annotate("text", x = end[1] + sx * .007 * dx, y = end[2],
                               label = label, family = family, size = 3, hjust = as.numeric(!left))
  }
  rotation <- NA_real_
  anchor <- c(x + sx * .085 * dx, y + sy * .085 * dy)
  if (north_arrow) {
    point <- sf::st_sfc(sf::st_point(anchor), crs = crs)
    ll <- sf::st_coordinates(sf::st_transform(point, 4326))[1, ]
    if (abs(ll[2]) >= 89) stop("Undefined near-polar true north.")
    north <- sf::st_sfc(sf::st_point(ll + c(0, .001)), crs = 4326)
    delta <- sf::st_coordinates(sf::st_transform(north, crs))[1, ] - anchor
    rotation <- unname(-atan2(delta[1], delta[2]) * 180 / pi)
    compass <- ggspatial::north_arrow_fancy_orienteering(
      line_width = .7, fill = "white", text_family = family, text_size = 8)
    symbol <- grid::grobTree(grid::gTree(children = compass, vp = grid::viewport(
      width = grid::unit(1, "snpc"), height = grid::unit(1, "snpc"), angle = rotation
    )), name = "fastrelief-north")
    p <- p + ggplot2::annotation_custom(symbol, anchor[1] - .032 * dx, anchor[1] + .032 * dx,
                                       anchor[2] - .035 * dy, anchor[2] + .035 * dy)
  }
  attr(p, "relief_furniture") <- list(corner = location, segments = if (scalebar) 4L else 0L,
    start = start, end = end, target_m = target, verified_m = verified, anchor = anchor,
    rotation = rotation, reference = "EPSG:4326", s2 = sf::sf_use_s2())
  p
}
