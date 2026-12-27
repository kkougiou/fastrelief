# Inputs that define analytical support must coincide, even on anisotropic grids.
.frel_same_grid <- function(x, y) {
  inherits(y, "SpatRaster") && terra::nlyr(y) == 1L &&
    terra::compareGeom(x, y, stopOnError = FALSE) &&
    all(abs(as.vector(terra::ext(x)) - as.vector(terra::ext(y))) <=
          1e-9 * rep(terra::res(x), each = 2L))
}

.frel_land <- function(dem, mask, strict) {
  if (is.null(mask)) {
    if (strict) stop("Strict land coverage requires an independent land_mask.")
    return(is.finite(terra::values(dem, mat = FALSE)))
  }
  if (inherits(mask, "SpatRaster")) {
    if (!.frel_same_grid(dem, mask)) stop("land_mask must match the DEM grid.")
    v <- terra::values(mask, mat = FALSE)
    if (any(!is.na(v) & !v %in% 0:1)) stop("Use 1 for land and 0 or NA for sea.")
    land <- v %in% 1
  } else {
    if (inherits(mask, "sf")) mask <- terra::vect(mask)
    if (!inherits(mask, "SpatVector")) stop("Supply land polygons or a binary land_mask.")
    if (!terra::same.crs(mask, dem)) mask <- terra::project(mask, terra::crs(dem))
    land <- terra::values(terra::rasterize(mask, dem, touches = TRUE), mat = FALSE) > 0
    land[is.na(land)] <- FALSE
  }
  if (strict && (!any(land) || any(land & !is.finite(terra::values(dem, mat = FALSE))))) {
    stop("Missing DEM coverage on visible land. Include neighbours and viewport edges.")
  }
  land
}

.frel_depth <- function(depth, dem, land, strict, support) {
  if (!inherits(depth, "SpatRaster") || terra::nlyr(depth) != 1L) stop("Supply one depth band.")
  unit <- tolower(trimws(terra::units(depth)))
  if (!unit %in% c("", "m", "metre", "metres", "meter", "meters") || (strict && unit == "")) {
    stop("Declare bathymetry in metres with terra::units().")
  }
  raw <- terra::values(depth, mat = FALSE)
  if (any(is.infinite(raw)) || any(raw > 0, na.rm = TRUE)) stop("Use non-positive depths in metres.")
  if (!.frel_same_grid(dem, depth)) depth <- terra::project(depth, dem, method = "bilinear")
  z <- terra::values(depth, mat = FALSE)
  z[land] <- NA_real_
  expected <- !land
  if (!is.null(support)) {
    if (!.frel_same_grid(dem, support)) stop("Bathymetry support must match the DEM grid.")
    valid <- terra::values(support, mat = FALSE)
    if (any(!valid %in% 0:1) || any(valid == 1 & land) || any(valid == 0 & is.finite(z))) {
      stop("Bathymetry support conflicts with land or observed sea depths.")
    }
    expected <- valid == 1
  }
  if (any(!land) && (!any(is.finite(z)) || (strict && any(!is.finite(z[expected]))))) {
    stop("Missing bathymetry coverage at sea.")
  }
  z
}

# Original 8-stop soft shelf-to-basin bathymetry ramp (-4000 m to 0 m).
# Smoothly interpolates in CIE Lab space without third-party cpt-city stops.
.frel_bathy_soft <- function() {
  stops <- c(-4000, -2800, -1800, -1000, -500, -200, -40, 0)
  colours <- c(
    "#3C5E80", "#4D7396", "#638BAE", "#7CA4C4",
    "#99BDD7", "#B6D3E6", "#CFE4F0", "#DFEDF4"
  )
  position <- stats::approx(stops, seq(0, 1, length.out = length(stops)), -4000:0)$y
  grDevices::colorRamp(colours, space = "Lab")(position) / 255
}

.frel_gray <- function(dem, land, rgb) {
  # Extend only the display stencil. A missing land cell is never repaired here.
  z <- terra::clamp(dem, lower = 0, values = TRUE)
  z <- terra::extend(z, 1, fill = 0)
  z <- terra::ifel(is.na(z), 0, z)
  horn <- terra::terrain(z, c("slope", "aspect"), unit = "radians", neighbors = 8)
  hill <- terra::crop(terra::shade(horn[[1]], horn[[2]], 30, 270), dem)
  shade <- terra::values(hill, mat = FALSE)
  keep <- which(land & is.finite(terra::values(dem, mat = FALSE)))
  if (!length(keep) || any(!is.finite(shade[keep]))) stop("Missing hillshade on land.")
  limits <- range(shade[keep])
  t <- if (diff(limits) == 0) rep(0.5, length(keep)) else (shade[keep] - limits[1]) / diff(limits)
  ramp <- grDevices::col2rgb(grDevices::hcl.colors(1000, "Grays"))[1, ]
  grey <- as.raw(round(25.5 + 0.9 * ramp[1L + round(999 * t)]))
  for (channel in 0:2) rgb[3 * keep - channel] <- grey
  rgb
}

.frel_thematic <- function(relief, dem, land_mask, bathy_raster, sea_style,
                           relief_style, strict, waterlines, n_threads, raster) {
  if (!is.logical(strict) || length(strict) != 1L || is.na(strict)) stop("Invalid strict flag.")
  if (!is.null(dem)) {
    if (!is.null(relief)) stop("Supply either dem or relief.")
    if (relief_style == "hypso_swiss") stop("Use hypso_swiss only for a topographic base.")
    relief <- biodiv_relief(dem, land_mask = land_mask, bathy_raster = bathy_raster,
                            relief_style = relief_style, sea_style = sea_style,
                            strict = strict, n_threads = n_threads)
  } else if (!is.null(bathy_raster) || !is.null(land_mask) || !is.null(sea_style)) {
    stop("Supply dem to build a new base or rebuild the supplied relief.")
  }
  if (strict) {
    if (is.null(relief)) {
      stop("Strict mode requires a coverage-checked gray_hillshade base (`dem` or `relief`).", call. = FALSE)
    }
    if (!waterlines && isTRUE(relief$baked_waterlines)) stop("Baked waterlines detected. Please rebuild.")
    if (!identical(relief$relief_style, "gray_hillshade") ||
        !isTRUE(relief$provenance$coverage_checked)) stop("Please rebuild strict gray_hillshade with land_mask.")
    if (!.frel_same_grid(raster, relief$template)) stop("Strict rendering requires the analytical grid.")
  }
  relief
}
