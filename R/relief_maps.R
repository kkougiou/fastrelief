# Package-private bounded memoization cache for Lab palettes and LUTs (exact repeat-call caching)
.frel_cache <- new.env(parent = emptyenv())

.frel_cache_get_or_set <- function(key, fn, max_entries = 64L) {
  if (exists(key, envir = .frel_cache, inherits = FALSE)) {
    return(get(key, envir = .frel_cache, inherits = FALSE))
  }
  val <- fn()
  if (length(ls(envir = .frel_cache, all.names = TRUE)) < max_entries) {
    assign(key, val, envir = .frel_cache)
  }
  val
}

# Top-level graticule break helpers (avoid capturing map composite frames in ggplot closures)
.frel_breaks_x <- function(lims) pretty(lims, n = 3L)
.frel_breaks_y <- function(lims) pretty(lims, n = 4L)

# Stream the finite range of one raster band without loading the entire grid.
.frel_raster_finite_range <- function(r1) {
  rng_g <- suppressWarnings(tryCatch(
    as.numeric(terra::global(r1, "range", na.rm = TRUE)),
    error = function(e) c(NA_real_, NA_real_)
  ))
  if (length(rng_g) == 2L && is.finite(rng_g[1L]) && is.finite(rng_g[2L])) {
    return(rng_g)
  }
  if (length(rng_g) == 2L && (is.infinite(rng_g[1L]) || is.infinite(rng_g[2L]))) {
    nr_tot <- terra::nrow(r1)
    nc_tot <- max(1L, terra::ncol(r1))
    chunk_rows <- max(1L, as.integer(floor(262144 / nc_tot)))
    lo <- Inf
    hi <- -Inf
    found <- FALSE
    r0 <- 1L
    while (r0 <= nr_tot) {
      nr_read <- min(chunk_rows, nr_tot - r0 + 1L)
      v <- as.numeric(terra::values(r1, row = r0, nrows = nr_read, mat = FALSE))
      fin <- v[is.finite(v)]
      if (length(fin) > 0L) {
        lo <- min(lo, min(fin))
        hi <- max(hi, max(fin))
        found <- TRUE
      }
      r0 <- r0 + nr_read
    }
    if (found) return(c(lo, hi))
  }
  NULL
}

#' Built-in Scientific Palettes for Biodiversity & Relief Cartography
#'
#' Supplies zero-dependency colour palettes for continuous sequential
#' biodiversity surfaces (`"batlow"`, base R `grDevices::hcl.colors()` HCL
#' approximation of Crameri et al., 2020), diverging change surfaces
#' (`"spectral_diverging"`, original 11-stop cool-to-warm ESM-verse diverging
#' ramp), CANAPE (`"canape_okabe"`, derived from Okabe & Ito, 2008 and
#' `canaper` with two local substitutions: `#507FFF` for Paleo-endemism and
#' `#D9D9D9` for Not significant), 7-class `Gi*` transitions (`"gstar_7class"`,
#' original warm/cool ESM-verse transition classes), Swiss-style Imhof
#' hypsometric terrain tint (`"hypso_swiss"`, locally chosen 11-stop ramp),
#' 3x3 bivariate choropleths (`"bivariate_3x3"`, Stevens 2015 `DkBlue` 9-stop
#' keyed mapping as distributed in `biscale` and `pals`), and deep oceanic
#' bathymetry (`"bathy_deep"`, original 8-stop ESM-verse marine ramp).
#'
#' @param name Palette identifier (default `"batlow"`).
#' @param n Number of interpolated colours for continuous palettes (default `256L`).
#' @return Character vector of hex colours (named for categorical palettes).
#' @references
#' Crameri, F., Shephard, G. E. & Heron, P. J. (2020). The misuse of colour in
#' science communication. *Nature Communications*, 11(1), 5444.
#' <https://doi.org/10.1038/s41467-020-19160-7>. (Base R HCL `"Batlow"`
#' approximation via `grDevices::hcl.colors()`.) (Conceptual basis for R's
#' `"Batlow"` HCL approximation in `grDevices::hcl.colors()`.)
#'
#' Okabe, M. & Ito, K. (2008). Color universal design (CUD): how to make figures
#' and presentations that are friendly to colorblind people. J*FLY Data
#' Depository for Drosophila Researchers. (Basis for three category colours in
#' `"canape_okabe"`.)
#'
#' Nitta, J. H., Laffan, S. W., Mishler, B. D. & Iwasaki, W. (2023). canaper:
#' Categorical analysis of neo- and paleo-endemism in R. *Ecography*, 2023(9),
#' e06638. <https://doi.org/10.1111/ecog.06638>. (Category colour mapping
#' precedent for `"canape_okabe"`.)
#'
#' Imhof, E. (1982). *Cartographic Relief Presentation*. Walter de Gruyter.
#' <https://doi.org/10.1515/9783110844016>. (Stylistic basis for
#' `"hypso_swiss"`.)
#'
#' Stevens, J. (2015). Bivariate choropleth maps: a how-to guide.
#'
#' Prener, C., Grossenbacher, T. & Zehr, A. (2025). *biscale: Tools and
#' Palettes for Bivariate Thematic Mapping*. R package version 1.1.0.
#' <https://doi.org/10.32614/CRAN.package.biscale>. (`"bivariate_3x3"` `x-y`
#' key convention and `DkBlue` stops.)
#' @examples
#' biodiv_palette("batlow", n = 5L)
#' biodiv_palette("canape_okabe")
#' @export
biodiv_palette <- function(name = c("batlow",
                                    "spectral_diverging",
                                    "canape_okabe",
                                    "gstar_7class",
                                    "hypso_swiss",
                                    "bivariate_3x3",
                                    "bathy_deep"),
                           n = 256L) {
  name <- match.arg(name)
  n_i <- as.integer(n)[1L]
  cache_key <- paste0("pal:", name, ":", n_i)
  .frel_cache_get_or_set(cache_key, function() {
    spectral_11 <- c("#8C1438", "#C23348", "#E36443", "#F09B54", "#F4CC78", "#F6F2D9",
                     "#D7E8B4", "#9ED1A8", "#5BB0A4", "#327DA8", "#434A8C")
    hypso_swiss_11 <- c("#B7CCA2", "#CDD8AC", "#E2E0B3", "#E7D3A1", "#D7BA8D", "#C2A07C",
                        "#AB8E77", "#9E887B", "#B8AFA9", "#DCD8D4", "#F5F3F1")
    bathy_deep_8 <- c("#021633", "#072B5E", "#0E468A", "#1C66B2",
                      "#3B88CC", "#67A8D0", "#97C4DC", "#C2DCEB")

    switch(name,
      batlow             = grDevices::hcl.colors(n_i, palette = "Batlow"),
      spectral_diverging = grDevices::colorRampPalette(spectral_11, space = "Lab")(n_i),
      hypso_swiss        = grDevices::colorRampPalette(hypso_swiss_11, space = "Lab")(n_i),
      bathy_deep         = grDevices::colorRampPalette(bathy_deep_8, space = "Lab")(n_i),
      canape_okabe = c(
        "Not significant" = "#D9D9D9",
        "Neo-endemism"    = "#D55E00",
        "Paleo-endemism"  = "#507FFF",
        "Mixed endemism"  = "#009E73",
        "Super-endemism"  = "#F0E442"
      ),
      gstar_7class = c(
        "Persistent Hotspot"            = "#9C1C30",
        "Emerging Hotspot"              = "#E89872",
        "Lost Hotspot"                  = "#4689B8",
        "Intermittent Endpoint Hotspot" = "#C85545",
        "Transient Mid-Century Hotspot" = "#F3CEB6",
        "Coldspot (Any Slice)"          = "#1D5A96",
        "Never Significant"             = "#DADCD9"
      ),
      bivariate_3x3 = c(
        "1-1" = "#E8E8E8", "2-1" = "#ACE4E4", "3-1" = "#5AC8C8",
        "1-2" = "#DFB0D6", "2-2" = "#A5ADD3", "3-2" = "#5698B9",
        "1-3" = "#BE64AC", "2-3" = "#8C62AA", "3-3" = "#3B4994"
      )
    )
  })
}

#' Compute C++17 Hypsometric Relief & Coastal/Bathymetry Base
#'
#' Builds a reusable topographic relief base (`"biodiv_relief"`) in
#' C++17 + OpenMP combining a locally chosen 11-stop Swiss-style Imhof
#' hypsometric land tint (`#B7CCA2` to `#F5F3F1`), 5-light multidirectional
#' Horn (1981) hillshade across four azimuths (`315`, `270`, `0`, and `225`
#' degrees, with `315` degrees weighted at both `40` and `70` degrees altitude),
#' \eqn{O(N)} dual land-only summed-area local-relief ridge accent (Crow 1984;
#' zero coastal halos), and \eqn{O(N)} 2D Euclidean coast-distance
#' (Felzenszwalb & Huttenlocher 2012) or bathymetry sea shading (`#C8DCE8` to
#' `#A2BCCD`). Respects projected linear units (`terra::linearUnits()`) and
#' reuses the computed RGB base across multiple biodiversity map overlays.
#'
#' @param dem Single-layer `terra::SpatRaster` digital elevation model (metres).
#' @param bathy Optional single-layer `terra::SpatRaster` bathymetry (negative
#'   metres below sea level).
#' @param land_mask Land polygons including neighbours, or an aligned binary raster
#'   (1 land, 0 or NA sea). Required for independent strict coverage checks.
#' @param strict Check all land cells and require declared metre units and complete
#'   sea coverage for supplied depth. No DEM gap on land is repaired.
#' @param bathy_raster Single-band non-positive depths in metres. Alias of `bathy`.
#' @param bathy_support Optional complete binary mask of independently documented
#'   marine coverage on the DEM grid. Strict coverage applies to its ones. For
#'   `sea_style = "bathymetry"`, sea cells outside support remain flat
#'   (`#D7E3EC`), with no imputed depths.
#' @param relief_style Topographic `"hypso_swiss"`, legacy warm-tinted
#'   `"grayscale"` (base channels `0.91, 0.90, 0.88`), or thematic
#'   `"gray_hillshade"` using single-source `terra::shade()` Horn illumination
#'   at 30 degrees altitude and 270 degrees azimuth with the base R `Grays`
#'   ramp (superseding `z_factor`, `shade_k`, and `local_relief_radius_m` on
#'   land). The display stencil uses zero beyond the DEM.
#' @param sea_style `"flat"` (`#D7E3EC`), `"gradient"` or `"coastal"`
#'   (coast-distance shading), `"bathymetry"` (original 8-stop ESM-verse soft
#'   shelf-to-basin ramp mapped from `0` to `-4000` m; forces effective
#'   `bathy_max_depth = -4000` m), `"bathy_deep"` (8-stop high-contrast marine
#'   ramp scaled to `bathy_max_depth`), or `"legacy"` (original 3-colour depth
#'   shading). Defaults to `"coastal"` without depths and `"bathymetry"` with
#'   depths.
#' @param tint_breaks Elevation stops (m a.s.l.) for the locally chosen 11-stop
#'   hypsometric ramp (default `c(0, 150, 350, 600, 900, 1250, 1600, 1950, 2300,
#'   2700, 3100)`). Used only when `relief_style = "hypso_swiss"`.
#' @param z_factor Vertical exaggeration for native 5-light Horn hillshade
#'   (default `1.8`; ignored on land when `relief_style = "gray_hillshade"`).
#' @param shade_k Length-2 hillshade modulation `c(ambient, directional)`
#'   (default `c(0.36, 0.82)`; ignored on land when
#'   `relief_style = "gray_hillshade"`).
#' @param local_relief_radius_m Radius in metres for dual summed-area
#'   local-relief ridge pop (default `4000`; set `0` to disable; ignored on
#'   land when `relief_style = "gray_hillshade"`).
#' @param sea_scale_m Coastal distance scale in metres for sea gradient
#'   (default `60000`).
#' @param lgm_sea_level Optional numeric LGM sea-level threshold in metres (e.g.,
#'   `-120` to tint exposed paleo-shelf `#E4D9B8`; default `NULL` = disabled).
#' @param sea_near,sea_far,sea_deep,shelf_colour Customizable hex colours for
#'   sea gradient and optional LGM shelf (`sea_near`/`sea_far` are overridden
#'   to `#D7E3EC` for `sea_style = "flat"` or `"bathymetry"`).
#' @param waterlines Logical; bake anti-aliased offshore coastal waterlines
#'   directly into the C++17 RGB base (zero ggplot2 `geom_contour()` overhead,
#'   default `FALSE`).
#' @param waterline_km Optional numeric vector of offshore waterline distances
#'   in km when `waterlines = TRUE` (auto-selected from sea extent when `NULL`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param bathy_max_depth Negative bathymetry depth ceiling in metres (default
#'   `-3500`; must be strictly negative). Applied to `"bathy_deep"` and
#'   `"legacy"`; overridden to `-4000` m for `"bathymetry"` (both requested and
#'   effective values are recorded in `$provenance`).
#' @param keep_coast_dist Logical; if `TRUE` (default), retain the per-pixel
#'   `coast_dist_m` vector on the returned `"biodiv_relief"` object so optional
#'   post-hoc coastal waterlines can be contoured without re-running the EDT.
#'   Set `FALSE` (when `waterlines = FALSE`) to omit the persistent `8 B/px`
#'   vector on large rasters.
#'
#' @return An object of class `"biodiv_relief"` reusable across all
#'   `biodiv_map_*()` calls.
#' @references
#' Horn, B. K. P. (1981). Hill shading and the reflectance map. *Proceedings
#' of the IEEE*, 69(1), 14-47. <https://doi.org/10.1109/PROC.1981.11918>.
#'
#' Imhof, E. (1982). *Cartographic Relief Presentation*. Walter de Gruyter.
#' <https://doi.org/10.1515/9783110844016>.
#'
#' Crow, F. C. (1984). Summed-area tables for texture mapping. *ACM SIGGRAPH
#' Computer Graphics*, 18(3), 207-212. <https://doi.org/10.1145/964965.808600>.
#'
#' Felzenszwalb, P. F. & Huttenlocher, D. P. (2012). Distance transforms of
#' sampled functions. *Theory of Computing*, 8(1), 415-428.
#' <https://doi.org/10.4086/toc.2012.v008a019>.
#' @examples
#' dem <- terra::rast(nrows = 12L, ncols = 12L,
#'                    xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
#'                    crs = "EPSG:3035")
#' terra::values(dem) <- seq(10, 1200, length.out = 144L)
#' rel <- biodiv_relief(dem, local_relief_radius_m = 2000, n_threads = 1L)
#' rel
#' @export
biodiv_relief <- function(dem,
                          bathy = NULL,
                          land_mask = NULL,
                          relief_style = c("hypso_swiss", "grayscale", "gray_hillshade"),
                          sea_style = NULL,
                          tint_breaks = c(0, 150, 350, 600, 900, 1250, 1600, 1950, 2300, 2700, 3100),
                          z_factor = 1.8,
                          shade_k = c(0.36, 0.82),
                          local_relief_radius_m = 4000,
                          sea_scale_m = 60000,
                          lgm_sea_level = NULL,
                          sea_near = "#C8DCE8",
                          sea_far  = "#A2BCCD",
                          sea_deep = "#7FA1BA",
                          shelf_colour = "#E4D9B8",
                          waterlines = FALSE,
                          waterline_km = NULL,
                          n_threads = 1L,
                          bathy_max_depth = -3500,
                          keep_coast_dist = TRUE, bathy_raster = NULL, strict = FALSE,
                          bathy_support = NULL) {
  if (!inherits(dem, "SpatRaster") || terra::nlyr(dem) != 1L) {
    stop("`dem` must be a single-layer `terra::SpatRaster`.", call. = FALSE)
  }
  relief_style <- match.arg(relief_style)
  if (!is.logical(strict) || length(strict) != 1L || is.na(strict)) stop("Invalid strict flag.")
  if (!is.null(bathy_raster)) {
    if (!is.null(bathy) && !identical(bathy, bathy_raster)) stop("Do not supply both bathy and bathy_raster.")
    bathy <- bathy_raster
  }
  if (is.null(sea_style)) sea_style <- if (is.null(bathy)) "coastal" else "bathymetry"
  sea_style <- match.arg(sea_style, c("flat", "gradient", "coastal", "bathymetry", "bathy_deep", "legacy"))
  if (is.null(bathy) && sea_style %in% c("bathymetry", "bathy_deep", "legacy")) {
    stop("Supply real depth data for bathymetry.")
  }
  if (sea_style == "flat") sea_near <- sea_far <- "#D7E3EC"
  if (!is.numeric(tint_breaks) || length(tint_breaks) < 2L ||
      any(!is.finite(tint_breaks)) || any(diff(tint_breaks) <= 0)) {
    stop("`tint_breaks` must be a numeric vector of at least 2 finite strictly increasing values.",
         call. = FALSE)
  }
  if (!is.numeric(shade_k) || length(shade_k) != 2L ||
      any(!is.finite(shade_k)) || any(shade_k < 0)) {
    stop("`shade_k` must be a length-2 vector of finite non-negative numbers.", call. = FALSE)
  }
  if (!is.numeric(z_factor) || length(z_factor) != 1L || !is.finite(z_factor) || z_factor < 0) {
    stop("`z_factor` must be a single finite non-negative number.", call. = FALSE)
  }
  if (!is.numeric(local_relief_radius_m) || length(local_relief_radius_m) != 1L ||
      !is.finite(local_relief_radius_m) || local_relief_radius_m < 0) {
    stop("`local_relief_radius_m` must be a single finite non-negative number.", call. = FALSE)
  }
  if (!is.numeric(sea_scale_m) || length(sea_scale_m) != 1L ||
      !is.finite(sea_scale_m) || sea_scale_m <= 0) {
    stop("`sea_scale_m` must be a single finite positive number.", call. = FALSE)
  }
  if (!is.null(lgm_sea_level) && (!is.numeric(lgm_sea_level) || length(lgm_sea_level) != 1L ||
                                   !is.finite(lgm_sea_level))) {
    stop("`lgm_sea_level` must be NULL or a single finite number.", call. = FALSE)
  }
  if (!is.logical(waterlines) || length(waterlines) != 1L || is.na(waterlines)) {
    stop("`waterlines` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(bathy_max_depth) || length(bathy_max_depth) != 1L ||
      !is.finite(bathy_max_depth) || bathy_max_depth >= 0) {
    stop("`bathy_max_depth` must be a single strictly negative finite number.", call. = FALSE)
  }
  if (!is.logical(keep_coast_dist) || length(keep_coast_dist) != 1L || is.na(keep_coast_dist)) {
    stop("`keep_coast_dist` must be TRUE or FALSE.", call. = FALSE)
  }
  nt_i <- .frel_resolve_threads(n_threads)

  land <- .frel_land(dem, land_mask, strict)
  d_work <- if (is.null(land_mask)) dem else terra::setValues(
    terra::rast(dem), ifelse(land, terra::values(dem, mat = FALSE), NA_real_)
  )

  gm <- .fb_grid_metrics(d_work, compute_area = FALSE, context = "`dem`")
  H <- gm$H
  W <- gm$W
  ext_v <- gm$ext
  is_ll <- gm$is_lonlat
  if (isTRUE(is_ll)) {
    warning(
      "Geographic (lon/lat) CRS detected in `biodiv_relief()`; metric distances, hillshade slopes, and local-relief radii use a spherical cos(lat) approximation. Project `dem` to an equal-area or metric CRS for exact metric relief.",
      call. = FALSE
    )
  }
  dx_row_m <- gm$dx_row_m
  dy_m <- gm$dy_m
  lr_rad_px <- if (local_relief_radius_m > 0 && dy_m > 0) {
    max(1L, as.integer(round(local_relief_radius_m / dy_m)))
  } else 0L
  lr_rad_m_arg <- if (local_relief_radius_m > 0) as.numeric(local_relief_radius_m) else -1.0

  if (is.null(bathy) && !is.null(bathy_support)) stop("Marine support requires depth.")
  bathy_vals <- if (is.null(bathy)) numeric() else .frel_depth(bathy, dem, land, strict, bathy_support)

  # Memoized 512-entry Lab-interpolated Swiss-style Imhof hypsometric & 256-entry bathymetry LUTs
  tint_lut <- .frel_cache_get_or_set("lut:hypso_swiss:512:Lab", function() {
    hypso_swiss_stops <- c("#B7CCA2", "#CDD8AC", "#E2E0B3", "#E7D3A1", "#D7BA8D", "#C2A07C",
                           "#AB8E77", "#9E887B", "#B8AFA9", "#DCD8D4", "#F5F3F1")
    grDevices::colorRamp(hypso_swiss_stops, space = "Lab")(seq(0, 1, length.out = 512L)) / 255.0
  })
  bathy_lut <- .frel_cache_get_or_set("lut:bathy_deep:256:Lab", function() {
    grDevices::colorRamp(biodiv_palette("bathy_deep", 16L), space = "Lab")(seq(0, 1, length.out = 256L)) / 255.0
  })

  hex_to_01 <- function(h) as.numeric(grDevices::col2rgb(h)[, 1L]) / 255.0
  sea_mode_int <- switch(sea_style, legacy = 1L, bathymetry = 2L, bathy_deep = 2L, 0L)
  bathy_max_depth_req <- as.numeric(bathy_max_depth)
  if (sea_style == "bathymetry") {
    bathy_lut <- .frel_cache_get_or_set("lut:bathy_soft:4001:Lab", .frel_bathy_soft)
    bathy_max_depth <- -4000
    sea_near <- sea_far <- "#D7E3EC"
  }

  dem_vals <- as.numeric(terra::values(d_work, mat = FALSE))
  has_sea <- any(!is.finite(dem_vals))
  need_coast_vec <- isTRUE(keep_coast_dist) || isTRUE(waterlines)
  coast_dist_m <- NULL
  coast_dist_pre <- numeric(0)
  if (need_coast_vec) {
    if (!has_sea) {
      coast_dist_m <- numeric(length(dem_vals))
    } else {
      coast_dist_m <- coast_dist_cpp(
        dem_rowmajor = dem_vals, H = as.integer(H), W = as.integer(W),
        dx_row_m = dx_row_m, dy_m = dy_m, n_threads = nt_i
      )
      coast_dist_pre <- coast_dist_m
    }
  }

  wl_m <- numeric(0)
  if (isTRUE(waterlines) && has_sea) {
    mx_km <- suppressWarnings(max(coast_dist_m[is.finite(coast_dist_m)], na.rm = TRUE) / 1000.0)
    if (is.finite(mx_km) && mx_km > 0.1) {
      wkm <- if (is.null(waterline_km)) {
        if (mx_km >= 18) c(2.5, 6, 11, 18) else unique(round(mx_km * c(0.08, 0.22, 0.42, 0.68), 2))
      } else {
        as.numeric(waterline_km)
      }
      wkm <- wkm[is.finite(wkm) & wkm > 0 & wkm < mx_km]
      if (length(wkm) > 0L) wl_m <- wkm * 1000.0
    }
  }

  rgb_raw <- relief_compute_cpp(
    dem_rowmajor    = dem_vals,
    H               = as.integer(H),
    W               = as.integer(W),
    dx_row_m        = dx_row_m,
    dy_m            = dy_m,
    bathy_rowmajor  = bathy_vals,
    tint_lut_rgb    = tint_lut,
    tint_breaks     = as.numeric(tint_breaks),
    sea_near_rgb    = hex_to_01(sea_near),
    sea_far_rgb     = hex_to_01(sea_far),
    sea_deep_rgb    = hex_to_01(sea_deep),
    shelf_rgb       = hex_to_01(shelf_colour),
    bathy_lut_rgb   = bathy_lut,
    z_factor        = as.numeric(z_factor),
    shade_k0        = as.numeric(shade_k[1L]),
    shade_k1        = as.numeric(shade_k[2L]),
    lr_weight       = 0.16,
    lr_radius_px    = lr_rad_px,
    sea_scale_m     = as.numeric(sea_scale_m),
    sea_mode        = sea_mode_int,
    use_lgm_shelf   = !is.null(lgm_sea_level),
    lgm_level       = if (!is.null(lgm_sea_level)) as.numeric(lgm_sea_level) else -120.0,
    bathy_max_depth = as.numeric(bathy_max_depth),
    grayscale_mode  = identical(relief_style, "grayscale"),
    n_threads       = nt_i,
    waterline_m     = wl_m,
    lr_radius_m     = lr_rad_m_arg,
    coast_dist_pre  = coast_dist_pre
  )

  # Excluded elevations must not enter the Horn stencil or the land-wide stretch.
  if (relief_style == "gray_hillshade") rgb_raw <- .frel_gray(d_work, land, rgb_raw)
  structure(
    list(
      rgb_raw          = rgb_raw,
      coast_dist_m     = if (isTRUE(keep_coast_dist)) coast_dist_m else NULL,
      baked_waterlines = length(wl_m) > 0L,
      nrow             = as.integer(H),
      ncol             = as.integer(W),
      ext              = ext_v,
      crs              = terra::crs(d_work),
      is_lonlat        = is_ll,
      template         = terra::rast(d_work),
      relief_style     = relief_style,
      sea_style        = sea_style,
      provenance       = list(
        coverage_checked = strict, missing_land = sum(land & !is.finite(dem_vals)),
        missing_depth = if (length(bathy_vals)) sum(!land & !is.finite(bathy_vals)) else NA_integer_,
        sun = if (relief_style == "gray_hillshade") c(30, 270) else "5-light (4 azimuths)",
        bathymetry = if (sea_style == "bathymetry") "esm_bathy_soft" else sea_style,
        z_factor = if (relief_style == "gray_hillshade") NA_real_ else z_factor,
        shade_k = if (relief_style == "gray_hillshade") c(NA_real_, NA_real_) else shade_k,
        local_relief_radius_m = if (relief_style == "gray_hillshade") NA_real_ else local_relief_radius_m,
        z_factor_requested = z_factor,
        shade_k_requested = shade_k,
        local_relief_radius_m_requested = local_relief_radius_m,
        sea_scale_m = sea_scale_m, lgm_sea_level = lgm_sea_level,
        bathy_max_depth = bathy_max_depth,
        bathy_max_depth_requested = bathy_max_depth_req,
        baked_waterlines = length(wl_m) > 0L, waterline_km = wl_m / 1000.0
      )
    ),
    class = "biodiv_relief"
  )
}

#' Single-Pass C++17 `nativeRaster` Compositor Over Relief Base
#'
#' Composites a continuous or categorical `terra::SpatRaster` biodiversity
#' surface over a `"biodiv_relief"` base in ONE C++17 OpenMP pass directly into
#' an R `nativeRaster` (`dim = c(H, W)`, row-major, 4-channel opaque RGBA with
#' alpha = 255), leaving all `NA` overlay cells unpainted so they retain the
#' exact underlying terrain relief RGB bytes.
#'
#' @param relief A `"biodiv_relief"` object from [biodiv_relief()] (or `NULL`
#'   to composite over a crisp neutral white canvas sized to `overlay`).
#' @param overlay Optional single-layer `terra::SpatRaster` to drape over
#'   `relief`.
#' @param palette Character vector of hex colors (continuous LUT or categorical
#'   class colors).
#' @param limits Optional length-2 numeric `c(min, max)` color scale range for
#'   continuous overlays.
#' @param overlay_alpha Opacity in `[0, 1]` of the biodiversity overlay
#'   (default `0.80`).
#' @param categorical Logical; `TRUE` for discrete/categorical classes, `FALSE`
#'   for continuous ramp.
#' @param class_codes Numeric vector of raster codes corresponding to `palette`
#'   when `categorical = TRUE`.
#' @param bg_colour Canvas background hex color when `relief = NULL`
#'   (default `"#F7F7F5"`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_native_composite"`.
#' @references
#' Porter, T. & Duff, T. (1984). Compositing digital images. *ACM SIGGRAPH
#' Computer Graphics*, 18(3), 253-259. <https://doi.org/10.1145/964965.808606>.
#'
#' Imhof, E. (1982). *Cartographic Relief Presentation*. Walter de Gruyter.
#' <https://doi.org/10.1515/9783110844016>.
#' @keywords internal
biodiv_composite_native <- function(relief = NULL,
                                    overlay = NULL,
                                    palette = biodiv_palette("batlow", 256L),
                                    limits = NULL,
                                    overlay_alpha = 0.80,
                                    categorical = FALSE,
                                    class_codes = NULL,
                                    bg_colour = "#F7F7F5",
                                    n_threads = 1L) {
  if (is.null(relief) && is.null(overlay)) {
    stop("At least one of `relief` or `overlay` must be supplied.", call. = FALSE)
  }

  if (is.null(relief)) {
    H <- terra::nrow(overlay)
    W <- terra::ncol(overlay)
    ext_v <- as.vector(terra::ext(overlay))
    crs_s <- terra::crs(overlay)
    bg_rgb <- as.raw(as.integer(grDevices::col2rgb(bg_colour)[, 1L]))
    base_rgb <- rep(bg_rgb, times = as.numeric(H) * as.numeric(W))
    tmpl <- terra::rast(overlay)
  } else {
    if (!inherits(relief, "biodiv_relief")) stop("`relief` must be a `biodiv_relief` object.", call. = FALSE)
    H <- relief$nrow; W <- relief$ncol; ext_v <- relief$ext; crs_s <- relief$crs
    base_rgb <- relief$rgb_raw
    tmpl <- relief$template
  }

  ov_vals <- numeric(0)
  vmin <- 0.0; vmax <- 1.0
  use_direct_affine <- FALSE
  ov_H_arg <- 0L
  ov_W_arg <- 0L
  dst_ext_arg <- numeric(0)
  src_ext_arg <- numeric(0)
  auto_lim_arg <- FALSE

  if (!is.null(overlay)) {
    ov_r <- overlay[[1L]]
    if (terra::compareGeom(tmpl, ov_r, lyrs = FALSE, stopOnError = FALSE)) {
      ov_vals <- as.numeric(terra::values(ov_r, mat = FALSE))
    } else {
      ov_crs <- terra::crs(ov_r)
      ov_ext <- as.vector(terra::ext(ov_r))
      can_affine <- is.character(crs_s) && length(crs_s) == 1L && nzchar(trimws(crs_s)) &&
        is.character(ov_crs) && length(ov_crs) == 1L && nzchar(trimws(ov_crs)) &&
        isTRUE(tryCatch(terra::same.crs(tmpl, ov_r), error = function(e) FALSE)) &&
        !isTRUE(terra::is.rotated(tmpl)) &&
        !isTRUE(terra::is.rotated(ov_r)) &&
        (!isTRUE(terra::is.lonlat(tmpl)) ||
           (unname(ext_v["xmin"]) >= -180 && unname(ext_v["xmax"]) <= 180 &&
            unname(ov_ext["xmin"]) >= -180 && unname(ov_ext["xmax"]) <= 180))
      if (can_affine) {
        use_direct_affine <- TRUE
        ov_vals <- as.numeric(terra::values(ov_r, mat = FALSE))
        ov_H_arg <- as.integer(terra::nrow(ov_r))
        ov_W_arg <- as.integer(terra::ncol(ov_r))
        dst_ext_arg <- unname(as.numeric(ext_v[c("xmin", "xmax", "ymin", "ymax")]))
        src_ext_arg <- unname(as.numeric(ov_ext[c("xmin", "xmax", "ymin", "ymax")]))
      } else {
        # Nearest-neighbour preserves exact discrete values and crisp NA boundaries!
        ov_r <- terra::project(ov_r, tmpl, method = "near")
        ov_vals <- as.numeric(terra::values(ov_r, mat = FALSE))
      }
    }

    if (!isTRUE(categorical)) {
      if (is.null(limits)) {
        if (use_direct_affine) {
          auto_lim_arg <- TRUE
        } else {
          fin <- ov_vals[is.finite(ov_vals)]
          vmin <- if (length(fin) > 0L) min(fin) else 0.0
          vmax <- if (length(fin) > 0L) max(fin) else 1.0
          if (vmax <= vmin) vmax <- vmin + 1e-9
        }
      } else {
        vmin <- as.numeric(limits[1L]); vmax <- as.numeric(limits[2L])
        if (vmax <= vmin) vmax <- vmin + 1e-9
      }
    }
  }

  lut_rgb <- if (length(palette) > 0L) {
    m <- t(grDevices::col2rgb(palette))
    storage.mode(m) <- "integer"
    m
  } else {
    matrix(0L, nrow = 0L, ncol = 3L)
  }

  cc <- if (isTRUE(categorical)) {
    if (is.null(class_codes)) seq_len(length(palette)) else as.numeric(class_codes)
  } else {
    numeric(0)
  }

  nt_i <- .frel_resolve_threads(n_threads)
  if (use_direct_affine) {
    comp <- composite_nativeraster_cpp(
      base_rgb       = base_rgb,
      H              = as.integer(H),
      W              = as.integer(W),
      overlay_vals   = ov_vals,
      lut_rgb        = lut_rgb,
      is_categorical = isTRUE(categorical),
      class_codes    = cc,
      vmin           = vmin,
      vmax           = vmax,
      overlay_alpha  = as.numeric(overlay_alpha),
      n_threads      = nt_i,
      ov_H           = ov_H_arg,
      ov_W           = ov_W_arg,
      dst_ext        = dst_ext_arg,
      src_ext        = src_ext_arg,
      auto_limits    = auto_lim_arg,
      return_overlay = TRUE
    )
    if (!is.null(comp$limits) && length(comp$limits) == 2L) {
      vmin <- comp$limits[1L]
      vmax <- comp$limits[2L]
    }
    ov_vals_out <- comp$overlay_vals
  } else {
    comp <- composite_nativeraster_cpp(
      base_rgb       = base_rgb,
      H              = as.integer(H),
      W              = as.integer(W),
      overlay_vals   = ov_vals,
      lut_rgb        = lut_rgb,
      is_categorical = isTRUE(categorical),
      class_codes    = cc,
      vmin           = vmin,
      vmax           = vmax,
      overlay_alpha  = as.numeric(overlay_alpha),
      n_threads      = nt_i
    )
    ov_vals_out <- ov_vals
  }

  to_count <- function(v) {
    if (is.finite(v) && v <= .Machine$integer.max) as.integer(v) else as.numeric(v)
  }

  structure(
    list(
      native         = comp$native,
      base_rgb       = base_rgb,
      nrow           = as.integer(H),
      ncol           = as.integer(W),
      ext            = ext_v,
      crs            = crs_s,
      limits         = c(vmin, vmax),
      categorical    = isTRUE(categorical),
      palette        = palette,
      class_codes    = cc,
      n_painted      = to_count(comp$n_painted),
      n_na_unpainted = to_count(comp$n_na_unpainted),
      overlay_vals   = ov_vals_out
    ),
    class = "biodiv_native_composite"
  )
}

# Legacy internal helper retained for direct unit-test coverage of scalebar/compass geometry;
# active map constructors call `.frel_furniture()` in R/thematic_furniture.R.
.fb_add_map_furniture <- function(p, ext_v, crs_s, scalebar = TRUE, north_arrow = TRUE,
                                  location = c("bl", "br", "tl", "tr"), distance_m = NULL,
                                  font_family = "sans") {
  location <- match.arg(location)
  xmin <- unname(ext_v["xmin"]); xmax <- unname(ext_v["xmax"])
  ymin <- unname(ext_v["ymin"]); ymax <- unname(ext_v["ymax"])
  dx <- xmax - xmin; dy <- ymax - ymin
  if (dx <= 0 || dy <= 0) return(p)

  bar_h <- 0.014 * dy
  pad_x <- 0.04 * dx
  pad_y <- 0.045 * dy
  y0 <- if (location %in% c("bl", "br")) ymin + pad_y else ymax - pad_y - bar_h
  bar_lat <- max(-89.9, min(89.9, y0 + 0.5 * bar_h))

  is_ll <- tryCatch(sf::st_is_longlat(sf::st_crs(crs_s)), error = function(e) FALSE)
  is_ll <- isTRUE(is_ll)
  m_per_unit <- if (is_ll) {
    111320.0 * cos(bar_lat * pi / 180.0)
  } else if (is.character(crs_s) && length(crs_s) == 1L && nzchar(trimws(crs_s))) {
    lu_try <- suppressWarnings(tryCatch(
      as.numeric(terra::linearUnits(terra::rast(nrows = 1L, ncols = 1L, xmin = 0, xmax = 1, ymin = 0, ymax = 1, crs = crs_s)))[1L],
      error = function(e) NA_real_
    ))
    if (is.finite(lu_try) && lu_try > 0) lu_try else 1.0
  } else {
    1.0
  }
  width_m <- dx * m_per_unit

  # Auto-pick clean round scalebar length (~20% of map width)
  if (is.null(distance_m)) {
    target_m <- 0.20 * width_m
    nice <- c(100, 250, 500, 1000, 2000, 5000, 10000, 20000, 25000, 50000, 100000, 250000, 500000)
    distance_m <- nice[which.min(abs(nice - target_m))]
  }
  bar_len <- distance_m / m_per_unit
  x0 <- if (location %in% c("bl", "tl")) xmin + pad_x else xmax - pad_x - bar_len

  if (isTRUE(scalebar)) {
    half <- bar_len / 2.0
    lbl_end <- if (distance_m >= 1000) sprintf("%g km", distance_m / 1000) else sprintf("%g m", distance_m)
    df_bar <- data.frame(
      xmin = c(x0, x0 + half),
      xmax = c(x0 + half, x0 + bar_len),
      ymin = c(y0, y0),
      ymax = c(y0 + bar_h, y0 + bar_h),
      fill = c("#1A1A1A", "#FFFFFF")
    )
    p <- p +
      ggplot2::annotate("rect", xmin = df_bar$xmin, xmax = df_bar$xmax,
                        ymin = df_bar$ymin, ymax = df_bar$ymax,
                        fill = df_bar$fill, colour = "#1A1A1A", linewidth = 0.35) +
      ggplot2::annotate("text", x = x0, y = y0 + bar_h + 0.012 * dy, label = "0",
                        size = 2.4, family = font_family, colour = "#1A1A1A", hjust = 0, vjust = 0) +
      ggplot2::annotate("text", x = x0 + bar_len, y = y0 + bar_h + 0.012 * dy, label = lbl_end,
                        size = 2.4, family = font_family, colour = "#1A1A1A", hjust = 1, vjust = 0)
  }

  if (isTRUE(north_arrow)) {
    nx <- if (location %in% c("bl", "tl")) x0 + bar_len + 0.075 * dx else x0 - 0.075 * dx
    ny <- y0 + 0.5 * bar_h
    nh <- 0.048 * dy
    nw <- 0.015 * dx
    tri_l <- data.frame(x = c(nx, nx - nw, nx), y = c(ny + nh, ny - 0.25 * nh, ny))
    tri_r <- data.frame(x = c(nx, nx + nw, nx), y = c(ny + nh, ny - 0.25 * nh, ny))
    p <- p +
      ggplot2::annotate("polygon", x = tri_l$x, y = tri_l$y, fill = "#1A1A1A", colour = "#1A1A1A", linewidth = 0.25) +
      ggplot2::annotate("polygon", x = tri_r$x, y = tri_r$y, fill = "#FFFFFF", colour = "#1A1A1A", linewidth = 0.25) +
      ggplot2::annotate("text", x = nx, y = ny + nh + 0.014 * dy, label = "N",
                        size = 2.8, fontface = "bold", family = font_family, colour = "#1A1A1A", vjust = 0)
  }
  p
}

# Internal helper: transform sf/SpatVector overlay cleanly to target CRS (skips if already identical)
.fb_align_sf <- function(g, target_crs) {
  if (is.null(g)) return(NULL)
  if (inherits(g, "SpatVector")) g <- sf::st_as_sf(g)
  if (nzchar(target_crs) && !is.na(sf::st_crs(g))) {
    t_crs <- sf::st_crs(target_crs)
    if (!identical(sf::st_crs(g), t_crs)) {
      g <- sf::st_transform(g, t_crs)
    }
  }
  g
}

# Internal helper: build ggplotGrob without opening stray Rplots.pdf when no graphics device is active
.fb_ggplot_grob_quiet <- function(p) {
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  ggplot2::ggplotGrob(p)
}

# Internal helper: add offshore coastal waterlines from C++17 coast_dist_m
.fb_add_waterlines <- function(p, relief, waterline_km = NULL) {
  if (is.null(relief) || is.null(relief$coast_dist_m)) return(p)
  # If waterlines are already anti-alias baked in C++17 relief$rgb_raw, skip slow geom_contour()!
  if (isTRUE(relief$baked_waterlines) && is.null(waterline_km)) return(p)
  cd <- relief$coast_dist_m
  mx_km <- suppressWarnings(max(cd[is.finite(cd)], na.rm = TRUE) / 1000.0)
  if (!is.finite(mx_km) || mx_km <= 0.1) return(p)

  if (is.null(waterline_km)) {
    # Auto-pick 4 subtle offshore coastal waterlines
    if (mx_km >= 18) {
      waterline_km <- c(2.5, 6, 11, 18)
    } else {
      waterline_km <- unique(round(mx_km * c(0.08, 0.22, 0.42, 0.68), 2))
      waterline_km <- waterline_km[waterline_km > 0]
    }
  }
  waterline_km <- waterline_km[is.finite(waterline_km) & waterline_km > 0 & waterline_km < mx_km]
  if (length(waterline_km) == 0L) return(p)

  H <- relief$nrow; W <- relief$ncol
  e <- relief$ext
  # Decimate grids above 160,000 pixels (step = ceiling(sqrt((H * W) / 160000))) to bound contour cost
  step <- max(1L, as.integer(ceiling(sqrt((as.numeric(H) * as.numeric(W)) / 160000.0))))
  rs <- seq(1L, H, by = step)
  cs <- seq(1L, W, by = step)
  mat <- matrix(cd / 1000.0, nrow = H, ncol = W, byrow = TRUE)[rs, cs, drop = FALSE]
  dx <- (unname(e["xmax"]) - unname(e["xmin"])) / W
  dy <- (unname(e["ymax"]) - unname(e["ymin"])) / H
  xs <- unname(e["xmin"]) + (cs - 0.5) * dx
  ys <- unname(e["ymax"]) - (rs - 0.5) * dy
  wl_df <- data.frame(
    x = rep(xs, each = length(rs)),
    y = rep(ys, times = length(cs)),
    d_km = as.numeric(mat)
  )
  wl_df <- wl_df[is.finite(wl_df$d_km), , drop = FALSE]
  if (nrow(wl_df) < 4L) return(p)
  .data <- ggplot2::.data
  p + ggplot2::geom_contour(
    data = wl_df,
    ggplot2::aes(x = .data[["x"]], y = .data[["y"]], z = .data[["d_km"]]),
    breaks = waterline_km, colour = "#567E9E", alpha = 0.34, linewidth = 0.24,
    inherit.aes = FALSE
  )
}

# Internal helper: apply waterlines, halo place labels, and locator inset onto a map ggplot
.fb_add_map_extras <- function(p, e, crs_s, relief = NULL, waterlines = FALSE,
                               waterline_km = NULL, place_labels = NULL,
                               locator_inset = NULL, locator_loc = "tr",
                               font_family = "sans") {
  if (isTRUE(waterlines)) p <- .fb_add_waterlines(p, relief, waterline_km = waterline_km)
  if (!is.null(place_labels) && is.data.frame(place_labels) && nrow(place_labels) > 0L) {
    p <- p + biodiv_halo_labels(place_labels, ext = e, font_family = font_family)
  }
  if (!is.null(locator_inset)) {
    g_ins <- if (inherits(locator_inset, "grob")) {
      locator_inset
    } else {
      biodiv_locator_inset(context_poly = locator_inset, focal_ext = e, focal_crs = crs_s)
    }
    xmin <- unname(e["xmin"]); xmax <- unname(e["xmax"])
    ymin <- unname(e["ymin"]); ymax <- unname(e["ymax"])
    dx <- xmax - xmin; dy <- ymax - ymin
    w_ins <- 0.25 * dx; h_ins <- 0.25 * dy
    pad_x <- 0.025 * dx; pad_y <- 0.025 * dy
    ix0 <- if (locator_loc %in% c("tl", "bl")) xmin + pad_x else xmax - pad_x - w_ins
    iy0 <- if (locator_loc %in% c("bl", "br")) ymin + pad_y else ymax - pad_y - h_ins
    p <- p + ggplot2::annotation_custom(
      grob = grid::grobTree(g_ins, name = "fastrelief-locator"), xmin = ix0, xmax = ix0 + w_ins, ymin = iy0, ymax = iy0 + h_ins
    )
  }
  p
}

# Shared ggplot2 compositor for continuous and categorical relief maps
.fb_compose_map_ggplot <- function(comp,
                                   legend_layer,
                                   legend_scale,
                                   title = "",
                                   subtitle = "",
                                   relief = NULL,
                                   boundary = NULL,
                                   overlay_polys = NULL,
                                   rivers = NULL,
                                   waterlines = FALSE,
                                   waterline_km = NULL,
                                   place_labels = NULL,
                                   locator_inset = NULL,
                                   locator_loc = "tr",
                                   scalebar = TRUE,
                                   north_arrow = TRUE,
                                   graticule = FALSE,
                                   furniture_loc = "auto",
                                   font_family = "sans",
                                   legend_theme = NULL) {
  e <- comp$ext
  crs_sf <- if (nzchar(comp$crs)) sf::st_crs(comp$crs) else NA

  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(
      comp$native,
      xmin = unname(e["xmin"]), xmax = unname(e["xmax"]),
      ymin = unname(e["ymin"]), ymax = unname(e["ymax"]),
      interpolate = FALSE
    ) +
    legend_layer +
    legend_scale

  if (!is.null(rivers)) {
    p <- p + ggplot2::geom_sf(data = .fb_align_sf(rivers, comp$crs), colour = "#2B6CB0",
                              linewidth = 0.30, alpha = 0.85, inherit.aes = FALSE)
  }
  if (!is.null(overlay_polys)) {
    p <- p + ggplot2::geom_sf(data = .fb_align_sf(overlay_polys, comp$crs), fill = NA,
                              colour = "#006D2C", linetype = "dashed", linewidth = 0.45, inherit.aes = FALSE)
  }
  if (!is.null(boundary)) {
    p <- p + ggplot2::geom_sf(data = .fb_align_sf(boundary, comp$crs), fill = NA,
                              colour = "#1A1A1A", linewidth = 0.50, inherit.aes = FALSE)
  }

  p <- .fb_add_map_extras(
    p, e, comp$crs,
    relief = relief, waterlines = waterlines, waterline_km = waterline_km,
    place_labels = place_labels, locator_inset = locator_inset,
    locator_loc = locator_loc, font_family = font_family
  )
  avoid <- if (!is.null(locator_inset)) locator_loc
  if (!is.null(comp$reserved_corner)) avoid <- c(avoid, comp$reserved_corner)
  location <- .frel_corner(comp, furniture_loc, avoid, place_labels)

  base_th <- if (isTRUE(graticule)) {
    ggplot2::theme_minimal(base_family = font_family) +
      ggplot2::theme(
        axis.title        = ggplot2::element_blank(),
        axis.text         = ggplot2::element_text(size = 8.8, colour = "#333333"),
        axis.ticks        = ggplot2::element_line(colour = "#333333", linewidth = 0.30),
        axis.ticks.length = grid::unit(1.6, "mm"),
        panel.grid.major  = ggplot2::element_line(colour = "#44444430", linewidth = 0.16, linetype = "solid"),
        panel.grid.minor  = ggplot2::element_blank()
      )
  } else {
    ggplot2::theme_void(base_family = font_family)
  }

  if (isTRUE(graticule)) {
    p <- p +
      ggplot2::scale_x_continuous(breaks = .frel_breaks_x) +
      ggplot2::scale_y_continuous(breaks = .frel_breaks_y)
  }

  p <- p +
    ggplot2::coord_sf(
      xlim = c(unname(e["xmin"]), unname(e["xmax"])),
      ylim = c(unname(e["ymin"]), unname(e["ymax"])),
      crs = crs_sf, default_crs = NULL, expand = FALSE, clip = "on"
    ) +
    ggplot2::labs(title = if (nzchar(title)) title else NULL, subtitle = subtitle) +
    base_th +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title          = ggplot2::element_text(face = "bold", size = 12.2, colour = "#111111", hjust = 0, margin = ggplot2::margin(b = 4)),
      plot.subtitle       = ggplot2::element_text(size = 9.8, colour = "#444444", hjust = 0, margin = ggplot2::margin(b = 5)),
      legend.position     = "bottom",
      panel.border        = ggplot2::element_rect(fill = NA, colour = "#2B2B2B", linewidth = 0.50),
      plot.background     = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
      plot.margin         = ggplot2::margin(5, 7, 5, 7)
    )

  if (!is.null(legend_theme)) p <- p + legend_theme
  p <- .frel_symbols(p, comp, location, scalebar, north_arrow, font_family)
  .frel_panels(p)
}

#' Continuous Biodiversity Map Over C++17 `nativeRaster` Relief
#'
#' Renders any continuous biodiversity raster (`SR`, `PD`, `CWE`, `PE`, `TBD`,
#' `Sum EDGE`, `\Delta EDGE`) over a hypsometric relief base via a single C++17
#' `nativeRaster` blit (`annotation_raster`) underneath crisp vector boundaries,
#' rivers, optional coastal waterlines, haloed geographic place labels, overview
#' locator inset, scale bar, north arrow, and full-width bottom colorbar.
#' Defaults to the perceptually uniform, colorblind-safe Crameri `"batlow"`
#' sequential palette.
#'
#' @param raster Single-layer `terra::SpatRaster` of continuous values.
#' @param title Map title (and legend title if `legend_title = NULL`).
#' @param relief Optional `"biodiv_relief"` object from [biodiv_relief()].
#' @param palette Palette name (passed to [biodiv_palette()]) or vector of hex
#'   colors (default `"batlow"`).
#' @param limits Optional length-2 numeric `c(min, max)` scale limits.
#' @param overlay_alpha Opacity of biodiversity overlay over relief (default `0.80`).
#' @param legend_title Optional legend label (defaults to `title`).
#' @param subtitle Optional map subtitle.
#' @param boundary Optional focal study-area boundary (`sf`/`SpatVector`).
#' @param overlay_polys Optional secondary polygons (e.g., protected areas,
#'   drawn dashed).
#' @param rivers Optional river/stream `sf`/`SpatVector` lines.
#' @param waterlines Logical; draw subtle offshore coastal waterlines when
#'   `relief` includes sea cells (default `FALSE`).
#' @param waterline_km Optional numeric vector of offshore contour distances in
#'   km (auto-selected when `NULL`).
#' @param place_labels Optional `data.frame` (`x`, `y`, `label`, plus optional
#'   `size`, `fontface`, `colour`, `angle`) drawn with 16-angle white halos via
#'   [biodiv_halo_labels()].
#' @param locator_inset Optional broader context polygon (`sf`/`SpatVector`) or
#'   pre-built grob from [biodiv_locator_inset()] embedded as a corner overview
#'   locator map.
#' @param locator_loc Corner for locator inset: `"tr"` (default), `"tl"`,
#'   `"br"`, or `"bl"`.
#' @param scalebar,north_arrow Logicals controlling map furniture (default `TRUE`).
#' @param graticule Logical; render clean geographic degree / coordinate axis
#'   ticks and subtle solid graticule lines around the map border (default `FALSE`).
#' @param furniture_loc Corner for scalebar & compass: `"auto"` (default), `"bl"`, `"br"`,
#'   `"tl"`, `"tr"`.
#' @param font_family Typography family (default `"sans"`).
#' @param n_threads Integer OpenMP threads for compositing (default `1L`).
#' @param dem,land_mask,bathy_raster,sea_style,relief_style Supply a DEM instead of
#'   prepared relief to build a thematic base with [biodiv_relief()]. Default
#'   `"gray_hillshade"`. Omit both DEM and relief for a plain background.
#' @param strict Require a coverage-checked `gray_hillshade` base (`dem` or
#'   `relief`) on the analytical grid and reject pre-baked lines when
#'   `waterlines` is `FALSE`. Errors if both `dem` and `relief` are omitted.
#' @param transform Display stretch, one of identity, sqrt, pow, signed_pow,
#'   signed_asinh. Only signed stretches and identity allow negative data.
#' @param transform_param Positive exponent (default 0.5) or scale for
#'   asinh(x / scale) (default 0.05). Omit for identity and sqrt.
#' @param breaks Increasing original-unit ticks within limits.
#' @param no_analogue_mask,no_analogue_colour Aligned binary display mask and
#'   opaque colour for flagged finite cells. Missing data stay unpainted.
#' @param frame_locked_colorbar Align the bar to both panel edges. Set FALSE
#'   for the fixed-width legacy guide.
#' @param tick_exponent Optional integer power of ten for the legend. Divide
#'   original breaks by this factor for display at up to two decimal places.
#'   The title gives the multiplier. NULL retains the original labels.
#' @param barwidth_mm,barheight_mm Legacy length and thickness of the horizontal bottom
#'   colorbar in millimetres (defaults `84` and `5.6`).
#'
#' @return An object of class `"biodiv_map"` with `$plot` (`ggplot`),
#'   `$composite`, `$family = "continuous"`, and `$source_raster`.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Crameri, F., Shephard, G. E. & Heron, P. J. (2020). The misuse of colour in
#' science communication. *Nature Communications*, 11(1), 5444.
#' <https://doi.org/10.1038/s41467-020-19160-7>. (Base R HCL `"Batlow"`
#' approximation via `grDevices::hcl.colors()`.)
#' @examples
#' r <- terra::rast(nrows = 12L, ncols = 12L,
#'                  xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
#'                  crs = "EPSG:3035")
#' terra::values(r) <- seq(1, 20, length.out = 144L)
#' mp <- biodiv_map_continuous(r, title = "Synthetic richness",
#'                             scalebar = FALSE, north_arrow = FALSE,
#'                             transform = "sqrt", n_threads = 1L)
#' biodiv_verify_map(mp)$pass
#' @export
biodiv_map_continuous <- function(raster,
                                  title = "",
                                  relief = NULL,
                                  palette = "batlow",
                                  limits = NULL,
                                  overlay_alpha = 0.80,
                                  legend_title = NULL,
                                  subtitle = "",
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
                                  furniture_loc = "auto",
                                  font_family = "sans",
                                  n_threads = 1L,
                                  barwidth_mm = 84,
                                  barheight_mm = 5.6,
                                  dem = NULL, land_mask = NULL, bathy_raster = NULL,
                                  sea_style = NULL, relief_style = "gray_hillshade",
                                  strict = FALSE, transform = "identity",
                                  transform_param = NULL, breaks = NULL,
                                  no_analogue_mask = NULL, no_analogue_colour = NOAN_GREY,
                                  frame_locked_colorbar = TRUE, tick_exponent = NULL) {
  locator_loc <- match.arg(locator_loc)
  relief <- .frel_thematic(relief, dem, land_mask, bathy_raster, sea_style,
                           relief_style, strict, waterlines, n_threads, raster)
  known_cont <- c("batlow", "spectral_diverging", "hypso_swiss", "bathy_deep")
  pal_hex <- if (length(palette) == 1L && palette %in% known_cont) {
    biodiv_palette(palette, 256L)
  } else if (length(palette) <= 32L) {
    .frel_cache_get_or_set(
      paste0("ramp:", paste(palette, collapse = "|"), ":256:Lab"),
      function() grDevices::colorRampPalette(palette, space = "Lab")(256L)
    )
  } else {
    grDevices::colorRampPalette(palette, space = "Lab")(256L)
  }

  original <- terra::values(raster[[1]], mat = FALSE)
  scale <- .frel_scale(original, limits, transform, transform_param, breaks, frame_locked_colorbar)
  if ((!is.null(no_analogue_mask) || scale$type != "identity") &&
      !is.null(relief) && !.frel_same_grid(relief$template, raster)) {
    stop("Use the analytical grid for transformed or masked maps.")
  }
  display <- if (scale$type == "identity") raster else terra::setValues(terra::rast(raster[[1]]), scale$display)
  scale$display <- NULL
  comp <- biodiv_composite_native(
    relief = relief, overlay = display, palette = pal_hex,
    limits = scale$span, overlay_alpha = overlay_alpha,
    categorical = FALSE, n_threads = n_threads
  )
  if (scale$type != "identity") comp$overlay_vals <- as.numeric(original)
  comp$limits <- scale$limits
  comp <- .frel_no_analogue(comp, raster, no_analogue_mask, no_analogue_colour)

  e <- comp$ext
  leg_ttl <- if (is.null(legend_title)) title else legend_title
  if (!is.null(tick_exponent)) {
    ticks <- .frel_ticks(scale$breaks, tick_exponent)
    scale$tick_labels <- ticks$labels
    leg_ttl <- paste0(leg_ttl, ticks$suffix)
  }
  cx <- 0.5 * (e["xmin"] + e["xmax"]); cy <- 0.5 * (e["ymin"] + e["ymax"])
  leg_df <- data.frame(x = c(cx, cx), y = c(cy, cy), val = scale$span)

  .data <- ggplot2::.data
  leg_layer <- ggplot2::geom_point(
    data = leg_df,
    ggplot2::aes(x = .data[["x"]], y = .data[["y"]], colour = .data[["val"]]),
    alpha = 0, size = 0.01, na.rm = TRUE
  )
  leg_scale <- ggplot2::scale_colour_gradientn(
    colours = pal_hex, limits = scale$span, name = leg_ttl,
    breaks = scale$span[1] + scale$positions * diff(scale$span),
    labels = if (is.null(tick_exponent)) scale$breaks else scale$tick_labels,
    guide = ggplot2::guide_colorbar(
      direction = "horizontal", title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(barwidth_mm, "mm"), barheight = grid::unit(barheight_mm, "mm"),
      frame.colour = "#0F172A", frame.linewidth = 0.55, ticks.colour = "#0F172A"
    )
  )
  leg_th <- ggplot2::theme(
    legend.title  = ggplot2::element_text(face = "bold", size = 10.6, colour = "#111111", margin = ggplot2::margin(b = 3)),
    legend.text   = ggplot2::element_text(size = 9.5, colour = "#111111"),
    legend.margin = ggplot2::margin(t = 5)
  )

  p <- .fb_compose_map_ggplot(
    comp = comp, legend_layer = if (!frame_locked_colorbar) leg_layer,
    legend_scale = if (!frame_locked_colorbar) leg_scale,
    title = title, subtitle = subtitle, relief = relief,
    boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
    waterlines = waterlines, waterline_km = waterline_km,
    place_labels = place_labels, locator_inset = locator_inset,
    locator_loc = locator_loc, scalebar = scalebar, north_arrow = north_arrow,
    graticule = graticule, furniture_loc = furniture_loc,
    font_family = font_family, legend_theme = leg_th
  )

  if (frame_locked_colorbar) {
    bar <- .frel_bar(scale, pal_hex, leg_ttl, font_family, barheight_mm, comp$no_analogue_colour)
    p <- .frel_panels(p, bar)
  }
  mp_out <- structure(
    list(plot = p, composite = comp, family = "continuous", source_raster = raster,
         relief = relief, scale = scale),
    class = "biodiv_map"
  )
  attr(mp_out, "esmverse_meta") <- list(
    schema        = "esmverse_meta_v1",
    package       = "fastrelief",
    pkg_version   = as.character(utils::packageVersion("fastrelief")),
    function_name = "biodiv_map_continuous",
    family        = "continuous",
    relief_style  = if (!is.null(relief)) relief$relief_style else NA_character_,
    palette_name  = if (length(palette) == 1L && palette %in% known_cont) palette else "custom"
  )
  mp_out
}

#' Categorical Biodiversity Map Over C++17 `nativeRaster` Relief
#'
#' @param raster Single-layer integer/categorical `terra::SpatRaster`.
#' @param class_codes Numeric vector of raster class codes to paint (omitted
#'   codes such as `0` Unoccupied remain transparent over terrain relief!).
#' @param class_labels Character vector of legend labels matching `class_codes`.
#' @param class_colours Character vector of hex colors matching `class_codes`.
#' @param title Map title.
#' @param relief Optional `"biodiv_relief"` object.
#' @param overlay_alpha Overlay opacity (default `0.82`).
#' @param legend_title Optional legend heading.
#' @param subtitle Optional subtitle.
#' @param boundary,overlay_polys,rivers Optional vector overlays.
#' @param waterlines,waterline_km,place_labels,locator_inset,locator_loc Optional
#'   coastal waterlines, haloed labels, and corner overview locator inset (see
#'   [biodiv_map_continuous()]).
#' @param dem,land_mask,bathy_raster,sea_style,relief_style,strict Thematic base and
#'   coverage controls as in [biodiv_map_continuous()].
#' @param reserved_corner Corner occupied by the bivariate legend, if present.
#' @param scalebar,north_arrow,graticule,furniture_loc,font_family,n_threads Map furniture,
#'   optional degree/coordinate graticule frame, and threading options.
#'
#' @return An object of class `"biodiv_map"`.
#' @references
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Imhof, E. (1982). *Cartographic Relief Presentation*. Walter de Gruyter.
#' <https://doi.org/10.1515/9783110844016>.
#' @examples
#' r <- terra::rast(nrows = 12L, ncols = 12L,
#'                  xmin = 0, xmax = 12000, ymin = 0, ymax = 12000,
#'                  crs = "EPSG:3035")
#' terra::values(r) <- rep(1:2, length.out = 144L)
#' mp <- biodiv_map_categorical(r, class_codes = 1:2,
#'                              class_labels = c("Low", "High"),
#'                              class_colours = c("#D55E00", "#0072B2"),
#'                              scalebar = FALSE, north_arrow = FALSE,
#'                              n_threads = 1L)
#' biodiv_verify_map(mp)$pass
#' @export
biodiv_map_categorical <- function(raster,
                                   class_codes,
                                   class_labels,
                                   class_colours,
                                   title = "",
                                   relief = NULL,
                                   overlay_alpha = 0.82,
                                   legend_title = NULL,
                                   subtitle = "",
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
                                   furniture_loc = "auto",
                                   font_family = "sans",
                                   n_threads = 1L,
                                   dem = NULL, land_mask = NULL, bathy_raster = NULL,
                                  sea_style = NULL, relief_style = "gray_hillshade",
                                  strict = FALSE, reserved_corner = NULL) {
  locator_loc <- match.arg(locator_loc)
  relief <- .frel_thematic(relief, dem, land_mask, bathy_raster, sea_style,
                           relief_style, strict, waterlines, n_threads, raster)
  if (length(class_codes) != length(class_labels) || length(class_codes) != length(class_colours)) {
    stop("`class_codes`, `class_labels`, and `class_colours` must have identical lengths.", call. = FALSE)
  }

  comp <- biodiv_composite_native(
    relief = relief, overlay = raster, palette = unname(class_colours),
    overlay_alpha = overlay_alpha, categorical = TRUE,
    class_codes = as.numeric(class_codes), n_threads = n_threads
  )

  e <- comp$ext
  cx <- 0.5 * (e["xmin"] + e["xmax"]); cy <- 0.5 * (e["ymin"] + e["ymax"])
  leg_df <- data.frame(
    x = rep(cx, length(class_labels)),
    y = rep(cy, length(class_labels)),
    cls = factor(class_labels, levels = class_labels)
  )
  if (!is.null(locator_inset) && locator_loc %in% reserved_corner) stop("Insets cannot share a corner.")
  comp$reserved_corner <- reserved_corner
  col_map <- stats::setNames(unname(class_colours), class_labels)

  .data <- ggplot2::.data
  leg_layer <- ggplot2::geom_point(
    data = leg_df,
    ggplot2::aes(x = .data[["x"]], y = .data[["y"]], fill = .data[["cls"]]),
    shape = 22, size = 0.01, alpha = 0, show.legend = TRUE
  )
  leg_scale <- ggplot2::scale_fill_manual(
    values = col_map, drop = FALSE, name = legend_title,
    guide = ggplot2::guide_legend(
      nrow = if (length(class_labels) <= 3L) 1L else 2L,
      byrow = TRUE,
      override.aes = list(alpha = 1, size = 5.0, colour = "#333333", stroke = 0.35)
    )
  )
  leg_th <- ggplot2::theme(
    legend.title    = ggplot2::element_text(face = "bold", size = 10.4, colour = "#111111"),
    legend.text     = ggplot2::element_text(size = 9.4, colour = "#111111"),
    legend.key.size = grid::unit(5.2, "mm"),
    legend.margin   = ggplot2::margin(t = 5)
  )

  p <- .fb_compose_map_ggplot(
    comp = comp, legend_layer = leg_layer, legend_scale = leg_scale,
    title = title, subtitle = subtitle, relief = relief,
    boundary = boundary, overlay_polys = overlay_polys, rivers = rivers,
    waterlines = waterlines, waterline_km = waterline_km,
    place_labels = place_labels, locator_inset = locator_inset,
    locator_loc = locator_loc, scalebar = scalebar, north_arrow = north_arrow,
    graticule = graticule, furniture_loc = furniture_loc,
    font_family = font_family, legend_theme = leg_th
  )

  mp_out <- structure(
    list(plot = p, composite = comp, family = "categorical", source_raster = raster, relief = relief),
    class = "biodiv_map"
  )
  attr(mp_out, "esmverse_meta") <- list(
    schema        = "esmverse_meta_v1",
    package       = "fastrelief",
    pkg_version   = as.character(utils::packageVersion("fastrelief")),
    function_name = "biodiv_map_categorical",
    family        = "categorical",
    relief_style  = if (!is.null(relief)) relief$relief_style else NA_character_,
    palette_name  = "custom"
  )
  mp_out
}

#' Convenience Map Wrapper for CANAPE Results Over Relief
#'
#' Paints codes `1..5` (`Not significant`, `Neo-endemism`, `Paleo-endemism`,
#' `Mixed endemism`, `Super-endemism`) using `biodiv_palette("canape_okabe")`
#' (derived from Okabe & Ito, 2008 and `canaper` with two local substitutions)
#' or a user-supplied length-5 hex vector, leaving code `0` (`Unoccupied`)
#' unpainted over terrain relief.
#'
#' @param canape_obj A `"biodiv_canape"` object with `$raster`, or a single-layer
#'   CANAPE `SpatRaster` (codes `0..5`).
#' @param title,subtitle Optional map title and subtitle.
#' @param relief Optional `"biodiv_relief"` object.
#' @param palette Optional length-5 character vector of hex colours (default
#'   `NULL` uses `biodiv_palette("canape_okabe")`).
#' @param ... Additional arguments forwarded to [biodiv_map_categorical()].
#' @return A `"biodiv_map"` object carrying `esmverse_meta_v1`.
#' @references
#' Mishler, B. D., Knerr, N., González-Orozco, C. E., Thornhill, A. H., Laffan,
#' S. W. & Miller, J. T. (2014). Phylogenetic measures of biodiversity and
#' neo- and paleo-endemism in Australian *Acacia*. *Nature Communications*,
#' 5(1), 4473. <https://doi.org/10.1038/ncomms5473>.
#'
#' Nitta, J. H., Laffan, S. W., Mishler, B. D. & Iwasaki, W. (2023). canaper:
#' Categorical analysis of neo- and paleo-endemism in R. *Ecography*, 2023(9),
#' e06638. <https://doi.org/10.1111/ecog.06638>.
#' @export
biodiv_map_canape <- function(canape_obj, title = "", relief = NULL, ..., subtitle = "", palette = NULL) {
  r <- if (inherits(canape_obj, "biodiv_canape")) canape_obj$raster else canape_obj
  if (is.null(r)) stop("Pass a CANAPE `SpatRaster` or call `biodiv_canape(..., as_raster = TRUE)`.", call. = FALSE)
  pal_def <- biodiv_palette("canape_okabe")
  pal_use <- if (is.null(palette)) {
    pal_def
  } else {
    if (!is.character(palette) || length(palette) != 5L) {
      stop("`palette` must be NULL or a length-5 character vector of hex colours.", call. = FALSE)
    }
    if (is.null(names(palette))) stats::setNames(palette, names(pal_def)) else palette
  }
  mp <- biodiv_map_categorical(
    raster        = r,
    class_codes   = 1:5,
    class_labels  = names(pal_use),
    class_colours = unname(pal_use),
    title         = title,
    subtitle      = subtitle,
    relief        = relief,
    ...
  )
  mp$family <- "canape"
  attr(mp, "esmverse_meta") <- list(
    schema        = "esmverse_meta_v1",
    package       = "fastrelief",
    pkg_version   = as.character(utils::packageVersion("fastrelief")),
    function_name = "biodiv_map_canape",
    family        = "canape",
    relief_style  = if (!is.null(mp$relief)) mp$relief$relief_style else NA_character_,
    palette_name  = if (is.null(palette)) "canape_okabe" else "custom",
    source_class  = class(canape_obj)[1L]
  )
  mp
}

#' Convenience Map Wrapper for 7-Class Spatio-Temporal \eqn{G_i^*} Transitions
#'
#' @param trans_obj Output of `fastbiodiv::biodiv_gstar_transitions()` with `$raster`, or a
#'   single-layer `SpatRaster` (codes `1..7`).
#' @param title,subtitle Optional map title and subtitle.
#' @param relief Optional `"biodiv_relief"` object.
#' @param palette Optional length-7 character vector of hex colours (default
#'   `NULL` uses `biodiv_palette("gstar_7class")`).
#' @param ... Additional arguments forwarded to [biodiv_map_categorical()].
#' @return A `"biodiv_map"` object carrying `esmverse_meta_v1`.
#' @references
#' Ord, J. K. & Getis, A. (1995). Local spatial autocorrelation statistics:
#' distributional issues and an application. *Geographical Analysis*, 27(4),
#' 286-306. <https://doi.org/10.1111/j.1538-4632.1995.tb00912.x>.
#' @export
biodiv_map_gstar <- function(trans_obj, title = "", relief = NULL, ..., subtitle = "", palette = NULL) {
  r <- if (is.list(trans_obj) && !inherits(trans_obj, "SpatRaster")) trans_obj$raster else trans_obj
  if (is.null(r)) stop("Pass a transition `SpatRaster` or call `biodiv_gstar_transitions(..., as_raster = TRUE)`.", call. = FALSE)
  pal_def <- biodiv_palette("gstar_7class")
  pal_use <- if (is.null(palette)) {
    pal_def
  } else {
    if (!is.character(palette) || length(palette) != 7L) {
      stop("`palette` must be NULL or a length-7 character vector of hex colours.", call. = FALSE)
    }
    if (is.null(names(palette))) stats::setNames(palette, names(pal_def)) else palette
  }
  mp <- biodiv_map_categorical(
    raster        = r,
    class_codes   = 1:7,
    class_labels  = names(pal_use),
    class_colours = unname(pal_use),
    title         = title,
    subtitle      = subtitle,
    relief        = relief,
    ...
  )
  mp$family <- "gstar"
  attr(mp, "esmverse_meta") <- list(
    schema        = "esmverse_meta_v1",
    package       = "fastrelief",
    pkg_version   = as.character(utils::packageVersion("fastrelief")),
    function_name = "biodiv_map_gstar",
    family        = "gstar",
    relief_style  = if (!is.null(mp$relief)) mp$relief$relief_style else NA_character_,
    palette_name  = if (is.null(palette)) "gstar_7class" else "custom",
    source_class  = class(trans_obj)[1L]
  )
  mp
}

# Internal helper: build a 3x3 square bivariate legend grob
.fb_bivariate_legend_grob <- function(palette, xlab = "X", ylab = "Y", font_family = "sans") {
  pal9 <- unname(palette[seq_len(9L)])
  df_leg <- data.frame(
    bx  = rep(1:3, times = 3L),
    by  = rep(1:3, each  = 3L),
    col = pal9,
    stringsAsFactors = FALSE
  )
  max_ch <- max(nchar(xlab), nchar(ylab))
  lbl_sz <- if (max_ch > 18L) 1.95 else if (max_ch > 12L) 2.25 else 2.55
  .data <- ggplot2::.data
  p_leg <- ggplot2::ggplot(df_leg, ggplot2::aes(x = .data[["bx"]], y = .data[["by"]], fill = .data[["col"]])) +
    ggplot2::geom_tile(colour = "#FFFFFF", linewidth = 0.35) +
    ggplot2::scale_fill_identity() +
    ggplot2::annotate("segment", x = 0.55, xend = 3.45, y = 0.32, yend = 0.32,
                      colour = "#1A1A1A", linewidth = 0.35,
                      arrow = grid::arrow(length = grid::unit(1.2, "mm"), type = "closed")) +
    ggplot2::annotate("segment", x = 0.32, xend = 0.32, y = 0.55, yend = 3.45,
                      colour = "#1A1A1A", linewidth = 0.35,
                      arrow = grid::arrow(length = grid::unit(1.2, "mm"), type = "closed")) +
    ggplot2::annotate("text", x = 2.0, y = -0.05, label = xlab,
                      size = lbl_sz, fontface = "bold", family = font_family, colour = "#111111", vjust = 1) +
    ggplot2::annotate("text", x = -0.08, y = 2.0, label = ylab, angle = 90,
                      size = lbl_sz, fontface = "bold", family = font_family, colour = "#111111", vjust = 0) +
    ggplot2::coord_equal(xlim = c(-0.72, 3.68), ylim = c(-0.72, 3.68), clip = "on", expand = FALSE) +
    ggplot2::theme_void(base_family = font_family) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "#FFFFFF", colour = "#2B2B2B", linewidth = 0.35),
      plot.margin     = ggplot2::margin(3, 3, 3, 3)
    )
  .fb_ggplot_grob_quiet(p_leg)
}

#' 3x3 Bivariate Choropleth Map Over Relief
#'
#' Uses paired finite cells, type-7 quantiles and right-closed intervals including
#' the minimum. Non-unique breaks stop rendering. The first variable varies
#' horizontally and the second vertically. Breaks and axes are in `$classification`.
#' Bins two continuous rasters (`r_x`, `r_y`) into tertiles (`1..3` x `1..3`)
#' and renders their 9-class bivariate spatial overlay over C++17 `nativeRaster`
#' relief with an embedded crisp 3x3 square bivariate color-matrix legend inset.
#'
#' @param r_x,r_y Aligned single-layer continuous `terra::SpatRaster` layers.
#' @param xlab,ylab Short axis labels for the two variables.
#' @param title,subtitle Optional map title and subtitle.
#' @param relief Optional `"biodiv_relief"` object.
#' @param palette Named length-9 vector of hex colors (default
#'   `biodiv_palette("bivariate_3x3")`).
#' @param legend_loc Corner for the embedded 3x3 square bivariate legend inset:
#'   `"br"` (default, avoids bottom-left scalebar), `"bl"`, `"tr"`, `"tl"`, or
#'   `"none"`.
#' @param legend_frac Fraction of map width occupied by the 3x3 legend inset
#'   (default `0.26`).
#' @param font_family Typography family (default `"sans"`).
#' @param ... Additional arguments forwarded to [biodiv_map_categorical()].
#' @return A `"biodiv_map"` object.
#' @references
#' Stevens, J. (2015). Bivariate choropleth maps: a how-to guide.
#'
#' Prener, C., Grossenbacher, T. & Zehr, A. (2025). *biscale: Tools and
#' Palettes for Bivariate Thematic Mapping*. R package version 1.1.0.
#' <https://doi.org/10.32614/CRAN.package.biscale>. (Precedent for `"1-1"`..`"3-3"`
#' key naming and `DkBlue` colour stops; `biodiv_map_bivariate()` implements
#' its own paired-cell type-7 tercile classifier.)
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @export
biodiv_map_bivariate <- function(r_x, r_y, xlab = "X", ylab = "Y", title = "",
                                 relief = NULL, palette = biodiv_palette("bivariate_3x3"),
                                 legend_loc = c("br", "bl", "tr", "tl", "none"),
                                 legend_frac = 0.26,
                                 font_family = "sans", ..., subtitle = "") {
  legend_loc <- match.arg(legend_loc)
  if (terra::nlyr(r_x) != 1L || !.frel_same_grid(r_x, r_y)) stop("Both rasters must share one grid.")
  if (length(palette) != 9L) stop("Supply nine bivariate colours.")
  keys <- paste(rep(1:3, 3), rep(1:3, each = 3), sep = "-")
  if (!is.null(names(palette))) {
    if (!setequal(keys, names(palette))) stop("Use x-y keys from 1-1 to 3-3.")
    palette <- palette[keys]
  }
  if (!is.numeric(legend_frac) || length(legend_frac) != 1L || !is.finite(legend_frac) ||
      legend_frac <= 0 || legend_frac > .5) stop("Invalid legend_frac.")
  vx <- as.numeric(terra::values(r_x[[1L]], mat = FALSE))
  vy <- as.numeric(terra::values(r_y[[1L]], mat = FALSE))
  ok <- is.finite(vx) & is.finite(vy)
  terciles <- function(v) {
    q <- stats::quantile(v[ok], (0:3) / 3, names = FALSE, type = 7)
    if (anyNA(q) || any(diff(q) <= 0)) stop("Non-unique terciles on paired finite cells.")
    q
  }
  qx <- terciles(vx)
  qy <- terciles(vy)
  code <- rep(NA_integer_, length(vx))
  bx <- cut(vx[ok], qx, include.lowest = TRUE, labels = FALSE)
  by <- cut(vy[ok], qy, include.lowest = TRUE, labels = FALSE)
  code[ok] <- (by - 1L) * 3L + bx
  r_biv <- terra::rast(r_x[[1L]])
  terra::values(r_biv) <- code
  lbls <- paste0("B", 1:9)
  mp <- biodiv_map_categorical(
    raster        = r_biv,
    class_codes   = 1:9,
    class_labels  = lbls,
    reserved_corner = if (legend_loc != "none") legend_loc,
    class_colours = unname(palette[seq_len(9L)]),
    title         = title,
    subtitle      = subtitle,
    relief        = relief,
    font_family   = font_family,
    ...
  )
  # Replace cluttered 9-swatch bar with true 3x3 square bivariate corner legend inset!
  mp$plot <- mp$plot + ggplot2::theme(legend.position = "none")
  if (legend_loc != "none") {
    e <- mp$composite$ext
    xmin <- unname(e["xmin"]); xmax <- unname(e["xmax"])
    ymin <- unname(e["ymin"]); ymax <- unname(e["ymax"])
    dx <- xmax - xmin; dy <- ymax - ymin
    w_leg <- as.numeric(legend_frac) * dx
    # Account for cos(placement_lat) visual aspect ratio on lon/lat maps so box hugs a crisp 1:1 square
    is_ll <- nzchar(mp$composite$crs) && isTRUE(sf::st_is_longlat(sf::st_crs(mp$composite$crs)))
    leg_lat <- if (legend_loc %in% c("bl", "br")) ymin + 0.12 * dy else ymax - 0.12 * dy
    leg_lat <- max(-89.9, min(89.9, leg_lat))
    lat_scale <- if (is_ll) max(0.15, cos(leg_lat * pi / 180.0)) else 1.0
    h_leg <- w_leg * lat_scale
    if (h_leg > 0.34 * dy) { h_leg <- 0.34 * dy; w_leg <- h_leg / lat_scale }
    pad_x <- 0.025 * dx; pad_y <- 0.025 * dy
    lx0 <- if (legend_loc %in% c("tl", "bl")) xmin + pad_x else xmax - pad_x - w_leg
    ly0 <- if (legend_loc %in% c("bl", "br")) ymin + pad_y else ymax - pad_y - h_leg
    g_leg <- .fb_bivariate_legend_grob(palette, xlab = xlab, ylab = ylab, font_family = font_family)
    mp$plot <- mp$plot + ggplot2::annotation_custom(
      grob = grid::grobTree(g_leg, name = "fastrelief-bivariate"), xmin = lx0, xmax = lx0 + w_leg, ymin = ly0, ymax = ly0 + h_leg
    )
    mp$legend_grob <- g_leg
    mp$legend_extent <- c(lx0, lx0 + w_leg, ly0, ly0 + h_leg)
  }
  mp$classification <- list(x = qx, y = qy, n = sum(ok), axes = c(xlab, ylab),
                            ties = "right-closed, include minimum", palette = palette)
  mp$family <- "bivariate"
  attr(mp, "esmverse_meta") <- list(
    schema        = "esmverse_meta_v1",
    package       = "fastrelief",
    pkg_version   = as.character(utils::packageVersion("fastrelief")),
    function_name = "biodiv_map_bivariate",
    family        = "bivariate",
    relief_style  = if (!is.null(mp$relief)) mp$relief$relief_style else NA_character_,
    palette_name  = if (identical(unname(palette), unname(biodiv_palette("bivariate_3x3")))) "bivariate_3x3" else "custom"
  )
  mp
}

#' Cartographic Pixel-Integrity Verification (`biodiv_verify_map`)
#'
#' Verifies that a `"biodiv_map"` preserves valid `nativeRaster` dimensions,
#' packs every output pixel with opaque `alpha = 255` (`[-16777216L, -1L]`),
#' carries a structurally consistent `$source_raster` when present, matches
#' expected painted and unpainted pixel counts, and leaves 100% of `NA` or
#' uncoded overlay cells byte-for-byte identical to the underlying terrain
#' relief RGB bytes (packed with opaque final `alpha = 255`).
#'
#' @param map_obj A `"biodiv_map"` object.
#' @return A list of logical/integer QA verification receipts (`pass`,
#'   `native_valid`, `na_cells_unpainted`, `n_painted`, `n_na_unpainted`, `dims`).
#' @references
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#' @export
biodiv_verify_map <- function(map_obj) {
  if (!inherits(map_obj, "biodiv_map")) stop("`map_obj` must be a `biodiv_map` object.", call. = FALSE)
  cobj <- map_obj$composite
  if (!is.list(cobj)) {
    return(list(pass = FALSE, native_valid = FALSE, na_cells_unpainted = FALSE,
                n_painted = NA_integer_, n_na_unpainted = NA_integer_, dims = c(NA_integer_, NA_integer_)))
  }
  H <- cobj$nrow
  W <- cobj$ncol
  dims_ok <- is.numeric(H) && length(H) == 1L && is.finite(H) && H >= 1 &&
             is.numeric(W) && length(W) == 1L && is.finite(W) && W >= 1
  N_px <- if (dims_ok) as.numeric(H) * as.numeric(W) else NA_real_

  nat <- cobj$native
  nat_ok <- dims_ok &&
            inherits(nat, "nativeRaster") &&
            identical(typeof(nat), "integer") &&
            identical(dim(nat), c(as.integer(H), as.integer(W))) &&
            identical(attr(nat, "channels"), 4L) &&
            as.numeric(length(nat)) == N_px
  if (nat_ok) {
    nat_v <- as.integer(nat)
    # Exact bijection for opaque packed ABGR RGBA (alpha == 255 iff value in [-16777216L, -1L])
    if (anyNA(nat_v) || any(nat_v >= 0L) || any(nat_v < -16777216L)) {
      nat_ok <- FALSE
    }
  } else {
    nat_v <- integer(0)
  }

  ov <- cobj$overlay_vals
  n_ov <- as.numeric(length(ov))
  has_src <- !is.null(map_obj$source_raster)
  src_ok <- TRUE
  if (has_src) {
    src <- map_obj$source_raster
    src_ok <- dims_ok && inherits(src, "SpatRaster") && terra::nlyr(src) >= 1L && terra::ncell(src) >= 1
    if (src_ok) {
      if (is.null(map_obj$relief)) {
        src_ok <- (terra::nrow(src) == as.integer(H)) && (terra::ncol(src) == as.integer(W))
      } else if (inherits(map_obj$relief$template, "SpatRaster") &&
                 terra::same.crs(src, map_obj$relief$template) &&
                 is.numeric(cobj$ext) && length(cobj$ext) == 4L && all(is.finite(cobj$ext))) {
        c_ext <- terra::ext(cobj$ext[1L], cobj$ext[2L], cobj$ext[3L], cobj$ext[4L])
        src_ok <- isTRUE(terra::relate(terra::ext(src), c_ext, "intersects"))
      }
    }
  }
  counts_ok <- FALSE
  unpainted_idx <- integer(0)

  if (dims_ok && src_ok && n_ov == N_px) {
    n_lut <- length(cobj$palette)
    if (isTRUE(cobj$categorical)) {
      cc <- as.numeric(cobj$class_codes)
      cc_valid <- cc[seq_len(min(length(cc), n_lut))]
      painted_mask <- rep(FALSE, length(ov))
      fin_idx <- which(is.finite(ov))
      if (length(fin_idx) > 0L && length(cc_valid) > 0L) {
        ov_f <- ov[fin_idx]
        hit <- rep(FALSE, length(ov_f))
        for (cv in cc_valid) {
          if (is.finite(cv)) hit <- hit | (abs(ov_f - cv) <= 1e-9)
        }
        painted_mask[fin_idx] <- hit
      }
    } else {
      painted_mask <- is.finite(ov) & (n_lut > 0L)
    }
    exp_paint <- as.numeric(sum(painted_mask))
    exp_na <- N_px - exp_paint
    counts_ok <- is.numeric(cobj$n_painted) && length(cobj$n_painted) == 1L && is.finite(cobj$n_painted) &&
                 is.numeric(cobj$n_na_unpainted) && length(cobj$n_na_unpainted) == 1L && is.finite(cobj$n_na_unpainted) &&
                 (as.numeric(cobj$n_painted) == exp_paint) &&
                 (as.numeric(cobj$n_na_unpainted) == exp_na)
    unpainted_idx <- which(!painted_mask)
  } else if (dims_ok && n_ov == 0 && !has_src) {
    counts_ok <- is.numeric(cobj$n_painted) && length(cobj$n_painted) == 1L && as.numeric(cobj$n_painted) == 0 &&
                 is.numeric(cobj$n_na_unpainted) && length(cobj$n_na_unpainted) == 1L && as.numeric(cobj$n_na_unpainted) == 0
    unpainted_idx <- seq_len(length(nat_v))
  }

  pixels_ok <- FALSE
  if (nat_ok && counts_ok) {
    if (length(unpainted_idx) == 0L) {
      pixels_ok <- TRUE
    } else if (is.raw(cobj$base_rgb) && as.numeric(length(cobj$base_rgb)) == N_px * 3) {
      brgb <- cobj$base_rgb
      pixels_ok <- TRUE
      chunk_sz <- 500000L
      n_unp <- length(unpainted_idx)
      for (st in seq.int(1L, n_unp, by = chunk_sz)) {
        en <- min(n_unp, st + chunk_sz - 1L)
        idx <- unpainted_idx[st:en]
        o <- (idx - 1L) * 3L
        r_b <- as.integer(brgb[o + 1L])
        g_b <- as.integer(brgb[o + 2L])
        b_b <- as.integer(brgb[o + 3L])
        exp_px <- r_b + 256L * g_b + 65536L * b_b - 16777216L
        if (!identical(nat_v[idx], exp_px)) {
          pixels_ok <- FALSE
          break
        }
      }
    }
  }

  na_ok <- counts_ok && pixels_ok
  list(
    pass               = nat_ok && na_ok,
    native_valid       = nat_ok,
    na_cells_unpainted = na_ok,
    n_painted          = cobj$n_painted,
    n_na_unpainted     = cobj$n_na_unpainted,
    dims               = c(cobj$nrow, cobj$ncol)
  )
}

#' @export
print.biodiv_relief <- function(x, ...) {
  cat(sprintf("<biodiv_relief> %d x %d px | relief='%s' | sea='%s' | lonlat=%s\n",
              x$nrow, x$ncol, x$relief_style, x$sea_style, x$is_lonlat))
  invisible(x)
}

#' @export
summary.biodiv_relief <- function(object, ...) {
  e <- object$ext
  data.frame(
    nrow             = as.integer(object$nrow)[1L],
    ncol             = as.integer(object$ncol)[1L],
    relief_style     = as.character(object$relief_style)[1L],
    sea_style        = as.character(object$sea_style)[1L],
    is_lonlat        = isTRUE(object$is_lonlat),
    baked_waterlines = isTRUE(object$baked_waterlines),
    xmin             = unname(as.numeric(e["xmin"])),
    xmax             = unname(as.numeric(e["xmax"])),
    ymin             = unname(as.numeric(e["ymin"])),
    ymax             = unname(as.numeric(e["ymax"])),
    stringsAsFactors = FALSE
  )
}

#' @export
print.biodiv_map <- function(x, ...) {
  print(x$plot)
  invisible(x)
}

#' @export
summary.biodiv_map <- function(object, ...) {
  cobj <- object$composite
  lims <- if (!is.null(cobj$limits) && length(cobj$limits) >= 2L) as.numeric(cobj$limits[1:2]) else c(NA_real_, NA_real_)
  data.frame(
    family         = as.character(object$family)[1L],
    nrow           = as.integer(cobj$nrow)[1L],
    ncol           = as.integer(cobj$ncol)[1L],
    categorical    = isTRUE(cobj$categorical),
    n_painted      = as.numeric(cobj$n_painted)[1L],
    n_na_unpainted = as.numeric(cobj$n_na_unpainted)[1L],
    vmin           = lims[1L],
    vmax           = lims[2L],
    stringsAsFactors = FALSE
  )
}

#' 16-Angle Haloed Geographic Place-Name Labels
#'
#' Creates a crisp list of `ggplot2::annotate("text", ...)` layers drawing a
#' soft 16-angle white halo behind each geographic label so mountain peaks,
#' cities, and sea names remain legible over both shaded relief and rich
#' biodiversity overlays.
#'
#' @param labels_df A `data.frame` with columns `x`, `y`, and `label`, plus
#'   optional per-row columns `size`, `fontface`, `colour`, and `angle`.
#' @param ext Optional named numeric extent `c(xmin, xmax, ymin, ymax)` used to
#'   auto-scale halo offset radius cleanly to the map viewport.
#' @param halo_frac Fraction of viewport span used for halo offset (default
#'   `0.0024`).
#' @param halo_colour Halo ink color (default `"#FFFFFF"`).
#' @param halo_alpha Halo opacity per angle (default `0.78`).
#' @param default_size Default text size (default `2.7`).
#' @param default_colour Default ink color (default `"#1C2228"`).
#' @param default_fontface Default fontface (default `"italic"`).
#' @param font_family Typography family (default `"sans"`).
#'
#' @return A list of `ggplot2` annotation layers usable with `+`.
#' @references
#' Imhof, E. (1975). Positioning names on maps. *The American Cartographer*,
#' 2(2), 128-144. <https://doi.org/10.1559/152304075784313304>.
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#'
#' Yu, G. (2026). *shadowtext: Shadow Text for Base Graphics, 'grid' and
#' 'ggplot2'*. R package version 0.2.0.
#' <https://doi.org/10.32614/CRAN.package.shadowtext>. (Prior art for circular
#' multi-angle text halos in `ggplot2`.)
#' @export
biodiv_halo_labels <- function(labels_df,
                               ext = NULL,
                               halo_frac = 0.0024,
                               halo_colour = "#FFFFFF",
                               halo_alpha = 0.78,
                               default_size = 2.7,
                               default_colour = "#1C2228",
                               default_fontface = "italic",
                               font_family = "sans") {
  if (!is.data.frame(labels_df) || !all(c("x", "y", "label") %in% names(labels_df))) {
    stop("`labels_df` must be a data.frame with columns `x`, `y`, `label`.", call. = FALSE)
  }
  if (!is.null(ext)) {
    dx_e <- max(1e-12, unname(ext["xmax"]) - unname(ext["xmin"]))
    dy_e <- max(1e-12, unname(ext["ymax"]) - unname(ext["ymin"]))
    span <- sqrt(dx_e * dy_e)
    rx <- halo_frac * span
    ry <- halo_frac * span
  } else {
    dx_e <- max(1e-6, diff(range(labels_df$x, na.rm = TRUE)))
    dy_e <- max(1e-6, diff(range(labels_df$y, na.rm = TRUE)))
    span <- sqrt(dx_e * dy_e)
    rx <- halo_frac * span
    ry <- halo_frac * span
  }

  sz  <- if ("size"     %in% names(labels_df)) labels_df$size     else rep(default_size, nrow(labels_df))
  ff  <- if ("fontface" %in% names(labels_df)) labels_df$fontface else rep(default_fontface, nrow(labels_df))
  col <- if ("colour"   %in% names(labels_df)) labels_df$colour   else rep(default_colour, nrow(labels_df))
  ang <- if ("angle"    %in% names(labels_df)) labels_df$angle    else rep(0, nrow(labels_df))

  angles <- seq(0, 2 * pi, length.out = 17L)[-17L]
  layers <- vector("list", 17L)
  for (k in seq_along(angles)) {
    layers[[k]] <- ggplot2::annotate(
      "text",
      x = labels_df$x + rx * cos(angles[k]),
      y = labels_df$y + ry * sin(angles[k]),
      label = labels_df$label,
      size = sz, fontface = ff, angle = ang,
      colour = halo_colour, alpha = halo_alpha, family = font_family
    )
  }
  layers[[17L]] <- ggplot2::annotate(
    "text",
    x = labels_df$x, y = labels_df$y,
    label = labels_df$label,
    size = sz, fontface = ff, angle = ang,
    colour = col, family = font_family
  )
  layers
}

#' Build a Clean Corner Overview Locator Inset Grob
#'
#' Renders a minimal cartographic overview inset showing the focal map extent
#' (`focal_ext`) highlighted in red inside a broader geographic context polygon
#' (e.g., regional, national, or continental boundary).
#'
#' @param context_poly Broader geographic context polygon (`sf` or `SpatVector`).
#' @param focal_ext Named numeric vector `c(xmin, xmax, ymin, ymax)` of the
#'   focal study viewport.
#' @param focal_crs CRS string or `sf::st_crs` of `focal_ext`.
#' @param land_fill,sea_fill,box_colour Hex colors for land, sea background,
#'   and focal viewport highlight box.
#' @return A `grid` grob suitable for `ggplot2::annotation_custom()` or the
#'   `locator_inset` argument of [biodiv_map_continuous()].
#' @references
#' Pebesma, E. (2018). Simple Features for R: Standardized support for spatial
#' vector data. *The R Journal*, 10(1), 439-446.
#' <https://doi.org/10.32614/RJ-2018-009>.
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @export
biodiv_locator_inset <- function(context_poly,
                                 focal_ext,
                                 focal_crs = "",
                                 land_fill = "#DAD6CD",
                                 sea_fill = "#D6E5F0",
                                 box_colour = "#9C1C30") {
  ctx <- if (inherits(context_poly, "SpatVector")) sf::st_as_sf(context_poly) else context_poly
  if (!inherits(ctx, "sf") && !inherits(ctx, "sfc")) {
    stop("`context_poly` must be an `sf`, `sfc`, or `SpatVector`.", call. = FALSE)
  }
  bb_box <- sf::st_as_sfc(sf::st_bbox(c(
    xmin = unname(focal_ext["xmin"]), xmax = unname(focal_ext["xmax"]),
    ymin = unname(focal_ext["ymin"]), ymax = unname(focal_ext["ymax"])
  ), crs = if (nzchar(focal_crs)) sf::st_crs(focal_crs) else sf::st_crs(ctx)))

  if (!is.na(sf::st_crs(ctx)) && !is.na(sf::st_crs(bb_box))) {
    bb_box <- sf::st_transform(bb_box, sf::st_crs(ctx))
  }
  ctx_bb <- sf::st_bbox(ctx)
  p_ins <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = ctx, fill = land_fill, colour = "#6E6A63", linewidth = 0.22) +
    ggplot2::geom_sf(data = bb_box, fill = grDevices::adjustcolor(box_colour, alpha.f = 0.18),
                     colour = box_colour, linewidth = 0.55) +
    ggplot2::coord_sf(
      xlim = c(unname(ctx_bb["xmin"]), unname(ctx_bb["xmax"])),
      ylim = c(unname(ctx_bb["ymin"]), unname(ctx_bb["ymax"])),
      expand = TRUE
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = sea_fill, colour = "#2B2B2B", linewidth = 0.45),
      plot.background  = ggplot2::element_rect(fill = NA, colour = NA),
      plot.margin      = ggplot2::margin(0, 0, 0, 0)
    )
  .fb_ggplot_grob_quiet(p_ins)
}

#' Convenience Map Wrapper for Bioregions Over Relief
#'
#' Maps a `"biodiv_bioregions"` object (with `$raster`) onto a hypsometric
#' relief base using `fastbiodiv`'s 3D PCoA RGB biogeographic colours
#' (`$bioregion_colors`; an ESM-verse convention distinct from `phyloregion`'s
#' 2D NMDS polarLUV/HCL colour mapping).
#'
#' @param bioreg_obj A `"biodiv_bioregions"` object computed with
#'   `as_raster = TRUE`.
#' @param title,subtitle Optional map title and subtitle.
#' @param relief Optional `"biodiv_relief"` object.
#' @param ... Additional arguments forwarded to [biodiv_map_categorical()].
#' @return A `"biodiv_map"` object.
#' @references
#' Kreft, H. & Jetz, W. (2010). A framework for delineating biogeographical
#' regions based on species distributions. *Journal of Biogeography*, 37(11),
#' 2029-2053. <https://doi.org/10.1111/j.1365-2699.2010.02375.x>.
#'
#' Daru, B. H., Karunarathne, P. & Schliep, K. (2020). phyloregion: R package
#' for biogeographical regionalization and macroecology. *Methods in Ecology
#' and Evolution*, 11(11), 1483-1491.
#' <https://doi.org/10.1111/2041-210X.13478>. (Upstream biogeographical
#' regionalisation framework; note that `phyloregion` uses 2D NMDS HCL
#' colouring, whereas `fastbiodiv`/`fastrelief` maps 3D PCoA axes to RGB.)
#' @export
biodiv_map_bioregions <- function(bioreg_obj, title = "", relief = NULL, ..., subtitle = "") {
  if (!inherits(bioreg_obj, "biodiv_bioregions") || is.null(bioreg_obj$raster)) {
    stop("Pass a `biodiv_bioregions` object created with `as_raster = TRUE`.", call. = FALSE)
  }
  mp <- biodiv_map_categorical(
    raster        = bioreg_obj$raster,
    class_codes   = seq_len(bioreg_obj$k),
    class_labels  = names(bioreg_obj$bioregion_colors),
    class_colours = unname(bioreg_obj$bioregion_colors),
    title         = title,
    subtitle      = subtitle,
    relief        = relief,
    ...
  )
  mp$family <- "bioregions"
  attr(mp, "esmverse_meta") <- list(
    schema        = "esmverse_meta_v1",
    package       = "fastrelief",
    pkg_version   = as.character(utils::packageVersion("fastrelief")),
    function_name = "biodiv_map_bioregions",
    family        = "bioregions",
    relief_style  = if (!is.null(mp$relief)) mp$relief$relief_style else NA_character_,
    palette_name  = "pcoa_rgb",
    source_class  = "biodiv_bioregions"
  )
  mp
}

#' Multi-Panel Biodiversity Map Grid with Shared Scale & High-DPI Export
#'
#' Arranges a list of `"biodiv_map"` objects, a named list of single-layer
#' `SpatRaster`s, or a multi-layer `SpatRaster` into a multi-panel grid via
#' `patchwork`, with optional automatic shared limits (`common_limits = TRUE`),
#' collected standard `ggplot2` guides (`collect_guides = TRUE`), lowercase
#' panel tags (`a, b, c, d`), and direct high-DPI PNG (`ragg::agg_png()` when
#' installed, otherwise `grDevices::png()`) or Cairo PDF export (retaining the
#' embedded `nativeRaster` map image alongside vector axes and labels).
#'
#' @param x Either a list of `"biodiv_map"` objects, a named list of single-layer
#'   `terra::SpatRaster`s, or a multi-layer `terra::SpatRaster`.
#' @param ncol,nrow Grid dimensions passed to `patchwork::wrap_plots()`.
#' @param common_limits Logical; when `x` supplies rasters, compute global
#'   `c(min, max)` across all panels so colours are strictly comparable across
#'   scenarios or time slices (default `FALSE`).
#' @param collect_guides Logical; collect compatible standard `ggplot2` guides
#'   via `patchwork::wrap_plots(..., guides = "collect")` (default `FALSE`).
#'   Prebuilt frame-locked colour bars (`frame_locked_colorbar = TRUE`) are
#'   embedded inside each panel and are not collected; for raster inputs,
#'   `collect_guides = TRUE` automatically sets `frame_locked_colorbar = FALSE`
#'   unless explicitly overridden.
#' @param tag_levels Panel tag sequence passed to `patchwork::plot_annotation()`
#'   (default `"a"` for `a, b, c, ...`; set `NULL` to omit tags).
#' @param title,subtitle Optional overall figure title and subtitle.
#' @param titles Optional vector with one explicit title per panel.
#' @param relief Optional shared `"biodiv_relief"` object used when `x` supplies
#'   rasters.
#' @param palette Palette forwarded to [biodiv_map_continuous()] when `x`
#'   supplies rasters (default `"batlow"`).
#' @param save_path Optional output file path ending in `.png` (`ragg::agg_png()`
#'   when installed, else `grDevices::png()`) or `.pdf` (Cairo PDF with raster
#'   map panels and vector annotations).
#' @param width_mm,height_mm Export dimensions in millimetres (default
#'   `width_mm = 190`; `height_mm` auto-computed from grid aspect when `NULL`).
#' @param dpi Resolution in DPI for raster exports (default `600L`).
#' @param font_family Typography family (default `"sans"`).
#' @param ... Additional arguments forwarded to [biodiv_map_continuous()] when
#'   `x` supplies rasters.
#'
#' @return A `patchwork` / `ggplot` object (invisibly saving to `save_path` if
#'   supplied).
#' @references
#' Pedersen, T. L. (2025). *patchwork: The Composer of Plots*. R package
#' version 1.3.2. <https://doi.org/10.32614/CRAN.package.patchwork>.
#'
#' Pedersen, T. L. & Shemanarev, M. (2026). *ragg: Graphic Devices Based on
#' AGG*. R package version 1.6.0. <https://doi.org/10.32614/CRAN.package.ragg>.
#'
#' Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
#' Springer International Publishing.
#' <https://doi.org/10.1007/978-3-319-24277-4>.
#' @export
biodiv_map_grid <- function(x,
                            ncol = 2L,
                            nrow = NULL,
                            common_limits = FALSE,
                            collect_guides = FALSE,
                            tag_levels = "a",
                            title = "",
                            subtitle = "",
                            relief = NULL,
                            palette = "batlow",
                            save_path = NULL,
                            width_mm = 190,
                            height_mm = NULL,
                            dpi = 600L,
                            font_family = "sans",
                            ...,
                            titles = NULL) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Package 'patchwork' is required for `biodiv_map_grid()`. Install it with `install.packages('patchwork')`.",
         call. = FALSE)
  }

  # Normalize input to list of ggplot panels
  if (inherits(x, "SpatRaster")) {
    lyrs <- lapply(seq_len(terra::nlyr(x)), function(i) x[[i]])
    names(lyrs) <- names(x)
    x <- lyrs
  }
  if (!is.list(x) || length(x) == 0L) {
    stop("`x` must be a non-empty list of `biodiv_map` objects or `SpatRaster`s.", call. = FALSE)
  }
  if (!is.null(titles) && (!is.character(titles) || anyNA(titles) || length(titles) != length(x))) {
    stop("`titles` must be NULL or one character label per panel.", call. = FALSE)
  }

  is_maps <- all(vapply(x, function(el) inherits(el, "biodiv_map") || inherits(el, "ggplot"), logical(1)))
  if (is_maps) {
    plots <- lapply(x, function(el) if (inherits(el, "biodiv_map")) el$plot else el)
  } else {
    if (!all(vapply(x, inherits, logical(1), "SpatRaster"))) {
      stop("All elements of `x` must be `biodiv_map`/`ggplot` objects or `SpatRaster`s.", call. = FALSE)
    }
    shared_lim <- NULL
    if (isTRUE(common_limits)) {
      g_min <- Inf
      g_max <- -Inf
      any_fin <- FALSE
      for (r in x) {
        rr <- .frel_raster_finite_range(r[[1L]])
        if (!is.null(rr)) {
          g_min <- min(g_min, rr[1L])
          g_max <- max(g_max, rr[2L])
          any_fin <- TRUE
        }
      }
      if (any_fin) shared_lim <- c(g_min, g_max)
    }
    # Pre-align shared sf overlays (and shared locator inset grob) once across all panels
    dots <- list(...)
    grid_crs <- if (!is.null(relief) && inherits(relief, "biodiv_relief")) {
      relief$crs
    } else {
      c0 <- terra::crs(x[[1L]])
      if (nzchar(c0) && all(vapply(x, function(r) identical(terra::crs(r), c0), logical(1)))) c0 else ""
    }
    if (nzchar(grid_crs)) {
      for (sf_arg in c("boundary", "overlay_polys", "rivers")) {
        if (!is.null(dots[[sf_arg]])) {
          dots[[sf_arg]] <- .fb_align_sf(dots[[sf_arg]], grid_crs)
        }
      }
    }
    if (!is.null(relief) && inherits(relief, "biodiv_relief") &&
        !is.null(dots[["locator_inset"]]) && !inherits(dots[["locator_inset"]], "grob")) {
      dots[["locator_inset"]] <- biodiv_locator_inset(
        context_poly = dots[["locator_inset"]],
        focal_ext    = relief$ext,
        focal_crs    = relief$crs
      )
    }

    if (isTRUE(common_limits)) {
      dots[["limits"]] <- shared_lim
    }
    # Collected guides live outside the individual map frames.
    if (isTRUE(collect_guides) && is.null(dots$frame_locked_colorbar)) {
      dots$frame_locked_colorbar <- FALSE
    }
    plots <- lapply(seq_along(x), function(i) {
      do.call(biodiv_map_continuous, c(
        list(
          raster = x[[i]], relief = relief, palette = palette,
          font_family = font_family
        ),
        dots
      ))$plot
    })
  }
  if (!is.null(titles)) {
    plots <- Map(function(plot, label) plot + ggplot2::labs(title = label), plots, titles)
  }

  g_mode <- if (isTRUE(collect_guides)) "collect" else "keep"
  ann_theme <- ggplot2::theme(
    plot.background = ggplot2::element_rect(fill = "#FFFFFF", colour = NA),
    plot.title    = ggplot2::element_text(face = "bold", size = 13.5, family = font_family, colour = "#111111"),
    plot.subtitle = ggplot2::element_text(size = 10.5, family = font_family, colour = "#444444", margin = ggplot2::margin(b = 6)),
    plot.tag      = ggplot2::element_text(face = "bold", size = 12.5, family = font_family, colour = "#111111"),
    legend.position = "bottom"
  )
  plots <- lapply(plots, function(pl) {
    pl + ggplot2::theme(plot.margin = ggplot2::margin(6, 8, 6, 8),
                        legend.box.margin = ggplot2::margin(t = 2, b = 2))
  })
  pw <- patchwork::wrap_plots(plots, ncol = ncol, nrow = nrow, guides = g_mode)
  pw <- pw + patchwork::plot_annotation(
    title = .fr_opt_label(title), subtitle = .fr_opt_label(subtitle),
    tag_levels = tag_levels, theme = ann_theme
  )

  if (!is.null(save_path)) {
    dir.create(dirname(save_path), recursive = TRUE, showWarnings = FALSE)
    n_p <- length(plots)
    nc_eff <- if (!is.null(ncol)) as.integer(ncol) else ceiling(sqrt(n_p))
    nr_eff <- if (!is.null(nrow)) as.integer(nrow) else ceiling(n_p / nc_eff)
    if (is.null(height_mm)) {
      height_mm <- max(90, round((width_mm / nc_eff) * 1.15 * nr_eff))
    }
    ext_f <- tolower(tools::file_ext(save_path))
    if (ext_f == "pdf") {
      grDevices::cairo_pdf(save_path, width = width_mm / 25.4, height = height_mm / 25.4)
      on.exit(grDevices::dev.off(), add = TRUE)
      print(pw)
    } else {
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_png(save_path, width = width_mm, height = height_mm, units = "mm", res = as.integer(dpi))
      } else {
        grDevices::png(save_path, width = width_mm, height = height_mm, units = "mm", res = as.integer(dpi))
      }
      on.exit(grDevices::dev.off(), add = TRUE)
      print(pw)
    }
  }
  pw
}
