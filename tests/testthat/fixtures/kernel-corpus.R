##============================================================================##
## Small synthetic terrain corpus for the three compiled cartographic kernels ----
##============================================================================##
cycle1_fastrelief_kernels <- function(n_threads = 1L) {
  had_seed <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get('.Random.seed', envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign('.Random.seed', saved_seed, envir = .GlobalEnv)
    else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)) {
      rm('.Random.seed', envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(120208L)
  kernel <- function(name, ...) getFromNamespace(name, 'fastrelief')(...)
  height <- 9L
  width <- 11L
  cell <- seq_len(height * width)
  dem <- 200 + 400 * sin(cell / 13)
  dem[cell %% 5L == 0L] <- NA_real_
  bathymetry <- ifelse(is.na(dem), -100 - 5 * cell, NA_real_)
  dx <- seq(900, 1100, length.out = height)
  tint <- cbind(seq(0.2, 0.9, length.out = 16L),
                seq(0.4, 0.9, length.out = 16L),
                seq(0.1, 0.9, length.out = 16L))
  relief <- lapply(0:2, function(sea_mode) {
    kernel('relief_compute_cpp', dem, height, width, dx, 1000,
      bathymetry, tint, c(0, 100, 300, 600, 1000),
      c(0.7, 0.8, 0.9), c(0.2, 0.4, 0.6), c(0.1, 0.2, 0.3),
      c(0.7, 0.7, 0.6), tint, sea_mode = sea_mode,
      lr_radius_px = 2L, n_threads = n_threads, waterline_m = c(500, 1500))
  })
  values <- runif(height * width)
  values[c(3L, 7L)] <- NA_real_
  palette <- matrix(as.integer(c(30, 120, 240, 70, 180, 90, 90, 150, 30)), 3L, 3L)
  composite <- list(
    continuous = kernel('composite_nativeraster_cpp', relief[[1L]], height, width,
      values, palette, FALSE, numeric(), 0, 1, n_threads = n_threads),
    categorical = kernel('composite_nativeraster_cpp', relief[[2L]], height, width,
      ifelse(is.na(values), NA_real_, 1 + cell %% 3L), palette, TRUE,
      1:3, 1, 3, n_threads = n_threads)
  )
  list(
    coast_dist_cpp = kernel('coast_dist_cpp', dem, height, width, dx, 1000, n_threads),
    composite_nativeraster_cpp = composite,
    fastrelief_has_openmp_cpp = kernel('fastrelief_has_openmp_cpp'),
    relief_compute_cpp = relief
  )
}
