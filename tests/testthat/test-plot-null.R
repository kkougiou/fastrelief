test_that("biodiv_plot_null preserves draw support and renders the expected layers", {
  expect_true(utils::packageVersion("fastrelief") >= "1.2.0")
  set.seed(2026L)

  geom_classes <- function(p) {
    vapply(p$layers, function(ly) class(ly$geom)[1L], character(1L))
  }

  render_check <- function(p) {
    expect_s3_class(p, "ggplot")
    meta <- attr(p, "esmverse_meta")
    expect_identical(meta$package, "fastrelief")
    expect_identical(meta$function_name, "biodiv_plot_null")
    tf <- tempfile(fileext = ".png")
    on.exit(unlink(tf), add = TRUE)
    grDevices::png(tf, width = 640, height = 420)
    print(p)
    grDevices::dev.off()
    expect_true(file.exists(tf) && file.info(tf)$size > 1000)
  }

  # 1. esm_null_test (one-sided reference regions, trimmed density and a NULL title)
  obj_nt <- structure(list(
    summary = data.frame(metric = c("AUC", "OR10"), observed = c(0.85, 0.08),
                         null_mean = c(0.55, 0.25), null_sd = c(0.06, 0.05),
                         p_value = c(0.032, 0.041), p_direction = c("upper", "lower"),
                         stringsAsFactors = FALSE),
    null_dist = data.frame(AUC = pmin(0.95, pmax(0.2, stats::rnorm(30, 0.55, 0.06))),
                           OR10 = pmin(0.6, pmax(0.05, stats::rnorm(30, 0.25, 0.05))))
  ), class = "esm_null_test")
  p_nt <- biodiv_plot_null(obj_nt, title = NULL, subtitle = NULL)
  render_check(p_nt)
  # Check the distinction between null reference regions and confidence intervals.
  b_nt <- ggplot2::ggplot_build(p_nt)
  expect_true(any(vapply(p_nt$layers, function(ly) {
    d <- ly$data
    is.data.frame(d) && "interval_label" %in% names(d) &&
      all(grepl("null reference", d$interval_label, fixed = TRUE)) &&
      all(!grepl("confidence", d$interval_label, ignore.case = TRUE))
  }, logical(1))))
  # Density layer strictly bounded within observed draw support (trim = TRUE!)
  dens_i <- which(geom_classes(p_nt) == "GeomDensity")
  expect_true(length(dens_i) == 1L)
  expect_lte(max(b_nt$data[[dens_i]]$x), max(c(obj_nt$null_dist$AUC, obj_nt$null_dist$OR10)) + 1e-9)
  expect_gte(min(b_nt$data[[dens_i]]$x), min(c(obj_nt$null_dist$AUC, obj_nt$null_dist$OR10)) - 1e-9)

  # Small sample (B_valid = 5 < 10) uses rug/point strip and NO GeomDensity / GeomBar!
  obj_b5 <- obj_nt
  obj_b5$null_dist <- data.frame(AUC = c(0.50, 0.52, 0.55, 0.57, 0.60), OR10 = c(0.20, 0.22, 0.25, 0.28, 0.30))
  p_b5 <- biodiv_plot_null(obj_b5)
  render_check(p_b5)
  expect_false("GeomDensity" %in% geom_classes(p_b5))
  expect_true("GeomRug" %in% geom_classes(p_b5))

  # B_valid = 1, B_valid = 0, AND draws-not-retained (null_dist = NULL) have ZERO GeomDensity!
  obj_b1 <- obj_nt; obj_b1$null_dist <- data.frame(AUC = 0.52, OR10 = NA_real_)
  p_b1 <- biodiv_plot_null(obj_b1)
  render_check(p_b1)
  expect_false("GeomDensity" %in% geom_classes(p_b1))

  obj_nodraw <- obj_nt; obj_nodraw$null_dist <- NULL
  p_nodraw <- biodiv_plot_null(obj_nodraw)
  render_check(p_nodraw)
  expect_false("GeomDensity" %in% geom_classes(p_nodraw))
  expect_true(any(vapply(p_nodraw$layers, function(ly) {
    is.data.frame(ly$data) && "label" %in% names(ly$data) && any(grepl("Draws not retained", ly$data$label, fixed = TRUE))
  }, logical(1))))

  # Multi-algorithm esm_null_test plots ALL algorithms instead of dropping all but [[1]]!
  obj_multi <- structure(list(by_algorithm = list(rf = obj_nt, glm = obj_nt)), class = "esm_null_test")
  p_multi <- biodiv_plot_null(obj_multi, metric = "AUC")
  render_check(p_multi)
  b_multi <- ggplot2::ggplot_build(p_multi)
  expect_equal(length(unique(b_multi$layout$layout$metric)), 2L)

  # 2. esm_geo_null: negative cAUC & unclamped >1 preserved on built panel scales + SSB in separate facet!
  obj_geo <- structure(list(
    summary = data.frame(
      algorithm = "rf", AUC_model = 0.42, AUC_geo = 0.96,
      cAUC = -0.04, cAUC_unclamped = 1.08, SSB = 0.35, stringsAsFactors = FALSE
    )
  ), class = "esm_geo_null")
  p_geo <- biodiv_plot_null(obj_geo)
  render_check(p_geo)
  b_geo <- ggplot2::ggplot_build(p_geo)
  disc_panel <- b_geo$layout$panel_params[[1L]]
  expect_lt(disc_panel$x.range[1L], 0.0)
  expect_gt(disc_panel$x.range[2L], 1.0)
  expect_true(all(c("Discrimination (AUC / cAUC)", "Spatial Sorting Bias (SSB)") %in% as.character(p_geo$data$panel)))

  # 3. esm_rangebreak (4-contrast ribbon + custom tail alternative)
  obj_rb <- structure(list(
    summary = data.frame(contrast = c("sp1_sp2", "sp1_ribbon"), obs_D = c(0.05, 0.30),
                         obs_I = c(0.10, 0.45), p_D_lower = c(0.02, 0.40), p_D_upper = c(0.98, 0.65),
                         stringsAsFactors = FALSE),
    null_dist = data.frame(D_12 = stats::runif(25, 0.4, 0.9), D_1r = stats::runif(25, 0.3, 0.8),
                           I_12 = stats::runif(25, 0.5, 0.9), I_1r = stats::runif(25, 0.4, 0.8))
  ), class = "esm_rangebreak")
  render_check(biodiv_plot_null(obj_rb))
  render_check(biodiv_plot_null(obj_rb, alternative = "two.sided"))

  # 4. esm_ellipsoid_overlap (with and without background null)
  obj_el0 <- structure(list(
    overlap = list(jaccard = 0.42, sorensen = 0.59, contain_1_in_2 = 0.65,
                   contain_2_in_1 = 0.54, integration_se = 0.004, contain_se = 0.005),
    null_test = NULL
  ), class = "esm_ellipsoid_overlap")
  render_check(biodiv_plot_null(obj_el0))
  obj_el1 <- obj_el0
  obj_el1$null_test <- list(null_jaccard = stats::runif(20, 0.1, 0.35), null_sorensen = stats::runif(20, 0.2, 0.5),
                            p_divergence = 0.95, p_conservatism = 0.05)
  render_check(biodiv_plot_null(obj_el1))

  # 5. null_cooccurrence
  obj_co <- structure(list(
    summary = data.frame(metric = c("C_score", "togetherness"), observed = c(1.5, 0.2),
                         status = c("ok", "ok"), p_two_sided = c(0.04, 0.20), stringsAsFactors = FALSE),
    null_dist = data.frame(C_score = stats::rnorm(25, 1.0, 0.2), togetherness = stats::rnorm(25, 0.4, 0.1))
  ), class = "null_cooccurrence")
  render_check(biodiv_plot_null(obj_co))

  # 6. null_pam with mixed ok + invariant_by_design (point-mass!) + draws-not-retained spike
  obj_pam <- structure(list(
    summary = data.frame(metric = c("var_sites", "mean_dispersion_field"),
                         observed = c(1.25, 3.40), null_mean = c(1.25, 3.00),
                         status = c("invariant_by_design", "ok"), stringsAsFactors = FALSE),
    null_global = data.frame(var_sites = rep(1.25, 25),
                             mean_dispersion_field = stats::rnorm(25, 3.0, 0.15))
  ), class = "null_pam")
  render_check(biodiv_plot_null(obj_pam))
  obj_pam_nd <- obj_pam; obj_pam_nd$null_global <- NULL
  p_pam_nd <- biodiv_plot_null(obj_pam_nd, metric = "var_sites")
  render_check(p_pam_nd)
  expect_true("GeomSegment" %in% geom_classes(p_pam_nd))
  expect_false("GeomDensity" %in% geom_classes(p_pam_nd))

  # 6b. null_community_test + dropped legacy biodiv_* null classes error cleanly
  obj_ct <- structure(list(
    summary = data.frame(statistic = "s1", observed = 4.2, null_mean = 3.0, null_sd = 0.5,
                         p_value = 0.04, stringsAsFactors = FALSE),
    null_dist = data.frame(s1 = stats::rnorm(25, 3.0, 0.5)),
    metadata = list(alternative = "two.sided")
  ), class = "null_community_test")
  render_check(biodiv_plot_null(obj_ct))
  expect_error(biodiv_plot_null(structure(obj_co, class = "biodiv_cooccurrence")), "Unsupported object class")
  expect_error(biodiv_plot_null(structure(obj_pam, class = "biodiv_pam_null")), "Unsupported object class")
  expect_error(biodiv_plot_null(structure(obj_ct, class = "biodiv_null_test")), "Unsupported object class")

  # 7. biodiv_ses & biodiv_ses_functional (moment-only cross-cell SES summaries)
  obj_ses <- structure(list(
    metrics = data.frame(SES_PD = stats::rnorm(30, 0.5, 1.2), SES_PE = stats::rnorm(30, -0.4, 1.1))
  ), class = "biodiv_ses")
  render_check(biodiv_plot_null(obj_ses))

  obj_sf <- structure(list(
    metrics = data.frame(SES_FDis = stats::rnorm(25, 0.2, 1.0), SES_FE = stats::rnorm(25, 0.8, 1.3)),
    cwm = data.frame(SES_CWM_sla = stats::rnorm(25, -0.3, 0.9))
  ), class = "biodiv_ses_functional")
  render_check(biodiv_plot_null(obj_sf))
})

test_that("rangebreak two.sided p-value, unknown contrast guard, and ellipsoid Sorensen alternative/n_failed", {
  extract_note_labels <- function(p) {
    unlist(lapply(p$layers, function(ly) {
      d <- ly$data
      if (is.data.frame(d) && "label" %in% names(d)) as.character(d$label) else character(0)
    }), use.names = FALSE)
  }

  # Rangebreak: two.sided MUST compute 2 * min(p_lower, p_upper) = 0.06, NEVER stamp p_lower = 0.03!
  obj_rb <- structure(list(
    summary = data.frame(
      contrast = c("sp1_sp2", "custom_contrast"),
      obs_D = c(0.12, 0.45),
      obs_I = c(0.20, 0.50),
      p_D_lower = c(0.03, 0.98),
      p_D_upper = c(0.98, 0.04),
      stringsAsFactors = FALSE
    ),
    null_dist = data.frame(
      D_12 = seq(0.25, 0.85, length.out = 20L),
      custom_contrast = seq(0.10, 0.40, length.out = 20L)
    )
  ), class = "esm_rangebreak")

  # Unknown contrast in col_map MUST NOT crash (resolves directly in null_dist or degrades gracefully)
  p_rb2 <- biodiv_plot_null(obj_rb, alternative = "two.sided")
  lbls_2 <- extract_note_labels(p_rb2)
  expect_true(any(grepl("0.06", lbls_2, fixed = TRUE)))
  expect_true(any(grepl("0.08", lbls_2, fixed = TRUE)))
  expect_false(any(grepl("= 0.03$", lbls_2)))
  expect_false(any(grepl("= 0.98$", lbls_2)))

  # Truly missing unknown contrast also does not crash
  obj_rb_miss <- obj_rb
  obj_rb_miss$summary$contrast[2L] <- "unknown_contrast_not_in_nd"
  p_rb_miss <- biodiv_plot_null(obj_rb_miss, alternative = "less")
  expect_s3_class(p_rb_miss, "ggplot")

  # Ellipsoid Sorensen: MUST compute p from null_sorensen (NOT reuse Jaccard p_divergence/p_conservatism!),
  # respect alternative = "less"/"greater"/"two.sided", and handle n_failed cleanly!
  obj_el <- structure(list(
    overlap = list(jaccard = 0.20, sorensen = 0.80, contain_1_in_2 = 0.5,
                   contain_2_in_1 = 0.5, integration_se = 0.01, contain_se = 0.01),
    null_test = list(
      n_rep = 20L, n_valid = 18L, n_failed = 2L,
      null_jaccard = c(seq(0.50, 0.90, length.out = 18L), NA_real_, NA_real_),
      null_sorensen = c(seq(0.10, 0.40, length.out = 18L), NA_real_, NA_real_),
      p_divergence = 1 / 19, p_conservatism = 1.0
    )
  ), class = "esm_ellipsoid_overlap")

  # For Sorensen: obs = 0.80 > all 18 valid null draws (0.10..0.40):
  # p_div (less) = (0 + 1)/(18 + 1) = 1/19 ~= 0.0526? Wait: dr <= 0.80 is ALL 18 draws -> p_div = 1.0!
  # p_con (greater) = (0 + 1)/(18 + 1) = 1/19 ~= 0.0526!
  p_s_less <- biodiv_plot_null(obj_el, metric = "sorensen", alternative = "less")
  p_s_grt  <- biodiv_plot_null(obj_el, metric = "sorensen", alternative = "greater")
  p_s_two  <- biodiv_plot_null(obj_el, metric = "sorensen", alternative = "two.sided")
  expect_true(any(grepl("p (less) = 1", extract_note_labels(p_s_less), fixed = TRUE)))
  expect_true(any(grepl("p (greater) = 0.0526", extract_note_labels(p_s_grt), fixed = TRUE)))
  expect_true(any(grepl("p (two.sided) = 0.105", extract_note_labels(p_s_two), fixed = TRUE)))
  # Subtitle transparently surfaces failed draws
  expect_true(grepl("failed: 2", p_s_two$labels$subtitle, fixed = TRUE))

  # When all draws fail (n_valid = 0), p-value is omitted (NA_real_) rather than fabricated
  obj_el_zero <- obj_el
  obj_el_zero$null_test$null_sorensen <- rep(NA_real_, 5L)
  obj_el_zero$null_test$n_valid <- 0L
  obj_el_zero$null_test$n_failed <- 5L
  p_s_zero <- biodiv_plot_null(obj_el_zero, metric = "sorensen")
  expect_true(any(grepl("B_valid = 0", extract_note_labels(p_s_zero), fixed = TRUE)))
})

test_that("biodiv_plot_null consumes real fastnulls producer outputs", {
  skip_if_not_installed("fastnulls")
  M <- matrix(c(
    1L, 0L, 1L, 0L, 1L,
    0L, 1L, 0L, 1L, 0L,
    1L, 1L, 0L, 0L, 1L,
    0L, 0L, 1L, 1L, 0L,
    1L, 0L, 0L, 1L, 1L,
    0L, 1L, 1L, 0L, 0L
  ), nrow = 6L, ncol = 5L, byrow = TRUE)
  colnames(M) <- paste0("sp", 1:5)

  co <- fastnulls::null_cooccurrence(M, method = "sim9", n_rep = 15L,
                                     burnin_trades = 40L, thin_trades = 10L, seed = 11L, n_threads = 1L)
  pm <- fastnulls::null_pam(M, method = "sim2", n_rep = 15L, seed = 12L, n_threads = 1L)
  ct <- fastnulls::null_community_test(M, fun = function(m) c(co12 = sum(m[, 1L] & m[, 2L])),
                                       method = "sim9", n_rep = 15L,
                                       burnin_trades = 40L, thin_trades = 10L, seed = 13L, n_threads = 1L)

  p_co <- biodiv_plot_null(co)
  p_pm <- biodiv_plot_null(pm)
  p_ct <- biodiv_plot_null(ct)
  expect_s3_class(p_co, "ggplot")
  expect_s3_class(p_pm, "ggplot")
  expect_s3_class(p_ct, "ggplot")
  expect_identical(attr(p_co, "esmverse_meta")$source_class, "null_cooccurrence")
  expect_identical(attr(p_pm, "esmverse_meta")$source_class, "null_pam")
  expect_identical(attr(p_ct, "esmverse_meta")$source_class, "null_community_test")
  expect_no_error(ggplot2::ggplot_build(p_co))
  expect_no_error(ggplot2::ggplot_build(p_pm))
  expect_no_error(ggplot2::ggplot_build(p_ct))
})

test_that("biodiv_plot_null consumes real fastesm producer outputs", {
  skip_if_not_installed("fastesm")
  set.seed(404L)
  # 1. Real esm_ellipsoid_overlap (with background null)
  env1 <- cbind(b1 = stats::rnorm(30, 0, 1), b2 = stats::rnorm(30, 0, 1))
  env2 <- cbind(b1 = stats::rnorm(30, 1.2, 1), b2 = stats::rnorm(30, 0.8, 1))
  bg   <- cbind(b1 = stats::rnorm(120, 0.6, 1.5), b2 = stats::rnorm(120, 0.4, 1.5))
  eo <- fastesm::esm_ellipsoid_overlap(env1, env2, bg1 = bg, bg2 = bg, method = "cov",
                                       n_qmc = 1024L, r_scr = 4L, n_rep = 12L, seed = 21L, n_threads = 1L)
  p_eo_j <- biodiv_plot_null(eo)
  p_eo_s <- biodiv_plot_null(eo, metric = "sorensen", alternative = "less")
  expect_s3_class(p_eo_j, "ggplot")
  expect_s3_class(p_eo_s, "ggplot")
  expect_identical(attr(p_eo_j, "esmverse_meta")$source_class, "esm_ellipsoid_overlap")
  expect_no_error(ggplot2::ggplot_build(p_eo_j))
  expect_no_error(ggplot2::ggplot_build(p_eo_s))

  # 2. Real esm_rangebreak_test
  r_env <- terra::rast(nrows = 12L, ncols = 12L, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:3035")
  xy <- terra::xyFromCell(r_env, seq_len(terra::ncell(r_env)))
  e1 <- terra::setValues(r_env, scale(xy[, 1L])[, 1L] + stats::rnorm(nrow(xy), 0, 0.1))
  e2 <- terra::setValues(r_env, scale(xy[, 2L])[, 1L] + stats::rnorm(nrow(xy), 0, 0.1))
  env_stk <- c(e1, e2); names(env_stk) <- c("v1", "v2")
  occ1 <- data.frame(x = stats::runif(12L, 500, 5500), y = stats::runif(12L, 500, 11500))
  occ2 <- data.frame(x = stats::runif(12L, 6500, 11500), y = stats::runif(12L, 500, 11500))
  rb <- fastesm::esm_rangebreak_test(occ1, occ2, env_stk, type = "linear",
                                     grid_res = 20L, n_rep = 12L, seed = 22L, n_threads = 1L)
  p_rb <- biodiv_plot_null(rb, alternative = "two.sided")
  expect_s3_class(p_rb, "ggplot")
  expect_identical(attr(p_rb, "esmverse_meta")$source_class, "esm_rangebreak")
  expect_no_error(ggplot2::ggplot_build(p_rb))
})

test_that("biodiv_plot_null preserves status/direction, rejects unknown p_direction, and avoids fabricated spikes", {
  # two.sided and invariant_by_design preserved; unknown p_direction rejected
  obj_2s <- structure(
    list(
      summary = data.frame(
        metric = c("AUC", "S_inv"),
        observed = c(0.85, 1.0),
        null_mean = c(0.50, 1.0),
        status = c("ok", "invariant_by_design"),
        p_direction = c("two.sided", "upper"),
        p_value = c(0.04, NA_real_),
        stringsAsFactors = FALSE
      ),
      null_dist = data.frame(AUC = seq(0.40, 0.60, length.out = 20L), S_inv = rep(1.0, 20L))
    ),
    class = "esm_null_test"
  )
  p_2s <- biodiv_plot_null(obj_2s)
  b_2s <- ggplot2::ggplot_build(p_2s)
  all_lbls <- unlist(lapply(b_2s$data, function(d) if ("label" %in% names(d)) as.character(d$label) else character(0)))
  expect_true(any(grepl("two\\.sided", all_lbls)))
  expect_true(any(grepl("Invariant by design", all_lbls)))

  obj_bad_dir <- obj_2s
  obj_bad_dir$summary$p_direction[1L] <- "sideways"
  expect_error(biodiv_plot_null(obj_bad_dir), "Unsupported `p_direction`")

  # constant null with no draws and NA null_mean MUST NOT emit a vertical point-mass spike
  obj_unk <- structure(
    list(
      summary = data.frame(
        metric = "C_score", observed = 1.4, null_mean = NA_real_,
        status = "constant_in_null", p_two_sided = NA_real_, stringsAsFactors = FALSE
      ),
      null_dist = NULL
    ),
    class = "null_cooccurrence"
  )
  p_unk <- biodiv_plot_null(obj_unk)
  b_unk <- ggplot2::ggplot_build(p_unk)
  lbl_unk <- unlist(lapply(b_unk$data, function(d) if ("label" %in% names(d)) as.character(d$label) else character(0)))
  expect_true(any(grepl("null location unknown", lbl_unk)))
  # Only 1 vertical segment/vline (the observed value), NOT a fabricated null spike!
  n_vline_layers <- sum(vapply(p_unk$layers, function(l) inherits(l$geom, "GeomVline"), logical(1)))
  expect_identical(n_vline_layers, 1L)

  # tiny positive SD <= tol must NOT print "SD = 0"
  obj_tiny <- structure(
    list(
      summary = data.frame(
        metric = "C_score", observed = 1.4, null_mean = 1.0,
        status = "ok", p_two_sided = 0.05, stringsAsFactors = FALSE
      ),
      null_dist = data.frame(C_score = 1.0 + seq(0, 1e-14, length.out = 15L))
    ),
    class = "null_cooccurrence"
  )
  p_tiny <- biodiv_plot_null(obj_tiny)
  b_tiny <- ggplot2::ggplot_build(p_tiny)
  lbl_tiny <- unlist(lapply(b_tiny$data, function(d) if ("label" %in% names(d)) as.character(d$label) else character(0)))
  expect_false(any(grepl("SD = 0", lbl_tiny, fixed = TRUE)))
  expect_true(any(grepl("Near-constant null", lbl_tiny, fixed = TRUE)))
})
