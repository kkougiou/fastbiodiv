test_that("bioregions_k_diag_cpp guards NA_INTEGER, out-of-range cluster labels, and dimension mismatches", {
  d_mat <- as.matrix(stats::dist(matrix(c(0, 0, 0.1, 0, 5, 5, 5.1, 5, 10, 10), ncol = 2L, byrow = TRUE)))
  cut_bad_lbl <- cbind(c(1L, 1L, 2L, 2L, NA_integer_), c(0L, 1L, 2L, 99L, -3L))
  res <- fastbiodiv:::bioregions_k_diag_cpp(d_mat, cut_bad_lbl, c(2L, 2L), n_threads = 2L)
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 2L)
  expect_true(all(is.finite(res$explained_var)))
  expect_true(all(is.finite(res$mean_silhouette)))

  expect_error(fastbiodiv:::bioregions_k_diag_cpp(d_mat[, 1:3], cut_bad_lbl, c(2L, 2L)), "square")
  expect_error(fastbiodiv:::bioregions_k_diag_cpp(d_mat, cut_bad_lbl[1:3, , drop = FALSE], c(2L, 2L)), "row count")
  expect_error(fastbiodiv:::bioregions_k_diag_cpp(d_mat, cut_bad_lbl, c(2L)), "length")
  expect_error(fastbiodiv:::bioregions_k_diag_cpp(d_mat, cut_bad_lbl, c(0L, 2L)), ">= 1")
  expect_error(fastbiodiv:::bioregions_k_diag_cpp(d_mat, cut_bad_lbl, c(NA_integer_, 2L)), ">= 1")
})

test_that("biodiv_pa_coverage clamps wide polygons without int32 overflow", {
  r_fine <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "EPSG:32634")
  M_f <- matrix(1L, nrow = 16L, ncol = 2L, dimnames = list(NULL, c("sp1", "sp2")))
  stk_f <- terra::rast(lapply(1:2, function(j) terra::setValues(r_fine, M_f[, j])))
  names(stk_f) <- c("sp1", "sp2")
  huge_box <- sf::st_sf(
    id = 1L,
    geometry = sf::st_sfc(sf::st_polygon(list(rbind(
      c(-1e12, -1e12), c(1e12, -1e12), c(1e12, 1e12), c(-1e12, 1e12), c(-1e12, -1e12)
    ))), crs = 32634)
  )
  pa_res <- biodiv_pa_coverage(stk_f, domain_poly = huge_box, pa_polys = huge_box, n_threads = 1L)
  expect_equal(pa_res$pa_coverage_pct, c(100.0, 100.0), tolerance = 1e-6)
})

test_that("unequal-area lon/lat biodiv_alpha (> 1024 cells) and OpenMP EPM/macro kernels are 1T == 2T bit-identical", {
  set.seed(8211L)
  r_ll <- terra::rast(nrows = 40, ncols = 40, xmin = 20, xmax = 28, ymin = 35, ymax = 43, crs = "EPSG:4326")
  n_sp <- 6L
  sp_nms <- paste0("sp", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  stk_ll <- terra::rast(lapply(seq_len(n_sp), function(j) {
    terra::setValues(r_ll, stats::rbinom(1600L, 1L, 0.35))
  }))
  names(stk_ll) <- sp_nms

  a1 <- biodiv_alpha(stk_ll, tree = tr, n_threads = 1L)
  a2 <- biodiv_alpha(stk_ll, tree = tr, n_threads = 2L)
  expect_identical(a1$metrics, a2$metrics)

  r_s <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:32634")
  stk_s <- terra::rast(lapply(seq_len(n_sp), function(j) {
    terra::setValues(r_s, stats::rbinom(36L, 1L, 0.5))
  }))
  names(stk_s) <- sp_nms
  tr_df <- data.frame(t1 = stats::rnorm(n_sp), t2 = stats::runif(n_sp, 1, 5), row.names = sp_nms)

  bd1 <- biodiv_beta_disparity(stk_s, tr_df, radius_cells = 1L, n_threads = 1L)
  bd2 <- biodiv_beta_disparity(stk_s, tr_df, radius_cells = 1L, n_threads = 2L)
  expect_identical(bd1$metrics, bd2$metrics)

  er1 <- biodiv_evol_rates(stk_s, tr, n_threads = 1L)
  er2 <- biodiv_evol_rates(stk_s, tr, n_threads = 2L)
  expect_identical(er1$metrics, er2$metrics)

  sb1 <- biodiv_beta_spatial(stk_s, tree = tr, radius_cells = 1L, family = "sorensen", aggregation = "epm_multisite", n_threads = 1L)
  sb2 <- biodiv_beta_spatial(stk_s, tree = tr, radius_cells = 1L, family = "sorensen", aggregation = "epm_multisite", n_threads = 2L)
  expect_identical(sb1$metrics, sb2$metrics)

  fg1 <- biodiv_fragmentation(stk_s, n_threads = 1L)
  fg2 <- biodiv_fragmentation(stk_s, n_threads = 2L)
  expect_identical(fg1$species_metrics, fg2$species_metrics)
})

test_that("biodiv_alpha() rejects NA/negative external_range_km2 loudly", {
  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000, crs = "EPSG:32634")
  stk <- terra::rast(lapply(1:3, function(j) terra::setValues(r, c(1, 1, 0, 1, 0, 1, 0, 1, 1))))
  names(stk) <- paste0("sp", 1:3)
  expect_error(biodiv_alpha(stk, external_range_km2 = c(10, NA, 20)), "external_range_km2")
  expect_error(biodiv_alpha(stk, external_range_km2 = c(10, -5, 20)), "external_range_km2")
})
