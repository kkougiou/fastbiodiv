test_that("biodiv_bioregions select_linkage matches phyloregion::select_linkage <= 1e-12 and fuzzy rows sum to 1", {
  set.seed(230L)
  # 3 clear biogeographic zones (30 cells x 12 species)
  mat <- matrix(0L, nrow = 30L, ncol = 12L, dimnames = list(NULL, paste0("sp", 1:12)))
  mat[1:10,  1:4]  <- 1L
  mat[11:20, 5:8]  <- 1L
  mat[21:30, 9:12] <- 1L
  # Add mild transition overlap in boundary cells 10 and 20
  mat[10, 5:6] <- 1L
  mat[20, 9:10] <- 1L

  b1 <- biodiv_bioregions(mat, metric = "sorensen", k = 3L, select_linkage = TRUE,
                          fuzzy = TRUE, fuzzy_m = 2.0, n_threads = 1L)
  b2 <- biodiv_bioregions(mat, metric = "sorensen", k = 3L, select_linkage = TRUE,
                          fuzzy = TRUE, fuzzy_m = 2.0, n_threads = 2L)
  expect_s3_class(b1, "biodiv_bioregions")
  expect_equal(length(b1$linkage_scores), 8L)
  expect_identical(
    names(b1$linkage_scores),
    c("average", "single", "complete", "ward.D", "ward.D2", "mcquitty", "median", "centroid")
  )

  if (requireNamespace("phyloregion", quietly = TRUE)) {
    d_obj <- biodiv_pairwise_beta(mat, metric = "sorensen")
    ref_sl <- suppressMessages(utils::capture.output(sl_v <- phyloregion::select_linkage(d_obj)))
    expect_equal(unname(b1$linkage_scores), unname(as.numeric(sl_v)), tolerance = 1e-12)
  }

  # Fuzzy memberships sum strictly to 1.0 per occupied cell, 1T == 2T, ecotones have higher entropy!
  expect_equal(rowSums(b1$membership), rep(1.0, 30L), tolerance = 1e-12)
  expect_equal(max(abs(b1$membership - b2$membership)), 0.0)
  expect_true(all(b1$ecotone_entropy >= 0.0 & b1$ecotone_entropy <= 1.0))
  expect_gt(b1$ecotone_entropy[10L], b1$ecotone_entropy[1L])
})

test_that("biodiv_phylogeography is symmetric, barrier-respecting, and 1T==2T deterministic", {
  nr <- 25L; nc <- 25L
  r0 <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 25000, ymin = 0, ymax = 25000, crs = "EPSG:32634")
  xy <- terra::crds(r0, na.rm = FALSE)
  sa <- exp(-((xy[, 1] - 6000)^2 + (xy[, 2] - 12500)^2) / (2 * 5500^2))
  sb <- exp(-((xy[, 1] - 19000)^2 + (xy[, 2] - 12500)^2) / (2 * 5500^2))
  rA <- terra::setValues(terra::rast(r0), sa)
  rB <- terra::setValues(terra::rast(r0), sb)
  occ_a <- data.frame(x = c(5500, 6000, 6500), y = c(12000, 12500, 13000))
  occ_b <- data.frame(x = c(18500, 19000, 19500), y = c(12000, 12500, 13000))

  # Symmetry check (A, B) vs (B, A) + 1T == 2T
  pg_ab1 <- fastbiodiv:::biodiv_phylogeography(rA, rB, occ_a = occ_a, occ_b = occ_b, n_threads = 1L)
  pg_ab2 <- fastbiodiv:::biodiv_phylogeography(rA, rB, occ_a = occ_a, occ_b = occ_b, n_threads = 2L)
  pg_ba  <- fastbiodiv:::biodiv_phylogeography(rB, rA, occ_a = occ_b, occ_b = occ_a, n_threads = 1L)
  expect_s3_class(pg_ab1, "biodiv_phylogeography")
  expect_equal(max(abs(terra::values(pg_ab1$contact_raster) - terra::values(pg_ab2$contact_raster)), na.rm = TRUE), 0.0)
  expect_equal(pg_ab1$summary$schoener_D, pg_ba$summary$schoener_D, tolerance = 1e-12)
  expect_equal(pg_ab1$lcp_cost, pg_ba$lcp_cost, tolerance = 1e-8)
  expect_equal(max(abs(terra::values(pg_ab1$contact_raster[["contact_index"]]) -
                       terra::values(pg_ba$contact_raster[["contact_index"]])), na.rm = TRUE), 0.0)

  # Impassable vertical wall barrier at column 13 with a single gap at rows 2..4
  res_m <- matrix(1.0, nrow = nr, ncol = nc)
  res_m[5:nr, 13L] <- NA_real_
  r_res <- terra::setValues(terra::rast(r0), as.vector(t(res_m)))
  pg_bar <- fastbiodiv:::biodiv_phylogeography(rA, rB, occ_a = occ_a, occ_b = occ_b, resistance = r_res)
  expect_true(is.finite(pg_bar$lcp_cost))
  expect_gt(pg_bar$lcp_cost, pg_ab1$lcp_cost)
  # Zero LCP cells may fall on impassable barrier cells!
  bar_vals_on_lcp <- terra::values(r_res, mat = FALSE)[pg_bar$lcp_cells]
  expect_true(all(is.finite(bar_vals_on_lcp)))
})
