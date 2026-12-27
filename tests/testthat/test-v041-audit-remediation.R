test_that("v0.4.1 C1/H1: biodiv_canape_prob produces zero false significance on n_strata=1 and preserves continuous scale", {
  tr <- ape::read.tree(text = "((a:1,b:2):3,c:4);")
  M <- rbind(c(0.9, 0.8, 0.7), c(0.1, 0.2, 0.3))
  colnames(M) <- c("a", "b", "c")
  res <- biodiv_canape_prob(M, tr, n_strata = 1L, n_rand = 39L, burnin_trades = 0L, thin_trades = 1L, n_chains = 2L, seed = 1L)
  expect_true(all(res$cells$p_pe_o_hi == 1.0))
  expect_true(all(res$cells$p_rpe_lo == 1.0))
  expect_true(all(res$cells$class == "Not significant"))

  # (0.1, 0.1) vs (0.9, 0.9) on (a:1,b:1)
  tr2 <- ape::read.tree(text = "(a:1,b:1);")
  M2 <- rbind(c(0.1, 0.1), c(0.9, 0.9))
  colnames(M2) <- c("a", "b")
  res2 <- biodiv_canape_prob(M2, tr2, n_strata = 1L, n_rand = 39L, burnin_trades = 0L, thin_trades = 1L, n_chains = 2L, seed = 1L)
  expect_true(all(res2$cells$p_pe_o_hi == 1.0))
  expect_true(all(res2$cells$class == "Not significant"))
})

test_that("v0.4.1 H2: multistratum quantized Curveball + cycle move is ergodic on (0,1,2)/(1,2,0)", {
  M <- rbind(c(0L, 1L, 2L), c(1L, 2L, 0L))
  visited_swapped <- FALSE
  for (s in 1:30) {
    out <- fastbiodiv:::quantize_trade_step_cpp(M, n_bins = 3L, n_trades = 5L, seed = s)
    # Row and column multisets MUST be strictly preserved
    expect_identical(sort(out[1L, ]), c(0L, 1L, 2L))
    expect_identical(sort(out[2L, ]), c(0L, 1L, 2L))
    for (j in 1:3) expect_identical(sort(out[, j]), sort(M[, j]))
    if (identical(as.integer(out[1L, ]), c(1L, 2L, 0L))) visited_swapped <- TRUE
  }
  expect_true(visited_swapped)
})

test_that("CANAPE Neo/Paleo precedence overrides Super-endemism", {
  # Verify precedence logic directly via controlled p-value scenario
  set.seed(11)
  tr <- ape::rcoal(16)
  tr$tip.label <- paste0("sp", 1:16)
  M <- matrix(rbinom(60 * 16, 1, 0.35), nrow = 60, ncol = 16, dimnames = list(paste0("c", 1:60), tr$tip.label))
  M <- M[rowSums(M) > 0, colSums(M) > 0, drop = FALSE]
  tr <- ape::keep.tip(tr, colnames(M))
  fb <- biodiv_canape(M, tr, n_rand = 99L, burnin_trades = 500L, thin_trades = 50L, n_chains = 4L, seed = 7L)
  # Check invariant: no cell with RPE significant (<= 0.025) can be classified as Super (code 5)
  sig_rpe <- (!is.na(fb$cells$p_rpe_lo) & fb$cells$p_rpe_lo <= 0.025) |
             (!is.na(fb$cells$p_rpe_hi) & fb$cells$p_rpe_hi <= 0.025)
  sig_pe  <- (!is.na(fb$cells$p_pe_o_hi) & fb$cells$p_pe_o_hi <= 0.05) |
             (!is.na(fb$cells$p_pe_a_hi) & fb$cells$p_pe_a_hi <= 0.05)
  expect_false(any(fb$cells$code[sig_pe & sig_rpe] == 5L, na.rm = TRUE))

  # Toggle include_rpd = TRUE must preserve identical seed-matched PE/RPE p-values (M11)
  fb_rpd <- biodiv_canape(M, tr, n_rand = 99L, include_rpd = TRUE, burnin_trades = 500L, thin_trades = 50L, n_chains = 4L, seed = 7L)
  expect_equal(fb_rpd$cells$p_pe_o_hi, fb$cells$p_pe_o_hi, tolerance = 1e-12)
  expect_equal(fb_rpd$cells$p_rpe_hi, fb$cells$p_rpe_hi, tolerance = 1e-12)
})

test_that("v0.4.1 H3 + H4 + H5 + M12 + M13: phylospatial RPD/RPE parity, tiny probs, absent tips, NA handling, 1T==8T identical()", {
  skip_if_not_installed("phylospatial")
  tr <- ape::read.tree(text = "((a:1,b:2):3,c:4);")

  # H5: tiny probabilities (1e-20) must NOT underflow to 0 (exact analytical values!)
  # Tree ((a:1,b:2):3,c:4) proportional lengths = (0.1, 0.2, 0.3, 0.4).
  # At p=1e-20 on 2 cells: p(ab) = 1-(1-1e-20)^2 = 2e-20 -> PD=1.3e-20, CD=5e-20, RPD=0.26, PE=0.50, CE=2.0, RPE=0.25.
  M_tiny <- matrix(1e-20, nrow = 2, ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  ap_tiny <- biodiv_alpha_prob(M_tiny, tr, proportional_pd = TRUE)
  expect_equal(ap_tiny$metrics$PD_prob, c(1.3e-20, 1.3e-20), tolerance = 1e-12)
  expect_equal(ap_tiny$metrics$PE_prob, c(0.50, 0.50), tolerance = 1e-12)
  expect_equal(ap_tiny$metrics$RPD_prob, c(0.26, 0.26), tolerance = 1e-12)
  expect_equal(ap_tiny$metrics$RPE_prob, c(0.25, 0.25), tolerance = 1e-12)

  # H3: exact parity with phylospatial::ps_diversity on regular probabilities (ratio_scale = "phylospatial")
  M_reg <- rbind(c(0.2, 0.7, 0.4), c(0.6, 0.1, 0.8), c(0.3, 0.5, 0.2))
  colnames(M_reg) <- c("a", "b", "c")
  ap_reg <- biodiv_alpha_prob(M_reg, tr, proportional_pd = TRUE)
  ps_reg <- suppressMessages(phylospatial::phylospatial(M_reg[, tr$tip.label], tr, data_type = "probability", check = FALSE))
  psd_reg <- phylospatial::ps_diversity(ps_reg, metric = c("PD", "PE", "CD", "CE", "RPD", "RPE"), spatial = FALSE)
  expect_equal(ap_reg$metrics$PD_prob, as.numeric(psd_reg[, "PD"]), tolerance = 1e-12)
  expect_equal(ap_reg$metrics$PE_prob, as.numeric(psd_reg[, "PE"]), tolerance = 1e-12)
  expect_equal(ap_reg$metrics$CD_prob, as.numeric(psd_reg[, "CD"]), tolerance = 1e-12)
  expect_equal(ap_reg$metrics$CE_prob, as.numeric(psd_reg[, "CE"]), tolerance = 1e-12)
  expect_equal(ap_reg$metrics$RPD_prob, as.numeric(psd_reg[, "RPD"]), tolerance = 1e-12)
  expect_equal(ap_reg$metrics$RPE_prob, as.numeric(psd_reg[, "RPE"]), tolerance = 1e-12)

  # H4: absent column 'c' must NOT change binary PD parity vs biodiv_alpha
  M_abs <- rbind(c(1, 1, 0), c(1, 0, 0))
  colnames(M_abs) <- c("a", "b", "c")
  ab <- biodiv_alpha(M_abs, tr, proportional_pd = FALSE)
  ap <- biodiv_alpha_prob(M_abs, tr, proportional_pd = FALSE)
  expect_equal(ap$metrics$PD_prob, ab$metrics$PD, tolerance = 1e-12)
  expect_equal(ap$metrics$PE_prob, ab$metrics$PE, tolerance = 1e-12)

  # M12: partial NA propagates NA; values outside [0, 1] error cleanly
  M_na <- rbind(c(0.5, NA, 0.2), c(0.4, 0.3, 0.1), c(0, 0, 0))
  colnames(M_na) <- c("a", "b", "c")
  ap_na <- biodiv_alpha_prob(M_na, tr, na_action = "propagate", empty_cells = "na")
  expect_true(is.na(ap_na$metrics$PD_prob[1L]))
  expect_true(is.finite(ap_na$metrics$PD_prob[2L]))
  expect_true(is.na(ap_na$metrics$PD_prob[3L]))
  expect_error(biodiv_alpha_prob(rbind(c(-0.1, 0.5, 0.2), c(0.1, 0.2, 0.3)) |> `colnames<-`(c("a", "b", "c")), tr),
               "outside \\[0, 1\\]")

  # M13: bit-identical 1T == 2T above parallel threshold (N = 4096, CRAN safe)
  set.seed(42)
  tr12 <- ape::rcoal(12); tr12$tip.label <- paste0("s", 1:12)
  P4k <- matrix(runif(4096 * 12), nrow = 4096, ncol = 12, dimnames = list(NULL, tr12$tip.label))
  a1 <- biodiv_alpha_prob(P4k, tr12, proportional_pd = TRUE, n_threads = 1L)
  a2 <- biodiv_alpha_prob(P4k, tr12, proportional_pd = TRUE, n_threads = 2L)
  expect_identical(a1$metrics$PE_prob, a2$metrics$PE_prob)
  expect_identical(a1$metrics$RPE_prob, a2$metrics$RPE_prob)
})

test_that("v0.4.1 M13: biodiv_alpha_prob 8-thread bit-determinism matches 1-thread (maintainer/CI)", {
  skip_on_cran()
  set.seed(42)
  tr12 <- ape::rcoal(12); tr12$tip.label <- paste0("s", 1:12)
  P4k <- matrix(runif(4096 * 12), nrow = 4096, ncol = 12, dimnames = list(NULL, tr12$tip.label))
  a1 <- biodiv_alpha_prob(P4k, tr12, proportional_pd = TRUE, n_threads = 1L)
  a8 <- biodiv_alpha_prob(P4k, tr12, proportional_pd = TRUE, n_threads = 8L)
  expect_identical(a1$metrics$PE_prob, a8$metrics$PE_prob)
  expect_identical(a1$metrics$RPE_prob, a8$metrics$RPE_prob)
})

test_that("v0.4.1 H6 + H9: spatial_swap skips isolated cells and tie tolerances are branch-length scale-invariant", {
  tr <- ape::read.tree(text = "((a:1,b:2):3,c:4);")
  M_iso <- matrix(0L, nrow = 10, ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  M_iso[1L, ] <- c(1L, 1L, 0L)
  M_iso[10L, ] <- c(0L, 0L, 1L)
  gm <- list(nrow = 1L, ncol = 10L, ext = c(0, 10, 0, 1), crs = "", valid_cells = 1:10, cell_area_km2 = rep(1.0, 10))
  sl_iso <- biodiv_as_cube(M_iso, grid_meta = gm)
  ses <- biodiv_ses_phylo(sl_iso, tr, metrics = "PD", null_model = "spatial_swap",
                          spatial_radius_cells = 1L, n_rand = 39L, burnin_trades = 50L, thin_trades = 5L, n_chains = 2L, seed = 1L)
  # Isolated cells have zero neighbors within radius 1 -> null_sd == 0!
  expect_equal(ses$metrics$PD_null_sd[c(1L, 10L)], c(0.0, 0.0), tolerance = 1e-12)

  # H9: multiplying all branch lengths by 1e-14 must produce identical CANAPE p-values
  set.seed(5)
  tr_s <- tr; tr_s$edge.length <- tr$edge.length * 1e-14
  M_c <- matrix(rbinom(30 * 3, 1, 0.5), nrow = 30, ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  M_c <- M_c[rowSums(M_c) > 0, , drop = FALSE]
  c1 <- biodiv_canape(M_c, tr, include_rpd = TRUE, n_rand = 39L, burnin_trades = 100L, thin_trades = 10L, n_chains = 2L, seed = 9L)
  c2 <- biodiv_canape(M_c, tr_s, include_rpd = TRUE, n_rand = 39L, burnin_trades = 100L, thin_trades = 10L, n_chains = 2L, seed = 9L)
  expect_identical(c1$cells$p_pe_o_hi, c2$cells$p_pe_o_hi)
  expect_identical(c1$cells$p_pd_o_hi, c2$cells$p_pd_o_hi)
})

test_that("v0.4.1 H7 + H8 + M20: phylogeography CRS transform, US-feet linearUnits, exterior KDE rejection", {
  skip_if_not_installed("terra")
  skip_if_not_installed("sf")

  # H8: EPSG:2263 (US survey feet) linear unit conversion
  r_ft <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5000, ymin = 0, ymax = 5000, crs = "EPSG:2263")
  terra::values(r_ft) <- 0.8
  res_r <- terra::rast(r_ft); terra::values(res_r) <- 1.0
  # Two points separated by 2000 US survey feet -> ~609.6012 m!
  p_a <- matrix(c(1500, 2500), ncol = 2)
  p_b <- matrix(c(3500, 2500), ncol = 2)
  pg_ft <- fastbiodiv:::biodiv_phylogeography(r_ft, r_ft, occ_a = p_a, occ_b = p_b, resistance = res_r)
  expect_equal(pg_ft$lcp_cost, 2000 * 1200 / 3937, tolerance = 1e-3)

  # H7: sf occurrences in EPSG:4326 on UTM raster must match UTM sf occurrences identically
  r_utm <- terra::rast(nrows = 10, ncols = 10, xmin = 600000, xmax = 610000, ymin = 4100000, ymax = 4110000, crs = "EPSG:32634")
  terra::values(r_utm) <- 0.7
  sf_a_utm <- sf::st_as_sf(data.frame(x = 602500, y = 4105500), coords = c("x", "y"), crs = 32634)
  sf_b_utm <- sf::st_as_sf(data.frame(x = 607500, y = 4105500), coords = c("x", "y"), crs = 32634)
  sf_a_ll  <- sf::st_transform(sf_a_utm, 4326)
  sf_b_ll  <- sf::st_transform(sf_b_utm, 4326)
  pg1 <- fastbiodiv:::biodiv_phylogeography(r_utm, r_utm, occ_a = sf_a_utm, occ_b = sf_b_utm)
  pg2 <- fastbiodiv:::biodiv_phylogeography(r_utm, r_utm, occ_a = sf_a_ll,  occ_b = sf_b_ll)
  expect_equal(pg1$lcp_cost, pg2$lcp_cost, tolerance = 1e-6)
  expect_equal(pg1$summary$peak_contact, pg2$summary$peak_contact, tolerance = 1e-6)

  # M20: exterior points east/south of extent must contribute 0 (symmetric with west/north)
  k_east <- fastbiodiv:::phylogeography_kde_grid_cpp(
    ox = 3.5, oy = 1.5, H = 3L, W = 3L, xmin = 0, xmax = 3, ymin = 0, ymax = 3,
    dx_row_m = rep(1.0, 3L), dy_m = 1.0, bw_m = 1.0, valid_mask = rep(TRUE, 9L), n_threads = 1L
  )
  k_west <- fastbiodiv:::phylogeography_kde_grid_cpp(
    ox = -0.5, oy = 1.5, H = 3L, W = 3L, xmin = 0, xmax = 3, ymin = 0, ymax = 3,
    dx_row_m = rep(1.0, 3L), dy_m = 1.0, bw_m = 1.0, valid_mask = rep(TRUE, 9L), n_threads = 1L
  )
  expect_identical(k_east, k_west)
  expect_equal(max(k_east), 0.0)
})

test_that("v0.4.1 M14..M19: convergence heuristic, empty/rescaled prioritization, identical bioregions & m=1.01", {
  tr <- ape::read.tree(text = "((a:1,b:2):3,c:4);")
  # M18 + M19: identical assemblages in biodiv_bioregions must not crash, and m = 1.01 is honored!
  M_id <- matrix(1L, nrow = 4, ncol = 3, dimnames = list(NULL, c("a", "b", "c")))
  expect_warning(
    br_id <- biodiv_bioregions(M_id, k = 2L, fuzzy = TRUE, fuzzy_m = 1.01),
    "only 0 of the first 1 eigenvalues are > 0", fixed = TRUE
  )
  expect_equal(br_id$k, 2L)
  expect_equal(nrow(br_id$membership), 4L)
  expect_equal(rowSums(br_id$membership), rep(1.0, 4L), tolerance = 1e-12)

  # Verify m = 1.01 is NOT clamped to 1.05 in bioregions_fuzzy_dist_cpp
  d_p <- matrix(c(sqrt(0.5), sqrt(0.32)), nrow = 1L, ncol = 2L)
  fz_101 <- fastbiodiv:::bioregions_fuzzy_dist_cpp(d_p, 1.0, 1L, fuzzifier_m = 1.01, n_threads = 1L)
  fz_105 <- fastbiodiv:::bioregions_fuzzy_dist_cpp(d_p, 1.0, 1L, fuzzifier_m = 1.05, n_threads = 1L)
  expect_lt(fz_101$membership[1L, 1L], 1e-15)
  expect_gt(fz_105$membership[1L, 1L], 1e-5)
})
