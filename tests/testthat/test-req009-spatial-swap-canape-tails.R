test_that("REQ-009: spatial_swap returns exact one-sided PE, PE_alt and RPE tail counts and p-values", {
  set.seed(909L)
  tr <- ape::rtree(12L, tip.label = paste0("sp", 1:12))
  tr$edge.length <- stats::runif(nrow(tr$edge), 0.1, 3.0)

  r0 <- terra::rast(nrows = 8L, ncols = 8L, xmin = 0, xmax = 8000, ymin = 0, ymax = 8000, crs = "EPSG:32634")
  lyrs <- lapply(1:12, function(k) {
    v <- as.integer(stats::runif(64L) > 0.55)
    v[1L] <- 0L
    v[64L] <- 0L
    v[k + 1L] <- 1L
    r <- terra::rast(r0)
    terra::values(r) <- v
    names(r) <- paste0("sp", k)
    r
  })
  stk <- terra::rast(lyrs)

  n_rand <- 49L
  res <- biodiv_ses_phylo(
    stk, tr, metrics = c("PD", "PE"), null_model = "spatial_swap",
    spatial_radius_cells = 3L, n_rand = n_rand,
    burnin_trades = 80L, thin_trades = 15L, n_chains = 4L,
    seed = 9091L, n_threads = 1L
  )

  expect_true("canape_tails" %in% names(res))
  ct <- res$canape_tails
  expect_s3_class(ct, "data.frame")
  expect_identical(nrow(ct), nrow(res$metrics))

  req_cols <- c(
    "PE_obs", "PE_alt", "RPE",
    "n_pe_o_hi", "n_pe_o_lo", "n_pe_o_valid",
    "n_pe_a_hi", "n_pe_a_lo", "n_pe_a_valid",
    "n_rpe_hi", "n_rpe_lo", "n_rpe_valid",
    "p_pe_o_hi", "p_pe_o_lo",
    "p_pe_a_hi", "p_pe_a_lo",
    "p_rpe_hi", "p_rpe_lo"
  )
  expect_true(all(req_cols %in% names(ct)))

  # Unoccupied cells are NA; occupied cells match biodiv_canape observed PE_obs / PE_alt / RPE
  occ <- which(is.finite(res$metrics$PE))
  unocc <- setdiff(seq_len(nrow(ct)), occ)
  expect_true(length(unocc) >= 2L)
  expect_true(all(is.na(ct$PE_obs[unocc])))
  expect_true(all(is.na(ct$n_pe_o_hi[unocc])))
  expect_true(all(is.na(ct$p_rpe_lo[unocc])))

  can_ref <- biodiv_canape(stk, tr, n_rand = 19L, burnin_trades = 20L, thin_trades = 5L,
                           n_chains = 2L, seed = 1L, n_threads = 1L)
  expect_equal(ct$PE_obs[occ], res$metrics$PE[occ], tolerance = 0)
  expect_equal(ct$PE_obs[occ], can_ref$cells$PE_obs[occ], tolerance = 1e-12)
  expect_equal(ct$PE_alt[occ], can_ref$cells$PE_alt[occ], tolerance = 1e-12)
  expect_equal(ct$RPE[occ], can_ref$cells$RPE[occ], tolerance = 1e-12)

  # Exact integer tail-count invariants and add-one p-value identities
  for (pfx in c("pe_o", "pe_a", "rpe")) {
    nh <- ct[[paste0("n_", pfx, "_hi")]][occ]
    nl <- ct[[paste0("n_", pfx, "_lo")]][occ]
    nv <- ct[[paste0("n_", pfx, "_valid")]][occ]
    ph <- ct[[paste0("p_", pfx, "_hi")]][occ]
    pl <- ct[[paste0("p_", pfx, "_lo")]][occ]
    expect_true(is.integer(nh) && is.integer(nl) && is.integer(nv))
    expect_true(all(nv == n_rand))
    expect_true(all(nh >= 0L & nh <= nv))
    expect_true(all(nl >= 0L & nl <= nv))
    # Inclusive ties: every draw is either >= obs - tol or <= obs + tol (or both)
    expect_true(all(nh + nl >= nv))
    expect_equal(ph, (nh + 1.0) / (nv + 1.0), tolerance = 1e-15)
    expect_equal(pl, (nl + 1.0) / (nv + 1.0), tolerance = 1e-15)
  }

  # Exact identity between two-sided p_PE and exact one-sided PE tails
  expect_equal(
    res$metrics$p_PE[occ],
    pmin(1.0, 2.0 * pmin(ct$p_pe_o_hi[occ], ct$p_pe_o_lo[occ])),
    tolerance = 1e-15
  )

  # Heuristic SES>0 ? p/2 : 1 is strictly NOT equal to exact p_pe_o_hi on negative-SES cells
  neg_ses <- occ[is.finite(res$metrics$SES_PE[occ]) & res$metrics$SES_PE[occ] < 0]
  expect_true(length(neg_ses) > 0L)
  heur <- ifelse(res$metrics$SES_PE[neg_ses] > 0, res$metrics$p_PE[neg_ses] / 2, 1.0)
  expect_true(any(abs(ct$p_pe_o_hi[neg_ses] - heur) > 1e-6))

  # Branch-length scale invariance of tail counts (1e-5 and 1e+5)
  tr_lo <- tr; tr_lo$edge.length <- tr$edge.length * 1e-5
  tr_hi <- tr; tr_hi$edge.length <- tr$edge.length * 1e+5
  res_lo <- biodiv_ses_phylo(stk, tr_lo, metrics = "PE", null_model = "spatial_swap",
                             spatial_radius_cells = 3L, n_rand = n_rand,
                             burnin_trades = 80L, thin_trades = 15L, n_chains = 4L,
                             seed = 9091L, n_threads = 1L)
  res_hi <- biodiv_ses_phylo(stk, tr_hi, metrics = "PE", null_model = "spatial_swap",
                             spatial_radius_cells = 3L, n_rand = n_rand,
                             burnin_trades = 80L, thin_trades = 15L, n_chains = 4L,
                             seed = 9091L, n_threads = 1L)
  for (col in c("n_pe_o_hi", "n_pe_o_lo", "n_pe_a_hi", "n_pe_a_lo", "n_rpe_hi", "n_rpe_lo")) {
    expect_identical(res_lo$canape_tails[[col]], ct[[col]])
    expect_identical(res_hi$canape_tails[[col]], ct[[col]])
  }

  # Edge cases: n_rand = 0 returns NA counts/p-values; PD-only or non-spatial_swap omits canape_tails
  res0 <- biodiv_ses_phylo(stk, tr, metrics = "PE", null_model = "spatial_swap",
                           spatial_radius_cells = 3L, n_rand = 0L, seed = 9091L)
  expect_true("canape_tails" %in% names(res0))
  expect_true(all(is.na(res0$canape_tails$n_pe_o_hi)))
  expect_true(all(is.na(res0$canape_tails$p_pe_o_hi)))

  res_pd <- biodiv_ses_phylo(stk, tr, metrics = "PD", null_model = "spatial_swap",
                             spatial_radius_cells = 3L, n_rand = 9L, seed = 9091L)
  expect_false("canape_tails" %in% names(res_pd))

  res_cb <- biodiv_ses_phylo(stk, tr, metrics = "PE", null_model = "curveball",
                             n_rand = 9L, seed = 9091L)
  expect_false("canape_tails" %in% names(res_cb))

  # Length-1 multiPhylo bit-identical to single phylo, and 1T == 2T bit-identical
  mp1 <- structure(list(t1 = tr), class = "multiPhylo")
  res_mp1 <- biodiv_ses_phylo(stk, mp1, metrics = c("PD", "PE"), null_model = "spatial_swap",
                              spatial_radius_cells = 3L, n_rand = n_rand,
                              burnin_trades = 80L, thin_trades = 15L, n_chains = 4L,
                              seed = 9091L, n_threads = 1L)
  expect_identical(res_mp1$canape_tails, ct)

  res_2t <- biodiv_ses_phylo(stk, tr, metrics = c("PD", "PE"), null_model = "spatial_swap",
                             spatial_radius_cells = 3L, n_rand = n_rand,
                             burnin_trades = 80L, thin_trades = 15L, n_chains = 4L,
                             seed = 9091L, n_threads = 2L)
  expect_identical(res_2t$canape_tails, ct)
})

test_that("REQ-009: spatial_swap multiPhylo canape_tails is bit-identical across 1T and 8T", {
  skip_on_cran()
  set.seed(911L)
  base_tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  mp <- structure(lapply(1:5, function(k) {
    tr <- base_tr
    tr$edge.length <- pmax(0.05, stats::runif(nrow(tr$edge), 0.1, 2.0))
    tr
  }), class = "multiPhylo")

  r0 <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:32634")
  lyrs <- lapply(1:10, function(k) {
    v <- as.integer(stats::runif(36L) > 0.5)
    v[1L] <- 0L
    v[k + 1L] <- 1L
    r <- terra::rast(r0)
    terra::values(r) <- v
    names(r) <- paste0("sp", k)
    r
  })
  stk <- terra::rast(lyrs)

  s1 <- biodiv_ses_phylo(stk, mp, metrics = "PE", null_model = "spatial_swap",
                         spatial_radius_cells = 2L, n_rand = 39L,
                         burnin_trades = 60L, thin_trades = 10L, n_chains = 8L,
                         seed = 9111L, n_threads = 1L)
  s8 <- biodiv_ses_phylo(stk, mp, metrics = "PE", null_model = "spatial_swap",
                         spatial_radius_cells = 2L, n_rand = 39L,
                         burnin_trades = 60L, thin_trades = 10L, n_chains = 8L,
                         seed = 9111L, n_threads = 8L)
  expect_identical(s1$canape_tails, s8$canape_tails)

  # Verify M-tree counts sum across trees and p_* match mean per-tree one-sided p-values
  per <- lapply(mp, function(tr_m) {
    biodiv_ses_phylo(stk, tr_m, metrics = "PE", null_model = "spatial_swap",
                     spatial_radius_cells = 2L, n_rand = 39L,
                     burnin_trades = 60L, thin_trades = 10L, n_chains = 8L,
                     seed = 9111L, n_threads = 1L)$canape_tails
  })
  occ <- which(is.finite(s1$metrics$PE))
  for (col in c("n_pe_o_hi", "n_pe_o_lo", "n_pe_o_valid",
                "n_pe_a_hi", "n_pe_a_lo", "n_pe_a_valid",
                "n_rpe_hi", "n_rpe_lo", "n_rpe_valid")) {
    exp_sum <- Reduce(`+`, lapply(per, function(d) d[[col]][occ]))
    expect_identical(s1$canape_tails[[col]][occ], as.integer(exp_sum))
  }
  for (col in c("p_pe_o_hi", "p_pe_o_lo", "p_pe_a_hi", "p_pe_a_lo", "p_rpe_hi", "p_rpe_lo")) {
    exp_mean <- Reduce(`+`, lapply(per, function(d) d[[col]][occ])) / length(mp)
    expect_equal(s1$canape_tails[[col]][occ], exp_mean, tolerance = 1e-15)
  }
})
