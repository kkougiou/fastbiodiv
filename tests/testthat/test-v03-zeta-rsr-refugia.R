test_that("biodiv_zeta exact combinations match analytical Hui & McGeoch (2014) <= 1e-12 and MC 1T == 2T", {
  set.seed(701)
  n_sites <- 16L; n_sp <- 40L
  mat <- matrix(rbinom(n_sites * n_sp, 1L, 0.35), n_sites, n_sp)
  colnames(mat) <- paste0("sp", seq_len(n_sp))

  z_ex <- biodiv_zeta(mat, max_order = 5L, exact_cap = 100000L, n_threads = 2L)
  expect_s3_class(z_ex, "biodiv_zeta")
  expect_true(all(z_ex$decay$exact))
  expect_true(all(diff(z_ex$decay$zeta_val) <= 1e-12)) # monotonically non-increasing!

  # Exact analytical Hui & McGeoch (2014) combinatorics verification for orders k = 1..4
  for (k in 1:4) {
    cmb <- utils::combn(n_sites, k)
    shared <- apply(cmb, 2L, function(idx) sum(colSums(mat[idx, , drop = FALSE]) == k))
    expect_equal(z_ex$decay$zeta_val[k], mean(shared), tolerance = 1e-12)
    expect_equal(z_ex$decay$zeta_sd[k],  stats::sd(shared), tolerance = 1e-12)
  }

  # Deterministic Monte Carlo mode (exact_cap = 1 -> forces MC for k >= 2): 1T == 2T bit-identical!
  z_mc1 <- biodiv_zeta(mat, max_order = 5L, sam = 400L, exact_cap = 1L, seed = 42L, n_threads = 1L)
  z_mc2 <- biodiv_zeta(mat, max_order = 5L, sam = 400L, exact_cap = 1L, seed = 42L, n_threads = 2L)
  expect_identical(z_mc1$decay$zeta_val, z_mc2$decay$zeta_val)
  expect_identical(z_mc1$decay$zeta_sd,  z_mc2$decay$zeta_sd)
  expect_true(z_mc1$best_model %in% c("exponential", "power_law"))
})

test_that("biodiv_rsr matches exact mathematical definitions", {
  set.seed(702)
  n_cells <- 90L; n_sp <- 25L
  sp <- paste0("sp", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp)
  mat <- matrix(rbinom(n_cells * n_sp, 1L, 0.3), n_cells, n_sp)
  colnames(mat) <- sp
  bio <- biodiv_bioregions(mat, k = 3L, seed = 1L)

  rsr <- biodiv_rsr(mat, tree = tr, bioregions = bio, n_threads = 2L)
  expect_s3_class(rsr, "biodiv_rsr")
  expect_true(all(c("SR", "RSR", "RSR_mean", "PRSR") %in% names(rsr$cells)))
  expect_equal(nrow(rsr$bioregion_summary), 3L)
  expect_true(all(rsr$bioregion_summary$ED_sum > 0))

  # Analytical RSR check: sum_{s in cell} 1 / range_s
  rng_s <- colSums(mat)
  exp_rsr <- as.numeric(mat %*% ifelse(rng_s > 0, 1.0 / rng_s, 0.0))
  expect_equal(rsr$cells$RSR, exp_rsr, tolerance = 1e-12)
})
