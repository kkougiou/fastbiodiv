test_that("grouped CANAPE reports mobility diagnostics and warns on immobile non-singleton strata", {
  set.seed(101L)
  tr <- ape::rtree(6L, tip.label = paste0("sp", 1:6))

  # Two non-singleton groups of 4 identical rows each -> zero legal swaps
  mat_frozen <- rbind(
    matrix(rep(c(1L, 1L, 1L, 0L, 0L, 0L), each = 4L), nrow = 4L, ncol = 6L),
    matrix(rep(c(0L, 0L, 0L, 1L, 1L, 1L), each = 4L), nrow = 4L, ncol = 6L)
  )
  colnames(mat_frozen) <- paste0("sp", 1:6)
  grp <- c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L)

  expect_warning(
    res_bin <- biodiv_canape(mat_frozen, tr, n_rand = 19L, burnin_trades = 40L,
                             thin_trades = 10L, n_chains = 2L, seed = 11L,
                             n_threads = 1L, site_groups = grp),
    "0 effective trades"
  )
  expect_warning(
    res_bin2 <- biodiv_canape(mat_frozen, tr, n_rand = 19L, burnin_trades = 40L,
                              thin_trades = 10L, n_chains = 2L, seed = 11L,
                              n_threads = 2L, site_groups = grp),
    "0 effective trades"
  )
  expect_identical(res_bin$metadata$null_diagnostics, res_bin2$metadata$null_diagnostics)
  expect_true(res_bin$metadata$null_diagnostics$attempted_trades > 0)
  expect_identical(res_bin$metadata$null_diagnostics$effective_trades, 0)
  expect_identical(res_bin$metadata$null_diagnostics$n_movable_cells, 0L)
  expect_identical(res_bin$metadata$null_diagnostics$frozen_cell_fraction, 1.0)

  # Same immobile test for probabilistic CANAPE (continuous probabilities identical within groups)
  prob_frozen <- rbind(
    matrix(rep(c(0.9, 0.7, 0.4, 0.0, 0.0, 0.0), each = 4L), nrow = 4L, ncol = 6L),
    matrix(rep(c(0.0, 0.0, 0.0, 0.8, 0.5, 0.2), each = 4L), nrow = 4L, ncol = 6L)
  )
  colnames(prob_frozen) <- paste0("sp", 1:6)
  expect_warning(
    res_prob <- biodiv_canape_prob(prob_frozen, tr, n_rand = 19L, n_strata = 4L,
                                   burnin_trades = 40L, thin_trades = 10L,
                                   n_chains = 2L, seed = 11L, n_threads = 1L,
                                   site_groups = grp),
    "0 effective trades"
  )
  expect_identical(res_prob$metadata$null_diagnostics$effective_trades, 0)
  expect_identical(res_prob$metadata$null_diagnostics$n_movable_cells, 0L)
  expect_identical(res_prob$metadata$null_diagnostics$frozen_cell_fraction, 1.0)

  # Mobile strata: diagnostics report effective trades > 0 and 1T == 2T identity
  mat_mob <- rbind(
    c(1L, 0L, 1L, 0L, 1L, 0L),
    c(0L, 1L, 0L, 1L, 0L, 1L),
    c(1L, 1L, 0L, 0L, 1L, 0L),
    c(0L, 0L, 1L, 1L, 0L, 1L),
    c(1L, 0L, 0L, 1L, 1L, 0L),
    c(0L, 1L, 1L, 0L, 0L, 1L),
    c(1L, 1L, 0L, 1L, 0L, 0L),
    c(0L, 0L, 1L, 0L, 1L, 1L)
  )
  colnames(mat_mob) <- paste0("sp", 1:6)
  m1 <- biodiv_canape(mat_mob, tr, n_rand = 19L, burnin_trades = 80L,
                      thin_trades = 20L, n_chains = 2L, seed = 19L,
                      n_threads = 1L, site_groups = grp)
  m2 <- biodiv_canape(mat_mob, tr, n_rand = 19L, burnin_trades = 80L,
                      thin_trades = 20L, n_chains = 2L, seed = 19L,
                      n_threads = 2L, site_groups = grp)
  expect_identical(m1$metadata$null_diagnostics, m2$metadata$null_diagnostics)
  expect_true(m1$metadata$null_diagnostics$effective_trades > 0)
  expect_identical(m1$metadata$null_diagnostics$n_movable_cells, 8L)
  expect_identical(m1$metadata$null_diagnostics$frozen_cell_fraction, 0.0)
})

test_that("biodiv_zeta rejects duplicate site indices at both R and C++ boundaries", {
  mat <- rbind(
    c(1L, 1L, 0L, 0L),
    c(0L, 0L, 1L, 1L)
  )
  colnames(mat) <- paste0("sp", 1:4)
  sl <- biodiv_as_cube(mat)
  z_ok <- biodiv_zeta(sl, max_order = 2L, sites = c(1L, 2L), fit_decay = FALSE)
  expect_equal(z_ok$decay$zeta_val[2L], 0.0)

  expect_error(biodiv_zeta(sl, max_order = 2L, sites = c(1L, 1L, 2L)), "duplicate")
  expect_error(
    fastbiodiv:::zeta_u64_cpp(sl$bits_raw, as.numeric(sl$n_valid_cells), sl$n_species,
                              c(1L, 1L, 2L), 2L, 10L, 100L, 1L, 1L),
    "duplicate"
  )
})

test_that("biodiv_gstar rejects duplicate valid_cells and invalid dimensions at R and C++ boundaries", {
  expect_error(
    biodiv_gstar(c(1, 2, 3), valid_cells = c(1L, 1L, 2L), nrow = 2L, ncol = 2L, nsim = 9L),
    "duplicate"
  )
  expect_error(
    biodiv_gstar(c(1, 2), valid_cells = c(1L, 2L), nrow = 0L, ncol = 2L, nsim = 9L),
    "positive integer"
  )
  expect_error(
    biodiv_gstar(c(1, 2), valid_cells = c(1L, 9L), nrow = 2L, ncol = 2L, nsim = 9L),
    "out-of-range"
  )
  expect_error(
    fastbiodiv:::gstar_csr_cpp(c(1, 2, 3), c(1L, 1L, 2L), 2L, 2L, 8L, TRUE, 9L, 1L, 1L),
    "Duplicate"
  )
  expect_error(
    fastbiodiv:::gstar_csr_cpp(c(1, 2), c(1L, 2L), 0L, 2L, 8L, TRUE, 9L, 1L, 1L),
    "positive"
  )
})
