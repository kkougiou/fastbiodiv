test_that("quantised null distributions match phylospatial with explicit strata", {
  skip_if_not_installed("phylospatial")
  skip_if_not_installed("nullcat")
  skip_on_cran()

  # Kling (2025), doi:10.1111/2041-210X.70056; nullcat quantize/curvecat.
  # One probability per stratum makes the existing bin diagnostic an exact
  # production-draw observer, without adding an export or changing the engine.
  fixture <- req007_fixture()
  n_rand <- 199L
  n_iter <- 1000L
  fb_draws <- req007_fb_draws(fixture, n_rand, n_iter)
  oracle <- req007_ps_draws(fixture, n_rand, n_iter)
  prep <- nullcat::quantize_prep(fixture$probabilities, method = "curvecat",
                                fixed = "cell", breaks = fixture$breaks)
  expect_equal(as.vector(prep$strata) - 1L, as.vector(fixture$bins))

  # Verify the local observer against the unmodified public oracle.
  set.seed(27007L)
  expect_identical(do.call(phylospatial::ps_rand, oracle$arguments), oracle$summary)

  actual <- biodiv_canape_prob(
    fixture$probabilities, fixture$tree, clade_rule = "prob_union",
    n_strata = 5L, dequantize = "cell", n_rand = n_rand,
    burnin_trades = n_iter, thin_trades = n_iter, n_chains = n_rand,
    seed = 17007L, n_threads = 1L
  )$cells
  total_length <- sum(fixture$tree$edge.length)
  n_edges <- nrow(fixture$tree$edge)
  observed <- cbind(PE = actual$PE_obs / total_length,
                    RPE = actual$RPE / n_edges,
                    CE = actual$PE_alt / (total_length / n_edges))
  expect_equal(unname(observed), unname(oracle$observed), tolerance = 1e-12)
  upper <- req007_inclusive_p(fb_draws, observed)
  lower <- req007_inclusive_p(fb_draws, observed, lower = TRUE)
  # This pins the diagnostic draws to all production CANAPE tail counts.
  expect_equal(upper[, "PE"], actual$p_pe_o_hi, tolerance = 1e-14)
  expect_equal(upper[, "CE"], actual$p_pe_a_hi, tolerance = 1e-14)
  expect_equal(upper[, "RPE"], actual$p_rpe_hi, tolerance = 1e-14)
  expect_equal(lower[, "RPE"], actual$p_rpe_lo, tolerance = 1e-14)

  # Two one-sample DKW bounds + triangle inequality + union bound over
  # 48 cells x 3 metrics, family error <= 0.001 under distributional parity.
  # Chains restart independently. Cells within a draw are NOT independent;
  # the pooled check therefore also uses n_rand, never n_cells * n_rand.
  comparisons <- nrow(observed) * ncol(observed)
  cdf_tolerance <- 2 * sqrt(log(4 * comparisons / 0.001) / (2 * n_rand))
  for (metric in seq_len(ncol(observed))) {
    distances <- vapply(seq_len(nrow(observed)), function(cell) {
      req007_ks_distance(fb_draws[cell, metric, ], oracle$draws[cell, metric, ])
    }, numeric(1L))
    expect_lte(max(distances), cdf_tolerance)
    expect_lte(req007_ks_distance(fb_draws[, metric, ], oracle$draws[, metric, ]),
               cdf_tolerance)
  }
})
