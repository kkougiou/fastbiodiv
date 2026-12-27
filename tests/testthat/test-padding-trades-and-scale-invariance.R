test_that("Packed padding, trade support and invariance to changes of scale", {
  # Dirty species tail padding is rejected across slice ingress, temporal beta, alpha, EDGE, and zeta
  a <- biodiv_as_cube(matrix(1L, 1L, 1L, dimnames = list(NULL, "sp")))
  b <- a
  b$bits_raw[1L] <- as.raw(3L)
  expect_error(biodiv_as_cube(b), "dirty padding bits")
  expect_error(biodiv_beta_temporal(a, b), "dirty padding bits")
  expect_error(fastbiodiv:::zeta_u64_cpp(b$bits_raw, 1, 1L, 1L, 1L, 1L, 10L, 1L, 1L), "dirty padding bits")

  # 3x3 Latin square reaches all 12 valid fixed-margin states including column swap target
  M <- rbind(c(0L, 1L, 2L), c(1L, 2L, 0L), c(2L, 0L, 1L))
  target <- M[, c(2L, 1L, 3L)]
  key <- function(m) paste(m, collapse = ",")
  out <- lapply(seq_len(200L), function(s) fastbiodiv:::quantize_trade_step_cpp(M, 3L, 120L, s))
  expect_equal(length(unique(vapply(out, key, ""))), 12L)
  expect_true(any(vapply(out, function(x) identical(x, target), logical(1))))

  # Phylogenetic SES and CANAPE p-values are invariant under unit rescaling (1e-14 / 1e14)
  tr <- ape::read.tree(text = "((a:1,b:2):3,(c:4,d:8):5);")
  M4 <- rbind(c(1L, 1L, 0L, 0L), c(0L, 0L, 1L, 1L), c(1L, 0L, 1L, 0L))
  colnames(M4) <- tr$tip.label
  tiny <- tr
  tiny$edge.length <- tr$edge.length * 1e-14
  ses_a <- biodiv_ses_phylo(M4, tr, metrics = c("PD", "MPD", "MNTD"), n_rand = 99L, seed = 1L)
  ses_b <- biodiv_ses_phylo(M4, tiny, metrics = c("PD", "MPD", "MNTD"), n_rand = 99L, seed = 1L)
  expect_equal(ses_b$metrics$p_PD, ses_a$metrics$p_PD)
  expect_equal(ses_b$metrics$p_MPD, ses_a$metrics$p_MPD)
  expect_equal(ses_b$metrics$p_MNTD, ses_a$metrics$p_MNTD)
  expect_equal(ses_b$metrics$SES_PD, ses_a$metrics$SES_PD, tolerance = 1e-11)

  can_ref <- biodiv_canape(M4, tr, cell_area_km2 = 1, n_rand = 99L, burnin_trades = 30L, thin_trades = 10L, n_chains = 2L, seed = 1L)
  can_tiny <- biodiv_canape(M4, tiny, cell_area_km2 = 1, n_rand = 99L, burnin_trades = 30L, thin_trades = 10L, n_chains = 2L, seed = 1L)
  can_area <- biodiv_canape(M4, tr, cell_area_km2 = 1e14, n_rand = 99L, burnin_trades = 30L, thin_trades = 10L, n_chains = 2L, seed = 1L)
  expect_equal(can_tiny$cells$p_pe_o_hi, can_ref$cells$p_pe_o_hi)
  expect_equal(can_area$cells$p_pe_o_hi, can_ref$cells$p_pe_o_hi)

  # Gi* permutation p-values are invariant under positive rescaling (1e-14)
  xg <- c(rep(1, 9L), rep(0, 16L))
  ga <- fastbiodiv:::gstar_csr_cpp(xg, 1:25, 5L, 5L, 8L, TRUE, 199L, 12L, 1L)
  gb <- fastbiodiv:::gstar_csr_cpp(xg * 1e-14, 1:25, 5L, 5L, 8L, TRUE, 199L, 12L, 1L)
  expect_equal(gb$z, ga$z, tolerance = 1e-12)
  expect_equal(gb$p_sim, ga$p_sim)

  # quantize_trade_step_cpp validates n_bins in [2, 16] and bin values in [0, n_bins - 1]
  expect_error(
    fastbiodiv:::quantize_trade_step_cpp(matrix(0L, 2L, 2L), n_bins = 17L, n_trades = 1L, seed = 1L),
    "n_bins"
  )
  expect_error(
    fastbiodiv:::quantize_trade_step_cpp(matrix(c(0L, 3L, 1L, 0L), 2L, 2L), n_bins = 3L, n_trades = 1L, seed = 1L),
    "bin_mat"
  )
})
