test_that("biodiv_canape length-1 multiPhylo matches single-phylo bit-for-bit (with and without RPD, uniform and variable area)", {
  set.seed(301L)
  tr <- ape::rtree(12L, tip.label = paste0("sp", 1:12))
  tr$edge.length <- stats::runif(nrow(tr$edge), 0.1, 2.5)
  mp1 <- structure(list(t1 = tr), class = "multiPhylo")

  n_cells <- 45L
  B <- matrix(as.integer(stats::runif(n_cells * 12L) > 0.65), nrow = n_cells, ncol = 12L,
              dimnames = list(NULL, paste0("sp", 1:12)))
  B[1L, ] <- 0L
  B[2L, ] <- 0L
  for (j in seq_len(12L)) B[j + 2L, j] <- 1L
  area_v <- stats::runif(n_cells, 0.5, 4.0)

  # include_rpd = FALSE, uniform area
  s0 <- biodiv_canape(B, tr, n_rand = 39L, burnin_trades = 120L, thin_trades = 15L,
                      n_chains = 4L, include_rpd = FALSE, seed = 41L, n_threads = 1L)
  m0 <- biodiv_canape(B, mp1, n_rand = 39L, burnin_trades = 120L, thin_trades = 15L,
                      n_chains = 4L, include_rpd = FALSE, seed = 41L, n_threads = 1L)
  expect_s3_class(m0, "biodiv_canape")
  expect_true(isTRUE(m0$metadata$multi_tree))
  expect_identical(m0$metadata$n_trees, 1L)
  expect_null(m0$per_tree_codes)
  expect_false("per_tree_codes" %in% names(m0))

  expect_identical(m0$cells$code, s0$cells$code)
  expect_identical(m0$cells$modal_code, s0$cells$code)
  expect_identical(m0$cells$modal_class, s0$cells$class)
  expect_identical(m0$cells$PE_obs, s0$cells$PE_obs)
  expect_identical(m0$cells$PE_obs_q500, s0$cells$PE_obs)
  expect_identical(m0$cells$PE_obs_q025, s0$cells$PE_obs)
  expect_identical(m0$cells$PE_obs_q975, s0$cells$PE_obs)
  expect_identical(m0$cells$PE_alt, s0$cells$PE_alt)
  expect_identical(m0$cells$RPE, s0$cells$RPE)
  expect_identical(m0$cells$RPE_q500, s0$cells$RPE)
  expect_identical(m0$cells$p_pe_o_hi, s0$cells$p_pe_o_hi)
  expect_identical(m0$cells$p_pe_a_hi, s0$cells$p_pe_a_hi)
  expect_identical(m0$cells$p_rpe_hi, s0$cells$p_rpe_hi)
  expect_identical(m0$cells$p_rpe_lo, s0$cells$p_rpe_lo)
  expect_true(all(m0$cells$class_stability == 1.0))
  expect_true(all(m0$cells$class_entropy == 0.0))

  # include_rpd = TRUE, variable area
  s1 <- biodiv_canape(B, tr, cell_area_km2 = area_v, n_rand = 39L, burnin_trades = 120L,
                      thin_trades = 15L, n_chains = 4L, include_rpd = TRUE, seed = 43L, n_threads = 1L)
  m1 <- biodiv_canape(B, mp1, cell_area_km2 = area_v, n_rand = 39L, burnin_trades = 120L,
                      thin_trades = 15L, n_chains = 4L, include_rpd = TRUE, seed = 43L, n_threads = 1L)
  expect_identical(m1$cells$code, s1$cells$code)
  expect_identical(m1$cells$PE_obs, s1$cells$PE_obs)
  expect_identical(m1$cells$RPE, s1$cells$RPE)
  expect_identical(m1$cells$PD_obs, s1$cells$PD_obs)
  expect_identical(m1$cells$PD_obs_q500, s1$cells$PD_obs)
  expect_identical(m1$cells$RPD, s1$cells$RPD)
  expect_identical(m1$cells$RPD_q500, s1$cells$RPD)
  expect_identical(m1$cells$p_pe_o_hi, s1$cells$p_pe_o_hi)
  expect_identical(m1$cells$p_pe_a_hi, s1$cells$p_pe_a_hi)
  expect_identical(m1$cells$p_rpe_hi, s1$cells$p_rpe_hi)
  expect_identical(m1$cells$p_rpe_lo, s1$cells$p_rpe_lo)
  expect_identical(m1$cells$p_pd_o_hi, s1$cells$p_pd_o_hi)
  expect_identical(m1$cells$p_pd_o_lo, s1$cells$p_pd_o_lo)
  expect_identical(m1$cells$p_rpd_hi, s1$cells$p_rpd_hi)
  expect_identical(m1$cells$p_rpd_lo, s1$cells$p_rpd_lo)
})

test_that("biodiv_canape M=20 multiPhylo matches independent per-tree loop to <= 1e-12 and satisfies posterior invariants", {
  set.seed(305L)
  base_tr <- ape::rtree(14L, tip.label = paste0("sp", 1:14))
  base_tr$edge.length <- stats::runif(nrow(base_tr$edge), 0.1, 2.0)

  # Build M = 20 posterior trees mixing shared clades, branch-length noise, and topology swaps
  M <- 20L
  tree_list <- vector("list", M)
  for (m in seq_len(M)) {
    tr_m <- base_tr
    if (m %% 4L == 0L) {
      tr_m <- ape::rtree(14L, tip.label = sample(paste0("sp", 1:14)))
    }
    tr_m$edge.length <- pmax(0.01, tr_m$edge.length * stats::rlnorm(nrow(tr_m$edge), 0, 0.25))
    tree_list[[m]] <- tr_m
  }
  names(tree_list) <- paste0("post_", seq_len(M))
  mp <- structure(tree_list, class = "multiPhylo")

  # Include 2 extra absent species (sp13, sp14) + 3 unoccupied cells to verify pruning and alignment
  n_cells <- 55L
  B <- matrix(as.integer(stats::runif(n_cells * 14L) > 0.62), nrow = n_cells, ncol = 14L,
              dimnames = list(NULL, paste0("sp", 1:14)))
  B[, 13:14] <- 0L
  B[1:3, ] <- 0L
  for (j in 1:12) B[j + 3L, j] <- 1L
  occ_idx <- which(rowSums(B) > 0L)

  mp_res <- biodiv_canape(B, mp, n_rand = 39L, burnin_trades = 100L, thin_trades = 12L,
                          n_chains = 4L, include_rpd = TRUE, seed = 77L, n_threads = 1L,
                          return_per_tree = TRUE, tree_block = 6L)

  expect_true(isTRUE(mp_res$metadata$multi_tree))
  expect_identical(mp_res$metadata$n_trees, M)
  expect_lt(mp_res$metadata$n_unique_clades, mp_res$metadata$n_total_edges)
  expect_true(is.matrix(mp_res$per_tree_codes))
  expect_identical(dim(mp_res$per_tree_codes), c(length(occ_idx), M))
  expect_identical(colnames(mp_res$per_tree_codes), names(tree_list))

  # Independent per-tree single-phylo loop using the identical RNG seed (identical null draws!)
  per_res <- lapply(tree_list, function(tr_m) {
    biodiv_canape(B, tr_m, n_rand = 39L, burnin_trades = 100L, thin_trades = 12L,
                  n_chains = 4L, include_rpd = TRUE, seed = 77L, n_threads = 1L)
  })

  codes_mat <- do.call(cbind, lapply(per_res, function(z) z$cells$code[occ_idx]))
  pe_mat    <- do.call(cbind, lapply(per_res, function(z) z$cells$PE_obs[occ_idx]))
  rpe_mat   <- do.call(cbind, lapply(per_res, function(z) z$cells$RPE[occ_idx]))
  rpd_mat   <- do.call(cbind, lapply(per_res, function(z) z$cells$RPD[occ_idx]))

  expect_identical(unname(mp_res$per_tree_codes), unname(codes_mat))

  # Posterior probabilities, modal_code, stability, entropy
  p_cols <- c("P_Unoccupied", "P_NS", "P_Neo", "P_Paleo", "P_Mixed", "P_Super")
  P_mat <- as.matrix(mp_res$cells[, p_cols])
  expect_equal(rowSums(P_mat), rep(1.0, n_cells), tolerance = 1e-12)
  expect_true(all(mp_res$cells$P_Unoccupied[1:3] == 1.0))
  expect_true(all(mp_res$cells$P_Unoccupied[occ_idx] == 0.0))

  for (k in 1:5) {
    expected_pk <- rowMeans(codes_mat == k)
    expect_equal(mp_res$cells[[p_cols[k + 1L]]][occ_idx], expected_pk, tolerance = 1e-12)
  }

  expect_true(all(mp_res$cells$class_stability >= 0.0 & mp_res$cells$class_stability <= 1.0))
  expect_true(all(mp_res$cells$class_entropy >= 0.0 & mp_res$cells$class_entropy <= 1.0))

  exp_stab <- apply(P_mat[occ_idx, 2:6, drop = FALSE], 1L, max)
  expect_equal(mp_res$cells$class_stability[occ_idx], exp_stab, tolerance = 1e-12)
  exp_ent <- apply(P_mat[occ_idx, 2:6, drop = FALSE], 1L, function(pr) {
    pos <- pr[pr > 0]
    -sum(pos * log(pos)) / log(5.0)
  })
  expect_equal(mp_res$cells$class_entropy[occ_idx], exp_ent, tolerance = 1e-12)

  # Exact Type-7 posterior quantiles
  q_rows <- function(mat, p) apply(mat, 1L, stats::quantile, probs = p, type = 7L, na.rm = TRUE, names = FALSE)
  expect_equal(mp_res$cells$PE_obs_q025[occ_idx], q_rows(pe_mat, 0.025), tolerance = 1e-12)
  expect_equal(mp_res$cells$PE_obs_q500[occ_idx], q_rows(pe_mat, 0.500), tolerance = 1e-12)
  expect_equal(mp_res$cells$PE_obs_q975[occ_idx], q_rows(pe_mat, 0.975), tolerance = 1e-12)
  expect_equal(mp_res$cells$RPE_q025[occ_idx],    q_rows(rpe_mat, 0.025), tolerance = 1e-12)
  expect_equal(mp_res$cells$RPE_q500[occ_idx],    q_rows(rpe_mat, 0.500), tolerance = 1e-12)
  expect_equal(mp_res$cells$RPE_q975[occ_idx],    q_rows(rpe_mat, 0.975), tolerance = 1e-12)
  expect_equal(mp_res$cells$RPD_q025[occ_idx],    q_rows(rpd_mat, 0.025), tolerance = 1e-12)
  expect_equal(mp_res$cells$RPD_q500[occ_idx],    q_rows(rpd_mat, 0.500), tolerance = 1e-12)
  expect_equal(mp_res$cells$RPD_q975[occ_idx],    q_rows(rpd_mat, 0.975), tolerance = 1e-12)

  # Thread invariance (1T == 2T on CRAN, 1T == 8T off-CRAN) and tree_block invariance
  mp_2t <- biodiv_canape(B, mp, n_rand = 39L, burnin_trades = 100L, thin_trades = 12L,
                         n_chains = 4L, include_rpd = TRUE, seed = 77L, n_threads = 2L,
                         return_per_tree = TRUE, tree_block = 32L)
  expect_identical(mp_res$cells, mp_2t$cells)
  expect_identical(mp_res$per_tree_codes, mp_2t$per_tree_codes)
})

test_that("biodiv_canape multiPhylo is bit-identical across 1T and 8T", {
  skip_on_cran()
  set.seed(309L)
  base_tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  mp <- structure(lapply(1:8, function(k) {
    tr <- base_tr
    tr$edge.length <- pmax(0.01, stats::runif(nrow(tr$edge), 0.1, 2.0))
    tr
  }), class = "multiPhylo")
  B <- matrix(as.integer(stats::runif(40L * 10L) > 0.6), nrow = 40L, ncol = 10L,
              dimnames = list(NULL, paste0("sp", 1:10)))
  for (j in 1:10) B[j, j] <- 1L

  r1 <- biodiv_canape(B, mp, n_rand = 39L, burnin_trades = 80L, thin_trades = 10L,
                      n_chains = 8L, include_rpd = TRUE, seed = 91L, n_threads = 1L,
                      return_per_tree = TRUE)
  r8 <- biodiv_canape(B, mp, n_rand = 39L, burnin_trades = 80L, thin_trades = 10L,
                      n_chains = 8L, include_rpd = TRUE, seed = 91L, n_threads = 8L,
                      return_per_tree = TRUE)
  expect_identical(r1$cells, r8$cells)
  expect_identical(r1$per_tree_codes, r8$per_tree_codes)
})

test_that("biodiv_canape multiPhylo handles SpatRaster as_raster, early-return, validation errors, and print", {
  set.seed(311L)
  r0 <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:32634")
  lyrs <- lapply(1:6, function(k) {
    v <- as.integer(stats::runif(36L) > 0.55)
    v[1:2] <- 0L
    v[k + 2L] <- 1L
    r <- terra::rast(r0); terra::values(r) <- v; names(r) <- paste0("sp", k); r
  })
  stk <- terra::rast(lyrs)
  mp <- structure(lapply(1:4, function(k) ape::rtree(6L, tip.label = paste0("sp", 1:6))),
                  class = "multiPhylo")

  res_r <- biodiv_canape(stk, mp, n_rand = 29L, burnin_trades = 60L, thin_trades = 10L,
                         n_chains = 2L, as_raster = TRUE, seed = 17L, n_threads = 1L)
  expect_s4_class(res_r$raster, "SpatRaster")
  expect_true(all(c("modal_code", "class_stability", "class_entropy", "P_Neo", "PE_obs_q500", "RPE_q500", "RPD_q500")
                  %in% names(res_r$raster)))
  expect_true(terra::is.factor(res_r$raster[[1L]]))
  expect_output(print(res_r), "multiPhylo: 4 trees")

  # Early-return with < 2 occupied cells
  m_small <- matrix(0L, nrow = 4L, ncol = 6L, dimnames = list(NULL, paste0("sp", 1:6)))
  m_small[1L, 1:2] <- 1L
  res_e <- biodiv_canape(m_small, mp, n_rand = 19L, return_per_tree = TRUE)
  expect_true(isTRUE(res_e$metadata$skipped))
  expect_true(isTRUE(res_e$metadata$multi_tree))
  expect_identical(dim(res_e$per_tree_codes), c(1L, 4L))
  expect_true(is.na(res_e$cells$modal_code[1L]))
  expect_identical(res_e$cells$modal_code[2L], 0L)

  # Validation errors
  mp_empty <- structure(list(), class = "multiPhylo")
  expect_error(biodiv_canape(m_small, mp_empty), "at least one")
  expect_error(biodiv_canape(stk, mp, tree_block = 0L), "positive integer")
  expect_error(biodiv_canape(stk, mp, return_per_tree = NA), "logical")
  mp_bad <- mp
  mp_bad[[2L]]$edge.length[1L] <- -0.1
  expect_error(biodiv_canape(stk, mp_bad), "non-negative")
})
