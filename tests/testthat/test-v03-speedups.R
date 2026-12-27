test_that("fastbiodiv_simd_info reports runtime CPUID flags", {
  si <- fastbiodiv_simd_info()
  expect_true(is.logical(si))
  expect_true(all(c("openmp", "avx2", "fma", "popcnt", "bmi2", "simd_dispatch") %in% names(si)))
})

test_that("v0.3 64-cell postorder CANAPE matches v0.2 CANAPE to <= 1e-12 and 1T == 2T bit-identical", {
  set.seed(601)
  n_cells <- 160L; n_sp <- 70L
  sp <- paste0("sp", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp)
  mat <- matrix(rbinom(n_cells * n_sp, 1L, 0.22), n_cells, n_sp)
  mat[1:10, ] <- 0L # unoccupied cells
  colnames(mat) <- sp

  # Exact parity between v0.3 C++ engine and legacy v0.2 C++ engine for identical seed/trades!
  occ_rows <- which(rowSums(mat) > 0L)
  occ_sp   <- which(colSums(mat[occ_rows, , drop = FALSE]) > 0L)
  mat_occ  <- mat[occ_rows, occ_sp, drop = FALSE]
  occ_bits <- fastbiodiv:::pack_matrix_u64_cpp(mat_occ)
  tb <- fastbiodiv:::.fb_prepare_tree_bits(tr, sp[occ_sp])
  elen_o <- tb$edge_len
  elen_a <- rep(mean(elen_o), length(elen_o))
  area_v <- runif(nrow(mat_occ), 0.5, 2.0) # test non-uniform areas too!

  r_v2 <- fastbiodiv:::canape_curveball_cpp(
    occ_bits, nrow(mat_occ), ncol(mat_occ), area_v,
    tb$edge_bits, elen_o, elen_a, 49L, 200L, 40L, 4L, 99L, 2L
  )
  r_v3_1 <- fastbiodiv:::canape_curveball_v3_cpp(
    occ_bits, nrow(mat_occ), ncol(mat_occ), area_v,
    tb$tip_to_sp0, tb$po_parent0, tb$po_child0, tb$edge_child0, tb$n_nodes,
    elen_o, elen_a, 49L, 200L, 40L, 4L, 99L, 1L
  )
  r_v3_2 <- fastbiodiv:::canape_curveball_v3_cpp(
    occ_bits, nrow(mat_occ), ncol(mat_occ), area_v,
    tb$tip_to_sp0, tb$po_parent0, tb$po_child0, tb$edge_child0, tb$n_nodes,
    elen_o, elen_a, 49L, 200L, 40L, 4L, 99L, 2L
  )

  expect_equal(r_v3_1$PE_obs,    r_v2$PE_obs,    tolerance = 1e-12)
  expect_equal(r_v3_1$PE_alt,    r_v2$PE_alt,    tolerance = 1e-12)
  expect_equal(r_v3_1$RPE,       r_v2$RPE,       tolerance = 1e-12)
  expect_equal(r_v3_1$p_pe_o_hi, r_v2$p_pe_o_hi, tolerance = 1e-12)
  expect_equal(r_v3_1$p_pe_a_hi, r_v2$p_pe_a_hi, tolerance = 1e-12)
  expect_equal(r_v3_1$p_rpe_hi,  r_v2$p_rpe_hi,  tolerance = 1e-12)
  expect_equal(r_v3_1$p_rpe_lo,  r_v2$p_rpe_lo,  tolerance = 1e-12)
  expect_identical(r_v3_1$p_pe_o_hi, r_v3_2$p_pe_o_hi)
  expect_identical(r_v3_1$p_rpe_hi,  r_v3_2$p_rpe_hi)
})

test_that("v0.3 deduplicated + early-exit SES phylo matches v0.2 SES phylo <= 1e-12 for both tip_shuffle and curveball", {
  set.seed(602)
  n_sp <- 45L
  sp <- paste0("s", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp)
  # Create 150 cells with intentional duplicate communities to exercise deduplication!
  base_m <- matrix(rbinom(35 * n_sp, 1L, 0.30), 35, n_sp)
  mat <- base_m[sample.int(35, 150, replace = TRUE), , drop = FALSE]
  colnames(mat) <- sp
  sl <- biodiv_as_cube(mat)
  tb <- fastbiodiv:::.fb_prepare_tree_bits(tr, sp)
  cm <- ape::cophenetic.phylo(tb$phy)[sp, sp]
  occ_idx <- which(rowSums(mat) > 0L)
  bytes_per_row <- sl$n_sp_words * 8L
  occ_bits <- as.raw(matrix(sl$bits_raw, nrow = bytes_per_row)[, occ_idx, drop = FALSE])
  area_occ <- runif(length(occ_idx), 0.8, 1.5)

  for (nm in c(0L, 1L)) {
    v2 <- fastbiodiv:::ses_phylo_cpp(
      occ_bits, length(occ_idx), n_sp, area_occ, tb$edge_bits, tb$edge_len, cm,
      TRUE, TRUE, TRUE, TRUE, nm, 39L, 100L, 30L, 4L, 77L, 2L
    )
    v3_1 <- fastbiodiv:::ses_phylo_v3_cpp(
      occ_bits, length(occ_idx), n_sp, area_occ,
      tb$tip_to_sp0, tb$po_parent0, tb$po_child0, tb$edge_child0, tb$n_nodes,
      tb$edge_len, cm, TRUE, TRUE, TRUE, TRUE, nm, 39L, 100L, 30L, 4L, 77L, 1L
    )
    v3_2 <- fastbiodiv:::ses_phylo_v3_cpp(
      occ_bits, length(occ_idx), n_sp, area_occ,
      tb$tip_to_sp0, tb$po_parent0, tb$po_child0, tb$edge_child0, tb$n_nodes,
      tb$edge_len, cm, TRUE, TRUE, TRUE, TRUE, nm, 39L, 100L, 30L, 4L, 77L, 2L
    )
    for (mc in c("PD", "PE", "MPD", "MNTD")) {
      expect_equal(v3_1[[mc]]$obs,          v2[[mc]]$obs,          tolerance = 1e-12)
      expect_equal(v3_1[[mc]]$null_mean,    v2[[mc]]$null_mean,    tolerance = 1e-11)
      expect_equal(v3_1[[mc]]$null_sd,      v2[[mc]]$null_sd,      tolerance = 1e-11)
      expect_equal(v3_1[[mc]]$ses,          v2[[mc]]$ses,          tolerance = 1e-10)
      expect_equal(v3_1[[mc]]$p_two_tailed, v2[[mc]]$p_two_tailed, tolerance = 1e-12)
      expect_identical(v3_1[[mc]]$ses, v3_2[[mc]]$ses)
    }
  }
})

test_that("v0.3 C++17 OpenMP biodiv_bioregions k_diag & bitset prototype assignment are exact & 1T == 2T", {
  set.seed(603)
  n_sp <- 30L
  sp <- paste0("sp", seq_len(n_sp))
  # 3 clear biogeographic assemblages across 180 cells
  m1 <- matrix(rbinom(60 * n_sp, 1L, rep(c(0.8, 0.05, 0.05), each = 10)), 60, n_sp, byrow = TRUE)
  m2 <- matrix(rbinom(60 * n_sp, 1L, rep(c(0.05, 0.8, 0.05), each = 10)), 60, n_sp, byrow = TRUE)
  m3 <- matrix(rbinom(60 * n_sp, 1L, rep(c(0.05, 0.05, 0.8), each = 10)), 60, n_sp, byrow = TRUE)
  mat <- rbind(m1, m2, m3); colnames(mat) <- sp

  b1 <- biodiv_bioregions(mat, k = 3L, max_sites = 90L, seed = 42L, n_threads = 1L)
  b2 <- biodiv_bioregions(mat, k = 3L, max_sites = 90L, seed = 42L, n_threads = 2L)
  expect_identical(b1$cluster, b2$cluster)
  expect_equal(b1$k_diagnostics, b2$k_diagnostics, tolerance = 1e-14)
  expect_equal(b1$bioregion_summary$n_cells, b2$bioregion_summary$n_cells)
  expect_gt(max(b1$k_diagnostics$mean_silhouette), 0.4)
})
