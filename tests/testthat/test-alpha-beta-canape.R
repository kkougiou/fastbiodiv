test_that("biodiv_alpha matches dense Matrix/ape Faith PD, CWE, Rosauer PE, and exact [PE_bound_lo, PE_bound_hi] sandwich", {
  set.seed(201)
  n_c <- 80L; n_sp <- 70L # > 64 to span multiple uint64 words!
  sp_nms <- paste0("t", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  B <- matrix(rbinom(n_c * n_sp, 1L, 0.25), nrow = n_c, ncol = n_sp, dimnames = list(NULL, sp_nms))
  B[1:5, ] <- 0L # empty cells
  area_v <- runif(n_c, 0.5, 2.0)

  # Reference dense calculation via Matrix + ape
  nt <- length(tr$tip.label); nn <- tr$Nnode
  desc <- vector("list", nt + nn)
  for (i in seq_len(nt)) desc[[i]] <- i
  po <- ape::reorder.phylo(tr, "postorder")$edge
  for (r in seq_len(nrow(po))) desc[[po[r, 1L]]] <- c(desc[[po[r, 1L]]], desc[[po[r, 2L]]])
  M_te <- matrix(0L, nrow = nt, ncol = nrow(tr$edge))
  for (ei in seq_len(nrow(tr$edge))) M_te[desc[[tr$edge[ei, 2L]]], ei] <- 1L
  C_bin <- ((B[, tr$tip.label, drop = FALSE] %*% M_te) > 0) * 1.0
  sr_ref  <- rowSums(B)
  pd_ref  <- as.numeric(C_bin %*% tr$edge.length) / sum(tr$edge.length)
  pd_ref[sr_ref == 0] <- 0
  sp_a <- colSums(B * area_v)
  cl_a <- colSums(C_bin * area_v)
  we_ref  <- as.numeric(B %*% ifelse(sp_a > 0, 1 / sp_a, 0))
  cwe_ref <- ifelse(sr_ref > 0, we_ref / sr_ref, 0)
  pe_ref  <- as.numeric(C_bin %*% ifelse(cl_a > 0, tr$edge.length / cl_a, 0))
  pe_ref[sr_ref == 0] <- 0

  # 1. Within-domain exact parity (1T and 2T CRAN safe)
  a1 <- biodiv_alpha(B, tree = tr, cell_area_km2 = area_v, proportional_pd = TRUE, n_threads = 1L)
  a2 <- biodiv_alpha(B, tree = tr, cell_area_km2 = area_v, proportional_pd = TRUE, n_threads = 2L)
  expect_lt(max(abs(a1$metrics$SR  - sr_ref)),  1e-12)
  expect_lt(max(abs(a1$metrics$PD  - pd_ref)),  1e-12)
  expect_lt(max(abs(a1$metrics$WE  - we_ref)),  1e-12)
  expect_lt(max(abs(a1$metrics$CWE - cwe_ref)), 1e-12)
  expect_lt(max(abs(a1$metrics$PE  - pe_ref)),  1e-12)
  expect_lt(max(abs(a1$metrics$PE  - a2$metrics$PE)), 1e-14)

  # 2. Full-range external weighting + exact mathematical sandwich [PE_bound_lo <= PE <= PE_bound_hi]
  ext_km2 <- stats::setNames(sp_a * runif(n_sp, 1.5, 20.0) + 10.0, sample(sp_nms))
  af <- biodiv_alpha(B, tree = tr, cell_area_km2 = area_v, external_range_km2 = ext_km2, n_threads = 2L)
  expect_true(all(af$metrics$PE >= af$metrics$PE_bound_lo - 1e-12))
  expect_true(all(af$metrics$PE <= af$metrics$PE_bound_hi + 1e-12))
  expect_lt(max(abs(af$metrics$PE_within_domain - pe_ref)), 1e-12)

  # 3. Hotspots & persistent refugia
  hs <- biodiv_hotspots(a1$metrics$PE, futures = cbind(a1$metrics$PE, a1$metrics$PE * 0.8),
                        top_pcts = c(5, 10), refugia_rule = "strict")
  expect_equal(nrow(hs$summary), 2L)
  expect_equal(hs$summary$n_hotspot_cells, hs$summary$n_refugia_cells)
})

test_that("biodiv_beta_temporal matches exact Carvalho Jaccard & Baselga Sorensen and biodiv_gradient_shift works", {
  set.seed(202)
  n_c <- 60L; n_sp <- 30L
  sp_nms <- paste0("s", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  B0 <- matrix(rbinom(n_c * n_sp, 1L, 0.35), nrow = n_c, ncol = n_sp, dimnames = list(NULL, sp_nms))
  B1 <- matrix(rbinom(n_c * n_sp, 1L, 0.30), nrow = n_c, ncol = n_sp, dimnames = list(NULL, sp_nms))
  B0[1, ] <- 0L; B1[1, ] <- 0L # both empty -> NA

  bt_j <- biodiv_beta_temporal(B0, B1, tree = tr, family = "jaccard", dispersal = "unconstrained", n_threads = 2L)
  a <- rowSums(B0 * B1); b <- rowSums(B0) - a; cc <- rowSums(B1) - a; den <- a + b + cc
  expect_true(is.na(bt_j$metrics$Btotal_TD[1L]))
  expect_lt(max(abs(bt_j$metrics$Btotal_TD[-1L] - ((b + cc) / den)[-1L]), na.rm = TRUE), 1e-12)
  expect_lt(max(abs(bt_j$metrics$Brepl_TD[-1L]  - ((2 * pmin(b, cc)) / den)[-1L]), na.rm = TRUE), 1e-12)
  expect_lt(max(abs(bt_j$metrics$Brich_TD[-1L]  - (abs(b - cc) / den)[-1L]), na.rm = TRUE), 1e-12)

  # Minimal dispersal must have zero replacement (Brepl == 0 everywhere finite)
  bt_min <- biodiv_beta_temporal(B0, B1, tree = tr, family = "jaccard", dispersal = "minimal")
  expect_true(all(bt_min$metrics$Brepl_TD[is.finite(bt_min$metrics$Brepl_TD)] == 0))
  expect_true(all(bt_min$metrics$Brepl_PD[is.finite(bt_min$metrics$Brepl_PD)] == 0))

  # Sorensen Baselga family
  bt_s <- biodiv_beta_temporal(B0, B1, tree = tr, family = "sorensen", dispersal = "unconstrained")
  bsor_ref <- (b + cc) / (2 * a + b + cc)
  expect_lt(max(abs(bt_s$metrics$Btotal_TD[-1L] - bsor_ref[-1L]), na.rm = TRUE), 1e-12)

  # Gradient shift
  elev <- seq(200, 2400, length.out = n_c)
  gs <- biodiv_gradient_shift(B0, B1, gradient = elev)
  expect_equal(nrow(gs$per_species), n_sp)
  expect_equal(nrow(gs$summary), 2L)
})

test_that("biodiv_canape preserves exact Curveball marginals, filters empty rows, and is bit-identical across n_threads", {
  set.seed(203)
  n_c <- 90L; n_sp <- 25L
  sp_nms <- paste0("p", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  B <- matrix(rbinom(n_c * n_sp, 1L, 0.25), nrow = n_c, ncol = n_sp, dimnames = list(NULL, sp_nms))
  # Plant 5 empty rows and 2 absent species (must be safely filtered!)
  B[1:5, ] <- 0L
  B[, 1:2] <- 0L

  # Direct test of exact Curveball row & column marginal preservation!
  occ_m <- B[rowSums(B) > 0, colSums(B) > 0, drop = FALSE]
  raw_in <- fastbiodiv:::pack_matrix_u64_cpp(occ_m)
  raw_sw <- fastbiodiv:::curveball_step_cpp(raw_in, nrow(occ_m), ncol(occ_m), 5000L, seed = 42L)
  sw_m <- fastbiodiv:::unpack_species_u64_cpp(raw_sw, as.numeric(nrow(occ_m)), ncol(occ_m), seq_len(ncol(occ_m)))
  expect_identical(rowSums(sw_m), unname(rowSums(occ_m)))
  expect_identical(colSums(sw_m), unname(colSums(occ_m)))
  expect_false(identical(unname(sw_m), unname(occ_m))) # Actually randomized!

  # Full CANAPE: bit-identical across n_threads = 1 vs 2 (CRAN safe)
  c1 <- biodiv_canape(B, tree = tr, n_rand = 99L, burnin_trades = 400L, thin_trades = 50L,
                      n_chains = 4L, seed = 99L, n_threads = 1L)
  c2 <- biodiv_canape(B, tree = tr, n_rand = 99L, burnin_trades = 400L, thin_trades = 50L,
                      n_chains = 4L, seed = 99L, n_threads = 2L)
  expect_s3_class(c1, "biodiv_canape")
  expect_true(all(c1$cells$code[1:5] == 0L)) # Unoccupied rows stay 0L!
  expect_equal(c1$metadata$n_sp_present, n_sp - 2L)
  expect_identical(c1$cells$code, c2$cells$code)
  expect_identical(c1$cells$p_pe_o_hi, c2$cells$p_pe_o_hi)
  expect_identical(c1$cells$p_rpe_lo,  c2$cells$p_rpe_lo)
})

test_that("biodiv_alpha and biodiv_canape 4-thread determinism matches 1-thread (maintainer/CI)", {
  skip_on_cran()
  set.seed(203)
  n_c <- 90L; n_sp <- 70L
  sp_nms <- paste0("p", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  B <- matrix(rbinom(n_c * n_sp, 1L, 0.25), nrow = n_c, ncol = n_sp, dimnames = list(NULL, sp_nms))
  a1 <- biodiv_alpha(B, tree = tr, proportional_pd = TRUE, n_threads = 1L)
  a4 <- biodiv_alpha(B, tree = tr, proportional_pd = TRUE, n_threads = 4L)
  expect_identical(a1$metrics$PE, a4$metrics$PE)

  B2 <- B[, 1:25, drop = FALSE]; tr2 <- ape::keep.tip(tr, colnames(B2))
  c1 <- biodiv_canape(B2, tree = tr2, n_rand = 99L, burnin_trades = 400L, thin_trades = 50L,
                      n_chains = 4L, seed = 99L, n_threads = 1L)
  c4 <- biodiv_canape(B2, tree = tr2, n_rand = 99L, burnin_trades = 400L, thin_trades = 50L,
                      n_chains = 4L, seed = 99L, n_threads = 4L)
  expect_identical(c1$cells$code, c4$cells$code)
  expect_identical(c1$cells$p_pe_o_hi, c4$cells$p_pe_o_hi)
})
