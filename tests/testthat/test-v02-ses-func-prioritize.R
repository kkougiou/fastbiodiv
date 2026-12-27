test_that("biodiv_ses_phylo matches exact MPD/MNTD/PD formulas and is thread-invariant", {
  set.seed(41)
  n_sp <- 16L
  sp_nms <- paste0("sp_", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  coph <- ape::cophenetic.phylo(tr)[sp_nms, sp_nms]

  mat <- matrix(0L, nrow = 25L, ncol = n_sp, dimnames = list(NULL, sp_nms))
  for (i in 1:25) mat[i, sample.int(n_sp, 5L)] <- 1L
  mat[25, ] <- 0L  # Unoccupied cell must remain NA!

  s1 <- biodiv_ses_phylo(mat, tr, null_model = "tip_shuffle", n_rand = 99L, seed = 7L, n_threads = 1L)
  s2 <- biodiv_ses_phylo(mat, tr, null_model = "tip_shuffle", n_rand = 99L, seed = 7L, n_threads = 2L)
  expect_s3_class(s1, "biodiv_ses")
  expect_equal(s1$metrics, s2$metrics, tolerance = 1e-13)
  expect_true(is.na(s1$metrics$SES_PD[25]))

  # Hand-verify exact observed MPD & MNTD on cell 1
  sp1 <- which(mat[1, ] == 1L)
  dsub <- coph[sp1, sp1]
  exp_mpd  <- mean(dsub[upper.tri(dsub)])
  diag(dsub) <- Inf
  exp_mntd <- mean(apply(dsub, 1L, min))
  expect_equal(s1$metrics$MPD[1],  exp_mpd,  tolerance = 1e-12)
  expect_equal(s1$metrics$MNTD[1], exp_mntd, tolerance = 1e-12)

  # Curveball null model also thread-invariant & valid
  sc1 <- biodiv_ses_phylo(mat, tr, metrics = c("PD", "MPD"), null_model = "curveball",
                          n_rand = 40L, burnin_trades = 100L, thin_trades = 20L, seed = 9L, n_threads = 1L)
  sc2 <- biodiv_ses_phylo(mat, tr, metrics = c("PD", "MPD"), null_model = "curveball",
                          n_rand = 40L, burnin_trades = 100L, thin_trades = 20L, seed = 9L, n_threads = 2L)
  expect_equal(sc1$metrics, sc2$metrics, tolerance = 1e-13)
})

test_that("biodiv_functional computes exact CWM, FDis, RaoQ, FD, FE, and temporal FTBD", {
  set.seed(51)
  sp_nms <- paste0("sp_", 1:10)
  traits <- data.frame(
    height = seq(10, 100, length.out = 10),
    sla    = c(12, 15, 18, 22, 25, 30, 35, 40, 45, 50),
    growth = factor(rep(c("herb", "shrub"), each = 5)),
    row.names = sp_nms
  )
  m0 <- matrix(0L, nrow = 12L, ncol = 10L, dimnames = list(NULL, sp_nms))
  m0[1, c(1, 2)]    <- 1L
  m0[2, c(1, 10)]   <- 1L  # maximally functionally divergent pair!
  m0[3, 5]          <- 1L  # single species -> FDis=0, RaoQ=0
  m0[4:11, ]        <- matrix(rbinom(80, 1, 0.5), 8, 10)
  m0[12, ]          <- 0L  # unoccupied -> NA

  m1 <- m0; m1[1, ] <- 0L; m1[1, c(9, 10)] <- 1L

  fd <- biodiv_functional(m0, traits, dist_method = "gower", future = m1, n_threads = 2L)
  expect_s3_class(fd, "biodiv_functional")
  expect_equal(fd$cwm$CWM_height[1], mean(traits$height[c(1, 2)]), tolerance = 1e-12)
  expect_equal(fd$cwm$CWM_sla[2],    mean(traits$sla[c(1, 10)]),   tolerance = 1e-12)
  expect_true(fd$metrics$FDis[2] > fd$metrics$FDis[1])
  expect_true(fd$metrics$RaoQ[2] > fd$metrics$RaoQ[1])
  expect_equal(fd$metrics$FDis[3], 0.0, tolerance = 1e-12)
  expect_equal(fd$metrics$RaoQ[3], 0.0, tolerance = 1e-12)
  expect_true(is.na(fd$metrics$FDis[12]))
  expect_true(all(c("FD", "FE") %in% names(fd$metrics)))
  expect_true(fd$temporal_ftbd$Btotal_FD[1] > 0.5)
})
