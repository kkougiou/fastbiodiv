test_that("biodiv_ses_functional parity, coherent trait_shuffle, empty/singleton rules, unequal-area FE & 1T==2T", {
  # Sites x Species matrix with: site 1 empty, site 2 singleton, sites 3..8 multi-species
  M <- matrix(c(
    0L, 0L, 0L, 0L, 0L, 0L,   # empty site!
    1L, 0L, 0L, 0L, 0L, 0L,   # singleton!
    1L, 1L, 0L, 0L, 0L, 0L,
    1L, 1L, 1L, 0L, 0L, 0L,
    0L, 0L, 1L, 1L, 1L, 0L,
    0L, 0L, 0L, 1L, 1L, 1L,
    1L, 0L, 0L, 0L, 1L, 1L,
    0L, 1L, 1L, 1L, 0L, 1L
  ), nrow = 8L, ncol = 6L, byrow = TRUE)
  colnames(M) <- paste0("sp", 1:6)

  traits <- data.frame(
    sla    = c(10, 12, 25, 30, 48, 52),
    height = c(0.2, 0.3, 1.0, 1.5, 4.0, 4.5),
    row.names = colnames(M)
  )

  # 1. Exact observed parity with biodiv_functional() (including empty & singleton cells!)
  bf_obs <- biodiv_functional(M, traits, dist_method = "gower", scale_traits = TRUE,
                              metrics = c("CWM", "FDis", "RaoQ", "FD", "FE"))
  sf1 <- biodiv_ses_functional(M, traits, null_model = "trait_shuffle",
                               metrics = c("CWM", "FDis", "RaoQ", "FD", "FE"),
                               n_rand = 49L, seed = 401L, n_threads = 1L)
  sf2 <- biodiv_ses_functional(M, traits, null_model = "trait_shuffle",
                               metrics = c("CWM", "FDis", "RaoQ", "FD", "FE"),
                               n_rand = 49L, seed = 401L, n_threads = 2L)
  expect_s3_class(sf1, "biodiv_ses_functional")
  expect_identical(sf1$metrics, sf2$metrics)
  expect_identical(sf1$cwm, sf2$cwm)
  expect_true(!is.null(attr(sf1, "esmverse_meta")))

  # Observed values match biodiv_functional() to <= 1e-12
  expect_equal(sf1$metrics$FDis, bf_obs$metrics$FDis, tolerance = 1e-12)
  expect_equal(sf1$metrics$RaoQ, bf_obs$metrics$RaoQ, tolerance = 1e-12)
  expect_equal(sf1$metrics$FD,   bf_obs$metrics$FD,   tolerance = 1e-12)
  expect_equal(sf1$metrics$FE,   bf_obs$metrics$FE,   tolerance = 1e-12)
  expect_equal(sf1$cwm$CWM_sla,  bf_obs$cwm$CWM_sla,  tolerance = 1e-12)

  # Empty site (row 1): NA for CWM/FDis/RaoQ, 0 for FD/FE!
  expect_true(is.na(sf1$metrics$FDis[1L]))
  expect_true(is.na(sf1$metrics$RaoQ[1L]))
  expect_true(is.na(sf1$cwm$CWM_sla[1L]))
  expect_equal(sf1$metrics$FD[1L], 0.0)
  expect_equal(sf1$metrics$FE[1L], 0.0)
  # Singleton site (row 2): 0 for FDis/RaoQ, exact trait for CWM, positive FD/FE!
  expect_equal(sf1$metrics$FDis[2L], 0.0)
  expect_equal(sf1$metrics$RaoQ[2L], 0.0)
  expect_equal(sf1$cwm$CWM_sla[2L], 10.0)
  expect_gt(sf1$metrics$FD[2L], 0.0)

  # Coherent trait_shuffle is genuinely non-identity (null_sd > 0 on multi-species sites!)
  expect_true(any(sf1$metrics$FDis_null_sd[3:8] > 0))
  expect_true(any(sf1$metrics$RaoQ_null_sd[3:8] > 0))
  expect_true(any(sf1$metrics$FD_null_sd[3:8] > 0))
  expect_true(any(sf1$metrics$FE_null_sd[3:8] > 0))
  expect_true(any(sf1$cwm$CWM_sla_null_sd[3:8] > 0))

  if (requireNamespace("fastnulls", quietly = TRUE)) {
  # 2. Unequal cell areas -> FE recomputes branch occupied-area denominators per draw, 1T == 2T!
  areas <- c(1.0, 2.5, 4.0, 1.5, 3.2, 5.1, 0.8, 2.2)
  sf_a1 <- biodiv_ses_functional(M, traits, null_model = "sim9", metrics = c("FD", "FE"),
                                 area_vec = areas, n_rand = 25L, burnin_trades = 80L, thin_trades = 20L,
                                 seed = 402L, n_threads = 1L)
  sf_a2 <- biodiv_ses_functional(M, traits, null_model = "sim9", metrics = c("FD", "FE"),
                                 area_vec = areas, n_rand = 25L, burnin_trades = 80L, thin_trades = 20L,
                                 seed = 402L, n_threads = 2L)
  expect_identical(sf_a1$metrics, sf_a2$metrics)
  expect_false(isTRUE(all.equal(sf_a1$metrics$FE, sf1$metrics$FE)))

  # 3. Variable-richness null model emits explicit ecological warning!
  expect_warning(
    biodiv_ses_functional(M, traits, null_model = "sim2", metrics = c("FDis", "FD"), n_rand = 9L, seed = 403L),
    "species richness to vary"
  )
  }

  # 4. SpatRaster input with as_raster = TRUE works cleanly
  r <- terra::rast(nrows = 2, ncols = 4, xmin = 0, xmax = 4000, ymin = 0, ymax = 2000, crs = "EPSG:32634")
  stk <- terra::rast(lapply(seq_len(ncol(M)), function(j) terra::setValues(r, M[, j])))
  names(stk) <- colnames(M)
  sf_r <- biodiv_ses_functional(stk, traits, null_model = "trait_shuffle",
                                metrics = c("FDis", "FE"), n_rand = 15L, as_raster = TRUE, seed = 404L)
  expect_true(inherits(sf_r$raster, "SpatRaster"))
  expect_true("SES_FDis" %in% names(sf_r$raster))

  # lon/lat SpatRaster FE observed parity with biodiv_functional() (real km^2 per-cell areas!)
  r_ll <- terra::rast(nrows = 2, ncols = 4, xmin = 20, xmax = 24, ymin = 36, ymax = 40, crs = "EPSG:4326")
  stk_ll <- terra::rast(lapply(seq_len(ncol(M)), function(j) terra::setValues(r_ll, M[, j])))
  names(stk_ll) <- colnames(M)
  bf_ll <- biodiv_functional(stk_ll, traits, dist_method = "gower", metrics = c("FD", "FE"))
  sf_ll <- biodiv_ses_functional(stk_ll, traits, null_model = "trait_shuffle", metrics = c("FD", "FE"), n_rand = 9L, seed = 405L)
  expect_equal(sf_ll$metrics$FE, bf_ll$metrics$FE, tolerance = 1e-12)
  expect_equal(sf_ll$metrics$FD, bf_ll$metrics$FD, tolerance = 1e-12)

  # degenerate constant-trait tree (0 branch length) returns NA for FD/FE matching biodiv_functional()!
  tr_const <- data.frame(sla = rep(10.0, ncol(M)), height = rep(1.0, ncol(M)), row.names = colnames(M))
  sf_deg <- biodiv_ses_functional(M, tr_const, null_model = "trait_shuffle", metrics = c("FD", "FE"), n_rand = 5L, seed = 406L)
  expect_true(all(is.na(sf_deg$metrics$FD)))
  expect_true(all(is.na(sf_deg$metrics$FE)))
})
