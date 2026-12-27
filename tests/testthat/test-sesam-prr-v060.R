test_that("v0.6.0 biodiv_sesam_prr matches ecospat::ecospat.SESAM.prr identically on tie-free matrices", {
  skip_if_not_installed("ecospat")
  eco_prr <- getExportedValue("ecospat", "ecospat.SESAM.prr")

  set.seed(6001L)
  n_sites <- 80L
  n_sp <- 12L
  # Guarantee strictly distinct probabilities per row and round(rowSums) >= 1
  # (ecospat.SESAM.prr drops rows where round(rowSums) == 0)
  proba <- matrix(stats::runif(n_sites * n_sp, min = 0.08, max = 0.95),
                  nrow = n_sites, ncol = n_sp,
                  dimnames = list(paste0("site_", seq_len(n_sites)),
                                  paste0("sp_", seq_len(n_sp))))
  df_proba <- as.data.frame(proba)

  strip_meta <- function(x) {
    attr(x, "esmverse_meta") <- NULL
    x
  }

  # 1. Default sr = NULL
  ref_auto <- as.matrix(eco_prr(df_proba))
  storage.mode(ref_auto) <- "integer"
  fb_auto <- biodiv_sesam_prr(proba, sr = NULL, tie_breaking = "random", seed = 1L, n_threads = 1L)
  expect_true(is.matrix(fb_auto))
  expect_identical(typeof(fb_auto), "integer")
  expect_identical(dimnames(fb_auto), dimnames(proba))
  expect_identical(attr(fb_auto, "esmverse_meta")$function_name, "biodiv_sesam_prr")
  expect_identical(strip_meta(fb_auto), ref_auto)

  # 2. Custom fractional & integer sr (1..n_sp)
  sr_vec <- stats::runif(n_sites, min = 0.6, max = n_sp - 0.1)
  sr_df <- data.frame(sr = sr_vec)
  ref_custom <- as.matrix(eco_prr(df_proba, sr = sr_df))
  storage.mode(ref_custom) <- "integer"
  fb_custom <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "random", seed = 1L, n_threads = 1L)
  fb_custom_df <- biodiv_sesam_prr(df_proba, sr = sr_df, tie_breaking = "random", seed = 1L, n_threads = 1L)
  expect_identical(strip_meta(fb_custom), ref_custom)
  expect_identical(strip_meta(fb_custom_df), ref_custom)
  expect_identical(as.integer(rowSums(fb_custom)), as.integer(round(sr_vec)))
})

test_that("v0.6.0 biodiv_sesam_prr conserves richness across all edge cases, tie modes, and NAs", {
  proba <- rbind(
    s_zero   = c(0.9, 0.7, 0.4, 0.2, 0.1),
    s_neg    = c(0.9, 0.7, 0.4, 0.2, 0.1),
    s_full   = c(0.9, 0.7, 0.4, 0.2, 0.1),
    s_over   = c(0.9, 0.7, 0.4, 0.2, 0.1),
    s_huge   = c(0.9, 0.7, 0.4, 0.2, 0.1),
    s_alltie = c(0.5, 0.5, 0.5, 0.5, 0.5),
    s_part   = c(0.9, 0.5, 0.5, 0.5, 0.1),
    s_na_sr  = c(0.8, 0.6, 0.4, 0.2, 0.1),
    s_all_na = c(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_),
    s_mix_na = c(0.9, NA_real_, 0.6, 0.2, NA_real_)
  )
  colnames(proba) <- paste0("sp", 1:5)
  sr_vec <- c(0, -3.2, 5, 8, 1e12, 3, 2, NA_real_, 3, 2)

  # tie_breaking = "first"
  out_first <- expect_no_warning(
    biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "first", seed = 1L)
  )
  expect_identical(typeof(out_first), "integer")
  expect_identical(dimnames(out_first), dimnames(proba))
  expect_identical(unname(out_first["s_zero", ]), c(0L, 0L, 0L, 0L, 0L))
  expect_identical(unname(out_first["s_neg", ]),  c(0L, 0L, 0L, 0L, 0L))
  expect_identical(unname(out_first["s_full", ]), c(1L, 1L, 1L, 1L, 1L))
  expect_identical(unname(out_first["s_over", ]), c(1L, 1L, 1L, 1L, 1L))
  expect_identical(unname(out_first["s_huge", ]), c(1L, 1L, 1L, 1L, 1L))
  expect_identical(unname(out_first["s_alltie", ]), c(1L, 1L, 1L, 0L, 0L))
  expect_identical(unname(out_first["s_part", ]),   c(1L, 1L, 0L, 0L, 0L))
  expect_true(all(is.na(out_first["s_na_sr", ])))
  expect_true(all(is.na(out_first["s_all_na", ])))
  expect_identical(unname(out_first["s_mix_na", ]), c(1L, NA_integer_, 1L, 0L, NA_integer_))

  # Partial-NA row with sr exceeding n_finite clamps to n_finite while preserving NA slots
  out_na_clamp <- biodiv_sesam_prr(proba["s_mix_na", , drop = FALSE], sr = 5L)
  expect_identical(unname(out_na_clamp[1L, ]), c(1L, NA_integer_, 1L, 1L, NA_integer_))
  out_na_zero <- biodiv_sesam_prr(proba["s_mix_na", , drop = FALSE], sr = 0L)
  expect_identical(unname(out_na_zero[1L, ]), c(0L, NA_integer_, 0L, 0L, NA_integer_))

  # tie_breaking = "all"
  out_all <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "all", seed = 1L)
  expect_identical(unname(out_all["s_alltie", ]), c(1L, 1L, 1L, 1L, 1L))
  expect_identical(unname(out_all["s_part", ]),   c(1L, 1L, 1L, 1L, 0L))

  # tie_breaking = "random": conserves exact richness, keeps strictly-above = 1 & strictly-below = 0
  out_r1 <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "random", seed = 11L)
  out_r2 <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "random", seed = 11L)
  expect_identical(out_r1, out_r2)
  expect_identical(sum(out_r1["s_alltie", ]), 3L)
  expect_identical(sum(out_r1["s_part", ]), 2L)
  expect_identical(unname(out_r1["s_part", 1L]), 1L)
  expect_identical(unname(out_r1["s_part", 5L]), 0L)

  # Different seeds produce distinct random tie choices on a large all-tied matrix
  tied_m <- matrix(0.4, nrow = 40L, ncol = 10L)
  t_s1 <- biodiv_sesam_prr(tied_m, sr = 4L, tie_breaking = "random", seed = 1L)
  t_s2 <- biodiv_sesam_prr(tied_m, sr = 4L, tie_breaking = "random", seed = 999L)
  expect_identical(as.integer(rowSums(t_s1)), rep(4L, 40L))
  expect_identical(as.integer(rowSums(t_s2)), rep(4L, 40L))
  expect_false(identical(t_s1, t_s2))

  # Scalar sr recycling works cleanly
  sc0 <- biodiv_sesam_prr(proba[1:3, , drop = FALSE], sr = 0)
  expect_true(all(sc0 == 0L))

  # 0-row and 0-col empty matrices work cleanly
  m0 <- matrix(numeric(0), nrow = 0L, ncol = 4L, dimnames = list(NULL, paste0("sp", 1:4)))
  r0 <- biodiv_sesam_prr(m0)
  expect_identical(dim(r0), c(0L, 4L))
  expect_identical(colnames(r0), paste0("sp", 1:4))

  # Input validation rejects Inf/-Inf and invalid arguments cleanly
  bad_inf <- proba[1:3, , drop = FALSE]
  bad_inf[2L, 3L] <- Inf
  expect_error(biodiv_sesam_prr(bad_inf), "infinite")
  bad_cancel <- proba[1:3, , drop = FALSE]
  bad_cancel[1L, 1L] <- Inf
  bad_cancel[1L, 2L] <- -Inf
  expect_error(biodiv_sesam_prr(bad_cancel), "infinite")
  expect_error(biodiv_sesam_prr(proba[1:3, , drop = FALSE], sr = c(1, Inf, 2)), "infinite")
  expect_error(biodiv_sesam_prr(proba[1:3, , drop = FALSE], sr = c(1, 2)), "length")
  expect_error(biodiv_sesam_prr(proba[1:3, , drop = FALSE], n_threads = 0L), "positive integer")
  expect_error(biodiv_sesam_prr(proba[1:3, , drop = FALSE], seed = NA_real_), "finite")
})

test_that("v0.6.0 biodiv_sesam_prr is bit-identical across n_threads = 1 vs 2 on 2000 x 30 tied matrix", {
  set.seed(6002L)
  n_sites <- 2000L
  n_sp <- 30L
  # Quantised to 0.1 steps to create heavy ties across rows + sprinkle NAs
  vals <- sample(seq(0, 1, by = 0.1), n_sites * n_sp, replace = TRUE)
  proba <- matrix(vals, nrow = n_sites, ncol = n_sp,
                  dimnames = list(NULL, paste0("sp", seq_len(n_sp))))
  proba[c(10L, 1025L, 1999L), ] <- NA_real_
  proba[500L, c(3L, 17L)] <- NA_real_
  proba[1500L, c(1L, 2L, 29L)] <- NA_real_

  sr_vec <- sample(c(0L, 1L, 5L, 12L, 25L, 30L, 35L), n_sites, replace = TRUE)
  sr_vec[c(25L, 1100L)] <- NA_integer_

  for (tb in c("random", "first", "all")) {
    r1 <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = tb, seed = 2026L, n_threads = 1L)
    r2 <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = tb, seed = 2026L, n_threads = 2L)
    expect_identical(r1, r2)
  }

  # Also check sparse dgCMatrix 1T == 2T and bit-identity with dense matrix!
  skip_if_not_installed("Matrix")
  sp_m <- Matrix::Matrix(proba, sparse = TRUE)
  s1 <- biodiv_sesam_prr(sp_m, sr = sr_vec, tie_breaking = "random", seed = 2026L,
                         n_threads = 1L, return_sparse = FALSE)
  s2 <- biodiv_sesam_prr(sp_m, sr = sr_vec, tie_breaking = "random", seed = 2026L,
                         n_threads = 2L, return_sparse = FALSE)
  d1 <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "random", seed = 2026L,
                         n_threads = 1L, return_sparse = FALSE)
  expect_identical(s1, s2)
  expect_identical(s1, d1)
})

test_that("v0.6.0 biodiv_sesam_prr never creates or mutates R's .Random.seed", {
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)

  # Construct deterministic test matrix without touching RNG
  n_sites <- 1200L
  n_sp <- 8L
  proba <- matrix(rep(c(0.5, 0.5, 0.5, 0.5, 0.2, 0.2, 0.9, 0.1), each = n_sites),
                  nrow = n_sites, ncol = n_sp)
  sr_vec <- rep(3L, n_sites)

  # Case A: .Random.seed absent before call -> must remain absent after dense, sparse & threaded calls
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))

  out_1 <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "random", seed = 7L, n_threads = 1L)
  out_2 <- biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "random", seed = 7L, n_threads = 2L)
  expect_identical(out_1, out_2)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))

  if (requireNamespace("Matrix", quietly = TRUE)) {
    sp_m <- Matrix::Matrix(proba, sparse = TRUE)
    out_sp <- biodiv_sesam_prr(sp_m, sr = sr_vec, tie_breaking = "random", seed = 7L,
                               n_threads = 2L, return_sparse = TRUE)
    expect_s4_class(out_sp, "dgCMatrix")
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  }

  # Case B: .Random.seed present before call -> must remain byte-for-byte identical
  set.seed(4321L)
  snap <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  invisible(biodiv_sesam_prr(proba, sr = sr_vec, tie_breaking = "random", seed = 99L, n_threads = 2L))
  invisible(biodiv_sesam_prr(proba, sr = NULL, tie_breaking = "first", seed = 99L, n_threads = 1L))
  expect_identical(get(".Random.seed", envir = .GlobalEnv, inherits = FALSE), snap)
})

test_that("v0.6.0 biodiv_sesam_prr handles data.frame, dgCMatrix, return_sparse, and terra::SpatRaster", {
  skip_if_not_installed("Matrix")
  set.seed(6003L)
  n_sites <- 30L
  n_sp <- 6L
  m <- matrix(sample(c(0, 0, 0, 0.25, 0.5, 0.5, 0.8), n_sites * n_sp, replace = TRUE),
              nrow = n_sites, ncol = n_sp,
              dimnames = list(paste0("cell_", seq_len(n_sites)),
                              paste0("sp_", seq_len(n_sp))))
  m[1L, ] <- NA_real_
  m[2L, c(2L, 5L)] <- NA_real_
  sr_vec <- c(NA_integer_, 2L, 0L, 4L, 6L, rep(2L, n_sites - 5L))

  # 1. data.frame round-trip
  df <- as.data.frame(m)
  res_m <- biodiv_sesam_prr(m, sr = sr_vec, tie_breaking = "random", seed = 17L)
  res_df <- biodiv_sesam_prr(df, sr = sr_vec, tie_breaking = "random", seed = 17L)
  expect_identical(res_df, res_m)
  expect_identical(rownames(res_df), rownames(df))
  expect_identical(colnames(res_df), colnames(df))

  # 2. dgCMatrix input + return_sparse = TRUE from both dense and sparse inputs
  sp_in <- Matrix::Matrix(m, sparse = TRUE)
  res_sp_dense <- biodiv_sesam_prr(sp_in, sr = sr_vec, tie_breaking = "random", seed = 17L,
                                   return_sparse = FALSE)
  res_sp_sparse <- biodiv_sesam_prr(sp_in, sr = sr_vec, tie_breaking = "random", seed = 17L,
                                    return_sparse = TRUE)
  res_m_sparse <- biodiv_sesam_prr(m, sr = sr_vec, tie_breaking = "random", seed = 17L,
                                   return_sparse = TRUE)
  expect_identical(res_sp_dense, res_m)
  expect_s4_class(res_sp_sparse, "dgCMatrix")
  expect_s4_class(res_m_sparse, "dgCMatrix")
  expect_identical(dimnames(res_sp_sparse), dimnames(m))
  expect_identical(dimnames(res_m_sparse), dimnames(m))
  strip_meta <- function(x) {
    attr(x, "esmverse_meta") <- NULL
    x
  }
  mat_from_sp <- as.matrix(res_sp_sparse)
  storage.mode(mat_from_sp) <- "integer"
  expect_identical(attr(res_m, "esmverse_meta")$function_name, "biodiv_sesam_prr")
  expect_identical(attr(res_sp_sparse, "esmverse_meta")$function_name, "biodiv_sesam_prr")
  expect_identical(mat_from_sp, strip_meta(res_m))
  expect_identical(as.matrix(res_m_sparse), as.matrix(res_sp_sparse))

  # 3. terra::SpatRaster stack round-trip (geometry, names, NA mask, sr=NULL and SpatRaster sr)
  nr <- 6L; nc <- 5L
  stk <- terra::rast(nrows = nr, ncols = nc, nlyrs = n_sp,
                     xmin = 1000, xmax = 6000, ymin = 2000, ymax = 8000,
                     crs = "EPSG:3035")
  names(stk) <- colnames(m)
  terra::values(stk) <- m

  # sr = NULL
  r_auto <- biodiv_sesam_prr(stk, sr = NULL, tie_breaking = "random", seed = 17L)
  expect_s4_class(r_auto, "SpatRaster")
  expect_true(terra::compareGeom(r_auto, stk, stopOnError = FALSE))
  expect_identical(names(r_auto), names(stk))
  expect_identical(terra::crs(r_auto), terra::crs(stk))
  v_auto <- terra::values(r_auto, mat = TRUE)
  storage.mode(v_auto) <- "integer"
  ref_auto <- biodiv_sesam_prr(m, sr = NULL, tie_breaking = "random", seed = 17L)
  expect_identical(unname(v_auto), unname(strip_meta(ref_auto)))
  expect_true(all(is.na(v_auto[1L, ])))
  expect_true(all(is.na(v_auto[2L, c(2L, 5L)])))

  # Single-layer SpatRaster sr
  r_sr <- terra::rast(stk[[1L]])
  names(r_sr) <- "richness"
  terra::values(r_sr) <- sr_vec
  r_from_sr <- biodiv_sesam_prr(stk, sr = r_sr, tie_breaking = "random", seed = 17L)
  expect_s4_class(r_from_sr, "SpatRaster")
  expect_identical(names(r_from_sr), names(stk))
  v_sr <- terra::values(r_from_sr, mat = TRUE)
  storage.mode(v_sr) <- "integer"
  expect_identical(unname(v_sr), unname(strip_meta(res_m)))

  # Error guards for SpatRaster
  expect_error(biodiv_sesam_prr(stk, return_sparse = TRUE), "return_sparse")
  expect_error(biodiv_sesam_prr(stk, sr = stk[[1:2]]), "1 layer")
  r_bad_geom <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 5000, ymin = 0, ymax = 6000,
                            crs = "EPSG:3035")
  terra::values(r_bad_geom) <- 2
  expect_error(biodiv_sesam_prr(stk, sr = r_bad_geom), "geometry")
})
