test_that("biodiv_canape preserves occupied-but-unassessable status on <2 species or <2 occupied cells", {
  tr <- ape::read.tree(text = "((sp1:1,sp2:1):1,sp3:2);")

  # Case A: 1 present species across 2 occupied cells + 1 unoccupied cell
  m1 <- matrix(c(1, 1, 0,
                 0, 0, 0,
                 0, 0, 0), nrow = 3L, ncol = 3L,
               dimnames = list(NULL, c("sp1", "sp2", "sp3")))
  res1 <- biodiv_canape(m1, tree = tr, n_rand = 19L, n_threads = 1L)
  expect_true(isTRUE(res1$metadata$skipped))
  expect_identical(res1$metadata$n_occ, 2L)
  expect_identical(res1$cells$code, c(NA_integer_, NA_integer_, 0L))
  expect_identical(as.character(res1$cells$class), c(NA_character_, NA_character_, "Unoccupied"))
  expect_identical(res1$cells$row_status, c("unassessable_insufficient_data", "unassessable_insufficient_data", "unoccupied"))
  expect_identical(res1$summary$n_cells[res1$summary$code == 0L], 1L)

  # Case B: multiple species in only 1 occupied cell + 2 unoccupied cells
  m2 <- matrix(c(1, 0, 0,
                 1, 0, 0,
                 1, 0, 0), nrow = 3L, ncol = 3L,
               dimnames = list(NULL, c("sp1", "sp2", "sp3")))
  res2 <- biodiv_canape(m2, tree = tr, n_rand = 19L, n_threads = 1L)
  expect_true(isTRUE(res2$metadata$skipped))
  expect_identical(res2$metadata$n_occ, 1L)
  expect_identical(res2$cells$code, c(NA_integer_, 0L, 0L))
  expect_identical(res2$cells$row_status, c("unassessable_insufficient_data", "unoccupied", "unoccupied"))
  expect_identical(res2$summary$n_cells[res2$summary$code == 0L], 2L)

  # L2 regression: include_rpd = TRUE preserves full RPD schema on early return
  res3 <- biodiv_canape(m1, tree = tr, n_rand = 19L, include_rpd = TRUE, n_threads = 1L)
  expect_true(all(c("PD_obs", "PD_alt", "RPD", "p_pd_o_hi", "p_pd_o_lo", "p_rpd_hi", "p_rpd_lo") %in% names(res3$cells)))
})

test_that("RNG lifecycle: deterministic fastbiodiv C++ exports never create or mutate .Random.seed", {
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)

  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  invisible(fastbiodiv_has_openmp())
  invisible(fastbiodiv_simd_info())

  mat <- matrix(c(1, 1, 0, 1,
                  0, 1, 1, 0,
                  1, 0, 1, 1), nrow = 4L, ncol = 3L,
                dimnames = list(NULL, c("sp1", "sp2", "sp3")))
  tr <- ape::read.tree(text = "((sp1:1,sp2:1):1,sp3:2);")
  al <- biodiv_alpha(mat, tree = tr, n_threads = 1L)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  expect_equal(nrow(al$metrics), 4L)

  set.seed(1234L)
  snap <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  invisible(biodiv_alpha(mat, tree = tr, n_threads = 1L))
  invisible(biodiv_canape(mat, tree = tr, n_rand = 19L, seed = 42L, n_threads = 1L))
  expect_identical(get(".Random.seed", envir = .GlobalEnv, inherits = FALSE), snap)
})

test_that("index representation limits reject > .Machine$integer.max, NA, Inf, 0, negative & fractional cleanly", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 400,
                   crs = "EPSG:3035", nlyrs = 2)
  names(r) <- c("sp1", "sp2")
  terra::values(r[[1]]) <- rep(c(1L, 0L), 8L)
  terra::values(r[[2]]) <- rep(c(0L, 1L), 8L)
  sl <- biodiv_as_cube(r)

  bad_vals <- list(NA_real_, Inf, -Inf, 1.5, 0, -1, 3e9, .Machine$integer.max + 10)
  for (bv in bad_vals) {
    expect_no_warning(
      expect_error(biodiv_unpack(sl, species = bv))
    )
    expect_no_warning(
      expect_error(biodiv_fragmentation(sl, species = bv))
    )
  }
})
