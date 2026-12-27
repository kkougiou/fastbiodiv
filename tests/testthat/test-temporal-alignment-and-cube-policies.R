test_that("v0.4.2 B1: biodiv_beta_temporal rejects spatial misalignment and preserves exact Sorensen turnover", {
  # 1. Two-cell exact Sorensen example: cell 1 complete replacement (1), cell 2 unchanged (0)
  r_cur <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 200, ymin = 0, ymax = 200,
                       crs = "EPSG:3035", nlyrs = 2)
  names(r_cur) <- c("sp1", "sp2")
  terra::values(r_cur[[1]]) <- c(1, 1, NA, NA)
  terra::values(r_cur[[2]]) <- c(0, 1, NA, NA)

  r_fut <- terra::rast(r_cur)
  terra::values(r_fut[[1]]) <- c(0, 1, NA, NA)
  terra::values(r_fut[[2]]) <- c(1, 1, NA, NA)

  bt <- biodiv_beta_temporal(r_cur, r_fut, family = "sorensen")
  expect_equal(bt$metrics$Btotal_TD, c(1.0, 0.0), tolerance = 1e-12)

  # 2. Equal-sized rasters with shifted extents must error
  r_shift <- terra::rast(nrows = 2, ncols = 2, xmin = 100, xmax = 300, ymin = 0, ymax = 200,
                         crs = "EPSG:3035", nlyrs = 2)
  names(r_shift) <- c("sp1", "sp2")
  terra::values(r_shift[[1]]) <- c(0, 1, NA, NA)
  terra::values(r_shift[[2]]) <- c(1, 1, NA, NA)
  expect_error(biodiv_beta_temporal(r_cur, r_shift), "extents")

  # 3. Equal valid-cell counts with different cell IDs must error
  r_diffmask <- terra::rast(r_cur)
  terra::values(r_diffmask[[1]]) <- c(NA, NA, 0, 1)
  terra::values(r_diffmask[[2]]) <- c(NA, NA, 1, 1)
  expect_error(biodiv_beta_temporal(r_cur, r_diffmask), "Valid-cell")

  # 4. Different CRS must error
  r_crs <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 200, ymin = 0, ymax = 200,
                       crs = "EPSG:32634", nlyrs = 2)
  names(r_crs) <- c("sp1", "sp2")
  terra::values(r_crs[[1]]) <- c(0, 1, NA, NA)
  terra::values(r_crs[[2]]) <- c(1, 1, NA, NA)
  expect_error(biodiv_beta_temporal(r_cur, r_crs), "Coordinate reference systems")

  # 5. Different species ordering must error
  r_ord <- r_fut[[c("sp2", "sp1")]]
  expect_error(biodiv_beta_temporal(r_cur, r_ord), "species names and ordering")

  # 6. Mixing spatial and non-spatial must error
  m_plain <- matrix(c(0L, 1L, 1L, 1L), nrow = 2, ncol = 2, dimnames = list(NULL, c("sp1", "sp2")))
  expect_error(biodiv_beta_temporal(r_cur, m_plain), "spatially referenced")
})

test_that("v0.4.2 B2: biodiv_canape_prob distinguishes unoccupied, incomplete, and unassessable occupied rows", {
  tr <- ape::read.tree(text = "((a:1,b:2):3,c:4);")

  # 1. Normal run with complete-zero, incomplete (partial NA), and assessed occupied rows
  M <- rbind(
    c(0.0, 0.0, 0.0), # complete zero -> code 0, Unoccupied
    c(0.5, NA,  0.2), # incomplete -> code NA, row_status = "incomplete"
    c(0.9, 0.1, 0.0), # occupied -> assessed
    c(0.1, 0.8, 0.7), # occupied -> assessed
    c(0.2, 0.3, 0.9)  # occupied -> assessed
  )
  colnames(M) <- c("a", "b", "c")
  res <- biodiv_canape_prob(M, tr, n_rand = 39L, burnin_trades = 50L, thin_trades = 5L, n_chains = 2L, seed = 1L)
  expect_identical(res$cells$code[1L], 0L)
  expect_identical(as.character(res$cells$class[1L]), "Unoccupied")
  expect_identical(res$cells$row_status[1L], "unoccupied")
  expect_true(is.na(res$cells$code[2L]))
  expect_true(is.na(res$cells$class[2L]))
  expect_identical(res$cells$row_status[2L], "incomplete")
  expect_true(all(!is.na(res$cells$code[3:5]) & res$cells$code[3:5] >= 1L))
  expect_true(all(res$cells$row_status[3:5] == "assessed"))
  expect_identical(res$summary$n_cells[1L], 1L)
  expect_identical(res$metadata$n_unoccupied, 1L)
  expect_identical(res$metadata$n_incomplete, 1L)

  # 2. Early return (< 2 occupied rows): occupied row must NOT be labelled Unoccupied!
  M_early <- rbind(
    c(0.0, 0.0, 0.0), # complete zero -> code 0, unoccupied
    c(0.4, NA,  0.1), # incomplete -> NA, incomplete
    c(0.8, 0.6, 0.2)  # single occupied cell -> NA, unassessable_insufficient_data
  )
  colnames(M_early) <- c("a", "b", "c")
  res_e <- biodiv_canape_prob(M_early, tr, n_rand = 19L, seed = 1L)
  expect_true(isTRUE(res_e$metadata$skipped))
  expect_identical(res_e$cells$code[1L], 0L)
  expect_identical(res_e$cells$row_status[1L], "unoccupied")
  expect_true(is.na(res_e$cells$code[2L]))
  expect_identical(res_e$cells$row_status[2L], "incomplete")
  expect_true(is.na(res_e$cells$code[3L]))
  expect_true(is.na(res_e$cells$class[3L]))
  expect_identical(res_e$cells$row_status[3L], "unassessable_insufficient_data")
  expect_identical(res_e$summary$n_cells[1L], 1L)
  expect_identical(res_e$metadata$n_unassessable_occupied, 1L)

  # 3. SpatRaster output preserves NA for incomplete & unassessable cells
  r_p <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 300, ymin = 0, ymax = 100, crs = "EPSG:3035", nlyrs = 3)
  names(r_p) <- c("a", "b", "c")
  terra::values(r_p[[1]]) <- M_early[, 1]
  terra::values(r_p[[2]]) <- M_early[, 2]
  terra::values(r_p[[3]]) <- M_early[, 3]
  res_r <- biodiv_canape_prob(r_p, tr, n_rand = 19L, as_raster = TRUE, seed = 1L)
  rv <- as.integer(terra::values(res_r$raster, mat = FALSE))
  expect_identical(rv, c(0L, NA_integer_, NA_integer_))
})

test_that("v0.4.2 B4 + B5 + D2: linearUnits area scaling, per-cell geographic areas, and biodiv_as_cube input policies", {
  # B4: US Survey Feet CRS (EPSG:2263) -> 1000 ft x 1000 ft = (1000 * 1200/3937)^2 / 1e6 km^2
  r_ft <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2000, ymin = 0, ymax = 2000,
                      crs = "EPSG:2263", nlyrs = 2)
  names(r_ft) <- c("sp1", "sp2")
  terra::values(r_ft[[1]]) <- c(1L, 0L, 1L, 0L)
  terra::values(r_ft[[2]]) <- c(0L, 1L, 1L, 0L)
  sl_ft <- biodiv_as_cube(r_ft)
  ft_m <- 1200 / 3937
  expected_km2 <- (1000 * ft_m)^2 / 1e6
  expect_equal(sl_ft$cell_area_km2, rep(expected_km2, 4L), tolerance = 1e-6)

  # B4: PA coverage on EPSG:2263 uses exact linearUnits!
  r_cls_ft <- r_ft[[1]]
  terra::values(r_cls_ft) <- 1L
  dom_ft <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 2000, ymin = 0, ymax = 2000), crs = 2263)))
  pa_ft  <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 1000, ymin = 0, ymax = 1000), crs = 2263)))
  cov_ft <- biodiv_pa_coverage(r_cls_ft, domain_poly = dom_ft, pa_polys = list(P = pa_ft))
  expect_equal(cov_ft$domain_km2[1L], 4 * expected_km2, tolerance = 1e-5)
  expect_equal(cov_ft$pa_overlap_km2[1L], expected_km2, tolerance = 1e-5)

  # B4: Empty CRS projected raster must error when cell_area_km2 is omitted
  r_nocrs <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 200, ymin = 0, ymax = 200, crs = "", nlyrs = 2)
  names(r_nocrs) <- c("sp1", "sp2")
  terra::values(r_nocrs[[1]]) <- c(1L, 0L, 1L, 0L)
  terra::values(r_nocrs[[2]]) <- c(0L, 1L, 1L, 0L)
  crs_warnings <- character()
  record_crs_warning <- function(warning) {
    crs_warnings <<- c(crs_warnings, conditionMessage(warning))
    invokeRestart("muffleWarning")
  }
  expect_error(withCallingHandlers(biodiv_as_cube(r_nocrs),
    warning = record_crs_warning), "empty CRS")
  # Succeeds cleanly when explicit cell_area_km2 is supplied
  sl_exp <- withCallingHandlers(biodiv_as_cube(r_nocrs, cell_area_km2 = 0.01),
    warning = record_crs_warning)
  expect_true(all(grepl("[is.lonlat] unknown crs", crs_warnings, fixed = TRUE)))
  expect_equal(sl_exp$cell_area_km2, rep(0.01, 4L))

  # B5: Lon/lat raster preserves exact per-cell varying areas across latitude in grid_meta
  r_ll <- terra::rast(nrows = 2, ncols = 2, xmin = 20, xmax = 22, ymin = 0, ymax = 60,
                      crs = "EPSG:4326", nlyrs = 2)
  names(r_ll) <- c("sp1", "sp2")
  terra::values(r_ll[[1]]) <- c(1L, 1L, 1L, 1L)
  terra::values(r_ll[[2]]) <- c(1L, 0L, 0L, 1L)
  sl_ll <- biodiv_as_cube(r_ll)
  expect_identical(length(sl_ll$grid_meta$cell_area_vec_km2), 4L)
  expect_true(sl_ll$cell_area_km2[3L] > sl_ll$cell_area_km2[1L] * 1.1) # equatorial cells much larger than 45N cells!
  expect_identical(sl_ll$grid_meta$area_mode, "geographic_per_cell")

  # D2: Fractional suitability warns under legacy_positive and errors under strict_binary
  M_frac <- matrix(c(0.0, 0.45, 0.8, 0.0), nrow = 2, ncol = 2, dimnames = list(NULL, c("sp1", "sp2")))
  expect_warning(sl_warn <- biodiv_as_cube(M_frac), "non-binary")
  expect_identical(unname(biodiv_unpack(sl_warn)), matrix(c(0L, 1L, 1L, 0L), nrow = 2))
  expect_error(biodiv_as_cube(M_frac, binary_policy = "strict_binary"), "non-binary")

  # D2: Partial NA warns under default, quiet under as_absence_quiet, errors under error
  M_na <- matrix(c(1L, NA_integer_, 0L, 1L), nrow = 2, ncol = 2, dimnames = list(NULL, c("sp1", "sp2")))
  expect_warning(biodiv_as_cube(M_na), "missing")
  expect_no_warning(biodiv_as_cube(M_na, na_policy = "as_absence_quiet"))
  expect_error(biodiv_as_cube(M_na, na_policy = "error"), "missing")

  # D2: Infinite values and malformed/duplicate valid_cells always error
  M_inf <- matrix(c(1, Inf, 0, 1), nrow = 2, ncol = 2, dimnames = list(NULL, c("sp1", "sp2")))
  expect_error(biodiv_as_cube(M_inf), "infinite")
  expect_error(biodiv_as_cube(r_ft, valid_cells = c(1L, 1L)), "duplicate")
  expect_error(biodiv_as_cube(r_ft, valid_cells = c(0L, 2L)), "out-of-range")
  expect_error(biodiv_as_cube(r_ft, valid_cells = c(1L, 99L)), "out-of-range")
})
