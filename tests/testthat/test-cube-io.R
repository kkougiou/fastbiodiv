test_that("biodiv_as_cube round-trips binary matrices, SpatRasters, and word boundaries (1, 64, 65, 112)", {
  set.seed(101)
  for (n_sp in c(1L, 64L, 65L, 112L)) {
    n_c <- 120L
    m <- matrix(sample(0:1, n_c * n_sp, replace = TRUE, prob = c(0.7, 0.3)), nrow = n_c, ncol = n_sp)
    colnames(m) <- paste0("Sp", seq_len(n_sp))

    sl <- biodiv_as_cube(m)
    expect_s3_class(sl, "biodiv_slice")
    expect_equal(sl$n_valid_cells, n_c)
    expect_equal(sl$n_species, n_sp)
    expect_equal(sl$n_sp_words, as.integer((n_sp + 63L) %/% 64L))

    m_back <- biodiv_unpack(sl)
    expect_identical(unname(m_back), unname(m))
    expect_identical(colnames(m_back), colnames(m))
  }

  # SpatRaster ingestion & biodiv_to_raster round-trip
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000,
                   crs = "EPSG:3035", nlyrs = 3)
  names(r) <- c("A", "B", "C")
  v <- matrix(sample(0:1, 300, replace = TRUE), nrow = 100, ncol = 3)
  v[1:15, ] <- NA_real_
  terra::values(r) <- v

  sl_r <- biodiv_as_cube(r)
  expect_equal(sl_r$n_valid_cells, 85L)
  expect_equal(sl_r$cell_area_km2[1L], 1.0)
  sr_vec <- rowSums(biodiv_unpack(sl_r))
  r_out <- biodiv_to_raster(sr_vec, sl_r, layer_names = "SR")
  expect_s4_class(r_out, "SpatRaster")
  expect_equal(sum(is.na(terra::values(r_out))), 15L)
  expect_equal(as.numeric(terra::values(r_out)[sl_r$grid_meta$valid_cells]), as.numeric(sr_vec))
})
