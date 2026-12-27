test_that("v0.5.0 biodiv_alpha_prob two-pass chunked & disk-streamed parity (<= 1e-12) and 1T == 2T", {
  set.seed(5001)
  nr <- 20L; nc <- 18L; n_sp <- 8L
  sp_nms <- paste0("sp", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)

  lyrs <- lapply(seq_len(n_sp), function(s) {
    r <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 18000, ymin = 0, ymax = 20000, crs = "EPSG:3035")
    v <- runif(nr * nc, 0, 1)
    v[sample.int(nr * nc, 40L)] <- 0.0
    v[1:15] <- NA_real_
    if (s == 1L) v[20:25] <- NA_real_
    terra::values(r) <- v
    names(r) <- sp_nms[s]
    r
  })
  stk <- terra::rast(lyrs)

  # Reference in-memory run
  ref <- biodiv_alpha_prob(stk, tree = tr, clade_rule = "prob_union",
                           cell_area_km2 = TRUE, proportional_pd = TRUE,
                           na_action = "propagate", empty_cells = "zero",
                           as_raster = TRUE, n_threads = 1L)

  # Chunked in-memory run (chunk_rows = 7L, uneven last chunk)
  chk1 <- biodiv_alpha_prob(stk, tree = tr, clade_rule = "prob_union",
                            cell_area_km2 = TRUE, proportional_pd = TRUE,
                            na_action = "propagate", empty_cells = "zero",
                            as_raster = TRUE, chunk_rows = 7L, n_threads = 1L)
  chk2 <- biodiv_alpha_prob(stk, tree = tr, clade_rule = "prob_union",
                            cell_area_km2 = TRUE, proportional_pd = TRUE,
                            na_action = "propagate", empty_cells = "zero",
                            as_raster = TRUE, chunk_rows = 7L, n_threads = 2L)

  expect_true(isTRUE(chk1$metadata$streamed))
  expect_identical(chk1$metrics, chk2$metrics)
  for (nm in names(ref$metrics)) {
    expect_equal(chk1$metrics[[nm]], ref$metrics[[nm]], tolerance = 1e-12)
  }
  expect_equal(terra::values(chk1$raster), terra::values(ref$raster), tolerance = 1e-12)

  # Disk-streamed GeoTIFF (FLT8S double precision + default return_metrics = FALSE)
  tf <- tempfile(fileext = ".tif")
  on.exit(unlink(tf), add = TRUE)
  dsk <- biodiv_alpha_prob(stk, tree = tr, clade_rule = "prob_union",
                           cell_area_km2 = TRUE, proportional_pd = TRUE,
                           na_action = "propagate", empty_cells = "zero",
                           chunk_rows = 6L, filename = tf, overwrite = TRUE,
                           wopt = list(datatype = "FLT8S"), n_threads = 2L)
  expect_true(file.exists(tf))
  expect_null(dsk$metrics)
  expect_s4_class(dsk$raster, "SpatRaster")
  expect_equal(terra::values(dsk$raster), terra::values(ref$raster), tolerance = 1e-12)
  expect_equal(dsk$summary$mean, ref$summary$mean, tolerance = 1e-12)
  expect_equal(dsk$summary$max,  ref$summary$max,  tolerance = 1e-12)

  # Reject out-of-range values during streaming Pass 1
  stk_bad <- stk
  vb <- terra::values(stk_bad[[1L]], mat = FALSE)
  vb[50] <- 1.25
  terra::values(stk_bad[[1L]]) <- vb
  expect_error(biodiv_alpha_prob(stk_bad, chunk_rows = 5L), "outside \\[0, 1\\]")
})

test_that("v0.5.0 biodiv_alpha_prob streaming 1T == 8T bit-identical on maintainer runs", {
  skip_on_cran()
  set.seed(5002)
  nr <- 24L; nc <- 24L; n_sp <- 6L
  sp_nms <- paste0("sp", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  stk <- terra::rast(lapply(seq_len(n_sp), function(s) {
    r <- terra::rast(nrows = nr, ncols = nc, xmin = 10, xmax = 12.4, ymin = 36, ymax = 38.4, crs = "EPSG:4326")
    terra::values(r) <- runif(nr * nc, 0, 1)
    names(r) <- sp_nms[s]
    r
  }))
  r1 <- biodiv_alpha_prob(stk, tree = tr, cell_area_km2 = TRUE, chunk_rows = 7L, n_threads = 1L)
  r8 <- biodiv_alpha_prob(stk, tree = tr, cell_area_km2 = TRUE, chunk_rows = 7L, n_threads = 8L)
  ref <- biodiv_alpha_prob(stk, tree = tr, cell_area_km2 = TRUE, n_threads = 1L)
  expect_identical(r1$metrics, r8$metrics)
  for (nm in names(ref$metrics)) {
    expect_equal(r1$metrics[[nm]], ref$metrics[[nm]], tolerance = 1e-12)
  }
})
