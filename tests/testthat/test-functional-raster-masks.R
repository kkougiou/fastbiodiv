test_that("biodiv_ses_functional preserves species-specific raster NA masks", {
  skip_if_not_installed("fastnulls")
  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000, crs = "EPSG:32634")
  stk <- c(
    terra::setValues(r, c(NA, 1, 1, 0, 0, 1, 0, 0, 0)),
    terra::setValues(r, c(1, 0, 0, 1, 1, 0, 0, 1, 0))
  )
  names(stk) <- c("a", "b")
  tr_df <- data.frame(t1 = c(1.0, 2.0), row.names = c("a", "b"))
  sf_s2 <- suppressWarnings(
    biodiv_ses_functional(stk, tr_df, null_model = "sim2", metrics = c("CWM", "FDis"), n_rand = 5L, seed = 7L)
  )
  expect_s3_class(sf_s2, "biodiv_ses_functional")
})
