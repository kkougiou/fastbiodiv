make_change_v070 <- function() {
  cur <- rbind(c(1, 1, 0), c(1, 0, 0), c(0, 1, 1), c(0, 0, 0), c(NA, NA, NA))
  fut <- cur
  fut[2, 1] <- 0
  fut[1, 3] <- 1
  colnames(cur) <- colnames(fut) <- c("a", "b", "c")
  list(cur = cur, fut = fut, tree = ape::read.tree(text = "((a:1,b:2):1,c:3);"))
}

test_that("temporal deltas equal the returned future minus baseline snapshots", {
  toy <- make_change_v070()
  for (probabilistic in c(FALSE, TRUE)) for (reference in c("independent", "baseline_pooled")) {
    current <- toy$cur
    future <- toy$fut
    if (probabilistic) {
      current <- current * 0.7
      future <- future * 0.6
    }
    result <- biodiv_endemism_weighted_change(current, future, tree = toy$tree,
      probabilistic = probabilistic, range_reference = reference,
      cell_area_km2 = c(1, 2, 3, 4, 5))
    expect_s3_class(result, "biodiv_endemism_change")
    for (metric in names(result$baseline)) {
      expect_identical(result$metrics[[paste0("d", metric)]],
                       result$future[[metric]] - result$baseline[[metric]])
    }
    expect_true(all(is.na(result$metrics[5, ])))
    expect_true(is.na(result$metrics$pct_dSR[4]))
    expect_equal(result$summary$pct_gain + result$summary$pct_loss + result$summary$pct_stable,
                 rep(100, nrow(result$summary)))
    expect_output(print(result), "biodiv_endemism_change")
  }
})

test_that("snapshot modes agree with existing alpha APIs and fixed weights avoid inflation", {
  toy <- make_change_v070()
  current <- toy$cur[1:4, ]
  future <- toy$fut[1:4, ]
  independent <- biodiv_endemism_weighted_change(current, future, tree = toy$tree)
  alpha <- biodiv_alpha(current, tree = toy$tree, proportional_pd = FALSE)$metrics
  expect_equal(independent$baseline[, names(alpha)], alpha, tolerance = 1e-12)
  probability <- biodiv_endemism_weighted_change(current, future, tree = toy$tree, probabilistic = TRUE)
  expect_equal(probability$baseline, independent$baseline, tolerance = 1e-12)
  expect_equal(probability$future, independent$future, tolerance = 1e-12)
  fixed <- biodiv_endemism_weighted_change(current, future, tree = toy$tree, range_reference = "baseline_pooled")
  expect_equal(fixed$future$WE, as.numeric(future %*% (1 / colSums(current))), tolerance = 1e-12)
  contraction <- current
  contraction[2, 1] <- 0
  reference <- biodiv_endemism_weighted_change(current, contraction, range_reference = "independent")
  baseline <- biodiv_endemism_weighted_change(current, contraction, range_reference = "baseline_pooled")
  expect_gt(reference$metrics$dWE[1], 0)
  expect_identical(baseline$metrics$dWE[1], 0)
  expect_equal(baseline$metrics$dWE[2], -0.5)
})

test_that("thread counts preserve bit identity with nonuniform areas", {
  set.seed(705)
  current <- matrix(rbinom(4096 * 3, 1, 0.4), 4096, 3,
                    dimnames = list(NULL, c("a", "b", "c")))
  future <- current
  future[seq(1, 4096, by = 7), 1] <- 0
  tree <- ape::read.tree(text = "((a:1,b:2):1,c:3);")
  area <- runif(4096, 0.1, 2)
  before <- .Random.seed
  for (probabilistic in c(FALSE, TRUE)) for (reference in c("independent", "baseline_pooled")) {
    one <- biodiv_endemism_weighted_change(current * if (probabilistic) 0.73 else 1,
      future * if (probabilistic) 0.61 else 1, tree = tree,
      probabilistic = probabilistic, range_reference = reference, cell_area_km2 = area, n_threads = 1)
    two <- biodiv_endemism_weighted_change(current * if (probabilistic) 0.73 else 1,
      future * if (probabilistic) 0.61 else 1, tree = tree,
      probabilistic = probabilistic, range_reference = reference, cell_area_km2 = area, n_threads = 2)
    expect_identical(one$metrics, two$metrics)
    expect_identical(one$baseline, two$baseline)
    expect_identical(one$future, two$future)
    expect_identical(one$summary, two$summary)
  }
  expect_identical(.Random.seed, before)
})

test_that("raster masks, geometry and strata remain aligned", {
  toy <- make_change_v070()
  current <- terra::rast(nrows = 1, ncols = 5, nlyrs = 3, xmin = 0, xmax = 5000,
                         ymin = 0, ymax = 1000, crs = "EPSG:3857")
  terra::values(current) <- toy$cur
  names(current) <- colnames(toy$cur)
  future <- current
  terra::values(future) <- toy$fut
  regions <- current[[1]]
  terra::values(regions) <- c(1, 1, 2, 2, NA)
  elevation <- current[[1]]
  terra::values(elevation) <- c(100, 300, 800, 1200, NA)
  result <- biodiv_endemism_weighted_change(current, future, tree = toy$tree,
    as_raster = TRUE, bioregions = regions, elevation = elevation,
    elev_breaks = c(0, 500, 1500), cell_area_km2 = 1)
  expect_s4_class(result$raster, "SpatRaster")
  expect_true(all(is.na(terra::values(result$raster)[5, ])))
  expect_identical(result$metadata$valid_cells, 1:4)
  expect_equal(terra::values(result$raster)[1:4, ], as.matrix(result$metrics), tolerance = 1e-12)
  expect_equal(sum(result$stratified_summary$net_sum[result$stratified_summary$stratum_type == "bioregion" &
      result$stratified_summary$metric == "dSR"]), sum(result$metrics$dSR))
  expect_equal(unique(result$stratified_summary$stratum_type), c("bioregion", "elevation"))
  shifted <- terra::shift(future, dx = 0.01)
  expect_error(biodiv_endemism_weighted_change(current, shifted), "geometry")
  bad_mask <- future
  values <- terra::values(bad_mask)
  values[4, ] <- NA_real_
  terra::values(bad_mask) <- values
  expect_error(biodiv_endemism_weighted_change(current, bad_mask), "aligned")
  expect_error(biodiv_endemism_weighted_change(current, future[[3:1]]), "species order")
  expect_error(biodiv_endemism_weighted_change(current, future, bioregions = 1:2), "align")
})

test_that("cube inputs preserve their explicit scenario selection", {
  toy <- make_change_v070()
  current <- toy$cur[1:4, ]
  future <- toy$fut[1:4, ]
  directory <- tempfile("cube")
  dir.create(directory)
  on.exit({
    resolved <- normalizePath(directory, winslash = "/", mustWork = TRUE)
    permitted <- paste0(normalizePath(tempdir(), winslash = "/", mustWork = TRUE), "/")
    stopifnot(startsWith(resolved, permitted))
    unlink(directory, recursive = TRUE)
  }, add = TRUE)
  baseline <- biodiv_as_cube(current, binary_policy = "strict_binary")
  projected <- biodiv_as_cube(future, binary_policy = "strict_binary")
  writeBin(baseline$bits_raw, file.path(directory, "bits_raw_cur.bin"))
  writeBin(projected$bits_raw, file.path(directory, "bits_raw_fut.bin"))
  cube <- structure(list(cube_version = 1L, pack_layout = "cell_major_u64", cube_dir = directory,
    n_valid_cells = 4L, n_species = 3L, species = data.frame(species = colnames(current)),
    regimes = "raw", scenarios = c("cur", "fut"), grid = NULL), class = "esm_cube")
  from_cube <- biodiv_endemism_weighted_change(cube, cube, scenario_cur = "cur", scenario_fut = "fut")
  from_matrix <- biodiv_endemism_weighted_change(current, future)
  expect_identical(from_cube$metrics, from_matrix$metrics)
  from_slice <- biodiv_endemism_weighted_change(baseline, projected)
  expect_identical(from_slice$metrics, from_matrix$metrics)
})

test_that("invalid values and incomplete rows are handled explicitly", {
  toy <- make_change_v070()
  current <- toy$cur
  future <- toy$fut
  current[2, 2] <- future[2, 2] <- NA_real_
  result <- biodiv_endemism_weighted_change(current, future)
  expect_true(all(is.na(result$metrics[2, ])))
  future[1, 1] <- 0.2
  expect_error(biodiv_endemism_weighted_change(current, future), "Binary")
  future[1, 1] <- Inf
  expect_error(biodiv_endemism_weighted_change(current, future, probabilistic = TRUE), "finite")
  expect_error(biodiv_endemism_weighted_change(current, current, cell_area_km2 = 0), "positive")
  expect_error(biodiv_endemism_weighted_change(current, current, as_raster = TRUE), "grid metadata")
})


test_that("fixed baseline PE and RPE match an explicit clade-union oracle", {
  toy <- make_change_v070()
  for (probabilistic in c(FALSE, TRUE)) {
    current <- toy$cur[1:4, ] * if (probabilistic) 0.7 else 1
    future <- toy$fut[1:4, ] * if (probabilistic) 0.6 else 1
    clades <- function(x) cbind(1 - (1 - x[, 1]) * (1 - x[, 2]), x[, 3], x[, 1], x[, 2])
    lengths <- c(1, 3, 1, 2)
    area <- c(1, 2, 3, 4)
    denominator <- colSums(clades(current) * area)
    expected_pe <- as.numeric(clades(future) %*% (lengths / denominator))
    expected_ce <- as.numeric(clades(future) %*% (1 / denominator))
    expected_rpe <- ifelse(expected_ce > 0, expected_pe / expected_ce, NA_real_)
    result <- biodiv_endemism_weighted_change(current, future, tree = toy$tree,
      probabilistic = probabilistic, cell_area_km2 = area, range_reference = "baseline_pooled")
    expect_equal(result$future$PE, expected_pe, tolerance = 1e-12)
    expect_equal(result$future$RPE, expected_rpe, tolerance = 1e-12)
  }
})


test_that("baseline-absent taxa flag only affected endemism metrics", {
  cur <- matrix(c(1, 1, 0, 0, 0, 0), 3, 2, dimnames = list(NULL, c("a", "b")))
  fut <- cur
  fut[1, 2] <- 1
  for (probabilistic in c(FALSE, TRUE)) for (branch_length in c(0, 2)) {
    tree <- ape::read.tree(text = paste0("(a:1,b:", branch_length, ");"))
    result <- biodiv_endemism_weighted_change(cur, fut, tree = tree,
      probabilistic = probabilistic, range_reference = "baseline_pooled")
    expect_true(is.na(result$future$WE[1]))
    expect_true(is.na(result$future$CWE[1]))
    expect_true(is.na(result$future$RPE[1]))
    expect_identical(is.na(result$future$PE[1]), branch_length > 0)
    expect_true(all(is.finite(unlist(result$future[1, c("SR", "PD", "RPD")]))))
    expect_identical(result$metadata$undefined_baseline_species, "b")
    expect_identical(result$flags$undefined_species_weight, c(TRUE, FALSE, FALSE))
    expect_true(is.finite(result$future$WE[2]))
    expect_equal(result$metrics$dSR[1], 1)
    expect_equal(result$metrics$dPD[1], branch_length)
  }
})
