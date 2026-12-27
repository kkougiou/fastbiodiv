# Optional local epm oracle tests, excluded from the package dependency closure.
# Run explicitly with testthat::test_file() in the local R 4.6 peer library.
# All original peer comparisons and tolerances are preserved verbatim below.
if (!requireNamespace("epm", quietly = TRUE)) {
  stop("Install epm in the local peer library before running this harness.")
}
library(fastbiodiv)

test_that("DR tip rates agree with the installed epm oracle", {
  testthat::skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "((sp_a:1,sp_b:1):2,(sp_c:1,sp_d:1):2);")
  occupancy <- matrix(
    c(1, 1, 0, 0),
    nrow = 1L,
    dimnames = list(NULL, tree$tip.label)
  )
  native <- biodiv_evol_rates(occupancy, tree)
  oracle <- getExportedValue("epm", "DRstat")(tree)
  expect_equal(native$tip_rates$DR, unname(oracle[tree$tip.label]), tolerance = 1e-12)
})

.make_epm_fixture <- function(occupancy, traits, tree, nrow, ncol, resolution = 1000) {
  n_cells <- nrow * ncol
  grid <- terra::rast(
    nrows = nrow,
    ncols = ncol,
    xmin = 0,
    xmax = ncol * resolution,
    ymin = 0,
    ymax = nrow * resolution,
    crs = "EPSG:3857",
    nlyrs = 2L
  )
  terra::values(grid) <- cbind(seq_len(n_cells), rowSums(occupancy))
  names(grid) <- c("uniqueComm", "spRichness")
  species <- colnames(occupancy)
  sites <- lapply(seq_len(n_cells), function(cell) species[occupancy[cell, ] == 1L])
  reference <- list(
    grid = grid,
    speciesList = sites,
    cellCommInd = seq_len(n_cells),
    geogSpecies = sort(species),
    cellCount = colSums(occupancy),
    data = traits,
    phylo = tree
  )
  class(reference) <- "epmGrid"
  attr(reference, "resolution") <- resolution
  attr(reference, "crs") <- terra::crs(grid)
  attr(reference, "projected") <- TRUE
  attr(reference, "gridType") <- "square"
  reference
}

test_that("installed epm disparity and beta-disparity agree on ten assemblages", {
  set.seed(801L)
  nrow_grid <- 4L
  ncol_grid <- 5L
  n_cells <- nrow_grid * ncol_grid
  species <- paste0("sp_", seq_len(8L))
  tree <- ape::rtree(length(species), tip.label = species)
  traits <- matrix(
    rnorm(length(species) * 5L),
    nrow = length(species),
    ncol = 5L,
    dimnames = list(species, paste0("trait", seq_len(5L)))
  )
  grid_meta <- list(
    nrow = nrow_grid,
    ncol = ncol_grid,
    ext = c(0, ncol_grid * 1000, 0, nrow_grid * 1000),
    crs = "EPSG:3857",
    valid_cells = seq_len(n_cells)
  )
  grid_metrics <- getExportedValue("epm", "gridMetrics")
  beta_disparity <- getExportedValue("epm", "betadiv_disparity")
  for (replicate in seq_len(10L)) {
    occupancy <- matrix(
      as.integer(runif(n_cells * length(species)) < 0.35),
      nrow = n_cells,
      ncol = length(species),
      dimnames = list(NULL, species)
    )
    sparse_cells <- which(rowSums(occupancy) < 2L)
    if (length(sparse_cells) > 0L) occupancy[sparse_cells, 1:2] <- 1L
    reference <- .make_epm_fixture(occupancy, traits, tree, nrow_grid, ncol_grid)
    peer_disparity <- terra::values(
      grid_metrics(reference, metric = "disparity", verbose = FALSE)$grid[["disparity"]],
      mat = FALSE
    )
    native_disparity <- biodiv_disparity(
      occupancy,
      traits = traits,
      metrics = "sum_variances",
      n_threads = 1L
    )$metrics$sum_variances
    expect_equal(native_disparity, peer_disparity, tolerance = 1e-10, info = paste("replicate", replicate))

    slice <- biodiv_as_cube(occupancy, grid_meta = grid_meta)
    peer_turnover <- terra::values(
      beta_disparity(reference, radius = 1500, nThreads = 1L),
      mat = FALSE
    )
    native_turnover <- biodiv_beta_disparity(
      slice,
      traits = traits,
      radius_m = 1500,
      n_threads = 1L
    )$metrics$disparityTurnover
    expect_equal(native_turnover, peer_turnover, tolerance = 1e-10, info = paste("replicate", replicate))
  }
})

test_that("installed epm multisite taxonomic and phylogenetic beta are parity and thread invariant", {
  set.seed(1801L)
  nrow_grid <- 4L
  ncol_grid <- 5L
  n_cells <- nrow_grid * ncol_grid
  species <- paste0("sp_", seq_len(8L))
  tree <- ape::rtree(length(species), tip.label = species)
  occupancy <- matrix(
    as.integer(runif(n_cells * length(species)) < 0.4),
    nrow = n_cells,
    ncol = length(species),
    dimnames = list(NULL, species)
  )
  sparse_cells <- which(rowSums(occupancy) < 2L)
  if (length(sparse_cells) > 0L) occupancy[sparse_cells, 1:2] <- 1L
  traits <- matrix(
    rnorm(length(species) * 3L),
    nrow = length(species),
    ncol = 3L,
    dimnames = list(species, paste0("trait", seq_len(3L)))
  )
  reference <- .make_epm_fixture(occupancy, traits, tree, nrow_grid, ncol_grid)
  slice <- biodiv_as_cube(
    occupancy,
    grid_meta = list(
      nrow = nrow_grid,
      ncol = ncol_grid,
      ext = c(0, ncol_grid * 1000, 0, nrow_grid * 1000),
      crs = "EPSG:3857",
      valid_cells = seq_len(n_cells)
    )
  )
  taxonomic <- getExportedValue("epm", "betadiv_taxonomic")
  phylogenetic <- getExportedValue("epm", "betadiv_phylogenetic")
  components <- c("full", "turnover", "nestedness")
  peer_taxonomic <- vapply(components, function(component) {
    terra::values(
      taxonomic(reference, radius = 1500, component = component, nThreads = 1L),
      mat = FALSE
    )
  }, numeric(n_cells))
  peer_phylogenetic <- vapply(components, function(component) {
    terra::values(
      phylogenetic(reference, radius = 1500, component = component, nThreads = 1L),
      mat = FALSE
    )
  }, numeric(n_cells))
  native_one <- biodiv_beta_spatial(
    slice,
    tree = tree,
    radius_cells = 1L,
    family = "sorensen",
    aggregation = "epm_multisite",
    n_threads = 1L
  )
  native_eight <- biodiv_beta_spatial(
    slice,
    tree = tree,
    radius_cells = 1L,
    family = "sorensen",
    aggregation = "epm_multisite",
    n_threads = 8L
  )
  expect_equal(native_one$metrics$TBD_sor, peer_taxonomic[, "full"], tolerance = 1e-10)
  ## epm 1.1.6 labels the minimum-difference term "nestedness" and
  ## the residual term "turnover"; public fastbiodiv slots retain the
  ## standard Simpson/nestedness meanings.
  expect_equal(native_one$metrics$TBD_sim, peer_taxonomic[, "nestedness"], tolerance = 1e-10)
  expect_equal(native_one$metrics$TBD_nes, peer_taxonomic[, "turnover"], tolerance = 1e-10)
  expect_equal(native_one$metrics$PBD_sor, peer_phylogenetic[, "full"], tolerance = 1e-10)
  expect_equal(native_one$metrics$PBD_sim, peer_phylogenetic[, "nestedness"], tolerance = 1e-10)
  expect_equal(native_one$metrics$PBD_nes, peer_phylogenetic[, "turnover"], tolerance = 1e-10)
  expect_identical(native_one$metrics, native_eight$metrics)

  full_tree <- ape::read.tree(text = "((sp_a:1,sp_b:1):100,(sp_c:1,sp_d:1):1);")
  full_occupancy <- matrix(
    c(1, 0, 0, 1),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b"))
  )
  full_traits <- matrix(
    c(0, 0, 1, 0),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(c("sp_a", "sp_b"), c("trait_x", "trait_y"))
  )
  full_reference <- .make_epm_fixture(
    full_occupancy, full_traits, full_tree, 1L, 2L
  )
  full_slice <- biodiv_as_cube(
    full_occupancy,
    grid_meta = list(
      nrow = 1L, ncol = 2L, ext = c(0, 2000, 0, 1000),
      crs = "EPSG:3857", valid_cells = 1:2
    )
  )
  full_peer <- terra::values(
    phylogenetic(full_reference, radius = 1500, component = "full", nThreads = 1L),
    mat = FALSE
  )
  full_native <- biodiv_beta_spatial(
    full_slice,
    tree = full_tree,
    radius_cells = 1L,
    family = "sorensen",
    aggregation = "epm_multisite",
    n_threads = 1L
  )
  expect_equal(full_native$metrics$PBD_sor, full_peer, tolerance = 1e-10)
  expect_equal(full_native$metrics$PBD_sor[1L], 1 / 101, tolerance = 1e-12)
  expect_identical(full_native$metadata$tree_scope, "full")
})
