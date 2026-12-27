##============================================================================##
## Taxon identity and phylogenetic support ----
##============================================================================##

test_that("PAMs and phylogenies retain unique taxon keys before pruning", {
  sites <- cbind(a = c(1L, 0L), b = c(0L, 1L))
  tree <- ape::read.tree(text = "((a:1,b:2):3,(c:1,d:1):2);")
  slice <- biodiv_as_cube(sites)

  # Reject ambiguous keys even on the two tips that would be discarded.
  for (bad in c("a", "", "  ", NA_character_)) {
    invalid <- sites
    colnames(invalid)[2L] <- bad
    expect_error(biodiv_as_cube(invalid), "unique.*species IDs")
    expect_error(biodiv_alpha(invalid, tree), "unique.*species IDs")
    expect_error(biodiv_alpha_prob(invalid, tree), "unique.*species IDs")
    invalid_slice <- slice
    invalid_slice$species[2L] <- bad
    expect_error(biodiv_alpha(invalid_slice, tree), "unique.*species IDs")
    invalid_tree <- tree
    invalid_tree$tip.label[4L] <- bad
    expect_error(biodiv_alpha(sites, invalid_tree), "unique.*tip labels")
  }

  # Pruning a valid extra clade leaves the two observed pendant branches.
  pruned <- biodiv_alpha(sites, tree, proportional_pd = FALSE)$metrics
  expect_equal(pruned$PD, c(1, 2))
  expect_equal(pruned$PE, c(1, 2))
  expect_error(biodiv_alpha(sites, ape::unroot(tree)), "rooted")
  expect_error(
    biodiv_alpha(sites, ape::read.tree(text = "(a:1,z:1);")),
    "missing.*b"
  )
  expect_error(
    biodiv_alpha(sites, ape::read.tree(text = "(a:0,b:0);")),
    "zero total"
  )

  # Pruning a rooted tree can expose a multifurcating root.
  polytomy <- ape::read.tree(text = "((a:0,b:1,c:1):2,d:1);")
  full <- cbind(sites, c = 1L, d = 0L)
  expect_equal(
    biodiv_alpha(full, polytomy, proportional_pd = FALSE)$metrics$PD,
    c(3, 4)
  )
  expect_error(biodiv_alpha(full[, 1:3], polytomy), "pruned.*rooted")
})

test_that("empty dimensions differ from absent taxa and unoccupied sites", {
  expect_error(biodiv_as_cube(matrix(0L, 3, 0)), "one species")
  expect_error(biodiv_as_bitmat(matrix(0L, 0, 3)), "one site")
  single <- biodiv_as_cube(matrix(1L, 1, 1))
  expect_identical(single$species, "sp_1")
  expect_identical(single$n_species, 1L)
  expect_equal(biodiv_alpha(single)$metrics$SR, 1)
  expect_error(
    biodiv_alpha(single, ape::read.tree(text = "(a:1,b:2);")),
    "2 distinct"
  )

  # Zero rows and columns retain their positions, including non-syntactic IDs.
  sites <- cbind("sp A" = c(1L, 0L), "sp+B" = c(0L, 0L))
  expect_identical(biodiv_unpack(biodiv_as_cube(sites)), sites)
  expect_equal(biodiv_alpha(sites)$metrics$SR, c(1, 0))
  expect_error(
    biodiv_as_cube(matrix(NA_real_, 2, 2), na_policy = "error"),
    "missing"
  )
  expect_error(biodiv_alpha_prob(matrix(Inf, 1, 1)), "infinite")
  probabilities <- cbind(a = c(0.5, NaN), b = c(0, 0.5))
  expect_equal(
    biodiv_alpha_prob(probabilities, na_action = "propagate")$metrics$SR_prob,
    c(0.5, NA)
  )

  # A constant trait has no dendrogram length. Missing Euclidean distances fail.
  traits <- data.frame(height = c(2, 2), row.names = colnames(sites))
  constant <- biodiv_functional(sites, traits)
  expect_true(all(is.na(constant$metrics$FD)))
  expect_true(all(is.na(constant$metrics$FE)))
  traits$height[2L] <- NA_real_
  expect_error(
    biodiv_functional(sites, traits, dist_method = "euclidean"),
    "non-finite|gower"
  )
})

##============================================================================##

##============================================================================##
## Grid membership and area weights ----
##============================================================================##

test_that("sparse temporal comparisons keep large cell IDs exact", {
  sites <- cbind(a = c(1L, 0L), b = c(0L, 1L))
  limit <- as.double(.Machine$integer.max)
  grid <- list(
    nrow = 2^27,
    ncol = 2^26,
    ext = c(0, 2^26, 0, 2^27),
    crs = "EPSG:3035"
  )

  # Two rows can describe a sparse grid without allocating its full extent.
  sparse <- function(ids) {
    grid$valid_cells <- ids
    biodiv_as_cube(sites, grid_meta = grid)
  }
  baseline <- sparse(c(limit, limit + 1))
  shifted <- sparse(c(limit, limit + 2))
  expect_equal(
    biodiv_beta_temporal(baseline, baseline)$metrics$Btotal_TD,
    c(0, 0)
  )
  expect_error(biodiv_beta_temporal(baseline, shifted), "Valid-cell")
  upper <- sparse(c(2^53 - 1, 2^53))
  expect_error(
    biodiv_beta_temporal(upper, sparse(c(2^53, 2^53 - 1))),
    "Valid-cell"
  )
  expect_identical(
    biodiv_as_cube(biodiv_as_bitmat(upper))$grid_meta,
    upper$grid_meta
  )
  for (bad in list(NA_real_, Inf, NaN, 0, -1, 1.5, 1, 2^53 + 2)) {
    expect_error(sparse(c(1, bad)), "valid_cells")
  }
  expect_error(sparse(1), "one index per site")
  malformed <- baseline
  malformed$grid_meta$valid_cells[1L] <- NA_real_
  expect_error(biodiv_beta_temporal(malformed, malformed), "valid_cells")

  # Native dense lookups must reject the grid before narrowing cell numbers.
  expect_error(biodiv_beta_spatial(baseline), "32-bit")
  expect_error(biodiv_fragmentation(baseline), "32-bit")
  expect_error(biodiv_to_raster(1:2, baseline), "32-bit")
  expect_error(biodiv_gstar(1:2, baseline$grid_meta), "32-bit")
})

test_that("explicit cell areas change only the returned slice and its derived weights", {
  sites <- cbind(a = c(1L, 1L), b = c(0L, 1L))
  grid <- list(
    nrow = 1L,
    ncol = 2L,
    ext = c(0, 2, 0, 1),
    crs = "EPSG:3035",
    valid_cells = 1:2
  )
  slice <- biodiv_as_cube(sites, grid_meta = grid, cell_area_km2 = 1)
  original <- serialize(slice, NULL)

  # Compare scalar overrides and independent sums of occupied areas.
  omitted <- biodiv_alpha(slice)
  equal <- biodiv_alpha(slice, cell_area_km2 = 1)
  scaled <- biodiv_alpha(slice, cell_area_km2 = 10)
  expect_identical(omitted$slice, slice)
  expect_identical(equal$metrics, omitted$metrics)
  expect_equal(scaled$metrics$WE, omitted$metrics$WE / 10)
  expect_equal(scaled$metrics$CWE, omitted$metrics$CWE / 10)
  expect_identical(scaled$slice$source$area_mode, "user_scalar")
  weighted <- biodiv_alpha(slice, cell_area_km2 = c(2, 3))
  expect_equal(weighted$metrics$WE, c(1 / 5, 1 / 5 + 1 / 3))
  expect_equal(weighted$metrics$CWE, weighted$metrics$WE / c(1, 2))
  expect_identical(weighted$slice$source$area_mode, "user_vector")
  metadata <- weighted$slice$grid_meta
  expect_identical(metadata$area_mode, "user_vector")
  expect_identical(metadata$cell_area_km2, c(2, 3))
  expect_identical(metadata$cell_area_vec_km2, c(2, 3))
  expect_identical(metadata$mean_cell_area_km2, 2.5)
  expect_identical(serialize(slice, NULL), original)
  for (bad in list(0, -1, NA_real_, Inf, c(1, 2, 3), "2")) {
    expect_error(biodiv_alpha(slice, cell_area_km2 = bad), "cell_area_km2")
  }
})

##============================================================================##

##============================================================================##
## Raster neighbourhoods and exact planar areas ----
##============================================================================##

test_that("local grid adjacency is invariant across the date line and hemispheres", {
  # The date line runs between the two inner columns of a continuous 178 to 182 grid.
  for (west in c(178, -125)) {
    raster <- terra::rast(
      nrows = 2,
      ncols = 4,
      xmin = west,
      xmax = west + 4,
      ymin = -19,
      ymax = -17,
      crs = "EPSG:4326"
    )
    terra::values(raster) <- c(1, 1, 0, 0, 0, 0, 1, 1)
    stack <- c(raster, 1 - raster)
    names(stack) <- c("a", "b")
    slice <- biodiv_as_cube(stack)
    restored <- biodiv_to_raster(biodiv_unpack(slice), slice)
    expect_true(terra::compareGeom(restored, stack))
    expect_equal(terra::values(restored), terra::values(stack))
    expect_equal(
      biodiv_gstar(raster, nsim = 0)$cells$n_nbrs,
      rep(c(4, 6, 6, 4), 2)
    )
    spatial <- biodiv_beta_spatial(slice)$metrics
    expect_equal(spatial$n_neighbors, rep(c(3, 5, 5, 3), 2))
    expect_equal(spatial$TBD_total, rep(c(2 / 3, 3 / 5, 3 / 5, 2 / 3), 2))
    expect_error(biodiv_fragmentation(slice), "Reproject")
    expect_error(biodiv_pa_coverage(raster, NULL, NULL), "projected equal-area")
  }
})

test_that("single projected cells preserve metric area and missingness policies", {
  cell <- terra::rast(
    nrows = 1,
    ncols = 1,
    xmin = 0,
    xmax = 10,
    ymin = 0,
    ymax = 10,
    crs = "EPSG:3035"
  )
  terra::values(cell) <- 1
  expect_equal(biodiv_fragmentation(cell)$Total_Area_ha, 0.01)
  expect_equal(biodiv_gstar(cell, nsim = 0)$cells$n_nbrs, 1)
  polygon <- sf::st_as_sfc(sf::st_bbox(
    c(xmin = 0, xmax = 10, ymin = 0, ymax = 10),
    crs = sf::st_crs(3035)
  ))
  expect_equal(biodiv_pa_coverage(cell, polygon, polygon)$pa_coverage_pct, 100)
  terra::values(cell) <- NA_real_
  expect_error(biodiv_as_cube(cell, na_policy = "error"), "missing")
  expect_error(biodiv_gstar(cell), "finite cell")
})

test_that("the two exact polygon kernels leave the R random stream untouched", {
  # Restore the caller's RNG state even if an assertion fails.
  previous <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(
    {
      if (!is.null(previous)) {
        assign(".Random.seed", previous, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  ring <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0))
  domain <- sf::st_sfc(sf::st_polygon(list(ring)))
  fractions <- function() {
    fastbiodiv:::exact_poly_cell_frac_cpp(
      ring[, 1],
      ring[, 2],
      1L,
      5L,
      FALSE,
      1L,
      1L,
      0,
      1,
      1,
      1
    )
  }
  coverage <- function() {
    fastbiodiv:::exact_pa_coverage_cpp(
      domain,
      list(domain),
      1L,
      1L,
      0,
      1,
      1,
      1
    )$dom_frac
  }
  for (kernel in list(fractions, coverage)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    value <- kernel()
    created <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    expect_false(created)
    expect_equal(value, 1)
    set.seed(871L)
    before <- serialize(.GlobalEnv$.Random.seed, NULL)
    value <- kernel()
    expect_identical(serialize(.GlobalEnv$.Random.seed, NULL), before)
    expect_equal(value, 1)
  }
})

##============================================================================##

##============================================================================##
## Portable packed data and numeric formatting ----
##============================================================================##

test_that("packed file paths and numeric results survive Greek names and decimal commas", {
  folder <- tempfile("\u03b4\u03bf\u03ba\u03b9\u03bc\u03ae_fastbiodiv path ")
  dir.create(folder)
  original <- options(OutDec = ",")
  on.exit(options(original), add = TRUE)
  expect_identical(format(1.5), "1,5")

  # Cross two 64-bit boundaries, including a partial final word.
  sites <- matrix(
    0L,
    2L,
    129L,
    dimnames = list(NULL, paste0("taxon + ", 1:129))
  )
  sites[1, c(1, 64, 65, 128, 129)] <- 1L
  sites[2, c(63, 66, 127)] <- 1L
  packed <- biodiv_as_bitmat(sites)
  path <- file.path(folder, "packed record.rds")
  saveRDS(packed, path)
  expect_identical(biodiv_bitmat_to_matrix(readRDS(path)), sites)

  # Exercise the native file reader with the same payload and a real manifest.
  manifest <- list(
    cube_version = 1L,
    pack_layout = "cell_major_u64",
    regimes = "r",
    scenarios = "s",
    n_valid_cells = 2L,
    n_species = 129L,
    species = data.frame(species = colnames(sites))
  )
  saveRDS(manifest, file.path(folder, "manifest.rds"))
  writeBin(biodiv_as_cube(sites)$bits_raw, file.path(folder, "bits_r_s.bin"))
  slice <- biodiv_as_cube(folder, cell_area_km2 = 2.5)
  expect_identical(biodiv_unpack(slice), sites)
  expect_equal(biodiv_alpha(slice)$metrics$WE, c(5, 3) / 2.5)
})

##============================================================================##
