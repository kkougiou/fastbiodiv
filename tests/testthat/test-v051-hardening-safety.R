test_that("v0.5.1 zero-legacy: biodiv_map_interactive is retired", {
  ns_exports <- getNamespaceExports("fastbiodiv")
  expect_false("biodiv_map_interactive" %in% ns_exports)
})

test_that("v0.5.1 C++ safety: invalid/NA species and site indices error cleanly before OpenMP", {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 600, ymin = 0, ymax = 600,
                   crs = "EPSG:3035", nlyrs = 3)
  names(r) <- c("sp1", "sp2", "sp3")
  terra::values(r[[1]]) <- rep(c(1L, 0L), 18L)
  terra::values(r[[2]]) <- rep(c(0L, 1L), 18L)
  terra::values(r[[3]]) <- c(rep(1L, 10L), rep(0L, 26L))
  sl <- biodiv_as_cube(r)

  # R-level validation in biodiv_fragmentation() & biodiv_unpack()
  expect_error(biodiv_fragmentation(sl, species = 0L), "out-of-range")
  expect_error(biodiv_fragmentation(sl, species = 4L), "out-of-range")
  expect_error(biodiv_fragmentation(sl, species = NA_integer_), "finite integers")
  expect_error(biodiv_fragmentation(sl, species = 1.5), "finite integers")
  expect_error(biodiv_fragmentation(sl, species = "missing_sp"), "not found")
  expect_error(biodiv_unpack(sl, species = c(1L, NA_integer_)), "finite integers")
  expect_error(biodiv_unpack(sl, species = 99L), "out-of-range")

  # Direct C++ bounds guards before OpenMP loop (must never OOB read or crash!)
  expect_error(
    fastbiodiv:::fragmentation_uf_cpp(
      sl$bits_raw, as.numeric(sl$n_valid_cells), sl$n_species,
      c(1L, 0L), as.integer(sl$grid_meta$valid_cells),
      6L, 6L, 100.0, 100.0, 8L, FALSE, 2L
    ),
    "out of range"
  )
  expect_error(
    fastbiodiv:::fragmentation_uf_cpp(
      sl$bits_raw, as.numeric(sl$n_valid_cells), sl$n_species,
      c(1L, NA_integer_), as.integer(sl$grid_meta$valid_cells),
      6L, 6L, 100.0, 100.0, 8L, FALSE, 2L
    ),
    "out of range|NA"
  )
  expect_error(
    fastbiodiv:::unpack_species_u64_cpp(sl$bits_raw, as.numeric(sl$n_valid_cells), sl$n_species, NA_integer_),
    "out of range|NA"
  )

  # Site index guards in pairwise beta and zeta
  expect_error(biodiv_pairwise_beta(sl, sites = c(1L, NA_integer_)), "finite")
  expect_error(biodiv_pairwise_beta(sl, sites = c(1L, 999L)), "out-of-range")
  expect_error(biodiv_zeta(sl, sites = c(1L, NA_integer_)), "finite")
  expect_error(biodiv_zeta(sl, sites = c(1L, 999L)), "out-of-range")
})

test_that("v0.5.1 UTF-8 paths: read_cube_bin_cpp opens Greek and accented esm_cube paths cleanly", {
  # Base R gzfile() needs a UTF-8 CTYPE for this Unicode fixture on Windows.
  # The compiled cube reader is still exercised with the original Unicode path.
  if (.Platform$OS.type == "windows") {
    old_ctype <- Sys.getlocale("LC_CTYPE")
    on.exit(Sys.setlocale("LC_CTYPE", old_ctype), add = TRUE)
    expect_match(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), "utf8")
  }
  u8_dir <- file.path(tempdir(), "fb_u8_\u0394\u03bf\u03ba\u03b9\u03bc\u03ae_\u00e9\u00e0\u00fc")
  dir.create(u8_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(u8_dir, recursive = TRUE), add = TRUE)

  m <- matrix(c(1L, 0L, 1L, 0L, 1L, 1L, 0L, 1L), nrow = 4L, ncol = 2L)
  colnames(m) <- c("SpA", "SpB")
  bits <- fastbiodiv:::pack_matrix_u64_cpp(m)
  bin_file <- file.path(u8_dir, "bits_reg1_sc1.bin")
  con <- file(bin_file, open = "wb")
  writeBin(bits, con)
  close(con)

  man <- list(
    cube_version  = 1L,
    pack_layout   = "cell_major_u64",
    regimes       = "reg1",
    scenarios     = "sc1",
    n_valid_cells = 4L,
    n_species     = 2L,
    species       = data.frame(species = c("SpA", "SpB"), stringsAsFactors = FALSE),
    grid          = list(nrow = 2L, ncol = 2L, ext = c(xmin = 0, xmax = 200, ymin = 0, ymax = 200),
                         crs = "EPSG:3035", valid_cells = 1:4, cell_area_km2 = rep(0.01, 4L))
  )
  saveRDS(man, file.path(u8_dir, "manifest.rds"))

  sl <- biodiv_as_cube(u8_dir)
  expect_s3_class(sl, "biodiv_slice")
  expect_identical(unname(biodiv_unpack(sl)), unname(m))
})

test_that("v0.5.1 C6: biodiv_bioregions preserves caller .Random.seed", {
  set.seed(9999L)
  invisible(stats::runif(3L))
  seed_before <- get(".Random.seed", envir = .GlobalEnv)

  mat <- matrix(0L, nrow = 20L, ncol = 6L, dimnames = list(NULL, paste0("sp", 1:6)))
  mat[1:10, 1:3] <- 1L
  mat[11:20, 4:6] <- 1L
  br <- biodiv_bioregions(mat, k = 2L, max_sites = 10L, seed = 42L)
  expect_equal(br$k, 2L)
  expect_identical(get(".Random.seed", envir = .GlobalEnv), seed_before)
})

test_that("v0.5.1 Day-1 edge cases: 1-species, NA traits, duplicate species, Gi* alignment, all-NA PA, k > n_sites", {
  # 1. 1-species + tree errors informatively in biodiv_alpha() and biodiv_alpha_prob()
  tr2 <- ape::read.tree(text = "(sp1:1,sp2:1);")
  m1 <- matrix(c(1L, 0L, 1L), nrow = 3L, ncol = 1L, dimnames = list(NULL, "sp1"))
  expect_error(biodiv_alpha(m1, tree = tr2), "at least 2")
  expect_error(biodiv_alpha_prob(m1 * 0.5, tree = tr2), "at least 2")
  # 1-species WITHOUT tree works cleanly
  expect_equal(biodiv_alpha(m1)$metrics$SR, c(1, 0, 1))

  # 2. biodiv_functional(): duplicate traits$species, NA Euclidean distances, 1-species dendrogram guard
  tr_dup <- data.frame(species = c("sp1", "sp1"), h = c(10, 20), stringsAsFactors = FALSE)
  expect_error(biodiv_functional(m1, tr_dup), "duplicate")

  m2 <- cbind(sp1 = c(1L, 1L, 0L), sp2 = c(0L, 1L, 1L))
  tr_na <- data.frame(h = c(10, NA_real_), row.names = c("sp1", "sp2"))
  expect_error(biodiv_functional(m2, tr_na, dist_method = "euclidean"), "non-finite|gower")

  tr_1sp <- data.frame(h = 10, row.names = "sp1")
  expect_warning(
    f1 <- biodiv_functional(m1, tr_1sp),
    "at least 2 species"
  )
  expect_equal(f1$metrics$FDis[1L], 0.0)
  expect_true(all(is.na(f1$metrics$FD)))
  expect_no_warning(f1_no_tree <- biodiv_functional(m1, tr_1sp, metrics = c("CWM", "FDis", "RaoQ")))
  expect_equal(f1_no_tree$cwm$CWM_h[1L], 10.0)

  # 3. biodiv_gstar_transitions() & biodiv_gstar_consensus() reject mismatched valid_cell masks
  r_a <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 400, crs = "EPSG:3035")
  v_a <- seq_len(16L) * 1.0; v_a[1L] <- NA_real_; terra::values(r_a) <- v_a
  r_b <- terra::rast(r_a)
  v_b <- seq_len(16L) * 1.0; v_b[16L] <- NA_real_; terra::values(r_b) <- v_b
  g_a <- biodiv_gstar(r_a, nsim = 19L, seed = 1L)
  g_b <- biodiv_gstar(r_b, nsim = 19L, seed = 1L)
  expect_error(biodiv_gstar_transitions(list(g_a, g_b)), "valid_cell")
  expect_error(biodiv_gstar_consensus(g_a, g_b), "valid_cell")

  # 4. biodiv_pa_coverage() on all-NA raster returns typed 0-row data.frame (not NULL!)
  r_na <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 400, crs = "EPSG:3035")
  terra::values(r_na) <- NA_real_
  dom <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 400, ymin = 0, ymax = 400), crs = 3035)))
  pa  <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 200, ymin = 0, ymax = 200), crs = 3035)))
  cov0 <- biodiv_pa_coverage(r_na, domain_poly = dom, pa_polys = list(P = pa))
  expect_s3_class(cov0, "data.frame")
  expect_equal(nrow(cov0), 0L)
  expect_true(all(c("pa_name", "class", "domain_km2", "pa_overlap_km2", "pa_coverage_pct") %in% names(cov0)))

  # 5. biodiv_bioregions() rejects k > n_sites cleanly
  m_small <- matrix(0L, nrow = 5L, ncol = 4L, dimnames = list(NULL, paste0("s", 1:4)))
  m_small[1:2, 1:2] <- 1L; m_small[3:5, 3:4] <- 1L
  expect_error(biodiv_bioregions(m_small, k = 10L), "between 1 and")

})
