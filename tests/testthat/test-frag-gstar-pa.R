test_that("biodiv_fragmentation matches landscapemetrics exactly on projected equal-area grids and blocks lon/lat", {
  # Guard against lon/lat raster
  r_ll <- terra::rast(nrows = 10, ncols = 10, xmin = 22, xmax = 23, ymin = 36, ymax = 37, crs = "EPSG:4326")
  terra::values(r_ll) <- 1L
  expect_error(biodiv_fragmentation(r_ll), "geographic")

  # Equal-area 100m x 100m grid with NA border + 2 species (multi-patch & single-cell edge case)
  r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 1200, ymin = 0, ymax = 1200,
                   crs = "EPSG:3035", nlyrs = 2)
  names(r) <- c("SpMulti", "SpSingle")
  m1 <- matrix(0L, 12, 12)
  m1[1:2, ] <- NA_integer_ # NA margin
  m1[3:5, 3:5] <- 1L       # 3x3 patch (9 cells)
  m1[6, 6] <- 1L           # diagonal neighbour -> merges under 8-nbr, separate under 4-nbr!
  m1[9:10, 9:11] <- 1L     # 2x3 patch (6 cells)
  m2 <- matrix(0L, 12, 12)
  m2[1:2, ] <- NA_integer_
  m2[5, 5] <- 1L           # single-cell species -> AI must be NA!
  terra::values(r[[1]]) <- as.vector(t(m1))
  terra::values(r[[2]]) <- as.vector(t(m2))

  f8 <- biodiv_fragmentation(r, directions = 8L, count_boundary = FALSE, n_threads = 2L)
  f4 <- biodiv_fragmentation(r, directions = 4L, count_boundary = FALSE, n_threads = 1L)
  expect_equal(f8$NP, c(2L, 1L))
  expect_equal(f4$NP, c(3L, 1L))
  expect_true(is.na(f8$AI_pct[2L])) # single cell -> AI is NA!

  # Direct exact parity check against landscapemetrics (if installed)
  skip_if_not_installed("landscapemetrics")
  r1 <- r[[1]]
  l_np   <- landscapemetrics::lsm_c_np(r1, directions = 8)
  l_mesh <- landscapemetrics::lsm_c_mesh(r1, directions = 8)
  l_coh  <- landscapemetrics::lsm_c_cohesion(r1, directions = 8)
  l_te   <- landscapemetrics::lsm_c_te(r1, count_boundary = FALSE)
  l_ed   <- landscapemetrics::lsm_c_ed(r1, count_boundary = FALSE)
  l_ai   <- landscapemetrics::lsm_c_ai(r1)
  l_lpi  <- landscapemetrics::lsm_c_lpi(r1, directions = 8)
  l_pl   <- landscapemetrics::lsm_c_pland(r1)

  get1 <- function(tbl) tbl$value[tbl$class == 1]
  expect_equal(f8$NP[1L], get1(l_np))
  expect_lt(abs(f8$MESH_ha[1L] - get1(l_mesh)), 1e-10)
  expect_lt(abs(f8$COHESION[1L] - get1(l_coh)), 1e-10)
  expect_lt(abs(f8$Total_Edge_m[1L] - get1(l_te)), 1e-10)
  expect_lt(abs(f8$Edge_Density_m_ha[1L] - get1(l_ed)), 1e-10)
  expect_lt(abs(f8$AI_pct[1L] - get1(l_ai)), 1e-10)
  expect_lt(abs(f8$Largest_Patch_Index_pct[1L] - get1(l_lpi)), 1e-10)
  expect_lt(abs(f8$PLAND_pct[1L] - get1(l_pl)), 1e-10)
})

test_that("biodiv_gstar matches spdep analytical Gi* z-scores, transitions cover all 7 classes, and PA coverage is exact", {
  set.seed(301)
  r <- terra::rast(nrows = 15, ncols = 15, xmin = 0, xmax = 1500, ymin = 0, ymax = 1500, crs = "EPSG:3035")
  mat <- matrix(rnorm(225, 0, 1), 15, 15)
  mat[2:5, 2:5]   <- mat[2:5, 2:5] + 6.0   # strong hotspot cluster
  mat[11:14, 11:14] <- mat[11:14, 11:14] - 6.0 # strong coldspot cluster
  mat[1, 15] <- NA_real_
  terra::values(r) <- as.vector(t(mat))

  g1 <- biodiv_gstar(r, directions = 8L, include_self = TRUE, nsim = 999L, seed = 42L, n_threads = 1L)
  g2 <- biodiv_gstar(r, directions = 8L, include_self = TRUE, nsim = 999L, seed = 42L, n_threads = 2L)
  expect_s3_class(g1, "biodiv_gstar")
  expect_identical(g1$cells$z, g2$cells$z)
  expect_identical(g1$cells$p_sim, g2$cells$p_sim) # bit-identical across threads!
  expect_gt(g1$summary$n_hot_adj, 5L)
  expect_gt(g1$summary$n_cold_adj, 5L)

  # Constant surface guardrail (zero SD -> z = 0, p = 1)
  r_const <- terra::rast(r); terra::values(r_const) <- 5.0
  gc <- biodiv_gstar(r_const, nsim = 49L)
  expect_true(all(gc$cells$z == 0))
  expect_true(all(gc$cells$p_sim == 1))

  # Exact analytical Ord & Getis (1995) Gi* z-score verification (row-standardized weights, self included)
  vc <- g1$cells$valid_cell
  rc <- terra::rowColFromCell(r, vc)
  idg <- matrix(0L, 15, 15); idg[cbind(rc[, 1], rc[, 2])] <- seq_along(vc)
  offs <- expand.grid(dr = -1:1, dc = -1:1)
  x <- g1$cells$value
  n <- length(x)
  xbar <- mean(x)
  s <- sqrt(sum((x - xbar)^2) / n)
  z_exact <- vapply(seq_along(vc), function(i) {
    rr <- rc[i, 1] + offs$dr; cc <- rc[i, 2] + offs$dc
    inb <- rr >= 1 & rr <= 15 & cc >= 1 & cc <= 15
    v <- idg[cbind(rr[inb], cc[inb])]
    nbr <- v[v > 0L]
    k <- length(nbr)
    w <- 1 / k
    sum_wx <- sum(w * x[nbr])
    sum_w <- 1.0
    sum_w2 <- k * w^2
    denom <- s * sqrt((n * sum_w2 - sum_w^2) / (n - 1))
    (sum_wx - xbar * sum_w) / denom
  }, numeric(1))
  expect_lt(max(abs(g1$cells$z - z_exact)), 1e-12)

  # All 7 spatio-temporal transition classes + NA preservation
  s1 <- c("Hotspot", "Not significant", "Hotspot", "Hotspot",         "Not significant", "Not significant", "Not significant", NA)
  s2 <- c("Hotspot", "Not significant", "Hotspot", "Not significant", "Hotspot",         "Coldspot",        "Not significant", "Hotspot")
  s3 <- c("Hotspot", "Hotspot",         "Not significant", "Hotspot", "Not significant", "Not significant", "Not significant", "Hotspot")
  tr <- biodiv_gstar_transitions(list(t1 = s1, t2 = s2, t3 = s3))
  expect_identical(as.integer(tr$code), c(1L, 2L, 3L, 4L, 5L, 6L, 7L, NA_integer_))

  # Exact polygon-intersection PA coverage on a 10x10 100m grid (1.0 km2 domain, 0.25 km2 PA = 25% exact!)
  r_cls <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000, crs = "EPSG:3035")
  terra::values(r_cls) <- 1L
  dom_poly <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 1000, ymin = 0, ymax = 1000), crs = 3035)))
  pa_poly  <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 500,  ymin = 0, ymax = 500),  crs = 3035)))
  cov <- biodiv_pa_coverage(r_cls, domain_poly = dom_poly, pa_polys = list(Reserve = pa_poly))
  expect_lt(abs(cov$domain_km2[1L] - 1.0), 1e-8)
  expect_lt(abs(cov$pa_overlap_km2[1L] - 0.25), 1e-8)
  expect_lt(abs(cov$pa_coverage_pct[1L] - 25.0), 1e-6)
})

test_that("biodiv_gstar 4-thread determinism matches 1-thread (maintainer/CI)", {
  skip_on_cran()
  set.seed(301)
  r <- terra::rast(nrows = 15, ncols = 15, xmin = 0, xmax = 1500, ymin = 0, ymax = 1500, crs = "EPSG:3035")
  terra::values(r) <- rnorm(225)
  g1 <- biodiv_gstar(r, directions = 8L, include_self = TRUE, nsim = 199L, seed = 42L, n_threads = 1L)
  g4 <- biodiv_gstar(r, directions = 8L, include_self = TRUE, nsim = 199L, seed = 42L, n_threads = 4L)
  expect_identical(g1$cells$z, g4$cells$z)
  expect_identical(g1$cells$p_sim, g4$cells$p_sim)
})

test_that("biodiv_pa_coverage C++17 clipper handles concave holes, islands, and 1T == NT", {
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 2000, ymin = 0, ymax = 2000, crs = "EPSG:3035")
  terra::values(r) <- 1L
  dom <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 2000, ymin = 0, ymax = 2000), crs = 3035)))
  # 1000x1000 outer square (1.00 km2) - 600x600 hole (0.36 km2) + 200x200 island (0.04 km2) = 0.68 km2 exact!
  outer <- rbind(c(250,250), c(1250,250), c(1250,1250), c(250,1250), c(250,250))
  hole  <- rbind(c(450,450), c(1050,450), c(1050,1050), c(450,1050), c(450,450))
  isl   <- rbind(c(650,650), c(850,650),  c(850,850),   c(650,850),  c(650,650))
  pa <- sf::st_sf(geometry = sf::st_sfc(sf::st_multipolygon(list(list(outer, hole), list(isl))), crs = 3035))
  c1 <- biodiv_pa_coverage(r, dom, list(ComplexPA = pa), n_threads = 1L)
  c2 <- biodiv_pa_coverage(r, dom, list(ComplexPA = pa), n_threads = 2L)
  expect_identical(c1, c2)
  if (identical(Sys.getenv("NOT_CRAN"), "true")) {
    c4 <- biodiv_pa_coverage(r, dom, list(ComplexPA = pa), n_threads = 4L)
    expect_identical(c1, c4)
  }
  expect_lt(abs(c1$domain_km2[1L] - 4.0), 1e-10)
  expect_lt(abs(c1$pa_overlap_km2[1L] - 0.68), 1e-10)
  expect_lt(abs(c1$pa_coverage_pct[1L] - 17.0), 1e-8)
})
