test_that("biodiv_hotspots single-metric, multi-metric CWE intersect PE, refugia rules, PA gaps, as_raster, and edge cases work cleanly", {
  # 1. Single-metric exact L1/L5/L10 and backward-compatible schema
  v <- c(0, 0, NA_real_, seq(1, 100, by = 1))
  hs1 <- biodiv_hotspots(v, top_pcts = c(1, 5, 10))
  expect_s3_class(hs1, "biodiv_hotspots")
  expect_true(is.list(hs1))
  expect_identical(colnames(hs1$hotspots), c("L1", "L5", "L10"))
  expect_identical(names(hs1$thresholds), c("L1", "L5", "L10"))
  expect_null(hs1$metric_hotspots)
  expect_null(hs1$refugia)
  expect_null(hs1$conservation_gaps)
  # Zeros and NAs must NEVER be flagged as hotspots
  expect_false(any(hs1$hotspots[1:3, ]))
  expect_identical(hs1$summary$n_hotspot_cells, as.integer(colSums(hs1$hotspots)))
  # Provenance envelope
  meta <- attr(hs1, "esmverse_meta")
  expect_true(is.list(meta))
  expect_identical(meta$function_name, "biodiv_hotspots")
  expect_identical(meta$schema, "esmverse_meta_v1")

  # 2. Multi-metric CWE intersect PE Priority Hotspots & Anthropocene Refugia
  # Construct 100 positive cells (1..100) with explicit known top-10% overlaps:
  # CWE top-10%: cells 91..100 (and let's ensure clean distinct values 1..100)
  # PE  top-10%: cells 86..95  -> baseline CWE intersect PE at L10 = cells 91..95 (5 cells!)
  n_c <- 100L
  cwe_b <- as.numeric(seq_len(n_c))
  pe_b  <- c(seq_len(85L), seq(91, 100, by = 1), seq(86, 90, by = 1)) # indices 86..95 are top 10!

  # 4 future scenarios for CWE and PE:
  # s1: cells 91..95 all remain in top-10% of both
  # s2: cells 91..94 remain in top-10% of both (95 drops)
  # s3: cells 91..93 remain in top-10% of both (94, 95 drop)
  # s4: cells 91..92 remain in top-10% of both (93, 94, 95 drop)
  # Future persistence fractions for baseline priority hotspots 91..95:
  #   91: 4/4 (1.00) -> strict, majority, 0.75
  #   92: 4/4 (1.00) -> strict, majority, 0.75
  #   93: 3/4 (0.75) -> majority, 0.75 (NOT strict)
  #   94: 2/4 (0.50) -> majority (NOT strict, NOT 0.75)
  #   95: 1/4 (0.25) -> none
  drop_idx <- function(vec, idx) {
    out <- vec
    out[idx] <- 1.0
    out
  }
  f_s1 <- list(CWE = cwe_b, PE = pe_b)
  f_s2 <- list(CWE = drop_idx(cwe_b, 95L), PE = pe_b)
  f_s3 <- list(CWE = drop_idx(cwe_b, c(94L, 95L)), PE = pe_b)
  f_s4 <- list(CWE = drop_idx(cwe_b, c(93L, 94L, 95L)), PE = pe_b)

  # Scenario-major layout vs metric-major layout must be identical
  hs_strict <- biodiv_hotspots(
    baseline = list(CWE = cwe_b, PE = pe_b),
    futures  = list(s1 = f_s1, s2 = f_s2, s3 = f_s3, s4 = f_s4),
    top_pcts = 10,
    refugia_rule = "strict",
    combine = "intersect"
  )
  hs_metric_major <- biodiv_hotspots(
    baseline = list(CWE = cwe_b, PE = pe_b),
    futures  = list(
      CWE = cbind(f_s1$CWE, f_s2$CWE, f_s3$CWE, f_s4$CWE),
      PE  = cbind(f_s1$PE,  f_s2$PE,  f_s3$PE,  f_s4$PE)
    ),
    top_pcts = 10,
    refugia_rule = "strict",
    combine = "intersect"
  )
  expect_identical(hs_strict$hotspots, hs_metric_major$hotspots)
  expect_identical(hs_strict$refugia, hs_metric_major$refugia)
  expect_identical(hs_strict$future_persistence_frac, hs_metric_major$future_persistence_frac)
  expect_identical(which(hs_strict$hotspots[, "L10"]), 91:95)
  expect_identical(which(hs_strict$refugia[, "L10"]), 91:92)
  expect_identical(which(hs_strict$refugia_strict[, "L10"]), 91:92)
  expect_identical(which(hs_strict$refugia_majority[, "L10"]), 91:94)
  expect_identical(rownames(hs_strict$thresholds), c("CWE", "PE"))
  expect_identical(names(hs_strict$metric_hotspots), c("CWE", "PE"))

  # Majority and custom fraction rules
  hs_maj <- biodiv_hotspots(
    baseline = list(CWE = cwe_b, PE = pe_b),
    futures  = list(f_s1, f_s2, f_s3, f_s4),
    top_pcts = 10,
    refugia_rule = "majority"
  )
  expect_identical(which(hs_maj$refugia[, "L10"]), 91:94)

  hs_f75 <- biodiv_hotspots(
    baseline = list(CWE = cwe_b, PE = pe_b),
    futures  = list(f_s1, f_s2, f_s3, f_s4),
    top_pcts = 10,
    refugia_rule = "fraction",
    refugia_fraction = 0.75
  )
  expect_identical(which(hs_f75$refugia[, "L10"]), 91:93)

  # Union mode
  hs_union <- biodiv_hotspots(
    baseline = list(CWE = cwe_b, PE = pe_b),
    top_pcts = 10,
    combine = "union"
  )
  expect_identical(which(hs_union$hotspots[, "L10"]), 86:100)

  # 3. Priority Conservation Gaps (< 10% PA coverage) via pa_coverage_pct and pa_mask
  pa_pct <- rep(0.0, n_c)
  pa_pct[91] <- 50.0   # protected
  pa_pct[92] <- 10.0   # exact 10% -> NOT < 10%, protected!
  pa_pct[93] <- 9.9    # < 10% -> conservation gap!
  pa_pct[94] <- 0.0    # gap!
  pa_pct[95] <- 0.0    # gap!

  hs_gap <- biodiv_hotspots(
    baseline = list(CWE = cwe_b, PE = pe_b),
    futures  = list(f_s1, f_s2, f_s3, f_s4),
    top_pcts = 10,
    refugia_rule = "majority",
    pa_coverage_pct = pa_pct,
    gap_threshold_pct = 10
  )
  expect_identical(which(hs_gap$conservation_gaps[, "L10"]), 93:95)
  expect_identical(which(hs_gap$refugia_gaps[, "L10"]), 93:94)
  expect_equal(hs_gap$summary$n_gap_cells, 3L)
  expect_equal(hs_gap$summary$pct_hotspot_unprotected, 60.0)
  expect_equal(hs_gap$summary$n_refugia_gap_cells, 2L)
  expect_equal(hs_gap$summary$pct_refugia_unprotected, 50.0)

  pa_msk <- rep(FALSE, n_c); pa_msk[c(91L, 92L)] <- TRUE
  hs_msk <- biodiv_hotspots(
    baseline = list(CWE = cwe_b, PE = pe_b),
    top_pcts = 10,
    pa_mask = pa_msk
  )
  expect_identical(which(hs_msk$conservation_gaps[, "L10"]), 93:95)
  expect_error(biodiv_hotspots(cwe_b, pa_coverage_pct = pa_pct, pa_mask = pa_msk), "not both")

  # 4. SpatRaster multi-metric input + as_raster = TRUE preserving NA sea mask
  r_base <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
                        crs = "EPSG:3035", nlyrs = 2)
  names(r_base) <- c("CWE", "PE")
  cwe_r <- cwe_b; pe_r <- pe_b
  cwe_r[1:5] <- NA_real_; pe_r[1:5] <- NA_real_
  terra::values(r_base[[1]]) <- cwe_r
  terra::values(r_base[[2]]) <- pe_r
  r_pa <- terra::rast(r_base[[1]]); terra::values(r_pa) <- pa_pct

  hs_r <- biodiv_hotspots(
    baseline = r_base,
    futures  = list(r_base),
    top_pcts = c(5, 10),
    refugia_rule = "strict",
    pa_coverage_pct = r_pa,
    as_raster = TRUE
  )
  expect_s4_class(hs_r$raster, "SpatRaster")
  expect_true(all(c("hotspot_L10", "refugia_L10", "future_persistence_L10",
                    "gap_hotspot_L10", "gap_refugia_L10") %in% names(hs_r$raster)))
  expect_true(all(is.na(terra::values(hs_r$raster[["hotspot_L10"]], mat = FALSE)[1:5])))
  expect_identical(
    which(terra::values(hs_r$raster[["hotspot_L10"]], mat = FALSE) == 1L),
    which(hs_r$hotspots[, "L10"])
  )
  expect_output(print(hs_r), "<biodiv_hotspots>")

  # 5. Edge cases: all-zero, all-NA, constant positive ties, length-0, invalid args
  hs_zero <- biodiv_hotspots(rep(0, 20), futures = cbind(rep(0, 20), rep(0, 20)))
  expect_identical(hs_zero$summary$n_hotspot_cells, c(0L, 0L, 0L))
  expect_true(all(is.na(hs_zero$thresholds)))

  hs_na <- biodiv_hotspots(rep(NA_real_, 10))
  expect_identical(hs_na$summary$n_hotspot_cells, c(0L, 0L, 0L))

  hs_tie <- biodiv_hotspots(c(0, rep(0.3, 10)), top_pcts = c(1, 5, 10))
  expect_identical(hs_tie$summary$n_hotspot_cells, c(10L, 10L, 10L))

  hs_empty <- biodiv_hotspots(numeric(0), top_pcts = c(5, 10))
  expect_identical(nrow(hs_empty$hotspots), 0L)
  expect_identical(hs_empty$summary$n_hotspot_cells, c(0L, 0L))

  expect_error(biodiv_hotspots(cwe_b, as_raster = TRUE), "SpatRaster")
  expect_error(biodiv_hotspots(cwe_b, top_pcts = c(0, 10)), "top_pcts")
})

test_that("biodiv_pa_coverage C++17 engine matches sf::st_union + st_intersection + exactextractr to <= 1e-12 km2 on torture geometries", {
  # 20 x 20 grid at 100 m (2 km x 2 km = 4 km2) in EPSG:3035
  r <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 2000, ymin = 0, ymax = 2000, crs = "EPSG:3035")
  # Two classes + NA strip so class aggregation is also exercised
  cls_v <- rep(1L, 400L)
  cls_v[1:100] <- 2L
  cls_v[seq(1, 400, by = 37)] <- NA_integer_
  terra::values(r) <- cls_v

  # Domain: 2 overlapping parts + 1 concave C-shape with a hole + an island inside the hole + overhang past xmin/xmax
  dom_p1 <- rbind(c(-200, 100), c(1450, 100), c(1450, 1850), c(-200, 1850), c(-200, 100))
  dom_hole <- rbind(c(420, 420), c(1180, 420), c(1180, 1180), c(420, 1180), c(420, 420))
  dom_island <- rbind(c(630, 630), c(970, 630), c(970, 970), c(630, 970), c(630, 630))
  # Overlapping second domain piece (intentionally reversed CW winding!) extending east of xmax
  dom_p2 <- rbind(c(1200, 350), c(1200, 1650), c(2300, 1650), c(2300, 350), c(1200, 350))
  # Concave notch overlapping part 1
  dom_p3 <- rbind(c(150, 1300), c(900, 1300), c(900, 1950), c(600, 1950),
                  c(600, 1550), c(350, 1550), c(350, 1950), c(150, 1950), c(150, 1300))

  dom_sf <- sf::st_sf(
    id = 1:3,
    geometry = sf::st_sfc(
      sf::st_multipolygon(list(list(dom_p1, dom_hole), list(dom_island))),
      sf::st_polygon(list(dom_p2)),
      sf::st_polygon(list(dom_p3)),
      crs = 3035
    )
  )

  # PA: overlapping SAC + SPA polygons, rotated/slanted diamonds, hole, coastal overhang OUTSIDE domain!
  # PA1: overlaps domain hole, island, and extends outside top/bottom of domain (coastal marine overhang!)
  pa_p1 <- rbind(c(250, -150), c(1550, 250), c(1350, 1980), c(50, 1650), c(250, -150))
  pa_h1 <- rbind(c(500, 500), c(1050, 500), c(1050, 1050), c(500, 1050), c(500, 500))
  # PA2: overlaps PA1 heavily AND shares exact horizontal/vertical grid lines (y=1000, x=1000)
  pa_p2 <- rbind(c(800, 200), c(1900, 200), c(1900, 1000), c(1000, 1000),
                 c(1000, 1750), c(800, 1750), c(800, 200))
  # PA3: disjoint outside domain entirely
  pa_p3 <- rbind(c(2050, 10), c(2250, 10), c(2250, 200), c(2050, 200), c(2050, 10))
  # PA4: tiny diamond inside cell covering shared edge + island
  pa_p4 <- rbind(c(700, 700), c(920, 810), c(800, 960), c(660, 820), c(700, 700))

  pa_sf <- sf::st_sf(
    site = c("SAC_1", "SPA_2", "Offshore_3", "Island_4"),
    geometry = sf::st_sfc(
      sf::st_polygon(list(pa_p1, pa_h1)),
      sf::st_polygon(list(pa_p2)),
      sf::st_polygon(list(pa_p3)),
      sf::st_polygon(list(pa_p4)),
      crs = 3035
    )
  )
  pa_empty <- sf::st_sf(geometry = sf::st_sfc(crs = 3035))

  # 1T vs 2T (CRAN-safe) bit-identical + multiple PA layers in one call
  res_1t <- biodiv_pa_coverage(r, dom_sf, list(Combined = pa_sf, EmptyPA = pa_empty), n_threads = 1L)
  res_2t <- biodiv_pa_coverage(r, dom_sf, list(Combined = pa_sf, EmptyPA = pa_empty), n_threads = 2L)
  expect_identical(res_1t, res_2t)
  expect_identical(names(res_1t), c("pa_name", "class", "n_cells", "domain_km2", "pa_overlap_km2", "pa_coverage_pct"))
  expect_true(all(res_1t$pa_overlap_km2[res_1t$pa_name == "EmptyPA"] == 0.0))

  # Multi-layer SpatRaster single-pass support
  r2 <- terra::rast(r)
  terra::values(r2) <- ifelse(is.na(cls_v), NA_integer_, 1L)
  r_multi <- c(r, r2)
  names(r_multi) <- c("TwoClass", "AllOne")
  res_multi <- biodiv_pa_coverage(r_multi, dom_sf, list(Combined = pa_sf), n_threads = 2L)
  res_l2    <- biodiv_pa_coverage(r2, dom_sf, list(Combined = pa_sf), n_threads = 2L)
  expect_identical(names(res_multi), c("layer", "pa_name", "class", "n_cells", "domain_km2", "pa_overlap_km2", "pa_coverage_pct"))
  sub1 <- res_multi[res_multi$layer == "TwoClass", -1L, drop = FALSE]
  sub2 <- res_multi[res_multi$layer == "AllOne",   -1L, drop = FALSE]
  rownames(sub1) <- NULL; rownames(sub2) <- NULL
  ref1 <- res_1t[res_1t$pa_name == "Combined", , drop = FALSE]; rownames(ref1) <- NULL
  rownames(res_l2) <- NULL
  expect_identical(attr(res_multi, "esmverse_meta")$function_name, "biodiv_pa_coverage")
  expect_identical(attr(res_l2, "esmverse_meta")$function_name, "biodiv_pa_coverage")
  attr(ref1, "esmverse_meta") <- NULL
  attr(res_l2, "esmverse_meta") <- NULL
  expect_identical(sub1, ref1)
  expect_identical(sub2, res_l2)

  # All-NA multi-layer raster returns typed 0-row data.frame with layer column
  r_na2 <- c(r, r); terra::values(r_na2) <- NA_real_
  cov_na2 <- biodiv_pa_coverage(r_na2, dom_sf, pa_sf)
  expect_equal(nrow(cov_na2), 0L)
  expect_identical(names(cov_na2), c("layer", "pa_name", "class", "n_cells", "domain_km2", "pa_overlap_km2", "pa_coverage_pct"))

  # Retain the original geometry for the SpatVector and GEOS checks below.
  pa_4326 <- sf::st_transform(pa_sf, 4326)
  res_4326 <- biodiv_pa_coverage(r, terra::vect(dom_sf), list(Combined = pa_4326), n_threads = 1L)
  expect_lt(max(abs(res_4326$domain_km2 - ref1$domain_km2)), 1e-12)

  # Check round-trip recovery at the European origin of EPSG:3035. Near
  # projected (0, 0), PROJ alone can move vertices by more than 1 mm.
  origin <- c(4321000, 3210000)
  centred_grid <- terra::shift(r, dx = origin[1L], dy = origin[2L])
  centred_domain <- sf::st_set_crs(sf::st_geometry(dom_sf) + origin, 3035)
  centred_pa <- sf::st_set_crs(sf::st_geometry(pa_sf) + origin, 3035)
  centred_result <- biodiv_pa_coverage(
    centred_grid, centred_domain, sf::st_transform(centred_pa, 4326),
    n_threads = 1L
  )
  expect_lt(max(abs(centred_result$pa_overlap_km2 - ref1$pa_overlap_km2)), 1e-6)

  # Direct independent GEOS oracle via sf::st_union + sf::st_intersection + sf::st_area (<= 1e-12 km2!)
  dom_u <- sf::st_union(sf::st_make_valid(dom_sf))
  pa_u  <- sf::st_union(sf::st_make_valid(pa_sf))
  pa_in <- sf::st_intersection(pa_u, dom_u)

  # Build exact grid cell polygons aligned to terra cell indexing (top-to-bottom, left-to-right)
  bb <- sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 2000, ymax = 2000), crs = 3035)
  grid_sfc <- sf::st_make_grid(bb, n = c(20L, 20L))
  # st_make_grid orders bottom-to-top, left-to-right; map to terra row-major top-to-bottom
  row_b2t <- rep(20:1, each = 20L)
  col_l2r <- rep(1:20, times = 20L)
  terra_cell <- (row_b2t - 1L) * 20L + col_l2r
  grid_sf <- sf::st_sf(cell = terra_cell, geometry = grid_sfc)

  dom_cells <- suppressWarnings(sf::st_intersection(grid_sf, dom_u))
  pa_cells  <- suppressWarnings(sf::st_intersection(grid_sf, pa_in))
  w_dom_ref <- numeric(400L)
  w_dom_ref[dom_cells$cell] <- as.numeric(sf::st_area(dom_cells)) / 1e6
  w_pa_ref <- numeric(400L)
  w_pa_ref[pa_cells$cell] <- as.numeric(sf::st_area(pa_cells)) / 1e6

  # Check the automatic transform against GEOS on exactly the same vertices.
  pa_back <- sf::st_transform(pa_4326, 3035)
  back_in <- sf::st_intersection(sf::st_union(sf::st_make_valid(pa_back)), dom_u)
  back_cells <- sf::st_intersection(sf::st_geometry(grid_sf), back_in)
  back_id <- attr(back_cells, "idx")[, 1L]
  w_back <- numeric(400L)
  w_back[terra_cell[back_id]] <- as.numeric(sf::st_area(back_cells)) / 1e6

  for (cv in c(1L, 2L)) {
    hit <- !is.na(cls_v) & (cls_v == cv)
    auto <- res_4326$pa_overlap_km2[res_4326$class == cv]
    expect_lt(abs(auto - sum(w_back[hit])), 1e-12)
    row_c <- ref1[ref1$class == cv, ]
    expect_lt(abs(row_c$domain_km2 - sum(w_dom_ref[hit])), 1e-12)
    expect_lt(abs(row_c$pa_overlap_km2 - sum(w_pa_ref[hit])), 1e-12)
  }
})

test_that("biodiv_pa_coverage 8-thread determinism matches 1-thread bit-identically (maintainer/CI)", {
  skip_on_cran()
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 4000, ymin = 0, ymax = 4000, crs = "EPSG:3035")
  terra::values(r) <- rep(1:4, length.out = 1600L)
  dom <- sf::st_sf(geometry = sf::st_sfc(
    sf::st_polygon(list(rbind(c(123, 211), c(3877, 155), c(3910, 3812), c(88, 3765), c(123, 211)))),
    crs = 3035
  ))
  p1 <- sf::st_polygon(list(rbind(c(400, 400), c(2600, 700), c(2300, 2900), c(350, 2400), c(400, 400))))
  p2 <- sf::st_polygon(list(rbind(c(1500, 1200), c(3950, 1100), c(3800, 3950), c(1600, 3500), c(1500, 1200))))
  pa <- sf::st_sf(geometry = sf::st_sfc(p1, p2, crs = 3035))

  c1 <- biodiv_pa_coverage(r, dom, list(P = pa), n_threads = 1L)
  c8 <- biodiv_pa_coverage(r, dom, list(P = pa), n_threads = 8L)
  expect_identical(c1, c8)
})
