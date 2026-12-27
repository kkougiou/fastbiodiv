#' C++17 CSR Getis-Ord \eqn{G_i^*} With Conditional Permutation & BH-FDR Adjustment
#'
#' Builds an \eqn{O(n)} Compressed Sparse Row (CSR) Queen (8-neighbour) or Rook
#' (4-neighbour) row-standardized (`style = "W"`) contiguity graph directly on
#' valid grid cells, computes Ord & Getis (1995) analytical \eqn{G_i^*}
#' z-scores (matching `spdep::localG()` whenever the local variance factor is
#' strictly positive, and safe for zero- or negative-sum surfaces such as
#' \eqn{\Delta\text{EDGE}}) and OpenMP conditional permutation two-sided
#' p-values, and applies Benjamini-Hochberg FDR multiple-testing adjustment.
#'
#' @details
#' **Zero-variance fallback:** When a cell's neighbourhood covers all valid
#' cells with equal row-standardized weights (so the analytical variance factor
#' is zero, e.g., a complete `2 x 2` Queen grid with `include_self = TRUE`),
#' `spdep::localG()` yields `0/0` (`NaN`), whereas `biodiv_gstar()` returns
#' `z = 0` and `p_sim = 1` as an explicit finite fallback. Analytical parity
#' against `spdep::localG()` applies strictly to cells with positive variance.
#'
#' @param x Either a single-layer `terra::SpatRaster` OR a numeric vector of
#'   length `length(valid_cells)` paired with `grid_meta` (or `nrow`, `ncol`,
#'   `valid_cells`).
#' @param grid_meta Optional `grid_meta` list (from a `"biodiv_slice"` or
#'   `"esm_cube"`) when `x` is a numeric vector.
#' @param valid_cells,nrow,ncol Explicit grid geometry when `x` is a vector and
#'   `grid_meta = NULL`.
#' @param directions `8L` (Queen, default) or `4L` (Rook).
#' @param include_self Logical; include focal cell \eqn{i} in its own
#'   neighbourhood (`TRUE` = \eqn{G_i^*}, default; `FALSE` = \eqn{G_i}).
#' @param nsim Number of conditional random permutations per cell (default `999L`).
#' @param p_adjust Multiple-testing adjustment method passed to
#'   `stats::p.adjust()` (default `"BH"`).
#' @param alpha Significance threshold for Hotspot / Coldspot classification
#'   (default `0.05`).
#' @param seed Deterministic integer seed (default `1234L`).
#' @param n_threads Integer OpenMP threads across cells (default `1L`).
#'
#' @return An object of class `"biodiv_gstar"` containing `$cells`
#'   (`data.frame` with `valid_cell`, `value`, `z`, `p_sim`, `p_adj`, `n_nbrs`,
#'   `class_adj`, `class_raw`), `$summary`, optional `$raster` (2-layer
#'   `SpatRaster` of `z` and `class_adj` code when spatial metadata present),
#'   `$grid_meta`, and `$metadata`.
#' @references
#' Ord, J. K. & Getis, A. (1995). Local spatial autocorrelation statistics:
#' distributional issues and an application. *Geographical Analysis*, 27(4),
#' 286-306. <https://doi.org/10.1111/j.1538-4632.1995.tb00912.x>.
#'
#' Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate: a
#' practical and powerful approach to multiple testing. *Journal of the Royal
#' Statistical Society Series B: Statistical Methodology*, 57(1), 289-300.
#' <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>.
#'
#' Bivand, R. S. & Wong, D. W. S. (2018). Comparing implementations of global
#' and local indicators of spatial association. *TEST*, 27(3), 716-748.
#' <https://doi.org/10.1007/s11749-018-0599-x>. (Conceptual reference:
#' `spdep::localG()`.)
#'
#' Parry, J. & Locke, D. (2024). *sfdep: Spatial Dependence for Simple
#' Features*. R package version 0.2.5.
#' <https://doi.org/10.32614/CRAN.package.sfdep>. (Deterministic `localG()`
#' parity comparator.)
#' @export
biodiv_gstar <- function(
  x,
  grid_meta = NULL,
  valid_cells = NULL,
  nrow = NULL,
  ncol = NULL,
  directions = c(8L, 4L),
  include_self = TRUE,
  nsim = 999L,
  p_adjust = "BH",
  alpha = 0.05,
  seed = 1234L,
  n_threads = 1L
) {
  n_threads <- .fb_resolve_threads(n_threads)
  dir_use <- as.integer(directions[1L])
  if (!(dir_use %in% c(4L, 8L))) {
    stop("`directions` must be 4L or 8L.", call. = FALSE)
  }

  gm <- grid_meta
  if (inherits(x, "SpatRaster")) {
    if (terra::nlyr(x) != 1L) {
      stop("Pass a single-layer `SpatRaster` to `biodiv_gstar()`.", call. = FALSE)
    }
    v_all <- as.numeric(terra::values(x, mat = FALSE))
    vc <- which(is.finite(v_all))
    xv <- v_all[vc]
    nr <- terra::nrow(x)
    nc <- terra::ncol(x)
    gm <- list(
      nrow = nr,
      ncol = nc,
      ext = as.vector(terra::ext(x)),
      crs = terra::crs(x),
      valid_cells = vc
    )
  } else {
    xv <- as.numeric(x)
    if (!is.null(gm)) {
      nr <- gm$nrow
      nc <- gm$ncol
      vc <- gm$valid_cells
    } else {
      nr <- nrow
      nc <- ncol
      vc <- valid_cells
    }
    if (
      !is.numeric(nr) ||
        length(nr) != 1L ||
        !is.finite(nr) ||
        nr < 1 ||
        nr != floor(nr) ||
        !is.numeric(nc) ||
        length(nc) != 1L ||
        !is.finite(nc) ||
        nc < 1 ||
        nc != floor(nc)
    ) {
      stop("`nrow` and `ncol` must be single positive integers.", call. = FALSE)
    }
    if (length(xv) != length(vc)) {
      stop("Length of `x` must equal `length(valid_cells)`.", call. = FALSE)
    }
    # Validate the original map before discarding non-finite observations.
    grid <- list(nrow = nr, ncol = nc, valid_cells = vc)
    vc <- .fb_grid_ids(grid, length(xv), dense = TRUE)
    fin <- is.finite(xv)
    xv <- xv[fin]
    vc <- vc[fin]
    if (!is.null(gm)) gm$valid_cells <- vc
  }

  if (!length(vc)) stop("`x` must contain at least one finite cell.", call. = FALSE)
  if (as.double(nr) * nc > .Machine$integer.max) {
    stop("Grid exceeds the 32-bit cell limit for Gi*. Use a smaller grid.", call. = FALSE)
  }
  res <- gstar_csr_cpp(
    x = xv,
    valid_cells_1based = as.integer(vc),
    nrow = as.integer(nr),
    ncol = as.integer(nc),
    directions = dir_use,
    include_self = isTRUE(include_self),
    nsim = max(0L, as.integer(nsim)),
    seed = as.integer(seed),
    n_threads = n_threads
  )

  p_adj <- rep(NA_real_, length(res$p_sim))
  ok_p <- is.finite(res$p_sim)
  if (any(ok_p)) {
    p_adj[ok_p] <- stats::p.adjust(res$p_sim[ok_p], method = p_adjust)
  }

  # Classify Hotspot/Coldspot using the conditional permutation tail sign (perm_sign),
  # preventing High-Low / Low-High sign inversion when include_self = TRUE.
  psign <- if (!is.null(res$perm_sign)) as.integer(res$perm_sign) else as.integer(sign(res$z))
  cls_adj <- ifelse(
    is.finite(p_adj) & p_adj <= alpha & psign > 0L,
    "Hotspot",
    ifelse(is.finite(p_adj) & p_adj <= alpha & psign < 0L, "Coldspot", "Not significant")
  )
  cls_raw <- ifelse(
    is.finite(res$p_sim) & res$p_sim <= alpha & psign > 0L,
    "Hotspot",
    ifelse(is.finite(res$p_sim) & res$p_sim <= alpha & psign < 0L, "Coldspot", "Not significant")
  )

  cells_df <- data.frame(
    valid_cell = vc,
    value = xv,
    z = res$z,
    p_sim = res$p_sim,
    p_adj = p_adj,
    n_nbrs = res$n_nbrs,
    class_adj = cls_adj,
    class_raw = cls_raw,
    stringsAsFactors = FALSE
  )

  n_tot <- length(xv)
  n_raw_sig <- sum(cls_raw != "Not significant")
  n_adj_sig <- sum(cls_adj != "Not significant")
  summary_df <- data.frame(
    n_cells = n_tot,
    n_hot_raw = sum(cls_raw == "Hotspot"),
    n_cold_raw = sum(cls_raw == "Coldspot"),
    n_hot_adj = sum(cls_adj == "Hotspot"),
    n_cold_adj = sum(cls_adj == "Coldspot"),
    pct_hot_adj = if (n_tot > 0L) 100 * sum(cls_adj == "Hotspot") / n_tot else NA_real_,
    pct_cold_adj = if (n_tot > 0L) 100 * sum(cls_adj == "Coldspot") / n_tot else NA_real_,
    raw_sig_filtered_by_fdr_pct = if (n_raw_sig > 0L) {
      100 * (n_raw_sig - n_adj_sig) / n_raw_sig
    } else {
      0.0
    },
    stringsAsFactors = FALSE
  )

  r_out <- NULL
  if (!is.null(gm) && !is.null(gm$ext)) {
    code_v <- ifelse(cls_adj == "Hotspot", 1L, ifelse(cls_adj == "Coldspot", -1L, 0L))
    r_out <- biodiv_to_raster(data.frame(z = res$z, class_code = code_v), gm)
  }

  out_gs <- structure(
    list(
      cells = cells_df,
      summary = summary_df,
      raster = r_out,
      grid_meta = gm,
      metadata = list(
        directions = dir_use,
        include_self = isTRUE(include_self),
        nsim = as.integer(nsim),
        p_adjust = p_adjust,
        alpha = alpha,
        seed = as.integer(seed)
      )
    ),
    class = "biodiv_gstar"
  )
  .fb_attach_meta(
    out_gs,
    function_name = "biodiv_gstar",
    n_trees = 0L,
    n_threads = max(1L, as.integer(n_threads)),
    seed = as.integer(seed),
    extra = list(p_adjust = p_adjust, directions = dir_use, include_self = isTRUE(include_self))
  )
}

# Internal helper: verify spatial valid_cell & grid_meta alignment across biodiv_gstar objects
.fb_check_gstar_alignment <- function(g_ref, g_other, context = "biodiv_gstar comparison") {
  vc0 <- .fb_validate_valid_cells(g_ref$cells$valid_cell, 2^53, integer_only = FALSE)
  vc1 <- .fb_validate_valid_cells(g_other$cells$valid_cell, 2^53, integer_only = FALSE)
  if (!identical(vc0, vc1)) {
    stop(
      sprintf(
        "%s: `biodiv_gstar` inputs do not share identical `valid_cell` masks/ordering; align spatial masks before comparing.",
        context
      ),
      call. = FALSE
    )
  }
  gm0 <- g_ref$grid_meta
  gm1 <- g_other$grid_meta
  if (!is.null(gm0) && !is.null(gm1)) {
    if (
      !identical(as.integer(gm0$nrow), as.integer(gm1$nrow)) ||
        !identical(as.integer(gm0$ncol), as.integer(gm1$ncol))
    ) {
      stop(sprintf("%s: grid dimensions (`nrow`, `ncol`) do not match.", context), call. = FALSE)
    }
    if (!is.null(gm0$ext) && !is.null(gm1$ext)) {
      e0 <- as.numeric(gm0$ext)
      e1 <- as.numeric(gm1$ext)
      if (
        length(e0) == 4L &&
          length(e1) == 4L &&
          max(abs(e0 - e1)) > 1e-9 * max(1.0, abs(e0), abs(e1))
      ) {
        stop(sprintf("%s: spatial extents do not match.", context), call. = FALSE)
      }
    }
    c0 <- if (is.null(gm0$crs)) "" else trimws(as.character(gm0$crs)[1L])
    c1 <- if (is.null(gm1$crs)) "" else trimws(as.character(gm1$crs)[1L])
    crs_ok <- if (!nzchar(c0) && !nzchar(c1)) {
      TRUE
    } else if (!nzchar(c0) || !nzchar(c1)) {
      FALSE
    } else {
      isTRUE(tryCatch(terra::same.crs(c0, c1), error = function(e) identical(c0, c1)))
    }
    if (!crs_ok) {
      stop(sprintf("%s: coordinate reference systems (CRS) do not match.", context), call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Strict 7-Class All-Slice Spatio-Temporal \eqn{G_i^*} Hotspot Transitions
#'
#' Classifies every grid cell across \eqn{T \ge 2} ordered time slices (e.g.,
#' Baseline -> 2020s -> 2050s -> 2080s) into the exact 7-class all-slice
#' transition taxonomy separating all-slice Persistent Hotspots from Intermittent
#' Endpoint Hotspots, Transient Mid-Century Hotspots, Emerging/Lost Hotspots,
#' Coldspots, and strictly Never-Significant cells (preserving `NA` cells).
#'
#' @param gstar_list Ordered list of \eqn{T \ge 2} `"biodiv_gstar"` objects (or
#'   character vectors of `"Hotspot"`/`"Coldspot"`/`"Not significant"`/`NA`
#'   aligned to identical cells).
#' @param use_adjusted Logical; use FDR-adjusted `$class_adj` (default `TRUE`)
#'   or raw `$class_raw` (`FALSE`).
#' @param as_raster Logical; if `TRUE` and `grid_meta` is present, returns a
#'   categorical `SpatRaster` in `$raster`.
#'
#' @return A list with `$code` (integer `1..7` or `NA`), `$class` (7-level
#'   ordered `factor`), `$summary` (`data.frame`), and optional `$raster`.
#' @references
#' Ord, J. K. & Getis, A. (1995). Local spatial autocorrelation statistics:
#' distributional issues and an application. *Geographical Analysis*, 27(4),
#' 286-306. <https://doi.org/10.1111/j.1538-4632.1995.tb00912.x>.
#'
#' Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate: a
#' practical and powerful approach to multiple testing. *Journal of the Royal
#' Statistical Society Series B: Statistical Methodology*, 57(1), 289-300.
#' <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>.
#' @export
biodiv_gstar_transitions <- function(gstar_list, use_adjusted = TRUE, as_raster = FALSE) {
  if (!is.list(gstar_list) || length(gstar_list) < 2L) {
    stop("`gstar_list` must be a list of at least 2 ordered time slices.", call. = FALSE)
  }
  T_len <- length(gstar_list)
  col_nm <- if (isTRUE(use_adjusted)) "class_adj" else "class_raw"

  gm <- NULL
  g_ref <- NULL
  cls_mat <- lapply(gstar_list, function(g) {
    if (inherits(g, "biodiv_gstar")) {
      if (is.null(g_ref)) {
        g_ref <<- g
        gm <<- g$grid_meta
      } else {
        .fb_check_gstar_alignment(g_ref, g, context = "`biodiv_gstar_transitions()`")
      }
      as.character(g$cells[[col_nm]])
    } else {
      as.character(g)
    }
  })
  n <- length(cls_mat[[1L]])
  if (any(vapply(cls_mat, length, integer(1)) != n)) {
    stop("All time slices in `gstar_list` must have identical cell counts.", call. = FALSE)
  }
  M <- do.call(cbind, cls_mat) # n x T_len

  lvls <- c(
    "Persistent Hotspot",
    "Emerging Hotspot",
    "Lost Hotspot",
    "Intermittent Endpoint Hotspot",
    "Transient Mid-Century Hotspot",
    "Coldspot (Any Slice)",
    "Never Significant"
  )

  has_na <- rowSums(is.na(M)) > 0L
  is_hot <- (M == "Hotspot") & !is.na(M)
  is_cold <- (M == "Coldspot") & !is.na(M)
  n_hot <- rowSums(is_hot)
  any_cold <- rowSums(is_cold) > 0L
  hot_t1 <- is_hot[, 1L]
  hot_tT <- is_hot[, T_len]

  code <- rep(NA_integer_, n)
  ok <- !has_na
  # Exact 7-class precedence:
  code[ok & (n_hot == T_len)] <- 1L # Persistent Hotspot
  code[ok & is.na(code) & (!hot_t1) & hot_tT] <- 2L # Emerging Hotspot
  code[ok & is.na(code) & hot_t1 & (!hot_tT)] <- 3L # Lost Hotspot
  code[ok & is.na(code) & hot_t1 & hot_tT & (n_hot < T_len)] <- 4L # Intermittent Endpoint Hotspot
  code[ok & is.na(code) & (!hot_t1) & (!hot_tT) & (n_hot > 0)] <- 5L # Transient Mid-Century Hotspot
  code[ok & is.na(code) & (n_hot == 0L) & any_cold] <- 6L # Coldspot (Any Slice)
  code[ok & is.na(code)] <- 7L # Never Significant

  cls_f <- factor(ifelse(is.na(code), NA_character_, lvls[code]), levels = lvls)
  n_ok <- sum(ok)
  cnts <- tabulate(code[ok], nbins = 7L)
  sum_df <- data.frame(
    code = 1:7,
    class = lvls,
    n_cells = as.integer(cnts),
    pct = if (n_ok > 0L) 100 * as.numeric(cnts) / n_ok else rep(NA_real_, 7L),
    stringsAsFactors = FALSE
  )

  r_out <- NULL
  if (isTRUE(as_raster) && !is.null(gm) && !is.null(gm$ext)) {
    r_out <- biodiv_to_raster(code, gm, layer_names = "GiStar_Transition")
    terra::set.cats(r_out, layer = 1L, value = data.frame(id = 1:7, GiStar_Transition = lvls))
  }

  out_tr <- list(code = code, class = cls_f, summary = sum_df, raster = r_out)
  meta_tr <- .fb_make_meta(
    function_name = "biodiv_gstar_transitions",
    n_trees = 0L,
    n_threads = NA_integer_,
    extra = list(use_adjusted = isTRUE(use_adjusted))
  )
  meta_tr$timestamp_utc <- NA_character_
  attr(out_tr, "esmverse_meta") <- meta_tr
  out_tr
}

#' Joint Two-Metric Hotspot Consensus (e.g., CWE-PE Consensus)
#'
#' @param a,b Two aligned `"biodiv_gstar"` objects (or logical vectors flagging
#'   hotspots in metric A and metric B).
#' @param label_a,label_b Display labels for metrics A and B.
#'
#' @return A list with `$class` (4-level `factor`), `$summary`, and `$jaccard`.
#' @references
#' Ord, J. K. & Getis, A. (1995). Local spatial autocorrelation statistics:
#' distributional issues and an application. *Geographical Analysis*, 27(4),
#' 286-306. <https://doi.org/10.1111/j.1538-4632.1995.tb00912.x>.
#'
#' Jaccard, P. (1912). The distribution of the flora in the alpine zone.
#' *New Phytologist*, 11(2), 37-50.
#' <https://doi.org/10.1111/j.1469-8137.1912.tb05611.x>.
#' @export
biodiv_gstar_consensus <- function(a, b, label_a = "Metric A", label_b = "Metric B") {
  if (inherits(a, "biodiv_gstar") && inherits(b, "biodiv_gstar")) {
    .fb_check_gstar_alignment(a, b, context = "`biodiv_gstar_consensus()`")
  }
  ha <- if (inherits(a, "biodiv_gstar")) a$cells$class_adj == "Hotspot" else as.logical(a)
  hb <- if (inherits(b, "biodiv_gstar")) b$cells$class_adj == "Hotspot" else as.logical(b)
  if (length(ha) != length(hb)) {
    stop("`a` and `b` must have identical lengths.", call. = FALSE)
  }
  ha[is.na(ha)] <- FALSE
  hb[is.na(hb)] <- FALSE

  lvls <- c("Joint Consensus", paste0(label_a, " Only"), paste0(label_b, " Only"), "Neither")
  cls <- ifelse(ha & hb, lvls[1L], ifelse(ha & !hb, lvls[2L], ifelse(!ha & hb, lvls[3L], lvls[4L])))
  f <- factor(cls, levels = lvls)
  n_union <- sum(ha | hb)
  jacc <- if (n_union > 0L) sum(ha & hb) / n_union else NA_real_
  tab <- table(f)
  sum_df <- data.frame(
    class = names(tab),
    n_cells = as.integer(tab),
    pct = 100 * as.numeric(tab) / length(ha),
    stringsAsFactors = FALSE
  )
  out_co <- list(class = f, summary = sum_df, jaccard = jacc)
  meta_co <- .fb_make_meta(
    function_name = "biodiv_gstar_consensus",
    n_trees = 0L,
    n_threads = NA_integer_
  )
  meta_co$timestamp_utc <- NA_character_
  attr(out_co, "esmverse_meta") <- meta_co
  out_co
}

#' Planar Geometric Polygon-Intersection Protected-Area Coverage
#'
#' Computes exact sub-cell planar geometric polygon-intersection overlap
#' (`area(cell intersect union(domain))` vs.
#' `area(cell intersect union(domain) intersect union(PA))`) in the supplied
#' projected coordinate plane across a single- or multi-layer focal
#' classification or hotspot raster, preventing boundary-touching grid area
#' inflation. Uses a pure-C++17 OpenMP row-striped scanline / \eqn{y}-slab
#' polygon boolean engine operating directly on raw `sf` polygon rings with
#' zero serial `sf::st_union()` or `sf::st_intersection()` bottlenecks and
#' bit-exact `1T == kT` determinism.
#'
#' @details
#' **Projected planar area vs. physical land area:** Overlap fractions are
#' computed in the supplied projected coordinate plane and multiplied by planar
#' cell area (`dx * dy` in metres squared converted to km^2). Geographic
#' longitude/latitude inputs are rejected. Conformal or transverse Mercator
#' grids (such as `EPSG:2100`) report projected planar areas; supply a suitable
#' equal-area projected CRS with validated linear units (such as `EPSG:3035` or
#' a local `LAEA` grid) whenever strict physical land-area parity is required.
#'
#' @param surface_raster Single-layer or multi-layer projected equal-area
#'   `terra::SpatRaster` (categorical codes or binary `0`/`1` hotspot surfaces).
#'   When multi-layer (`nlyr > 1`), exact domain and PA cell areas are computed
#'   once and shared across all layers.
#' @param domain_poly Study-domain boundary polygon (`sf`, `sfc`, or
#'   `SpatVector`).
#' @param pa_polys Named list of protected-area polygons (`sf` / `sfc` /
#'   `SpatVector`), or a single `sf` / `sfc` / `SpatVector` polygon (named
#'   `"PA"`).
#' @param class_values Optional vector of raster values/codes to summarize
#'   (defaults to all finite non-NA unique values in each layer of
#'   `surface_raster`).
#' @param n_threads Integer OpenMP threads across raster row stripes
#'   (default `1L`).
#' @param make_valid Logical; if `TRUE` (default), validates input polygons via
#'   `sf::st_is_valid()` and repairs any invalid or self-intersecting rings with
#'   `sf::st_make_valid()` prior to exact C++ clipping (valid polygons incur no
#'   repair overhead). When `FALSE`, non-simple self-intersecting rings are
#'   rejected with an error in C++ instead of silently cancelling signed area.
#'
#' @return A `data.frame` of exact `domain_km2`, `pa_overlap_km2`, and
#'   `pa_coverage_pct` per `pa_name x class` (single-layer input) or per
#'   `layer x pa_name x class` (multi-layer input).
#' @references
#' Pebesma, E. (2018). Simple Features for R: Standardized support for spatial
#' vector data. *The R Journal*, 10(1), 439-446.
#' <https://doi.org/10.32614/RJ-2018-009>. (R package `sf`.)
#'
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#' @export
biodiv_pa_coverage <- function(
  surface_raster,
  domain_poly,
  pa_polys,
  class_values = NULL,
  n_threads = 1L,
  make_valid = TRUE
) {
  n_threads <- .fb_resolve_threads(n_threads)
  if (!inherits(surface_raster, "SpatRaster") || terra::nlyr(surface_raster) < 1L) {
    stop("`surface_raster` must be a `terra::SpatRaster` with at least one layer.", call. = FALSE)
  }
  if (isTRUE(terra::is.lonlat(surface_raster))) {
    stop(
      "`surface_raster` must be in a projected equal-area CRS for exact metric polygon areas.",
      call. = FALSE
    )
  }

  r_crs <- terra::crs(surface_raster)
  r_crs_sf <- sf::st_crs(r_crs)
  r_wkt <- r_crs_sf$wkt

  prep_sfc <- function(g) {
    if (inherits(g, "SpatVector")) {
      g <- sf::st_as_sf(g)
    }
    if (!inherits(g, c("sf", "sfc"))) {
      stop("Polygon inputs must be `sf`, `sfc`, or `terra::SpatVector` objects.", call. = FALSE)
    }
    geom <- sf::st_geometry(g)
    if (length(geom) == 0L) {
      return(geom)
    }
    g_crs <- sf::st_crs(geom)
    same_crs <- isTRUE(!is.na(g_crs$wkt) && !is.na(r_wkt) && identical(g_crs$wkt, r_wkt)) ||
      isTRUE(g_crs == r_crs_sf)
    if (!same_crs) {
      geom <- sf::st_transform(geom, r_crs_sf)
    }
    if (isTRUE(make_valid)) {
      vld <- suppressWarnings(sf::st_is_valid(geom))
      if (any(is.na(vld) | !vld)) {
        geom <- sf::st_make_valid(geom)
      }
    }
    geom
  }

  if (inherits(pa_polys, c("sf", "sfc", "SpatVector"))) {
    pa_list <- list(PA = pa_polys)
  } else if (is.list(pa_polys) && length(pa_polys) > 0L) {
    pa_list <- pa_polys
    if (is.null(names(pa_list))) names(pa_list) <- paste0("PA_", seq_along(pa_list))
  } else {
    stop("`pa_polys` must be an `sf`/`sfc`/`SpatVector` or named list of polygons.", call. = FALSE)
  }

  gm_pa <- .fb_grid_metrics(surface_raster, compute_area = FALSE, context = "`surface_raster`")
  cell_km2 <- (gm_pa$dx_row_m[1L] * gm_pa$dy_m) / 1e6
  nr_g <- terra::nrow(surface_raster)
  nc_g <- terra::ncol(surface_raster)
  ex_g <- as.vector(terra::ext(surface_raster))
  rs_g <- terra::res(surface_raster)
  nth <- max(1L, as.integer(n_threads))

  dom_sfc <- prep_sfc(domain_poly)
  pa_sfcs <- lapply(pa_list, prep_sfc)

  cov_res <- exact_pa_coverage_cpp(
    dom_sfc = dom_sfc,
    pa_sfc_list = pa_sfcs,
    nrow = as.integer(nr_g),
    ncol = as.integer(nc_g),
    xmin = as.numeric(ex_g[1L]),
    ymax = as.numeric(ex_g[4L]),
    dx = as.numeric(rs_g[1L]),
    dy = as.numeric(rs_g[2L]),
    n_threads = nth
  )
  dom_frac <- cov_res$dom_frac
  pa_frac_list <- cov_res$pa_frac_list
  dom_pos <- dom_frac > 0

  n_lyrs <- terra::nlyr(surface_raster)
  lyr_nms <- names(surface_raster)
  if (is.null(lyr_nms) || length(lyr_nms) != n_lyrs || any(!nzchar(lyr_nms))) {
    lyr_nms <- paste0("lyr.", seq_len(n_lyrs))
  }
  vals_mat <- terra::values(surface_raster, mat = TRUE)
  pa_names <- names(pa_list)

  rows <- list()
  for (li in seq_len(n_lyrs)) {
    vals <- vals_mat[, li]
    cvs <- if (is.null(class_values)) sort(unique(vals[is.finite(vals)])) else class_values
    if (length(cvs) == 0L) {
      next
    }
    for (pi in seq_along(pa_names)) {
      pnm <- pa_names[pi]
      pa_frac <- pa_frac_list[[pi]]
      for (cv in cvs) {
        idx <- which(vals == cv)
        dom_a <- sum(dom_frac[idx]) * cell_km2
        pa_a <- sum(pa_frac[idx]) * cell_km2
        row_df <- data.frame(
          pa_name = pnm,
          class = cv,
          n_cells = as.integer(sum(dom_pos[idx])),
          domain_km2 = dom_a,
          pa_overlap_km2 = pa_a,
          pa_coverage_pct = if (dom_a > 0) 100 * pa_a / dom_a else NA_real_,
          stringsAsFactors = FALSE
        )
        if (n_lyrs > 1L) {
          row_df <- cbind(data.frame(layer = lyr_nms[li], stringsAsFactors = FALSE), row_df)
        }
        rows[[length(rows) + 1L]] <- row_df
      }
    }
  }

  attach_pa_meta <- function(df_out) {
    meta_pa <- .fb_make_meta(
      function_name = "biodiv_pa_coverage",
      n_trees = 0L,
      n_threads = NA_integer_
    )
    meta_pa$timestamp_utc <- NA_character_
    attr(df_out, "esmverse_meta") <- meta_pa
    df_out
  }
  if (length(rows) == 0L) {
    empty_df <- data.frame(
      pa_name = character(0),
      class = numeric(0),
      n_cells = integer(0),
      domain_km2 = numeric(0),
      pa_overlap_km2 = numeric(0),
      pa_coverage_pct = numeric(0),
      stringsAsFactors = FALSE
    )
    if (n_lyrs > 1L) {
      empty_df <- cbind(data.frame(layer = character(0), stringsAsFactors = FALSE), empty_df)
    }
    return(attach_pa_meta(empty_df))
  }
  attach_pa_meta(do.call(rbind, rows))
}

#' @export
print.biodiv_gstar <- function(x, ...) {
  s <- x$summary
  cat(sprintf(
    "<biodiv_gstar> %d cells | %d-nbr CSR | %d perms | %s alpha=%g\n",
    s$n_cells,
    x$metadata$directions,
    x$metadata$nsim,
    x$metadata$p_adjust,
    x$metadata$alpha
  ))
  cat(sprintf(
    "  Adjusted: %d Hotspots (%.1f%%), %d Coldspots (%.1f%%) | Raw sig filtered by FDR: %.1f%%\n",
    s$n_hot_adj,
    s$pct_hot_adj,
    s$n_cold_adj,
    s$pct_cold_adj,
    s$raw_sig_filtered_by_fdr_pct
  ))
  invisible(x)
}
