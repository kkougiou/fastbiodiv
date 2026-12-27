#' C++17 OpenMP Suitability Contact Zones and Least-Cost Corridors
#'
#' Computes symmetric habitat-suitability contact/divergence indices and
#' barrier-respecting least-cost dispersal corridors between two taxa directly
#' on `terra::SpatRaster` grids without `raster`/`sp`/`gdistance` dependencies.
#' This function evaluates geographic suitability overlap and least-cost
#' resistance corridors only; it does not infer ancestral areas of origin,
#' divergence times, or historical cladogenesis. Combines:
#' 1. Symmetric continuous habitat-suitability contact (\eqn{\sqrt{S_A S_B}})
#'    and allopatric divergence (\eqn{|S_A - S_B|}),
#' 2. Optional separable \eqn{O(H \times W)} C++17 OpenMP 2D Gaussian occurrence
#'    KDE weighting when occurrence coordinates (`occ_a`, `occ_b`) are provided,
#' 3. Exact 8-neighbour binary-heap C++17 Dijkstra least-cost corridors across
#'    an explicit landscape resistance surface (or inverse joint suitability
#'    resistance `1 / max(0.01, sqrt(S_A S_B))`), respecting impassable
#'    barriers (`NA` or `<= 0`).
#'
#' @param suit_a,suit_b Aligned single-layer `terra::SpatRaster` habitat
#'   suitability surfaces (`[0, 1]`) for sister Taxon A and Taxon B.
#' @param occ_a,occ_b Optional 2-column occurrence coordinate `data.frame` /
#'   matrix (`x`, `y`) or `sf` points for Taxon A and Taxon B. Used for
#'   separable Gaussian KDE weighting and exact source/target corridor endpoints
#'   (when `NULL`, core habitat cells above `core_quantile` are used).
#' @param resistance Optional aligned positive `terra::SpatRaster` of movement
#'   resistance (`NA` or `<= 0` = impassable barrier). When `NULL`, constructed
#'   from suitability according to `resistance_mode`.
#' @param resistance_mode How to build default resistance when `resistance = NULL`:
#'   `"union"` (default; `1 / pmax(0.01, pmax(suit_a, suit_b))`, favoring cells
#'   suitable for either sister taxon along the dispersal corridor) or `"joint"`
#'   (`1 / pmax(0.01, sqrt(suit_a * suit_b))`).
#' @param kde_bw_m Optional Gaussian KDE bandwidth in metres when `occ_a`/`occ_b`
#'   are provided (defaults to 12% of the study area diagonal, minimum `2 * dy_m`).
#' @param core_quantile Quantile threshold in `(0, 1)` selecting core habitat
#'   endpoints when `occ_a`/`occ_b` are `NULL` (default `0.90`).
#' @param corridor_quantile Lower quantile of cumulative least-cost corridor
#'   slack defining the focal dispersal corridor mask (default `0.15`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_phylogeography"` containing
#'   `$contact_raster` (multi-layer `SpatRaster`: `contact_index`,
#'   `divergence_index`, `corridor_suit`, `corridor_mask`, `lcp_mask`, `cost_a`, `cost_b`),
#'   `$lcp_cells`, `$lcp_xy`, `$lcp_cost`, `$summary` (`data.frame` with
#'   `schoener_D`, `peak_contact`, `mean_contact`, `lcp_cost`, `lcp_cells`,
#'   `corridor_area_km2`), and `$metadata`.
#' @references
#' Mondanaro, A., Castiglione, S., Di Febbraro, M., Timmermann, A., Girardi, G.,
#' Melchionna, M., Serio, C., Belfiore, A. M. & Raia, P. (2025).
#' RRphylogeography: A new method to find the area of origin of species and the
#' history of past contacts between species. *Methods in Ecology and Evolution*,
#' 16(3), 546-557. <https://doi.org/10.1111/2041-210X.14478>. (R package
#' `RRgeo`.)
#'
#' Schoener, T. W. (1968). The Anolis lizards of Bimini: resource partitioning
#' in a complex fauna. *Ecology*, 49(4), 704-726.
#' <https://doi.org/10.2307/1935534>.
#'
#' Dijkstra, E. W. (1959). A note on two problems in connexion with graphs.
#' *Numerische Mathematik*, 1(1), 269-271.
#' <https://doi.org/10.1007/BF01386390>.
#' @keywords internal
biodiv_phylogeography <- function(suit_a,
                                  suit_b,
                                  occ_a = NULL,
                                  occ_b = NULL,
                                  resistance = NULL,
                                  resistance_mode = c("union", "joint"),
                                  kde_bw_m = NULL,
                                  core_quantile = 0.90,
                                  corridor_quantile = 0.15,
                                  n_threads = 1L) {
  resistance_mode <- match.arg(resistance_mode)
  if (!inherits(suit_a, "SpatRaster") || !inherits(suit_b, "SpatRaster")) {
    stop("`suit_a` and `suit_b` must both be `terra::SpatRaster` objects.", call. = FALSE)
  }
  rA <- suit_a[[1L]]; rB <- suit_b[[1L]]
  if (!terra::compareGeom(rA, rB, lyrs = FALSE, stopOnError = FALSE)) {
    stop("`suit_a` and `suit_b` must share identical raster geometry.", call. = FALSE)
  }
  nt <- .fb_resolve_threads(n_threads)
  gs <- .fb_grid_metrics(rA, compute_area = TRUE, context = "`suit_a`")
  H <- gs$H; W <- gs$W; N <- H * W

  va <- as.numeric(terra::values(rA, mat = FALSE))
  vb <- as.numeric(terra::values(rB, mat = FALSE))
  valid <- is.finite(va) & is.finite(vb)
  if (!any(valid)) stop("No overlapping finite cells between `suit_a` and `suit_b`.", call. = FALSE)
  va_c <- ifelse(valid, pmin(1.0, pmax(0.0, va)), NA_real_)
  vb_c <- ifelse(valid, pmin(1.0, pmax(0.0, vb)), NA_real_)

  # Optional C++17 OpenMP separable Gaussian KDE weighting for occurrences
  ex <- as.vector(terra::ext(rA))
  diag_m <- sqrt((mean(gs$dx_row_m) * W)^2 + (gs$dy_m * H)^2)
  bw_use <- if (is.null(kde_bw_m)) max(gs$dy_m * 2.0, 0.12 * diag_m) else max(1e-3, as.numeric(kde_bw_m))

  r_crs <- terra::crs(rA)
  has_r_crs <- is.character(r_crs) && length(r_crs) == 1L && nzchar(r_crs)

  extract_xy <- function(obj, arg_name) {
    if (is.null(obj)) return(NULL)
    if (inherits(obj, "sf") || inherits(obj, "sfc")) {
      o_crs <- sf::st_crs(obj)
      if (has_r_crs) {
        if (is.na(o_crs)) {
          stop(sprintf("`%s` is an `sf`/`sfc` object with missing CRS; set CRS to align with `suit_a`.", arg_name),
               call. = FALSE)
        }
        obj <- sf::st_transform(obj, r_crs)
      }
      return(sf::st_coordinates(obj)[, 1:2, drop = FALSE])
    }
    if (inherits(obj, "SpatVector")) {
      o_crs <- terra::crs(obj)
      if (has_r_crs) {
        if (!nzchar(o_crs)) {
          stop(sprintf("`%s` is a `SpatVector` with missing CRS; set CRS to align with `suit_a`.", arg_name),
               call. = FALSE)
        }
        obj <- terra::project(obj, r_crs)
      }
      return(terra::crds(obj)[, 1:2, drop = FALSE])
    }
    as.matrix(obj[, 1:2, drop = FALSE])
  }
  xy_a <- extract_xy(occ_a, "occ_a")
  xy_b <- extract_xy(occ_b, "occ_b")

  kde_a <- NULL; kde_b <- NULL
  if (!is.null(xy_a) && nrow(xy_a) > 0L) {
    kde_a <- phylogeography_kde_grid_cpp(
      ox = as.numeric(xy_a[, 1L]), oy = as.numeric(xy_a[, 2L]),
      H = H, W = W, xmin = ex["xmin"], xmax = ex["xmax"], ymin = ex["ymin"], ymax = ex["ymax"],
      dx_row_m = gs$dx_row_m, dy_m = gs$dy_m, bw_m = bw_use, valid_mask = valid, n_threads = nt
    )
  }
  if (!is.null(xy_b) && nrow(xy_b) > 0L) {
    kde_b <- phylogeography_kde_grid_cpp(
      ox = as.numeric(xy_b[, 1L]), oy = as.numeric(xy_b[, 2L]),
      H = H, W = W, xmin = ex["xmin"], xmax = ex["xmax"], ymin = ex["ymin"], ymax = ex["ymax"],
      dx_row_m = gs$dx_row_m, dy_m = gs$dy_m, bw_m = bw_use, valid_mask = valid, n_threads = nt
    )
  }

  # Symmetric ancestral contact index & allopatric divergence surface
  suit_joint <- sqrt(va_c * vb_c)
  contact_v <- if (!is.null(kde_a) && !is.null(kde_b)) {
    # Blend suitability overlap with geographic KDE overlap (symmetric under A <-> B!)
    sqrt(suit_joint * sqrt(pmax(0.0, kde_a) * pmax(0.0, kde_b)))
  } else {
    suit_joint
  }
  div_v <- abs(va_c - vb_c)

  # Geographic Schoener's D between normalized suitability surfaces
  sa_sum <- sum(va_c[valid]); sb_sum <- sum(vb_c[valid])
  schoener_d <- if (sa_sum > 0 && sb_sum > 0) {
    max(0.0, 1.0 - 0.5 * sum(abs(va_c[valid] / sa_sum - vb_c[valid] / sb_sum)))
  } else NA_real_

  # Build resistance grid (respecting user barriers strictly)
  if (!is.null(resistance)) {
    if (!inherits(resistance, "SpatRaster") || !terra::compareGeom(rA, resistance[[1L]], lyrs = FALSE, stopOnError = FALSE)) {
      stop("`resistance` must be a `SpatRaster` aligned to `suit_a`.", call. = FALSE)
    }
    res_v <- as.numeric(terra::values(resistance[[1L]], mat = FALSE))
    res_v[!valid] <- NA_real_
  } else if (resistance_mode == "union") {
    res_v <- ifelse(valid, 1.0 / pmax(0.01, pmax(va_c, vb_c)), NA_real_)
  } else {
    res_v <- ifelse(valid, 1.0 / pmax(0.01, suit_joint), NA_real_)
  }

  # Resolve source (Taxon A) and target (Taxon B) endpoints on passable cells
  passable <- valid & is.finite(res_v) & (res_v > 0.0)
  pick_core <- function(xy_obj, s_vec, arg_name) {
    if (!is.null(xy_obj)) {
      if (nrow(xy_obj) == 0L) {
        stop(sprintf("`%s` was supplied with zero rows.", arg_name), call. = FALSE)
      }
      cs <- terra::cellFromXY(rA, xy_obj)
      cs <- sort(unique(as.integer(cs[is.finite(cs) & cs >= 1L & cs <= N & passable[ifelse(is.na(cs), 1L, cs)]])))
      if (length(cs) == 0L) {
        stop(sprintf("None of the supplied `%s` coordinates fall on passable raster cells (check CRS/extent/barriers).", arg_name),
             call. = FALSE)
      }
      return(cs)
    }
    ok_i <- which(passable)
    if (length(ok_i) == 0L) return(integer(0))
    thr <- stats::quantile(s_vec[ok_i], probs = min(0.999, max(0.01, as.numeric(core_quantile))), names = FALSE)
    cs <- ok_i[s_vec[ok_i] >= thr]
    if (length(cs) == 0L) cs <- ok_i[which.max(s_vec[ok_i])]
    as.integer(cs)
  }
  src_cells <- pick_core(xy_a, va_c, "occ_a")
  dst_cells <- pick_core(xy_b, vb_c, "occ_b")
  if (length(src_cells) == 0L || length(dst_cells) == 0L) {
    stop("No passable source/target cells found for corridor calculation.", call. = FALSE)
  }

  dc <- dijkstra_corridor_cpp(
    res_grid         = res_v,
    H                = H,
    W                = W,
    dx_row_m         = gs$dx_row_m,
    dy_m             = gs$dy_m,
    src_cells_1based = src_cells,
    dst_cells_1based = dst_cells
  )

  # Normalize corridor into [0, 1] corridor suitability (1 = along LCP, decaying with cost slack)
  corr_raw <- dc$corridor
  fin_c <- is.finite(corr_raw) & passable
  corr_suit <- rep(NA_real_, N)
  corr_mask <- rep(NA_real_, N)
  if (any(fin_c)) {
    c_min <- min(corr_raw[fin_c])
    c_q   <- stats::quantile(corr_raw[fin_c], probs = min(0.99, max(0.01, as.numeric(corridor_quantile))), names = FALSE)
    c_rng <- max(1e-9, max(corr_raw[fin_c]) - c_min)
    corr_suit[fin_c] <- pmax(0.0, 1.0 - (corr_raw[fin_c] - c_min) / c_rng)
    corr_mask[fin_c] <- as.numeric(corr_raw[fin_c] <= c_q + 1e-12 * pmax(abs(c_q), abs(corr_raw[fin_c])))
  }

  lcp_v <- ifelse(valid, 0.0, NA_real_)
  if (length(dc$lcp_cells) > 0L) lcp_v[dc$lcp_cells] <- 1.0
  lcp_xy <- if (length(dc$lcp_cells) > 0L) terra::xyFromCell(rA, dc$lcp_cells) else matrix(numeric(0), 0L, 2L)

  mk_lyr <- function(v, nm) { r <- terra::rast(rA); terra::values(r) <- v; names(r) <- nm; r }
  r_out <- c(
    mk_lyr(contact_v,   "contact_index"),
    mk_lyr(div_v,       "divergence_index"),
    mk_lyr(corr_suit,   "corridor_suit"),
    mk_lyr(corr_mask,   "corridor_mask"),
    mk_lyr(lcp_v,       "lcp_mask"),
    mk_lyr(dc$cost_src, "cost_a"),
    mk_lyr(dc$cost_dst, "cost_b")
  )

  cell_km2 <- gs$area_km2
  corr_area_km2 <- sum(cell_km2[which(corr_mask == 1.0)], na.rm = TRUE)

  sum_df <- data.frame(
    schoener_D        = schoener_d,
    peak_contact      = max(contact_v[valid], na.rm = TRUE),
    mean_contact      = mean(contact_v[valid], na.rm = TRUE),
    lcp_cost          = as.numeric(dc$lcp_cost),
    lcp_cells         = as.integer(length(dc$lcp_cells)),
    corridor_area_km2 = corr_area_km2,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      contact_raster = r_out,
      lcp_cells      = as.integer(dc$lcp_cells),
      lcp_xy         = lcp_xy,
      lcp_cost       = as.numeric(dc$lcp_cost),
      summary        = sum_df,
      metadata       = list(
        resistance_mode = resistance_mode,
        used_kde        = !is.null(kde_a) && !is.null(kde_b),
        kde_bw_m        = bw_use,
        n_src_cells     = length(src_cells),
        n_dst_cells     = length(dst_cells)
      )
    ),
    class = "biodiv_phylogeography"
  )
}

#' @export
print.biodiv_phylogeography <- function(x, ...) {
  s <- x$summary
  cat(sprintf("<biodiv_phylogeography> Schoener D=%.3f | peak_contact=%.3f | LCP cost=%.1f (%d cells) | corridor=%.1f km2\n",
              s$schoener_D, s$peak_contact, s$lcp_cost, s$lcp_cells, s$corridor_area_km2))
  invisible(x)
}
