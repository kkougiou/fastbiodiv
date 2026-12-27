#' Single-Pass Union-Find Class-Level Landscape Fragmentation
#'
#' Computes class-level fragmentation metrics (`NP`, `Total_Area_ha`,
#' `PLAND_pct`, `Mean_Patch_Area_ha`, `Largest_Patch_Index_pct`, `MESH_ha`,
#' `asinh_MESH`, `Total_Edge_m`, `Edge_Density_m_ha`, `COHESION`, `AI_pct`)
#' across one or more species using a single-pass C++17 3-state (`NA`/absence/
#' presence) Union-Find connected-component engine. The 8 core FRAGSTATS class
#' metrics (`NP`, `PLAND_pct`, `Largest_Patch_Index_pct`, `MESH_ha`,
#' `Total_Edge_m`, `Edge_Density_m_ha`, `COHESION`, `AI_pct`) are parity-tested
#' against `landscapemetrics` on **square** projected equal-area grids
#' (`dx == dy`) with compatible boundary conventions (`count_boundary = FALSE`),
#' alongside `Total_Area_ha`, `Mean_Patch_Area_ha`, and the derived
#' inverse-hyperbolic-sine transform `asinh_MESH = asinh(MESH_ha)`. On
#' rectangular cells (`dx != dy`), `COHESION` counts exposed cell sides instead
#' of weighting horizontal and vertical edges by directional lengths as in
#' `landscapemetrics`. Guards against unprojected lon/lat rasters.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, or projected
#'   `terra::SpatRaster` stack (forwarded to [biodiv_as_cube()]).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param species Optional character vector of species names or 1-based integer
#'   indices to evaluate (default `NULL` = all species).
#' @param directions Patch connectivity: `8L` (Queen, default, matching
#'   `landscapemetrics`) or `4L` (Rook). Note `AI_pct` always uses 4-neighbour
#'   like-adjacencies per FRAGSTATS / `landscapemetrics`.
#' @param count_boundary Logical; whether outer grid / `NA` borders count toward
#'   `Total_Edge_m` and `Edge_Density_m_ha` (default `FALSE`, matching
#'   `landscapemetrics::lsm_c_te()` and `lsm_c_ed()`). Patch perimeter in
#'   `COHESION` always includes boundary/`NA` edges per `lsm_p_perim()`.
#' @param allow_lonlat Logical; default `FALSE` stops with an informative error
#'   if the grid CRS is geographic (lon/lat) so metric areas/edges are never
#'   computed in degrees. Setting `allow_lonlat = TRUE` emits a warning and
#'   computes planar counts using raw angular cell sizes (`dx`, `dy` in degrees),
#'   meaning area/edge columns (`Total_Area_ha`, `Mean_Patch_Area_ha`, `MESH_ha`,
#'   `Total_Edge_m`, `Edge_Density_m_ha`) are not in true metric units.
#' @param n_threads Integer OpenMP threads across species (default `1L`).
#'
#' @return A `data.frame` with one row per species and 11 landscape metric
#'   columns (8 core FRAGSTATS class metrics plus `Total_Area_ha`,
#'   `Mean_Patch_Area_ha`, and derived `asinh_MESH`).
#' @references
#' McGarigal, K., Cushman, S. A. & Ene, E. (2012). *FRAGSTATS v4: Spatial
#' Pattern Analysis Program for Categorical and Continuous Maps*. University of
#' Massachusetts, Amherst.
#'
#' Hesselbarth, M. H. K., Sciaini, M., With, K. A., Wiegand, K. & Nowosad, J.
#' (2019). landscapemetrics: An open-source R tool to calculate landscape
#' metrics. *Ecography*, 42(10), 1648-1657.
#' <https://doi.org/10.1111/ecog.04617>. (Parity reference:
#' `landscapemetrics`.)
#'
#' Jaeger, J. A. G. (2000). Landscape division, splitting index, and effective
#' mesh size: new measures of landscape fragmentation. *Landscape Ecology*,
#' 15(2), 115-130. <https://doi.org/10.1023/A:1008129329289>.
#' @export
biodiv_fragmentation <- function(x,
                                 regime = NULL,
                                 scenario = NULL,
                                 species = NULL,
                                 directions = c(8L, 4L),
                                 count_boundary = FALSE,
                                 allow_lonlat = FALSE,
                                 n_threads = 1L) {
  n_threads <- .fb_resolve_threads(n_threads)
  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)
  gm <- sl$grid_meta
  if (is.null(gm) || is.null(gm$nrow) || is.null(gm$ncol) || is.null(gm$ext) || is.null(gm$valid_cells)) {
    stop("`biodiv_fragmentation()` requires spatial `grid_meta` (`nrow`, `ncol`, `ext`, `valid_cells`).",
         call. = FALSE)
  }

  cell_ids <- .fb_grid_ids(gm, sl$n_valid_cells, dense = TRUE)
  tmpl <- .fb_template_from_meta(gm)
  is_ll <- isTRUE(terra::is.lonlat(tmpl))
  if (!isTRUE(allow_lonlat) && is_ll) {
    stop("Grid CRS is geographic (lon/lat). Reproject to an equal-area projected CRS (e.g., EPSG:3035 or LAEA) before computing metric fragmentation.",
         call. = FALSE)
  }

  if (is_ll) {
    warning("`allow_lonlat = TRUE` on a geographic (lon/lat) CRS: planar area/edge columns are evaluated in raw degree units rather than true metres/hectares. Reproject to an equal-area projected CRS for metric fragmentation.",
            call. = FALSE)
    res_xy <- terra::res(tmpl)
    dx_m <- as.numeric(res_xy[1L])
    dy_m <- as.numeric(res_xy[2L])
  } else {
    ginfo <- .fb_grid_metrics(tmpl, compute_area = FALSE, context = "`biodiv_fragmentation()` grid")
    dx_m <- ginfo$dx_row_m[1L]
    dy_m <- ginfo$dy_m
  }
  if (!is.finite(dx_m) || dx_m <= 0 || !is.finite(dy_m) || dy_m <= 0) {
    stop("Invalid grid cell resolution (`dx_m`, `dy_m`).", call. = FALSE)
  }

  dir_use <- as.integer(directions[1L])
  if (!(dir_use %in% c(4L, 8L))) stop("`directions` must be 4L or 8L.", call. = FALSE)

  sp_idx <- .fb_validate_species_indices(species, sl$species, arg_name = "species")

  df <- fragmentation_uf_cpp(
    bits_raw           = sl$bits_raw,
    n_cells_d          = as.numeric(sl$n_valid_cells),
    n_sp               = sl$n_species,
    sp_idx_1based      = sp_idx,
    valid_cells_1based = cell_ids,
    nrow               = as.integer(gm$nrow),
    ncol               = as.integer(gm$ncol),
    dx_m               = dx_m,
    dy_m               = dy_m,
    directions         = dir_use,
    count_boundary     = isTRUE(count_boundary),
    n_threads          = max(1L, as.integer(n_threads))
  )

  out_df <- cbind(data.frame(species = sl$species[sp_idx], stringsAsFactors = FALSE), df)
  meta_f <- .fb_make_meta(
    function_name = "biodiv_fragmentation",
    n_trees = 0L,
    n_threads = NA_integer_,
    extra = list(directions = dir_use, count_boundary = isTRUE(count_boundary))
  )
  meta_f$timestamp_utc <- NA_character_
  attr(out_df, "esmverse_meta") <- meta_f
  out_df
}
