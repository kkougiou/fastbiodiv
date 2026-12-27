##============================================================================##
## Trait and neighbourhood validation ----------------------------------------
##============================================================================##

.fb_epm_prepare_traits <- function(traits, species) {
  if (is.vector(traits) && !is.list(traits)) {
    if (
      !is.numeric(traits) ||
        is.null(names(traits)) ||
        anyNA(names(traits)) ||
        any(!nzchar(names(traits))) ||
        anyDuplicated(names(traits))
    ) {
      stop("A trait vector must be numeric and named by unique species.", call. = FALSE)
    }
    trait_names <- "trait_1"
    trait_table <- matrix(
      as.numeric(traits),
      ncol = 1L,
      dimnames = list(names(traits), trait_names)
    )
  } else if (is.matrix(traits) || is.data.frame(traits)) {
    if (
      is.null(rownames(traits)) ||
        anyNA(rownames(traits)) ||
        any(!nzchar(rownames(traits))) ||
        anyDuplicated(rownames(traits))
    ) {
      stop("A trait matrix/data frame must have unique, non-empty row names.", call. = FALSE)
    }
    if (ncol(traits) < 1L || !all(vapply(traits, is.numeric, logical(1)))) {
      stop("Trait columns must be numeric.", call. = FALSE)
    }
    trait_names <- colnames(traits)
    if (is.null(trait_names)) {
      trait_names <- paste0("trait_", seq_len(ncol(traits)))
    }
    if (anyNA(trait_names) || any(!nzchar(trait_names))) {
      stop("Trait columns must have non-empty names when supplied.", call. = FALSE)
    }
    trait_table <- as.matrix(traits)
    colnames(trait_table) <- trait_names
  } else {
    stop("`traits` must be a numeric named vector, matrix, or data frame.", call. = FALSE)
  }
  if (any(is.infinite(trait_table))) {
    stop("Trait values must be finite or `NA_real_`.", call. = FALSE)
  }
  missing_species <- setdiff(species, rownames(trait_table))
  if (length(missing_species) > 0L) {
    stop(
      sprintf(
        "Trait data are missing input species: %s",
        paste(utils::head(missing_species, 10L), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  input_rows <- trait_table[match(species, rownames(trait_table)), , drop = FALSE]
  rownames(input_rows) <- species
  list(
    input = input_rows,
    full = trait_table,
    trait_names = trait_names
  )
}

.fb_epm_validate_traits_options <- function(min_species, na_rm, as_raster, n_threads) {
  min_species <- .fb_epm_integer_scalar(min_species, "min_species", minimum = 1L)
  na_rm <- .fb_epm_logical_scalar(na_rm, "na_rm")
  as_raster <- .fb_epm_logical_scalar(as_raster, "as_raster")
  n_threads <- .fb_resolve_threads(n_threads)
  list(
    min_species = min_species,
    na_rm = na_rm,
    as_raster = as_raster,
    n_threads = n_threads
  )
}

.fb_epm_neighbourhoods <- function(slice, radius_cells, radius_m, include_focal = TRUE) {
  grid_meta <- slice$grid_meta
  if (
    is.null(grid_meta) ||
      is.null(grid_meta$nrow) ||
      is.null(grid_meta$ncol) ||
      is.null(grid_meta$valid_cells) ||
      is.null(grid_meta$ext)
  ) {
    stop("Spatial moving-window metrics require complete `grid_meta` geometry.", call. = FALSE)
  }
  nrow_grid <- .fb_epm_integer_scalar(grid_meta$nrow, "grid_meta$nrow", minimum = 1L)
  ncol_grid <- .fb_epm_integer_scalar(grid_meta$ncol, "grid_meta$ncol", minimum = 1L)
  valid_cells_raw <- grid_meta$valid_cells
  if (
    !is.numeric(valid_cells_raw) ||
      anyNA(valid_cells_raw) ||
      any(!is.finite(valid_cells_raw)) ||
      any(valid_cells_raw != floor(valid_cells_raw))
  ) {
    stop("`grid_meta$valid_cells` must contain finite integer cell indices.", call. = FALSE)
  }
  grid_size <- as.double(nrow_grid) * as.double(ncol_grid)
  if (!is.finite(grid_size) || grid_size > .Machine$integer.max) {
    stop("`grid_meta` grid is too large for a dense cell lookup.", call. = FALSE)
  }
  if (
    length(valid_cells_raw) != slice$n_valid_cells ||
      anyDuplicated(valid_cells_raw) ||
      any(valid_cells_raw < 1 | valid_cells_raw > grid_size)
  ) {
    stop("`grid_meta$valid_cells` is not a valid unique cell mapping.", call. = FALSE)
  }
  valid_cells <- as.integer(valid_cells_raw)
  include_focal <- .fb_epm_logical_scalar(include_focal, "include_focal")
  ext <- as.numeric(grid_meta$ext)
  if (length(ext) != 4L || any(!is.finite(ext)) || ext[2L] <= ext[1L] || ext[4L] <= ext[3L]) {
    stop("`grid_meta$ext` must be a finite increasing four-value extent.", call. = FALSE)
  }

  ## Construct only the bounded grid offsets.  The old metric-radius path
  ## compared every valid cell with every focal cell; this lookup makes both
  ## radius modes proportional to the bounded window area instead.
  row_resolution <- (as.numeric(grid_meta$ext)[4L] - as.numeric(grid_meta$ext)[3L]) /
    nrow_grid
  column_resolution <- (as.numeric(grid_meta$ext)[2L] - as.numeric(grid_meta$ext)[1L]) /
    ncol_grid
  if (
    !is.finite(row_resolution) ||
      !is.finite(column_resolution) ||
      row_resolution <= 0 ||
      column_resolution <= 0
  ) {
    stop("`grid_meta$ext` must define positive grid-cell dimensions.", call. = FALSE)
  }

  if (!is.null(radius_m)) {
    if (!is.numeric(radius_m) || length(radius_m) != 1L || !is.finite(radius_m) || radius_m <= 0) {
      stop("`radius_m` must be one finite positive distance in CRS units.", call. = FALSE)
    }
    if (!is.null(radius_cells) && !identical(as.integer(radius_cells), 1L)) {
      stop("Specify either `radius_cells` or `radius_m`, not both.", call. = FALSE)
    }
    crs_value <- if (is.null(grid_meta$crs)) "" else as.character(grid_meta$crs)[1L]
    if (!nzchar(trimws(crs_value))) {
      stop("`radius_m` requires a resolved projected metric CRS.", call. = FALSE)
    }
    crs_info <- tryCatch(sf::st_crs(crs_value), error = function(error) NULL)
    if (is.null(crs_info) || isTRUE(is.na(crs_info)) || isTRUE(sf::st_is_longlat(crs_info))) {
      stop(
        "`radius_m` requires a resolved projected metric CRS; geographic distances are not approximated.",
        call. = FALSE
      )
    }
    units_gdal <- trimws(tolower(as.character(crs_info$units_gdal %||% "")))
    if (!nzchar(units_gdal) || !grepl("^(metre|meter)s?$", units_gdal)) {
      stop("`radius_m` requires a projected CRS whose linear units are metres.", call. = FALSE)
    }
    return(epm_neighbourhoods_cpp(
      valid_cells_1based = valid_cells,
      nrow_grid = nrow_grid,
      ncol_grid = ncol_grid,
      use_metric = TRUE,
      radius_cells = 1L,
      radius_m = as.numeric(radius_m),
      row_res = as.numeric(row_resolution),
      col_res = as.numeric(column_resolution),
      include_focal = include_focal
    ))
  }

  radius_cells <- .fb_epm_integer_scalar(radius_cells, "radius_cells", minimum = 1L)
  epm_neighbourhoods_cpp(
    valid_cells_1based = valid_cells,
    nrow_grid = nrow_grid,
    ncol_grid = ncol_grid,
    use_metric = FALSE,
    radius_cells = as.integer(radius_cells),
    radius_m = 0.0,
    row_res = as.numeric(row_resolution),
    col_res = as.numeric(column_resolution),
    include_focal = include_focal
  )
}

`%||%` <- function(left, right) if (is.null(left)) right else left

##============================================================================##
## Cell-level phenotypic disparity --------------------------------------------
##============================================================================##

#' C++17 OpenMP Cell-Level Phenotypic Disparity
#'
#' Computes univariate trait summaries and multivariate phenotypic disparity
#' over binary assemblages. The `sum_variances` metric is the epm
#' `gridMetrics(metric = "disparity")` definition: the sum of sample trait
#' variances. `mean_pairwise_dist` is retained as a separately named mean
#' Euclidean distance metric and is not used as the epm disparity definition.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, binary
#'   `terra::SpatRaster` stack, or binary cells-by-species matrix.
#' @param traits Numeric named vector, numeric matrix, or numeric data frame
#'   with row names identifying species. Extra trait rows are permitted but
#'   every species in `x` must be present.
#' @param metrics Requested metrics: univariate `"mean"`, `"median"`,
#'   `"variance"`, `"sd"`, `"range"`, `"iqr"`; or multivariate
#'   `"mean_pairwise_dist"`, `"sum_variances"`, and `"centroid_dist"`.
#'   Univariate metrics are returned once per trait when `traits` has multiple
#'   columns.
#' @param min_species Minimum valid richness for dispersion metrics (default
#'   `2L`). Means and medians remain defined for a singleton; sample variance,
#'   sample SD, and pairwise distance remain undefined, while range, Type-7
#'   IQR, and centroid distance are zero when `min_species = 1L`.
#' @param na_rm Logical; when `TRUE`, species with missing values are excluded
#'   from the affected metric. When `FALSE`, an affected cell metric is `NA`.
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE` and grid metadata are available, attach
#'   a `terra::SpatRaster` in `$raster`.
#' @param n_threads Positive integer OpenMP thread count (default `1L`).
#'
#' @return An object of class `"biodiv_disparity"` with `$metrics`, optional
#'   `$raster`, and `$metadata`.
#' @references
#' Title, P. O., Swiderski, D. L. & Zelditch, M. L. (2022). EcoPhyloMapper: An
#' R package for integrating geographical ranges, phylogeny and morphology.
#' *Methods in Ecology and Evolution*, 13(9), 1912-1922.
#' <https://doi.org/10.1111/2041-210X.13914>.
#'
#' Foote, M. (1993). Contributions of individual taxa to overall morphological
#' disparity. *Paleobiology*, 19(4), 403-419.
#' <https://doi.org/10.1017/S0094837300014056>.
#' @examples
#' occupancy <- matrix(
#'   c(1, 1, 0, 1, 0, 1),
#'   nrow = 2L,
#'   byrow = TRUE,
#'   dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
#' )
#' traits <- matrix(
#'   c(0, 0, 1, 2, 1, 0),
#'   nrow = 3L,
#'   byrow = TRUE,
#'   dimnames = list(c("sp_a", "sp_b", "sp_c"), c("trait_x", "trait_y"))
#' )
#' biodiv_disparity(occupancy, traits, metrics = "sum_variances")
#' @export
biodiv_disparity <- function(
  x,
  traits,
  metrics = c("mean_pairwise_dist", "sum_variances", "centroid_dist"),
  min_species = 2L,
  na_rm = TRUE,
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  n_threads = 1L
) {
  available_metrics <- c(
    "mean",
    "median",
    "variance",
    "sd",
    "range",
    "iqr",
    "mean_pairwise_dist",
    "sum_variances",
    "centroid_dist"
  )
  metrics <- unique(match.arg(metrics, choices = available_metrics, several.ok = TRUE))
  options <- .fb_epm_validate_traits_options(min_species, na_rm, as_raster, n_threads)
  .fb_epm_validate_input_species_names(x)
  sl <- biodiv_as_cube(
    x,
    regime = regime,
    scenario = scenario,
    binary_policy = "strict_binary",
    na_policy = "error"
  )
  .fb_epm_validate_species_vector(sl$species, "x")
  trait_info <- .fb_epm_prepare_traits(traits, sl$species)
  metric_codes <- match(metrics, available_metrics) - 1L
  native <- disparity_epm_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    traits = trait_info$input,
    metric_codes = as.integer(metric_codes),
    min_species = options$min_species,
    na_rm = options$na_rm,
    n_threads = options$n_threads
  )

  output_names <- character(0)
  for (metric in metrics) {
    if (metric %in% c("mean", "median", "variance", "sd", "range", "iqr")) {
      if (ncol(trait_info$input) == 1L) {
        output_names <- c(output_names, metric)
      } else {
        output_names <- c(output_names, paste0(metric, "_", make.names(trait_info$trait_names)))
      }
    } else {
      output_names <- c(output_names, metric)
    }
  }
  output_names <- make.unique(output_names, sep = "_")
  metrics_df <- as.data.frame(native, stringsAsFactors = FALSE)
  names(metrics_df) <- output_names
  raster_out <- if (options$as_raster && !is.null(sl$grid_meta)) {
    biodiv_to_raster(metrics_df, sl)
  } else {
    NULL
  }

  structure(
    list(
      metrics = metrics_df,
      raster = raster_out,
      metadata = list(
        metrics = metrics,
        trait_names = trait_info$trait_names,
        min_species = options$min_species,
        na_rm = options$na_rm,
        n_cells = sl$n_valid_cells,
        n_species = sl$n_species
      )
    ),
    class = "biodiv_disparity"
  )
}

##============================================================================##
## Moving-window epm beta disparity -------------------------------------------
##============================================================================##

#' C++17 OpenMP Moving-Window Phenotypic Disparity Turnover
#'
#' Computes focal and pooled local disparity surfaces and the epm moving-window
#' disparity-turnover metric. Each species' partial disparity is calculated
#' about the centroid of the complete supplied trait table, divided by the
#' full trait-table disparity, and the sample standard deviation of cell
#' proportions is then calculated over the focal cell and occupied neighbours.
#' This global-centroid definition is distinct from a local-to-pooled variance
#' ratio.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, binary
#'   `terra::SpatRaster` stack, or binary cells-by-species matrix with spatial
#'   `grid_meta`.
#' @param traits Numeric named vector, numeric matrix, or numeric data frame
#'   with row names identifying species.
#' @param radius_cells Grid-cell radius: `1L` is a Queen neighbourhood and
#'   values greater than one are circular grid windows.
#' @param radius_m Optional positive radius in metres. Requires a resolved
#'   projected CRS with metre units; geographic distances are never approximated.
#'   Supply either `radius_cells` or `radius_m`.
#' @param include_focal Logical; include the focal cell in the moving window
#'   (default `TRUE`, matching the `epm` workflow convention).
#' @param min_species Minimum valid focal richness for disparity metrics
#'   (default `2L`). Low-richness focal cells are returned as `NA_real_` instead
#'   of being silently zero-filled.
#' @param na_rm Logical; exclude species with incomplete trait rows when `TRUE`.
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE` and grid metadata are available, attach
#'   a multi-layer `terra::SpatRaster` in `$raster`.
#' @param n_threads Positive integer OpenMP thread count (default `1L`).
#'
#' @return An object of class `"biodiv_beta_disparity"` with `$metrics`,
#'   optional `$raster`, and `$metadata`. `$metrics` contains named focal and
#'   pooled disparity surfaces, the focal global-partial proportion,
#'   `neighbourhood_partial_sd`, and its exact `disparityTurnover` alias.
#' @references
#' Title, P. O., Swiderski, D. L. & Zelditch, M. L. (2022). EcoPhyloMapper: An
#' R package for integrating geographical ranges, phylogeny and morphology.
#' *Methods in Ecology and Evolution*, 13(9), 1912-1922.
#' <https://doi.org/10.1111/2041-210X.13914>.
#'
#' Foote, M. (1993). Contributions of individual taxa to overall morphological
#' disparity. *Paleobiology*, 19(4), 403-419.
#' <https://doi.org/10.1017/S0094837300014056>.
#' @examples
#' occupancy <- matrix(
#'   c(1, 1, 0, 1, 0, 1),
#'   nrow = 2L,
#'   byrow = TRUE,
#'   dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
#' )
#' slice <- biodiv_as_cube(
#'   occupancy,
#'   grid_meta = list(
#'     nrow = 1L, ncol = 2L, ext = c(0, 2000, 0, 1000),
#'     crs = "EPSG:3857", valid_cells = 1:2
#'   )
#' )
#' traits <- c(sp_a = 0, sp_b = 1, sp_c = 3)
#' biodiv_beta_disparity(slice, traits, radius_m = 1500)
#' @export
biodiv_beta_disparity <- function(
  x,
  traits,
  radius_cells = 1L,
  radius_m = NULL,
  include_focal = TRUE,
  min_species = 2L,
  na_rm = TRUE,
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  n_threads = 1L
) {
  options <- .fb_epm_validate_traits_options(min_species, na_rm, as_raster, n_threads)
  include_focal <- .fb_epm_logical_scalar(include_focal, "include_focal")
  .fb_epm_validate_input_species_names(x)
  sl <- biodiv_as_cube(
    x,
    regime = regime,
    scenario = scenario,
    binary_policy = "strict_binary",
    na_policy = "error"
  )
  .fb_epm_validate_species_vector(sl$species, "x")
  trait_info <- .fb_epm_prepare_traits(traits, sl$species)
  if (!options$na_rm && anyNA(trait_info$full)) {
    stop(
      "`na_rm = FALSE` cannot compute global partial disparities with missing traits.",
      call. = FALSE
    )
  }
  complete_rows <- stats::complete.cases(trait_info$full)
  if (options$na_rm) {
    if (sum(complete_rows) < 2L) {
      stop(
        "At least two complete trait rows are required for global partial disparity.",
        call. = FALSE
      )
    }
    global_traits <- trait_info$full[complete_rows, , drop = FALSE]
  } else {
    global_traits <- trait_info$full
  }
  global_centroid <- colMeans(global_traits)
  deviations <- sweep(global_traits, 2L, global_centroid, "-")
  partial_global <- rowSums(deviations^2) / (nrow(global_traits) - 1L)
  names(partial_global) <- rownames(global_traits)
  partial_input <- as.numeric(partial_global[match(sl$species, names(partial_global))])
  total_partial <- sum(partial_global)
  if (!is.finite(total_partial) || total_partial <= 0) {
    stop("Full trait-table disparity must be finite and positive.", call. = FALSE)
  }

  neighbourhoods <- .fb_epm_neighbourhoods(
    sl,
    radius_cells = radius_cells,
    radius_m = radius_m,
    include_focal = include_focal
  )
  native <- beta_disparity_epm_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    traits = trait_info$input,
    partial = partial_input,
    total_partial = total_partial,
    neighbourhoods = neighbourhoods,
    min_species = options$min_species,
    na_rm = options$na_rm,
    n_threads = options$n_threads
  )
  metrics_df <- as.data.frame(native$metrics, stringsAsFactors = FALSE)
  names(metrics_df) <- c(
    "focal_disparity",
    "pooled_disparity",
    "focal_partial_proportion",
    "neighbourhood_partial_sd",
    "disparityTurnover"
  )
  metrics_df$n_window_cells <- as.integer(native$n_window_cells)
  raster_out <- if (options$as_raster && !is.null(sl$grid_meta)) {
    biodiv_to_raster(metrics_df, sl)
  } else {
    NULL
  }

  structure(
    list(
      metrics = metrics_df,
      raster = raster_out,
      metadata = list(
        radius_cells = if (is.null(radius_m)) as.integer(radius_cells) else NULL,
        radius_m = if (is.null(radius_m)) NULL else as.numeric(radius_m),
        include_focal = include_focal,
        min_species = options$min_species,
        na_rm = options$na_rm,
        global_trait_rows = nrow(global_traits),
        global_trait_names = trait_info$trait_names,
        n_cells = sl$n_valid_cells,
        n_species = sl$n_species
      )
    ),
    class = "biodiv_beta_disparity"
  )
}
