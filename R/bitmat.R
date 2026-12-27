#' Export a cell-major packed community
#'
#' The `esmverse_bitmat_v1` record packs species into little-endian 64-bit
#' words within each site, with species 1 in the least-significant bit.
#' A `biodiv_slice` shares its little-endian raw payload with the returned
#' record. Padding bits are zero.
#'
#' @param x A cube, slice, binary matrix, raster stack or packed community.
#' @param regime,scenario Cube selectors passed to [biodiv_as_cube()].
#' @param admissible_mask Optional logical or binary matrix of eligible
#'   site–species combinations. Names, when supplied, must follow the
#'   same order as `x`. Raster structural missingness is retained as
#'   packed eligibility.
#' @return An `esmverse_bitmat_v1` record with a canonical raw payload,
#'   dimensions, axis names and optional spatial and eligibility metadata.
#' @export
biodiv_as_bitmat <- function(x, regime = NULL, scenario = NULL, admissible_mask = NULL) {
  site_names <- if (is.matrix(x) || is.data.frame(x)) rownames(x) else NULL
  slice <- if (inherits(x, "SpatRaster")) {
    .fb_cube_from_raster(x, NULL, NULL, "strict_binary", "as_absence_quiet", keep_eligibility = TRUE)
  } else {
    biodiv_as_cube(x, regime = regime, scenario = scenario,
                   binary_policy = "strict_binary", na_policy = "error")
  }
  if (is.null(site_names)) site_names <- slice$site_names
  n <- slice$n_valid_cells
  p <- slice$n_species
  presence <- slice$bits_raw
  eligibility <- slice$eligible_bits_raw
  if (!is.null(admissible_mask)) {
    allowed <- as.matrix(admissible_mask)
    if (!identical(as.double(dim(allowed)), as.double(c(n, p))) ||
        anyNA(allowed) || !all(allowed %in% c(0L, 1L))) {
      stop("The admissible mask must be binary and match the community dimensions.", call. = FALSE)
    }
    if ((!is.null(rownames(allowed)) && !is.null(site_names) && !identical(rownames(allowed), site_names)) ||
        (!is.null(colnames(allowed)) && !identical(colnames(allowed), slice$species))) {
      stop("The admissible mask names must follow the community axis order.", call. = FALSE)
    }
    storage.mode(allowed) <- "integer"
    requested <- pack_matrix_u64_cpp(allowed)
    eligibility <- if (is.null(eligibility)) requested else eligibility & requested
  }
  if (!is.null(eligibility)) {
    validate_cube_bits_u64_cpp(eligibility, n, p)
    validate_bitmat_eligibility_cpp(presence, eligibility)
  }
  result <- structure(list(
    bits_raw = presence, n_sites = as.integer(n),
    n_species = as.integer(p), n_words = as.integer(ceiling(p / 64)),
    site_names = site_names, species_names = slice$species,
    layout = "cell_major_u64_le", grid_meta = slice$grid_meta,
    cell_area_km2 = slice$cell_area_km2,
    eligible_bits_raw = eligibility
  ), class = "esmverse_bitmat_v1")
  .fb_validate_bitmat_axes(result)
  result
}

.fb_validate_bitmat_axes <- function(x) {
  dimensions <- list(x$n_sites, x$n_species, x$n_words)
  if (!identical(x$layout, "cell_major_u64_le") ||
      !all(vapply(dimensions, function(value) {
        is.numeric(value) && length(value) == 1L && is.finite(value) &&
          value > 0 && value <= .Machine$integer.max && value %% 1 == 0
      }, logical(1))) ||
      x$n_words != ceiling(x$n_species / 64) || !is.raw(x$bits_raw)) {
    stop("Invalid esmverse_bitmat_v1 shape or little-endian layout.", call. = FALSE)
  }
  axes <- list(x$site_names, x$species_names)
  for (axis in seq_along(axes)) {
    labels <- axes[[axis]]
    if (!is.null(labels) && (!is.character(labels) || length(labels) != dimensions[[axis]] ||
        anyNA(labels) || any(!nzchar(trimws(labels))) || anyDuplicated(labels))) {
      stop("Packed community axis labels must be unique, non-empty and match their axis.", call. = FALSE)
    }
  }
  invisible(x)
}

biodiv_as_cube.esmverse_bitmat_v1 <- function(x, grid_meta = NULL, cell_area_km2 = NULL) {
  .fb_validate_bitmat_axes(x)
  cells <- as.integer(x$n_sites)
  species <- as.integer(x$n_species)
  presence <- x$bits_raw
  validate_cube_bits_u64_cpp(presence, cells, species)
  eligibility <- x$eligible_bits_raw
  if (!is.null(eligibility)) {
    if (!is.raw(eligibility)) stop("Packed eligibility must be raw bytes.", call. = FALSE)
    validate_cube_bits_u64_cpp(eligibility, cells, species)
    validate_bitmat_eligibility_cpp(presence, eligibility)
  }
  if (!is.null(grid_meta) && !is.null(x$grid_meta) && !identical(grid_meta, x$grid_meta)) {
    stop("Requested geometry conflicts with the packed community grid.", call. = FALSE)
  }
  if (is.null(grid_meta)) grid_meta <- x$grid_meta
  if (!is.null(grid_meta)) {
    .fb_grid_ids(grid_meta, cells)
    if (length(grid_meta$ext) != 4L ||
        !all(is.finite(grid_meta$ext)) || length(grid_meta$crs) != 1L ||
        is.na(grid_meta$crs) || !nzchar(grid_meta$crs)) {
      stop("Packed community grid metadata must describe its exact site support.", call. = FALSE)
    }
  }
  area <- cell_area_km2
  if (is.null(area)) area <- x$cell_area_km2
  if (is.null(area)) area <- grid_meta$cell_area_km2
  if (is.null(area)) area <- 1
  if (!is.numeric(area) || !(length(area) %in% c(1L, cells)) || any(!is.finite(area) | area <= 0)) {
    stop("Packed community cell areas must be positive and match its sites.", call. = FALSE)
  }
  species_names <- x$species_names
  if (is.null(species_names)) species_names <- paste0("sp_", seq_len(species))
  slice <- structure(list(
    bits_raw = presence, n_valid_cells = cells, n_species = species,
    n_sp_words = as.integer(x$n_words), species = species_names,
    grid_meta = grid_meta, cell_area_km2 = rep_len(as.numeric(area), cells),
    source = list(type = "bitpacked", area_mode = "packed"),
    site_names = x$site_names, eligible_bits_raw = eligibility
  ), class = "biodiv_slice")
  .fb_override_area(slice, cell_area_km2)
}

#' Unpack a packed community to an integer matrix
#'
#' @param x An `esmverse_bitmat_v1` record from [biodiv_as_bitmat()].
#' @return An integer presence–absence matrix in the original site and
#'   species order.
#' @export
biodiv_bitmat_to_matrix <- function(x) {
  if (!inherits(x, "esmverse_bitmat_v1")) stop("Supply an esmverse_bitmat_v1 record.", call. = FALSE)
  result <- biodiv_unpack(x)
  dimnames(result) <- list(x$site_names, x$species_names)
  result
}
