# Internal helper: sanitize esm_cube filename component identically to fastesm (rejecting path traversal)
.fb_sanitize_id <- function(x) {
  raw <- as.character(x)
  if (length(raw) == 0L) {
    return(character(0))
  }
  if (anyNA(raw) || any(!nzchar(trimws(raw)))) {
    stop("`esm_cube` identifier must be a non-empty, non-NA string.", call. = FALSE)
  }
  san <- gsub("[^A-Za-z0-9._-]+", "_", raw)
  bad <- !nzchar(san) | grepl("^[._-]+$", san) | grepl("\\.\\.", san)
  if (any(bad)) {
    stop(
      sprintf(
        "Unsafe `esm_cube` identifier after sanitization (path traversal or empty token): %s",
        paste(sprintf("'%s'", raw[bad]), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  san
}

# Internal helper: resolve projected linear unit (metres per CRS unit), rejecting missing/unresolved units
.fb_projected_linear_unit_m <- function(r, context = "Projected SpatRaster") {
  if (isTRUE(terra::is.lonlat(r))) {
    return(NA_real_)
  }
  crs_s <- tryCatch(as.character(terra::crs(r))[1L], error = function(e) "")
  if (is.na(crs_s) || !nzchar(trimws(crs_s))) {
    stop(
      sprintf(
        "%s has an empty CRS; cannot resolve metric linear units. Assign a valid projected CRS or pass explicit `cell_area_km2`.",
        context
      ),
      call. = FALSE
    )
  }
  lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r))[1L], error = function(e) {
    NA_real_
  }))
  if (!is.finite(lu) || lu <= 0) {
    stop(
      sprintf(
        "%s has unresolved or non-positive linear units (%s); assign a projected CRS with explicit linear units or pass explicit `cell_area_km2`.",
        context,
        as.character(lu)
      ),
      call. = FALSE
    )
  }
  lu
}

# Internal C1 helper: unified spatial-grid geometry, strict linearUnits, and cell areas
.fb_grid_metrics <- function(
  r,
  valid_cells = NULL,
  cell_area_km2 = NULL,
  context = "SpatRaster",
  compute_area = TRUE
) {
  r1 <- r[[1L]]
  H <- terra::nrow(r1)
  W <- terra::ncol(r1)
  nc_tot <- terra::ncell(r1)
  ext_v <- as.vector(terra::ext(r1))
  crs_s <- terra::crs(r1)
  res_v <- as.numeric(terra::res(r1))
  is_ll <- isTRUE(terra::is.lonlat(r1))

  if (is_ll) {
    y_rows <- terra::yFromRow(r1, seq_len(H))
    dy_m <- res_v[2L] * 111320.0
    dx_row_m <- res_v[1L] * 111320.0 * pmax(0.05, cos(y_rows * pi / 180.0))
    lu <- NA_real_
  } else if (is.null(cell_area_km2)) {
    lu <- .fb_projected_linear_unit_m(r1, context = context)
    dy_m <- res_v[2L] * lu
    dx_row_m <- rep(res_v[1L] * lu, H)
  } else {
    lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r1))[1L], error = function(e) {
      NA_real_
    }))
    if (!is.finite(lu) || lu <= 0) {
      lu <- NA_real_
    }
    dy_m <- if (is.finite(lu)) res_v[2L] * lu else NA_real_
    dx_row_m <- if (is.finite(lu)) rep(res_v[1L] * lu, H) else rep(NA_real_, H)
  }

  area_vec <- NULL
  area_mode <- NULL
  if (isTRUE(compute_area)) {
    n_out <- if (is.null(valid_cells)) nc_tot else length(valid_cells)
    if (is.null(cell_area_km2)) {
      if (is_ll) {
        cs <- terra::values(terra::cellSize(r1, unit = "km"), mat = FALSE)
        area_vec <- if (is.null(valid_cells)) as.numeric(cs) else as.numeric(cs[valid_cells])
        area_mode <- "geographic_per_cell"
      } else {
        a_one <- (dx_row_m[1L] * dy_m) / 1e6
        area_vec <- rep(a_one, n_out)
        area_mode <- "projected_constant"
      }
    } else if (length(cell_area_km2) == 1L) {
      area_vec <- rep(as.numeric(cell_area_km2), n_out)
      area_mode <- "user_scalar"
    } else if (length(cell_area_km2) == n_out) {
      area_vec <- as.numeric(cell_area_km2)
      area_mode <- "user_vector"
    } else {
      stop(
        sprintf(
          "`cell_area_km2` length (%d) must be 1 or match target cell count (%d).",
          length(cell_area_km2),
          n_out
        ),
        call. = FALSE
      )
    }
    if (any(!is.finite(area_vec) | area_vec <= 0)) {
      stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
    }
  }

  list(
    H = as.integer(H),
    W = as.integer(W),
    ncell = as.double(nc_tot),
    ext = ext_v,
    crs = crs_s,
    res_xy = res_v,
    is_lonlat = is_ll,
    linear_unit_m = lu,
    dx_row_m = as.numeric(dx_row_m),
    dy_m = as.numeric(dy_m),
    area_km2 = area_vec,
    area_mode = area_mode
  )
}

# Internal helper: validate 1-based species indices or species names against a slice
.fb_validate_species_indices <- function(species, species_names, arg_name = "species") {
  n_sp <- length(species_names)
  if (is.null(species)) {
    return(seq_len(n_sp))
  }
  if (length(species) == 0L) {
    stop(
      sprintf(
        "`%s` must be NULL or a non-empty vector of species names or 1-based indices.",
        arg_name
      ),
      call. = FALSE
    )
  }
  if (is.character(species)) {
    if (anyNA(species)) {
      stop(sprintf("`%s` must not contain missing (`NA`) species names.", arg_name), call. = FALSE)
    }
    sp_idx <- match(species, species_names)
    if (anyNA(sp_idx)) {
      miss <- unique(species[is.na(sp_idx)])
      stop(
        sprintf(
          "Requested `%s` not found in `x`: %s",
          arg_name,
          paste(utils::head(miss, 8L), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    return(as.integer(sp_idx))
  }
  if (is.numeric(species)) {
    if (any(!is.finite(species)) || any(species != floor(species))) {
      stop(
        sprintf(
          "`%s` numeric indices must be finite integers without NAs (valid range: 1..%d).",
          arg_name,
          n_sp
        ),
        call. = FALSE
      )
    }
    if (any(species < 1 | species > n_sp | abs(species) > .Machine$integer.max)) {
      stop(
        sprintf("`%s` contains out-of-range indices (valid range: 1..%d).", arg_name, n_sp),
        call. = FALSE
      )
    }
    return(as.integer(species))
  }
  stop(
    sprintf("`%s` must be NULL, character species names, or 1-based integer indices.", arg_name),
    call. = FALSE
  )
}

# Internal C6 helper: evaluate expr with deterministic seed while restoring caller .Random.seed
.fb_with_seed <- function(seed, expr) {
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit(
    {
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(as.integer(seed))
  force(expr)
}

# Internal C6 helper: identify occupied cells (SR > 0) and optionally slice bitsets / present species
.fb_occupied_subset <- function(sl, slice_bits = FALSE, filter_species = FALSE) {
  if (isTRUE(filter_species)) {
    subset <- occupied_words_subset_cpp(
      sl$bits_raw,
      as.numeric(sl$n_valid_cells),
      sl$n_species,
      isTRUE(slice_bits)
    )
    occ_idx <- subset$occ_idx
    occ_sp <- subset$occ_sp
    n_occ <- length(occ_idx)
    n_sp_occ <- length(occ_sp)
    if (n_sp_occ > 0L) {
      names(occ_sp) <- sl$species[occ_sp]
    }
    occ_bits <- subset$occ_bits_raw
    return(list(
      occ_idx = occ_idx,
      n_occ = n_occ,
      occ_sp = occ_sp,
      n_sp_occ = n_sp_occ,
      sp_present = sl$species[occ_sp],
      occ_bits_raw = occ_bits,
      area_occ = if (n_occ > 0L) as.numeric(sl$cell_area_km2[occ_idx]) else numeric(0)
    ))
  }

  al <- alpha_bitset_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    area_v = sl$cell_area_km2,
    has_tree = FALSE,
    edge_bits_raw = raw(0),
    edge_len = numeric(0),
    has_ext_range = FALSE,
    ext_range_km2 = numeric(0),
    proportional_pd = FALSE,
    n_threads = 1L
  )
  occ_idx <- which(al$SR > 0L)
  n_occ <- length(occ_idx)
  occ_bits <- if (isTRUE(slice_bits) && n_occ > 0L) {
    bytes_per_row <- sl$n_sp_words * 8L
    raw_mat <- matrix(sl$bits_raw, nrow = bytes_per_row, ncol = sl$n_valid_cells)
    as.raw(raw_mat[, occ_idx, drop = FALSE])
  } else {
    raw(0)
  }
  list(
    occ_idx = occ_idx,
    n_occ = n_occ,
    occ_sp = seq_len(sl$n_species),
    n_sp_occ = sl$n_species,
    sp_present = sl$species,
    occ_bits_raw = occ_bits,
    area_occ = if (n_occ > 0L) as.numeric(sl$cell_area_km2[occ_idx]) else numeric(0)
  )
}

# Check the original axis before filtering or matching can hide ambiguous taxa.
.fb_check_taxa <- function(ids, expected, axis = "species IDs in `x`") {
  if (!is.character(ids) || !length(ids) || length(ids) != expected ||
      anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop("Expected unique, non-missing, non-blank ", axis, " matching the axis length.", call. = FALSE)
  }
}

# Keep cell identity independent of the integer limits of dense native lookups.
.fb_validate_valid_cells <- function(valid_cells, ncell_max, integer_only = TRUE) {
  if (!is.numeric(valid_cells) || !is.null(dim(valid_cells)) || length(valid_cells) == 0L) {
    stop("`valid_cells` must be a non-empty integer vector of 1-based cell indices.", call. = FALSE)
  }
  if (any(!is.finite(valid_cells)) || any(valid_cells != floor(valid_cells))) {
    stop("`valid_cells` must contain finite integer cell indices without NAs.", call. = FALSE)
  }
  limit <- if (integer_only) .Machine$integer.max else 2^53
  if (length(ncell_max) != 1L || !is.finite(ncell_max) || ncell_max < 1) {
    stop("Supply valid grid dimensions for `valid_cells`.", call. = FALSE)
  }
  if (any(valid_cells < 1 | valid_cells > min(ncell_max, limit))) {
    stop(
      sprintf("`valid_cells` contains out-of-range indices (valid range: 1..%.0f).", min(ncell_max, limit)),
      call. = FALSE
    )
  }
  if (anyDuplicated(valid_cells) > 0L) {
    stop("`valid_cells` must not contain duplicate cell indices.", call. = FALSE)
  }
  if (integer_only) as.integer(valid_cells) else as.double(valid_cells)
}

# Each packed row corresponds to one cell. Sparse temporal comparisons can use
# large cell numbers even when a dense spatial kernel cannot index the grid.
.fb_grid_ids <- function(grid, rows, dense = FALSE) {
  dims <- c(grid$nrow, grid$ncol)
  if (!is.numeric(dims) || length(dims) != 2L || any(!is.finite(dims)) ||
      any(dims < 1 | dims != floor(dims) | dims > .Machine$integer.max)) {
    stop("`grid_meta` needs positive integer `nrow` and `ncol`.", call. = FALSE)
  }
  size <- prod(as.double(dims))
  if (dense && size > .Machine$integer.max) {
    stop("Grid exceeds the 32-bit cell limit for this operation. Use a smaller grid.", call. = FALSE)
  }
  if (length(grid$valid_cells) != rows) {
    stop("`valid_cells` must supply one index per site.", call. = FALSE)
  }
  .fb_validate_valid_cells(grid$valid_cells, size, integer_only = dense)
}

# Explicit areas replace the local slice's weights and every cached area summary.
.fb_override_area <- function(slice, area) {
  if (is.null(area)) return(slice)
  if (!is.numeric(area) || !is.null(dim(area)) ||
      !length(area) %in% c(1L, slice$n_valid_cells) || any(!is.finite(area) | area <= 0)) {
    stop("`cell_area_km2` must be positive and finite, with one value or one per site.", call. = FALSE)
  }
  mode <- if (length(area) == 1L) "user_scalar" else "user_vector"
  weights <- rep_len(as.numeric(area), slice$n_valid_cells)
  slice$cell_area_km2 <- weights
  slice$source$area_mode <- mode
  if (!is.null(slice$grid_meta)) {
    slice$grid_meta$cell_area_km2 <- weights
    slice$grid_meta$cell_area_vec_km2 <- weights
    slice$grid_meta$mean_cell_area_km2 <- mean(weights)
    slice$grid_meta$area_mode <- mode
  }
  slice
}

# Internal helper: validate and convert numeric/logical matrix to 0/1 integer matrix under explicit policies
.fb_binarize_matrix <- function(m, binary_policy, na_policy, src_label = "x") {
  if (is.logical(m)) {
    has_na <- any(is.na(m))
    if (has_na) {
      if (na_policy == "error") {
        stop(
          sprintf(
            "`%s` contains missing (`NA`) entries within valid cells under `na_policy = 'error'`.",
            src_label
          ),
          call. = FALSE
        )
      } else if (na_policy == "as_absence_warn") {
        warning(
          sprintf(
            "`%s` contains missing (`NA`) entries within valid cells; treating `NA` as absence (`0`). Set `na_policy = 'as_absence_quiet'` to silence or `'error'` to reject.",
            src_label
          ),
          call. = FALSE
        )
      }
    }
    imat <- matrix(0L, nrow = nrow(m), ncol = ncol(m))
    imat[!is.na(m) & m] <- 1L
    return(imat)
  }

  if (!is.numeric(m)) {
    stop(sprintf("`%s` must contain logical or numeric values.", src_label), call. = FALSE)
  }
  non_na <- !is.na(m)
  if (any(is.infinite(m[non_na]))) {
    stop(
      sprintf("`%s` contains infinite values (`Inf`/`-Inf`); cannot binarize.", src_label),
      call. = FALSE
    )
  }

  has_na <- any(!non_na)
  if (has_na) {
    if (na_policy == "error") {
      stop(
        sprintf(
          "`%s` contains missing (`NA`) entries within valid cells under `na_policy = 'error'`.",
          src_label
        ),
        call. = FALSE
      )
    } else if (na_policy == "as_absence_warn") {
      warning(
        sprintf(
          "`%s` contains missing (`NA`) entries within valid cells; treating `NA` as absence (`0`). Set `na_policy = 'as_absence_quiet'` to silence or `'error'` to reject.",
          src_label
        ),
        call. = FALSE
      )
    }
  }

  vals_ok <- m[non_na]
  is_non_binary <- length(vals_ok) > 0L && any(vals_ok != 0 & vals_ok != 1)
  if (is_non_binary) {
    if (binary_policy == "strict_binary") {
      stop(
        sprintf(
          "`%s` contains non-binary values outside {0, 1} under `binary_policy = 'strict_binary'`. Threshold continuous suitability surfaces explicitly or use `biodiv_alpha_prob()` / `biodiv_canape_prob()`.",
          src_label
        ),
        call. = FALSE
      )
    }
    warning(
      sprintf(
        "`%s` contains non-binary values outside {0, 1}; under `binary_policy = 'legacy_positive'`, any value > 0 is coerced to presence (1). Threshold continuous suitability explicitly, use `binary_policy = 'strict_binary'`, or use probabilistic `biodiv_alpha_prob()`.",
        src_label
      ),
      call. = FALSE
    )
  }

  imat <- matrix(0L, nrow = nrow(m), ncol = ncol(m))
  imat[non_na & m > 0] <- 1L
  imat
}

# Internal helper: construct a template SpatRaster from grid_meta
.fb_template_from_meta <- function(gm) {
  if (is.null(gm) || is.null(gm$nrow) || is.null(gm$ncol) || is.null(gm$ext)) {
    stop("`grid_meta` is missing required fields (`nrow`, `ncol`, `ext`).", call. = FALSE)
  }
  e <- as.numeric(gm$ext)
  terra::rast(
    nrows = as.integer(gm$nrow),
    ncols = as.integer(gm$ncol),
    xmin = e[1L],
    xmax = e[2L],
    ymin = e[3L],
    ymax = e[4L],
    crs = if (!is.null(gm$crs)) gm$crs else ""
  )
}

#' Ingest an `esm_cube`, `SpatRaster` Stack, or Binary Matrix as a Compact Bitset Slice
#'
#' Converts an `esm_cube` v1 directory/handle (from `fastesm`), a multi-layer
#' `terra::SpatRaster` stack, or a binary presence/absence matrix into a
#' standardized `"biodiv_slice"` holding a `cell_major_u64` bitset buffer
#' (1 bit per species per valid cell), grid metadata, species names, and cell
#' areas in \eqn{\text{km}^2}.
#'
#' @param x One of:
#'   1. An `"esm_cube"` object (or path to a directory containing `manifest.rds`),
#'   2. An existing `"biodiv_slice"` object (returned unchanged),
#'   3. A multi-layer `terra::SpatRaster` stack, or
#'   4. A numeric/integer/logical binary `matrix` (`n_valid_cells x n_species`).
#' @param regime Regime identifier when `x` is an `"esm_cube"` or cube directory
#'   (defaults to first regime in `manifest.rds`).
#' @param scenario Scenario identifier when `x` is an `"esm_cube"` or cube
#'   directory (defaults to first scenario in `manifest.rds`).
#' @param masked Logical; when `x` is an `"esm_cube"` with novelty masks saved,
#'   read `masked_<regime>_<scenario>.bin` instead of `bits_...bin` (default `FALSE`).
#' @param grid_meta Optional list (`nrow`, `ncol`, `ext`, `crs`, `valid_cells`,
#'   `cell_area_km2`) when `x` is a binary `matrix`. Supply one unique positive
#'   whole cell index per row, within the grid and no greater than \eqn{2^{53}}.
#' @param cell_area_km2 Optional numeric scalar or length-`n_valid_cells` vector
#'   of cell areas in \eqn{\text{km}^2}. For a packed slice, explicit areas
#'   replace the stored weights and area metadata in the returned copy.
#' @param valid_cells Optional 1-based integer vector of valid raster cell indices
#'   when `x` is a `SpatRaster` (defaults to all cells non-NA in at least one layer,
#'   or all cells if completely empty). Must be finite, unique, and within `1..ncell(x)`.
#' @param binary_policy Policy for non-`{0, 1}` values when `x` is a `SpatRaster`
#'   or numeric matrix: `"legacy_positive"` (default; coerces `> 0` to `1` while
#'   emitting a warning if non-binary values are detected) or `"strict_binary"`
#'   (errors on any value outside `{0, 1}`). Infinite values (`Inf`/`-Inf`) are
#'   always rejected.
#' @param na_policy Policy for partial `NA` entries inside valid cells:
#'   `"as_absence_warn"` (default; warns and codes `NA` as `0`),
#'   `"as_absence_quiet"` (silently codes `NA` as `0`), or `"error"` (rejects
#'   any `NA` inside valid cells).
#'
#' @return An object of class `"biodiv_slice"`.
#' @references
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#'
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @export
biodiv_as_cube <- function(
  x,
  regime = NULL,
  scenario = NULL,
  masked = FALSE,
  grid_meta = NULL,
  cell_area_km2 = NULL,
  valid_cells = NULL,
  binary_policy = c("legacy_positive", "strict_binary"),
  na_policy = c("as_absence_warn", "as_absence_quiet", "error")
) {
  binary_policy <- match.arg(binary_policy)
  na_policy <- match.arg(na_policy)
  if (inherits(x, "esmverse_bitmat_v1")) {
    return(biodiv_as_cube.esmverse_bitmat_v1(x, grid_meta, cell_area_km2))
  }
  if (inherits(x, "biodiv_slice")) {
    .fb_check_taxa(x$species, x$n_species)
    if (!is.null(x$grid_meta$valid_cells)) .fb_grid_ids(x$grid_meta, x$n_valid_cells)
    validate_cube_bits_u64_cpp(x$bits_raw, as.numeric(x$n_valid_cells), as.integer(x$n_species))
    return(.fb_override_area(x, cell_area_km2))
  }

  # 1. esm_cube directory path or duck-typed "esm_cube" handle
  if (is.character(x) && length(x) == 1L && dir.exists(x)) {
    mf <- file.path(x, "manifest.rds")
    if (!file.exists(mf)) {
      stop(sprintf("No `manifest.rds` found in directory: %s", x), call. = FALSE)
    }
    man <- readRDS(mf)
    man$cube_dir <- normalizePath(x, winslash = "/", mustWork = TRUE)
    x <- man
  }

  if (
    is.list(x) &&
      !is.data.frame(x) &&
      identical(x$cube_version, 1L) &&
      identical(x$pack_layout, "cell_major_u64")
  ) {
    reg <- if (is.null(regime)) as.character(x$regimes[1L]) else as.character(regime)
    sc <- if (is.null(scenario)) as.character(x$scenarios[1L]) else as.character(scenario)
    pfx <- if (isTRUE(masked)) "masked" else "bits"
    bin_p <- enc2utf8(file.path(
      x$cube_dir,
      sprintf("%s_%s_%s.bin", pfx, .fb_sanitize_id(reg), .fb_sanitize_id(sc))
    ))
    if (!file.exists(bin_p)) {
      stop(sprintf("Cube binary file not found: %s", bin_p), call. = FALSE)
    }
    n_cells <- as.integer(x$n_valid_cells)
    n_sp <- as.integer(x$n_species)
    sp_nms <- as.character(x$species$species)
    .fb_check_taxa(sp_nms, n_sp)
    if (!is.null(x$grid$valid_cells)) .fb_grid_ids(x$grid, n_cells)
    bits_raw <- read_cube_bin_cpp(bin_p, as.numeric(n_cells), n_sp)
    gm <- x$grid

    av <- cell_area_km2
    area_mode <- if (!is.null(gm$area_mode)) as.character(gm$area_mode) else NULL
    if (is.null(av)) {
      if (!is.null(gm$cell_area_vec_km2) && length(gm$cell_area_vec_km2) == n_cells) {
        av <- as.numeric(gm$cell_area_vec_km2)
        if (is.null(area_mode)) area_mode <- "per_cell_vector"
      } else if (!is.null(gm$cell_area_km2) && length(gm$cell_area_km2) == n_cells) {
        av <- as.numeric(gm$cell_area_km2)
        if (is.null(area_mode)) area_mode <- "per_cell_vector"
      } else if (
        !is.null(gm$cell_area_km2) && length(gm$cell_area_km2) == 1L && is.finite(gm$cell_area_km2)
      ) {
        av <- rep(as.numeric(gm$cell_area_km2), n_cells)
        if (is.null(area_mode)) area_mode <- "legacy_scalar"
      } else {
        av <- rep(1.0, n_cells)
        if (is.null(area_mode)) area_mode <- "unit_default"
      }
    } else if (length(av) == 1L) {
      av <- rep(as.numeric(av), n_cells)
      area_mode <- "user_scalar"
    } else if (length(av) == n_cells) {
      av <- as.numeric(av)
      area_mode <- "user_vector"
    } else {
      stop(
        sprintf(
          "`cell_area_km2` length (%d) must be 1 or match `n_valid_cells` (%d).",
          length(av),
          n_cells
        ),
        call. = FALSE
      )
    }
    if (any(!is.finite(av) | av <= 0)) {
      stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
    }

    return(structure(
      list(
        bits_raw = bits_raw,
        n_valid_cells = n_cells,
        n_species = n_sp,
        n_sp_words = as.integer((n_sp + 63L) %/% 64L),
        species = sp_nms,
        grid_meta = gm,
        cell_area_km2 = as.numeric(av),
        source = list(
          type = "esm_cube",
          regime = reg,
          scenario = sc,
          masked = isTRUE(masked),
          area_mode = area_mode
        )
      ),
      class = "biodiv_slice"
    ))
  }

  # 2. Multi-layer terra::SpatRaster stack
  if (inherits(x, "SpatRaster")) {
    return(.fb_cube_from_raster(x, valid_cells, cell_area_km2, binary_policy, na_policy))
  }

  # 3. Binary presence/absence matrix (n_valid_cells x n_species)
  if (is.matrix(x) || is.data.frame(x)) {
    m <- as.matrix(x)
    n_cells <- nrow(m)
    n_sp <- ncol(m)
    if (n_cells < 1L || n_sp < 1L) {
      stop("`x` must contain at least one site and one species.", call. = FALSE)
    }
    sp_nms <- colnames(m)
    if (is.null(sp_nms)) {
      sp_nms <- paste0("sp_", seq_len(n_sp))
    }
    .fb_check_taxa(sp_nms, n_sp)
    if (!is.null(grid_meta$valid_cells)) .fb_grid_ids(grid_meta, n_cells)
    imat <- .fb_binarize_matrix(
      m,
      binary_policy = binary_policy,
      na_policy = na_policy,
      src_label = "x"
    )
    bits_raw <- pack_matrix_u64_cpp(imat)

    av <- cell_area_km2
    area_mode <- NULL
    if (is.null(av)) {
      if (!is.null(grid_meta$cell_area_vec_km2) && length(grid_meta$cell_area_vec_km2) == n_cells) {
        av <- as.numeric(grid_meta$cell_area_vec_km2)
        area_mode <- "grid_meta_vector"
      } else if (!is.null(grid_meta$cell_area_km2) && length(grid_meta$cell_area_km2) == n_cells) {
        av <- as.numeric(grid_meta$cell_area_km2)
        area_mode <- "grid_meta_vector"
      } else if (!is.null(grid_meta$cell_area_km2) && length(grid_meta$cell_area_km2) == 1L) {
        av <- rep(as.numeric(grid_meta$cell_area_km2), n_cells)
        area_mode <- "grid_meta_scalar"
      } else {
        av <- rep(1.0, n_cells)
        area_mode <- "unit_default"
      }
    } else if (length(av) == 1L) {
      av <- rep(as.numeric(av), n_cells)
      area_mode <- "user_scalar"
    } else if (length(av) == n_cells) {
      av <- as.numeric(av)
      area_mode <- "user_vector"
    } else {
      stop(
        sprintf(
          "`cell_area_km2` length (%d) must be 1 or match `nrow(x)` (%d).",
          length(av),
          n_cells
        ),
        call. = FALSE
      )
    }
    if (any(!is.finite(av) | av <= 0)) {
      stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
    }

    return(structure(
      list(
        bits_raw = bits_raw,
        n_valid_cells = n_cells,
        n_species = n_sp,
        n_sp_words = as.integer((n_sp + 63L) %/% 64L),
        species = sp_nms,
        grid_meta = grid_meta,
        cell_area_km2 = as.numeric(av),
        source = list(
          type = "matrix",
          binary_policy = binary_policy,
          na_policy = na_policy,
          area_mode = area_mode
        )
      ),
      class = "biodiv_slice"
    ))
  }

  stop(
    "`x` must be an `esm_cube`, cube directory, `biodiv_slice`, `SpatRaster`, or binary matrix.",
    call. = FALSE
  )
}

.fb_cube_from_raster <- function(
  x,
  valid_cells,
  cell_area_km2,
  binary_policy,
  na_policy,
  keep_eligibility = FALSE
) {
  n_sp <- terra::nlyr(x)
  sp_nms <- names(x)
  if (is.null(sp_nms)) {
    sp_nms <- paste0("sp_", seq_len(n_sp))
  }
  .fb_check_taxa(sp_nms, n_sp)
  vals <- terra::values(x, mat = TRUE)
  nc_tot <- terra::ncell(x)
  if (is.null(valid_cells)) {
    has_any <- rowSums(!is.na(vals)) > 0L
    valid_cells <- if (any(has_any)) which(has_any) else seq_len(nrow(vals))
  } else {
    valid_cells <- .fb_validate_valid_cells(valid_cells, nc_tot)
  }
  sub_v <- vals[valid_cells, , drop = FALSE]
  imat <- .fb_binarize_matrix(
    sub_v,
    binary_policy = binary_policy,
    na_policy = na_policy,
    src_label = "x"
  )
  bits_raw <- pack_matrix_u64_cpp(imat)

  gm_info <- .fb_grid_metrics(
    x,
    valid_cells = valid_cells,
    cell_area_km2 = cell_area_km2,
    context = "SpatRaster `x`",
    compute_area = TRUE
  )
  av <- gm_info$area_km2
  area_mode <- gm_info$area_mode

  gm <- list(
    nrow = gm_info$H,
    ncol = gm_info$W,
    ext = gm_info$ext,
    crs = gm_info$crs,
    valid_cells = valid_cells,
    cell_area_km2 = as.numeric(av),
    cell_area_vec_km2 = as.numeric(av),
    mean_cell_area_km2 = mean(av, na.rm = TRUE),
    area_mode = area_mode
  )

  result <- structure(
    list(
      bits_raw = bits_raw,
      n_valid_cells = length(valid_cells),
      n_species = n_sp,
      n_sp_words = as.integer((n_sp + 63L) %/% 64L),
      species = sp_nms,
      grid_meta = gm,
      cell_area_km2 = as.numeric(av),
      source = list(
        type = "SpatRaster",
        binary_policy = binary_policy,
        na_policy = na_policy,
        area_mode = area_mode
      )
    ),
    class = "biodiv_slice"
  )
  if (keep_eligibility && anyNA(sub_v)) {
    eligible <- matrix(as.integer(!is.na(sub_v)), nrow(sub_v), ncol(sub_v))
    result$eligible_bits_raw <- pack_matrix_u64_cpp(eligible)
  }
  result
}

#' Unpack Selected Species From a `"biodiv_slice"` Back to a Binary Matrix
#'
#' @param slice A `"biodiv_slice"` object from [biodiv_as_cube()].
#' @param species Optional character vector of species names or 1-based integer
#'   indices (default `NULL` = all species).
#' @return An integer `0L`/`1L` matrix (`n_valid_cells x length(species)`).
#' @references
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @export
biodiv_unpack <- function(slice, species = NULL) {
  slice <- biodiv_as_cube(slice)
  sp_idx <- .fb_validate_species_indices(species, slice$species, arg_name = "species")
  m <- unpack_species_u64_cpp(
    slice$bits_raw,
    as.numeric(slice$n_valid_cells),
    slice$n_species,
    sp_idx
  )
  colnames(m) <- slice$species[sp_idx]
  m
}

#' Convert a Cell-Level Metric Vector or Data Frame Back to a `terra::SpatRaster`
#'
#' @param values Numeric/integer vector of length `n_valid_cells`, or a
#'   `data.frame`/matrix with `nrow == n_valid_cells`.
#' @param slice A `"biodiv_slice"` or `grid_meta` list supplying grid geometry
#'   and `valid_cells`.
#' @param layer_names Optional character vector of output layer names.
#'
#' @return A single- or multi-layer `terra::SpatRaster`.
#' @references
#' Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K. &
#' Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
#' 1.9-67. <https://doi.org/10.32614/CRAN.package.terra>.
#' @export
biodiv_to_raster <- function(values, slice, layer_names = NULL) {
  gm <- if (inherits(slice, "biodiv_slice")) slice$grid_meta else slice
  if (is.null(gm) || is.null(gm$valid_cells)) {
    stop("`slice` does not contain `grid_meta` with `valid_cells`.", call. = FALSE)
  }
  vc <- .fb_grid_ids(gm, NROW(values), dense = TRUE)
  tmpl <- .fb_template_from_meta(gm)
  nc <- terra::ncell(tmpl)

  if (is.data.frame(values) || is.matrix(values)) {
    df <- as.data.frame(values)
    nms <- if (!is.null(layer_names)) layer_names else names(df)
    lyrs <- lapply(seq_len(ncol(df)), function(j) {
      r <- terra::rast(tmpl)
      v <- rep(NA_real_, nc)
      v[vc] <- as.numeric(df[[j]])
      terra::values(r) <- v
      names(r) <- nms[j]
      r
    })
    return(terra::rast(lyrs))
  }

  r <- terra::rast(tmpl)
  v <- rep(NA_real_, nc)
  v[vc] <- as.numeric(values)
  terra::values(r) <- v
  names(r) <- if (!is.null(layer_names)) layer_names[1L] else "value"
  r
}

#' @export
print.biodiv_slice <- function(x, ...) {
  cat(sprintf(
    "<biodiv_slice> %d valid cells x %d species (%d u64 words/cell) | source='%s'\n",
    x$n_valid_cells,
    x$n_species,
    x$n_sp_words,
    x$source$type
  ))
  invisible(x)
}
