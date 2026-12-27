# Internal helper: extract numeric target richness vector from vector, 1-col data.frame, or 1-col matrix
.fb_extract_sr_numeric <- function(sr, n_sites) {
  if (inherits(sr, "SpatRaster")) {
    stop("`sr` can only be a `terra::SpatRaster` when `proba` is also a `terra::SpatRaster`.",
         call. = FALSE)
  }
  if (is.data.frame(sr)) {
    if (ncol(sr) != 1L) {
      stop("When `sr` is a data.frame, it must have exactly 1 column.", call. = FALSE)
    }
    sr <- sr[[1L]]
  } else if (is.matrix(sr)) {
    if (ncol(sr) != 1L) {
      stop("When `sr` is a matrix, it must have exactly 1 column.", call. = FALSE)
    }
    sr <- as.vector(sr)
  }
  if (!is.numeric(sr) && !is.logical(sr)) {
    stop("`sr` must be a numeric/integer vector (or single-layer SpatRaster for raster inputs).",
         call. = FALSE)
  }
  sr_num <- as.numeric(sr)
  if (length(sr_num) == 1L && n_sites > 1L) {
    sr_num <- rep(sr_num, n_sites)
  } else if (length(sr_num) != n_sites) {
    stop(sprintf(
      "`sr` length (%d) must be 1 or match the number of sites (%d).",
      length(sr_num), n_sites
    ), call. = FALSE)
  }
  sr_num
}

# Internal helper: round and clamp finite richness values to [0, n_sp], preserving NA/NaN as NA_integer_
.fb_normalize_target_sr <- function(sr_num, n_sp, arg_name = "sr") {
  if (any(is.infinite(sr_num))) {
    stop(sprintf("`%s` must not contain infinite values (`Inf`/`-Inf`).", arg_name),
         call. = FALSE)
  }
  out <- rep(NA_integer_, length(sr_num))
  ok <- !is.na(sr_num)
  if (any(ok)) {
    r <- round(sr_num[ok])
    r[r < 0] <- 0
    r[r > n_sp] <- n_sp
    out[ok] <- as.integer(r)
  }
  out
}

#' C++17 OpenMP SESAM Probability Ranking Rule (`biodiv_sesam_prr`)
#'
#' Applies the Spatially Explicit Species Assemblage Modelling (SESAM)
#' Probability Ranking Rule (PRR; D'Amen et al. 2015) to convert continuous
#' species occurrence probabilities or habitat suitabilities into binary
#' presence-absence community predictions constrained by per-site species
#' richness (`sr`). Provides a compiled C++17 + OpenMP engine matching
#' `ecospat::ecospat.SESAM.prr()` on complete rows with positive in-range
#' target richness (`1 <= round(sr) < n_species`) and tie-free cutoff
#' probabilities, while adding \eqn{O(S)} partial-sort thresholding
#' (`std::nth_element`), explicit edge-case handling (`sr = 0`,
#' `sr >= n_species`, `NA` masking), native `Matrix::dgCMatrix` and chunked
#' `terra::SpatRaster` support, deterministic seeded tie-breaking without
#' touching R's `.Random.seed`, and bit-identical single- versus multi-threaded
#' execution.
#'
#' @param proba Species occurrence probabilities or habitat suitabilities for
#'   sites (rows/cells) by species (columns/layers). Accepts:
#'   - a numeric `matrix` or `data.frame` (`n_sites x n_species`),
#'   - a sparse `Matrix::dgCMatrix` (`n_sites x n_species`), or
#'   - a multi-layer `terra::SpatRaster` stack (one layer per species).
#' @param sr Optional target species richness per site. Accepts `NULL`
#'   (default, computing `round(rowSums(proba, na.rm = TRUE))` to match
#'   `ecospat::ecospat.SESAM.prr()`), a numeric/integer vector of length
#'   `nrow(proba)` (or a scalar recycled across all sites, or a 1-column
#'   `data.frame`), or a single-layer `terra::SpatRaster` aligned to `proba`
#'   when `proba` is a `SpatRaster`. Finite values are rounded via R's
#'   `round()` and clamped to `[0, n_finite_species]` per site; `NA`/`NaN`
#'   entries yield all-`NA` output rows.
#' @param tie_breaking Tie-breaking rule when multiple species share the exact
#'   `k`-th highest probability threshold and fewer than all tied species are
#'   needed to reach target richness `k`:
#'   - `"random"` (default): always retains every species strictly above the
#'     `k`-th probability cutoff and selects only the remaining needed subset
#'     uniformly without replacement among species tied at the cutoff using a
#'     deterministic per-row C++ `splitmix64` PRNG seeded by `seed` and the
#'     global site index (never modifies R's `.Random.seed` and is bit-identical
#'     across thread counts and raster chunks). Note that this differs from
#'     `ecospat::ecospat.SESAM.prr()`'s tie-handling rule (which can drop
#'     above-threshold species on tied rows and drops zero-richness indices), so
#'     numerical agreement with `ecospat` applies strictly to positive in-range
#'     tie-free cutoffs.
#'   - `"first"`: selects the first required tied columns in ascending column
#'     order.
#'   - `"all"`: retains all species tied at the threshold probability (realised
#'     richness may exceed `round(sr)` on tied sites).
#' @param seed Single finite numeric/integer seed used by the internal C++
#'   `splitmix64` tie-breaker when `tie_breaking = "random"` (default `1L`).
#'   Does not read, create, or modify `.Random.seed`.
#' @param n_threads Single positive integer specifying OpenMP thread count
#'   (default `1L`). Automatically capped to `1L` on small inputs
#'   (`n_sites < 1024`) to avoid parallel dispatch overhead; `n_threads = 1L`
#'   and `n_threads > 1L` produce bit-identical results.
#' @param return_sparse Logical scalar (default `FALSE`). For `matrix`,
#'   `data.frame`, or `Matrix::dgCMatrix` inputs, if `TRUE` returns a sparse
#'   `Matrix::dgCMatrix` (requires the `Matrix` package) instead of an integer
#'   `matrix`. Not supported when `proba` is a `terra::SpatRaster`.
#'
#' @details
#' For each site \eqn{i} with rounded target richness \eqn{k = \mathrm{round}(\mathrm{sr}_i)}:
#' - If \eqn{k} is `NA` or every species probability in site \eqn{i} is `NA`,
#'   all species entries in row \eqn{i} are returned as `NA`.
#' - Otherwise, any individual `NA` species cells in row \eqn{i} are preserved
#'   as `NA`, and ranking operates strictly on the \eqn{n_{\mathrm{fin}}} finite
#'   species in that row with \eqn{k} clamped to \eqn{[0, n_{\mathrm{fin}}]}.
#' - If \eqn{k \le 0}, all finite entries become `0L`. If \eqn{k \ge n_{\mathrm{fin}}},
#'   all finite entries become `1L`.
#' - If \eqn{0 < k < n_{\mathrm{fin}}}, the \eqn{k}-th largest finite probability
#'   \eqn{\tau_i} is located in expected linear \eqn{O(S)} time using
#'   `std::nth_element`. Species with \eqn{p_{ij} > \tau_i} receive `1L`,
#'   species with \eqn{p_{ij} < \tau_i} receive `0L`, and species tied at
#'   \eqn{p_{ij} = \tau_i} are resolved according to `tie_breaking`.
#'
#' For `terra::SpatRaster` inputs, raster rows are processed in bounded chunks
#' via `terra::readStart()` / `terra::writeStart()`, passing each chunk's exact
#' global cell offset into the C++ PRNG so chunked outputs remain bit-identical
#' to in-memory matrix outputs while preserving CRS, extent, resolution, layer
#' names, and `NA` masks.
#'
#' @return
#' - For `matrix`, `data.frame`, or `Matrix::dgCMatrix` input with
#'   `return_sparse = FALSE`: an `integer` matrix (`0L`, `1L`, `NA_integer_`)
#'   with identical dimensions, `rownames`, and `colnames`.
#' - For `matrix`, `data.frame`, or `Matrix::dgCMatrix` input with
#'   `return_sparse = TRUE`: a `Matrix::dgCMatrix` preserving `dimnames`.
#' - For `terra::SpatRaster` input: a binary `terra::SpatRaster` stack with
#'   identical geometry, CRS, layer names, and `NA` mask. All matrix,
#'   `dgCMatrix`, and `SpatRaster` returns attach deterministic
#'   `esmverse_meta_v1` metadata for `esmverse::esmverse_cite()`.
#'
#' @references
#' D'Amen, M., Dubuis, A., Fernandes, R. F., Pottier, J., Pellissier, L. &
#' Guisan, A. (2015). Using species richness and functional traits predictions
#' to constrain assemblage predictions from stacked species distribution models.
#' *Journal of Biogeography*, 42(7), 1255-1266.
#' <https://doi.org/10.1111/jbi.12485>.
#'
#' Guisan, A. & Rahbek, C. (2011). SESAM - a new framework integrating
#' macroecological and species distribution models for predicting spatio-temporal
#' patterns of species assemblages. *Journal of Biogeography*, 38(8), 1433-1444.
#' <https://doi.org/10.1111/j.1365-2699.2011.02550.x>.
#'
#' Di Cola, V., Broennimann, O., Petitpierre, B., Breiner, F. T., D'Amen, M.,
#' Randin, C., Engler, R., Pottier, J., Pio, D., Dubuis, A., Pellissier, L.,
#' Mateo, R. G., Hordijk, W., Salamin, N. & Guisan, A. (2017). ecospat: an R
#' package to support spatial analyses and modeling of species niches and
#' distributions. *Ecography*, 40(6), 774-787.
#' <https://doi.org/10.1111/ecog.02671>.
#'
#' @examples
#' # 1. Matrix input with automatic expected richness (sr = NULL)
#' proba <- matrix(
#'   c(0.85, 0.20, 0.70, 0.10,
#'     0.60, 0.50, 0.40, 0.10,
#'     0.30, 0.50, 0.15, 0.10,
#'     0.15, 0.10, 0.05, 0.05),
#'   nrow = 4L, ncol = 4L,
#'   dimnames = list(paste0("site", 1:4), paste0("sp", 1:4))
#' )
#' pa_auto <- biodiv_sesam_prr(proba)
#' rowSums(pa_auto)
#'
#' # 2. Explicit target species richness and deterministic tie-breaking
#' pa_fixed <- biodiv_sesam_prr(proba, sr = c(2, 2, 1, 0),
#'                              tie_breaking = "random", seed = 42L)
#' rowSums(pa_fixed)
#'
#' \donttest{
#' # 3. Multi-layer terra::SpatRaster stack (2x2 miniature grid)
#' r <- terra::rast(nrows = 2L, ncols = 2L, nlyrs = 2L,
#'                  xmin = 0, xmax = 2, ymin = 0, ymax = 2)
#' names(r) <- c("sp1", "sp2")
#' terra::values(r) <- cbind(c(NA, 0.8, 0.2, 0.9), c(NA, 0.6, 0.7, 0.4))
#' r_pa <- biodiv_sesam_prr(r)
#' names(r_pa)
#' }
#' @export
biodiv_sesam_prr <- function(proba,
                             sr = NULL,
                             tie_breaking = c("random", "first", "all"),
                             seed = 1L,
                             n_threads = 1L,
                             return_sparse = FALSE) {
  tie_breaking <- match.arg(tie_breaking)
  tie_mode <- switch(tie_breaking, random = 0L, first = 1L, all = 2L)

  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || abs(seed) > 9007199254740992) {
    stop("`seed` must be a single finite numeric/integer scalar within exact 53-bit integer range.",
         call. = FALSE)
  }
  seed_d <- as.numeric(seed)

  nt <- .fb_resolve_threads(n_threads)

  if (!is.logical(return_sparse) || length(return_sparse) != 1L || is.na(return_sparse)) {
    stop("`return_sparse` must be a single non-NA logical value (`TRUE` or `FALSE`).",
         call. = FALSE)
  }

  attach_prr_meta <- function(obj) {
    meta_prr <- .fb_make_meta(
      function_name = "biodiv_sesam_prr",
      n_trees = 0L,
      n_threads = NA_integer_,
      seed = as.integer(if (abs(seed_d) <= .Machine$integer.max) seed_d else NA_integer_),
      extra = list(tie_breaking = tie_breaking)
    )
    meta_prr$timestamp_utc <- NA_character_
    attr(obj, "esmverse_meta") <- meta_prr
    obj
  }

  # 1. terra::SpatRaster stack branch (bounded row-chunked streaming)
  if (inherits(proba, "SpatRaster")) {
    if (isTRUE(return_sparse)) {
      stop("`return_sparse = TRUE` is not supported when `proba` is a `terra::SpatRaster`.",
           call. = FALSE)
    }
    n_sp <- terra::nlyr(proba)
    if (n_sp < 1L) {
      stop("`proba` SpatRaster must have at least one layer.", call. = FALSE)
    }
    nr <- terra::nrow(proba)
    nc <- terra::ncol(proba)
    n_cells <- terra::ncell(proba)
    lyr_names <- names(proba)

    sr_mode <- "auto"
    sr_int <- NULL
    if (!is.null(sr)) {
      if (inherits(sr, "SpatRaster")) {
        if (terra::nlyr(sr) != 1L) {
          stop("When `sr` is a `terra::SpatRaster`, it must have exactly 1 layer.", call. = FALSE)
        }
        if (!isTRUE(terra::compareGeom(proba[[1L]], sr, stopOnError = FALSE))) {
          stop("Spatial geometry of `sr` does not match `proba`.", call. = FALSE)
        }
        sr_mode <- "raster"
      } else {
        sr_num <- .fb_extract_sr_numeric(sr, n_cells)
        sr_int <- .fb_normalize_target_sr(sr_num, n_sp, arg_name = "sr")
        sr_mode <- "vector"
      }
    }

    chunk_rows <- max(1L, min(nr, as.integer(floor(1e6 / max(1, as.numeric(nc) * as.numeric(n_sp))))))
    out_r <- terra::rast(proba)

    terra::readStart(proba)
    on.exit(try(terra::readStop(proba), silent = TRUE), add = TRUE)
    if (identical(sr_mode, "raster")) {
      terra::readStart(sr)
      on.exit(try(terra::readStop(sr), silent = TRUE), add = TRUE)
    }

    write_open <- FALSE
    terra::writeStart(out_r, filename = "", overwrite = TRUE)
    write_open <- TRUE
    on.exit(if (write_open) try(terra::writeStop(out_r), silent = TRUE), add = TRUE)

    row_starts <- seq.int(1L, nr, by = chunk_rows)
    for (r0 in row_starts) {
      nr_b <- min(chunk_rows, nr - r0 + 1L)
      blk_mat <- terra::readValues(proba, row = r0, nrows = nr_b, mat = TRUE)
      if (!is.matrix(blk_mat)) {
        blk_mat <- matrix(blk_mat, nrow = nr_b * nc, ncol = n_sp)
      }
      if (typeof(blk_mat) != "double") {
        storage.mode(blk_mat) <- "double"
      }

      if (identical(sr_mode, "auto")) {
        sr_raw <- rowSums(blk_mat, na.rm = TRUE)
        if (any(is.infinite(sr_raw))) {
          stop("`proba` must not contain infinite values (`Inf`/`-Inf`).", call. = FALSE)
        }
        blk_sr <- .fb_normalize_target_sr(sr_raw, n_sp, arg_name = "proba")
      } else if (identical(sr_mode, "raster")) {
        sr_raw <- as.numeric(terra::readValues(sr, row = r0, nrows = nr_b, mat = FALSE))
        blk_sr <- .fb_normalize_target_sr(sr_raw, n_sp, arg_name = "sr")
      } else {
        c_start <- (r0 - 1L) * nc + 1L
        c_end <- (r0 + nr_b - 1L) * nc
        blk_sr <- sr_int[c_start:c_end]
      }

      row_off <- as.numeric(r0 - 1L) * as.numeric(nc)
      out_blk <- sesam_prr_cpp(blk_mat, blk_sr, tie_mode, seed_d, nt, row_off)
      terra::writeValues(out_r, out_blk, r0, nr_b)
    }

    out_r <- terra::writeStop(out_r)
    write_open <- FALSE
    names(out_r) <- lyr_names
    return(attach_prr_meta(out_r))
  }

  if (isTRUE(return_sparse) && !requireNamespace("Matrix", quietly = TRUE)) {
    stop("Package 'Matrix' is required when `return_sparse = TRUE`.", call. = FALSE)
  }

  # 2. Native Matrix::dgCMatrix branch
  if (inherits(proba, "dgCMatrix")) {
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      stop("Package 'Matrix' is required to process `dgCMatrix` inputs.", call. = FALSE)
    }
    n_sites <- nrow(proba)
    n_sp <- ncol(proba)
    dn <- dimnames(proba)

    if (is.null(sr)) {
      sr_raw <- as.numeric(Matrix::rowSums(proba, na.rm = TRUE))
      if (any(is.infinite(sr_raw))) {
        stop("`proba` must not contain infinite values (`Inf`/`-Inf`).", call. = FALSE)
      }
      target_sr <- .fb_normalize_target_sr(sr_raw, n_sp, arg_name = "proba")
    } else {
      sr_num <- .fb_extract_sr_numeric(sr, n_sites)
      target_sr <- .fb_normalize_target_sr(sr_num, n_sp, arg_name = "sr")
    }

    tr <- sesam_prr_sparse_cpp(
      p = proba@p,
      row_idx = proba@i,
      x = proba@x,
      n_sites = n_sites,
      n_species = n_sp,
      target_sr = target_sr,
      tie_mode = tie_mode,
      seed = seed_d,
      n_threads = nt,
      row_offset = 0.0
    )

    if (isTRUE(return_sparse)) {
      dn_sp <- if (is.null(dn)) list(NULL, NULL) else dn
      return(attach_prr_meta(Matrix::sparseMatrix(
        i = tr$i,
        j = tr$j,
        x = tr$x,
        dims = c(n_sites, n_sp),
        dimnames = dn_sp
      )))
    }

    out_mat <- matrix(0L, nrow = n_sites, ncol = n_sp, dimnames = dn)
    if (length(tr$i) > 0L) {
      out_mat[cbind(tr$i, tr$j)] <- as.integer(tr$x)
    }
    return(attach_prr_meta(out_mat))
  }

  # 3. Dense matrix, data.frame, or other Matrix subclass branch
  if (is.data.frame(proba)) {
    if (ncol(proba) > 0L &&
        !all(vapply(proba, function(col) is.numeric(col) || is.logical(col), logical(1L)))) {
      stop("All columns of `proba` data.frame must be numeric.", call. = FALSE)
    }
    dn <- list(rownames(proba), colnames(proba))
    mat <- as.matrix(proba)
    storage.mode(mat) <- "double"
    dimnames(mat) <- dn
  } else if (is.matrix(proba)) {
    if (!is.numeric(proba) && !is.logical(proba)) {
      stop("`proba` matrix must be numeric.", call. = FALSE)
    }
    dn <- dimnames(proba)
    mat <- proba
    if (typeof(mat) != "double") {
      storage.mode(mat) <- "double"
    }
    dimnames(mat) <- dn
  } else if (inherits(proba, "Matrix")) {
    dn <- dimnames(proba)
    mat <- as.matrix(proba)
    if (!is.numeric(mat) && !is.logical(mat)) {
      stop("`proba` Matrix must be numeric.", call. = FALSE)
    }
    storage.mode(mat) <- "double"
    dimnames(mat) <- dn
  } else {
    stop("`proba` must be a numeric matrix, data.frame, Matrix::dgCMatrix, or terra::SpatRaster.",
         call. = FALSE)
  }

  n_sites <- nrow(mat)
  n_sp <- ncol(mat)
  dn <- dimnames(mat)

  if (is.null(sr)) {
    sr_raw <- rowSums(mat, na.rm = TRUE)
    if (any(is.infinite(sr_raw))) {
      stop("`proba` must not contain infinite values (`Inf`/`-Inf`).", call. = FALSE)
    }
    target_sr <- .fb_normalize_target_sr(sr_raw, n_sp, arg_name = "proba")
  } else {
    sr_num <- .fb_extract_sr_numeric(sr, n_sites)
    target_sr <- .fb_normalize_target_sr(sr_num, n_sp, arg_name = "sr")
  }

  out_mat <- sesam_prr_cpp(mat, target_sr, tie_mode, seed_d, nt, 0.0)
  dimnames(out_mat) <- dn

  if (isTRUE(return_sparse)) {
    dn_sp <- if (is.null(dn)) list(NULL, NULL) else dn
    nz <- which(is.na(out_mat) | out_mat != 0L, arr.ind = TRUE)
    if (nrow(nz) == 0L) {
      return(attach_prr_meta(Matrix::sparseMatrix(
        i = integer(0),
        j = integer(0),
        x = numeric(0),
        dims = c(n_sites, n_sp),
        dimnames = dn_sp
      )))
    }
    return(attach_prr_meta(Matrix::sparseMatrix(
      i = nz[, 1L],
      j = nz[, 2L],
      x = as.numeric(out_mat[nz]),
      dims = c(n_sites, n_sp),
      dimnames = dn_sp
    )))
  }

  attach_prr_meta(out_mat)
}
