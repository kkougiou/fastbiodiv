#' @section Reproducibility evidence:
#' Compiled C++17 / OpenMP kernels were verified on Windows x86-64 (GCC 14.3.0)
#' to produce identical numerical outputs across requested OpenMP thread counts
#' (1, 2, and 8) on the package test fixtures. Cross-platform bit-identity
#' across distinct compilers and CPU architectures is not assumed.
#' @keywords internal
"_PACKAGE"

#' @useDynLib fastbiodiv, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

.fb_env_truthy <- function(val) {
  v <- tolower(trimws(val))
  nzchar(v) && !(v %in% c("false", "0", "no", "off", "f"))
}

.fb_is_psock_worker <- function() {
  if (.fb_env_truthy(Sys.getenv("ESMVERSE_PSOCK_WORKER", ""))) {
    return(TRUE)
  }
  args <- commandArgs(trailingOnly = FALSE)
  any(grepl("RSOCK|^MASTER=", args))
}

# Internal CRAN-safe OpenMP thread resolver:
# 1. Auto-clamps to 1L inside PSOCK workers to avoid W x T oversubscription.
# 2. Caps at <= 2L under _R_CHECK_LIMIT_CORES_ unless NOT_CRAN == "true".
.fb_resolve_threads <- function(n_threads = 1L) {
  if (!is.numeric(n_threads) || length(n_threads) != 1L || !is.finite(n_threads) ||
      n_threads < 1 || n_threads != floor(n_threads)) {
    stop("`n_threads` must be a single positive integer.", call. = FALSE)
  }
  nt <- as.integer(n_threads)
  if (.fb_is_psock_worker()) {
    return(1L)
  }
  if (.fb_env_truthy(Sys.getenv("_R_CHECK_LIMIT_CORES_", "")) &&
      !identical(Sys.getenv("NOT_CRAN"), "true")) {
    nt <- min(nt, 2L)
  }
  nt
}

.fb_validate_ram_budget_mb <- function(ram_budget_mb) {
  if (is.null(ram_budget_mb)) return(0.0)
  if (!is.numeric(ram_budget_mb) || length(ram_budget_mb) != 1L ||
      !is.finite(ram_budget_mb) || ram_budget_mb <= 0) {
    stop("`ram_budget_mb` must be NULL or a single finite positive numeric value (in MiB).",
         call. = FALSE)
  }
  as.numeric(ram_budget_mb)
}

#' Check OpenMP Support in `fastbiodiv`
#'
#' @return Logical scalar indicating whether OpenMP multithreading is compiled in.
#' @references
#' Dagum, L. & Menon, R. (1998). OpenMP: An industry standard API for shared-memory
#' programming. *IEEE Computational Science and Engineering*, 5(1), 46-55.
#' <https://doi.org/10.1109/99.660313>.
#'
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @keywords internal
fastbiodiv_has_openmp <- function() {
  fastbiodiv_has_openmp_cpp()
}

#' Report Runtime SIMD and OpenMP Capabilities of `fastbiodiv`
#'
#' Queries compiled OpenMP availability and runtime CPUID instruction-set flags
#' (`avx2`, `fma`, `popcnt`, `bmi2`, `simd_dispatch`).
#'
#' @return Named logical vector of runtime CPU/OpenMP capabilities.
#' @references
#' Dagum, L. & Menon, R. (1998). OpenMP: An industry standard API for shared-memory
#' programming. *IEEE Computational Science and Engineering*, 5(1), 46-55.
#' <https://doi.org/10.1109/99.660313>.
#'
#' Eddelbuettel, D. & François, R. (2011). Rcpp: Seamless R and C++ integration.
#' *Journal of Statistical Software*, 40(8), 1-18.
#' <https://doi.org/10.18637/jss.v040.i08>.
#' @keywords internal
fastbiodiv_simd_info <- function() {
  fastbiodiv_simd_info_cpp()
}
