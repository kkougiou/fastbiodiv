#include <Rcpp.h>
#include "fb_omp_guard.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fb_sesam {

static inline uint64_t splitmix64_next(uint64_t& state) noexcept {
  uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static inline uint64_t sm64_below(uint64_t& state, uint64_t bound) noexcept {
  if (bound <= 1ULL) return 0ULL;
  const uint64_t threshold = (-bound) % bound;
  for (;;) {
    const uint64_t r = splitmix64_next(state);
    if (r >= threshold) return r % bound;
  }
}

static inline void sesam_prr_row_dense(const double* row_p,
                                       int S,
                                       int k,
                                       int tie_mode,
                                       uint64_t seed_u64,
                                       uint64_t global_row,
                                       int* out_row,
                                       std::vector<double>& fin_vals,
                                       std::vector<int>& tied_cols) {
  if (k == NA_INTEGER) {
    for (int j = 0; j < S; ++j) out_row[j] = NA_INTEGER;
    return;
  }

  fin_vals.clear();
  for (int j = 0; j < S; ++j) {
    const double v = row_p[j];
    if (std::isfinite(v)) fin_vals.push_back(v);
  }
  const int n_finite = static_cast<int>(fin_vals.size());

  if (n_finite == 0) {
    for (int j = 0; j < S; ++j) out_row[j] = NA_INTEGER;
    return;
  }

  if (k <= 0) {
    for (int j = 0; j < S; ++j) {
      out_row[j] = std::isfinite(row_p[j]) ? 0 : NA_INTEGER;
    }
    return;
  }

  if (k >= n_finite) {
    for (int j = 0; j < S; ++j) {
      out_row[j] = std::isfinite(row_p[j]) ? 1 : NA_INTEGER;
    }
    return;
  }

  // O(S) partial selection of the k-th largest finite probability
  std::nth_element(fin_vals.begin(),
                   fin_vals.begin() + (k - 1),
                   fin_vals.end(),
                   std::greater<double>());
  const double thr = fin_vals[static_cast<size_t>(k - 1)];

  int n_above = 0;
  tied_cols.clear();
  for (int j = 0; j < S; ++j) {
    const double v = row_p[j];
    if (!std::isfinite(v)) {
      out_row[j] = NA_INTEGER;
    } else if (v > thr) {
      out_row[j] = 1;
      ++n_above;
    } else if (v < thr) {
      out_row[j] = 0;
    } else {
      out_row[j] = 0;
      tied_cols.push_back(j);
    }
  }

  const int need = k - n_above;
  const int n_tied = static_cast<int>(tied_cols.size());
  if (need <= 0 || n_tied == 0) return;

  if (need >= n_tied || tie_mode == 2) {
    for (int t = 0; t < n_tied; ++t) {
      out_row[tied_cols[static_cast<size_t>(t)]] = 1;
    }
  } else if (tie_mode == 1) {
    for (int t = 0; t < need; ++t) {
      out_row[tied_cols[static_cast<size_t>(t)]] = 1;
    }
  } else {
    uint64_t st = seed_u64 ^ (global_row * 0x9E3779B97F4A7C15ULL);
    for (int t = 0; t < need; ++t) {
      const int rem = n_tied - t;
      const int pick = t + static_cast<int>(sm64_below(st, static_cast<uint64_t>(rem)));
      std::swap(tied_cols[static_cast<size_t>(t)], tied_cols[static_cast<size_t>(pick)]);
      out_row[tied_cols[static_cast<size_t>(t)]] = 1;
    }
  }
}

} // namespace fb_sesam

// [[Rcpp::export(rng = false)]]
IntegerMatrix sesam_prr_cpp(const NumericMatrix& proba,
                            const IntegerVector& target_sr,
                            int tie_mode,
                            double seed,
                            int n_threads,
                            double row_offset = 0.0) {
  const int n_sites = proba.nrow();
  const int n_species = proba.ncol();

  if (target_sr.size() != n_sites) {
    Rcpp::stop("`target_sr` length must match `nrow(proba)`.");
  }
  if (tie_mode < 0 || tie_mode > 2) {
    Rcpp::stop("`tie_mode` must be 0 ('random'), 1 ('first'), or 2 ('all').");
  }
  if (!std::isfinite(seed)) {
    Rcpp::stop("`seed` must be a finite numeric scalar.");
  }
  if (!std::isfinite(row_offset) || row_offset < 0.0) {
    Rcpp::stop("`row_offset` must be a finite non-negative scalar.");
  }

  IntegerMatrix out(n_sites, n_species);
  if (n_sites == 0 || n_species == 0) {
    return out;
  }

  const double* p_ptr = REAL(proba);
  const int* sr_ptr = INTEGER(target_sr);
  int* out_ptr = INTEGER(out);

  const R_xlen_t total_len = static_cast<R_xlen_t>(n_sites) * static_cast<R_xlen_t>(n_species);
  for (R_xlen_t idx = 0; idx < total_len; ++idx) {
    if (std::isinf(p_ptr[idx])) {
      Rcpp::stop("`proba` must not contain infinite values (`Inf`/`-Inf`).");
    }
  }

  const uint64_t seed_u64 = static_cast<uint64_t>(static_cast<int64_t>(seed));
  const uint64_t row_off_u64 = static_cast<uint64_t>(row_offset);
  const size_t n_sites_sz = static_cast<size_t>(n_sites);
  const size_t n_sp_sz = static_cast<size_t>(n_species);

  const int B = std::max(1, std::min(64, 4096 / std::max(1, n_species)));
  const int n_blocks = (n_sites + B - 1) / B;

#ifdef _OPENMP
  const int eff_threads = (n_threads > 1 && n_sites >= 1024)
                            ? std::min(n_threads, omp_get_max_threads())
                            : 1;
#else
  (void)n_threads;
#endif

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel if(eff_threads > 1) num_threads(eff_threads)
#endif
  {
    bool local_ok = true;
    std::vector<double> tile_in;
    std::vector<int> tile_out;
    std::vector<double> fin_vals;
    std::vector<int> tied_cols;
    try {
      tile_in.resize(static_cast<size_t>(B) * n_sp_sz);
      tile_out.resize(static_cast<size_t>(B) * n_sp_sz);
      fin_vals.reserve(n_sp_sz);
      tied_cols.reserve(n_sp_sz);
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int blk = 0; blk < n_blocks; ++blk) {
      if (!local_ok || omp_err.has_error()) continue;
      try {
        const int i0 = blk * B;
        const int len = std::min(B, n_sites - i0);

        for (int j = 0; j < n_species; ++j) {
          const double* col_p = p_ptr + static_cast<size_t>(j) * n_sites_sz + static_cast<size_t>(i0);
          for (int b = 0; b < len; ++b) {
            tile_in[static_cast<size_t>(b) * n_sp_sz + static_cast<size_t>(j)] = col_p[b];
          }
        }

        for (int b = 0; b < len; ++b) {
          const int i = i0 + b;
          fb_sesam::sesam_prr_row_dense(
            tile_in.data() + static_cast<size_t>(b) * n_sp_sz,
            n_species,
            sr_ptr[i],
            tie_mode,
            seed_u64,
            row_off_u64 + static_cast<uint64_t>(i),
            tile_out.data() + static_cast<size_t>(b) * n_sp_sz,
            fin_vals,
            tied_cols
          );
        }

        for (int j = 0; j < n_species; ++j) {
          int* col_out = out_ptr + static_cast<size_t>(j) * n_sites_sz + static_cast<size_t>(i0);
          for (int b = 0; b < len; ++b) {
            col_out[b] = tile_out[static_cast<size_t>(b) * n_sp_sz + static_cast<size_t>(j)];
          }
        }
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  return out;
}

// [[Rcpp::export(rng = false)]]
List sesam_prr_sparse_cpp(const IntegerVector& p,
                          const IntegerVector& row_idx,
                          const NumericVector& x,
                          int n_sites,
                          int n_species,
                          const IntegerVector& target_sr,
                          int tie_mode,
                          double seed,
                          int n_threads,
                          double row_offset = 0.0) {
  if (n_sites < 0 || n_species < 0) {
    Rcpp::stop("`n_sites` and `n_species` must be non-negative.");
  }
  if (target_sr.size() != n_sites) {
    Rcpp::stop("`target_sr` length must match `n_sites`.");
  }
  if (p.size() != n_species + 1) {
    Rcpp::stop("Invalid `dgCMatrix` column pointer `p` length.");
  }
  if (row_idx.size() != x.size()) {
    Rcpp::stop("Invalid `dgCMatrix`: `i` and `x` lengths differ.");
  }
  if (tie_mode < 0 || tie_mode > 2) {
    Rcpp::stop("`tie_mode` must be 0 ('random'), 1 ('first'), or 2 ('all').");
  }
  if (!std::isfinite(seed)) {
    Rcpp::stop("`seed` must be a finite numeric scalar.");
  }
  if (!std::isfinite(row_offset) || row_offset < 0.0) {
    Rcpp::stop("`row_offset` must be a finite non-negative scalar.");
  }

  const int nnz = static_cast<int>(x.size());
  const int* p_ptr = INTEGER(p);
  const int* ri_ptr = INTEGER(row_idx);
  const double* x_ptr = REAL(x);
  const int* sr_ptr = INTEGER(target_sr);

  if (p_ptr[0] != 0 || p_ptr[n_species] != nnz) {
    Rcpp::stop("Invalid `dgCMatrix` column pointers.");
  }
  for (int j = 0; j < n_species; ++j) {
    const int c0 = p_ptr[j];
    const int c1 = p_ptr[j + 1];
    if (c0 < 0 || c1 < c0 || c1 > nnz) {
      Rcpp::stop("Invalid `dgCMatrix` column pointer ordering.");
    }
    int prev_r = -1;
    for (int idx = c0; idx < c1; ++idx) {
      const int r = ri_ptr[idx];
      if (r < 0 || r >= n_sites) {
        Rcpp::stop("`dgCMatrix` row index out of bounds.");
      }
      if (r <= prev_r) {
        Rcpp::stop("`dgCMatrix` row indices must be strictly increasing within each column.");
      }
      prev_r = r;
      if (std::isinf(x_ptr[idx])) {
        Rcpp::stop("`proba` must not contain infinite values (`Inf`/`-Inf`).");
      }
    }
  }

  if (n_sites == 0 || n_species == 0) {
    return List::create(
      _["i"] = IntegerVector(0),
      _["j"] = IntegerVector(0),
      _["x"] = NumericVector(0)
    );
  }

  // Build CSR representation preserving strictly ascending column indices per row
  std::vector<int> row_ptr(static_cast<size_t>(n_sites) + 1, 0);
  for (int idx = 0; idx < nnz; ++idx) {
    row_ptr[static_cast<size_t>(ri_ptr[idx]) + 1] += 1;
  }
  for (int i = 0; i < n_sites; ++i) {
    row_ptr[static_cast<size_t>(i) + 1] += row_ptr[static_cast<size_t>(i)];
  }

  std::vector<int> cursor(row_ptr.begin(), row_ptr.begin() + n_sites);
  std::vector<int> csr_col(static_cast<size_t>(nnz));
  std::vector<double> csr_val(static_cast<size_t>(nnz));
  for (int j = 0; j < n_species; ++j) {
    for (int idx = p_ptr[j]; idx < p_ptr[j + 1]; ++idx) {
      const int r = ri_ptr[idx];
      const int pos = cursor[static_cast<size_t>(r)]++;
      csr_col[static_cast<size_t>(pos)] = j;
      csr_val[static_cast<size_t>(pos)] = x_ptr[idx];
    }
  }

  const uint64_t seed_u64 = static_cast<uint64_t>(static_cast<int64_t>(seed));
  const uint64_t row_off_u64 = static_cast<uint64_t>(row_offset);

#ifdef _OPENMP
  const int eff_threads = (n_threads > 1 && n_sites >= 1024)
                            ? std::min(n_threads, omp_get_max_threads())
                            : 1;
#else
  (void)n_threads;
  const int eff_threads = 1;
#endif

  std::vector<std::vector<int>> t_i(static_cast<size_t>(eff_threads));
  std::vector<std::vector<int>> t_j(static_cast<size_t>(eff_threads));
  std::vector<std::vector<double>> t_x(static_cast<size_t>(eff_threads));

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel if(eff_threads > 1) num_threads(eff_threads)
#endif
  {
    try {
#ifdef _OPENMP
      const int actual_threads = omp_get_num_threads();
      const int tid = omp_get_thread_num();
#else
      const int actual_threads = 1;
      const int tid = 0;
#endif
      const int r_start = static_cast<int>((static_cast<int64_t>(n_sites) * tid) / actual_threads);
      const int r_end = static_cast<int>((static_cast<int64_t>(n_sites) * (tid + 1)) / actual_threads);

      auto& li = t_i[static_cast<size_t>(tid)];
      auto& lj = t_j[static_cast<size_t>(tid)];
      auto& lx = t_x[static_cast<size_t>(tid)];

      std::vector<double> pos_vals;
      std::vector<int> tied_cols;
      std::vector<double> dense_row;
      std::vector<int> dense_out;
      std::vector<double> fin_vals;

      for (int i = r_start; i < r_end; ++i) {
        if (omp_err.has_error()) break;
        const int k = sr_ptr[i];
        const int rs = row_ptr[static_cast<size_t>(i)];
        const int re = row_ptr[static_cast<size_t>(i) + 1];

        if (k == NA_INTEGER) {
          for (int j = 0; j < n_species; ++j) {
            li.push_back(i + 1);
            lj.push_back(j + 1);
            lx.push_back(NA_REAL);
          }
          continue;
        }

        int n_na = 0;
        pos_vals.clear();
        for (int u = rs; u < re; ++u) {
          const double v = csr_val[static_cast<size_t>(u)];
          if (!std::isfinite(v)) {
            ++n_na;
          } else if (v > 0.0) {
            pos_vals.push_back(v);
          }
        }
        const int n_finite = n_species - n_na;
        const int n_pos = static_cast<int>(pos_vals.size());

        if (n_finite == 0) {
          for (int j = 0; j < n_species; ++j) {
            li.push_back(i + 1);
            lj.push_back(j + 1);
            lx.push_back(NA_REAL);
          }
          continue;
        }

        if (k <= 0) {
          if (n_na > 0) {
            for (int u = rs; u < re; ++u) {
              if (!std::isfinite(csr_val[static_cast<size_t>(u)])) {
                li.push_back(i + 1);
                lj.push_back(csr_col[static_cast<size_t>(u)] + 1);
                lx.push_back(NA_REAL);
              }
            }
          }
          continue;
        }

        if (k <= n_pos) {
          // O(nnz_row) sparse fast path: threshold is strictly positive, so all implicit zeros are 0
          std::nth_element(pos_vals.begin(),
                           pos_vals.begin() + (k - 1),
                           pos_vals.end(),
                           std::greater<double>());
          const double thr = pos_vals[static_cast<size_t>(k - 1)];

          int n_above = 0;
          tied_cols.clear();
          for (int u = rs; u < re; ++u) {
            const double v = csr_val[static_cast<size_t>(u)];
            const int col = csr_col[static_cast<size_t>(u)];
            if (!std::isfinite(v)) {
              li.push_back(i + 1);
              lj.push_back(col + 1);
              lx.push_back(NA_REAL);
            } else if (v > thr) {
              li.push_back(i + 1);
              lj.push_back(col + 1);
              lx.push_back(1.0);
              ++n_above;
            } else if (v == thr) {
              tied_cols.push_back(col);
            }
          }

          const int need = k - n_above;
          const int n_tied = static_cast<int>(tied_cols.size());
          if (need > 0 && n_tied > 0) {
            if (need >= n_tied || tie_mode == 2) {
              for (int t = 0; t < n_tied; ++t) {
                li.push_back(i + 1);
                lj.push_back(tied_cols[static_cast<size_t>(t)] + 1);
                lx.push_back(1.0);
              }
            } else if (tie_mode == 1) {
              for (int t = 0; t < need; ++t) {
                li.push_back(i + 1);
                lj.push_back(tied_cols[static_cast<size_t>(t)] + 1);
                lx.push_back(1.0);
              }
            } else {
              uint64_t st = seed_u64 ^ ((row_off_u64 + static_cast<uint64_t>(i)) * 0x9E3779B97F4A7C15ULL);
              for (int t = 0; t < need; ++t) {
                const int rem = n_tied - t;
                const int pick = t + static_cast<int>(fb_sesam::sm64_below(st, static_cast<uint64_t>(rem)));
                std::swap(tied_cols[static_cast<size_t>(t)], tied_cols[static_cast<size_t>(pick)]);
                li.push_back(i + 1);
                lj.push_back(tied_cols[static_cast<size_t>(t)] + 1);
                lx.push_back(1.0);
              }
            }
          }
          continue;
        }

        // k > n_pos: implicit zeros or negative entries participate in thresholding/tie-breaking
        if (dense_row.empty()) {
          dense_row.assign(static_cast<size_t>(n_species), 0.0);
          dense_out.resize(static_cast<size_t>(n_species));
          fin_vals.reserve(static_cast<size_t>(n_species));
        }
        for (int u = rs; u < re; ++u) {
          dense_row[static_cast<size_t>(csr_col[static_cast<size_t>(u)])] = csr_val[static_cast<size_t>(u)];
        }
        fb_sesam::sesam_prr_row_dense(
          dense_row.data(),
          n_species,
          k,
          tie_mode,
          seed_u64,
          row_off_u64 + static_cast<uint64_t>(i),
          dense_out.data(),
          fin_vals,
          tied_cols
        );
        for (int j = 0; j < n_species; ++j) {
          const int v = dense_out[static_cast<size_t>(j)];
          if (v == 1) {
            li.push_back(i + 1);
            lj.push_back(j + 1);
            lx.push_back(1.0);
          } else if (v == NA_INTEGER) {
            li.push_back(i + 1);
            lj.push_back(j + 1);
            lx.push_back(NA_REAL);
          }
        }
        for (int u = rs; u < re; ++u) {
          dense_row[static_cast<size_t>(csr_col[static_cast<size_t>(u)])] = 0.0;
        }
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  size_t tot = 0;
  for (int tid = 0; tid < eff_threads; ++tid) {
    tot += t_i[static_cast<size_t>(tid)].size();
  }
  if (tot > static_cast<size_t>(std::numeric_limits<int>::max())) {
    Rcpp::stop("Sparse SESAM output exceeds maximum 32-bit triplet capacity.");
  }

  IntegerVector out_i(static_cast<R_xlen_t>(tot));
  IntegerVector out_j(static_cast<R_xlen_t>(tot));
  NumericVector out_x(static_cast<R_xlen_t>(tot));
  int* oi_ptr = INTEGER(out_i);
  int* oj_ptr = INTEGER(out_j);
  double* ox_ptr = REAL(out_x);

  size_t off = 0;
  for (int tid = 0; tid < eff_threads; ++tid) {
    const auto& li = t_i[static_cast<size_t>(tid)];
    const auto& lj = t_j[static_cast<size_t>(tid)];
    const auto& lx = t_x[static_cast<size_t>(tid)];
    const size_t n_t = li.size();
    if (n_t > 0) {
      std::copy(li.begin(), li.end(), oi_ptr + off);
      std::copy(lj.begin(), lj.end(), oj_ptr + off);
      std::copy(lx.begin(), lx.end(), ox_ptr + off);
      off += n_t;
    }
  }

  return List::create(
    _["i"] = out_i,
    _["j"] = out_j,
    _["x"] = out_x
  );
}
