#include <Rcpp.h>
#include "fb_omp_guard.h"
#include "fb_packed_words.h"
#include "fb_simd_popcnt.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static FB_ALWAYS_INLINE int popcount64_v2(uint64_t x) noexcept {
  return fb_simd::popcnt64(x);
}

static FB_ALWAYS_INLINE int ctz64_v2(uint64_t x) noexcept {
  return fb_simd::ctz64(x);
}

static FB_ALWAYS_INLINE bool overlap_u64(const uint64_t* a, const uint64_t* b, size_t W) noexcept {
  for (size_t w = 0; w < W; ++w) {
    if ((a[w] & b[w]) != 0ULL) return true;
  }
  return false;
}

struct Xoshiro256V2 {
  uint64_t s[4];
  static inline uint64_t sm64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  explicit Xoshiro256V2(uint64_t seed) noexcept {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) s[i] = sm64(x);
  }
  static inline uint64_t rotl(uint64_t x, int k) noexcept { return (x << k) | (x >> (64 - k)); }
  inline uint64_t next_u64() noexcept {
    const uint64_t r = rotl(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
  }
  inline uint64_t next_below(uint64_t bound) noexcept {
    if (bound <= 1ULL) return 0ULL;
    uint64_t th = (-bound) % bound;
    for (;;) { uint64_t r = next_u64(); if (r >= th) return r % bound; }
  }
};

static FB_ALWAYS_INLINE void curveball_trade_v2(uint64_t* mat, size_t n_occ, size_t W,
                                      Xoshiro256V2& rng, std::vector<int>& pool) {
  size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_occ)));
  size_t r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_occ - 1)));
  if (r2 >= r1) ++r2;
  uint64_t* p1 = mat + r1 * W;
  uint64_t* p2 = mat + r2 * W;

  int k1 = 0, k2 = 0;
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    k1 += popcount64_v2(p1[w] & d);
    k2 += popcount64_v2(p2[w] & d);
  }
  if (k1 == 0 || k2 == 0) return;

  pool.clear();
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    int base = static_cast<int>(w << 6);
    uint64_t u = d;
    while (u) {
      int b = ctz64_v2(u);
      pool.push_back(base + b);
      u &= (u - 1ULL);
    }
    uint64_t common = p1[w] & p2[w];
    p1[w] = common;
    p2[w] = common;
  }

  int tot = static_cast<int>(pool.size());
  for (int i = 0; i < k1; ++i) {
    int j = i + static_cast<int>(rng.next_below(static_cast<uint64_t>(tot - i)));
    std::swap(pool[static_cast<size_t>(i)], pool[static_cast<size_t>(j)]);
    int sp = pool[static_cast<size_t>(i)];
    p1[static_cast<size_t>(sp >> 6)] |= (1ULL << (sp & 63));
  }
  for (int i = k1; i < tot; ++i) {
    int sp = pool[static_cast<size_t>(i)];
    p2[static_cast<size_t>(sp >> 6)] |= (1ULL << (sp & 63));
  }
}

struct WelfordCell {
  double n = 0.0;
  double mean = 0.0;
  double m2 = 0.0;
  int ge = 0;
  int le = 0;

  inline void add(double x, double obs) noexcept {
    if (!std::isfinite(x)) return;
    n += 1.0;
    double d = x - mean;
    mean += d / n;
    m2 += d * (x - mean);
    if (std::isfinite(obs)) {
      double tol = 1e-12 * std::max(std::abs(obs), std::abs(x));
      if (x >= obs - tol) ++ge;
      if (x <= obs + tol) ++le;
    }
  }

  inline void merge(const WelfordCell& o) noexcept {
    if (o.n <= 0.0) return;
    if (n <= 0.0) { *this = o; return; }
    double n_tot = n + o.n;
    double delta = o.mean - mean;
    mean += delta * (o.n / n_tot);
    m2 += o.m2 + delta * delta * (n * o.n / n_tot);
    n = n_tot;
    ge += o.ge;
    le += o.le;
  }
};

static void build_site_branch_bits(const uint64_t* bits, const int* site_idx0, size_t M,
                                   size_t W_sp, const uint64_t* ebits, const double* elen,
                                   size_t n_edges, size_t W_e,
                                   std::vector<uint64_t>& site_ebits,
                                   std::vector<double>& site_pd, [[maybe_unused]] int nt) {
  site_ebits.assign(M * W_e, 0ULL);
  site_pd.assign(M, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(M); ++ii) {
    size_t i = static_cast<size_t>(ii);
    size_t cell = (site_idx0 != nullptr) ? static_cast<size_t>(site_idx0[i]) : i;
    const uint64_t* row = bits + cell * W_sp;
    uint64_t* out_e = site_ebits.data() + i * W_e;
    double pd = 0.0;
    for (size_t e = 0; e < n_edges; ++e) {
      if (overlap_u64(row, ebits + e * W_sp, W_sp)) {
        out_e[e >> 6] |= (1ULL << (e & 63));
        pd += elen[e];
      }
    }
    site_pd[i] = pd;
  }
}

static inline double calc_beta_metric(double a, double b, double c, int metric_code) noexcept {
  double tot = a + b + c;
  if (tot <= 0.0) return NA_REAL;
  if (metric_code == 0) {
    // Simpson turnover
    double mn = std::min(b, c);
    double den = a + mn;
    return (den > 0.0) ? (mn / den) : 0.0;
  } else if (metric_code == 1) {
    // Sorensen total
    double den = 2.0 * a + b + c;
    return (den > 0.0) ? ((b + c) / den) : 0.0;
  } else if (metric_code == 2) {
    // Baselga nestedness = Bsor - Bsim
    double den_s = 2.0 * a + b + c;
    double bsor = (den_s > 0.0) ? ((b + c) / den_s) : 0.0;
    double mn = std::min(b, c);
    double den_t = a + mn;
    double bsim = (den_t > 0.0) ? (mn / den_t) : 0.0;
    return std::max(0.0, bsor - bsim);
  } else {
    // Jaccard total
    return (b + c) / tot;
  }
}


template <int SimdTag>
static FB_ALWAYS_INLINE void pairwise_beta_tax_row_impl(const uint64_t* bits, const int* sidx,
                                              size_t i, size_t M, size_t W_sp,
                                              int metric_code, double* dp) noexcept {
  const uint64_t* bi = bits + static_cast<size_t>(sidx[i]) * W_sp;
  size_t off = i * M - (i * (i + 1ULL)) / 2ULL;
  for (size_t j = i + 1ULL; j < M; ++j) {
    const uint64_t* bj = bits + static_cast<size_t>(sidx[j]) * W_sp;
    int a = 0, b = 0, c = 0;
    for (size_t w = 0; w < W_sp; ++w) {
      uint64_t wi = bi[w], wj = bj[w];
      a += popcount64_v2(wi & wj);
      b += popcount64_v2(wi & ~wj);
      c += popcount64_v2(~wi & wj);
    }
    dp[off + (j - i - 1ULL)] = calc_beta_metric(static_cast<double>(a), static_cast<double>(b),
                                                static_cast<double>(c), metric_code);
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void pairwise_beta_phylo_row_impl(const uint64_t* site_ebits, const double* site_pd,
                                                const double* elen, size_t i, size_t M, size_t W_e,
                                                int metric_code, double* dp) noexcept {
  const uint64_t* ei = site_ebits + i * W_e;
  double pdi = site_pd[i];
  size_t off = i * M - (i * (i + 1ULL)) / 2ULL;
  for (size_t j = i + 1ULL; j < M; ++j) {
    const uint64_t* ej = site_ebits + j * W_e;
    double a = 0.0;
    for (size_t w = 0; w < W_e; ++w) {
      uint64_t u = ei[w] & ej[w];
      size_t base = w << 6;
      while (u) {
        int b = ctz64_v2(u);
        a += elen[base + static_cast<size_t>(b)];
        u &= (u - 1ULL);
      }
    }
    double b = std::max(0.0, pdi - a);
    double c = std::max(0.0, site_pd[j] - a);
    dp[off + (j - i - 1ULL)] = calc_beta_metric(a, b, c, metric_code);
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void spatial_sr_range_impl(const uint64_t* bits, size_t i0, size_t i1,
                                         size_t W_sp, int* sr_v) noexcept {
  for (size_t i = i0; i < i1; ++i) {
    const uint64_t* bi = bits + i * W_sp;
    int s = 0;
    for (size_t w = 0; w < W_sp; ++w) s += popcount64_v2(bi[w]);
    sr_v[i] = s;
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void spatial_beta_range_impl(const uint64_t* bits, const uint64_t* site_ebits,
                                           const double* site_pd, const double* elen,
                                           const int* sr_v, const int* vc, const int32_t* cell_to_val,
                                           const int* dr_off, const int* dc_off, size_t n_off,
                                           int nrow, int ncol, size_t i0, size_t i1,
                                           size_t W_sp, size_t W_e, bool has_tree, int family_code,
                                           double* tt_p, double* tr_p, double* ti_p, int* nn_p,
                                           double* pt_p, double* pr_p, double* pi_p) noexcept {
  for (size_t i = i0; i < i1; ++i) {
    if (sr_v[i] <= 0) continue;
    int c0 = vc[i] - 1;
    int r0 = c0 / ncol;
    int col0 = c0 - r0 * ncol;
    const uint64_t* bi = bits + i * W_sp;
    const uint64_t* ei = has_tree ? (site_ebits + i * W_e) : nullptr;
    double pdi = has_tree ? site_pd[i] : 0.0;

    double st = 0.0, sr = 0.0, sn = 0.0;
    double pt = 0.0, pr = 0.0, pn = 0.0;
    int cnt = 0;

    for (size_t k = 0; k < n_off; ++k) {
      int r1 = r0 + dr_off[k];
      int col1 = col0 + dc_off[k];
      if (r1 < 0 || r1 >= nrow || col1 < 0 || col1 >= ncol) continue;
      int32_t j = cell_to_val[static_cast<size_t>(r1) * static_cast<size_t>(ncol) + static_cast<size_t>(col1)];
      if (j < 0 || sr_v[static_cast<size_t>(j)] <= 0) continue;

      const uint64_t* bj = bits + static_cast<size_t>(j) * W_sp;
      int a = 0, b = 0, c = 0;
      for (size_t w = 0; w < W_sp; ++w) {
        uint64_t wi = bi[w], wj = bj[w];
        a += popcount64_v2(wi & wj);
        b += popcount64_v2(wi & ~wj);
        c += popcount64_v2(~wi & wj);
      }
      double da = a, db = b, dc_v = c;
      if (family_code == 0) {
        double den = da + db + dc_v;
        st += (db + dc_v) / den;
        sr += (2.0 * std::min(db, dc_v)) / den;
        sn += std::abs(db - dc_v) / den;
      } else {
        double bsor = (db + dc_v) / (2.0 * da + db + dc_v);
        double bsim = std::min(db, dc_v) / (da + std::min(db, dc_v));
        st += bsor; sr += bsim; sn += std::max(0.0, bsor - bsim);
      }

      if (has_tree) {
        const uint64_t* ej = site_ebits + static_cast<size_t>(j) * W_e;
        double pa = 0.0;
        for (size_t w = 0; w < W_e; ++w) {
          uint64_t u = ei[w] & ej[w];
          size_t base = w << 6;
          while (u) {
            int bit = ctz64_v2(u);
            pa += elen[base + static_cast<size_t>(bit)];
            u &= (u - 1ULL);
          }
        }
        double pb = std::max(0.0, pdi - pa);
        double pc = std::max(0.0, site_pd[static_cast<size_t>(j)] - pa);
        if (family_code == 0) {
          double den = pa + pb + pc;
          if (den > 0.0) {
            pt += (pb + pc) / den;
            pr += (2.0 * std::min(pb, pc)) / den;
            pn += std::abs(pb - pc) / den;
          }
        } else {
          double den = 2.0 * pa + pb + pc;
          double bsor = (den > 0.0) ? ((pb + pc) / den) : 0.0;
          double dm = pa + std::min(pb, pc);
          double bsim = (dm > 0.0) ? (std::min(pb, pc) / dm) : 0.0;
          pt += bsor; pr += bsim; pn += std::max(0.0, bsor - bsim);
        }
      }
      ++cnt;
    }

    nn_p[i] = cnt;
    if (cnt > 0) {
      double inv = 1.0 / static_cast<double>(cnt);
      tt_p[i] = st * inv; tr_p[i] = sr * inv; ti_p[i] = sn * inv;
      if (has_tree) { pt_p[i] = pt * inv; pr_p[i] = pr * inv; pi_p[i] = pn * inv; }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_v2_eval_all_impl(const uint64_t* mat_b, const uint64_t* eb_cur,
                                        const double* D_cur,
                                        const std::vector<std::vector<int>>* sp_lists_opt,
                                        int n_occ, int n_sp, size_t W_sp, size_t n_edges,
                                        const double* area, const double* elen,
                                        bool compute_pd, bool compute_pe,
                                        bool need_coph, bool compute_mpd, bool compute_mntd,
                                        std::vector<double>& pd_o, std::vector<double>& pe_o,
                                        std::vector<double>& mpd_o, std::vector<double>& mntd_o) {
  if (compute_pd || compute_pe) {
    if (compute_pd) pd_o.assign(static_cast<size_t>(n_occ), 0.0);
    if (compute_pe) pe_o.assign(static_cast<size_t>(n_occ), 0.0);
    std::vector<double> erange(n_edges, 0.0);
    if (compute_pe) {
      for (size_t e = 0; e < n_edges; ++e) {
        const uint64_t* eb = eb_cur + e * W_sp;
        double ar = 0.0;
        for (int i = 0; i < n_occ; ++i) {
          if (overlap_u64(mat_b + static_cast<size_t>(i) * W_sp, eb, W_sp)) ar += area[i];
        }
        erange[e] = ar;
      }
    }
    for (int i = 0; i < n_occ; ++i) {
      const uint64_t* row = mat_b + static_cast<size_t>(i) * W_sp;
      double pd = 0.0, pe = 0.0;
      for (size_t e = 0; e < n_edges; ++e) {
        if (overlap_u64(row, eb_cur + e * W_sp, W_sp)) {
          pd += elen[e];
          if (compute_pe && erange[e] > 0.0) pe += elen[e] / erange[e];
        }
      }
      if (compute_pd) pd_o[static_cast<size_t>(i)] = pd;
      if (compute_pe) pe_o[static_cast<size_t>(i)] = pe;
    }
  }

  if (need_coph) {
    if (compute_mpd)  mpd_o.assign(static_cast<size_t>(n_occ), NA_REAL);
    if (compute_mntd) mntd_o.assign(static_cast<size_t>(n_occ), NA_REAL);
    std::vector<int> local_sp;
    local_sp.reserve(static_cast<size_t>(n_sp));
    for (int i = 0; i < n_occ; ++i) {
      const std::vector<int>* sp_ptr = nullptr;
      if (sp_lists_opt != nullptr) {
        sp_ptr = &((*sp_lists_opt)[static_cast<size_t>(i)]);
      } else {
        local_sp.clear();
        const uint64_t* row = mat_b + static_cast<size_t>(i) * W_sp;
        for (size_t w = 0; w < W_sp; ++w) {
          uint64_t u = row[w];
          int base = static_cast<int>(w << 6);
          while (u) {
            local_sp.push_back(base + ctz64_v2(u));
            u &= (u - 1ULL);
          }
        }
        sp_ptr = &local_sp;
      }
      int k = static_cast<int>(sp_ptr->size());
      if (k < 2) continue;
      const int* sp = sp_ptr->data();
      double sum_p = 0.0;
      double sum_nn = 0.0;
      if (compute_mntd) {
        for (int a = 0; a < k; ++a) {
          const double* drow = D_cur + static_cast<size_t>(sp[a]) * static_cast<size_t>(n_sp);
          double mn = std::numeric_limits<double>::infinity();
          for (int b = 0; b < k; ++b) {
            if (a == b) continue;
            double d = drow[sp[b]];
            if (d < mn) mn = d;
            if (compute_mpd && b > a) sum_p += d;
          }
          sum_nn += mn;
        }
        mntd_o[static_cast<size_t>(i)] = sum_nn / static_cast<double>(k);
        if (compute_mpd) mpd_o[static_cast<size_t>(i)] = sum_p / (0.5 * static_cast<double>(k) * static_cast<double>(k - 1));
      } else if (compute_mpd) {
        for (int a = 0; a < k; ++a) {
          const double* drow = D_cur + static_cast<size_t>(sp[a]) * static_cast<size_t>(n_sp);
          for (int b = a + 1; b < k; ++b) sum_p += drow[sp[b]];
        }
        mpd_o[static_cast<size_t>(i)] = sum_p / (0.5 * static_cast<double>(k) * static_cast<double>(k - 1));
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_v2_chain_impl(int ch, int r_start, int r_end,
                                     const uint64_t* bits_obs, const uint64_t* ebits_obs,
                                     const double* area, const double* elen,
                                     int n_occ, int n_sp, size_t W_sp, size_t n_edges,
                                     int null_model, bool compute_pd, bool compute_pe,
                                     bool need_coph, bool compute_mpd, bool compute_mntd,
                                     int burnin_trades, int thin_trades, int seed,
                                     const std::vector<double>& D_coph,
                                     const std::vector<std::vector<int>>& edge_sp_list,
                                     const std::vector<std::vector<int>>& cell_sp,
                                     const std::vector<double>& obs_pd,
                                     const std::vector<double>& obs_pe,
                                     const std::vector<double>& obs_mpd,
                                     const std::vector<double>& obs_mntd,
                                     std::vector<WelfordCell>& acc_pd_ch,
                                     std::vector<WelfordCell>& acc_pe_ch,
                                     std::vector<WelfordCell>& acc_mpd_ch,
                                     std::vector<WelfordCell>& acc_mntd_ch) {
  int n_loc = r_end - r_start;
  if (n_loc <= 0) return;

  if (compute_pd)   acc_pd_ch.resize(static_cast<size_t>(n_occ));
  if (compute_pe)   acc_pe_ch.resize(static_cast<size_t>(n_occ));
  if (compute_mpd)  acc_mpd_ch.resize(static_cast<size_t>(n_occ));
  if (compute_mntd) acc_mntd_ch.resize(static_cast<size_t>(n_occ));

  std::vector<double> r_pd, r_pe, r_mpd, r_mntd;

  if (null_model == 0) {
    std::vector<int> perm(static_cast<size_t>(n_sp));
    std::vector<uint64_t> eb_perm(n_edges * W_sp, 0ULL);
    std::vector<double> D_perm(need_coph ? static_cast<size_t>(n_sp) * static_cast<size_t>(n_sp) : 0ULL);

    for (int r = r_start; r < r_end; ++r) {
      Xoshiro256V2 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(r + 1) * 1000003ULL);
      for (int s = 0; s < n_sp; ++s) perm[static_cast<size_t>(s)] = s;
      for (int s = n_sp - 1; s > 0; --s) {
        int j = static_cast<int>(rng.next_below(static_cast<uint64_t>(s + 1)));
        std::swap(perm[static_cast<size_t>(s)], perm[static_cast<size_t>(j)]);
      }
      if (compute_pd || compute_pe) {
        std::fill(eb_perm.begin(), eb_perm.end(), 0ULL);
        for (size_t e = 0; e < n_edges; ++e) {
          uint64_t* dst = eb_perm.data() + e * W_sp;
          for (int sp0 : edge_sp_list[e]) {
            int sp1 = perm[static_cast<size_t>(sp0)];
            dst[static_cast<size_t>(sp1 >> 6)] |= (1ULL << (sp1 & 63));
          }
        }
      }
      if (need_coph) {
        for (int a = 0; a < n_sp; ++a) {
          const double* src_r = D_coph.data() + static_cast<size_t>(perm[static_cast<size_t>(a)]) * static_cast<size_t>(n_sp);
          double* dst_r = D_perm.data() + static_cast<size_t>(a) * static_cast<size_t>(n_sp);
          for (int b = 0; b < n_sp; ++b) dst_r[b] = src_r[perm[static_cast<size_t>(b)]];
        }
      }
      ses_v2_eval_all_impl<SimdTag>(bits_obs, eb_perm.data(), need_coph ? D_perm.data() : nullptr, &cell_sp,
                                    n_occ, n_sp, W_sp, n_edges, area, elen,
                                    compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                                    r_pd, r_pe, r_mpd, r_mntd);
      for (int i = 0; i < n_occ; ++i) {
        size_t ui = static_cast<size_t>(i);
        if (compute_pd)   acc_pd_ch[ui].add(r_pd[ui], obs_pd[ui]);
        if (compute_pe)   acc_pe_ch[ui].add(r_pe[ui], obs_pe[ui]);
        if (compute_mpd)  acc_mpd_ch[ui].add(r_mpd[ui], obs_mpd[ui]);
        if (compute_mntd) acc_mntd_ch[ui].add(r_mntd[ui], obs_mntd[ui]);
      }
    }
  } else {
    std::vector<uint64_t> mat(static_cast<size_t>(n_occ) * W_sp);
    std::memcpy(mat.data(), bits_obs, mat.size() * sizeof(uint64_t));
    Xoshiro256V2 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(ch + 1) * 1000003ULL);
    std::vector<int> pool;
    pool.reserve(static_cast<size_t>(n_sp));

    if (n_occ >= 2) {
      for (int t = 0; t < burnin_trades; ++t) curveball_trade_v2(mat.data(), static_cast<size_t>(n_occ), W_sp, rng, pool);
    }
    for (int r = 0; r < n_loc; ++r) {
      if (n_occ >= 2 && r > 0) {
        for (int t = 0; t < thin_trades; ++t) curveball_trade_v2(mat.data(), static_cast<size_t>(n_occ), W_sp, rng, pool);
      }
      ses_v2_eval_all_impl<SimdTag>(mat.data(), ebits_obs, need_coph ? D_coph.data() : nullptr, nullptr,
                                    n_occ, n_sp, W_sp, n_edges, area, elen,
                                    compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                                    r_pd, r_pe, r_mpd, r_mntd);
      for (int i = 0; i < n_occ; ++i) {
        size_t ui = static_cast<size_t>(i);
        if (compute_pd)   acc_pd_ch[ui].add(r_pd[ui], obs_pd[ui]);
        if (compute_pe)   acc_pe_ch[ui].add(r_pe[ui], obs_pe[ui]);
        if (compute_mpd)  acc_mpd_ch[ui].add(r_mpd[ui], obs_mpd[ui]);
        if (compute_mntd) acc_mntd_ch[ui].add(r_mntd[ui], obs_mntd[ui]);
      }
    }
  }
}

static void pairwise_beta_tax_row_scalar(const uint64_t* bits, const int* sidx,
                                         size_t i, size_t M, size_t W_sp,
                                         int metric_code, double* dp) noexcept {
  pairwise_beta_tax_row_impl<0>(bits, sidx, i, M, W_sp, metric_code, dp);
}
static void pairwise_beta_phylo_row_scalar(const uint64_t* site_ebits, const double* site_pd,
                                           const double* elen, size_t i, size_t M, size_t W_e,
                                           int metric_code, double* dp) noexcept {
  pairwise_beta_phylo_row_impl<0>(site_ebits, site_pd, elen, i, M, W_e, metric_code, dp);
}
static void spatial_sr_range_scalar(const uint64_t* bits, size_t i0, size_t i1,
                                    size_t W_sp, int* sr_v) noexcept {
  spatial_sr_range_impl<0>(bits, i0, i1, W_sp, sr_v);
}
static void spatial_beta_range_scalar(const uint64_t* bits, const uint64_t* site_ebits,
                                      const double* site_pd, const double* elen,
                                      const int* sr_v, const int* vc, const int32_t* cell_to_val,
                                      const int* dr_off, const int* dc_off, size_t n_off,
                                      int nrow, int ncol, size_t i0, size_t i1,
                                      size_t W_sp, size_t W_e, bool has_tree, int family_code,
                                      double* tt_p, double* tr_p, double* ti_p, int* nn_p,
                                      double* pt_p, double* pr_p, double* pi_p) noexcept {
  spatial_beta_range_impl<0>(bits, site_ebits, site_pd, elen, sr_v, vc, cell_to_val, dr_off, dc_off, n_off,
                             nrow, ncol, i0, i1, W_sp, W_e, has_tree, family_code,
                             tt_p, tr_p, ti_p, nn_p, pt_p, pr_p, pi_p);
}
static void ses_v2_chain_scalar(int ch, int r_start, int r_end,
                                const uint64_t* bits_obs, const uint64_t* ebits_obs,
                                const double* area, const double* elen,
                                int n_occ, int n_sp, size_t W_sp, size_t n_edges,
                                int null_model, bool compute_pd, bool compute_pe,
                                bool need_coph, bool compute_mpd, bool compute_mntd,
                                int burnin_trades, int thin_trades, int seed,
                                const std::vector<double>& D_coph,
                                const std::vector<std::vector<int>>& edge_sp_list,
                                const std::vector<std::vector<int>>& cell_sp,
                                const std::vector<double>& obs_pd,
                                const std::vector<double>& obs_pe,
                                const std::vector<double>& obs_mpd,
                                const std::vector<double>& obs_mntd,
                                std::vector<WelfordCell>& acc_pd_ch,
                                std::vector<WelfordCell>& acc_pe_ch,
                                std::vector<WelfordCell>& acc_mpd_ch,
                                std::vector<WelfordCell>& acc_mntd_ch) {
  ses_v2_chain_impl<0>(ch, r_start, r_end, bits_obs, ebits_obs, area, elen,
                       n_occ, n_sp, W_sp, n_edges, null_model, compute_pd, compute_pe,
                       need_coph, compute_mpd, compute_mntd, burnin_trades, thin_trades, seed,
                       D_coph, edge_sp_list, cell_sp, obs_pd, obs_pe, obs_mpd, obs_mntd,
                       acc_pd_ch, acc_pe_ch, acc_mpd_ch, acc_mntd_ch);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT
static void pairwise_beta_tax_row_avx2(const uint64_t* bits, const int* sidx,
                                       size_t i, size_t M, size_t W_sp,
                                       int metric_code, double* dp) noexcept {
  pairwise_beta_tax_row_impl<1>(bits, sidx, i, M, W_sp, metric_code, dp);
}
FB_TARGET_AVX2_POPCNT
static void pairwise_beta_phylo_row_avx2(const uint64_t* site_ebits, const double* site_pd,
                                         const double* elen, size_t i, size_t M, size_t W_e,
                                         int metric_code, double* dp) noexcept {
  pairwise_beta_phylo_row_impl<1>(site_ebits, site_pd, elen, i, M, W_e, metric_code, dp);
}
FB_TARGET_AVX2_POPCNT
static void spatial_sr_range_avx2(const uint64_t* bits, size_t i0, size_t i1,
                                  size_t W_sp, int* sr_v) noexcept {
  spatial_sr_range_impl<1>(bits, i0, i1, W_sp, sr_v);
}
FB_TARGET_AVX2_POPCNT
static void spatial_beta_range_avx2(const uint64_t* bits, const uint64_t* site_ebits,
                                    const double* site_pd, const double* elen,
                                    const int* sr_v, const int* vc, const int32_t* cell_to_val,
                                    const int* dr_off, const int* dc_off, size_t n_off,
                                    int nrow, int ncol, size_t i0, size_t i1,
                                    size_t W_sp, size_t W_e, bool has_tree, int family_code,
                                    double* tt_p, double* tr_p, double* ti_p, int* nn_p,
                                    double* pt_p, double* pr_p, double* pi_p) noexcept {
  spatial_beta_range_impl<1>(bits, site_ebits, site_pd, elen, sr_v, vc, cell_to_val, dr_off, dc_off, n_off,
                             nrow, ncol, i0, i1, W_sp, W_e, has_tree, family_code,
                             tt_p, tr_p, ti_p, nn_p, pt_p, pr_p, pi_p);
}
FB_TARGET_AVX2_POPCNT
static void ses_v2_chain_avx2(int ch, int r_start, int r_end,
                              const uint64_t* bits_obs, const uint64_t* ebits_obs,
                              const double* area, const double* elen,
                              int n_occ, int n_sp, size_t W_sp, size_t n_edges,
                              int null_model, bool compute_pd, bool compute_pe,
                              bool need_coph, bool compute_mpd, bool compute_mntd,
                              int burnin_trades, int thin_trades, int seed,
                              const std::vector<double>& D_coph,
                              const std::vector<std::vector<int>>& edge_sp_list,
                              const std::vector<std::vector<int>>& cell_sp,
                              const std::vector<double>& obs_pd,
                              const std::vector<double>& obs_pe,
                              const std::vector<double>& obs_mpd,
                              const std::vector<double>& obs_mntd,
                              std::vector<WelfordCell>& acc_pd_ch,
                              std::vector<WelfordCell>& acc_pe_ch,
                              std::vector<WelfordCell>& acc_mpd_ch,
                              std::vector<WelfordCell>& acc_mntd_ch) {
  ses_v2_chain_impl<1>(ch, r_start, r_end, bits_obs, ebits_obs, area, elen,
                       n_occ, n_sp, W_sp, n_edges, null_model, compute_pd, compute_pe,
                       need_coph, compute_mpd, compute_mntd, burnin_trades, thin_trades, seed,
                       D_coph, edge_sp_list, cell_sp, obs_pd, obs_pe, obs_mpd, obs_mntd,
                       acc_pd_ch, acc_pe_ch, acc_mpd_ch, acc_mntd_ch);
}
#endif

} // namespace

// 1. C++17 OpenMP Pairwise Taxonomic / Phylogenetic Beta Diversity (stats::dist layout)
// [[Rcpp::export(rng = false)]]
NumericVector pairwise_beta_u64_cpp(RawVector bits_raw,
                                    double n_cells_d,
                                    int n_sp,
                                    IntegerVector site_idx_1based,
                                    bool has_tree,
                                    RawVector edge_bits_raw,
                                    NumericVector edge_len,
                                    int metric_code = 0,
                                    int n_threads = 1) {
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W_sp = static_cast<size_t>((n_sp + 63) / 64);
  if (static_cast<size_t>(bits_raw.size()) != n_cells * W_sp * 8ULL) {
    stop("`bits_raw` buffer size mismatch.");
  }
  size_t M = static_cast<size_t>(site_idx_1based.size());
  if (M < 2ULL) return NumericVector(0);

  std::vector<int> sidx(M);
  for (size_t i = 0; i < M; ++i) {
    int raw_v = site_idx_1based[static_cast<R_xlen_t>(i)];
    if (raw_v == NA_INTEGER || raw_v < 1 || static_cast<size_t>(raw_v) > n_cells) {
      stop("`site_idx_1based` out of bounds or NA.");
    }
    sidx[i] = raw_v - 1;
  }

  size_t n_pairs = M * (M - 1ULL) / 2ULL;
  NumericVector dist_out(static_cast<R_xlen_t>(n_pairs));
  double* dp = REAL(dist_out);
  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  if (!has_tree) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) num_threads(nt)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(M - 1ULL); ++ii) {
      size_t i = static_cast<size_t>(ii);
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        pairwise_beta_tax_row_avx2(bits, sidx.data(), i, M, W_sp, metric_code, dp);
      } else
#endif
      {
        pairwise_beta_tax_row_scalar(bits, sidx.data(), i, M, W_sp, metric_code, dp);
      }
    }
  } else {
    size_t n_edges = static_cast<size_t>(edge_len.size());
    size_t W_e = (n_edges + 63ULL) / 64ULL;
    const auto ebits_words = fb_bits::decode_words(RAW_RO(edge_bits_raw), edge_bits_raw.size());
    const uint64_t* ebits = ebits_words.data();
    const double* elen = REAL(edge_len);

    std::vector<uint64_t> site_ebits;
    std::vector<double> site_pd;
    build_site_branch_bits(bits, sidx.data(), M, W_sp, ebits, elen, n_edges, W_e, site_ebits, site_pd, nt);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) num_threads(nt)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(M - 1ULL); ++ii) {
      size_t i = static_cast<size_t>(ii);
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        pairwise_beta_phylo_row_avx2(site_ebits.data(), site_pd.data(), elen, i, M, W_e, metric_code, dp);
      } else
#endif
      {
        pairwise_beta_phylo_row_scalar(site_ebits.data(), site_pd.data(), elen, i, M, W_e, metric_code, dp);
      }
    }
  }
  return dist_out;
}

// 2. C++17 OpenMP Moving-Window Spatial Taxonomic & Phylogenetic Beta Diversity
// [[Rcpp::export(rng = false)]]
List spatial_beta_window_cpp(RawVector bits_raw,
                             double n_cells_d,
                             int n_sp,
                             IntegerVector valid_cells_1based,
                             int nrow,
                             int ncol,
                             int radius_cells,
                             bool has_tree,
                             RawVector edge_bits_raw,
                             NumericVector edge_len,
                             int family_code = 0,
                             int n_threads = 1) {
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W_sp = static_cast<size_t>((n_sp + 63) / 64);
  if (static_cast<size_t>(bits_raw.size()) != n_cells * W_sp * 8ULL) stop("`bits_raw` size mismatch.");
  if (static_cast<size_t>(valid_cells_1based.size()) != n_cells) stop("`valid_cells_1based` length mismatch.");

  size_t n_grid = static_cast<size_t>(nrow) * static_cast<size_t>(ncol);
  std::vector<int32_t> cell_to_val(n_grid, -1);
  const int* vc = INTEGER(valid_cells_1based);
  for (size_t i = 0; i < n_cells; ++i) {
    int c0 = vc[i] - 1;
    if (c0 >= 0 && static_cast<size_t>(c0) < n_grid) cell_to_val[static_cast<size_t>(c0)] = static_cast<int32_t>(i);
  }

  int rad = std::max(1, radius_cells);
  std::vector<int> dr_off, dc_off;
  for (int dr = -rad; dr <= rad; ++dr) {
    for (int dc = -rad; dc <= rad; ++dc) {
      if (dr == 0 && dc == 0) continue;
      if (rad == 1 || (dr * dr + dc * dc <= rad * rad)) {
        dr_off.push_back(dr);
        dc_off.push_back(dc);
      }
    }
  }
  size_t n_off = dr_off.size();

  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();
  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
#ifdef _OPENMP
  const int eff_nt = (nt > 1 && n_cells > 1ULL) ? std::min<int>(nt, static_cast<int>(n_cells)) : 1;
#endif

  // Precompute SR per cell to skip unoccupied cells/neighbours cleanly
  std::vector<int> sr_v(n_cells, 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(eff_nt) if(eff_nt > 1)
#endif
  {
    int tid = 0, nthr = 1;
#ifdef _OPENMP
    tid = omp_get_thread_num();
    nthr = omp_get_num_threads();
#endif
    size_t i0 = (n_cells * static_cast<size_t>(tid)) / static_cast<size_t>(nthr);
    size_t i1 = (n_cells * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthr);
    if (i0 < i1) {
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        spatial_sr_range_avx2(bits, i0, i1, W_sp, sr_v.data());
      } else
#endif
      {
        spatial_sr_range_scalar(bits, i0, i1, W_sp, sr_v.data());
      }
    }
  }

  std::vector<uint64_t> site_ebits;
  std::vector<double> site_pd;
  size_t n_edges = 0, W_e = 0;
  const double* elen = nullptr;
  if (has_tree) {
    n_edges = static_cast<size_t>(edge_len.size());
    W_e = (n_edges + 63ULL) / 64ULL;
    elen = REAL(edge_len);
    const auto ebits_words = fb_bits::decode_words(RAW_RO(edge_bits_raw), edge_bits_raw.size());
    const uint64_t* ebits = ebits_words.data();
    build_site_branch_bits(bits, nullptr, n_cells, W_sp, ebits, elen, n_edges, W_e, site_ebits, site_pd, nt);
  }

  NumericVector t_tot(static_cast<R_xlen_t>(n_cells), NA_REAL);
  NumericVector t_rep(static_cast<R_xlen_t>(n_cells), NA_REAL);
  NumericVector t_ric(static_cast<R_xlen_t>(n_cells), NA_REAL);
  IntegerVector n_nbr(static_cast<R_xlen_t>(n_cells), 0);
  NumericVector p_tot = has_tree ? NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL) : NumericVector(0);
  NumericVector p_rep = has_tree ? NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL) : NumericVector(0);
  NumericVector p_ric = has_tree ? NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL) : NumericVector(0);

  double* tt_p = REAL(t_tot); double* tr_p = REAL(t_rep); double* ti_p = REAL(t_ric);
  int* nn_p = INTEGER(n_nbr);
  double* pt_p = has_tree ? REAL(p_tot) : nullptr;
  double* pr_p = has_tree ? REAL(p_rep) : nullptr;
  double* pi_p = has_tree ? REAL(p_ric) : nullptr;

#ifdef _OPENMP
#pragma omp parallel num_threads(eff_nt) if(eff_nt > 1)
#endif
  {
    int tid = 0, nthr = 1;
#ifdef _OPENMP
    tid = omp_get_thread_num();
    nthr = omp_get_num_threads();
#endif
    size_t i0 = (n_cells * static_cast<size_t>(tid)) / static_cast<size_t>(nthr);
    size_t i1 = (n_cells * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthr);
    if (i0 < i1) {
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        spatial_beta_range_avx2(bits, has_tree ? site_ebits.data() : nullptr,
                                has_tree ? site_pd.data() : nullptr, elen,
                                sr_v.data(), vc, cell_to_val.data(),
                                dr_off.data(), dc_off.data(), n_off,
                                nrow, ncol, i0, i1, W_sp, W_e, has_tree, family_code,
                                tt_p, tr_p, ti_p, nn_p, pt_p, pr_p, pi_p);
      } else
#endif
      {
        spatial_beta_range_scalar(bits, has_tree ? site_ebits.data() : nullptr,
                                  has_tree ? site_pd.data() : nullptr, elen,
                                  sr_v.data(), vc, cell_to_val.data(),
                                  dr_off.data(), dc_off.data(), n_off,
                                  nrow, ncol, i0, i1, W_sp, W_e, has_tree, family_code,
                                  tt_p, tr_p, ti_p, nn_p, pt_p, pr_p, pi_p);
      }
    }
  }

  if (family_code == 0) {
    if (has_tree) {
      return List::create(_["TBD_total"] = t_tot, _["TBD_repl"] = t_rep, _["TBD_rich"] = t_ric,
                          _["PBD_total"] = p_tot, _["PBD_repl"] = p_rep, _["PBD_rich"] = p_ric,
                          _["n_neighbors"] = n_nbr);
    }
    return List::create(_["TBD_total"] = t_tot, _["TBD_repl"] = t_rep, _["TBD_rich"] = t_ric,
                        _["n_neighbors"] = n_nbr);
  } else {
    if (has_tree) {
      return List::create(_["TBD_sor"] = t_tot, _["TBD_sim"] = t_rep, _["TBD_nes"] = t_ric,
                          _["PBD_sor"] = p_tot, _["PBD_sim"] = p_rep, _["PBD_nes"] = p_ric,
                          _["n_neighbors"] = n_nbr);
    }
    return List::create(_["TBD_sor"] = t_tot, _["TBD_sim"] = t_rep, _["TBD_nes"] = t_ric,
                        _["n_neighbors"] = n_nbr);
  }
}

// 3. C++17 OpenMP Standardized Effect Sizes: SES.PD, SES.PE, SES.MPD, SES.MNTD
// [[Rcpp::export(rng = false)]]
List ses_phylo_cpp(RawVector occ_bits_raw,
                   int n_occ,
                   int n_sp,
                   NumericVector area_occ,
                   RawVector edge_bits_raw,
                   NumericVector edge_len,
                   NumericMatrix cophenetic_mat,
                   bool compute_pd = true,
                   bool compute_pe = true,
                   bool compute_mpd = true,
                   bool compute_mntd = true,
                   int null_model = 0,
                   int n_rand = 999,
                   int burnin_trades = 1000,
                   int thin_trades = 100,
                   int n_chains = 8,
                   int seed = 123,
                   int n_threads = 1) {
  size_t W_sp = static_cast<size_t>((n_sp + 63) / 64);
  size_t n_edges = static_cast<size_t>(edge_len.size());
  const auto bits_obs_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* bits_obs = bits_obs_words.data();
  const auto ebits_obs_words = fb_bits::decode_words(RAW_RO(edge_bits_raw), edge_bits_raw.size());
  const uint64_t* ebits_obs = ebits_obs_words.data();
  const double* elen = REAL(edge_len);
  const double* area = REAL(area_occ);

  // Row-major copy of cophenetic matrix for L2-cache-hot pairwise lookups
  std::vector<double> D_coph;
  bool need_coph = compute_mpd || compute_mntd;
  if (need_coph) {
    if (cophenetic_mat.nrow() != n_sp || cophenetic_mat.ncol() != n_sp) {
      stop("`cophenetic_mat` must be n_sp x n_sp.");
    }
    D_coph.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_sp));
    const double* cm = REAL(cophenetic_mat);
    for (int i = 0; i < n_sp; ++i) {
      for (int j = 0; j < n_sp; ++j) {
        D_coph[static_cast<size_t>(i) * static_cast<size_t>(n_sp) + static_cast<size_t>(j)] =
          cm[static_cast<size_t>(j) * static_cast<size_t>(n_sp) + static_cast<size_t>(i)];
      }
    }
  }

  // Extract per-edge descendant species indices for fast tip-shuffle remapping
  std::vector<std::vector<int>> edge_sp_list(n_edges);
  if (compute_pd || compute_pe) {
    for (size_t e = 0; e < n_edges; ++e) {
      const uint64_t* eb = ebits_obs + e * W_sp;
      for (size_t w = 0; w < W_sp; ++w) {
        uint64_t u = eb[w];
        int base = static_cast<int>(w << 6);
        while (u) {
          edge_sp_list[e].push_back(base + ctz64_v2(u));
          u &= (u - 1ULL);
        }
      }
    }
  }

  // Pre-extract species lists for each occupied cell (accelerates MPD/MNTD under tip_shuffle!)
  std::vector<std::vector<int>> cell_sp(static_cast<size_t>(n_occ));
  for (int i = 0; i < n_occ; ++i) {
    const uint64_t* row = bits_obs + static_cast<size_t>(i) * W_sp;
    for (size_t w = 0; w < W_sp; ++w) {
      uint64_t u = row[w];
      int base = static_cast<int>(w << 6);
      while (u) {
        cell_sp[static_cast<size_t>(i)].push_back(base + ctz64_v2(u));
        u &= (u - 1ULL);
      }
    }
  }

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  // Observed values
  std::vector<double> obs_pd, obs_pe, obs_mpd, obs_mntd;
  ses_v2_eval_all_impl<0>(bits_obs, ebits_obs, need_coph ? D_coph.data() : nullptr, &cell_sp,
                          n_occ, n_sp, W_sp, n_edges, area, elen,
                          compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                          obs_pd, obs_pe, obs_mpd, obs_mntd);

  // Partition n_rand deterministically into C fixed chunks so results are 100% invariant to n_threads!
  int C = std::max(1, std::min(n_chains, std::max(1, n_rand)));
  std::vector<std::vector<WelfordCell>> acc_pd(static_cast<size_t>(C)), acc_pe(static_cast<size_t>(C)),
                                        acc_mpd(static_cast<size_t>(C)), acc_mntd(static_cast<size_t>(C));

  if (n_rand > 0) {
    fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int ch = 0; ch < C; ++ch) {
      if (omp_err.has_error()) continue;
      try {
        int r_start = (n_rand * ch) / C;
        int r_end   = (n_rand * (ch + 1)) / C;
#if FB_HAS_X86_RUNTIME_SIMD
        if (use_avx2) {
          ses_v2_chain_avx2(ch, r_start, r_end, bits_obs, ebits_obs, area, elen,
                            n_occ, n_sp, W_sp, n_edges, null_model, compute_pd, compute_pe,
                            need_coph, compute_mpd, compute_mntd, burnin_trades, thin_trades, seed,
                            D_coph, edge_sp_list, cell_sp, obs_pd, obs_pe, obs_mpd, obs_mntd,
                            acc_pd[static_cast<size_t>(ch)], acc_pe[static_cast<size_t>(ch)],
                            acc_mpd[static_cast<size_t>(ch)], acc_mntd[static_cast<size_t>(ch)]);
        } else
#endif
        {
          ses_v2_chain_scalar(ch, r_start, r_end, bits_obs, ebits_obs, area, elen,
                              n_occ, n_sp, W_sp, n_edges, null_model, compute_pd, compute_pe,
                              need_coph, compute_mpd, compute_mntd, burnin_trades, thin_trades, seed,
                              D_coph, edge_sp_list, cell_sp, obs_pd, obs_pe, obs_mpd, obs_mntd,
                              acc_pd[static_cast<size_t>(ch)], acc_pe[static_cast<size_t>(ch)],
                              acc_mpd[static_cast<size_t>(ch)], acc_mntd[static_cast<size_t>(ch)]);
        }
      } catch (...) {
        omp_err.capture();
      }
    }
    omp_err.rethrow_if_error();
  }

  auto finalize_metric = [&](bool enabled, const std::vector<double>& obs_v,
                             const std::vector<std::vector<WelfordCell>>& acc) -> List {
    if (!enabled) return List::create();
    NumericVector v_obs(n_occ), v_mean(n_occ, NA_REAL), v_sd(n_occ, NA_REAL),
                  v_ses(n_occ, NA_REAL), v_p(n_occ, NA_REAL);
    for (int i = 0; i < n_occ; ++i) {
      size_t ui = static_cast<size_t>(i);
      v_obs[i] = obs_v[ui];
      WelfordCell tot;
      for (int ch = 0; ch < C; ++ch) {
        if (!acc[static_cast<size_t>(ch)].empty()) tot.merge(acc[static_cast<size_t>(ch)][ui]);
      }
      if (tot.n > 1.0 && std::isfinite(obs_v[ui])) {
        double sd = std::sqrt(std::max(0.0, tot.m2 / (tot.n - 1.0)));
        double ref_sc = std::max(std::abs(obs_v[ui]), std::abs(tot.mean));
        double sd_thr = (ref_sc > 0.0) ? (1e-12 * ref_sc) : 0.0;
        v_mean[i] = tot.mean;
        v_sd[i]   = sd;
        v_ses[i]  = (sd > sd_thr) ? ((obs_v[ui] - tot.mean) / sd) : NA_REAL;
        double p_hi = (static_cast<double>(tot.ge) + 1.0) / (tot.n + 1.0);
        double p_lo = (static_cast<double>(tot.le) + 1.0) / (tot.n + 1.0);
        v_p[i] = std::min(1.0, 2.0 * std::min(p_hi, p_lo));
      }
    }
    return List::create(_["obs"] = v_obs, _["null_mean"] = v_mean, _["null_sd"] = v_sd,
                        _["ses"] = v_ses, _["p_two_tailed"] = v_p);
  };

  return List::create(
    _["PD"]   = finalize_metric(compute_pd,   obs_pd,   acc_pd),
    _["PE"]   = finalize_metric(compute_pe,   obs_pe,   acc_pe),
    _["MPD"]  = finalize_metric(compute_mpd,  obs_mpd,  acc_mpd),
    _["MNTD"] = finalize_metric(compute_mntd, obs_mntd, acc_mntd)
  );
}

// 4. C++17 OpenMP Bitset Functional Diversity: CWM, FDis, RaoQ
// [[Rcpp::export(rng = false)]]
List functional_traits_cpp(RawVector bits_raw,
                           double n_cells_d,
                           int n_sp,
                           NumericMatrix traits_raw,
                           NumericMatrix traits_std,
                           NumericMatrix dist_mat,
                           bool compute_cwm = true,
                           bool compute_fdis = true,
                           bool compute_raoq = true,
                           int n_threads = 1) {
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W_sp = static_cast<size_t>((n_sp + 63) / 64);
  if (static_cast<size_t>(bits_raw.size()) != n_cells * W_sp * 8ULL) stop("`bits_raw` size mismatch.");
  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();

  int n_tr_raw = compute_cwm  ? traits_raw.ncol() : 0;
  int n_tr_std = compute_fdis ? traits_std.ncol() : 0;

  // Row-major contiguous copies for cache-friendly inner loops
  std::vector<double> T_raw, T_std, D_tr;
  if (compute_cwm) {
    T_raw.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_tr_raw));
    const double* p = REAL(traits_raw);
    for (int s = 0; s < n_sp; ++s)
      for (int t = 0; t < n_tr_raw; ++t)
        T_raw[static_cast<size_t>(s) * static_cast<size_t>(n_tr_raw) + static_cast<size_t>(t)] =
          p[static_cast<size_t>(t) * static_cast<size_t>(n_sp) + static_cast<size_t>(s)];
  }
  if (compute_fdis) {
    T_std.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_tr_std));
    const double* p = REAL(traits_std);
    for (int s = 0; s < n_sp; ++s)
      for (int t = 0; t < n_tr_std; ++t)
        T_std[static_cast<size_t>(s) * static_cast<size_t>(n_tr_std) + static_cast<size_t>(t)] =
          p[static_cast<size_t>(t) * static_cast<size_t>(n_sp) + static_cast<size_t>(s)];
  }
  if (compute_raoq) {
    D_tr.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_sp));
    const double* p = REAL(dist_mat);
    for (int a = 0; a < n_sp; ++a)
      for (int b = 0; b < n_sp; ++b)
        D_tr[static_cast<size_t>(a) * static_cast<size_t>(n_sp) + static_cast<size_t>(b)] =
          p[static_cast<size_t>(b) * static_cast<size_t>(n_sp) + static_cast<size_t>(a)];
  }

  NumericMatrix cwm_out = compute_cwm ? NumericMatrix(static_cast<int>(n_cells), n_tr_raw) : NumericMatrix(0, 0);
  if (compute_cwm) std::fill(cwm_out.begin(), cwm_out.end(), NA_REAL);
  NumericVector fdis_out = compute_fdis ? NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL) : NumericVector(0);
  NumericVector raoq_out = compute_raoq ? NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL) : NumericVector(0);

  double* cwm_p  = compute_cwm  ? REAL(cwm_out)  : nullptr;
  double* fdis_p = compute_fdis ? REAL(fdis_out) : nullptr;
  double* raoq_p = compute_raoq ? REAL(raoq_out) : nullptr;

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    bool local_ok = true;
    std::vector<int> sp_idx;
    std::vector<double> c_sum;
    std::vector<int>    c_cnt;
    try {
      sp_idx.reserve(static_cast<size_t>(n_sp));
      c_sum.resize(static_cast<size_t>(std::max(1, n_tr_std)));
      c_cnt.resize(static_cast<size_t>(std::max(1, n_tr_std)));
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(n_cells); ++ii) {
      if (!local_ok || omp_err.has_error()) continue;
      try {
      size_t i = static_cast<size_t>(ii);
      const uint64_t* row = bits + i * W_sp;
      sp_idx.clear();
      for (size_t w = 0; w < W_sp; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) {
          sp_idx.push_back(base + ctz64_v2(u));
          u &= (u - 1ULL);
        }
      }
      int k = static_cast<int>(sp_idx.size());
      if (k == 0) continue;

      if (compute_cwm) {
        for (int t = 0; t < n_tr_raw; ++t) {
          double sm = 0.0;
          int cnt = 0;
          for (int a = 0; a < k; ++a) {
            double v = T_raw[static_cast<size_t>(sp_idx[static_cast<size_t>(a)]) * static_cast<size_t>(n_tr_raw) + static_cast<size_t>(t)];
            if (std::isfinite(v)) { sm += v; ++cnt; }
          }
          if (cnt > 0) cwm_p[static_cast<size_t>(t) * n_cells + i] = sm / static_cast<double>(cnt);
        }
      }

      if (compute_fdis) {
        if (k == 1) {
          fdis_p[i] = 0.0;
        } else {
          std::fill(c_sum.begin(), c_sum.end(), 0.0);
          std::fill(c_cnt.begin(), c_cnt.end(), 0);
          for (int a = 0; a < k; ++a) {
            const double* trow = T_std.data() + static_cast<size_t>(sp_idx[static_cast<size_t>(a)]) * static_cast<size_t>(n_tr_std);
            for (int t = 0; t < n_tr_std; ++t) {
              if (std::isfinite(trow[t])) { c_sum[static_cast<size_t>(t)] += trow[t]; ++c_cnt[static_cast<size_t>(t)]; }
            }
          }
          for (int t = 0; t < n_tr_std; ++t) {
            c_sum[static_cast<size_t>(t)] = (c_cnt[static_cast<size_t>(t)] > 0) ? (c_sum[static_cast<size_t>(t)] / static_cast<double>(c_cnt[static_cast<size_t>(t)])) : NA_REAL;
          }
          double d_tot = 0.0;
          int ok_sp = 0;
          for (int a = 0; a < k; ++a) {
            const double* trow = T_std.data() + static_cast<size_t>(sp_idx[static_cast<size_t>(a)]) * static_cast<size_t>(n_tr_std);
            double sq = 0.0;
            int nd = 0;
            for (int t = 0; t < n_tr_std; ++t) {
              if (std::isfinite(trow[t]) && std::isfinite(c_sum[static_cast<size_t>(t)])) {
                double df = trow[t] - c_sum[static_cast<size_t>(t)];
                sq += df * df;
                ++nd;
              }
            }
            if (nd > 0) { d_tot += std::sqrt(sq); ++ok_sp; }
          }
          if (ok_sp > 0) fdis_p[i] = d_tot / static_cast<double>(ok_sp);
        }
      }

      if (compute_raoq) {
        if (k == 1) {
          raoq_p[i] = 0.0;
        } else {
          double sm = 0.0;
          for (int a = 0; a < k; ++a) {
            const double* drow = D_tr.data() + static_cast<size_t>(sp_idx[static_cast<size_t>(a)]) * static_cast<size_t>(n_sp);
            for (int b = a + 1; b < k; ++b) {
              double d = drow[sp_idx[static_cast<size_t>(b)]];
              if (std::isfinite(d)) sm += d;
            }
          }
          // Presence-absence Rao's Q: sum_{u,v} (1/k)*(1/k)*d(u,v) = 2 * sum_{u<v} d(u,v) / k^2
          raoq_p[i] = (2.0 * sm) / (static_cast<double>(k) * static_cast<double>(k));
        }
      }
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  return List::create(_["CWM"] = cwm_out, _["FDis"] = fdis_out, _["RaoQ"] = raoq_out);
}
