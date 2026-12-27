#include <Rcpp.h>
#include "fb_omp_guard.h"
#include "fb_packed_words.h"
#include "fb_simd_popcnt.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static FB_ALWAYS_INLINE int popcount64(uint64_t x) noexcept {
  return fb_simd::popcnt64(x);
}

static FB_ALWAYS_INLINE int ctz64(uint64_t x) noexcept {
  return fb_simd::ctz64(x);
}

// Fast, deterministic, high-quality splitmix64 + xoshiro256** PRNG
struct Xoshiro256 {
  uint64_t s[4];

  static inline uint64_t splitmix64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }

  explicit Xoshiro256(uint64_t seed) noexcept {
    uint64_t x = seed;
    s[0] = splitmix64(x);
    s[1] = splitmix64(x);
    s[2] = splitmix64(x);
    s[3] = splitmix64(x);
  }

  static inline uint64_t rotl(uint64_t x, int k) noexcept {
    return (x << k) | (x >> (64 - k));
  }

  inline uint64_t next_u64() noexcept {
    const uint64_t result = rotl(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return result;
  }

  // Unbiased bounded integer in [0, bound)
  inline uint64_t next_below(uint64_t bound) noexcept {
    if (bound <= 1ULL) return 0ULL;
    uint64_t threshold = (-bound) % bound;
    for (;;) {
      uint64_t r = next_u64();
      if (r >= threshold) return r % bound;
    }
  }
};

static FB_ALWAYS_INLINE bool has_bit_overlap(const uint64_t* a, const uint64_t* b, size_t W) noexcept {
  for (size_t w = 0; w < W; ++w) {
    if ((a[w] & b[w]) != 0ULL) return true;
  }
  return false;
}

// One Strona et al. (2014) Curveball trade on row bitsets (in-place)
static FB_ALWAYS_INLINE void curveball_one_trade(uint64_t* mat,
                                       size_t n_occ,
                                       size_t W,
                                       Xoshiro256& rng,
                                       std::vector<int>& pool) {
  size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_occ)));
  size_t r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_occ - 1)));
  if (r2 >= r1) ++r2;

  uint64_t* p1 = mat + r1 * W;
  uint64_t* p2 = mat + r2 * W;

  int k1 = 0, k2 = 0;
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    k1 += popcount64(p1[w] & d);
    k2 += popcount64(p2[w] & d);
  }
  if (k1 == 0 || k2 == 0) return;

  pool.clear();
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    int base = static_cast<int>(w << 6);
    uint64_t u = d;
    while (u) {
      int b = ctz64(u);
      pool.push_back(base + b);
      u &= (u - 1ULL);
    }
    // Clear differing bits from both rows
    p1[w] &= ~d;
    p2[w] &= ~d;
  }

  int total = k1 + k2;
  // Partial Fisher-Yates for first k1 elements -> row r1; remaining k2 -> row r2
  for (int i = 0; i < k1; ++i) {
    int j = i + static_cast<int>(rng.next_below(static_cast<uint64_t>(total - i)));
    std::swap(pool[static_cast<size_t>(i)], pool[static_cast<size_t>(j)]);
  }
  for (int i = 0; i < k1; ++i) {
    int s = pool[static_cast<size_t>(i)];
    p1[static_cast<size_t>(s >> 6)] |= (1ULL << (s & 63));
  }
  for (int i = k1; i < total; ++i) {
    int s = pool[static_cast<size_t>(i)];
    p2[static_cast<size_t>(s >> 6)] |= (1ULL << (s & 63));
  }
}

struct DisjointSet {
  std::vector<int32_t> parent;
  std::vector<int32_t> rank;

  void reset(size_t n) {
    parent.resize(n);
    rank.assign(n, 0);
    for (size_t i = 0; i < n; ++i) parent[i] = static_cast<int32_t>(i);
  }

  int32_t find(int32_t x) noexcept {
    while (parent[static_cast<size_t>(x)] != x) {
      parent[static_cast<size_t>(x)] = parent[static_cast<size_t>(parent[static_cast<size_t>(x)])];
      x = parent[static_cast<size_t>(x)];
    }
    return x;
  }

  void unite(int32_t a, int32_t b) noexcept {
    a = find(a);
    b = find(b);
    if (a == b) return;
    if (rank[static_cast<size_t>(a)] < rank[static_cast<size_t>(b)]) std::swap(a, b);
    parent[static_cast<size_t>(b)] = a;
    if (rank[static_cast<size_t>(a)] == rank[static_cast<size_t>(b)]) rank[static_cast<size_t>(a)]++;
  }
};

// Strict ingress check for cell-major uint64 bit-packed matrices:
// verifies exact byte length and zero unused padding bits when (n_sp % 64) != 0.
static inline void validate_packed_bits_strict(const RawVector& bits_raw,
                                               size_t n_cells,
                                               int n_sp,
                                               const char* ctx) {
  if (n_sp < 0) stop(std::string(ctx) + ": `n_sp` must be non-negative.");
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  if (W && n_cells > std::numeric_limits<size_t>::max() / sizeof(uint64_t) / W) {
    stop(std::string(ctx) + ": bit-packed dimensions exceed the addressable byte length.");
  }
  size_t expected_bytes = n_cells * W * sizeof(uint64_t);
  if (static_cast<size_t>(bits_raw.size()) != expected_bytes) {
    stop(std::string(ctx) + ": bit-packed buffer byte length does not match n_cells * ceil(n_sp/64) * 8.");
  }
  if (n_cells == 0 || W == 0) return;
  int rem = n_sp & 63;
  if (rem != 0) {
    uint64_t invalid_mask = ~((1ULL << rem) - 1ULL);
    const unsigned char* bytes = RAW_RO(bits_raw);
    for (size_t i = 0; i < n_cells; ++i) {
      const uint64_t word = fb_bits::load_word(bytes, i * W + W - 1U);
      if ((word & invalid_mask) != 0ULL) {
        stop(std::string(ctx) + ": dirty padding bits detected beyond declared `n_sp`.");
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void alpha_pass1_chunk_impl(const uint64_t* bits, const uint64_t* ebits,
                                          const double* av, const double* el,
                                          size_t i0, size_t i1, size_t W,
                                          int n_sp, size_t n_edges,
                                          bool has_tree, bool proportional_pd, double tot_tree_len,
                                          double* sr_p, double* pd_p,
                                          double* sp_loc, double* cl_loc) noexcept {
  std::fill(sp_loc, sp_loc + static_cast<size_t>(n_sp), 0.0);
  if (has_tree) std::fill(cl_loc, cl_loc + n_edges, 0.0);

  for (size_t i = i0; i < i1; ++i) {
    const uint64_t* cb = bits + i * W;
    int rich = 0;
    double a_i = av[i];
    for (size_t w = 0; w < W; ++w) {
      uint64_t u = cb[w];
      if (!u) continue;
      rich += popcount64(u);
      size_t base = w << 6;
      while (u) {
        int b_idx = ctz64(u);
        sp_loc[base + static_cast<size_t>(b_idx)] += a_i;
        u &= (u - 1ULL);
      }
    }
    sr_p[i] = static_cast<double>(rich);
    if (has_tree) {
      if (rich == 0) {
        pd_p[i] = 0.0;
      } else {
        double pd_acc = 0.0;
        for (size_t e = 0; e < n_edges; ++e) {
          if (has_bit_overlap(cb, ebits + e * W, W)) {
            pd_acc += el[e];
            cl_loc[e] += a_i;
          }
        }
        pd_p[i] = (proportional_pd && tot_tree_len > 0.0) ? (pd_acc / tot_tree_len) : pd_acc;
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void alpha_pass2_range_impl(const uint64_t* bits, const uint64_t* ebits,
                                          const double* sr_p, const double* w_sp,
                                          const double* w_cl_main, const double* w_cl_dom,
                                          const double* w_cl_lo, const double* w_cl_hi,
                                          size_t i0, size_t i1, size_t W, size_t n_edges,
                                          bool has_tree, bool has_ext_range,
                                          double* we_p, double* cwe_p,
                                          double* pe_p, double* ped_p, double* pel_p, double* peh_p) noexcept {
  for (size_t i = i0; i < i1; ++i) {
    double r_i = sr_p[i];
    if (r_i <= 0.0) {
      we_p[i] = 0.0;
      cwe_p[i] = 0.0;
      if (has_tree) {
        pe_p[i] = 0.0;
        if (has_ext_range) { ped_p[i] = 0.0; pel_p[i] = 0.0; peh_p[i] = 0.0; }
      }
      continue;
    }
    const uint64_t* cb = bits + i * W;
    double w_acc = 0.0;
    for (size_t w = 0; w < W; ++w) {
      uint64_t u = cb[w];
      size_t base = w << 6;
      while (u) {
        int b = ctz64(u);
        w_acc += w_sp[base + static_cast<size_t>(b)];
        u &= (u - 1ULL);
      }
    }
    we_p[i]  = w_acc;
    cwe_p[i] = w_acc / r_i;

    if (has_tree) {
      double p_m = 0.0, p_d = 0.0, p_l = 0.0, p_h = 0.0;
      for (size_t e = 0; e < n_edges; ++e) {
        if (has_bit_overlap(cb, ebits + e * W, W)) {
          p_m += w_cl_main[e];
          if (has_ext_range) {
            p_d += w_cl_dom[e];
            p_l += w_cl_lo[e];
            p_h += w_cl_hi[e];
          }
        }
      }
      pe_p[i] = p_m;
      if (has_ext_range) {
        ped_p[i] = p_d;
        pel_p[i] = p_l;
        peh_p[i] = p_h;
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void beta_temporal_range_impl(const uint64_t* b0, const uint64_t* b1,
                                            const uint64_t* eb, const double* el,
                                            size_t i0, size_t i1, size_t W, size_t n_edges,
                                            bool has_tree, bool minimal_dispersal, int family_code,
                                            double* t_tot, double* t_rep, double* t_ric, double* t_rat,
                                            double* p_tot, double* p_rep, double* p_ric, double* p_rat) noexcept {
  for (size_t i = i0; i < i1; ++i) {
    const uint64_t* r0 = b0 + i * W;
    const uint64_t* r1 = b1 + i * W;

    double a = 0.0, b = 0.0, c = 0.0;
    for (size_t w = 0; w < W; ++w) {
      uint64_t u0 = r0[w];
      uint64_t u1 = minimal_dispersal ? (u0 & r1[w]) : r1[w];
      a += static_cast<double>(popcount64(u0 & u1));
      b += static_cast<double>(popcount64(u0 & ~u1));
      c += static_cast<double>(popcount64(~u0 & u1));
    }
    double den = a + b + c;
    if (den > 0.0) {
      double bt, br, bn;
      if (family_code == 0) {
        bt = (b + c) / den;
        br = (2.0 * std::min(b, c)) / den;
        bn = std::abs(b - c) / den;
      } else {
        double d_sor = 2.0 * a + b + c;
        double d_sim = a + std::min(b, c);
        bt = (b + c) / d_sor;
        br = (d_sim > 0.0) ? (std::min(b, c) / d_sim) : 0.0;
        bn = bt - br;
      }
      t_tot[i] = bt;
      t_rep[i] = br;
      t_ric[i] = bn;
      t_rat[i] = (bt > 0.0) ? (br / bt) : NA_REAL;
    }

    if (has_tree && den > 0.0) {
      double ap = 0.0, bp = 0.0, cp = 0.0;
      for (size_t e = 0; e < n_edges; ++e) {
        const uint64_t* ew = eb + e * W;
        bool in0 = false, in1 = false;
        for (size_t w = 0; w < W; ++w) {
          uint64_t u0 = r0[w];
          uint64_t u1 = minimal_dispersal ? (u0 & r1[w]) : r1[w];
          if ((u0 & ew[w]) != 0ULL) in0 = true;
          if ((u1 & ew[w]) != 0ULL) in1 = true;
          if (in0 && in1) break;
        }
        if (in0 && in1) ap += el[e];
        else if (in0)   bp += el[e];
        else if (in1)   cp += el[e];
      }
      double den_p = ap + bp + cp;
      if (den_p > 0.0) {
        double bt, br, bn;
        if (family_code == 0) {
          bt = (bp + cp) / den_p;
          br = (2.0 * std::min(bp, cp)) / den_p;
          bn = std::abs(bp - cp) / den_p;
        } else {
          double d_sor = 2.0 * ap + bp + cp;
          double d_sim = ap + std::min(bp, cp);
          bt = (bp + cp) / d_sor;
          br = (d_sim > 0.0) ? (std::min(bp, cp) / d_sim) : 0.0;
          bn = bt - br;
        }
        p_tot[i] = bt;
        p_rep[i] = br;
        p_ric[i] = bn;
        p_rat[i] = (bt > 0.0) ? (br / bt) : NA_REAL;
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void curveball_step_trades_impl(uint64_t* mat, size_t n_occ, int n_sp,
                                              size_t W, int n_trades, int seed) {
  Xoshiro256 rng(static_cast<uint64_t>(seed) + 1ULL);
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(n_sp));
  for (int t = 0; t < n_trades; ++t) {
    curveball_one_trade(mat, n_occ, W, rng, pool);
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void canape_v1_chain_impl(int ch, int n_sim,
                                        const uint64_t* orig_bits, const uint64_t* ebits,
                                        const double* av, const double* lo, const double* la,
                                        size_t no, int n_sp, size_t W, size_t ne,
                                        int burnin_trades, int thin_trades, int seed,
                                        const std::vector<double>& obs_pe_o,
                                        const std::vector<double>& obs_pe_a,
                                        const std::vector<double>& obs_rpe,
                                        std::vector<int32_t>& go,
                                        std::vector<int32_t>& ga,
                                        std::vector<int32_t>& gr,
                                        std::vector<int32_t>& lr) {
  std::vector<uint64_t> mat(no * W);
  std::memcpy(mat.data(), orig_bits, no * W * sizeof(uint64_t));

  Xoshiro256 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(ch + 1) * 1000003ULL);
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(n_sp));

  for (int t = 0; t < burnin_trades; ++t) {
    curveball_one_trade(mat.data(), no, W, rng, pool);
  }

  std::vector<double> sim_pe_o(no), sim_pe_a(no), sim_rpe(no);
  std::vector<double> c_rng(ne), c_wo(ne), c_wa(ne);

  for (int s = 0; s < n_sim; ++s) {
    if (s > 0) {
      for (int t = 0; t < thin_trades; ++t) {
        curveball_one_trade(mat.data(), no, W, rng, pool);
      }
    }
    c_rng.assign(ne, 0.0);
    for (size_t i = 0; i < no; ++i) {
      const uint64_t* cb = mat.data() + i * W;
      double a_i = av[i];
      for (size_t e = 0; e < ne; ++e) {
        if (has_bit_overlap(cb, ebits + e * W, W)) c_rng[e] += a_i;
      }
    }
    for (size_t e = 0; e < ne; ++e) {
      double inv = (c_rng[e] > 0.0) ? (1.0 / c_rng[e]) : 0.0;
      c_wo[e] = lo[e] * inv;
      c_wa[e] = la[e] * inv;
    }
    for (size_t i = 0; i < no; ++i) {
      const uint64_t* cb = mat.data() + i * W;
      double po = 0.0, pa = 0.0;
      for (size_t e = 0; e < ne; ++e) {
        if (has_bit_overlap(cb, ebits + e * W, W)) {
          po += c_wo[e];
          pa += c_wa[e];
        }
      }
      sim_pe_o[i] = po;
      sim_pe_a[i] = pa;
      sim_rpe[i]  = (pa > 0.0) ? (po / pa) : NA_REAL;
    }
    for (size_t i = 0; i < no; ++i) {
      double eo = 1e-12 * std::max(std::abs(obs_pe_o[i]), std::abs(sim_pe_o[i]));
      double ea = 1e-12 * std::max(std::abs(obs_pe_a[i]), std::abs(sim_pe_a[i]));
      if (sim_pe_o[i] >= obs_pe_o[i] - eo) go[i]++;
      if (sim_pe_a[i] >= obs_pe_a[i] - ea) ga[i]++;
      if (std::isfinite(obs_rpe[i]) && std::isfinite(sim_rpe[i])) {
        double er = 1e-12 * std::max(std::abs(obs_rpe[i]), std::abs(sim_rpe[i]));
        if (sim_rpe[i] >= obs_rpe[i] - er) gr[i]++;
        if (sim_rpe[i] <= obs_rpe[i] + er) lr[i]++;
      }
    }
  }
}

static void alpha_pass1_chunk_scalar(const uint64_t* bits, const uint64_t* ebits,
                                     const double* av, const double* el,
                                     size_t i0, size_t i1, size_t W,
                                     int n_sp, size_t n_edges,
                                     bool has_tree, bool proportional_pd, double tot_tree_len,
                                     double* sr_p, double* pd_p,
                                     double* sp_loc, double* cl_loc) noexcept {
  alpha_pass1_chunk_impl<0>(bits, ebits, av, el, i0, i1, W, n_sp, n_edges,
                            has_tree, proportional_pd, tot_tree_len, sr_p, pd_p, sp_loc, cl_loc);
}

static void alpha_pass2_range_scalar(const uint64_t* bits, const uint64_t* ebits,
                                     const double* sr_p, const double* w_sp,
                                     const double* w_cl_main, const double* w_cl_dom,
                                     const double* w_cl_lo, const double* w_cl_hi,
                                     size_t i0, size_t i1, size_t W, size_t n_edges,
                                     bool has_tree, bool has_ext_range,
                                     double* we_p, double* cwe_p,
                                     double* pe_p, double* ped_p, double* pel_p, double* peh_p) noexcept {
  alpha_pass2_range_impl<0>(bits, ebits, sr_p, w_sp, w_cl_main, w_cl_dom, w_cl_lo, w_cl_hi,
                            i0, i1, W, n_edges, has_tree, has_ext_range,
                            we_p, cwe_p, pe_p, ped_p, pel_p, peh_p);
}

static void beta_temporal_range_scalar(const uint64_t* b0, const uint64_t* b1,
                                       const uint64_t* eb, const double* el,
                                       size_t i0, size_t i1, size_t W, size_t n_edges,
                                       bool has_tree, bool minimal_dispersal, int family_code,
                                       double* t_tot, double* t_rep, double* t_ric, double* t_rat,
                                       double* p_tot, double* p_rep, double* p_ric, double* p_rat) noexcept {
  beta_temporal_range_impl<0>(b0, b1, eb, el, i0, i1, W, n_edges, has_tree, minimal_dispersal, family_code,
                              t_tot, t_rep, t_ric, t_rat, p_tot, p_rep, p_ric, p_rat);
}

static void curveball_step_trades_scalar(uint64_t* mat, size_t n_occ, int n_sp,
                                         size_t W, int n_trades, int seed) {
  curveball_step_trades_impl<0>(mat, n_occ, n_sp, W, n_trades, seed);
}

static void canape_v1_chain_scalar(int ch, int n_sim,
                                   const uint64_t* orig_bits, const uint64_t* ebits,
                                   const double* av, const double* lo, const double* la,
                                   size_t no, int n_sp, size_t W, size_t ne,
                                   int burnin_trades, int thin_trades, int seed,
                                   const std::vector<double>& obs_pe_o,
                                   const std::vector<double>& obs_pe_a,
                                   const std::vector<double>& obs_rpe,
                                   std::vector<int32_t>& go, std::vector<int32_t>& ga,
                                   std::vector<int32_t>& gr, std::vector<int32_t>& lr) {
  canape_v1_chain_impl<0>(ch, n_sim, orig_bits, ebits, av, lo, la, no, n_sp, W, ne,
                          burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe, go, ga, gr, lr);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT
static void alpha_pass1_chunk_avx2(const uint64_t* bits, const uint64_t* ebits,
                                   const double* av, const double* el,
                                   size_t i0, size_t i1, size_t W,
                                   int n_sp, size_t n_edges,
                                   bool has_tree, bool proportional_pd, double tot_tree_len,
                                   double* sr_p, double* pd_p,
                                   double* sp_loc, double* cl_loc) noexcept {
  alpha_pass1_chunk_impl<1>(bits, ebits, av, el, i0, i1, W, n_sp, n_edges,
                            has_tree, proportional_pd, tot_tree_len, sr_p, pd_p, sp_loc, cl_loc);
}

FB_TARGET_AVX2_POPCNT
static void alpha_pass2_range_avx2(const uint64_t* bits, const uint64_t* ebits,
                                   const double* sr_p, const double* w_sp,
                                   const double* w_cl_main, const double* w_cl_dom,
                                   const double* w_cl_lo, const double* w_cl_hi,
                                   size_t i0, size_t i1, size_t W, size_t n_edges,
                                   bool has_tree, bool has_ext_range,
                                   double* we_p, double* cwe_p,
                                   double* pe_p, double* ped_p, double* pel_p, double* peh_p) noexcept {
  alpha_pass2_range_impl<1>(bits, ebits, sr_p, w_sp, w_cl_main, w_cl_dom, w_cl_lo, w_cl_hi,
                            i0, i1, W, n_edges, has_tree, has_ext_range,
                            we_p, cwe_p, pe_p, ped_p, pel_p, peh_p);
}

FB_TARGET_AVX2_POPCNT
static void beta_temporal_range_avx2(const uint64_t* b0, const uint64_t* b1,
                                     const uint64_t* eb, const double* el,
                                     size_t i0, size_t i1, size_t W, size_t n_edges,
                                     bool has_tree, bool minimal_dispersal, int family_code,
                                     double* t_tot, double* t_rep, double* t_ric, double* t_rat,
                                     double* p_tot, double* p_rep, double* p_ric, double* p_rat) noexcept {
  beta_temporal_range_impl<1>(b0, b1, eb, el, i0, i1, W, n_edges, has_tree, minimal_dispersal, family_code,
                              t_tot, t_rep, t_ric, t_rat, p_tot, p_rep, p_ric, p_rat);
}

FB_TARGET_AVX2_POPCNT
static void curveball_step_trades_avx2(uint64_t* mat, size_t n_occ, int n_sp,
                                       size_t W, int n_trades, int seed) {
  curveball_step_trades_impl<1>(mat, n_occ, n_sp, W, n_trades, seed);
}

FB_TARGET_AVX2_POPCNT
static void canape_v1_chain_avx2(int ch, int n_sim,
                                 const uint64_t* orig_bits, const uint64_t* ebits,
                                 const double* av, const double* lo, const double* la,
                                 size_t no, int n_sp, size_t W, size_t ne,
                                 int burnin_trades, int thin_trades, int seed,
                                 const std::vector<double>& obs_pe_o,
                                 const std::vector<double>& obs_pe_a,
                                 const std::vector<double>& obs_rpe,
                                 std::vector<int32_t>& go, std::vector<int32_t>& ga,
                                 std::vector<int32_t>& gr, std::vector<int32_t>& lr) {
  canape_v1_chain_impl<1>(ch, n_sim, orig_bits, ebits, av, lo, la, no, n_sp, W, ne,
                          burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe, go, ga, gr, lr);
}
#endif

} // namespace

// [[Rcpp::export(rng = false)]]
void validate_cube_bits_u64_cpp(RawVector bits_raw, double n_cells_d, int n_sp) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 || std::floor(n_cells_d) != n_cells_d ||
      n_cells_d > static_cast<double>(R_XLEN_T_MAX)) {
    stop("`n_cells` must be a finite non-negative integer.");
  }
  validate_packed_bits_strict(bits_raw, static_cast<size_t>(n_cells_d), n_sp, "validate_cube_bits_u64_cpp");
}

// [[Rcpp::export(rng = false)]]
RawVector reverse_cube_words_cpp(const RawVector& bits) {
  if (bits.size() % 8 != 0) stop("Packed wire bytes must contain whole 64-bit words.");
  RawVector flipped(bits.size());
  const unsigned char* source = RAW_RO(bits);
  unsigned char* destination = RAW(flipped);
  for (R_xlen_t word = 0; word < bits.size(); word += 8) {
    std::reverse_copy(source + word, source + word + 8, destination + word);
  }
  return flipped;
}

// [[Rcpp::export(rng = false)]]
void validate_bitmat_eligibility_cpp(const RawVector& presence, const RawVector& eligibility) {
  if (presence.size() != eligibility.size()) stop("Packed eligibility must match the presence payload.");
  const unsigned char* present = RAW_RO(presence);
  const unsigned char* allowed = RAW_RO(eligibility);
  for (R_xlen_t i = 0; i < presence.size(); ++i) {
    if (present[i] & ~allowed[i]) stop("Observed presence lies outside packed eligible support.");
  }
}

// [[Rcpp::export(rng = false)]]
bool fastbiodiv_has_openmp_cpp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}

// [[Rcpp::export(rng = false)]]
RawVector read_cube_bin_cpp(std::string path, double n_cells_d, int n_sp) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 || std::floor(n_cells_d) != n_cells_d || n_sp < 0) {
    stop("Invalid cube dimensions in `read_cube_bin_cpp`.");
  }
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  size_t n_bytes = n_cells * W * sizeof(uint64_t);
  RawVector out(static_cast<R_xlen_t>(n_bytes));
  if (n_bytes == 0) return out;
  std::filesystem::path fpath = std::filesystem::u8path(path);
  std::ifstream ifs(fpath, std::ios::binary);
  if (!ifs) stop("Failed to open esm_cube binary file: " + path);
  ifs.read(reinterpret_cast<char*>(RAW(out)), static_cast<std::streamsize>(n_bytes));
  if (!ifs) stop("Unexpected EOF while reading esm_cube binary file: " + path);
  validate_packed_bits_strict(out, n_cells, n_sp, "read_cube_bin_cpp");
  return out;
}

// Subset canonical cell-major words without materialising a site-by-species matrix.
// [[Rcpp::export(rng = false)]]
List occupied_words_subset_cpp(const RawVector& bits_raw,
                               double n_cells_d,
                               int n_sp,
                               bool slice_bits) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 ||
      n_cells_d > std::numeric_limits<int>::max() || std::floor(n_cells_d) != n_cells_d) {
    stop("Invalid number of cells in occupied_words_subset_cpp.");
  }
  const size_t n_cells = static_cast<size_t>(n_cells_d);
  validate_packed_bits_strict(bits_raw, n_cells, n_sp, "occupied_words_subset_cpp");
  const size_t words_per_site = (static_cast<size_t>(n_sp) + 63U) / 64U;
  const unsigned char* input = RAW_RO(bits_raw);
  std::vector<uint64_t> present(words_per_site, 0);
  std::vector<int> occupied;
  for (size_t site = 0; site < n_cells; ++site) {
    uint64_t row_has_presence = 0;
    for (size_t word = 0; word < words_per_site; ++word) {
      const uint64_t value = fb_bits::load_word(input, site * words_per_site + word);
      present[word] |= value;
      row_has_presence |= value;
    }
    if (row_has_presence != 0) occupied.push_back(static_cast<int>(site) + 1);
  }

  std::vector<int> species;
  std::vector<size_t> packed_position(static_cast<size_t>(n_sp));
  for (int sp = 0; sp < n_sp; ++sp) {
    if ((present[static_cast<size_t>(sp) / 64U] & (1ULL << (sp % 64))) == 0) continue;
    packed_position[static_cast<size_t>(sp)] = species.size();
    species.push_back(sp + 1);
  }

  RawVector subset(0);
  if (slice_bits && !occupied.empty() && !species.empty()) {
    const size_t subset_words = (species.size() + 63U) / 64U;
    const size_t subset_bytes = subset_words * sizeof(uint64_t);
    subset = RawVector(static_cast<R_xlen_t>(occupied.size() * subset_bytes));
    unsigned char* output = RAW(subset);
    std::vector<uint64_t> row(subset_words);
    for (size_t i = 0; i < occupied.size(); ++i) {
      const size_t source_row = static_cast<size_t>(occupied[i] - 1) * words_per_site;
      unsigned char* destination = output + i * subset_bytes;
      if (species.size() == static_cast<size_t>(n_sp)) {
        std::memcpy(destination, input + source_row * sizeof(uint64_t), subset_bytes);
        continue;
      }
      std::fill(row.begin(), row.end(), 0);
      for (size_t word = 0; word < words_per_site; ++word) {
        uint64_t value = fb_bits::load_word(input, source_row + word);
        while (value != 0) {
          const size_t old_position = word * 64U + static_cast<size_t>(ctz64(value));
          const size_t new_position = packed_position[old_position];
          row[new_position / 64U] |= 1ULL << (new_position % 64U);
          value &= value - 1U;
        }
      }
      fb_bits::encode_words(destination, row);
    }
  }
  return List::create(Named("occ_idx") = occupied, Named("occ_sp") = species,
                      Named("occ_bits_raw") = subset);
}

// [[Rcpp::export(rng = false)]]
RawVector pack_matrix_u64_cpp(IntegerMatrix mat) {
  size_t n_cells = static_cast<size_t>(mat.nrow());
  size_t n_sp    = static_cast<size_t>(mat.ncol());
  size_t W       = (n_sp + 63ULL) / 64ULL;
  RawVector out(static_cast<R_xlen_t>(n_cells * W * sizeof(uint64_t)));
  if (n_cells == 0 || n_sp == 0) return out;
  unsigned char* dst = RAW(out);
  std::memset(dst, 0, n_cells * W * sizeof(uint64_t));

  const int* src = INTEGER(mat);
  for (size_t s = 0; s < n_sp; ++s) {
    const size_t byte_index = s >> 3;
    const unsigned int mask = 1U << (s & 7U);
    const int* col = src + s * n_cells;
    for (size_t i = 0; i < n_cells; ++i) {
      int v = col[i];
      if (v != NA_INTEGER && v > 0) {
        dst[i * W * sizeof(uint64_t) + byte_index] |= mask;
      }
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
IntegerMatrix unpack_species_u64_cpp(RawVector bits_raw, double n_cells_d, int n_sp, IntegerVector sp_idx_1based) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 || std::floor(n_cells_d) != n_cells_d || n_sp < 0) {
    stop("Invalid cube dimensions in `unpack_species_u64_cpp`.");
  }
  size_t n_cells = static_cast<size_t>(n_cells_d);
  validate_packed_bits_strict(bits_raw, n_cells, n_sp, "unpack_species_u64_cpp");
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  int n_req = sp_idx_1based.size();
  IntegerMatrix out(static_cast<int>(n_cells), n_req);
  if (n_cells == 0 || n_req == 0) return out;
  if (n_sp < 0) stop("`n_sp` must be non-negative.");
  if (n_cells > 0 && static_cast<size_t>(bits_raw.size()) < n_cells * W * sizeof(uint64_t)) {
    stop("`bits_raw` buffer size is smaller than expected.");
  }
  const unsigned char* src = RAW_RO(bits_raw);
  int* dst = INTEGER(out);

  for (int j = 0; j < n_req; ++j) {
    int sp1 = sp_idx_1based[j];
    if (sp1 == NA_INTEGER || sp1 < 1 || sp1 > n_sp) stop("Species index out of range or NA.");
    int s0 = sp1 - 1;
    size_t w = static_cast<size_t>(s0) >> 6;
    uint64_t mask = 1ULL << (s0 & 63);
    int* col = dst + static_cast<size_t>(j) * n_cells;
    for (size_t i = 0; i < n_cells; ++i) {
      col[i] = ((fb_bits::load_word(src, i * W + w) & mask) != 0ULL) ? 1 : 0;
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
RawVector pack_edge_desc_u64_cpp(List desc_list, int n_sp) {
  size_t n_edges = static_cast<size_t>(desc_list.size());
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  RawVector out(static_cast<R_xlen_t>(n_edges * W * sizeof(uint64_t)));
  if (n_edges == 0 || W == 0) return out;
  unsigned char* dst = RAW(out);
  std::memset(dst, 0, n_edges * W * sizeof(uint64_t));

  for (size_t e = 0; e < n_edges; ++e) {
    IntegerVector tips = desc_list[static_cast<R_xlen_t>(e)];
    for (int k = 0; k < tips.size(); ++k) {
      int s0 = tips[k] - 1;
      if (s0 >= 0 && s0 < n_sp) {
        dst[e * W * sizeof(uint64_t) + static_cast<size_t>(s0 >> 3)] |= 1U << (s0 & 7);
      }
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
List alpha_bitset_cpp(RawVector bits_raw,
                      double n_cells_d,
                      int n_sp,
                      NumericVector area_v,
                      bool has_tree,
                      RawVector edge_bits_raw,
                      NumericVector edge_len,
                      bool has_ext_range,
                      NumericVector ext_range_km2,
                      bool proportional_pd,
                      int n_threads = 1) {
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  validate_packed_bits_strict(bits_raw, n_cells, n_sp, "alpha_bitset_cpp");
  size_t n_edges = has_tree ? static_cast<size_t>(edge_len.size()) : 0ULL;
  if (has_tree) validate_packed_bits_strict(edge_bits_raw, n_edges, n_sp, "alpha_bitset_cpp(edge_bits)");

  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();
  const auto ebits_words = has_tree
    ? fb_bits::decode_words(RAW_RO(edge_bits_raw), edge_bits_raw.size())
    : std::vector<uint64_t>{};
  const uint64_t* ebits = ebits_words.data();
  const double* av = REAL(area_v);
  const double* el = has_tree ? REAL(edge_len) : nullptr;

  NumericVector sr(static_cast<R_xlen_t>(n_cells));
  NumericVector pd(has_tree ? static_cast<R_xlen_t>(n_cells) : 0);
  NumericVector we(static_cast<R_xlen_t>(n_cells));
  NumericVector cwe(static_cast<R_xlen_t>(n_cells));
  NumericVector pe(has_tree ? static_cast<R_xlen_t>(n_cells) : 0);
  NumericVector pe_dom((has_tree && has_ext_range) ? static_cast<R_xlen_t>(n_cells) : 0);
  NumericVector pe_lo((has_tree && has_ext_range) ? static_cast<R_xlen_t>(n_cells) : 0);
  NumericVector pe_hi((has_tree && has_ext_range) ? static_cast<R_xlen_t>(n_cells) : 0);

  double* sr_p  = REAL(sr);
  double* pd_p  = has_tree ? REAL(pd) : nullptr;
  double* we_p  = REAL(we);
  double* cwe_p = REAL(cwe);
  double* pe_p  = has_tree ? REAL(pe) : nullptr;
  double* ped_p = (has_tree && has_ext_range) ? REAL(pe_dom) : nullptr;
  double* pel_p = (has_tree && has_ext_range) ? REAL(pe_lo)  : nullptr;
  double* peh_p = (has_tree && has_ext_range) ? REAL(pe_hi)  : nullptr;

  double tot_tree_len = 0.0;
  if (has_tree) {
    for (size_t e = 0; e < n_edges; ++e) tot_tree_len += el[e];
  }

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Pass 1: Bounded-RAM streaming waves over fixed logical chunks (CHUNK = 1024),
  // merged serially in exact ascending chunk order -> bit-identical 1T == NT with O(nt) RAM!
  std::vector<double> sp_area_dom(static_cast<size_t>(n_sp), 0.0);
  std::vector<double> cl_area_dom(n_edges, 0.0);

  static constexpr size_t CHUNK = 1024ULL;
  const size_t n_chunks = (n_cells + CHUNK - 1ULL) / CHUNK;
  const size_t w_batch = std::min<size_t>(
    n_chunks,
    (nt > 1) ? std::max<size_t>(static_cast<size_t>(nt) * 4ULL, 8ULL) : 1ULL
  );
  std::vector<std::vector<double>> sp_wave(w_batch, std::vector<double>(static_cast<size_t>(n_sp), 0.0));
  std::vector<std::vector<double>> cl_wave(has_tree ? w_batch : 0ULL, std::vector<double>(n_edges, 0.0));

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
  for (size_t b0 = 0; b0 < n_chunks; b0 += w_batch) {
    const size_t wave_len = std::min<size_t>(w_batch, n_chunks - b0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && wave_len > 1)
#endif
    for (int64_t wi = 0; wi < static_cast<int64_t>(wave_len); ++wi) {
      size_t slot = static_cast<size_t>(wi);
      size_t b = b0 + slot;
      size_t i0 = b * CHUNK;
      size_t i1 = std::min(n_cells, i0 + CHUNK);
      double* sp_loc = sp_wave[slot].data();
      double* cl_loc = has_tree ? cl_wave[slot].data() : nullptr;
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        alpha_pass1_chunk_avx2(bits, ebits, av, el, i0, i1, W, n_sp, n_edges,
                               has_tree, proportional_pd, tot_tree_len, sr_p, pd_p, sp_loc, cl_loc);
      } else
#endif
      {
        alpha_pass1_chunk_scalar(bits, ebits, av, el, i0, i1, W, n_sp, n_edges,
                                 has_tree, proportional_pd, tot_tree_len, sr_p, pd_p, sp_loc, cl_loc);
      }
    }

    for (size_t slot = 0; slot < wave_len; ++slot) {
      const double* sp_c = sp_wave[slot].data();
      for (size_t s = 0; s < static_cast<size_t>(n_sp); ++s) sp_area_dom[s] += sp_c[s];
      if (has_tree) {
        const double* cl_c = cl_wave[slot].data();
        for (size_t e = 0; e < n_edges; ++e) cl_area_dom[e] += cl_c[e];
      }
    }
  }

  // Compute exact species & clade inverse-range weights
  std::vector<double> w_sp(static_cast<size_t>(n_sp), 0.0);
  std::vector<double> sp_area_full(static_cast<size_t>(n_sp), 0.0);
  if (has_ext_range) {
    const double* exr = REAL(ext_range_km2);
    for (size_t s = 0; s < static_cast<size_t>(n_sp); ++s) {
      double af = std::max(exr[s], sp_area_dom[s]);
      sp_area_full[s] = af;
      w_sp[s] = (af > 0.0) ? (1.0 / af) : 0.0;
    }
  } else {
    for (size_t s = 0; s < static_cast<size_t>(n_sp); ++s) {
      sp_area_full[s] = sp_area_dom[s];
      w_sp[s] = (sp_area_dom[s] > 0.0) ? (1.0 / sp_area_dom[s]) : 0.0;
    }
  }

  std::vector<double> w_cl_main(n_edges, 0.0);
  std::vector<double> w_cl_dom(n_edges, 0.0);
  std::vector<double> w_cl_lo(n_edges, 0.0);
  std::vector<double> w_cl_hi(n_edges, 0.0);

  if (has_tree) {
    for (size_t e = 0; e < n_edges; ++e) {
      w_cl_dom[e] = (cl_area_dom[e] > 0.0) ? (el[e] / cl_area_dom[e]) : 0.0;
      if (!has_ext_range) {
        w_cl_main[e] = w_cl_dom[e];
      } else {
        const uint64_t* eb = ebits + e * W;
        double cl_max_mem = 0.0;
        double cl_sum_full = 0.0;
        double cl_sum_dom  = 0.0;
        for (size_t w = 0; w < W; ++w) {
          uint64_t u = eb[w];
          size_t base = w << 6;
          while (u) {
            int b = ctz64(u);
            size_t s = base + static_cast<size_t>(b);
            if (sp_area_full[s] > cl_max_mem) cl_max_mem = sp_area_full[s];
            cl_sum_full += sp_area_full[s];
            cl_sum_dom  += sp_area_dom[s];
            u &= (u - 1ULL);
          }
        }
        double ov_ratio = (cl_sum_dom > 0.0) ? std::min(1.0, cl_area_dom[e] / cl_sum_dom) : 1.0;
        double cl_proxy = std::max(cl_max_mem, std::min(cl_sum_full, cl_sum_full * ov_ratio));
        w_cl_main[e] = (cl_proxy   > 0.0) ? (el[e] / cl_proxy)   : 0.0;
        w_cl_lo[e]   = (cl_sum_full > 0.0) ? (el[e] / cl_sum_full) : 0.0;
        w_cl_hi[e]   = (cl_max_mem > 0.0) ? (el[e] / cl_max_mem) : 0.0;
      }
    }
  }

  // Pass 2: WE, CWE, PE (+ optional bounds)
#ifdef _OPENMP
  const int eff_nt2 = (nt > 1 && n_cells > 1ULL) ? std::min<int>(nt, static_cast<int>(n_cells)) : 1;
#pragma omp parallel num_threads(eff_nt2) if(eff_nt2 > 1)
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
        alpha_pass2_range_avx2(bits, ebits, sr_p, w_sp.data(),
                               w_cl_main.data(), w_cl_dom.data(), w_cl_lo.data(), w_cl_hi.data(),
                               i0, i1, W, n_edges, has_tree, has_ext_range,
                               we_p, cwe_p, pe_p, ped_p, pel_p, peh_p);
      } else
#endif
      {
        alpha_pass2_range_scalar(bits, ebits, sr_p, w_sp.data(),
                                 w_cl_main.data(), w_cl_dom.data(), w_cl_lo.data(), w_cl_hi.data(),
                                 i0, i1, W, n_edges, has_tree, has_ext_range,
                                 we_p, cwe_p, pe_p, ped_p, pel_p, peh_p);
      }
    }
  }

  if (!has_tree) {
    return List::create(_["SR"] = sr, _["WE"] = we, _["CWE"] = cwe);
  }
  if (!has_ext_range) {
    return List::create(_["SR"] = sr, _["WE"] = we, _["CWE"] = cwe,
                        _["PD"] = pd, _["PE"] = pe);
  }
  return List::create(_["SR"] = sr, _["WE"] = we, _["CWE"] = cwe,
                      _["PD"] = pd, _["PE"] = pe, _["PE_within_domain"] = pe_dom,
                      _["PE_bound_lo"] = pe_lo, _["PE_bound_hi"] = pe_hi);
}

// [[Rcpp::export(rng = false)]]
List beta_temporal_cpp(RawVector cur_raw,
                       RawVector fut_raw,
                       double n_cells_d,
                       int n_sp,
                       bool has_tree,
                       RawVector edge_bits_raw,
                       NumericVector edge_len,
                       bool minimal_dispersal,
                       int family_code,
                       int n_threads = 1) {
  size_t n_cells = static_cast<size_t>(n_cells_d);
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  validate_packed_bits_strict(cur_raw, n_cells, n_sp, "beta_temporal_cpp(cur)");
  validate_packed_bits_strict(fut_raw, n_cells, n_sp, "beta_temporal_cpp(fut)");
  size_t n_edges = has_tree ? static_cast<size_t>(edge_len.size()) : 0ULL;
  if (has_tree) validate_packed_bits_strict(edge_bits_raw, n_edges, n_sp, "beta_temporal_cpp(edge_bits)");

  const auto b0_words = fb_bits::decode_words(RAW_RO(cur_raw), cur_raw.size());
  const uint64_t* b0 = b0_words.data();
  const auto b1_words = fb_bits::decode_words(RAW_RO(fut_raw), fut_raw.size());
  const uint64_t* b1 = b1_words.data();
  const auto eb_words = has_tree
    ? fb_bits::decode_words(RAW_RO(edge_bits_raw), edge_bits_raw.size())
    : std::vector<uint64_t>{};
  const uint64_t* eb = eb_words.data();
  const double* el   = has_tree ? REAL(edge_len) : nullptr;

  NumericVector td_tot(static_cast<R_xlen_t>(n_cells), NA_REAL);
  NumericVector td_rep(static_cast<R_xlen_t>(n_cells), NA_REAL);
  NumericVector td_ric(static_cast<R_xlen_t>(n_cells), NA_REAL);
  NumericVector td_rat(static_cast<R_xlen_t>(n_cells), NA_REAL);

  NumericVector pd_tot(has_tree ? static_cast<R_xlen_t>(n_cells) : 0, NA_REAL);
  NumericVector pd_rep(has_tree ? static_cast<R_xlen_t>(n_cells) : 0, NA_REAL);
  NumericVector pd_ric(has_tree ? static_cast<R_xlen_t>(n_cells) : 0, NA_REAL);
  NumericVector pd_rat(has_tree ? static_cast<R_xlen_t>(n_cells) : 0, NA_REAL);

  double* t_tot = REAL(td_tot); double* t_rep = REAL(td_rep);
  double* t_ric = REAL(td_ric); double* t_rat = REAL(td_rat);
  double* p_tot = has_tree ? REAL(pd_tot) : nullptr;
  double* p_rep = has_tree ? REAL(pd_rep) : nullptr;
  double* p_ric = has_tree ? REAL(pd_ric) : nullptr;
  double* p_rat = has_tree ? REAL(pd_rat) : nullptr;

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
#ifdef _OPENMP
  const int eff_nt = (nt > 1 && n_cells > 1ULL) ? std::min<int>(nt, static_cast<int>(n_cells)) : 1;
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
        beta_temporal_range_avx2(b0, b1, eb, el, i0, i1, W, n_edges,
                                 has_tree, minimal_dispersal, family_code,
                                 t_tot, t_rep, t_ric, t_rat, p_tot, p_rep, p_ric, p_rat);
      } else
#endif
      {
        beta_temporal_range_scalar(b0, b1, eb, el, i0, i1, W, n_edges,
                                   has_tree, minimal_dispersal, family_code,
                                   t_tot, t_rep, t_ric, t_rat, p_tot, p_rep, p_ric, p_rat);
      }
    }
  }

  if (has_tree) {
    return List::create(
      _["Btotal_TD"] = td_tot, _["Brepl_TD"] = td_rep,
      _["Brich_TD"] = td_ric, _["Bratio_TD"] = td_rat,
      _["Btotal_PD"] = pd_tot, _["Brepl_PD"] = pd_rep,
      _["Brich_PD"] = pd_ric, _["Bratio_PD"] = pd_rat);
  }
  return List::create(
    _["Btotal_TD"] = td_tot,
    _["Brepl_TD"]  = td_rep,
    _["Brich_TD"]  = td_ric,
    _["Bratio_TD"] = td_rat
  );
}

// [[Rcpp::export(rng = false)]]
RawVector curveball_step_cpp(RawVector bits_raw, int n_occ, int n_sp, int n_trades, int seed = 123) {
  if (n_occ < 0 || n_sp < 0) stop("Invalid dimensions in `curveball_step_cpp`.");
  validate_packed_bits_strict(bits_raw, static_cast<size_t>(n_occ), n_sp, "curveball_step_cpp");
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  RawVector out = clone(bits_raw);
  if (n_occ < 2 || n_sp < 2 || n_trades <= 0) return out;
  auto words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  uint64_t* mat = words.data();
#if FB_HAS_X86_RUNTIME_SIMD
  if (fb_simd::use_avx2_popcnt()) {
    curveball_step_trades_avx2(mat, static_cast<size_t>(n_occ), n_sp, W, n_trades, seed);
  } else
#endif
  {
    curveball_step_trades_scalar(mat, static_cast<size_t>(n_occ), n_sp, W, n_trades, seed);
  }
  fb_bits::encode_words(RAW(out), words);
  return out;
}

// [[Rcpp::export(rng = false)]]
List canape_curveball_cpp(RawVector occ_bits_raw,
                          int n_occ,
                          int n_sp,
                          NumericVector area_occ,
                          RawVector edge_bits_raw,
                          NumericVector edge_len_obs,
                          NumericVector edge_len_alt,
                          int n_rand = 999,
                          int burnin_trades = 1000,
                          int thin_trades = 100,
                          int n_chains = 8,
                          int seed = 123,
                          int n_threads = 1) {
  if (n_occ < 0 || n_sp < 0) stop("Invalid dimensions in `canape_curveball_cpp`.");
  size_t no = static_cast<size_t>(n_occ);
  validate_packed_bits_strict(occ_bits_raw, no, n_sp, "canape_curveball_cpp");
  size_t W  = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  size_t ne = static_cast<size_t>(edge_len_obs.size());

  const auto orig_bits_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* orig_bits = orig_bits_words.data();
  const auto ebits_words = fb_bits::decode_words(RAW_RO(edge_bits_raw), edge_bits_raw.size());
  const uint64_t* ebits = ebits_words.data();
  const double* av          = REAL(area_occ);
  const double* lo          = REAL(edge_len_obs);
  const double* la          = REAL(edge_len_alt);

  auto eval_pe_rpe = [&](const uint64_t* mat,
                         std::vector<double>& pe_o,
                         std::vector<double>& pe_a,
                         std::vector<double>& rpe,
                         std::vector<double>& cl_rng,
                         std::vector<double>& w_o,
                         std::vector<double>& w_a) {
    cl_rng.assign(ne, 0.0);
    for (size_t i = 0; i < no; ++i) {
      const uint64_t* cb = mat + i * W;
      double a_i = av[i];
      for (size_t e = 0; e < ne; ++e) {
        if (has_bit_overlap(cb, ebits + e * W, W)) cl_rng[e] += a_i;
      }
    }
    for (size_t e = 0; e < ne; ++e) {
      double inv = (cl_rng[e] > 0.0) ? (1.0 / cl_rng[e]) : 0.0;
      w_o[e] = lo[e] * inv;
      w_a[e] = la[e] * inv;
    }
    for (size_t i = 0; i < no; ++i) {
      const uint64_t* cb = mat + i * W;
      double po = 0.0, pa = 0.0;
      for (size_t e = 0; e < ne; ++e) {
        if (has_bit_overlap(cb, ebits + e * W, W)) {
          po += w_o[e];
          pa += w_a[e];
        }
      }
      pe_o[i] = po;
      pe_a[i] = pa;
      rpe[i]  = (pa > 0.0) ? (po / pa) : NA_REAL;
    }
  };

  std::vector<double> obs_pe_o(no), obs_pe_a(no), obs_rpe(no);
  std::vector<double> tmp_rng(ne), tmp_wo(ne), tmp_wa(ne);
  eval_pe_rpe(orig_bits, obs_pe_o, obs_pe_a, obs_rpe, tmp_rng, tmp_wo, tmp_wa);

  int nc = std::max(1, std::min(n_chains, n_rand));
  std::vector<int> sims_per_chain(static_cast<size_t>(nc), n_rand / nc);
  for (int c = 0; c < (n_rand % nc); ++c) sims_per_chain[static_cast<size_t>(c)]++;

  // Per-chain tail count accumulators (fixed n_chains -> bit-identical across n_threads!)
  std::vector<std::vector<int32_t>> ge_o_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));
  std::vector<std::vector<int32_t>> ge_a_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));
  std::vector<std::vector<int32_t>> ge_r_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));
  std::vector<std::vector<int32_t>> le_r_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));

#ifdef _OPENMP
  const int nt = std::max(1, std::min(n_threads, nc));
#else
  (void)n_threads;
#endif

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
#endif
  for (int ch = 0; ch < nc; ++ch) {
    if (omp_err.has_error()) continue;
    try {
      int n_sim = sims_per_chain[static_cast<size_t>(ch)];
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        canape_v1_chain_avx2(ch, n_sim, orig_bits, ebits, av, lo, la, no, n_sp, W, ne,
                             burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe,
                             ge_o_ch[static_cast<size_t>(ch)], ge_a_ch[static_cast<size_t>(ch)],
                             ge_r_ch[static_cast<size_t>(ch)], le_r_ch[static_cast<size_t>(ch)]);
      } else
#endif
      {
        canape_v1_chain_scalar(ch, n_sim, orig_bits, ebits, av, lo, la, no, n_sp, W, ne,
                               burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe,
                               ge_o_ch[static_cast<size_t>(ch)], ge_a_ch[static_cast<size_t>(ch)],
                               ge_r_ch[static_cast<size_t>(ch)], le_r_ch[static_cast<size_t>(ch)]);
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  NumericVector out_pe_o(no), out_pe_a(no), out_rpe(no);
  NumericVector p_pe_o_hi(no), p_pe_a_hi(no), p_rpe_hi(no), p_rpe_lo(no);
  double denom = static_cast<double>(n_rand + 1);
  for (size_t i = 0; i < no; ++i) {
    int32_t sgo = 0, sga = 0, sgr = 0, slr = 0;
    for (int ch = 0; ch < nc; ++ch) {
      sgo += ge_o_ch[static_cast<size_t>(ch)][i];
      sga += ge_a_ch[static_cast<size_t>(ch)][i];
      sgr += ge_r_ch[static_cast<size_t>(ch)][i];
      slr += le_r_ch[static_cast<size_t>(ch)][i];
    }
    out_pe_o[i]  = obs_pe_o[i];
    out_pe_a[i]  = obs_pe_a[i];
    out_rpe[i]   = obs_rpe[i];
    p_pe_o_hi[i] = static_cast<double>(sgo + 1) / denom;
    p_pe_a_hi[i] = static_cast<double>(sga + 1) / denom;
    p_rpe_hi[i]  = std::isfinite(obs_rpe[i]) ? (static_cast<double>(sgr + 1) / denom) : NA_REAL;
    p_rpe_lo[i]  = std::isfinite(obs_rpe[i]) ? (static_cast<double>(slr + 1) / denom) : NA_REAL;
  }

  return List::create(
    _["PE_obs"]    = out_pe_o,
    _["PE_alt"]    = out_pe_a,
    _["RPE"]       = out_rpe,
    _["p_pe_o_hi"] = p_pe_o_hi,
    _["p_pe_a_hi"] = p_pe_a_hi,
    _["p_rpe_hi"]  = p_rpe_hi,
    _["p_rpe_lo"]  = p_rpe_lo
  );
}

// [[Rcpp::export(rng = false)]]
DataFrame fragmentation_uf_cpp(RawVector bits_raw,
                               double n_cells_d,
                               int n_sp,
                               IntegerVector sp_idx_1based,
                               IntegerVector valid_cells_1based,
                               int nrow,
                               int ncol,
                               double dx_m,
                               double dy_m,
                               int directions = 8,
                               bool count_boundary = false,
                               int n_threads = 1) {
  size_t n_valid = static_cast<size_t>(n_cells_d);
  size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  size_t n_req = static_cast<size_t>(sp_idx_1based.size());
  size_t n_grid = static_cast<size_t>(nrow) * static_cast<size_t>(ncol);
  double cell_area_ha = (dx_m * dy_m) / 10000.0;
  double A_tot_ha = static_cast<double>(n_valid) * cell_area_ha;

  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();
  const int* vcells = INTEGER(valid_cells_1based);
  const int* sp_req = INTEGER(sp_idx_1based);

  if (n_sp < 1) {
    stop("`n_sp` must be >= 1 in `fragmentation_uf_cpp()`.");
  }
  validate_packed_bits_strict(bits_raw, n_valid, n_sp, "fragmentation_uf_cpp");
  for (size_t q = 0; q < n_req; ++q) {
    int sp1 = sp_req[q];
    if (sp1 == NA_INTEGER || sp1 < 1 || sp1 > n_sp) {
      stop("Species index out of range or NA in `fragmentation_uf_cpp()`.");
    }
  }

  // Base valid-domain mask: 0 = NA, 1 = valid domain cell
  std::vector<uint8_t> base_grid(n_grid, 0);
  for (size_t i = 0; i < n_valid; ++i) {
    int c0 = vcells[i] - 1;
    if (c0 >= 0 && static_cast<size_t>(c0) < n_grid) {
      base_grid[static_cast<size_t>(c0)] = 1;
    }
  }

  IntegerVector out_np(n_req, 0);
  NumericVector out_area_ha(n_req, 0.0);
  NumericVector out_pland(n_req, 0.0);
  NumericVector out_mean_area(n_req, NA_REAL);
  NumericVector out_lpi(n_req, 0.0);
  NumericVector out_mesh(n_req, 0.0);
  NumericVector out_asinh_mesh(n_req, 0.0);
  NumericVector out_te(n_req, 0.0);
  NumericVector out_ed(n_req, 0.0);
  NumericVector out_cohesion(n_req, NA_REAL);
  NumericVector out_ai(n_req, NA_REAL);
  int*    p_np         = INTEGER(out_np);
  double* p_area_ha    = REAL(out_area_ha);
  double* p_pland      = REAL(out_pland);
  double* p_mean_area  = REAL(out_mean_area);
  double* p_lpi        = REAL(out_lpi);
  double* p_mesh       = REAL(out_mesh);
  double* p_asinh_mesh = REAL(out_asinh_mesh);
  double* p_te         = REAL(out_te);
  double* p_ed         = REAL(out_ed);
  double* p_cohesion   = REAL(out_cohesion);
  double* p_ai         = REAL(out_ai);

#ifdef _OPENMP
  const int nt = std::max(1, std::min(n_threads, static_cast<int>(n_req)));
#else
  (void)n_threads;
#endif

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    bool local_ok = true;
    std::vector<uint8_t> grid;
    DisjointSet dsu;
    std::vector<int64_t> patch_cells;
    std::vector<double> patch_perim_sides;
    try {
      grid.resize(n_grid);
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int64_t qi = 0; qi < static_cast<int64_t>(n_req); ++qi) {
      if (!local_ok || omp_err.has_error()) continue;
      try {
      size_t q = static_cast<size_t>(qi);
      int s0 = sp_req[q] - 1;
      size_t word = static_cast<size_t>(s0) >> 6;
      uint64_t mask = 1ULL << (s0 & 63);

      std::memcpy(grid.data(), base_grid.data(), n_grid);
      int64_t n_pres = 0;
      for (size_t i = 0; i < n_valid; ++i) {
        if ((bits[i * W + word] & mask) != 0ULL) {
          int c0 = vcells[i] - 1;
          if (c0 >= 0 && static_cast<size_t>(c0) < n_grid) {
            grid[static_cast<size_t>(c0)] = 2;
            ++n_pres;
          }
        }
      }

      if (n_pres == 0) continue;

      dsu.reset(n_grid);
      double te_m = 0.0;
      int64_t g_ii_undir = 0; // 4-neighbour undirected presence-presence joins

      for (int r = 0; r < nrow; ++r) {
        size_t ro = static_cast<size_t>(r) * static_cast<size_t>(ncol);
        for (int c = 0; c < ncol; ++c) {
          size_t idx = ro + static_cast<size_t>(c);
          if (grid[idx] != 2) continue;

          // Union with already-visited neighbours
          if (c > 0 && grid[idx - 1] == 2) {
            dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(idx - 1));
            ++g_ii_undir;
          }
          if (r > 0 && grid[idx - static_cast<size_t>(ncol)] == 2) {
            dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(idx - static_cast<size_t>(ncol)));
            ++g_ii_undir;
          }
          if (directions == 8 && r > 0) {
            size_t up = idx - static_cast<size_t>(ncol);
            if (c > 0 && grid[up - 1] == 2) dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(up - 1));
            if (c + 1 < ncol && grid[up + 1] == 2) dsu.unite(static_cast<int32_t>(idx), static_cast<int32_t>(up + 1));
          }

          // Edge length contribution for TE/ED (4-neighbour directional dx_m / dy_m)
          // Top / bottom borders have length dx_m; left / right borders have length dy_m
          uint8_t up_s    = (r > 0)        ? grid[idx - static_cast<size_t>(ncol)] : 0;
          uint8_t dn_s    = (r + 1 < nrow) ? grid[idx + static_cast<size_t>(ncol)] : 0;
          uint8_t lf_s    = (c > 0)        ? grid[idx - 1] : 0;
          uint8_t rt_s    = (c + 1 < ncol) ? grid[idx + 1] : 0;

          if (count_boundary) {
            if (up_s != 2) te_m += dx_m;
            if (dn_s != 2) te_m += dx_m;
            if (lf_s != 2) te_m += dy_m;
            if (rt_s != 2) te_m += dy_m;
          } else {
            if (up_s == 1) te_m += dx_m;
            if (dn_s == 1) te_m += dx_m;
            if (lf_s == 1) te_m += dy_m;
            if (rt_s == 1) te_m += dy_m;
          }
        }
      }

      // Accumulate exact patch cell counts and COHESION cell-side perimeters (always includes boundary/NA!)
      patch_cells.assign(n_grid, 0);
      patch_perim_sides.assign(n_grid, 0.0);
      for (int r = 0; r < nrow; ++r) {
        size_t ro = static_cast<size_t>(r) * static_cast<size_t>(ncol);
        for (int c = 0; c < ncol; ++c) {
          size_t idx = ro + static_cast<size_t>(c);
          if (grid[idx] != 2) continue;
          int32_t root = dsu.find(static_cast<int32_t>(idx));
          patch_cells[static_cast<size_t>(root)]++;

          double exp_sides = 0.0;
          if (r == 0        || grid[idx - static_cast<size_t>(ncol)] != 2) exp_sides += 1.0;
          if (r + 1 == nrow || grid[idx + static_cast<size_t>(ncol)] != 2) exp_sides += 1.0;
          if (c == 0        || grid[idx - 1] != 2) exp_sides += 1.0;
          if (c + 1 == ncol || grid[idx + 1] != 2) exp_sides += 1.0;
          patch_perim_sides[static_cast<size_t>(root)] += exp_sides;
        }
      }

      int np = 0;
      int64_t max_patch = 0;
      double sum_ak_ha_sq = 0.0;
      double sum_pk = 0.0;
      double sum_pk_sq_ak = 0.0;

      for (size_t idx = 0; idx < n_grid; ++idx) {
        int64_t ak = patch_cells[idx];
        if (ak <= 0) continue;
        ++np;
        if (ak > max_patch) max_patch = ak;
        double ak_ha = static_cast<double>(ak) * cell_area_ha;
        sum_ak_ha_sq += ak_ha * ak_ha;
        double pk = patch_perim_sides[idx];
        sum_pk += pk;
        sum_pk_sq_ak += pk * std::sqrt(static_cast<double>(ak));
      }

      double area_ha = static_cast<double>(n_pres) * cell_area_ha;
      double mesh_ha = (A_tot_ha > 0.0) ? (sum_ak_ha_sq / A_tot_ha) : 0.0;

      p_np[q]         = np;
      p_area_ha[q]    = area_ha;
      p_pland[q]      = (A_tot_ha > 0.0) ? (100.0 * area_ha / A_tot_ha) : 0.0;
      p_mean_area[q]  = (np > 0) ? (area_ha / static_cast<double>(np)) : NA_REAL;
      p_lpi[q]        = (n_valid > 0) ? (100.0 * static_cast<double>(max_patch) / static_cast<double>(n_valid)) : 0.0;
      p_mesh[q]       = mesh_ha;
      p_asinh_mesh[q] = std::asinh(mesh_ha);
      p_te[q]         = te_m;
      p_ed[q]         = (A_tot_ha > 0.0) ? (te_m / A_tot_ha) : 0.0;

      // Exact landscapemetrics::lsm_c_cohesion formula (Z = total valid cells, cell-side units)
      if (n_valid > 1 && sum_pk_sq_ak > 0.0) {
        double Z = static_cast<double>(n_valid);
        double coh = (1.0 - (sum_pk / sum_pk_sq_ak)) / (1.0 - (1.0 / std::sqrt(Z))) * 100.0;
        p_cohesion[q] = std::max(0.0, std::min(100.0, coh));
      } else {
        p_cohesion[q] = NA_REAL;
      }

      // Exact landscapemetrics::lsm_c_ai formula (4-neighbour undirected joins)
      if (n_pres > 1) {
        int64_t n_sq = static_cast<int64_t>(std::floor(std::sqrt(static_cast<double>(n_pres))));
        int64_t m_rem = n_pres - n_sq * n_sq;
        int64_t max_gii = 0;
        if (m_rem == 0)          max_gii = 2 * n_sq * (n_sq - 1);
        else if (m_rem <= n_sq)  max_gii = 2 * n_sq * (n_sq - 1) + 2 * m_rem - 1;
        else                     max_gii = 2 * n_sq * (n_sq - 1) + 2 * m_rem - 2;
        p_ai[q] = (max_gii > 0) ? (100.0 * static_cast<double>(g_ii_undir) / static_cast<double>(max_gii)) : NA_REAL;
      } else {
        p_ai[q] = NA_REAL;
      }
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  return DataFrame::create(
    _["NP"]                      = out_np,
    _["Total_Area_ha"]           = out_area_ha,
    _["PLAND_pct"]               = out_pland,
    _["Mean_Patch_Area_ha"]      = out_mean_area,
    _["Largest_Patch_Index_pct"] = out_lpi,
    _["MESH_ha"]                 = out_mesh,
    _["asinh_MESH"]              = out_asinh_mesh,
    _["Total_Edge_m"]            = out_te,
    _["Edge_Density_m_ha"]       = out_ed,
    _["COHESION"]                = out_cohesion,
    _["AI_pct"]                  = out_ai
  );
}

// [[Rcpp::export(rng = false)]]
List gstar_csr_cpp(NumericVector x,
                   IntegerVector valid_cells_1based,
                   int nrow,
                   int ncol,
                   int directions = 8,
                   bool include_self = true,
                   int nsim = 999,
                   int seed = 1234,
                   int n_threads = 1) {
  int n = x.size();
  if (nrow <= 0 || ncol <= 0) stop("`nrow` and `ncol` must be positive.");
  if (directions != 4 && directions != 8) stop("`directions` must be 4 or 8.");
  if (valid_cells_1based.size() != n) stop("`valid_cells_1based` length must match `x`.");
  NumericVector z_out(n, NA_REAL);
  NumericVector p_out(n, NA_REAL);
  IntegerVector deg_out(n, 0);
  IntegerVector perm_sign_out(n, 0);

  // Validate bounds and uniqueness even for n <= 1
  const size_t n_grid = fb::safe_mul_size(nrow, ncol, "gstar_csr_cpp grid");
  const int* vc = INTEGER(valid_cells_1based);
  if (n == 1) {
    if (vc[0] == NA_INTEGER || vc[0] < 1 || static_cast<size_t>(vc[0]) > n_grid) {
      stop("valid_cells out of raster bounds.");
    }
    z_out[0] = 0.0; p_out[0] = 1.0; deg_out[0] = include_self ? 1 : 0; perm_sign_out[0] = 0;
    return List::create(_["z"] = z_out, _["p_sim"] = p_out, _["n_nbrs"] = deg_out, _["perm_sign"] = perm_sign_out);
  }
  if (n == 0) {
    return List::create(_["z"] = z_out, _["p_sim"] = p_out, _["n_nbrs"] = deg_out, _["perm_sign"] = perm_sign_out);
  }

  const double* xv = REAL(x);
  double sum_x = 0.0;
  for (int i = 0; i < n; ++i) sum_x += xv[i];
  double xbar = sum_x / static_cast<double>(n);

  double sum_sq = 0.0;
  for (int i = 0; i < n; ++i) {
    double d = xv[i] - xbar;
    sum_sq += d * d;
  }
  double si2 = sum_sq / static_cast<double>(n);

  // Build O(n) grid lookup and CSR Queen/Rook adjacency
  std::vector<int32_t> id_grid(n_grid, -1);
  std::vector<int> row_of(static_cast<size_t>(n));
  std::vector<int> col_of(static_cast<size_t>(n));

  for (int i = 0; i < n; ++i) {
    if (vc[i] == NA_INTEGER) stop("valid_cells must not contain NA.");
    int c0 = vc[i] - 1;
    if (c0 < 0 || static_cast<size_t>(c0) >= n_grid) stop("valid_cells out of raster bounds.");
    if (id_grid[static_cast<size_t>(c0)] >= 0) stop("Duplicate cell index in `valid_cells_1based`.");
    id_grid[static_cast<size_t>(c0)] = i;
    row_of[static_cast<size_t>(i)] = c0 / ncol;
    col_of[static_cast<size_t>(i)] = c0 % ncol;
  }

  static const int dr8[8] = {-1, -1, -1,  0, 0,  1, 1, 1};
  static const int dc8[8] = {-1,  0,  1, -1, 1, -1, 0, 1};
  static const int dr4[4] = {-1,  0,  0,  1};
  static const int dc4[4] = { 0, -1,  1,  0};
  const int* dr = (directions == 4) ? dr4 : dr8;
  const int* dc = (directions == 4) ? dc4 : dc8;
  int n_off = (directions == 4) ? 4 : 8;

  std::vector<int32_t> csr_ptr(static_cast<size_t>(n) + 1ULL, 0);
  std::vector<int32_t> csr_idx;
  csr_idx.reserve(static_cast<size_t>(n) * static_cast<size_t>(n_off + 1));

  for (int i = 0; i < n; ++i) {
    int r = row_of[static_cast<size_t>(i)];
    int c = col_of[static_cast<size_t>(i)];
    if (include_self) csr_idx.push_back(i);
    for (int k = 0; k < n_off; ++k) {
      int rr = r + dr[k];
      int cc = c + dc[k];
      if (rr >= 0 && rr < nrow && cc >= 0 && cc < ncol) {
        int32_t nb = id_grid[static_cast<size_t>(rr) * static_cast<size_t>(ncol) + static_cast<size_t>(cc)];
        if (nb >= 0) csr_idx.push_back(nb);
      }
    }
    csr_ptr[static_cast<size_t>(i) + 1ULL] = static_cast<int32_t>(csr_idx.size());
    deg_out[i] = csr_ptr[static_cast<size_t>(i) + 1ULL] - csr_ptr[static_cast<size_t>(i)];
  }

  if (si2 <= 0.0) {
    for (int i = 0; i < n; ++i) { z_out[i] = 0.0; p_out[i] = 1.0; perm_sign_out[i] = 0; }
    return List::create(_["z"] = z_out, _["p_sim"] = p_out, _["n_nbrs"] = deg_out, _["perm_sign"] = perm_sign_out);
  }

  double* zp = REAL(z_out);
  double* pp = REAL(p_out);
  int* psignp = INTEGER(perm_sign_out);
  double nd = static_cast<double>(n);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int i = 0; i < n; ++i) {
    int32_t st = csr_ptr[static_cast<size_t>(i)];
    int32_t en = csr_ptr[static_cast<size_t>(i) + 1ULL];
    int deg = en - st;
    if (deg == 0) {
      zp[i] = NA_REAL;
      pp[i] = NA_REAL;
      psignp[i] = 0;
      continue;
    }

    // Row-standardized style = "W": w_ij = 1/deg -> Wi = 1, S1i = 1/deg
    double obs_sum = 0.0;
    for (int32_t k = st; k < en; ++k) obs_sum += xv[csr_idx[static_cast<size_t>(k)]];
    double w_mean = obs_sum / static_cast<double>(deg);
    double s1i = 1.0 / static_cast<double>(deg);

    // Exact Ord & Getis (1995) analytical Gi* (include_self = TRUE) vs LOO Gi (include_self = FALSE)
    double scale_ref_mean = xbar;
    double scale_ref_sd = std::sqrt(si2);
    if (include_self) {
      double vg_num = nd * s1i - 1.0;
      if (vg_num <= 0.0) {
        zp[i] = 0.0;
        pp[i] = 1.0;
        psignp[i] = 0;
        continue;
      }
      double denom = std::sqrt(si2 * vg_num / (nd - 1.0));
      zp[i] = (denom > 0.0) ? ((w_mean - xbar) / denom) : 0.0;
    } else {
      if (n <= 2) {
        zp[i] = NA_REAL;
        pp[i] = NA_REAL;
        psignp[i] = 0;
        continue;
      }
      double nd_m1 = nd - 1.0;
      double xbar_i = (sum_x - xv[i]) / nd_m1;
      double di = xv[i] - xbar;
      double sum_sq_i = sum_sq - (nd / nd_m1) * di * di;
      if (sum_sq_i < 1e-6 * sum_sq) {
        // Recompute directly to avoid cancellation when x[i] is an extreme outlier
        double ss_exact = 0.0;
        for (int j = 0; j < n; ++j) {
          if (j == i) continue;
          double dj = xv[j] - xbar_i;
          ss_exact += dj * dj;
        }
        sum_sq_i = ss_exact;
      }
      double si2_i = std::max(0.0, sum_sq_i) / nd_m1;
      scale_ref_mean = xbar_i;
      scale_ref_sd = std::sqrt(si2_i);
      double vg_num = nd_m1 * s1i - 1.0;
      if (vg_num <= 0.0 || si2_i <= 0.0) {
        zp[i] = 0.0;
        pp[i] = 1.0;
        psignp[i] = 0;
        continue;
      }
      double denom = std::sqrt(si2_i * vg_num / (nd_m1 - 1.0));
      zp[i] = (denom > 0.0) ? ((w_mean - xbar_i) / denom) : 0.0;
    }

    // Conditional permutation test holding x[i] fixed when include_self == true
    int m_draw = deg - (include_self ? 1 : 0);
    if (nsim <= 0 || m_draw <= 0 || m_draw >= n - 1) {
      pp[i] = NA_REAL;
      psignp[i] = 0;
      continue;
    }

    Xoshiro256 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(i + 1) * 1000003ULL);
    double scale_i = std::max(
      std::abs(obs_sum),
      std::abs(static_cast<double>(deg) * scale_ref_mean) + scale_ref_sd * std::sqrt(static_cast<double>(deg))
    );
    double eps = 1e-12 * scale_i;
    double base_self = include_self ? xv[i] : 0.0;
    int32_t n_ge = 0, n_le = 0;
    int drawn[10]; // m_draw <= 8 for Queen/Rook

    for (int sim = 0; sim < nsim; ++sim) {
      double psum = base_self;
      for (int d = 0; d < m_draw; ++d) {
        int cand = 0;
        for (;;) {
          int raw = static_cast<int>(rng.next_below(static_cast<uint64_t>(n - 1)));
          cand = (raw >= i) ? (raw + 1) : raw;
          bool dup = false;
          for (int prev = 0; prev < d; ++prev) {
            if (drawn[prev] == cand) { dup = true; break; }
          }
          if (!dup) break;
        }
        drawn[d] = cand;
        psum += xv[cand];
      }
      if (psum >= obs_sum - eps) ++n_ge;
      if (psum <= obs_sum + eps) ++n_le;
    }
    int32_t m_tail = std::min(n_ge, n_le);
    pp[i] = std::min(1.0, 2.0 * static_cast<double>(m_tail + 1) / static_cast<double>(nsim + 1));
    psignp[i] = (n_ge < n_le) ? 1 : ((n_le < n_ge) ? -1 : 0);
  }

  return List::create(_["z"] = z_out, _["p_sim"] = p_out, _["n_nbrs"] = deg_out, _["perm_sign"] = perm_sign_out);
}


// Iterative O(V + E) exact Fair-Proportion Evolutionary Distinctiveness (Isaac et al. 2007)
// Works on arbitrary edge ordering (no ape::reorder.phylo needed) and polytomies.
// [[Rcpp::export(rng = false)]]
NumericVector fair_proportion_ed_cpp(IntegerVector parent0,
                                     IntegerVector child0,
                                     NumericVector edge_len,
                                     int n_tips,
                                     int n_nodes) {
  int E = parent0.size();
  int V = n_tips + n_nodes;
  if (child0.size() != E || edge_len.size() != E) {
    stop("`parent0`, `child0`, and `edge_len` must have identical lengths.");
  }
  if (n_tips < 1 || V < n_tips) {
    stop("Invalid tree dimensions.");
  }

  const int* pp = INTEGER(parent0);
  const int* cp = INTEGER(child0);
  const double* ep = REAL(edge_len);

  std::vector<int> head(static_cast<size_t>(V), -1);
  std::vector<int> next_e(static_cast<size_t>(E), -1);
  std::vector<int> in_deg(static_cast<size_t>(V), 0);
  std::vector<int> par_of(static_cast<size_t>(V), -1);
  std::vector<int> in_edge(static_cast<size_t>(V), -1);

  for (int e = 0; e < E; ++e) {
    int p = pp[e];
    int c = cp[e];
    if (p < 0 || p >= V || c < 0 || c >= V) {
      stop("Edge node index out of range.");
    }
    next_e[static_cast<size_t>(e)] = head[static_cast<size_t>(p)];
    head[static_cast<size_t>(p)] = e;
    ++in_deg[static_cast<size_t>(c)];
    par_of[static_cast<size_t>(c)] = p;
    in_edge[static_cast<size_t>(c)] = e;
  }

  // Iterative DFS pre-order from every root (in_deg == 0)
  std::vector<int> order;
  order.reserve(static_cast<size_t>(V));
  std::vector<int> stk;
  stk.reserve(static_cast<size_t>(V));
  for (int u = 0; u < V; ++u) {
    if (in_deg[static_cast<size_t>(u)] == 0) {
      stk.push_back(u);
    }
  }
  while (!stk.empty()) {
    int u = stk.back();
    stk.pop_back();
    order.push_back(u);
    for (int e = head[static_cast<size_t>(u)]; e != -1; e = next_e[static_cast<size_t>(e)]) {
      stk.push_back(cp[e]);
    }
  }

  // Post-order: count descendant tips per node
  std::vector<int> n_desc(static_cast<size_t>(V), 0);
  for (int t = 0; t < n_tips; ++t) {
    n_desc[static_cast<size_t>(t)] = 1;
  }
  for (size_t k = order.size(); k-- > 0;) {
    int u = order[k];
    int p = par_of[static_cast<size_t>(u)];
    if (p >= 0) {
      n_desc[static_cast<size_t>(p)] += n_desc[static_cast<size_t>(u)];
    }
  }

  // Pre-order: accumulate edge_length / n_desc[child] down to every tip
  std::vector<double> ed(static_cast<size_t>(V), 0.0);
  for (size_t k = 0; k < order.size(); ++k) {
    int u = order[k];
    int p = par_of[static_cast<size_t>(u)];
    if (p >= 0) {
      int e = in_edge[static_cast<size_t>(u)];
      int nd = n_desc[static_cast<size_t>(u)];
      ed[static_cast<size_t>(u)] = ed[static_cast<size_t>(p)] +
        ((nd > 0) ? (ep[e] / static_cast<double>(nd)) : 0.0);
    }
  }

  NumericVector out(n_tips);
  double* op = REAL(out);
  for (int t = 0; t < n_tips; ++t) {
    op[t] = ed[static_cast<size_t>(t)];
  }
  return out;
}

