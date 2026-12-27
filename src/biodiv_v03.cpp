#include <Rcpp.h>
#include "fb_omp_guard.h"
#include "fb_named_result.h"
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

namespace fb3 {

static FB_ALWAYS_INLINE int popcnt64_sw(uint64_t x) noexcept {
  return fb_simd::popcnt64(x);
}

static FB_ALWAYS_INLINE int ctz64_v3(uint64_t x) noexcept {
  return fb_simd::ctz64(x);
}

// Exact Hacker's Delight 6-stage 64x64 bit-matrix transpose:
// Bit c of input a[r] moves to bit r of output a[c].
static inline void transpose64x64(uint64_t a[64]) noexcept {
  static constexpr uint64_t masks[6] = {
    0x00000000FFFFFFFFULL,
    0x0000FFFF0000FFFFULL,
    0x00FF00FF00FF00FFULL,
    0x0F0F0F0F0F0F0F0FULL,
    0x3333333333333333ULL,
    0x5555555555555555ULL
  };
  for (int step = 0, j = 32; step < 6; ++step, j >>= 1) {
    const uint64_t m = masks[step];
    for (int i = 0; i < 64; i += 2 * j) {
      for (int k = 0; k < j; ++k) {
        uint64_t x = a[i + k];
        uint64_t y = a[i + k + j];
        uint64_t t = ((x >> j) ^ y) & m;
        a[i + k + j] = y ^ t;
        a[i + k]     = x ^ (t << j);
      }
    }
  }
}

// Identical Xoshiro256** RNG to biodiv_macro.cpp / biodiv_v02.cpp for exact reproducibility!
struct Xoshiro256V3 {
  uint64_t s[4];
  static inline uint64_t sm64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  explicit Xoshiro256V3(uint64_t seed) noexcept {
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

static FB_ALWAYS_INLINE void curveball_trade_v3(uint64_t* mat, size_t n_occ, size_t W,
                                      Xoshiro256V3& rng, std::vector<int>& pool) {
  size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_occ)));
  size_t r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(n_occ - 1)));
  if (r2 >= r1) ++r2;
  uint64_t* p1 = mat + r1 * W;
  uint64_t* p2 = mat + r2 * W;

  int k1 = 0, k2 = 0;
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    k1 += popcnt64_sw(p1[w] & d);
    k2 += popcnt64_sw(p2[w] & d);
  }
  if (k1 == 0 || k2 == 0) return;

  pool.clear();
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    int base = static_cast<int>(w << 6);
    uint64_t u = d;
    while (u) {
      int b = ctz64_v3(u);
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

struct WelfordCellV3 {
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
  inline void merge(const WelfordCellV3& o) noexcept {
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

// Transpose a 64-cell block of cell-major uint64 rows into species-major 64-cell masks
static FB_ALWAYS_INLINE void transpose_block_64(const uint64_t* mat, size_t i0, size_t len,
                                      size_t W, int n_sp, uint64_t* sp_mask) noexcept {
  uint64_t tmp[64];
  for (size_t w = 0; w < W; ++w) {
    for (size_t k = 0; k < len; ++k) tmp[k] = mat[(i0 + k) * W + w];
    for (size_t k = len; k < 64; ++k) tmp[k] = 0ULL;
    transpose64x64(tmp);
    int sp_base = static_cast<int>(w << 6);
    int sp_lim  = std::min(n_sp, sp_base + 64);
    for (int s = sp_base; s < sp_lim; ++s) {
      sp_mask[s] = tmp[s - sp_base];
    }
  }
}

// Fast open-addressed community bitset deduplicator for arbitrary W words
static size_t deduplicate_bitsets(const uint64_t* bits, size_t n_rows, size_t W,
                                  std::vector<uint64_t>& u_bits,
                                  std::vector<int32_t>& row_to_u) {
  auto hash_row = [&](const uint64_t* p) noexcept -> uint64_t {
    uint64_t h = 14695981039346656037ULL;
    for (size_t w = 0; w < W; ++w) {
      uint64_t v = p[w];
      v ^= v >> 30; v *= 0xBF58476D1CE4E5B9ULL;
      v ^= v >> 27; v *= 0x94D049BB133111EBULL;
      h ^= v; h *= 1099511628211ULL;
    }
    return h;
  };
  auto eq_row = [&](const uint64_t* a, const uint64_t* b) noexcept -> bool {
    for (size_t w = 0; w < W; ++w) if (a[w] != b[w]) return false;
    return true;
  };

  size_t cap = 64;
  while (cap < n_rows * 2ULL) cap <<= 1;
  size_t mask = cap - 1ULL;
  std::vector<int32_t> table(cap, -1);
  u_bits.clear();
  u_bits.reserve(std::min(n_rows, static_cast<size_t>(16384)) * W);
  row_to_u.resize(n_rows);
  size_t U = 0;

  for (size_t i = 0; i < n_rows; ++i) {
    const uint64_t* row = bits + i * W;
    size_t pos = static_cast<size_t>(hash_row(row)) & mask;
    for (;;) {
      int32_t uid = table[pos];
      if (uid < 0) {
        int32_t nid = static_cast<int32_t>(U++);
        table[pos] = nid;
        for (size_t w = 0; w < W; ++w) u_bits.push_back(row[w]);
        row_to_u[i] = nid;
        break;
      }
      if (eq_row(u_bits.data() + static_cast<size_t>(uid) * W, row)) {
        row_to_u[i] = uid;
        break;
      }
      pos = (pos + 1ULL) & mask;
    }
  }
  return U;
}

// Whole-kernel scalar vs AVX2+POPCNT helpers (compiled cleanly without FMA)
template <int SimdTag>
static FB_ALWAYS_INLINE void eval_pe_rpe_64_impl(const uint64_t* mat,
                                       size_t no, int n_sp, size_t W,
                                       size_t ne, size_t n_po, int n_tips, int /* n_nodes */,
                                       size_t n_blocks,
                                       bool uniform_area, double area0,
                                       const double* av, const double* lo, const double* la,
                                       const int* t2sp, const int* pop, const int* poc, const int* ech,
                                       std::vector<double>& pe_o,
                                       std::vector<double>& pe_a,
                                       std::vector<double>& rpe,
                                       std::vector<double>& cl_rng,
                                       std::vector<double>& w_o,
                                       std::vector<double>& w_a,
                                       std::vector<uint64_t>& sp_mask,
                                       std::vector<uint64_t>& node_mask,
                                       std::vector<uint64_t>& block_emasks) {
  cl_rng.assign(ne, 0.0);
  for (size_t b = 0; b < n_blocks; ++b) {
    size_t i0 = b * 64ULL;
    size_t len = std::min<size_t>(64ULL, no - i0);
    uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);

    transpose_block_64(mat, i0, len, W, n_sp, sp_mask.data());
    for (int t = 0; t < n_tips; ++t) node_mask[static_cast<size_t>(t)] = sp_mask[static_cast<size_t>(t2sp[t])];
    std::fill(node_mask.begin() + n_tips, node_mask.end(), 0ULL);

    for (size_t r = 0; r < n_po; ++r) {
      node_mask[static_cast<size_t>(pop[r])] |= node_mask[static_cast<size_t>(poc[r])];
    }

    uint64_t* bm = block_emasks.data() + b * ne;
    if (uniform_area) {
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = node_mask[static_cast<size_t>(ech[e])] & full_m;
        bm[e] = m;
        if (m) cl_rng[e] += static_cast<double>(popcnt64_sw(m)) * area0;
      }
    } else {
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = node_mask[static_cast<size_t>(ech[e])] & full_m;
        bm[e] = m;
        double ar = 0.0;
        uint64_t u = m;
        while (u) {
          int bit = ctz64_v3(u);
          ar += av[i0 + static_cast<size_t>(bit)];
          u &= (u - 1ULL);
        }
        cl_rng[e] += ar;
      }
    }
  }

  for (size_t e = 0; e < ne; ++e) {
    double inv = (cl_rng[e] > 0.0) ? (1.0 / cl_rng[e]) : 0.0;
    w_o[e] = lo[e] * inv;
    w_a[e] = la[e] * inv;
  }

  double po64[64], pa64[64];
  for (size_t b = 0; b < n_blocks; ++b) {
    size_t i0 = b * 64ULL;
    size_t len = std::min<size_t>(64ULL, no - i0);
    uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
    int half_len = static_cast<int>(len >> 1);
    std::memset(po64, 0, len * sizeof(double));
    std::memset(pa64, 0, len * sizeof(double));
    double wo_all = 0.0, wa_all = 0.0;

    const uint64_t* bm = block_emasks.data() + b * ne;
    for (size_t e = 0; e < ne; ++e) {
      uint64_t m = bm[e];
      if (!m) continue;
      double weo = w_o[e], wea = w_a[e];
      if (m == full_m) {
        wo_all += weo;
        wa_all += wea;
      } else if (popcnt64_sw(m) > half_len) {
        wo_all += weo;
        wa_all += wea;
        uint64_t um = (~m) & full_m;
        while (um) {
          int bit = ctz64_v3(um);
          po64[bit] -= weo;
          pa64[bit] -= wea;
          um &= (um - 1ULL);
        }
      } else {
        uint64_t u = m;
        while (u) {
          int bit = ctz64_v3(u);
          po64[bit] += weo;
          pa64[bit] += wea;
          u &= (u - 1ULL);
        }
      }
    }
    for (size_t k = 0; k < len; ++k) {
      double po = wo_all + po64[k];
      double pa = wa_all + pa64[k];
      pe_o[i0 + k] = po;
      pe_a[i0 + k] = pa;
      rpe[i0 + k]  = (pa > 0.0) ? (po / pa) : NA_REAL;
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void canape_v3_chain_impl(int ch, int n_sim,
                                        const uint64_t* orig_bits,
                                        size_t no, int n_sp, size_t W,
                                        size_t ne, size_t n_po, int n_tips, int n_nodes,
                                        size_t n_blocks,
                                        bool uniform_area, double area0,
                                        const double* av, const double* lo, const double* la,
                                        const int* t2sp, const int* pop, const int* poc, const int* ech,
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

  Xoshiro256V3 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(ch + 1) * 1000003ULL);
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(n_sp));

  for (int t = 0; t < burnin_trades; ++t) {
    curveball_trade_v3(mat.data(), no, W, rng, pool);
  }

  std::vector<double> sim_pe_o(no), sim_pe_a(no), sim_rpe(no);
  std::vector<double> c_rng(ne), c_wo(ne), c_wa(ne);
  std::vector<uint64_t> c_sp(static_cast<size_t>(n_sp)), c_nd(static_cast<size_t>(n_nodes));
  std::vector<uint64_t> c_bm(n_blocks * ne);

  for (int s = 0; s < n_sim; ++s) {
    if (s > 0) {
      for (int t = 0; t < thin_trades; ++t) {
        curveball_trade_v3(mat.data(), no, W, rng, pool);
      }
    }
    eval_pe_rpe_64_impl<SimdTag>(mat.data(), no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                 uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                                 sim_pe_o, sim_pe_a, sim_rpe, c_rng, c_wo, c_wa, c_sp, c_nd, c_bm);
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

static void eval_pe_rpe_64_scalar(const uint64_t* mat,
                                  size_t no, int n_sp, size_t W,
                                  size_t ne, size_t n_po, int n_tips, int n_nodes,
                                  size_t n_blocks,
                                  bool uniform_area, double area0,
                                  const double* av, const double* lo, const double* la,
                                  const int* t2sp, const int* pop, const int* poc, const int* ech,
                                  std::vector<double>& pe_o,
                                  std::vector<double>& pe_a,
                                  std::vector<double>& rpe,
                                  std::vector<double>& cl_rng,
                                  std::vector<double>& w_o,
                                  std::vector<double>& w_a,
                                  std::vector<uint64_t>& sp_mask,
                                  std::vector<uint64_t>& node_mask,
                                  std::vector<uint64_t>& block_emasks) {
  eval_pe_rpe_64_impl<0>(mat, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                         uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                         pe_o, pe_a, rpe, cl_rng, w_o, w_a, sp_mask, node_mask, block_emasks);
}

static void canape_v3_chain_scalar(int ch, int n_sim,
                                   const uint64_t* orig_bits,
                                   size_t no, int n_sp, size_t W,
                                   size_t ne, size_t n_po, int n_tips, int n_nodes,
                                   size_t n_blocks,
                                   bool uniform_area, double area0,
                                   const double* av, const double* lo, const double* la,
                                   const int* t2sp, const int* pop, const int* poc, const int* ech,
                                   int burnin_trades, int thin_trades, int seed,
                                   const std::vector<double>& obs_pe_o,
                                   const std::vector<double>& obs_pe_a,
                                   const std::vector<double>& obs_rpe,
                                   std::vector<int32_t>& go,
                                   std::vector<int32_t>& ga,
                                   std::vector<int32_t>& gr,
                                   std::vector<int32_t>& lr) {
  canape_v3_chain_impl<0>(ch, n_sim, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                          uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                          burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe, go, ga, gr, lr);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT
static void eval_pe_rpe_64_avx2(const uint64_t* mat,
                                size_t no, int n_sp, size_t W,
                                size_t ne, size_t n_po, int n_tips, int n_nodes,
                                size_t n_blocks,
                                bool uniform_area, double area0,
                                const double* av, const double* lo, const double* la,
                                const int* t2sp, const int* pop, const int* poc, const int* ech,
                                std::vector<double>& pe_o,
                                std::vector<double>& pe_a,
                                std::vector<double>& rpe,
                                std::vector<double>& cl_rng,
                                std::vector<double>& w_o,
                                std::vector<double>& w_a,
                                std::vector<uint64_t>& sp_mask,
                                std::vector<uint64_t>& node_mask,
                                std::vector<uint64_t>& block_emasks) {
  eval_pe_rpe_64_impl<1>(mat, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                         uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                         pe_o, pe_a, rpe, cl_rng, w_o, w_a, sp_mask, node_mask, block_emasks);
}

FB_TARGET_AVX2_POPCNT
static void canape_v3_chain_avx2(int ch, int n_sim,
                                 const uint64_t* orig_bits,
                                 size_t no, int n_sp, size_t W,
                                 size_t ne, size_t n_po, int n_tips, int n_nodes,
                                 size_t n_blocks,
                                 bool uniform_area, double area0,
                                 const double* av, const double* lo, const double* la,
                                 const int* t2sp, const int* pop, const int* poc, const int* ech,
                                 int burnin_trades, int thin_trades, int seed,
                                 const std::vector<double>& obs_pe_o,
                                 const std::vector<double>& obs_pe_a,
                                 const std::vector<double>& obs_rpe,
                                 std::vector<int32_t>& go,
                                 std::vector<int32_t>& ga,
                                 std::vector<int32_t>& gr,
                                 std::vector<int32_t>& lr) {
  canape_v3_chain_impl<1>(ch, n_sim, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                          uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                          burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe, go, ga, gr, lr);
}
#endif

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_v3_eval_M_impl(const uint64_t* mat_b,
                                      const uint64_t* base_bits,
                                      const int* perm_opt, const int* inv_perm_opt,
                                      size_t M, int n_sp, size_t W,
                                      size_t ne, size_t n_po, int n_tips, int /* n_nodes */,
                                      size_t n_blocks,
                                      bool use_dedup, bool compute_pd, bool compute_pe,
                                      bool need_coph, bool compute_mpd, bool compute_mntd,
                                      int n_nbr,
                                      const double* base_area, const double* el,
                                      const int* t2sp, const int* pop, const int* poc, const int* ech,
                                      const std::vector<uint64_t>& pre_sp_blocks,
                                      const std::vector<std::vector<int>>& u_sp_list,
                                      const std::vector<double>& D_coph,
                                      const std::vector<int>& nbr_id,
                                      const std::vector<double>& nbr_d,
                                      std::vector<double>& pd_o, std::vector<double>& pe_o,
                                      std::vector<double>& mpd_o, std::vector<double>& mntd_o,
                                      std::vector<uint64_t>& sp_mask,
                                      std::vector<uint64_t>& node_mask,
                                      std::vector<uint64_t>& block_emasks,
                                      std::vector<double>& cl_rng,
                                      std::vector<double>& w_pe,
                                      std::vector<int>& sp_tmp,
                                      std::vector<int>& orig_tmp) {
  if (compute_pd || compute_pe) {
    if (compute_pd) pd_o.assign(M, 0.0);
    if (compute_pe) { pe_o.assign(M, 0.0); cl_rng.assign(ne, 0.0); }

    for (size_t b = 0; b < n_blocks; ++b) {
      size_t i0 = b * 64ULL;
      size_t len = std::min<size_t>(64ULL, M - i0);
      uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
      const uint64_t* sp_ptr;
      if (use_dedup && mat_b == base_bits) {
        sp_ptr = pre_sp_blocks.data() + b * static_cast<size_t>(n_sp);
      } else {
        transpose_block_64(mat_b, i0, len, W, n_sp, sp_mask.data());
        sp_ptr = sp_mask.data();
      }

      if (perm_opt != nullptr) {
        for (int t = 0; t < n_tips; ++t) node_mask[static_cast<size_t>(t)] = sp_ptr[static_cast<size_t>(perm_opt[t2sp[t]])];
      } else {
        for (int t = 0; t < n_tips; ++t) node_mask[static_cast<size_t>(t)] = sp_ptr[static_cast<size_t>(t2sp[t])];
      }
      std::fill(node_mask.begin() + n_tips, node_mask.end(), 0ULL);
      for (size_t r = 0; r < n_po; ++r) {
        node_mask[static_cast<size_t>(pop[r])] |= node_mask[static_cast<size_t>(poc[r])];
      }

      if (compute_pe) {
        uint64_t* bm = block_emasks.data() + b * ne;
        for (size_t e = 0; e < ne; ++e) {
          uint64_t m = node_mask[static_cast<size_t>(ech[e])] & full_m;
          bm[e] = m;
          double ar = 0.0;
          uint64_t u = m;
          while (u) {
            int bit = ctz64_v3(u);
            ar += base_area[i0 + static_cast<size_t>(bit)];
            u &= (u - 1ULL);
          }
          cl_rng[e] += ar;
        }
      } else {
        double pd64[64];
        std::memset(pd64, 0, len * sizeof(double));
        double pd_all = 0.0;
        int half_len = static_cast<int>(len >> 1);
        for (size_t e = 0; e < ne; ++e) {
          uint64_t m = node_mask[static_cast<size_t>(ech[e])] & full_m;
          if (!m) continue;
          double w = el[e];
          if (m == full_m) {
            pd_all += w;
          } else if (popcnt64_sw(m) > half_len) {
            pd_all += w;
            uint64_t um = (~m) & full_m;
            while (um) { int bit = ctz64_v3(um); pd64[bit] -= w; um &= (um - 1ULL); }
          } else {
            uint64_t u = m;
            while (u) { int bit = ctz64_v3(u); pd64[bit] += w; u &= (u - 1ULL); }
          }
        }
        for (size_t k = 0; k < len; ++k) pd_o[i0 + k] = pd_all + pd64[k];
      }
    }

    if (compute_pe) {
      for (size_t e = 0; e < ne; ++e) w_pe[e] = (cl_rng[e] > 0.0) ? (el[e] / cl_rng[e]) : 0.0;
      double pd64[64], pe64[64];
      for (size_t b = 0; b < n_blocks; ++b) {
        size_t i0 = b * 64ULL;
        size_t len = std::min<size_t>(64ULL, M - i0);
        uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
        int half_len = static_cast<int>(len >> 1);
        if (compute_pd) std::memset(pd64, 0, len * sizeof(double));
        std::memset(pe64, 0, len * sizeof(double));
        double pd_all = 0.0, pe_all = 0.0;
        const uint64_t* bm = block_emasks.data() + b * ne;
        for (size_t e = 0; e < ne; ++e) {
          uint64_t m = bm[e];
          if (!m) continue;
          double wd = el[e], we = w_pe[e];
          if (m == full_m) {
            if (compute_pd) pd_all += wd;
            pe_all += we;
          } else if (popcnt64_sw(m) > half_len) {
            if (compute_pd) pd_all += wd;
            pe_all += we;
            uint64_t um = (~m) & full_m;
            while (um) {
              int bit = ctz64_v3(um);
              if (compute_pd) pd64[bit] -= wd;
              pe64[bit] -= we;
              um &= (um - 1ULL);
            }
          } else {
            uint64_t u = m;
            while (u) {
              int bit = ctz64_v3(u);
              if (compute_pd) pd64[bit] += wd;
              pe64[bit] += we;
              u &= (u - 1ULL);
            }
          }
        }
        for (size_t k = 0; k < len; ++k) {
          if (compute_pd) pd_o[i0 + k] = pd_all + pd64[k];
          pe_o[i0 + k] = pe_all + pe64[k];
        }
      }
    }
  }

  if (need_coph) {
    if (compute_mpd)  mpd_o.assign(M, NA_REAL);
    if (compute_mntd) mntd_o.assign(M, NA_REAL);

    for (size_t i = 0; i < M; ++i) {
      const uint64_t* row = mat_b + i * W;
      const int* sp_arr;
      int k;
      if (use_dedup && mat_b == base_bits) {
        sp_arr = u_sp_list[i].data();
        k = static_cast<int>(u_sp_list[i].size());
      } else {
        sp_tmp.clear();
        for (size_t w = 0; w < W; ++w) {
          uint64_t u = row[w];
          int base = static_cast<int>(w << 6);
          while (u) { sp_tmp.push_back(base + ctz64_v3(u)); u &= (u - 1ULL); }
        }
        sp_arr = sp_tmp.data();
        k = static_cast<int>(sp_tmp.size());
      }
      if (k < 2) continue;

      orig_tmp.resize(static_cast<size_t>(k));
      if (perm_opt != nullptr) {
        for (int a = 0; a < k; ++a) orig_tmp[static_cast<size_t>(a)] = perm_opt[sp_arr[a]];
      } else {
        for (int a = 0; a < k; ++a) orig_tmp[static_cast<size_t>(a)] = sp_arr[a];
      }

      if (compute_mntd) {
        double sum_nn = 0.0;
        for (int a = 0; a < k; ++a) {
          int oa = orig_tmp[static_cast<size_t>(a)];
          const int* nid = nbr_id.data() + static_cast<size_t>(oa) * static_cast<size_t>(n_nbr);
          const double* nd = nbr_d.data() + static_cast<size_t>(oa) * static_cast<size_t>(n_nbr);
          if (inv_perm_opt != nullptr) {
            for (int pos = 0; pos < n_nbr; ++pos) {
              int cand_sp = inv_perm_opt[nid[pos]];
              if ((row[static_cast<size_t>(cand_sp >> 6)] >> (cand_sp & 63)) & 1ULL) {
                sum_nn += nd[pos];
                break;
              }
            }
          } else {
            for (int pos = 0; pos < n_nbr; ++pos) {
              int cand_sp = nid[pos];
              if ((row[static_cast<size_t>(cand_sp >> 6)] >> (cand_sp & 63)) & 1ULL) {
                sum_nn += nd[pos];
                break;
              }
            }
          }
        }
        mntd_o[i] = sum_nn / static_cast<double>(k);
      }

      if (compute_mpd) {
        double sum_p = 0.0;
        for (int a = 0; a < k; ++a) {
          const double* drow = D_coph.data() + static_cast<size_t>(orig_tmp[static_cast<size_t>(a)]) * static_cast<size_t>(n_sp);
          for (int b = a + 1; b < k; ++b) sum_p += drow[orig_tmp[static_cast<size_t>(b)]];
        }
        mpd_o[i] = sum_p / (0.5 * static_cast<double>(k) * static_cast<double>(k - 1));
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_v3_chain_impl(int ch, int r_start, int r_end,
                                     const uint64_t* bits_obs, const uint64_t* base_bits,
                                     size_t no, size_t M, int n_sp, size_t W,
                                     size_t ne, size_t n_po, int n_tips, int n_nodes,
                                     size_t n_blocks,
                                     int null_model, bool use_dedup,
                                     bool compute_pd, bool compute_pe,
                                     bool need_coph, bool compute_mpd, bool compute_mntd,
                                     int n_nbr,
                                     int burnin_trades, int thin_trades, int seed,
                                     const double* base_area, const double* el,
                                     const int* t2sp, const int* pop, const int* poc, const int* ech,
                                     const std::vector<uint64_t>& pre_sp_blocks,
                                     const std::vector<std::vector<int>>& u_sp_list,
                                     const std::vector<double>& D_coph,
                                     const std::vector<int>& nbr_id,
                                     const std::vector<double>& nbr_d,
                                     const std::vector<double>& obs_pd,
                                     const std::vector<double>& obs_pe,
                                     const std::vector<double>& obs_mpd,
                                     const std::vector<double>& obs_mntd,
                                     std::vector<WelfordCellV3>* w_pd_ch,
                                     std::vector<WelfordCellV3>* w_pe_ch,
                                     std::vector<WelfordCellV3>* w_mpd_ch,
                                     std::vector<WelfordCellV3>* w_mntd_ch) {
  int n_sim = r_end - r_start;
  if (n_sim <= 0) return;

  std::vector<double> s_pd, s_pe, s_mpd, s_mntd;
  std::vector<uint64_t> c_sp(static_cast<size_t>(n_sp)), c_nd(static_cast<size_t>(n_nodes));
  std::vector<uint64_t> c_bm(compute_pe ? (n_blocks * ne) : 0ULL);
  std::vector<double> c_rng(ne), c_wpe(ne);
  std::vector<int> c_spt, c_orig;
  c_spt.reserve(static_cast<size_t>(n_sp)); c_orig.reserve(static_cast<size_t>(n_sp));

  if (null_model == 0) {
    std::vector<int> perm(static_cast<size_t>(n_sp)), inv_perm(static_cast<size_t>(n_sp));
    for (int r = r_start; r < r_end; ++r) {
      Xoshiro256V3 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(r + 1) * 1000003ULL);
      for (int a = 0; a < n_sp; ++a) perm[static_cast<size_t>(a)] = a;
      for (int a = n_sp - 1; a > 0; --a) {
        int b = static_cast<int>(rng.next_below(static_cast<uint64_t>(a + 1)));
        std::swap(perm[static_cast<size_t>(a)], perm[static_cast<size_t>(b)]);
      }
      for (int a = 0; a < n_sp; ++a) inv_perm[static_cast<size_t>(perm[static_cast<size_t>(a)])] = a;

      ses_v3_eval_M_impl<SimdTag>(base_bits, base_bits, perm.data(), inv_perm.data(),
                                  M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                  use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                                  n_nbr, base_area, el, t2sp, pop, poc, ech,
                                  pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                                  s_pd, s_pe, s_mpd, s_mntd, c_sp, c_nd, c_bm, c_rng, c_wpe, c_spt, c_orig);
      for (size_t i = 0; i < M; ++i) {
        if (compute_pd)   (*w_pd_ch)[i].add(s_pd[i], obs_pd[i]);
        if (compute_pe)   (*w_pe_ch)[i].add(s_pe[i], obs_pe[i]);
        if (compute_mpd)  (*w_mpd_ch)[i].add(s_mpd[i], obs_mpd[i]);
        if (compute_mntd) (*w_mntd_ch)[i].add(s_mntd[i], obs_mntd[i]);
      }
    }
  } else {
    std::vector<uint64_t> mat(no * W);
    std::memcpy(mat.data(), bits_obs, no * W * sizeof(uint64_t));
    Xoshiro256V3 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(ch + 1) * 1000003ULL);
    std::vector<int> pool;
    pool.reserve(static_cast<size_t>(n_sp));
    if (no >= 2ULL) {
      for (int t = 0; t < burnin_trades; ++t) curveball_trade_v3(mat.data(), no, W, rng, pool);
    }

    for (int s = 0; s < n_sim; ++s) {
      if (no >= 2ULL && s > 0) {
        for (int t = 0; t < thin_trades; ++t) curveball_trade_v3(mat.data(), no, W, rng, pool);
      }
      ses_v3_eval_M_impl<SimdTag>(mat.data(), base_bits, nullptr, nullptr,
                                  M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                  use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                                  n_nbr, base_area, el, t2sp, pop, poc, ech,
                                  pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                                  s_pd, s_pe, s_mpd, s_mntd, c_sp, c_nd, c_bm, c_rng, c_wpe, c_spt, c_orig);
      for (size_t i = 0; i < no; ++i) {
        if (compute_pd)   (*w_pd_ch)[i].add(s_pd[i], obs_pd[i]);
        if (compute_pe)   (*w_pe_ch)[i].add(s_pe[i], obs_pe[i]);
        if (compute_mpd)  (*w_mpd_ch)[i].add(s_mpd[i], obs_mpd[i]);
        if (compute_mntd) (*w_mntd_ch)[i].add(s_mntd[i], obs_mntd[i]);
      }
    }
  }
}

static void ses_v3_eval_M_scalar(const uint64_t* mat_b, const uint64_t* base_bits,
                                 const int* perm_opt, const int* inv_perm_opt,
                                 size_t M, int n_sp, size_t W,
                                 size_t ne, size_t n_po, int n_tips, int n_nodes,
                                 size_t n_blocks,
                                 bool use_dedup, bool compute_pd, bool compute_pe,
                                 bool need_coph, bool compute_mpd, bool compute_mntd,
                                 int n_nbr,
                                 const double* base_area, const double* el,
                                 const int* t2sp, const int* pop, const int* poc, const int* ech,
                                 const std::vector<uint64_t>& pre_sp_blocks,
                                 const std::vector<std::vector<int>>& u_sp_list,
                                 const std::vector<double>& D_coph,
                                 const std::vector<int>& nbr_id,
                                 const std::vector<double>& nbr_d,
                                 std::vector<double>& pd_o, std::vector<double>& pe_o,
                                 std::vector<double>& mpd_o, std::vector<double>& mntd_o,
                                 std::vector<uint64_t>& sp_mask,
                                 std::vector<uint64_t>& node_mask,
                                 std::vector<uint64_t>& block_emasks,
                                 std::vector<double>& cl_rng,
                                 std::vector<double>& w_pe,
                                 std::vector<int>& sp_tmp,
                                 std::vector<int>& orig_tmp) {
  ses_v3_eval_M_impl<0>(mat_b, base_bits, perm_opt, inv_perm_opt,
                        M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                        use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                        n_nbr, base_area, el, t2sp, pop, poc, ech,
                        pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                        pd_o, pe_o, mpd_o, mntd_o, sp_mask, node_mask, block_emasks, cl_rng, w_pe, sp_tmp, orig_tmp);
}

static void ses_v3_chain_scalar(int ch, int r_start, int r_end,
                                const uint64_t* bits_obs, const uint64_t* base_bits,
                                size_t no, size_t M, int n_sp, size_t W,
                                size_t ne, size_t n_po, int n_tips, int n_nodes,
                                size_t n_blocks,
                                int null_model, bool use_dedup,
                                bool compute_pd, bool compute_pe,
                                bool need_coph, bool compute_mpd, bool compute_mntd,
                                int n_nbr,
                                int burnin_trades, int thin_trades, int seed,
                                const double* base_area, const double* el,
                                const int* t2sp, const int* pop, const int* poc, const int* ech,
                                const std::vector<uint64_t>& pre_sp_blocks,
                                const std::vector<std::vector<int>>& u_sp_list,
                                const std::vector<double>& D_coph,
                                const std::vector<int>& nbr_id,
                                const std::vector<double>& nbr_d,
                                const std::vector<double>& obs_pd,
                                const std::vector<double>& obs_pe,
                                const std::vector<double>& obs_mpd,
                                const std::vector<double>& obs_mntd,
                                std::vector<WelfordCellV3>* w_pd_ch,
                                std::vector<WelfordCellV3>* w_pe_ch,
                                std::vector<WelfordCellV3>* w_mpd_ch,
                                std::vector<WelfordCellV3>* w_mntd_ch) {
  ses_v3_chain_impl<0>(ch, r_start, r_end, bits_obs, base_bits,
                       no, M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                       null_model, use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                       n_nbr, burnin_trades, thin_trades, seed, base_area, el, t2sp, pop, poc, ech,
                       pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                       obs_pd, obs_pe, obs_mpd, obs_mntd, w_pd_ch, w_pe_ch, w_mpd_ch, w_mntd_ch);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT
static void ses_v3_eval_M_avx2(const uint64_t* mat_b, const uint64_t* base_bits,
                               const int* perm_opt, const int* inv_perm_opt,
                               size_t M, int n_sp, size_t W,
                               size_t ne, size_t n_po, int n_tips, int n_nodes,
                               size_t n_blocks,
                               bool use_dedup, bool compute_pd, bool compute_pe,
                               bool need_coph, bool compute_mpd, bool compute_mntd,
                               int n_nbr,
                               const double* base_area, const double* el,
                               const int* t2sp, const int* pop, const int* poc, const int* ech,
                               const std::vector<uint64_t>& pre_sp_blocks,
                               const std::vector<std::vector<int>>& u_sp_list,
                               const std::vector<double>& D_coph,
                               const std::vector<int>& nbr_id,
                               const std::vector<double>& nbr_d,
                               std::vector<double>& pd_o, std::vector<double>& pe_o,
                               std::vector<double>& mpd_o, std::vector<double>& mntd_o,
                               std::vector<uint64_t>& sp_mask,
                               std::vector<uint64_t>& node_mask,
                               std::vector<uint64_t>& block_emasks,
                               std::vector<double>& cl_rng,
                               std::vector<double>& w_pe,
                               std::vector<int>& sp_tmp,
                               std::vector<int>& orig_tmp) {
  ses_v3_eval_M_impl<1>(mat_b, base_bits, perm_opt, inv_perm_opt,
                        M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                        use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                        n_nbr, base_area, el, t2sp, pop, poc, ech,
                        pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                        pd_o, pe_o, mpd_o, mntd_o, sp_mask, node_mask, block_emasks, cl_rng, w_pe, sp_tmp, orig_tmp);
}

FB_TARGET_AVX2_POPCNT
static void ses_v3_chain_avx2(int ch, int r_start, int r_end,
                              const uint64_t* bits_obs, const uint64_t* base_bits,
                              size_t no, size_t M, int n_sp, size_t W,
                              size_t ne, size_t n_po, int n_tips, int n_nodes,
                              size_t n_blocks,
                              int null_model, bool use_dedup,
                              bool compute_pd, bool compute_pe,
                              bool need_coph, bool compute_mpd, bool compute_mntd,
                              int n_nbr,
                              int burnin_trades, int thin_trades, int seed,
                              const double* base_area, const double* el,
                              const int* t2sp, const int* pop, const int* poc, const int* ech,
                              const std::vector<uint64_t>& pre_sp_blocks,
                              const std::vector<std::vector<int>>& u_sp_list,
                              const std::vector<double>& D_coph,
                              const std::vector<int>& nbr_id,
                              const std::vector<double>& nbr_d,
                              const std::vector<double>& obs_pd,
                              const std::vector<double>& obs_pe,
                              const std::vector<double>& obs_mpd,
                              const std::vector<double>& obs_mntd,
                              std::vector<WelfordCellV3>* w_pd_ch,
                              std::vector<WelfordCellV3>* w_pe_ch,
                              std::vector<WelfordCellV3>* w_mpd_ch,
                              std::vector<WelfordCellV3>* w_mntd_ch) {
  ses_v3_chain_impl<1>(ch, r_start, r_end, bits_obs, base_bits,
                       no, M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                       null_model, use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                       n_nbr, burnin_trades, thin_trades, seed, base_area, el, t2sp, pop, poc, ech,
                       pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                       obs_pd, obs_pe, obs_mpd, obs_mntd, w_pd_ch, w_pe_ch, w_mpd_ch, w_mntd_ch);
}
#endif

// Round Welford's product before adding it. The AVX2 and scalar variants
// can otherwise contract different updates into a fused multiply-add.
static inline double zeta_m2_increment(double delta, double residual) noexcept {
  const volatile double product = delta * residual;
  return product;
}

template <int SimdTag>
static FB_ALWAYS_INLINE void zeta_ord1_impl(const uint64_t* bits, const size_t* sidx,
                                  int M, size_t W,
                                  double& mean1, double& m2_1) noexcept {
  mean1 = 0.0;
  m2_1 = 0.0;
  for (int i = 0; i < M; ++i) {
    const uint64_t* row = bits + sidx[static_cast<size_t>(i)] * W;
    int sr = 0;
    for (size_t w = 0; w < W; ++w) sr += popcnt64_sw(row[w]);
    double x = static_cast<double>(sr);
    double d = x - mean1;
    mean1 += d / static_cast<double>(i + 1);
    m2_1 += zeta_m2_increment(d, x - mean1);
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void zeta_exact_impl(const uint64_t* bits, const size_t* sidx,
                                   int M, int k, size_t W,
                                   double& mean_k, double& m2_k, int64_t& cnt) {
  std::vector<int> comb(static_cast<size_t>(k));
  for (int j = 0; j < k; ++j) comb[static_cast<size_t>(j)] = j;
  std::vector<uint64_t> acc_stk(static_cast<size_t>(k) * W, 0ULL);

  auto recompute_from = [&](int start_d) {
    if (start_d == 0) {
      std::memcpy(acc_stk.data(), bits + sidx[static_cast<size_t>(comb[0])] * W, W * sizeof(uint64_t));
      start_d = 1;
    }
    for (int d = start_d; d < k - 1; ++d) {
      const uint64_t* prev = acc_stk.data() + static_cast<size_t>(d - 1) * W;
      const uint64_t* row  = bits + sidx[static_cast<size_t>(comb[static_cast<size_t>(d)])] * W;
      uint64_t* cur = acc_stk.data() + static_cast<size_t>(d) * W;
      for (size_t w = 0; w < W; ++w) cur[w] = prev[w] & row[w];
    }
  };
  recompute_from(0);

  mean_k = 0.0;
  m2_k = 0.0;
  cnt = 0;
  for (;;) {
    const uint64_t* prev = acc_stk.data() + static_cast<size_t>(k - 2) * W;
    const uint64_t* last = bits + sidx[static_cast<size_t>(comb[static_cast<size_t>(k - 1)])] * W;
    int sh = 0;
    for (size_t w = 0; w < W; ++w) sh += popcnt64_sw(prev[w] & last[w]);
    ++cnt;
    double x = static_cast<double>(sh);
    double d = x - mean_k;
    mean_k += d / static_cast<double>(cnt);
    m2_k += zeta_m2_increment(d, x - mean_k);

    int pos = k - 1;
    while (pos >= 0 && comb[static_cast<size_t>(pos)] == M - k + pos) --pos;
    if (pos < 0) break;
    comb[static_cast<size_t>(pos)]++;
    for (int j = pos + 1; j < k; ++j) comb[static_cast<size_t>(j)] = comb[static_cast<size_t>(j - 1)] + 1;
    if (pos < k - 1) recompute_from(pos);
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void zeta_mc_chunk_impl(const uint64_t* bits, const size_t* sidx,
                                      int M, int k, size_t W,
                                      uint64_t base_seed, int s_begin, int s_end,
                                      int32_t* vals,
                                      std::vector<uint64_t>& acc,
                                      std::vector<int>& picked) noexcept {
  for (int s = s_begin; s < s_end; ++s) {
    Xoshiro256V3 rng(base_seed + static_cast<uint64_t>(s + 1) * 2654435761ULL);
    for (int j = 0; j < k; ++j) {
      int r = static_cast<int>(rng.next_below(static_cast<uint64_t>(M - k + j + 1)));
      bool found = false;
      for (int p = 0; p < j; ++p) { if (picked[static_cast<size_t>(p)] == r) { found = true; break; } }
      picked[static_cast<size_t>(j)] = found ? (M - k + j) : r;
    }
    std::memcpy(acc.data(), bits + sidx[static_cast<size_t>(picked[0])] * W, W * sizeof(uint64_t));
    bool any_nz = true;
    for (int j = 1; j < k && any_nz; ++j) {
      const uint64_t* row = bits + sidx[static_cast<size_t>(picked[static_cast<size_t>(j)])] * W;
      uint64_t or_all = 0ULL;
      for (size_t w = 0; w < W; ++w) { acc[w] &= row[w]; or_all |= acc[w]; }
      any_nz = (or_all != 0ULL);
    }
    int sh = 0;
    if (any_nz) {
      for (size_t w = 0; w < W; ++w) sh += popcnt64_sw(acc[w]);
    }
    vals[static_cast<size_t>(s)] = sh;
  }
}

static void zeta_ord1_scalar(const uint64_t* bits, const size_t* sidx, int M, size_t W,
                             double& mean1, double& m2_1) noexcept {
  zeta_ord1_impl<0>(bits, sidx, M, W, mean1, m2_1);
}
static void zeta_exact_scalar(const uint64_t* bits, const size_t* sidx, int M, int k, size_t W,
                              double& mean_k, double& m2_k, int64_t& cnt) {
  zeta_exact_impl<0>(bits, sidx, M, k, W, mean_k, m2_k, cnt);
}
static void zeta_mc_chunk_scalar(const uint64_t* bits, const size_t* sidx, int M, int k, size_t W,
                                 uint64_t base_seed, int s_begin, int s_end, int32_t* vals,
                                 std::vector<uint64_t>& acc, std::vector<int>& picked) noexcept {
  zeta_mc_chunk_impl<0>(bits, sidx, M, k, W, base_seed, s_begin, s_end, vals, acc, picked);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT
static void zeta_ord1_avx2(const uint64_t* bits, const size_t* sidx, int M, size_t W,
                           double& mean1, double& m2_1) noexcept {
  zeta_ord1_impl<1>(bits, sidx, M, W, mean1, m2_1);
}
FB_TARGET_AVX2_POPCNT
static void zeta_exact_avx2(const uint64_t* bits, const size_t* sidx, int M, int k, size_t W,
                            double& mean_k, double& m2_k, int64_t& cnt) {
  zeta_exact_impl<1>(bits, sidx, M, k, W, mean_k, m2_k, cnt);
}
FB_TARGET_AVX2_POPCNT
static void zeta_mc_chunk_avx2(const uint64_t* bits, const size_t* sidx, int M, int k, size_t W,
                               uint64_t base_seed, int s_begin, int s_end, int32_t* vals,
                               std::vector<uint64_t>& acc, std::vector<int>& picked) noexcept {
  zeta_mc_chunk_impl<1>(bits, sidx, M, k, W, base_seed, s_begin, s_end, vals, acc, picked);
}
#endif

} // namespace fb3

// [[Rcpp::export(rng = false)]]
LogicalVector fastbiodiv_simd_info_cpp() {
  bool has_omp = false;
#ifdef _OPENMP
  has_omp = true;
#endif
  bool a = false, f = false, p = false, b = false;
#if FB_HAS_X86_RUNTIME_SIMD
  __builtin_cpu_init();
  a = __builtin_cpu_supports("avx2");
  f = __builtin_cpu_supports("fma");
  p = __builtin_cpu_supports("popcnt");
  b = __builtin_cpu_supports("bmi2");
#endif
  return LogicalVector::create(
    _["openmp"]        = has_omp,
    _["avx2"]          = a,
    _["fma"]           = f,
    _["popcnt"]        = p,
    _["bmi2"]          = b,
    _["simd_dispatch"] = fb_simd::use_avx2_popcnt()
  );
}

// Internal non-exported test hook to verify 0.0-ULP scalar vs AVX2+POPCNT bit-identity.
// [[Rcpp::export(rng = false)]]
bool fastbiodiv_set_simd_force_scalar_cpp(bool force) {
  return fb_simd::force_scalar_flag().exchange(force, std::memory_order_relaxed);
}

static inline void validate_bits_v3(const RawVector& bits_raw, size_t n_rows, int n_sp, const char* fn) {
  if (n_sp < 0) stop("`n_sp` must be non-negative in `%s`.", fn);
  const size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  if (static_cast<size_t>(bits_raw.size()) != n_rows * W * sizeof(uint64_t)) {
    stop("`bits_raw` byte length mismatch in `%s`.", fn);
  }
  if (n_rows == 0 || W == 0 || (n_sp & 63) == 0) return;
  const unsigned char* bytes = RAW_RO(bits_raw);
  const uint64_t invalid_mask = ~((1ULL << (n_sp & 63)) - 1ULL);
  for (size_t i = 0; i < n_rows; ++i) {
    if ((fb_bits::load_word(bytes, i * W + (W - 1ULL)) & invalid_mask) != 0ULL) {
      stop("`%s`: dirty padding bits detected beyond declared `n_sp`.", fn);
    }
  }
}

// 1. 64-Cell SIMD Bit-Transpose + Postorder Branch-OR Curveball CANAPE (v0.3.0)
// Exact parity (<= 1e-12) with v0.2.0 canape_curveball_cpp & bit-identical 1T == 8T!
// [[Rcpp::export(rng = false)]]
List canape_curveball_v3_cpp(RawVector occ_bits_raw,
                             int n_occ,
                             int n_sp,
                             NumericVector area_occ,
                             IntegerVector tip_to_sp0,
                             IntegerVector po_parent0,
                             IntegerVector po_child0,
                             IntegerVector edge_child0,
                             int n_nodes,
                             NumericVector edge_len_obs,
                             NumericVector edge_len_alt,
                             int n_rand = 999,
                             int burnin_trades = 1000,
                             int thin_trades = 100,
                             int n_chains = 8,
                             int seed = 123,
                             int n_threads = 1) {
  if (n_occ < 0 || n_sp < 0) stop("Invalid dimensions in `canape_curveball_v3_cpp`.");
  const size_t no = static_cast<size_t>(n_occ);
  validate_bits_v3(occ_bits_raw, no, n_sp, "canape_curveball_v3_cpp");
  const size_t W  = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  const size_t ne = static_cast<size_t>(edge_len_obs.size());
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips = tip_to_sp0.size();
  const size_t n_blocks = (no + 63ULL) / 64ULL;

  const auto orig_bits_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* orig_bits = orig_bits_words.data();
  const double* av  = REAL(area_occ);
  const double* lo  = REAL(edge_len_obs);
  const double* la  = REAL(edge_len_alt);
  const int* t2sp   = INTEGER(tip_to_sp0);
  const int* pop    = INTEGER(po_parent0);
  const int* poc    = INTEGER(po_child0);
  const int* ech    = INTEGER(edge_child0);

  bool uniform_area = (no > 0);
  double area0 = (no > 0) ? av[0] : 1.0;
  for (size_t i = 1; i < no; ++i) {
    if (av[i] != area0) { uniform_area = false; break; }
  }

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
  std::vector<double> obs_pe_o(no), obs_pe_a(no), obs_rpe(no);
  std::vector<double> tmp_rng(ne), tmp_wo(ne), tmp_wa(ne);
  std::vector<uint64_t> tmp_sp(static_cast<size_t>(n_sp)), tmp_nd(static_cast<size_t>(n_nodes));
  std::vector<uint64_t> tmp_bm(n_blocks * ne);
#if FB_HAS_X86_RUNTIME_SIMD
  if (use_avx2) {
    fb3::eval_pe_rpe_64_avx2(orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                             uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                             obs_pe_o, obs_pe_a, obs_rpe, tmp_rng, tmp_wo, tmp_wa, tmp_sp, tmp_nd, tmp_bm);
  } else
#endif
  {
    fb3::eval_pe_rpe_64_scalar(orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                               uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                               obs_pe_o, obs_pe_a, obs_rpe, tmp_rng, tmp_wo, tmp_wa, tmp_sp, tmp_nd, tmp_bm);
  }

  int nc = std::max(1, std::min(n_chains, n_rand));
  std::vector<int> sims_per_chain(static_cast<size_t>(nc), n_rand / nc);
  for (int c = 0; c < (n_rand % nc); ++c) sims_per_chain[static_cast<size_t>(c)]++;

  std::vector<std::vector<int32_t>> ge_o_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));
  std::vector<std::vector<int32_t>> ge_a_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));
  std::vector<std::vector<int32_t>> ge_r_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));
  std::vector<std::vector<int32_t>> le_r_ch(static_cast<size_t>(nc), std::vector<int32_t>(no, 0));

#ifdef _OPENMP
  const int nt = std::max(1, std::min(n_threads, nc));
#else
  (void)n_threads;
#endif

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
        fb3::canape_v3_chain_avx2(ch, n_sim, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                  uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                                  burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe,
                                  ge_o_ch[static_cast<size_t>(ch)], ge_a_ch[static_cast<size_t>(ch)],
                                  ge_r_ch[static_cast<size_t>(ch)], le_r_ch[static_cast<size_t>(ch)]);
      } else
#endif
      {
        fb3::canape_v3_chain_scalar(ch, n_sim, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                    uniform_area, area0, av, lo, la, t2sp, pop, poc, ech,
                                    burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe,
                                    ge_o_ch[static_cast<size_t>(ch)], ge_a_ch[static_cast<size_t>(ch)],
                                    ge_r_ch[static_cast<size_t>(ch)], le_r_ch[static_cast<size_t>(ch)]);
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  NumericVector out_pe_o(static_cast<R_xlen_t>(no)), out_pe_a(static_cast<R_xlen_t>(no)), out_rpe(static_cast<R_xlen_t>(no));
  NumericVector p_pe_o_hi(static_cast<R_xlen_t>(no)), p_pe_a_hi(static_cast<R_xlen_t>(no)), p_rpe_hi(static_cast<R_xlen_t>(no)), p_rpe_lo(static_cast<R_xlen_t>(no));
  double denom = static_cast<double>(n_rand + 1);
  for (size_t i = 0; i < no; ++i) {
    int32_t sgo = 0, sga = 0, sgr = 0, slr = 0;
    for (int ch = 0; ch < nc; ++ch) {
      sgo += ge_o_ch[static_cast<size_t>(ch)][i];
      sga += ge_a_ch[static_cast<size_t>(ch)][i];
      sgr += ge_r_ch[static_cast<size_t>(ch)][i];
      slr += le_r_ch[static_cast<size_t>(ch)][i];
    }
    out_pe_o[static_cast<R_xlen_t>(i)]  = obs_pe_o[i];
    out_pe_a[static_cast<R_xlen_t>(i)]  = obs_pe_a[i];
    out_rpe[static_cast<R_xlen_t>(i)]   = obs_rpe[i];
    p_pe_o_hi[static_cast<R_xlen_t>(i)] = static_cast<double>(sgo + 1) / denom;
    p_pe_a_hi[static_cast<R_xlen_t>(i)] = static_cast<double>(sga + 1) / denom;
    p_rpe_hi[static_cast<R_xlen_t>(i)]  = std::isfinite(obs_rpe[i]) ? (static_cast<double>(sgr + 1) / denom) : NA_REAL;
    p_rpe_lo[static_cast<R_xlen_t>(i)]  = std::isfinite(obs_rpe[i]) ? (static_cast<double>(slr + 1) / denom) : NA_REAL;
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

// 2. Deduplicated + 64-Cell Postorder + Pre-Sorted Early-Exit MNTD SES Phylo (v0.3.0)
// Exact parity (<= 1e-12) vs v0.2.0 & bit-identical 1T == 8T!
// [[Rcpp::export(rng = false)]]
List ses_phylo_v3_cpp(RawVector occ_bits_raw,
                      int n_occ,
                      int n_sp,
                      NumericVector area_occ,
                      IntegerVector tip_to_sp0,
                      IntegerVector po_parent0,
                      IntegerVector po_child0,
                      IntegerVector edge_child0,
                      int n_nodes,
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
  if (n_occ < 0 || n_sp < 0) stop("Invalid dimensions in `ses_phylo_v3_cpp`.");
  const size_t no = static_cast<size_t>(n_occ);
  validate_bits_v3(occ_bits_raw, no, n_sp, "ses_phylo_v3_cpp");
  const size_t W  = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  const size_t ne = static_cast<size_t>(edge_len.size());
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips = tip_to_sp0.size();

  const auto bits_obs_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* bits_obs = bits_obs_words.data();
  const double* av  = REAL(area_occ);
  const double* el  = REAL(edge_len);
  const int* t2sp   = INTEGER(tip_to_sp0);
  const int* pop    = INTEGER(po_parent0);
  const int* poc    = INTEGER(po_child0);
  const int* ech    = INTEGER(edge_child0);

  // Row-major cophenetic matrix + pre-sorted nearest-neighbour order per species (for early-exit MNTD!)
  const bool need_coph = compute_mpd || compute_mntd;
  std::vector<double> D_coph;
  std::vector<int>    nbr_id;
  std::vector<double> nbr_d;
  const int n_nbr = std::max(0, n_sp - 1);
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
    if (compute_mntd && n_sp >= 2) {
      nbr_id.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_nbr));
      nbr_d.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_nbr));
      std::vector<std::pair<double, int>> tmp(static_cast<size_t>(n_nbr));
      for (int i = 0; i < n_sp; ++i) {
        int ptr = 0;
        const double* dr = D_coph.data() + static_cast<size_t>(i) * static_cast<size_t>(n_sp);
        for (int j = 0; j < n_sp; ++j) {
          if (j != i) tmp[static_cast<size_t>(ptr++)] = {dr[j], j};
        }
        std::sort(tmp.begin(), tmp.end());
        for (int k = 0; k < n_nbr; ++k) {
          nbr_d[static_cast<size_t>(i) * static_cast<size_t>(n_nbr) + static_cast<size_t>(k)]  = tmp[static_cast<size_t>(k)].first;
          nbr_id[static_cast<size_t>(i) * static_cast<size_t>(n_nbr) + static_cast<size_t>(k)] = tmp[static_cast<size_t>(k)].second;
        }
      }
    }
  }

  // Under tip_shuffle (null_model == 0), deduplicate occupied rows ONCE -> massive speedup!
  const bool use_dedup = (null_model == 0);
  std::vector<uint64_t> u_bits;
  std::vector<int32_t>  row_to_u;
  std::vector<double>   u_area;
  size_t M = no;
  const uint64_t* base_bits = bits_obs;
  const double*   base_area = av;

  if (use_dedup) {
    M = fb3::deduplicate_bitsets(bits_obs, no, W, u_bits, row_to_u);
    u_area.assign(M, 0.0);
    for (size_t i = 0; i < no; ++i) u_area[static_cast<size_t>(row_to_u[i])] += av[i];
    base_bits = u_bits.data();
    base_area = u_area.data();
  }

  const size_t n_blocks = (M + 63ULL) / 64ULL;

  // Pre-transpose all M rows ONCE when tip_shuffle is active (ZERO transposes across n_rand perms!)
  std::vector<uint64_t> pre_sp_blocks;
  if (use_dedup && (compute_pd || compute_pe)) {
    pre_sp_blocks.resize(n_blocks * static_cast<size_t>(n_sp));
    for (size_t b = 0; b < n_blocks; ++b) {
      size_t i0 = b * 64ULL;
      size_t len = std::min<size_t>(64ULL, M - i0);
      fb3::transpose_block_64(base_bits, i0, len, W, n_sp, pre_sp_blocks.data() + b * static_cast<size_t>(n_sp));
    }
  }

  // Pre-extract species lists for all M unique communities when tip_shuffle is active
  std::vector<std::vector<int>> u_sp_list;
  if (use_dedup && need_coph) {
    u_sp_list.resize(M);
    for (size_t i = 0; i < M; ++i) {
      const uint64_t* row = base_bits + i * W;
      for (size_t w = 0; w < W; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) {
          u_sp_list[i].push_back(base + fb3::ctz64_v3(u));
          u &= (u - 1ULL);
        }
      }
    }
  }

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  // Observed metrics
  std::vector<double> obs_pd, obs_pe, obs_mpd, obs_mntd;
  std::vector<uint64_t> t_sp(static_cast<size_t>(n_sp)), t_nd(static_cast<size_t>(n_nodes));
  std::vector<uint64_t> t_bm(compute_pe ? (n_blocks * ne) : 0ULL);
  std::vector<double> t_rng(ne), t_wpe(ne);
  std::vector<int> t_spt, t_orig;
  t_spt.reserve(static_cast<size_t>(n_sp)); t_orig.reserve(static_cast<size_t>(n_sp));
#if FB_HAS_X86_RUNTIME_SIMD
  if (use_avx2) {
    fb3::ses_v3_eval_M_avx2(base_bits, base_bits, nullptr, nullptr,
                            M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                            use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                            n_nbr, base_area, el, t2sp, pop, poc, ech,
                            pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                            obs_pd, obs_pe, obs_mpd, obs_mntd, t_sp, t_nd, t_bm, t_rng, t_wpe, t_spt, t_orig);
  } else
#endif
  {
    fb3::ses_v3_eval_M_scalar(base_bits, base_bits, nullptr, nullptr,
                              M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                              use_dedup, compute_pd, compute_pe, need_coph, compute_mpd, compute_mntd,
                              n_nbr, base_area, el, t2sp, pop, poc, ech,
                              pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                              obs_pd, obs_pe, obs_mpd, obs_mntd, t_sp, t_nd, t_bm, t_rng, t_wpe, t_spt, t_orig);
  }

  int nc = std::max(1, std::min(n_chains, std::max(1, n_rand)));

  std::vector<std::vector<fb3::WelfordCellV3>> w_pd(compute_pd ? static_cast<size_t>(nc) : 0ULL);
  std::vector<std::vector<fb3::WelfordCellV3>> w_pe(compute_pe ? static_cast<size_t>(nc) : 0ULL);
  std::vector<std::vector<fb3::WelfordCellV3>> w_mpd(compute_mpd ? static_cast<size_t>(nc) : 0ULL);
  std::vector<std::vector<fb3::WelfordCellV3>> w_mntd(compute_mntd ? static_cast<size_t>(nc) : 0ULL);
  for (int c = 0; c < nc; ++c) {
    if (compute_pd)   w_pd[static_cast<size_t>(c)].resize(M);
    if (compute_pe)   w_pe[static_cast<size_t>(c)].resize(M);
    if (compute_mpd)  w_mpd[static_cast<size_t>(c)].resize(M);
    if (compute_mntd) w_mntd[static_cast<size_t>(c)].resize(M);
  }

#ifdef _OPENMP
  const int nt = std::max(1, std::min(n_threads, nc));
#else
  (void)n_threads;
#endif

  if (n_rand > 0) {
    fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
#endif
    for (int ch = 0; ch < nc; ++ch) {
      if (omp_err.has_error()) continue;
      try {
        int r_start = (n_rand * ch) / nc;
        int r_end   = (n_rand * (ch + 1)) / nc;
        auto* pd_ptr   = compute_pd   ? &w_pd[static_cast<size_t>(ch)]   : nullptr;
        auto* pe_ptr   = compute_pe   ? &w_pe[static_cast<size_t>(ch)]   : nullptr;
        auto* mpd_ptr  = compute_mpd  ? &w_mpd[static_cast<size_t>(ch)]  : nullptr;
        auto* mntd_ptr = compute_mntd ? &w_mntd[static_cast<size_t>(ch)] : nullptr;
#if FB_HAS_X86_RUNTIME_SIMD
        if (use_avx2) {
          fb3::ses_v3_chain_avx2(ch, r_start, r_end, bits_obs, base_bits,
                                 no, M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                 null_model, use_dedup, compute_pd, compute_pe,
                                 need_coph, compute_mpd, compute_mntd, n_nbr,
                                 burnin_trades, thin_trades, seed, base_area, el, t2sp, pop, poc, ech,
                                 pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                                 obs_pd, obs_pe, obs_mpd, obs_mntd,
                                 pd_ptr, pe_ptr, mpd_ptr, mntd_ptr);
        } else
#endif
        {
          fb3::ses_v3_chain_scalar(ch, r_start, r_end, bits_obs, base_bits,
                                   no, M, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                   null_model, use_dedup, compute_pd, compute_pe,
                                   need_coph, compute_mpd, compute_mntd, n_nbr,
                                   burnin_trades, thin_trades, seed, base_area, el, t2sp, pop, poc, ech,
                                   pre_sp_blocks, u_sp_list, D_coph, nbr_id, nbr_d,
                                   obs_pd, obs_pe, obs_mpd, obs_mntd,
                                   pd_ptr, pe_ptr, mpd_ptr, mntd_ptr);
        }
      } catch (...) {
        omp_err.capture();
      }
    }
    omp_err.rethrow_if_error();
  }

  auto finalize_metric = [&](const std::vector<double>& obs_v,
                             const std::vector<std::vector<fb3::WelfordCellV3>>& w_ch) -> List {
    std::vector<double> u_mean(M, NA_REAL), u_sd(M, NA_REAL), u_ses(M, NA_REAL), u_p(M, NA_REAL);
    for (size_t u = 0; u < M; ++u) {
      if (n_rand > 0 && std::isfinite(obs_v[u])) {
        fb3::WelfordCellV3 acc;
        for (int ch = 0; ch < nc; ++ch) acc.merge(w_ch[static_cast<size_t>(ch)][u]);
        if (acc.n >= 2.0) {
          double sd_v = std::sqrt(std::max(0.0, acc.m2 / (acc.n - 1.0)));
          double ref_sc = std::max(std::abs(obs_v[u]), std::abs(acc.mean));
          double sd_thr = (ref_sc > 0.0) ? (1e-12 * ref_sc) : 0.0;
          u_mean[u] = acc.mean;
          u_sd[u]   = sd_v;
          u_ses[u]  = (sd_v > sd_thr) ? ((obs_v[u] - acc.mean) / sd_v) : NA_REAL;
          double p_hi = static_cast<double>(acc.ge + 1) / (acc.n + 1.0);
          double p_lo = static_cast<double>(acc.le + 1) / (acc.n + 1.0);
          u_p[u] = std::min(1.0, 2.0 * std::min(p_hi, p_lo));
        }
      }
    }
    NumericVector o_obs(static_cast<R_xlen_t>(no)), o_mean(static_cast<R_xlen_t>(no)),
                  o_sd(static_cast<R_xlen_t>(no)), o_ses(static_cast<R_xlen_t>(no)),
                  o_p(static_cast<R_xlen_t>(no));
    for (size_t i = 0; i < no; ++i) {
      size_t u = use_dedup ? static_cast<size_t>(row_to_u[i]) : i;
      o_obs[static_cast<R_xlen_t>(i)]  = obs_v[u];
      o_mean[static_cast<R_xlen_t>(i)] = u_mean[u];
      o_sd[static_cast<R_xlen_t>(i)]   = u_sd[u];
      o_ses[static_cast<R_xlen_t>(i)]  = u_ses[u];
      o_p[static_cast<R_xlen_t>(i)]    = u_p[u];
    }
    return List::create(_["obs"] = o_obs, _["null_mean"] = o_mean, _["null_sd"] = o_sd,
                        _["ses"] = o_ses, _["p_two_tailed"] = o_p);
  };

  fb::NamedResult out(compute_pd + compute_pe + compute_mpd + compute_mntd + 1);
  if (compute_pd)   out.add("PD", finalize_metric(obs_pd, w_pd));
  if (compute_pe)   out.add("PE", finalize_metric(obs_pe, w_pe));
  if (compute_mpd)  out.add("MPD", finalize_metric(obs_mpd, w_mpd));
  if (compute_mntd) out.add("MNTD", finalize_metric(obs_mntd, w_mntd));
  out.add("n_unique_communities", static_cast<int>(M));
  return out.finish();
}

// 3. C++17 OpenMP Bioregions Explained Variance (R^2) & Exact Mean Silhouette across all k
// [[Rcpp::export(rng = false)]]
DataFrame bioregions_k_diag_cpp(NumericMatrix d_mat,
                                IntegerMatrix cutree_mat,
                                IntegerVector k_vals,
                                int n_threads = 1) {
  const int n = d_mat.nrow();
  if (d_mat.ncol() != n) stop("`d_mat` must be a square n x n matrix.");
  const int n_k = cutree_mat.ncol();
  if (cutree_mat.nrow() != n) stop("`cutree_mat` row count must match `d_mat`.");
  if (k_vals.size() != n_k) stop("`k_vals` length must match `ncol(cutree_mat)`.");
  const double* dp = REAL(d_mat);
  const int* cp = INTEGER(cutree_mat);
  const int* kp = INTEGER(k_vals);
  for (int ki = 0; ki < n_k; ++ki) {
    if (kp[ki] == NA_INTEGER || kp[ki] < 1) {
      stop("`k_vals` must contain finite positive integers >= 1.");
    }
  }

  NumericVector ev_out(n_k, NA_REAL);
  NumericVector sil_out(n_k, NA_REAL);
  double* evp = REAL(ev_out);
  double* silp = REAL(sil_out);
#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt) if(nt > 1 && n_k > 1)
#endif
  for (int ki = 0; ki < n_k; ++ki) {
    if (omp_err.has_error()) continue;
    try {
      int kk = kp[ki];
      const int* cl = cp + static_cast<size_t>(ki) * static_cast<size_t>(n);

      std::vector<int> cl_size(static_cast<size_t>(kk), 0);
      int n_assigned = 0;
      for (int i = 0; i < n; ++i) {
        if (cl[i] == NA_INTEGER) continue;
        int g = cl[i] - 1;
        if (g >= 0 && g < kk) {
          cl_size[static_cast<size_t>(g)]++;
          ++n_assigned;
        }
      }

      std::vector<double> g_ss(static_cast<size_t>(kk), 0.0);
      double tot_ss_ki = 0.0;
      double sil_sum = 0.0;
      std::vector<double> d_to_g(static_cast<size_t>(kk), 0.0);

      for (int i = 0; i < n; ++i) {
        if (cl[i] == NA_INTEGER) continue;
        int gi = cl[i] - 1;
        if (gi < 0 || gi >= kk) continue;
        const double* col = dp + static_cast<size_t>(i) * static_cast<size_t>(n);
        std::fill(d_to_g.begin(), d_to_g.end(), 0.0);
        for (int j = 0; j < n; ++j) {
          if (cl[j] == NA_INTEGER) continue;
          int gj = cl[j] - 1;
          if (gj < 0 || gj >= kk) continue;
          double d = col[j];
          double d2 = d * d;
          tot_ss_ki += d2;
          d_to_g[static_cast<size_t>(gj)] += d;
          if (gj == gi) g_ss[static_cast<size_t>(gi)] += d2;
        }
        int sz_i = cl_size[static_cast<size_t>(gi)];
        if (sz_i > 1) {
          double a_i = d_to_g[static_cast<size_t>(gi)] / static_cast<double>(sz_i - 1);
          double b_i = std::numeric_limits<double>::infinity();
          for (int g = 0; g < kk; ++g) {
            if (g == gi || cl_size[static_cast<size_t>(g)] == 0) continue;
            double md = d_to_g[static_cast<size_t>(g)] / static_cast<double>(cl_size[static_cast<size_t>(g)]);
            if (md < b_i) b_i = md;
          }
          double den = std::max(a_i, b_i);
          if (std::isfinite(den) && den > 0.0) sil_sum += (b_i - a_i) / den;
        }
      }

      if (n_assigned > 0) tot_ss_ki /= (2.0 * static_cast<double>(n_assigned));
      double wss = 0.0;
      for (int g = 0; g < kk; ++g) {
        if (cl_size[static_cast<size_t>(g)] > 1) {
          wss += g_ss[static_cast<size_t>(g)] / (2.0 * static_cast<double>(cl_size[static_cast<size_t>(g)]));
        }
      }
      evp[ki]  = (tot_ss_ki > 0.0 && n_assigned > 0) ? std::max(0.0, std::min(1.0, 1.0 - wss / tot_ss_ki)) : NA_REAL;
      silp[ki] = (n_assigned > 0) ? (sil_sum / static_cast<double>(n_assigned)) : NA_REAL;
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  return DataFrame::create(
    _["k"]               = k_vals,
    _["explained_var"]   = ev_out,
    _["mean_silhouette"] = sil_out,
    _["stringsAsFactors"] = false
  );
}

// 4. C++17 OpenMP Direct Bitset Nearest-Prototype Bioregion Assignment & Species Frequencies
// Eliminates dense biodiv_unpack() allocation on 70k+ cell landscapes!
// [[Rcpp::export(rng = false)]]
List bioregions_assign_proto_cpp(RawVector bits_raw,
                                 double n_cells_d,
                                 int n_sp,
                                 IntegerVector occ_idx_1based,
                                 IntegerVector clust_sites_1based,
                                 IntegerVector cl_sub_1based,
                                 int k_opt,
                                 bool assign_all,
                                 int n_threads = 1) {
  const size_t n_cells = static_cast<size_t>(n_cells_d);
  if (n_sp < 0) stop("`n_sp` must be non-negative in `bioregions_assign_proto_cpp`.");
  const size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  if (static_cast<size_t>(bits_raw.size()) != n_cells * W * sizeof(uint64_t)) {
    stop("`bits_raw` byte length mismatch in `bioregions_assign_proto_cpp`.");
  }
  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();
  if (n_cells > 0 && W > 0 && (n_sp & 63) != 0) {
    const uint64_t invalid_mask = ~((1ULL << (n_sp & 63)) - 1ULL);
    for (size_t i = 0; i < n_cells; ++i) {
      if ((bits[i * W + (W - 1ULL)] & invalid_mask) != 0ULL) {
        stop("`bioregions_assign_proto_cpp`: dirty padding bits detected beyond declared `n_sp`.");
      }
    }
  }
  const size_t n_occ = static_cast<size_t>(occ_idx_1based.size());
  const size_t n_sub = static_cast<size_t>(clust_sites_1based.size());

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  IntegerVector cl_all(static_cast<R_xlen_t>(n_cells), NA_INTEGER);
  int* cla = INTEGER(cl_all);

  if (!assign_all) {
    for (size_t i = 0; i < n_sub; ++i) {
      int cid = clust_sites_1based[static_cast<R_xlen_t>(i)] - 1;
      cla[cid] = cl_sub_1based[static_cast<R_xlen_t>(i)];
    }
  } else {
    // Compute prototype frequencies [k_opt x n_sp] directly from bitsets of clust_sites
    std::vector<double> prot(static_cast<size_t>(k_opt) * static_cast<size_t>(n_sp), 0.0);
    std::vector<int> cnt(static_cast<size_t>(k_opt), 0);
    for (size_t i = 0; i < n_sub; ++i) {
      int g = cl_sub_1based[static_cast<R_xlen_t>(i)] - 1;
      int cid = clust_sites_1based[static_cast<R_xlen_t>(i)] - 1;
      if (g < 0 || g >= k_opt) continue;
      cnt[static_cast<size_t>(g)]++;
      const uint64_t* row = bits + static_cast<size_t>(cid) * W;
      double* pg = prot.data() + static_cast<size_t>(g) * static_cast<size_t>(n_sp);
      for (size_t w = 0; w < W; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) { pg[base + fb3::ctz64_v3(u)] += 1.0; u &= (u - 1ULL); }
      }
    }
    // L2-normalize prototypes (transpose to [n_sp x k_opt] for cache-hot dot products!)
    std::vector<double> prot_T(static_cast<size_t>(n_sp) * static_cast<size_t>(k_opt), 0.0);
    for (int g = 0; g < k_opt; ++g) {
      double inv_c = (cnt[static_cast<size_t>(g)] > 0) ? (1.0 / static_cast<double>(cnt[static_cast<size_t>(g)])) : 0.0;
      double nsq = 0.0;
      double* pg = prot.data() + static_cast<size_t>(g) * static_cast<size_t>(n_sp);
      for (int s = 0; s < n_sp; ++s) { pg[s] *= inv_c; nsq += pg[s] * pg[s]; }
      double inv_n = 1.0 / std::sqrt(std::max(1e-12, nsq));
      for (int s = 0; s < n_sp; ++s) {
        prot_T[static_cast<size_t>(s) * static_cast<size_t>(k_opt) + static_cast<size_t>(g)] = pg[s] * inv_n;
      }
    }

    const int* oidx = INTEGER(occ_idx_1based);
    fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && n_occ >= 2048)
#endif
    {
      bool local_ok = true;
      std::vector<double> scores;
      try {
        scores.resize(static_cast<size_t>(k_opt));
      } catch (...) {
        local_ok = false;
        omp_err.capture();
      }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int64_t ii = 0; ii < static_cast<int64_t>(n_occ); ++ii) {
        if (!local_ok || omp_err.has_error()) continue;
        size_t cid = static_cast<size_t>(oidx[ii] - 1);
        const uint64_t* row = bits + cid * W;
        std::fill(scores.begin(), scores.end(), 0.0);
        for (size_t w = 0; w < W; ++w) {
          uint64_t u = row[w];
          int base = static_cast<int>(w << 6);
          while (u) {
            int sp = base + fb3::ctz64_v3(u);
            const double* pt = prot_T.data() + static_cast<size_t>(sp) * static_cast<size_t>(k_opt);
            for (int g = 0; g < k_opt; ++g) scores[static_cast<size_t>(g)] += pt[g];
            u &= (u - 1ULL);
          }
        }
        int best_g = 0;
        double best_s = scores[0];
        for (int g = 1; g < k_opt; ++g) {
          if (scores[static_cast<size_t>(g)] > best_s) { best_s = scores[static_cast<size_t>(g)]; best_g = g; }
        }
        cla[cid] = best_g + 1;
      }
    }
    omp_err.rethrow_if_error();
  }

  // Compute exact per-bioregion species frequency matrix [k_opt x n_sp] directly from bitsets!
  NumericMatrix reg_freq(k_opt, n_sp);
  IntegerVector reg_cells(k_opt, 0);
  std::vector<std::vector<int>> cnt_sp(static_cast<size_t>(k_opt), std::vector<int>(static_cast<size_t>(n_sp), 0));

  for (size_t i = 0; i < n_cells; ++i) {
    int g = cla[i];
    if (g == NA_INTEGER || g < 1 || g > k_opt) continue;
    int g0 = g - 1;
    reg_cells[g0]++;
    const uint64_t* row = bits + i * W;
    int* dst = cnt_sp[static_cast<size_t>(g0)].data();
    for (size_t w = 0; w < W; ++w) {
      uint64_t u = row[w];
      int base = static_cast<int>(w << 6);
      while (u) { dst[base + fb3::ctz64_v3(u)]++; u &= (u - 1ULL); }
    }
  }
  double* rfp = REAL(reg_freq);
  for (int g = 0; g < k_opt; ++g) {
    double inv_c = (reg_cells[g] > 0) ? (1.0 / static_cast<double>(reg_cells[g])) : 0.0;
    for (int s = 0; s < n_sp; ++s) {
      rfp[static_cast<size_t>(s) * static_cast<size_t>(k_opt) + static_cast<size_t>(g)] =
        static_cast<double>(cnt_sp[static_cast<size_t>(g)][static_cast<size_t>(s)]) * inv_c;
    }
  }

  return List::create(_["cluster"] = cl_all, _["reg_freq"] = reg_freq, _["reg_cells"] = reg_cells);
}

// 5. C++17 OpenMP Multi-Site Zeta Diversity (Exact Combinations & Hardware-Popcount Monte Carlo)
// [[Rcpp::export(rng = false)]]
DataFrame zeta_u64_cpp(RawVector bits_raw,
                       double n_cells_d,
                       int n_sp,
                       IntegerVector site_idx_1based,
                       int max_order = 10,
                       int sam = 1000,
                       int exact_cap = 50000,
                       int seed = 123,
                       int n_threads = 1) {
  const size_t n_cells = static_cast<size_t>(n_cells_d);
  if (n_sp < 0) stop("`n_sp` must be non-negative in `zeta_u64_cpp`.");
  const size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  if (static_cast<size_t>(bits_raw.size()) != n_cells * W * sizeof(uint64_t)) {
    stop("`bits_raw` byte length mismatch in `zeta_u64_cpp`.");
  }
  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();
  if (n_cells > 0 && W > 0 && (n_sp & 63) != 0) {
    const uint64_t invalid_mask = ~((1ULL << (n_sp & 63)) - 1ULL);
    for (size_t i = 0; i < n_cells; ++i) {
      if ((bits[i * W + (W - 1ULL)] & invalid_mask) != 0ULL) {
        stop("`zeta_u64_cpp`: dirty padding bits detected beyond declared `n_sp`.");
      }
    }
  }
  const int M = site_idx_1based.size();
  int K = std::max(1, std::min(max_order, M));

  std::vector<size_t> sidx(static_cast<size_t>(M));
  std::vector<uint8_t> seen(n_cells, 0u);
  for (int i = 0; i < M; ++i) {
    int raw_v = site_idx_1based[i];
    if (raw_v == NA_INTEGER || raw_v < 1 || static_cast<size_t>(raw_v) > n_cells) {
      stop("`site_idx_1based` out of bounds or NA.");
    }
    size_t idx0 = static_cast<size_t>(raw_v - 1);
    if (seen[idx0]) {
      stop("`site_idx_1based` must not contain duplicate indices.");
    }
    seen[idx0] = 1u;
    sidx[static_cast<size_t>(i)] = idx0;
  }

  auto choose_le = [](int n, int k, int cap) -> int64_t {
    if (k < 0 || k > n) return 0;
    if (k == 0 || k == n) return 1;
    if (k > n - k) k = n - k;
    int64_t res = 1;
    for (int i = 1; i <= k; ++i) {
      if (res > (static_cast<int64_t>(cap) * i) / (n - k + i) + 1) return -1;
      res = res * (n - k + i) / i;
      if (res > cap) return -1;
    }
    return res;
  };

  IntegerVector ord_v(K);
  NumericVector val_v(K, NA_REAL), sd_v(K, NA_REAL);
  IntegerVector n_sam_v(K, 0);
  LogicalVector exact_v(K, FALSE);

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  // Order 1: exact mean & sample SD of species richness across all M sites
  {
    ord_v[0] = 1;
    double mean1 = 0.0, m2_1 = 0.0;
#if FB_HAS_X86_RUNTIME_SIMD
    if (use_avx2) {
      fb3::zeta_ord1_avx2(bits, sidx.data(), M, W, mean1, m2_1);
    } else
#endif
    {
      fb3::zeta_ord1_scalar(bits, sidx.data(), M, W, mean1, m2_1);
    }
    val_v[0]   = mean1;
    sd_v[0]    = (M > 1) ? std::sqrt(std::max(0.0, m2_1 / static_cast<double>(M - 1))) : 0.0;
    n_sam_v[0] = M;
    exact_v[0] = TRUE;
  }

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  for (int k = 2; k <= K; ++k) {
    ord_v[k - 1] = k;
    int64_t n_comb = choose_le(M, k, exact_cap);
    if (n_comb > 0) {
      double mean_k = 0.0, m2_k = 0.0;
      int64_t cnt = 0;
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        fb3::zeta_exact_avx2(bits, sidx.data(), M, k, W, mean_k, m2_k, cnt);
      } else
#endif
      {
        fb3::zeta_exact_scalar(bits, sidx.data(), M, k, W, mean_k, m2_k, cnt);
      }
      val_v[k - 1]   = mean_k;
      sd_v[k - 1]    = (cnt > 1) ? std::sqrt(std::max(0.0, m2_k / static_cast<double>(cnt - 1))) : 0.0;
      n_sam_v[k - 1] = static_cast<int>(cnt);
      exact_v[k - 1] = TRUE;
    } else {
      // Deterministic per-sample OpenMP Monte Carlo (1T == 8T bit-identical!)
      int n_s = std::max(1, sam);
      std::vector<int32_t> vals(static_cast<size_t>(n_s), 0);
      uint64_t base_seed = static_cast<uint64_t>(seed) + static_cast<uint64_t>(k) * 1000003ULL;
#ifdef _OPENMP
      const int eff_nt = (nt > 1 && n_s >= 64) ? std::min(nt, n_s) : 1;
#endif

      fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(eff_nt) if(eff_nt > 1)
#endif
      {
        int tid = 0;
        int nthr = 1;
#ifdef _OPENMP
        tid = omp_get_thread_num();
        nthr = omp_get_num_threads();
#endif
        int s_begin = (n_s * tid) / nthr;
        int s_end   = (n_s * (tid + 1)) / nthr;
        if (s_begin < s_end && !omp_err.has_error()) {
          try {
            std::vector<uint64_t> acc(W);
            std::vector<int> picked(static_cast<size_t>(k));
#if FB_HAS_X86_RUNTIME_SIMD
            if (use_avx2) {
              fb3::zeta_mc_chunk_avx2(bits, sidx.data(), M, k, W, base_seed,
                                      s_begin, s_end, vals.data(), acc, picked);
            } else
#endif
            {
              fb3::zeta_mc_chunk_scalar(bits, sidx.data(), M, k, W, base_seed,
                                        s_begin, s_end, vals.data(), acc, picked);
            }
          } catch (...) {
            omp_err.capture();
          }
        }
      }
      omp_err.rethrow_if_error();
      double mean_k = 0.0, m2_k = 0.0;
      for (int s = 0; s < n_s; ++s) {
        double x = static_cast<double>(vals[static_cast<size_t>(s)]);
        double d = x - mean_k;
        mean_k += d / static_cast<double>(s + 1);
        m2_k += d * (x - mean_k);
      }
      val_v[k - 1]   = mean_k;
      sd_v[k - 1]    = (n_s > 1) ? std::sqrt(std::max(0.0, m2_k / static_cast<double>(n_s - 1))) : 0.0;
      n_sam_v[k - 1] = n_s;
      exact_v[k - 1] = FALSE;
    }
  }

  return DataFrame::create(
    _["order"]     = ord_v,
    _["zeta_val"]  = val_v,
    _["zeta_sd"]   = sd_v,
    _["n_samples"] = n_sam_v,
    _["exact"]     = exact_v,
    _["stringsAsFactors"] = false
  );
}
