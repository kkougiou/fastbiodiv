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
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fb4 {

static FB_ALWAYS_INLINE int popcnt64(uint64_t x) noexcept {
  return fb_simd::popcnt64(x);
}

static FB_ALWAYS_INLINE int ctz64(uint64_t x) noexcept {
  return fb_simd::ctz64(x);
}

struct Xoshiro256V4 {
  uint64_t s[4];
  static inline uint64_t sm64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  explicit Xoshiro256V4(uint64_t seed) noexcept {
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

static inline void transpose64x64(uint64_t a[64]) noexcept {
  static constexpr uint64_t masks[6] = {
    0x00000000FFFFFFFFULL, 0x0000FFFF0000FFFFULL, 0x00FF00FF00FF00FFULL,
    0x0F0F0F0F0F0F0F0FULL, 0x3333333333333333ULL, 0x5555555555555555ULL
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

static FB_ALWAYS_INLINE void transpose_block_64(const uint64_t* mat, size_t i0, size_t len,
                                      size_t W, int n_sp, uint64_t* sp_mask) noexcept {
  uint64_t tmp[64];
  for (size_t w = 0; w < W; ++w) {
    for (size_t k = 0; k < len; ++k) tmp[k] = mat[(i0 + k) * W + w];
    for (size_t k = len; k < 64ULL; ++k) tmp[k] = 0ULL;
    transpose64x64(tmp);
    int sp_base = static_cast<int>(w << 6);
    int sp_lim  = std::min(n_sp, sp_base + 64);
    for (int s = sp_base; s < sp_lim; ++s) sp_mask[s] = tmp[s - sp_base];
  }
}

static FB_ALWAYS_INLINE void curveball_trade_pair(uint64_t* p1, uint64_t* p2, size_t W,
                                        Xoshiro256V4& rng, std::vector<int>& pool) {
  int k1 = 0, k2 = 0;
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    k1 += popcnt64(p1[w] & d);
    k2 += popcnt64(p2[w] & d);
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

// Pairwise multiset Curveball trade on two rows carrying BOTH stratum labels and continuous values!
// Preserves exact per-row & per-column stratum multisets and continuous cell values.
static inline void quantize_curveball_trade(uint8_t* r1, uint8_t* r2,
                                            double* v1, double* v2,
                                            double* lq1, double* lq2,
                                            int S, int n_bins,
                                            Xoshiro256V4& rng,
                                            std::vector<int>& col_buf,
                                            std::vector<int>& pair_head,
                                            std::vector<int>& pair_next,
                                            std::vector<int>& pair_k1) {
  const int P = n_bins * (n_bins - 1) / 2;
  std::fill(pair_head.begin(), pair_head.end(), -1);
  std::fill(pair_k1.begin(), pair_k1.end(), 0);
  int used_pairs[128];
  int n_used = 0;

  for (int s = 0; s < S; ++s) {
    uint8_t a = r1[s], b = r2[s];
    if (a == b) continue;
    uint8_t lo = (a < b) ? a : b;
    uint8_t hi = (a < b) ? b : a;
    int pid = static_cast<int>(lo) * n_bins - static_cast<int>(lo) * (static_cast<int>(lo) + 1) / 2 +
              (static_cast<int>(hi) - static_cast<int>(lo) - 1);
    if (pid < 0 || pid >= P) continue;
    if (pair_head[static_cast<size_t>(pid)] == -1) {
      if (n_used < 128) used_pairs[n_used++] = pid;
      else continue;
    }
    pair_next[static_cast<size_t>(s)] = pair_head[static_cast<size_t>(pid)];
    pair_head[static_cast<size_t>(pid)] = s;
    if (a == lo) pair_k1[static_cast<size_t>(pid)] += 1;
  }

  for (int ui = 0; ui < n_used; ++ui) {
    int pid = used_pairs[ui];
    col_buf.clear();
    for (int s = pair_head[static_cast<size_t>(pid)]; s != -1; s = pair_next[static_cast<size_t>(s)]) {
      col_buf.push_back(s);
    }
    int tot = static_cast<int>(col_buf.size());
    int k1  = pair_k1[static_cast<size_t>(pid)];
    if (k1 == 0 || k1 == tot) continue;
    uint8_t u0 = r1[col_buf[0]], v0 = r2[col_buf[0]];
    uint8_t lo = (u0 < v0) ? u0 : v0;
    uint8_t hi = (u0 < v0) ? v0 : u0;
    for (int i = 0; i < k1; ++i) {
      int j = i + static_cast<int>(rng.next_below(static_cast<uint64_t>(tot - i)));
      std::swap(col_buf[static_cast<size_t>(i)], col_buf[static_cast<size_t>(j)]);
      int s = col_buf[static_cast<size_t>(i)];
      if (r1[s] != lo) {
        r1[s] = lo; r2[s] = hi;
        std::swap(v1[s], v2[s]);
        if (lq1 != nullptr) std::swap(lq1[s], lq2[s]);
      }
    }
    for (int i = k1; i < tot; ++i) {
      int s = col_buf[static_cast<size_t>(i)];
      if (r1[s] != hi) {
        r1[s] = hi; r2[s] = lo;
        std::swap(v1[s], v2[s]);
        if (lq1 != nullptr) std::swap(lq1[s], lq2[s]);
      }
    }
  }
}

// Reversible multistratum directed-cycle trade between two rows (r1, r2):
// Finds a simple directed cycle u_0 -> u_1 -> ... -> u_0 where each edge is a column s with r1[s]=u, r2[s]=v,
// and flips (r1[s], r2[s]) and (v1[s], v2[s]) on every column in the cycle with probability 0.5.
// Preserves BOTH row and column stratum multisets; combined with quantize_3row_colswap,
// breaks 2-row and 3-stratum Latin-square traps (universal ergodicity on arbitrary K > 2 tables is not claimed).
static inline void quantize_cycle_trade(uint8_t* r1, uint8_t* r2,
                                        double* v1, double* v2,
                                        double* lq1, double* lq2,
                                        int S, int n_bins,
                                        Xoshiro256V4& rng,
                                        std::vector<int>& diff_cols,
                                        std::vector<std::vector<int>>& adj) {
  if (n_bins <= 2 || n_bins > 256) return;
  diff_cols.clear();
  for (int b = 0; b < n_bins; ++b) adj[static_cast<size_t>(b)].clear();
  for (int s = 0; s < S; ++s) {
    uint8_t a = r1[s], b = r2[s];
    if (a != b && a < n_bins && b < n_bins) {
      diff_cols.push_back(s);
      adj[static_cast<size_t>(a)].push_back(s);
    }
  }
  if (diff_cols.size() < 2) return;

  // Walk random directed edges until revisiting a vertex on the current path (simple cycle up to length n_bins!)
  int pos_in_path[256];
  int path_col[256];
  for (int b = 0; b < n_bins; ++b) pos_in_path[b] = -1;

  int start_col = diff_cols[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(diff_cols.size())))];
  int cur_v = static_cast<int>(r1[start_col]);
  int plen = 0;
  pos_in_path[cur_v] = 0;
  path_col[0] = start_col;
  cur_v = static_cast<int>(r2[start_col]);
  plen = 1;

  while (plen <= n_bins) {
    if (pos_in_path[cur_v] >= 0) {
      int cyc_start = pos_in_path[cur_v];
      int cyc_len = plen - cyc_start;
      if (cyc_len >= 2 && (rng.next_u64() & 1ULL)) {
        for (int k = cyc_start; k < plen; ++k) {
          int s = path_col[k];
          std::swap(r1[s], r2[s]);
          std::swap(v1[s], v2[s]);
          if (lq1 != nullptr) std::swap(lq1[s], lq2[s]);
        }
      }
      return;
    }
    if (plen >= n_bins) return;
    const auto& out_edges = adj[static_cast<size_t>(cur_v)];
    if (out_edges.empty()) return;
    int next_col = out_edges[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(out_edges.size())))];
    pos_in_path[cur_v] = plen;
    path_col[plen] = next_col;
    cur_v = static_cast<int>(r2[next_col]);
    ++plen;
  }
}

// Symmetric 3-row / 2-column multiset-preserving swap move for >2 strata.
// Unlocks multi-row Latin-square cycles that no purely 2-row trade can cross,
// while preserving exact row & column stratum multisets and detailed balance (involution).
static inline void quantize_3row_colswap(uint8_t* bin_all,
                                         double* val_all,
                                         double* logq_all,
                                         size_t no, int S, int n_bins,
                                         Xoshiro256V4& rng) noexcept {
  if (no < 3 || S < 2 || n_bins <= 2) return;
  size_t r[3];
  r[0] = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
  r[1] = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1)));
  if (r[1] >= r[0]) ++r[1];
  r[2] = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 2)));
  size_t lo = std::min(r[0], r[1]), hi = std::max(r[0], r[1]);
  if (r[2] >= lo) ++r[2];
  if (r[2] >= hi) ++r[2];

  int c1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S)));
  int c2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S - 1)));
  if (c2 >= c1) ++c2;

  uint8_t a[3] = {
    bin_all[r[0] * static_cast<size_t>(S) + static_cast<size_t>(c1)],
    bin_all[r[1] * static_cast<size_t>(S) + static_cast<size_t>(c1)],
    bin_all[r[2] * static_cast<size_t>(S) + static_cast<size_t>(c1)]
  };
  uint8_t b[3] = {
    bin_all[r[0] * static_cast<size_t>(S) + static_cast<size_t>(c2)],
    bin_all[r[1] * static_cast<size_t>(S) + static_cast<size_t>(c2)],
    bin_all[r[2] * static_cast<size_t>(S) + static_cast<size_t>(c2)]
  };
  auto sort3 = [](uint8_t x[3]) noexcept {
    if (x[0] > x[1]) std::swap(x[0], x[1]);
    if (x[1] > x[2]) std::swap(x[1], x[2]);
    if (x[0] > x[1]) std::swap(x[0], x[1]);
  };
  sort3(a);
  sort3(b);
  if (a[0] == b[0] && a[1] == b[1] && a[2] == b[2] && (rng.next_u64() & 1ULL)) {
    for (int k = 0; k < 3; ++k) {
      size_t idx1 = r[k] * static_cast<size_t>(S) + static_cast<size_t>(c1);
      size_t idx2 = r[k] * static_cast<size_t>(S) + static_cast<size_t>(c2);
      std::swap(bin_all[idx1], bin_all[idx2]);
      std::swap(val_all[idx1], val_all[idx2]);
      if (logq_all != nullptr) std::swap(logq_all[idx1], logq_all[idx2]);
    }
  }
}

// Numerically stable log1p/expm1 clade occurrence probability helper:
// Preserves tiny probabilities (e.g. 1e-20, 1e-300) and exact 1.0 without 1-(1-p) cancellation!
static inline double clade_prob_from_logq(double lq) noexcept {
  if (std::isinf(lq) && lq < 0.0) return 1.0;
  if (lq >= 0.0) return 0.0;
  double p = -std::expm1(lq);
  if (p < 0.0) p = 0.0;
  if (p > 1.0) p = 1.0;
  return p;
}

static inline void compute_clade_probs_row(const double* row_p,
                                           int n_tips, int n_nodes, size_t n_po,
                                           const int* t2sp, const int* pop, const int* poc,
                                           int clade_rule,
                                           std::vector<double>& node_v,
                                           std::vector<double>& tip_p) noexcept {
  if (clade_rule == 0) {
    for (int t = 0; t < n_tips; ++t) {
      double p = row_p[t2sp[t]];
      tip_p[static_cast<size_t>(t)] = p;
      node_v[static_cast<size_t>(t)] = (p >= 1.0) ? -std::numeric_limits<double>::infinity()
                                                  : ((p <= 0.0) ? 0.0 : std::log1p(-p));
    }
    for (int nd = n_tips; nd < n_nodes; ++nd) node_v[static_cast<size_t>(nd)] = 0.0;
    for (size_t r = 0; r < n_po; ++r) {
      node_v[static_cast<size_t>(pop[r])] += node_v[static_cast<size_t>(poc[r])];
    }
  } else {
    for (int t = 0; t < n_tips; ++t) {
      double p = row_p[t2sp[t]];
      tip_p[static_cast<size_t>(t)] = p;
      node_v[static_cast<size_t>(t)] = p;
    }
    for (int nd = n_tips; nd < n_nodes; ++nd) node_v[static_cast<size_t>(nd)] = 0.0;
    for (size_t r = 0; r < n_po; ++r) {
      double& pv = node_v[static_cast<size_t>(pop[r])];
      double cv  = node_v[static_cast<size_t>(poc[r])];
      if (cv > pv) pv = cv;
    }
  }
}

static inline double get_edge_prob(int child_nd, int n_tips, int clade_rule,
                                   const std::vector<double>& node_v,
                                   const std::vector<double>& tip_p) noexcept {
  if (child_nd < n_tips) return tip_p[static_cast<size_t>(child_nd)];
  if (clade_rule == 0) return clade_prob_from_logq(node_v[static_cast<size_t>(child_nd)]);
  return node_v[static_cast<size_t>(child_nd)];
}

static inline double rel_tol(double a, double b) noexcept {
  return 1e-12 * std::max(std::abs(a), std::abs(b));
}

struct WelfordV4 {
  double n = 0.0, mean = 0.0, m2 = 0.0;
  int ge = 0, le = 0;
  inline void add(double x, double obs) noexcept {
    if (!std::isfinite(x)) return;
    n += 1.0;
    double d = x - mean;
    mean += d / n;
    m2 += d * (x - mean);
    if (std::isfinite(obs)) {
      double tol = rel_tol(obs, x);
      if (x >= obs - tol) ++ge;
      if (x <= obs + tol) ++le;
    }
  }
  inline void merge(const WelfordV4& o) noexcept {
    if (o.n <= 0.0) return;
    if (n <= 0.0) { *this = o; return; }
    double nt = n + o.n;
    double dl = o.mean - mean;
    mean += dl * (o.n / nt);
    m2 += o.m2 + dl * dl * (n * o.n / nt);
    n = nt;
    ge += o.ge;
    le += o.le;
  }
};

static inline double prob_to_logq(double p) noexcept {
  return (p >= 1.0) ? -std::numeric_limits<double>::infinity()
                    : ((p <= 0.0) ? 0.0 : std::log1p(-p));
}

static inline void compute_clade_probs_row_prelog(const double* row_p,
                                                  const double* row_logq,
                                                  int n_tips, int n_nodes, size_t n_po,
                                                  const int* t2sp, const int* pop, const int* poc,
                                                  int clade_rule,
                                                  std::vector<double>& node_v,
                                                  std::vector<double>& tip_p) noexcept {
  if (clade_rule == 0) {
    if (row_logq != nullptr) {
      for (int t = 0; t < n_tips; ++t) {
        int sp = t2sp[t];
        tip_p[static_cast<size_t>(t)]  = row_p[sp];
        node_v[static_cast<size_t>(t)] = row_logq[sp];
      }
    } else {
      for (int t = 0; t < n_tips; ++t) {
        double p = row_p[t2sp[t]];
        tip_p[static_cast<size_t>(t)]  = p;
        node_v[static_cast<size_t>(t)] = prob_to_logq(p);
      }
    }
    for (int nd = n_tips; nd < n_nodes; ++nd) node_v[static_cast<size_t>(nd)] = 0.0;
    for (size_t r = 0; r < n_po; ++r) {
      node_v[static_cast<size_t>(pop[r])] += node_v[static_cast<size_t>(poc[r])];
    }
  } else {
    for (int t = 0; t < n_tips; ++t) {
      double p = row_p[t2sp[t]];
      tip_p[static_cast<size_t>(t)] = p;
      node_v[static_cast<size_t>(t)] = p;
    }
    for (int nd = n_tips; nd < n_nodes; ++nd) node_v[static_cast<size_t>(nd)] = 0.0;
    for (size_t r = 0; r < n_po; ++r) {
      double& pv = node_v[static_cast<size_t>(pop[r])];
      double cv  = node_v[static_cast<size_t>(poc[r])];
      if (cv > pv) pv = cv;
    }
  }
}

struct TailCntV4 {
  int ge = 0, le = 0, n = 0;
  inline void add(double x, double obs) noexcept {
    if (!std::isfinite(obs) || !std::isfinite(x)) return;
    ++n;
    double tol = rel_tol(obs, x);
    if (x >= obs - tol) ++ge;
    if (x <= obs + tol) ++le;
  }
  inline void merge(const TailCntV4& o) noexcept {
    ge += o.ge;
    le += o.le;
    n  += o.n;
  }
};

template <int SimdTag>
static FB_ALWAYS_INLINE void canape_rpd_v4_eval_impl(const uint64_t* mat,
                                           size_t no, int n_sp, size_t W,
                                           size_t ne, size_t n_po, int n_tips, size_t n_blocks,
                                           const double* av, const double* lo, const double* la,
                                           bool la_is_const, const double* la_rep_sum,
                                           const int* t2sp, const int* pop, const int* poc, const int* ech,
                                           std::vector<double>& pe_o, std::vector<double>& pe_a, std::vector<double>& rpe,
                                           std::vector<double>& pd_o, std::vector<double>& pd_a, std::vector<double>& rpd,
                                           std::vector<double>& cl_rng, std::vector<double>& w_o, std::vector<double>& w_a,
                                           std::vector<uint64_t>& sp_mask, std::vector<uint64_t>& node_mask,
                                           std::vector<uint64_t>& block_emasks) {
  cl_rng.assign(ne, 0.0);
  for (size_t b = 0; b < n_blocks; ++b) {
    size_t i0  = b * 64ULL;
    size_t len = std::min<size_t>(64ULL, no - i0);
    uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
    transpose_block_64(mat, i0, len, W, n_sp, sp_mask.data());
    for (int t = 0; t < n_tips; ++t) node_mask[static_cast<size_t>(t)] = sp_mask[static_cast<size_t>(t2sp[t])];
    std::fill(node_mask.begin() + n_tips, node_mask.end(), 0ULL);
    for (size_t r = 0; r < n_po; ++r) node_mask[static_cast<size_t>(pop[r])] |= node_mask[static_cast<size_t>(poc[r])];
    uint64_t* bm = block_emasks.data() + b * ne;
    for (size_t e = 0; e < ne; ++e) {
      uint64_t m = node_mask[static_cast<size_t>(ech[e])] & full_m;
      bm[e] = m;
      while (m) {
        int bit = ctz64(m);
        cl_rng[e] += av[i0 + static_cast<size_t>(bit)];
        m &= (m - 1ULL);
      }
    }
  }
  for (size_t e = 0; e < ne; ++e) {
    if (cl_rng[e] > 0.0) { double inv = 1.0 / cl_rng[e]; w_o[e] = lo[e] * inv; w_a[e] = la[e] * inv; }
    else { w_o[e] = 0.0; w_a[e] = 0.0; }
  }
  double peo64[64], pea64[64], pdo64[64], pda64[64];
  uint32_t cnt64[64];
  for (size_t b = 0; b < n_blocks; ++b) {
    size_t i0 = b * 64ULL;
    size_t len = std::min<size_t>(64ULL, no - i0);
    std::memset(peo64, 0, len * sizeof(double));
    std::memset(pea64, 0, len * sizeof(double));
    std::memset(pdo64, 0, len * sizeof(double));
    const uint64_t* bm = block_emasks.data() + b * ne;
    if (la_is_const) {
      std::memset(cnt64, 0, len * sizeof(uint32_t));
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = bm[e];
        if (!m) continue;
        double wo = w_o[e], wa = w_a[e], elo = lo[e];
        while (m) {
          int bit = ctz64(m);
          peo64[bit] += wo; pea64[bit] += wa;
          pdo64[bit] += elo; cnt64[bit] += 1u;
          m &= (m - 1ULL);
        }
      }
      for (size_t k = 0; k < len; ++k) {
        pe_o[i0 + k] = peo64[k]; pe_a[i0 + k] = pea64[k];
        pd_o[i0 + k] = pdo64[k]; pd_a[i0 + k] = la_rep_sum[cnt64[k]];
      }
    } else {
      std::memset(pda64, 0, len * sizeof(double));
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = bm[e];
        if (!m) continue;
        double wo = w_o[e], wa = w_a[e], elo = lo[e], ela = la[e];
        while (m) {
          int bit = ctz64(m);
          peo64[bit] += wo; pea64[bit] += wa;
          pdo64[bit] += elo; pda64[bit] += ela;
          m &= (m - 1ULL);
        }
      }
      for (size_t k = 0; k < len; ++k) {
        pe_o[i0 + k] = peo64[k]; pe_a[i0 + k] = pea64[k];
        pd_o[i0 + k] = pdo64[k]; pd_a[i0 + k] = pda64[k];
      }
    }
  }
  for (size_t i = 0; i < no; ++i) {
    rpe[i] = (pe_a[i] > 0.0) ? (pe_o[i] / pe_a[i]) : NA_REAL;
    rpd[i] = (pd_a[i] > 0.0) ? (pd_o[i] / pd_a[i]) : NA_REAL;
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void canape_rpd_v4_chain_impl(int c, int my_r,
                                            const uint64_t* orig_bits,
                                            size_t no, int n_sp, size_t W,
                                            size_t ne, size_t n_po, int n_tips, int n_nodes, size_t n_blocks,
                                            const double* av, const double* lo, const double* la,
                                            bool la_is_const, const double* la_rep_sum,
                                            const int* t2sp, const int* pop, const int* poc, const int* ech,
                                            int burnin_trades, int thin_trades, int seed,
                                            const std::vector<double>& obs_pe_o,
                                            const std::vector<double>& obs_pe_a,
                                            const std::vector<double>& obs_rpe,
                                            const std::vector<double>& obs_pd_o,
                                            const std::vector<double>& obs_rpd,
                                            std::vector<int>& peo_ge, std::vector<int>& pea_ge,
                                            std::vector<int>& rpe_ge, std::vector<int>& rpe_le,
                                            std::vector<int>& pdo_ge, std::vector<int>& pdo_le,
                                            std::vector<int>& rpd_ge, std::vector<int>& rpd_le) {
  if (my_r <= 0) return;
  Xoshiro256V4 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(c + 1) * 1000003ULL);
  std::vector<uint64_t> cur(orig_bits, orig_bits + no * W);
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(n_sp));

  auto do_tr = [&](int n_tr) {
    if (no < 2) return;
    for (int t = 0; t < n_tr; ++t) {
      size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
      size_t r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1)));
      if (r2 >= r1) ++r2;
      curveball_trade_pair(cur.data() + r1 * W, cur.data() + r2 * W, W, rng, pool);
    }
  };

  do_tr(burnin_trades);
  std::vector<double> pe_o(no), pe_a(no), rpe(no), pd_o(no), pd_a(no), rpd(no), cr(ne), wo(ne), wa(ne);
  std::vector<uint64_t> sm(static_cast<size_t>(n_sp)), nm(static_cast<size_t>(n_nodes)), bm(n_blocks * ne);

  for (int r = 0; r < my_r; ++r) {
    if (r > 0) do_tr(thin_trades);
    canape_rpd_v4_eval_impl<SimdTag>(cur.data(), no, n_sp, W, ne, n_po, n_tips, n_blocks,
                                     av, lo, la, la_is_const, la_rep_sum, t2sp, pop, poc, ech,
                                     pe_o, pe_a, rpe, pd_o, pd_a, rpd, cr, wo, wa, sm, nm, bm);
    for (size_t i = 0; i < no; ++i) {
      if (pe_o[i] >= obs_pe_o[i] - rel_tol(obs_pe_o[i], pe_o[i])) peo_ge[i] += 1;
      if (pe_a[i] >= obs_pe_a[i] - rel_tol(obs_pe_a[i], pe_a[i])) pea_ge[i] += 1;
      if (std::isfinite(obs_rpe[i]) && std::isfinite(rpe[i])) {
        double tr = rel_tol(obs_rpe[i], rpe[i]);
        if (rpe[i] >= obs_rpe[i] - tr) rpe_ge[i] += 1;
        if (rpe[i] <= obs_rpe[i] + tr) rpe_le[i] += 1;
      }
      double tpd = rel_tol(obs_pd_o[i], pd_o[i]);
      if (pd_o[i] >= obs_pd_o[i] - tpd) pdo_ge[i] += 1;
      if (pd_o[i] <= obs_pd_o[i] + tpd) pdo_le[i] += 1;
      if (std::isfinite(obs_rpd[i]) && std::isfinite(rpd[i])) {
        double trd = rel_tol(obs_rpd[i], rpd[i]);
        if (rpd[i] >= obs_rpd[i] - trd) rpd_ge[i] += 1;
        if (rpd[i] <= obs_rpd[i] + trd) rpd_le[i] += 1;
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void canape_conv_chain_impl(int c, const uint64_t* orig,
                                          size_t no, int n_sp, size_t W,
                                          int K, const int* chk_vec,
                                          double inv_tot, int seed,
                                          double* sim_out_c) {
  Xoshiro256V4 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(c + 1) * 1000003ULL);
  std::vector<uint64_t> cur(orig, orig + no * W);
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(n_sp));
  int done_tr = 0;
  for (int k = 0; k < K; ++k) {
    int target = std::max(done_tr, chk_vec[k]);
    if (no >= 2) {
      for (int t = done_tr; t < target; ++t) {
        size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
        size_t r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1)));
        if (r2 >= r1) ++r2;
        curveball_trade_pair(cur.data() + r1 * W, cur.data() + r2 * W, W, rng, pool);
      }
    }
    done_tr = target;
    uint64_t diff_bits = 0ULL;
    for (size_t idx = 0; idx < no * W; ++idx) {
      diff_bits += static_cast<uint64_t>(popcnt64(orig[idx] ^ cur[idx]));
    }
    sim_out_c[k] = 1.0 - static_cast<double>(diff_bits) * inv_tot;
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_spatial_eval_impl(const uint64_t* mat,
                                         size_t no, int n_sp, size_t W,
                                         size_t ne, size_t n_po, int n_tips, size_t n_blocks,
                                         const double* av, const double* el, double mean_el,
                                         const int* t2sp, const int* pop, const int* poc, const int* ech,
                                         const double* coph,
                                         bool compute_pd, bool compute_pe, bool compute_mpd, bool compute_mntd,
                                         std::vector<double>& pd_v, std::vector<double>& pe_v,
                                         std::vector<double>& pe_alt_v, std::vector<double>& rpe_v,
                                         std::vector<double>& mpd_v, std::vector<double>& mntd_v,
                                         std::vector<double>& cl_r, std::vector<double>& w_pe,
                                         std::vector<double>& w_pea,
                                         std::vector<uint64_t>& sm, std::vector<uint64_t>& nm,
                                         std::vector<uint64_t>& bm, std::vector<int>& sp_idx) {
  if (compute_pd || compute_pe) {
    cl_r.assign(ne, 0.0);
    for (size_t b = 0; b < n_blocks; ++b) {
      size_t i0 = b * 64ULL;
      size_t len = std::min<size_t>(64ULL, no - i0);
      uint64_t fm = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
      transpose_block_64(mat, i0, len, W, n_sp, sm.data());
      for (int t = 0; t < n_tips; ++t) nm[static_cast<size_t>(t)] = sm[static_cast<size_t>(t2sp[t])];
      std::fill(nm.begin() + n_tips, nm.end(), 0ULL);
      for (size_t r = 0; r < n_po; ++r) nm[static_cast<size_t>(pop[r])] |= nm[static_cast<size_t>(poc[r])];
      uint64_t* bme = bm.data() + b * ne;
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = nm[static_cast<size_t>(ech[e])] & fm;
        bme[e] = m;
        if (compute_pe) {
          while (m) { cl_r[e] += av[i0 + static_cast<size_t>(ctz64(m))]; m &= (m - 1ULL); }
        }
      }
    }
    if (compute_pe) {
      for (size_t e = 0; e < ne; ++e) {
        if (cl_r[e] > 0.0) {
          w_pe[e]  = el[e] / cl_r[e];
          w_pea[e] = mean_el / cl_r[e];
        } else {
          w_pe[e]  = 0.0;
          w_pea[e] = 0.0;
        }
      }
    }
    if (compute_pd) std::fill(pd_v.begin(), pd_v.end(), 0.0);
    if (compute_pe) {
      std::fill(pe_v.begin(), pe_v.end(), 0.0);
      std::fill(pe_alt_v.begin(), pe_alt_v.end(), 0.0);
    }
    for (size_t b = 0; b < n_blocks; ++b) {
      size_t i0 = b * 64ULL;
      const uint64_t* bme = bm.data() + b * ne;
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = bme[e];
        double le = el[e], wp = compute_pe ? w_pe[e] : 0.0, wpa = compute_pe ? w_pea[e] : 0.0;
        while (m) {
          size_t idx = i0 + static_cast<size_t>(ctz64(m));
          if (compute_pd) pd_v[idx] += le;
          if (compute_pe) {
            pe_v[idx]     += wp;
            pe_alt_v[idx] += wpa;
          }
          m &= (m - 1ULL);
        }
      }
    }
    if (compute_pe) {
      for (size_t i = 0; i < no; ++i) {
        rpe_v[i] = (pe_alt_v[i] > 0.0) ? (pe_v[i] / pe_alt_v[i]) : NA_REAL;
      }
    }
  }
  if ((compute_mpd || compute_mntd) && coph != nullptr) {
    for (size_t i = 0; i < no; ++i) {
      const uint64_t* row = mat + i * W;
      sp_idx.clear();
      for (size_t w = 0; w < W; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) { sp_idx.push_back(base + ctz64(u)); u &= (u - 1ULL); }
      }
      int k = static_cast<int>(sp_idx.size());
      if (k < 2) {
        if (compute_mpd)  mpd_v[i]  = NA_REAL;
        if (compute_mntd) mntd_v[i] = NA_REAL;
      } else {
        double s_all = 0.0, s_min = 0.0;
        for (int a = 0; a < k; ++a) {
          int sa = sp_idx[static_cast<size_t>(a)];
          const double* col_a = coph + static_cast<size_t>(sa) * static_cast<size_t>(n_sp);
          double md = std::numeric_limits<double>::infinity();
          for (int b = 0; b < k; ++b) {
            if (a == b) continue;
            double d = col_a[sp_idx[static_cast<size_t>(b)]];
            if (a < b) s_all += d;
            if (d < md) md = d;
          }
          s_min += md;
        }
        if (compute_mpd)  mpd_v[i]  = s_all / (0.5 * static_cast<double>(k) * static_cast<double>(k - 1));
        if (compute_mntd) mntd_v[i] = s_min / static_cast<double>(k);
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_spatial_chain_impl(int c, int my_r,
                                          const uint64_t* orig_bits,
                                          size_t no, int n_sp, size_t W,
                                          size_t ne, size_t n_po, int n_tips, int n_nodes, size_t n_blocks,
                                          const double* av, const double* el, double mean_el,
                                          const int* t2sp, const int* pop, const int* poc, const int* ech,
                                          const double* coph,
                                          const std::vector<size_t>& nbr_offsets,
                                          const std::vector<int32_t>& nbr_list,
                                          bool isolated_global_fallback,
                                          bool compute_pd, bool compute_pe, bool compute_mpd, bool compute_mntd,
                                          int burnin_trades, int thin_trades, int seed,
                                          const std::vector<double>& obs_pd,
                                          const std::vector<double>& obs_pe,
                                          const std::vector<double>& obs_pe_alt,
                                          const std::vector<double>& obs_rpe,
                                          const std::vector<double>& obs_mpd,
                                          const std::vector<double>& obs_mntd,
                                          std::vector<WelfordV4>& acc_pd_c,
                                          std::vector<WelfordV4>& acc_pe_c,
                                          std::vector<WelfordV4>& acc_mpd_c,
                                          std::vector<WelfordV4>& acc_mntd_c,
                                          std::vector<TailCntV4>& tc_peo_c,
                                          std::vector<TailCntV4>& tc_pea_c,
                                          std::vector<TailCntV4>& tc_rpe_c) {
  if (my_r <= 0) return;
  Xoshiro256V4 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(c + 1) * 1000003ULL);
  std::vector<uint64_t> cur(orig_bits, orig_bits + no * W);
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(n_sp));

  auto do_spatial_trades = [&](int n_tr) {
    if (no < 2) return;
    for (int t = 0; t < n_tr; ++t) {
      size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
      size_t s0 = nbr_offsets[r1], s1 = nbr_offsets[r1 + 1];
      size_t r2;
      if (s1 > s0) {
        r2 = static_cast<size_t>(nbr_list[s0 + static_cast<size_t>(rng.next_below(static_cast<uint64_t>(s1 - s0)))]);
      } else if (isolated_global_fallback) {
        r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1)));
        if (r2 >= r1) ++r2;
      } else {
        continue;
      }
      curveball_trade_pair(cur.data() + r1 * W, cur.data() + r2 * W, W, rng, pool);
    }
  };

  do_spatial_trades(burnin_trades);
  std::vector<double> pd_v(no), pe_v(no), pe_alt_v(no), rpe_v(no), mpd_v(no), mntd_v(no), cr(ne), wp(ne), wpa(ne);
  std::vector<uint64_t> sm(static_cast<size_t>(n_sp)), nm(static_cast<size_t>(n_nodes)), bm(n_blocks * ne);
  std::vector<int> spi;
  spi.reserve(static_cast<size_t>(n_sp));

  for (int r = 0; r < my_r; ++r) {
    if (r > 0) do_spatial_trades(thin_trades);
    ses_spatial_eval_impl<SimdTag>(cur.data(), no, n_sp, W, ne, n_po, n_tips, n_blocks,
                                   av, el, mean_el, t2sp, pop, poc, ech, coph,
                                   compute_pd, compute_pe, compute_mpd, compute_mntd,
                                   pd_v, pe_v, pe_alt_v, rpe_v, mpd_v, mntd_v, cr, wp, wpa, sm, nm, bm, spi);
    for (size_t i = 0; i < no; ++i) {
      if (compute_pd)   acc_pd_c[i].add(pd_v[i], obs_pd[i]);
      if (compute_pe) {
        acc_pe_c[i].add(pe_v[i], obs_pe[i]);
        tc_peo_c[i].add(pe_v[i], obs_pe[i]);
        tc_pea_c[i].add(pe_alt_v[i], obs_pe_alt[i]);
        tc_rpe_c[i].add(rpe_v[i], obs_rpe[i]);
      }
      if (compute_mpd)  acc_mpd_c[i].add(mpd_v[i], obs_mpd[i]);
      if (compute_mntd) acc_mntd_c[i].add(mntd_v[i], obs_mntd[i]);
    }
  }
}

static void canape_rpd_v4_chain_scalar(int c, int my_r,
                                       const uint64_t* orig_bits,
                                       size_t no, int n_sp, size_t W,
                                       size_t ne, size_t n_po, int n_tips, int n_nodes, size_t n_blocks,
                                       const double* av, const double* lo, const double* la,
                                       bool la_is_const, const double* la_rep_sum,
                                       const int* t2sp, const int* pop, const int* poc, const int* ech,
                                       int burnin_trades, int thin_trades, int seed,
                                       const std::vector<double>& obs_pe_o, const std::vector<double>& obs_pe_a,
                                       const std::vector<double>& obs_rpe, const std::vector<double>& obs_pd_o,
                                       const std::vector<double>& obs_rpd,
                                       std::vector<int>& peo_ge, std::vector<int>& pea_ge,
                                       std::vector<int>& rpe_ge, std::vector<int>& rpe_le,
                                       std::vector<int>& pdo_ge, std::vector<int>& pdo_le,
                                       std::vector<int>& rpd_ge, std::vector<int>& rpd_le) {
  canape_rpd_v4_chain_impl<0>(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                              av, lo, la, la_is_const, la_rep_sum, t2sp, pop, poc, ech,
                              burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe, obs_pd_o, obs_rpd,
                              peo_ge, pea_ge, rpe_ge, rpe_le, pdo_ge, pdo_le, rpd_ge, rpd_le);
}

static void canape_conv_chain_scalar(int c, const uint64_t* orig,
                                     size_t no, int n_sp, size_t W,
                                     int K, const int* chk_vec,
                                     double inv_tot, int seed, double* sim_out_c) {
  canape_conv_chain_impl<0>(c, orig, no, n_sp, W, K, chk_vec, inv_tot, seed, sim_out_c);
}

static void ses_spatial_chain_scalar(int c, int my_r,
                                     const uint64_t* orig_bits,
                                     size_t no, int n_sp, size_t W,
                                     size_t ne, size_t n_po, int n_tips, int n_nodes, size_t n_blocks,
                                     const double* av, const double* el, double mean_el,
                                     const int* t2sp, const int* pop, const int* poc, const int* ech,
                                     const double* coph,
                                     const std::vector<size_t>& nbr_offsets,
                                     const std::vector<int32_t>& nbr_list,
                                     bool isolated_global_fallback,
                                     bool compute_pd, bool compute_pe, bool compute_mpd, bool compute_mntd,
                                     int burnin_trades, int thin_trades, int seed,
                                     const std::vector<double>& obs_pd, const std::vector<double>& obs_pe,
                                     const std::vector<double>& obs_pe_alt, const std::vector<double>& obs_rpe,
                                     const std::vector<double>& obs_mpd, const std::vector<double>& obs_mntd,
                                     std::vector<WelfordV4>& acc_pd_c, std::vector<WelfordV4>& acc_pe_c,
                                     std::vector<WelfordV4>& acc_mpd_c, std::vector<WelfordV4>& acc_mntd_c,
                                     std::vector<TailCntV4>& tc_peo_c, std::vector<TailCntV4>& tc_pea_c,
                                     std::vector<TailCntV4>& tc_rpe_c) {
  ses_spatial_chain_impl<0>(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                            av, el, mean_el, t2sp, pop, poc, ech, coph, nbr_offsets, nbr_list,
                            isolated_global_fallback, compute_pd, compute_pe, compute_mpd, compute_mntd,
                            burnin_trades, thin_trades, seed, obs_pd, obs_pe, obs_pe_alt, obs_rpe, obs_mpd, obs_mntd,
                            acc_pd_c, acc_pe_c, acc_mpd_c, acc_mntd_c, tc_peo_c, tc_pea_c, tc_rpe_c);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT
static void canape_rpd_v4_chain_avx2(int c, int my_r,
                                     const uint64_t* orig_bits,
                                     size_t no, int n_sp, size_t W,
                                     size_t ne, size_t n_po, int n_tips, int n_nodes, size_t n_blocks,
                                     const double* av, const double* lo, const double* la,
                                     bool la_is_const, const double* la_rep_sum,
                                     const int* t2sp, const int* pop, const int* poc, const int* ech,
                                     int burnin_trades, int thin_trades, int seed,
                                     const std::vector<double>& obs_pe_o, const std::vector<double>& obs_pe_a,
                                     const std::vector<double>& obs_rpe, const std::vector<double>& obs_pd_o,
                                     const std::vector<double>& obs_rpd,
                                     std::vector<int>& peo_ge, std::vector<int>& pea_ge,
                                     std::vector<int>& rpe_ge, std::vector<int>& rpe_le,
                                     std::vector<int>& pdo_ge, std::vector<int>& pdo_le,
                                     std::vector<int>& rpd_ge, std::vector<int>& rpd_le) {
  canape_rpd_v4_chain_impl<1>(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                              av, lo, la, la_is_const, la_rep_sum, t2sp, pop, poc, ech,
                              burnin_trades, thin_trades, seed, obs_pe_o, obs_pe_a, obs_rpe, obs_pd_o, obs_rpd,
                              peo_ge, pea_ge, rpe_ge, rpe_le, pdo_ge, pdo_le, rpd_ge, rpd_le);
}

FB_TARGET_AVX2_POPCNT
static void canape_conv_chain_avx2(int c, const uint64_t* orig,
                                   size_t no, int n_sp, size_t W,
                                   int K, const int* chk_vec,
                                   double inv_tot, int seed, double* sim_out_c) {
  canape_conv_chain_impl<1>(c, orig, no, n_sp, W, K, chk_vec, inv_tot, seed, sim_out_c);
}

FB_TARGET_AVX2_POPCNT
static void ses_spatial_chain_avx2(int c, int my_r,
                                   const uint64_t* orig_bits,
                                   size_t no, int n_sp, size_t W,
                                   size_t ne, size_t n_po, int n_tips, int n_nodes, size_t n_blocks,
                                   const double* av, const double* el, double mean_el,
                                   const int* t2sp, const int* pop, const int* poc, const int* ech,
                                   const double* coph,
                                   const std::vector<size_t>& nbr_offsets,
                                   const std::vector<int32_t>& nbr_list,
                                   bool isolated_global_fallback,
                                   bool compute_pd, bool compute_pe, bool compute_mpd, bool compute_mntd,
                                   int burnin_trades, int thin_trades, int seed,
                                   const std::vector<double>& obs_pd, const std::vector<double>& obs_pe,
                                   const std::vector<double>& obs_pe_alt, const std::vector<double>& obs_rpe,
                                   const std::vector<double>& obs_mpd, const std::vector<double>& obs_mntd,
                                   std::vector<WelfordV4>& acc_pd_c, std::vector<WelfordV4>& acc_pe_c,
                                   std::vector<WelfordV4>& acc_mpd_c, std::vector<WelfordV4>& acc_mntd_c,
                                   std::vector<TailCntV4>& tc_peo_c, std::vector<TailCntV4>& tc_pea_c,
                                   std::vector<TailCntV4>& tc_rpe_c) {
  ses_spatial_chain_impl<1>(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                            av, el, mean_el, t2sp, pop, poc, ech, coph, nbr_offsets, nbr_list,
                            isolated_global_fallback, compute_pd, compute_pe, compute_mpd, compute_mntd,
                            burnin_trades, thin_trades, seed, obs_pd, obs_pe, obs_pe_alt, obs_rpe, obs_mpd, obs_mntd,
                            acc_pd_c, acc_pe_c, acc_mpd_c, acc_mntd_c, tc_peo_c, tc_pea_c, tc_rpe_c);
}
#endif

} // namespace fb4

// ============================================================================
// 1. Probabilistic Alpha Diversity (SR_prob, WE_prob, PD_prob, PE_prob, CD_prob, CE_prob, RPD_prob, RPE_prob)
//    Numerically stable log1p/expm1 union + fixed logical chunks -> bit-identical 1T == 8T!
//    ratio_scale_code: 0 = phylospatial (PD/CD, PE/CE), 1 = canaper (PD/PD_alt, PE/PE_alt)
// ============================================================================
// [[Rcpp::export(rng = false)]]
List alpha_prob_cpp(NumericMatrix prob_mat,
                    NumericVector area_v,
                    LogicalVector row_valid_mask,
                    bool has_tree,
                    IntegerVector tip_to_sp0,
                    IntegerVector po_parent0,
                    IntegerVector po_child0,
                    IntegerVector edge_child0,
                    int n_nodes,
                    NumericVector edge_len,
                    int clade_rule = 0,
                    bool proportional_pd = false,
                    int ratio_scale_code = 0,
                    bool empty_as_na = false,
                    int n_threads = 1) {
  const size_t N = static_cast<size_t>(prob_mat.nrow());
  const int S    = prob_mat.ncol();
  if (static_cast<size_t>(area_v.size()) != N) stop("`area_v` length must match nrow(prob_mat).");
  if (static_cast<size_t>(row_valid_mask.size()) != N) stop("`row_valid_mask` length must match nrow(prob_mat).");

  const double* Pcol = REAL(prob_mat);
  const double* av   = REAL(area_v);
  const int* rvm     = LOGICAL(row_valid_mask);
#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  // Copy into row-major buffer with strict validation for valid rows
  std::vector<double> Pr(N * static_cast<size_t>(S), 0.0);
  std::vector<uint8_t> row_ok(N, 0);
  std::vector<uint8_t> row_pos(N, 0);
  for (size_t i = 0; i < N; ++i) row_ok[i] = (rvm[i] == TRUE) ? 1u : 0u;

  std::vector<double> sp_range(static_cast<size_t>(S), 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
  for (int s = 0; s < S; ++s) {
    const double* col = Pcol + static_cast<size_t>(s) * N;
    double rs = 0.0;
    for (size_t i = 0; i < N; ++i) {
      if (!row_ok[i]) continue;
      double v = col[i];
      if (!std::isfinite(v) || v < 0.0) v = 0.0;
      else if (v > 1.0) v = 1.0;
      Pr[i * static_cast<size_t>(S) + static_cast<size_t>(s)] = v;
      rs += v * av[i];
    }
    sp_range[static_cast<size_t>(s)] = rs;
  }

  NumericVector sr_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector we_out(static_cast<R_xlen_t>(N), NA_REAL);
  double* p_sr = REAL(sr_out);
  double* p_we = REAL(we_out);

  std::vector<double> inv_sp_r(static_cast<size_t>(S), 0.0);
  for (int s = 0; s < S; ++s) {
    if (sp_range[static_cast<size_t>(s)] > 0.0) inv_sp_r[static_cast<size_t>(s)] = 1.0 / sp_range[static_cast<size_t>(s)];
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
    size_t i = static_cast<size_t>(ii);
    if (!row_ok[i]) continue;
    const double* row = Pr.data() + i * static_cast<size_t>(S);
    double sr = 0.0, we = 0.0;
    for (int s = 0; s < S; ++s) {
      double p = row[s];
      sr += p;
      we += p * inv_sp_r[static_cast<size_t>(s)];
    }
    if (sr > 0.0) row_pos[i] = 1u;
    if (empty_as_na && sr <= 0.0) {
      p_sr[i] = NA_REAL;
      p_we[i] = NA_REAL;
    } else {
      p_sr[i] = sr;
      p_we[i] = we;
    }
  }

  if (!has_tree) {
    return List::create(_["SR_prob"] = sr_out, _["WE_prob"] = we_out);
  }

  const size_t ne   = static_cast<size_t>(edge_len.size());
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips  = tip_to_sp0.size();
  if (static_cast<size_t>(edge_child0.size()) != ne || static_cast<size_t>(po_child0.size()) != n_po) {
    stop("Tree edge/postorder array length mismatch in `alpha_prob_cpp`.");
  }
  const int* t2sp   = INTEGER(tip_to_sp0);
  const int* pop    = INTEGER(po_parent0);
  const int* poc    = INTEGER(po_child0);
  const int* ech    = INTEGER(edge_child0);
  const double* el  = REAL(edge_len);

  double sum_L = 0.0;
  for (size_t e = 0; e < ne; ++e) sum_L += el[e];
  const double mean_L = (ne > 0) ? (sum_L / static_cast<double>(ne)) : 1.0;
  const double pd_scale = (proportional_pd && sum_L > 0.0) ? (1.0 / sum_L) : 1.0;

  // Pass 1: Fixed logical chunks (CHUNK = 1024) merged in deterministic chunk order -> bit-identical 1T == 8T!
  static constexpr size_t CHUNK = 1024ULL;
  const size_t n_chunks = (N + CHUNK - 1ULL) / CHUNK;
  std::vector<std::vector<double>> chunk_rng(n_chunks, std::vector<double>(ne, 0.0));

  fb::OmpExceptionGuard omp_err_p1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && n_chunks > 1)
#endif
  {
    bool local_ok = true;
    std::vector<double> node_v;
    std::vector<double> tip_p;
    try {
      node_v.resize(static_cast<size_t>(n_nodes));
      tip_p.resize(static_cast<size_t>(n_tips));
    } catch (...) {
      local_ok = false;
      omp_err_p1.capture();
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t bi = 0; bi < static_cast<int64_t>(n_chunks); ++bi) {
      if (!local_ok || omp_err_p1.has_error()) continue;
      size_t b = static_cast<size_t>(bi);
      size_t i0 = b * CHUNK;
      size_t i1 = std::min(N, i0 + CHUNK);
      double* my_r = chunk_rng[b].data();
      for (size_t i = i0; i < i1; ++i) {
        if (!row_ok[i] || !row_pos[i]) continue;
        const double* row = Pr.data() + i * static_cast<size_t>(S);
        const double ai = av[i];
        fb4::compute_clade_probs_row(row, n_tips, n_nodes, n_po, t2sp, pop, poc, clade_rule, node_v, tip_p);
        for (size_t e = 0; e < ne; ++e) {
          double cie = fb4::get_edge_prob(ech[e], n_tips, clade_rule, node_v, tip_p);
          my_r[e] += cie * ai;
        }
      }
    }
  }
  omp_err_p1.rethrow_if_error();

  std::vector<double> cl_rng(ne, 0.0);
  for (size_t b = 0; b < n_chunks; ++b) {
    const double* cr = chunk_rng[b].data();
    for (size_t e = 0; e < ne; ++e) cl_rng[e] += cr[e];
  }

  std::vector<double> w_pe(ne, 0.0), w_pe_alt(ne, 0.0), w_ce(ne, 0.0);
  for (size_t e = 0; e < ne; ++e) {
    if (cl_rng[e] > 0.0) {
      double inv_r = 1.0 / cl_rng[e];
      w_pe[e]     = (el[e] * pd_scale) * inv_r;
      w_pe_alt[e] = (mean_L * pd_scale) * inv_r;
      w_ce[e]     = inv_r;
    }
  }

  NumericVector pd_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector pe_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector cd_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector ce_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector rpd_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector rpe_out(static_cast<R_xlen_t>(N), NA_REAL);
  double* p_pd  = REAL(pd_out);
  double* p_pe  = REAL(pe_out);
  double* p_cd  = REAL(cd_out);
  double* p_ce  = REAL(ce_out);
  double* p_rpd = REAL(rpd_out);
  double* p_rpe = REAL(rpe_out);

  // Pass 2: Per-cell PD, PE, CD, CE, RPD, RPE
  fb::OmpExceptionGuard omp_err_p2;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && N >= 1024)
#endif
  {
    bool local_ok = true;
    std::vector<double> node_v;
    std::vector<double> tip_p;
    try {
      node_v.resize(static_cast<size_t>(n_nodes));
      tip_p.resize(static_cast<size_t>(n_tips));
    } catch (...) {
      local_ok = false;
      omp_err_p2.capture();
    }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
      if (!local_ok || omp_err_p2.has_error()) continue;
      size_t i = static_cast<size_t>(ii);
      if (!row_ok[i]) continue;
      if (!row_pos[i]) {
        if (!empty_as_na) {
          p_pd[i] = 0.0; p_pe[i] = 0.0; p_cd[i] = 0.0; p_ce[i] = 0.0;
        }
        continue;
      }
      const double* row = Pr.data() + i * static_cast<size_t>(S);
      fb4::compute_clade_probs_row(row, n_tips, n_nodes, n_po, t2sp, pop, poc, clade_rule, node_v, tip_p);
      double pd = 0.0, pd_alt = 0.0, pe = 0.0, pe_alt = 0.0, cd = 0.0, ce = 0.0;
      for (size_t e = 0; e < ne; ++e) {
        double cie = fb4::get_edge_prob(ech[e], n_tips, clade_rule, node_v, tip_p);
        if (cie > 0.0) {
          pd     += cie * el[e] * pd_scale;
          pd_alt += cie * mean_L * pd_scale;
          pe     += cie * w_pe[e];
          pe_alt += cie * w_pe_alt[e];
          cd     += cie;
          ce     += cie * w_ce[e];
        }
      }
      p_pd[i] = pd;
      p_pe[i] = pe;
      p_cd[i] = cd;
      p_ce[i] = ce;
      if (ratio_scale_code == 0) {
        // phylospatial exact convention: RPD = PD / CD, RPE = PE / CE
        p_rpd[i] = (cd > 0.0) ? (pd / cd) : NA_REAL;
        p_rpe[i] = (ce > 0.0) ? (pe / ce) : NA_REAL;
      } else {
        // Mishler / canaper equal-mean-length comparison-tree convention
        p_rpd[i] = (pd_alt > 0.0) ? (pd / pd_alt) : NA_REAL;
        p_rpe[i] = (pe_alt > 0.0) ? (pe / pe_alt) : NA_REAL;
      }
    }
  }
  omp_err_p2.rethrow_if_error();

  return List::create(
    _["SR_prob"]  = sr_out,
    _["WE_prob"]  = we_out,
    _["PD_prob"]  = pd_out,
    _["PE_prob"]  = pe_out,
    _["CD_prob"]  = cd_out,
    _["CE_prob"]  = ce_out,
    _["RPD_prob"] = rpd_out,
    _["RPE_prob"] = rpe_out
  );
}

// 1b. Two-pass chunked streaming helpers for biodiv_alpha_prob()
// [[Rcpp::export(rng = false)]]
List alpha_prob_pass1_chunk_cpp(NumericMatrix prob_mat,
                                NumericVector area_v,
                                LogicalVector row_valid_mask,
                                bool has_tree,
                                IntegerVector tip_to_sp0,
                                IntegerVector po_parent0,
                                IntegerVector po_child0,
                                IntegerVector edge_child0,
                                int n_nodes,
                                int n_edges,
                                int clade_rule = 0,
                                int n_threads = 1) {
  const size_t N = static_cast<size_t>(prob_mat.nrow());
  const int S    = prob_mat.ncol();
  if (static_cast<size_t>(area_v.size()) != N) stop("`area_v` length must match nrow(prob_mat).");
  if (static_cast<size_t>(row_valid_mask.size()) != N) stop("`row_valid_mask` length must match nrow(prob_mat).");

  const double* Pcol = REAL(prob_mat);
  const double* av   = REAL(area_v);
  const int* rvm     = LOGICAL(row_valid_mask);
#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  std::vector<double> Pr(N * static_cast<size_t>(S), 0.0);
  std::vector<uint8_t> row_ok(N, 0);
  std::vector<uint8_t> row_pos(N, 0);
  for (size_t i = 0; i < N; ++i) row_ok[i] = (rvm[i] == TRUE) ? 1u : 0u;

  NumericVector sp_range(S, 0.0);
  double* p_srng = REAL(sp_range);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
  for (int s = 0; s < S; ++s) {
    const double* col = Pcol + static_cast<size_t>(s) * N;
    double rs = 0.0;
    for (size_t i = 0; i < N; ++i) {
      if (!row_ok[i]) continue;
      double v = col[i];
      if (!std::isfinite(v) || v < 0.0) v = 0.0;
      else if (v > 1.0) v = 1.0;
      Pr[i * static_cast<size_t>(S) + static_cast<size_t>(s)] = v;
      rs += v * av[i];
    }
    p_srng[s] = rs;
  }

  if (!has_tree) {
    return List::create(_["sp_range"] = sp_range, _["cl_range"] = NumericVector(0));
  }

  for (size_t i = 0; i < N; ++i) {
    if (!row_ok[i]) continue;
    const double* row = Pr.data() + i * static_cast<size_t>(S);
    double sr = 0.0;
    for (int s = 0; s < S; ++s) sr += row[s];
    if (sr > 0.0) row_pos[i] = 1u;
  }

  const size_t ne   = static_cast<size_t>(n_edges);
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips  = tip_to_sp0.size();
  if (static_cast<size_t>(edge_child0.size()) != ne || static_cast<size_t>(po_child0.size()) != n_po) {
    stop("Tree edge/postorder array length mismatch in `alpha_prob_pass1_chunk_cpp`.");
  }
  const int* t2sp = INTEGER(tip_to_sp0);
  const int* pop  = INTEGER(po_parent0);
  const int* poc  = INTEGER(po_child0);
  const int* ech  = INTEGER(edge_child0);

  static constexpr size_t CHUNK = 1024ULL;
  const size_t n_chunks = (N + CHUNK - 1ULL) / CHUNK;
  std::vector<std::vector<double>> chunk_rng(n_chunks, std::vector<double>(ne, 0.0));

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && n_chunks > 1)
#endif
  {
    bool local_ok = true;
    std::vector<double> node_v;
    std::vector<double> tip_p;
    try {
      node_v.resize(static_cast<size_t>(n_nodes));
      tip_p.resize(static_cast<size_t>(n_tips));
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t bi = 0; bi < static_cast<int64_t>(n_chunks); ++bi) {
      if (!local_ok || omp_err.has_error()) continue;
      size_t b = static_cast<size_t>(bi);
      size_t i0 = b * CHUNK;
      size_t i1 = std::min(N, i0 + CHUNK);
      double* my_r = chunk_rng[b].data();
      for (size_t i = i0; i < i1; ++i) {
        if (!row_ok[i] || !row_pos[i]) continue;
        const double* row = Pr.data() + i * static_cast<size_t>(S);
        const double ai = av[i];
        fb4::compute_clade_probs_row(row, n_tips, n_nodes, n_po, t2sp, pop, poc, clade_rule, node_v, tip_p);
        for (size_t e = 0; e < ne; ++e) {
          double cie = fb4::get_edge_prob(ech[e], n_tips, clade_rule, node_v, tip_p);
          my_r[e] += cie * ai;
        }
      }
    }
  }
  omp_err.rethrow_if_error();

  NumericVector cl_range(static_cast<R_xlen_t>(ne), 0.0);
  double* p_crng = REAL(cl_range);
  for (size_t b = 0; b < n_chunks; ++b) {
    const double* cr = chunk_rng[b].data();
    for (size_t e = 0; e < ne; ++e) p_crng[e] += cr[e];
  }
  return List::create(_["sp_range"] = sp_range, _["cl_range"] = cl_range);
}

// [[Rcpp::export(rng = false)]]
List alpha_prob_pass2_chunk_cpp(NumericMatrix prob_mat,
                                LogicalVector row_valid_mask,
                                NumericVector sp_range_global,
                                NumericVector cl_range_global,
                                bool has_tree,
                                IntegerVector tip_to_sp0,
                                IntegerVector po_parent0,
                                IntegerVector po_child0,
                                IntegerVector edge_child0,
                                int n_nodes,
                                NumericVector edge_len,
                                int clade_rule = 0,
                                bool proportional_pd = false,
                                int ratio_scale_code = 0,
                                bool empty_as_na = false,
                                int n_threads = 1) {
  const size_t N = static_cast<size_t>(prob_mat.nrow());
  const int S    = prob_mat.ncol();
  if (static_cast<size_t>(row_valid_mask.size()) != N) stop("`row_valid_mask` length must match nrow(prob_mat).");
  if (sp_range_global.size() != S) stop("`sp_range_global` length must match ncol(prob_mat).");

  const double* Pcol = REAL(prob_mat);
  const int* rvm     = LOGICAL(row_valid_mask);
  const double* sp_g = REAL(sp_range_global);
#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  std::vector<double> Pr(N * static_cast<size_t>(S), 0.0);
  std::vector<uint8_t> row_ok(N, 0);
  std::vector<uint8_t> row_pos(N, 0);
  for (size_t i = 0; i < N; ++i) row_ok[i] = (rvm[i] == TRUE) ? 1u : 0u;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
  for (int s = 0; s < S; ++s) {
    const double* col = Pcol + static_cast<size_t>(s) * N;
    for (size_t i = 0; i < N; ++i) {
      if (!row_ok[i]) continue;
      double v = col[i];
      if (!std::isfinite(v) || v < 0.0) v = 0.0;
      else if (v > 1.0) v = 1.0;
      Pr[i * static_cast<size_t>(S) + static_cast<size_t>(s)] = v;
    }
  }

  std::vector<double> inv_sp_r(static_cast<size_t>(S), 0.0);
  for (int s = 0; s < S; ++s) {
    if (sp_g[s] > 0.0) inv_sp_r[static_cast<size_t>(s)] = 1.0 / sp_g[s];
  }

  NumericVector sr_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector we_out(static_cast<R_xlen_t>(N), NA_REAL);
  double* p_sr = REAL(sr_out);
  double* p_we = REAL(we_out);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && N >= 2048)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
    size_t i = static_cast<size_t>(ii);
    if (!row_ok[i]) continue;
    const double* row = Pr.data() + i * static_cast<size_t>(S);
    double sr = 0.0, we = 0.0;
    for (int s = 0; s < S; ++s) {
      double p = row[s];
      sr += p;
      we += p * inv_sp_r[static_cast<size_t>(s)];
    }
    if (sr > 0.0) row_pos[i] = 1u;
    if (empty_as_na && sr <= 0.0) {
      p_sr[i] = NA_REAL;
      p_we[i] = NA_REAL;
    } else {
      p_sr[i] = sr;
      p_we[i] = we;
    }
  }

  if (!has_tree) {
    return List::create(_["SR_prob"] = sr_out, _["WE_prob"] = we_out);
  }

  const size_t ne   = static_cast<size_t>(edge_len.size());
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips  = tip_to_sp0.size();
  if (static_cast<size_t>(cl_range_global.size()) != ne ||
      static_cast<size_t>(edge_child0.size()) != ne ||
      static_cast<size_t>(po_child0.size()) != n_po) {
    stop("Tree edge/clade range length mismatch in `alpha_prob_pass2_chunk_cpp`.");
  }
  const int* t2sp    = INTEGER(tip_to_sp0);
  const int* pop     = INTEGER(po_parent0);
  const int* poc     = INTEGER(po_child0);
  const int* ech     = INTEGER(edge_child0);
  const double* el   = REAL(edge_len);
  const double* cl_g = REAL(cl_range_global);

  double sum_L = 0.0;
  for (size_t e = 0; e < ne; ++e) sum_L += el[e];
  const double mean_L = (ne > 0) ? (sum_L / static_cast<double>(ne)) : 1.0;
  const double pd_scale = (proportional_pd && sum_L > 0.0) ? (1.0 / sum_L) : 1.0;

  std::vector<double> w_pe(ne, 0.0), w_pe_alt(ne, 0.0), w_ce(ne, 0.0);
  for (size_t e = 0; e < ne; ++e) {
    if (cl_g[e] > 0.0) {
      double inv_r = 1.0 / cl_g[e];
      w_pe[e]     = (el[e] * pd_scale) * inv_r;
      w_pe_alt[e] = (mean_L * pd_scale) * inv_r;
      w_ce[e]     = inv_r;
    }
  }

  NumericVector pd_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector pe_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector cd_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector ce_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector rpd_out(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector rpe_out(static_cast<R_xlen_t>(N), NA_REAL);
  double* p_pd  = REAL(pd_out);
  double* p_pe  = REAL(pe_out);
  double* p_cd  = REAL(cd_out);
  double* p_ce  = REAL(ce_out);
  double* p_rpd = REAL(rpd_out);
  double* p_rpe = REAL(rpe_out);

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && N >= 1024)
#endif
  {
    bool local_ok = true;
    std::vector<double> node_v;
    std::vector<double> tip_p;
    try {
      node_v.resize(static_cast<size_t>(n_nodes));
      tip_p.resize(static_cast<size_t>(n_tips));
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
      if (!local_ok || omp_err.has_error()) continue;
      size_t i = static_cast<size_t>(ii);
      if (!row_ok[i]) continue;
      if (!row_pos[i]) {
        if (!empty_as_na) {
          p_pd[i] = 0.0; p_pe[i] = 0.0; p_cd[i] = 0.0; p_ce[i] = 0.0;
        }
        continue;
      }
      const double* row = Pr.data() + i * static_cast<size_t>(S);
      fb4::compute_clade_probs_row(row, n_tips, n_nodes, n_po, t2sp, pop, poc, clade_rule, node_v, tip_p);
      double pd = 0.0, pd_alt = 0.0, pe = 0.0, pe_alt = 0.0, cd = 0.0, ce = 0.0;
      for (size_t e = 0; e < ne; ++e) {
        double cie = fb4::get_edge_prob(ech[e], n_tips, clade_rule, node_v, tip_p);
        if (cie > 0.0) {
          pd     += cie * el[e] * pd_scale;
          pd_alt += cie * mean_L * pd_scale;
          pe     += cie * w_pe[e];
          pe_alt += cie * w_pe_alt[e];
          cd     += cie;
          ce     += cie * w_ce[e];
        }
      }
      p_pd[i] = pd;
      p_pe[i] = pe;
      p_cd[i] = cd;
      p_ce[i] = ce;
      if (ratio_scale_code == 0) {
        p_rpd[i] = (cd > 0.0) ? (pd / cd) : NA_REAL;
        p_rpe[i] = (ce > 0.0) ? (pe / ce) : NA_REAL;
      } else {
        p_rpd[i] = (pd_alt > 0.0) ? (pd / pd_alt) : NA_REAL;
        p_rpe[i] = (pe_alt > 0.0) ? (pe / pe_alt) : NA_REAL;
      }
    }
  }
  omp_err.rethrow_if_error();

  return List::create(
    _["SR_prob"]  = sr_out,
    _["WE_prob"]  = we_out,
    _["PD_prob"]  = pd_out,
    _["PE_prob"]  = pe_out,
    _["CD_prob"]  = cd_out,
    _["CE_prob"]  = ce_out,
    _["RPD_prob"] = rpd_out,
    _["RPE_prob"] = rpe_out
  );
}

// ============================================================================
// 2. Probabilistic Quantize-Curveball CANAPE (biodiv_canape_prob)
//    - Carries exact continuous values through Curveball + reversible cycle trades
//      (dequant_mode=0: fixed="cell"; dequant_mode=1: fixed="stratum" pool draw)
//    - Observed and null share identical continuous scale (zero fabricated significance!)
//    - Preserves exact row/column stratum multisets via reversible 2-row cycle & 3-row/2-col swaps
//    - Scale-invariant relative tie tolerances & log1p/expm1 clade unions
// ============================================================================
// [[Rcpp::export(rng = false)]]
List canape_prob_quantize_cpp(NumericMatrix prob_occ,
                              NumericVector area_occ,
                              IntegerVector tip_to_sp0,
                              IntegerVector po_parent0,
                              IntegerVector po_child0,
                              IntegerVector edge_child0,
                              int n_nodes,
                              NumericVector edge_len_obs,
                              NumericVector edge_len_alt,
                              int clade_rule = 0,
                              int n_strata = 5,
                              int dequant_mode = 0,
                              int n_rand = 199,
                              int burnin_trades = 1000,
                              int thin_trades = 100,
                              int n_chains = 8,
                              int seed = 123,
                              int n_threads = 1) {
  const size_t no   = static_cast<size_t>(prob_occ.nrow());
  const int S       = prob_occ.ncol();
  const size_t ne   = static_cast<size_t>(edge_len_obs.size());
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips  = tip_to_sp0.size();
  if (static_cast<size_t>(area_occ.size()) != no) stop("`area_occ` length must match nrow(prob_occ).");
  if (static_cast<size_t>(edge_len_alt.size()) != ne || static_cast<size_t>(edge_child0.size()) != ne) {
    stop("Tree edge length mismatch in `canape_prob_quantize_cpp`.");
  }

  const double* Pcol = REAL(prob_occ);
  const double* av   = REAL(area_occ);
  const double* lo   = REAL(edge_len_obs);
  const double* la   = REAL(edge_len_alt);
  const int* t2sp    = INTEGER(tip_to_sp0);
  const int* pop     = INTEGER(po_parent0);
  const int* poc     = INTEGER(po_child0);
  const int* ech     = INTEGER(edge_child0);

  std::vector<double> Pr(no * static_cast<size_t>(S), 0.0);
  std::vector<double> pos_vals;
  pos_vals.reserve(no * static_cast<size_t>(S) / 2);
  for (int s = 0; s < S; ++s) {
    const double* col = Pcol + static_cast<size_t>(s) * no;
    for (size_t i = 0; i < no; ++i) {
      double v = col[i];
      if (!std::isfinite(v) || v <= 0.0) v = 0.0;
      else {
        if (v > 1.0) v = 1.0;
        pos_vals.push_back(v);
      }
      Pr[i * static_cast<size_t>(S) + static_cast<size_t>(s)] = v;
    }
  }

  int B_max = std::max(1, std::min(12, n_strata));
  std::vector<double> breaks;
  int n_bins = 2;
  if (!pos_vals.empty()) {
    std::sort(pos_vals.begin(), pos_vals.end());
    if (pos_vals.front() >= pos_vals.back() - fb4::rel_tol(pos_vals.front(), pos_vals.back()) || B_max == 1) {
      n_bins = 2;
    } else {
      n_bins = B_max + 1;
      breaks.resize(static_cast<size_t>(B_max));
      for (int b = 0; b < B_max; ++b) {
        size_t qidx = static_cast<size_t>(std::min<double>(
          static_cast<double>(pos_vals.size() - 1),
          std::floor(static_cast<double>(b + 1) / static_cast<double>(B_max) * static_cast<double>(pos_vals.size() - 1))
        ));
        breaks[static_cast<size_t>(b)] = pos_vals[qidx];
      }
    }
  }

  std::vector<uint8_t> S_orig(no * static_cast<size_t>(S), 0);
  std::vector<double> Logq_orig;
  if (clade_rule == 0) {
    Logq_orig.resize(no * static_cast<size_t>(S), 0.0);
    for (size_t idx = 0; idx < no * static_cast<size_t>(S); ++idx) {
      Logq_orig[idx] = fb4::prob_to_logq(Pr[idx]);
    }
  }
  std::vector<std::vector<double>> stratum_pools(static_cast<size_t>(n_bins));
  std::vector<std::vector<double>> stratum_logq_pools(clade_rule == 0 ? static_cast<size_t>(n_bins) : 0ULL);
  for (size_t idx = 0; idx < no * static_cast<size_t>(S); ++idx) {
    double v = Pr[idx];
    if (v <= 0.0) {
      S_orig[idx] = 0;
    } else if (n_bins == 2) {
      S_orig[idx] = 1;
      stratum_pools[1].push_back(v);
      if (clade_rule == 0) stratum_logq_pools[1].push_back(Logq_orig[idx]);
    } else {
      int b = 1;
      while (b < B_max && v > breaks[static_cast<size_t>(b - 1)]) ++b;
      S_orig[idx] = static_cast<uint8_t>(b);
      stratum_pools[static_cast<size_t>(b)].push_back(v);
      if (clade_rule == 0) stratum_logq_pools[static_cast<size_t>(b)].push_back(Logq_orig[idx]);
    }
  }

  int nc = std::max(1, std::min(n_chains, n_rand));
  int nt = std::max(1, std::min(n_threads, nc));
#ifndef _OPENMP
  nt = 1;
#endif
  const size_t cp_cache_bytes = (no > 0 && ne > 0 && no <= (std::numeric_limits<size_t>::max() / ne) / sizeof(double))
                                  ? (no * ne * sizeof(double))
                                  : std::numeric_limits<size_t>::max();
  const bool use_cp_cache = (cp_cache_bytes <= (32ULL * 1024ULL * 1024ULL) / static_cast<size_t>(nt));

  auto eval_prob_pe = [&](const double* row_p_mat,
                          const double* row_logq_mat,
                          std::vector<double>& pe_o,
                          std::vector<double>& pe_a,
                          std::vector<double>& rpe,
                          std::vector<double>& cl_rng,
                          std::vector<double>& node_v,
                          std::vector<double>& tip_p,
                          std::vector<double>& w_o,
                          std::vector<double>& w_a,
                          std::vector<double>& cp_cache) {
    cl_rng.assign(ne, 0.0);
    for (size_t i = 0; i < no; ++i) {
      const double ai = av[i];
      fb4::compute_clade_probs_row_prelog(
        row_p_mat + i * static_cast<size_t>(S),
        (row_logq_mat != nullptr) ? (row_logq_mat + i * static_cast<size_t>(S)) : nullptr,
        n_tips, n_nodes, n_po, t2sp, pop, poc, clade_rule, node_v, tip_p);
      if (use_cp_cache) {
        double* dst = cp_cache.data() + i * ne;
        for (size_t e = 0; e < ne; ++e) {
          double cie = fb4::get_edge_prob(ech[e], n_tips, clade_rule, node_v, tip_p);
          dst[e] = cie;
          cl_rng[e] += cie * ai;
        }
      } else {
        for (size_t e = 0; e < ne; ++e) {
          cl_rng[e] += fb4::get_edge_prob(ech[e], n_tips, clade_rule, node_v, tip_p) * ai;
        }
      }
    }
    for (size_t e = 0; e < ne; ++e) {
      if (cl_rng[e] > 0.0) { double inv = 1.0 / cl_rng[e]; w_o[e] = lo[e] * inv; w_a[e] = la[e] * inv; }
      else { w_o[e] = 0.0; w_a[e] = 0.0; }
    }
    if (use_cp_cache) {
      for (size_t i = 0; i < no; ++i) {
        const double* src = cp_cache.data() + i * ne;
        double po_v = 0.0, pa_v = 0.0;
        for (size_t e = 0; e < ne; ++e) {
          double cie = src[e];
          po_v += cie * w_o[e];
          pa_v += cie * w_a[e];
        }
        pe_o[i] = po_v;
        pe_a[i] = pa_v;
        rpe[i]  = (pa_v > 0.0) ? (po_v / pa_v) : NA_REAL;
      }
    } else {
      for (size_t i = 0; i < no; ++i) {
        fb4::compute_clade_probs_row_prelog(
          row_p_mat + i * static_cast<size_t>(S),
          (row_logq_mat != nullptr) ? (row_logq_mat + i * static_cast<size_t>(S)) : nullptr,
          n_tips, n_nodes, n_po, t2sp, pop, poc, clade_rule, node_v, tip_p);
        double po_v = 0.0, pa_v = 0.0;
        for (size_t e = 0; e < ne; ++e) {
          double cie = fb4::get_edge_prob(ech[e], n_tips, clade_rule, node_v, tip_p);
          po_v += cie * w_o[e];
          pa_v += cie * w_a[e];
        }
        pe_o[i] = po_v;
        pe_a[i] = pa_v;
        rpe[i]  = (pa_v > 0.0) ? (po_v / pa_v) : NA_REAL;
      }
    }
  };

  std::vector<double> obs_pe_o(no), obs_pe_a(no), obs_rpe(no);
  {
    std::vector<double> cl_r(ne), nv(static_cast<size_t>(n_nodes)), tp(static_cast<size_t>(n_tips)), wo(ne), wa(ne);
    std::vector<double> cp_c(use_cp_cache ? (no * ne) : 0ULL);
    eval_prob_pe(Pr.data(), (clade_rule == 0) ? Logq_orig.data() : nullptr,
                 obs_pe_o, obs_pe_a, obs_rpe, cl_r, nv, tp, wo, wa, cp_c);
  }

  std::vector<std::vector<int>> c_peo_ge(static_cast<size_t>(nc), std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_pea_ge(static_cast<size_t>(nc), std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_rpe_ge(static_cast<size_t>(nc), std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_rpe_le(static_cast<size_t>(nc), std::vector<int>(no, 0));

  int base_per = n_rand / nc;
  int rem_per  = n_rand % nc;
  const int P_pairs = n_bins * (n_bins - 1) / 2;

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nt) if(nt > 1)
#endif
  for (int c = 0; c < nc; ++c) {
    if (omp_err.has_error()) continue;
    try {
    int my_r = base_per + (c < rem_per ? 1 : 0);
    if (my_r <= 0) continue;
    fb4::Xoshiro256V4 rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(c + 1) * 1000003ULL);
    std::vector<uint8_t> cur_bin = S_orig;
    std::vector<double>  cur_val = Pr;
    std::vector<double>  cur_logq;
    if (clade_rule == 0 && dequant_mode == 0) cur_logq = Logq_orig;
    std::vector<double>  eval_buf;
    std::vector<double>  eval_logq_buf;
    std::vector<std::vector<double>> loc_pools;
    std::vector<std::vector<double>> loc_logq_pools;
    std::vector<size_t> pool_pos;
    if (dequant_mode == 1) {
      eval_buf.resize(no * static_cast<size_t>(S), 0.0);
      loc_pools = stratum_pools;
      if (clade_rule == 0) {
        eval_logq_buf.resize(no * static_cast<size_t>(S), 0.0);
        loc_logq_pools = stratum_logq_pools;
      }
      pool_pos.resize(static_cast<size_t>(n_bins), 0);
    }

    std::vector<int> col_buf, diff_cols, p_head(static_cast<size_t>(P_pairs), -1),
                     p_next(static_cast<size_t>(S), -1), p_k1(static_cast<size_t>(P_pairs), 0);
    std::vector<std::vector<int>> adj(static_cast<size_t>(n_bins));
    col_buf.reserve(static_cast<size_t>(S));
    diff_cols.reserve(static_cast<size_t>(S));

    const bool track_logq = (clade_rule == 0 && dequant_mode == 0);
    auto do_trades = [&](int n_tr) {
      if (no < 2) return;
      for (int t = 0; t < n_tr; ++t) {
        size_t i1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
        size_t i2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1)));
        if (i2 >= i1) ++i2;
        uint8_t* b1 = cur_bin.data() + i1 * static_cast<size_t>(S);
        uint8_t* b2 = cur_bin.data() + i2 * static_cast<size_t>(S);
        double*  v1 = cur_val.data() + i1 * static_cast<size_t>(S);
        double*  v2 = cur_val.data() + i2 * static_cast<size_t>(S);
        double* lq1 = track_logq ? (cur_logq.data() + i1 * static_cast<size_t>(S)) : nullptr;
        double* lq2 = track_logq ? (cur_logq.data() + i2 * static_cast<size_t>(S)) : nullptr;
        fb4::quantize_curveball_trade(b1, b2, v1, v2, lq1, lq2, S, n_bins, rng, col_buf, p_head, p_next, p_k1);
        if (n_bins > 2) {
          fb4::quantize_cycle_trade(b1, b2, v1, v2, lq1, lq2, S, n_bins, rng, diff_cols, adj);
          if (no >= 3 && S >= 2) {
            fb4::quantize_3row_colswap(cur_bin.data(), cur_val.data(),
                                       track_logq ? cur_logq.data() : nullptr,
                                       no, S, n_bins, rng);
          }
        }
      }
    };

    do_trades(burnin_trades);
    std::vector<double> pe_o(no), pe_a(no), rpe(no), cl_r(ne),
                        nv(static_cast<size_t>(n_nodes)), tp(static_cast<size_t>(n_tips)), wo(ne), wa(ne);
    std::vector<double> cp_c(use_cp_cache ? (no * ne) : 0ULL);
    auto& ge_o = c_peo_ge[static_cast<size_t>(c)];
    auto& ge_a = c_pea_ge[static_cast<size_t>(c)];
    auto& ge_r = c_rpe_ge[static_cast<size_t>(c)];
    auto& le_r = c_rpe_le[static_cast<size_t>(c)];

    for (int r = 0; r < my_r; ++r) {
      if (r > 0) do_trades(thin_trades);
      const double* eval_ptr = cur_val.data();
      const double* eval_logq_ptr = track_logq ? cur_logq.data() : nullptr;
      if (dequant_mode == 1) {
        // Stratum-pool continuous dequantization (nullcat fixed = "stratum")
        for (int b = 1; b < n_bins; ++b) {
          auto& vp = loc_pools[static_cast<size_t>(b)];
          double* lp = (clade_rule == 0) ? loc_logq_pools[static_cast<size_t>(b)].data() : nullptr;
          for (size_t k = vp.size(); k > 1; --k) {
            size_t j = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(k)));
            std::swap(vp[k - 1], vp[j]);
            if (lp != nullptr) std::swap(lp[k - 1], lp[j]);
          }
          pool_pos[static_cast<size_t>(b)] = 0;
        }
        if (clade_rule == 0) {
          for (size_t idx = 0; idx < no * static_cast<size_t>(S); ++idx) {
            uint8_t b = cur_bin[idx];
            if (b == 0) {
              eval_buf[idx] = 0.0;
              eval_logq_buf[idx] = 0.0;
            } else {
              size_t pp = pool_pos[static_cast<size_t>(b)]++;
              eval_buf[idx]      = loc_pools[static_cast<size_t>(b)][pp];
              eval_logq_buf[idx] = loc_logq_pools[static_cast<size_t>(b)][pp];
            }
          }
          eval_logq_ptr = eval_logq_buf.data();
        } else {
          for (size_t idx = 0; idx < no * static_cast<size_t>(S); ++idx) {
            uint8_t b = cur_bin[idx];
            if (b == 0) {
              eval_buf[idx] = 0.0;
            } else {
              size_t& pp = pool_pos[static_cast<size_t>(b)];
              eval_buf[idx] = loc_pools[static_cast<size_t>(b)][pp++];
            }
          }
        }
        eval_ptr = eval_buf.data();
      }
      eval_prob_pe(eval_ptr, eval_logq_ptr, pe_o, pe_a, rpe, cl_r, nv, tp, wo, wa, cp_c);
      for (size_t i = 0; i < no; ++i) {
        if (pe_o[i] >= obs_pe_o[i] - fb4::rel_tol(obs_pe_o[i], pe_o[i])) ge_o[i] += 1;
        if (pe_a[i] >= obs_pe_a[i] - fb4::rel_tol(obs_pe_a[i], pe_a[i])) ge_a[i] += 1;
        if (std::isfinite(obs_rpe[i]) && std::isfinite(rpe[i])) {
          double tr = fb4::rel_tol(obs_rpe[i], rpe[i]);
          if (rpe[i] >= obs_rpe[i] - tr) ge_r[i] += 1;
          if (rpe[i] <= obs_rpe[i] + tr) le_r[i] += 1;
        }
      }
    }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  NumericVector p_peo(static_cast<R_xlen_t>(no)), p_pea(static_cast<R_xlen_t>(no));
  NumericVector p_rhi(static_cast<R_xlen_t>(no)), p_rlo(static_cast<R_xlen_t>(no));
  const double inv_den = 1.0 / static_cast<double>(n_rand + 1);
  for (size_t i = 0; i < no; ++i) {
    int go = 0, ga = 0, gr = 0, lr = 0;
    for (int c = 0; c < nc; ++c) {
      go += c_peo_ge[static_cast<size_t>(c)][i];
      ga += c_pea_ge[static_cast<size_t>(c)][i];
      gr += c_rpe_ge[static_cast<size_t>(c)][i];
      lr += c_rpe_le[static_cast<size_t>(c)][i];
    }
    p_peo[static_cast<R_xlen_t>(i)] = static_cast<double>(go + 1) * inv_den;
    p_pea[static_cast<R_xlen_t>(i)] = static_cast<double>(ga + 1) * inv_den;
    p_rhi[static_cast<R_xlen_t>(i)] = std::isfinite(obs_rpe[i]) ? (static_cast<double>(gr + 1) * inv_den) : NA_REAL;
    p_rlo[static_cast<R_xlen_t>(i)] = std::isfinite(obs_rpe[i]) ? (static_cast<double>(lr + 1) * inv_den) : NA_REAL;
  }

  return List::create(
    _["PE_obs"]    = NumericVector(obs_pe_o.begin(), obs_pe_o.end()),
    _["PE_alt"]    = NumericVector(obs_pe_a.begin(), obs_pe_a.end()),
    _["RPE"]       = NumericVector(obs_rpe.begin(),  obs_rpe.end()),
    _["p_pe_o_hi"] = p_peo,
    _["p_pe_a_hi"] = p_pea,
    _["p_rpe_hi"]  = p_rhi,
    _["p_rpe_lo"]  = p_rlo
  );
}

// Diagnostic helper for verifying multistratum quantized Curveball + cycle mixing
// [[Rcpp::export(rng = false)]]
IntegerMatrix quantize_trade_step_cpp(IntegerMatrix bin_mat, int n_bins, int n_trades = 1, int seed = 1) {
  if (n_bins < 2 || n_bins > 16) {
    stop("`n_bins` must be an integer in [2, 16] in `quantize_trade_step_cpp`.");
  }
  const int nr = bin_mat.nrow();
  const int nc = bin_mat.ncol();
  std::vector<uint8_t> cur(static_cast<size_t>(nr) * static_cast<size_t>(nc), 0);
  std::vector<double>  val(static_cast<size_t>(nr) * static_cast<size_t>(nc), 0.0);
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nc; ++j) {
      int b = bin_mat(i, j);
      if (b == NA_INTEGER || b < 0 || b >= n_bins) {
        stop("`bin_mat` entries must be integers in [0, n_bins - 1] in `quantize_trade_step_cpp`.");
      }
      cur[static_cast<size_t>(i) * static_cast<size_t>(nc) + static_cast<size_t>(j)] = static_cast<uint8_t>(b);
      val[static_cast<size_t>(i) * static_cast<size_t>(nc) + static_cast<size_t>(j)] = static_cast<double>(b);
    }
  }
  fb4::Xoshiro256V4 rng(static_cast<uint64_t>(seed));
  const int P = n_bins * (n_bins - 1) / 2;
  std::vector<int> col_buf, diff_cols, p_head(static_cast<size_t>(P), -1),
                   p_next(static_cast<size_t>(nc), -1), p_k1(static_cast<size_t>(P), 0);
  std::vector<std::vector<int>> adj(static_cast<size_t>(n_bins));
  if (nr >= 2) {
    for (int t = 0; t < n_trades; ++t) {
      size_t i1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(nr)));
      size_t i2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(nr - 1)));
      if (i2 >= i1) ++i2;
      fb4::quantize_curveball_trade(cur.data() + i1 * nc, cur.data() + i2 * nc,
                                    val.data() + i1 * nc, val.data() + i2 * nc,
                                    nullptr, nullptr,
                                    nc, n_bins, rng, col_buf, p_head, p_next, p_k1);
      if (n_bins > 2) {
        fb4::quantize_cycle_trade(cur.data() + i1 * nc, cur.data() + i2 * nc,
                                  val.data() + i1 * nc, val.data() + i2 * nc,
                                  nullptr, nullptr,
                                  nc, n_bins, rng, diff_cols, adj);
        if (nr >= 3 && nc >= 2) {
          fb4::quantize_3row_colswap(cur.data(), val.data(), nullptr, static_cast<size_t>(nr), nc, n_bins, rng);
        }
      }
    }
  }
  IntegerMatrix out(nr, nc);
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nc; ++j) {
      out(i, j) = static_cast<int>(cur[static_cast<size_t>(i) * static_cast<size_t>(nc) + static_cast<size_t>(j)]);
    }
  }
  return out;
}

// ============================================================================
// 3. Binary Curveball CANAPE + RPD (canaper::cpr_rand_test parity + v0.3 seed parity)
// ============================================================================
// [[Rcpp::export(rng = false)]]
List canape_rpd_v4_cpp(RawVector occ_bits_raw,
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
  if (n_occ <= 0 || n_sp <= 0) stop("`n_occ` and `n_sp` must be positive.");
  const size_t no   = static_cast<size_t>(n_occ);
  const size_t W    = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  if (static_cast<size_t>(occ_bits_raw.size()) < no * W * 8ULL) {
    stop("`occ_bits_raw` buffer is truncated for `n_occ x n_sp`.");
  }
  if (static_cast<size_t>(area_occ.size()) != no) stop("`area_occ` length must equal `n_occ`.");

  const size_t ne   = static_cast<size_t>(edge_len_obs.size());
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips  = tip_to_sp0.size();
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

  bool la_is_const = (ne > 0 && std::isfinite(la[0]) && la[0] > 0.0);
  for (size_t e = 1; e < ne && la_is_const; ++e) {
    if (la[e] != la[0]) la_is_const = false;
  }
  std::vector<double> la_rep_sum;
  if (la_is_const) {
    la_rep_sum.resize(ne + 1ULL, 0.0);
    for (size_t k = 1; k <= ne; ++k) la_rep_sum[k] = la_rep_sum[k - 1ULL] + la[0];
  }

  std::vector<double> obs_pe_o(no), obs_pe_a(no), obs_rpe(no), obs_pd_o(no), obs_pd_a(no), obs_rpd(no);
  {
    std::vector<double> cr(ne), wo(ne), wa(ne);
    std::vector<uint64_t> sm(static_cast<size_t>(n_sp)), nm(static_cast<size_t>(n_nodes)), bm(n_blocks * ne);
    fb4::canape_rpd_v4_eval_impl<0>(orig_bits, no, n_sp, W, ne, n_po, n_tips, n_blocks,
                                    av, lo, la, la_is_const, la_is_const ? la_rep_sum.data() : nullptr,
                                    t2sp, pop, poc, ech,
                                    obs_pe_o, obs_pe_a, obs_rpe, obs_pd_o, obs_pd_a, obs_rpd, cr, wo, wa, sm, nm, bm);
  }

  int nc = std::max(1, std::min(n_chains, n_rand));
#ifdef _OPENMP
  const int nt = std::max(1, std::min(n_threads, nc));
#else
  (void)n_threads;
#endif

  std::vector<std::vector<int>> c_peo_ge(nc, std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_pea_ge(nc, std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_rpe_ge(nc, std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_rpe_le(nc, std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_pdo_ge(nc, std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_pdo_le(nc, std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_rpd_ge(nc, std::vector<int>(no, 0));
  std::vector<std::vector<int>> c_rpd_le(nc, std::vector<int>(no, 0));

  int base_per = n_rand / nc, rem_per = n_rand % nc;
  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nt) if(nt > 1)
#endif
  for (int c = 0; c < nc; ++c) {
    if (omp_err.has_error()) continue;
    try {
      int my_r = base_per + (c < rem_per ? 1 : 0);
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        fb4::canape_rpd_v4_chain_avx2(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                      av, lo, la, la_is_const, la_is_const ? la_rep_sum.data() : nullptr,
                                      t2sp, pop, poc, ech, burnin_trades, thin_trades, seed,
                                      obs_pe_o, obs_pe_a, obs_rpe, obs_pd_o, obs_rpd,
                                      c_peo_ge[c], c_pea_ge[c], c_rpe_ge[c], c_rpe_le[c],
                                      c_pdo_ge[c], c_pdo_le[c], c_rpd_ge[c], c_rpd_le[c]);
      } else
#endif
      {
        fb4::canape_rpd_v4_chain_scalar(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                        av, lo, la, la_is_const, la_is_const ? la_rep_sum.data() : nullptr,
                                        t2sp, pop, poc, ech, burnin_trades, thin_trades, seed,
                                        obs_pe_o, obs_pe_a, obs_rpe, obs_pd_o, obs_rpd,
                                        c_peo_ge[c], c_pea_ge[c], c_rpe_ge[c], c_rpe_le[c],
                                        c_pdo_ge[c], c_pdo_le[c], c_rpd_ge[c], c_rpd_le[c]);
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  const double inv_den = 1.0 / static_cast<double>(n_rand + 1);
  NumericVector p_peo(no), p_pea(no), p_rpe_hi(no), p_rpe_lo(no), p_pd_hi(no), p_pd_lo(no), p_rpd_hi(no), p_rpd_lo(no);
  for (size_t i = 0; i < no; ++i) {
    int g1=0, g2=0, g3=0, l3=0, g4=0, l4=0, g5=0, l5=0;
    for (int c = 0; c < nc; ++c) {
      g1 += c_peo_ge[c][i]; g2 += c_pea_ge[c][i]; g3 += c_rpe_ge[c][i]; l3 += c_rpe_le[c][i];
      g4 += c_pdo_ge[c][i]; l4 += c_pdo_le[c][i]; g5 += c_rpd_ge[c][i]; l5 += c_rpd_le[c][i];
    }
    p_peo[i]    = (g1 + 1) * inv_den;
    p_pea[i]    = (g2 + 1) * inv_den;
    p_rpe_hi[i] = std::isfinite(obs_rpe[i]) ? ((g3 + 1) * inv_den) : NA_REAL;
    p_rpe_lo[i] = std::isfinite(obs_rpe[i]) ? ((l3 + 1) * inv_den) : NA_REAL;
    p_pd_hi[i]  = (g4 + 1) * inv_den;
    p_pd_lo[i]  = (l4 + 1) * inv_den;
    p_rpd_hi[i] = std::isfinite(obs_rpd[i]) ? ((g5 + 1) * inv_den) : NA_REAL;
    p_rpd_lo[i] = std::isfinite(obs_rpd[i]) ? ((l5 + 1) * inv_den) : NA_REAL;
  }

  return List::create(
    _["PE_obs"]    = NumericVector(obs_pe_o.begin(), obs_pe_o.end()),
    _["PE_alt"]    = NumericVector(obs_pe_a.begin(), obs_pe_a.end()),
    _["RPE"]       = NumericVector(obs_rpe.begin(),  obs_rpe.end()),
    _["PD_obs"]    = NumericVector(obs_pd_o.begin(), obs_pd_o.end()),
    _["PD_alt"]    = NumericVector(obs_pd_a.begin(), obs_pd_a.end()),
    _["RPD"]       = NumericVector(obs_rpd.begin(),  obs_rpd.end()),
    _["p_pe_o_hi"] = p_peo, _["p_pe_a_hi"] = p_pea,
    _["p_rpe_hi"]  = p_rpe_hi, _["p_rpe_lo"] = p_rpe_lo,
    _["p_pd_o_hi"] = p_pd_hi,  _["p_pd_o_lo"] = p_pd_lo,
    _["p_rpd_hi"]  = p_rpd_hi, _["p_rpd_lo"] = p_rpd_lo
  );
}

// ============================================================================
// 4. Curveball Burn-in Convergence Diagnostic (canaper::cpr_iter_sim parity)
// ============================================================================
// [[Rcpp::export(rng = false)]]
NumericMatrix canape_convergence_cpp(RawVector occ_bits_raw,
                                     int n_occ,
                                     int n_sp,
                                     IntegerVector checkpoints,
                                     int n_chains = 4,
                                     int seed = 123,
                                     int n_threads = 1) {
  if (n_occ <= 0 || n_sp <= 0) stop("`n_occ` and `n_sp` must be positive.");
  const size_t no = static_cast<size_t>(n_occ);
  const size_t W  = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  if (static_cast<size_t>(occ_bits_raw.size()) < no * W * 8ULL) stop("Truncated `occ_bits_raw` buffer.");
  const int K     = checkpoints.size();
  const int nc    = std::max(1, n_chains);
  const double inv_tot = 1.0 / static_cast<double>(no * static_cast<size_t>(n_sp));
  const auto orig_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* orig = orig_words.data();

#ifdef _OPENMP
  const int nt = std::max(1, std::min(n_threads, nc));
#else
  (void)n_threads;
#endif

  NumericMatrix sim_mat(K, nc);
  std::vector<double> sim_flat(static_cast<size_t>(K) * static_cast<size_t>(nc), 1.0);
  // Copy Rcpp IntegerVector checkpoints on master thread before OpenMP
  std::vector<int> chk_vec(static_cast<size_t>(K));
  for (int k = 0; k < K; ++k) chk_vec[static_cast<size_t>(k)] = static_cast<int>(checkpoints[k]);

  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nt) if(nt > 1)
#endif
  for (int c = 0; c < nc; ++c) {
    if (omp_err.has_error()) continue;
    try {
      double* sim_out_c = sim_flat.data() + static_cast<size_t>(c) * static_cast<size_t>(K);
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        fb4::canape_conv_chain_avx2(c, orig, no, n_sp, W, K, chk_vec.data(), inv_tot, seed, sim_out_c);
      } else
#endif
      {
        fb4::canape_conv_chain_scalar(c, orig, no, n_sp, W, K, chk_vec.data(), inv_tot, seed, sim_out_c);
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();
  for (int c = 0; c < nc; ++c) {
    for (int k = 0; k < K; ++k) sim_mat(k, c) = sim_flat[static_cast<size_t>(c) * static_cast<size_t>(K) + static_cast<size_t>(k)];
  }
  return sim_mat;
}

// ============================================================================
// 5. Spatially Constrained Local-Neighborhood Curveball Null (biodiv_ses_phylo)
//    Strictly respects radius_cells (skips isolated cells unless opt-in fallback)
//    and uses 64-bit radius/CSR indexing!
// ============================================================================
// [[Rcpp::export(rng = false)]]
List ses_phylo_spatial_null_cpp(RawVector occ_bits_raw,
                                int n_occ,
                                int n_sp,
                                NumericVector area_occ,
                                IntegerVector occ_rows0,
                                IntegerVector occ_cols0,
                                int H,
                                int W_grid,
                                int radius_cells,
                                IntegerVector tip_to_sp0,
                                IntegerVector po_parent0,
                                IntegerVector po_child0,
                                IntegerVector edge_child0,
                                int n_nodes,
                                NumericVector edge_len,
                                NumericMatrix cophenetic_mat,
                                bool compute_pd,
                                bool compute_pe,
                                bool compute_mpd,
                                bool compute_mntd,
                                bool isolated_global_fallback = false,
                                int n_rand = 199,
                                int burnin_trades = 1000,
                                int thin_trades = 100,
                                int n_chains = 8,
                                int seed = 123,
                                int n_threads = 1) {
  if (n_occ <= 0 || n_sp <= 0 || H <= 0 || W_grid <= 0) stop("Invalid dimensions in `ses_phylo_spatial_null_cpp`.");
  const size_t no   = static_cast<size_t>(n_occ);
  const size_t W    = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  if (static_cast<size_t>(occ_bits_raw.size()) < no * W * 8ULL) stop("Truncated `occ_bits_raw`.");
  if (static_cast<size_t>(area_occ.size()) != no ||
      static_cast<size_t>(occ_rows0.size()) != no ||
      static_cast<size_t>(occ_cols0.size()) != no) {
    stop("`area_occ`, `occ_rows0`, and `occ_cols0` lengths must equal `n_occ`.");
  }
  const size_t ne   = static_cast<size_t>(edge_len.size());
  const size_t n_po = static_cast<size_t>(po_parent0.size());
  const int n_tips  = tip_to_sp0.size();
  const size_t n_blocks = (no + 63ULL) / 64ULL;

  const auto orig_bits_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* orig_bits = orig_bits_words.data();
  const double* av  = REAL(area_occ);
  const double* el  = REAL(edge_len);
  const int* t2sp   = INTEGER(tip_to_sp0);
  const int* pop    = INTEGER(po_parent0);
  const int* poc    = INTEGER(po_child0);
  const int* ech    = INTEGER(edge_child0);
  const int* orow   = INTEGER(occ_rows0);
  const int* ocol   = INTEGER(occ_cols0);
  const double* coph = (cophenetic_mat.nrow() > 0) ? REAL(cophenetic_mat) : nullptr;

  std::vector<int32_t> grid_to_occ(static_cast<size_t>(H) * static_cast<size_t>(W_grid), -1);
  for (size_t i = 0; i < no; ++i) {
    int r = orow[i], c = ocol[i];
    if (r >= 0 && r < H && c >= 0 && c < W_grid) {
      grid_to_occ[static_cast<size_t>(r) * static_cast<size_t>(W_grid) + static_cast<size_t>(c)] = static_cast<int32_t>(i);
    }
  }
  const int64_t rad    = std::max<int64_t>(1, static_cast<int64_t>(radius_cells));
  const int64_t rad2   = rad * rad;
  const int64_t max_dr = std::min<int64_t>(rad, static_cast<int64_t>(H - 1));
  const int64_t max_dc = std::min<int64_t>(rad, static_cast<int64_t>(W_grid - 1));
  std::vector<int> off_dr, off_dc;
  std::vector<int64_t> off_lin;
  for (int64_t dr = -max_dr; dr <= max_dr; ++dr) {
    for (int64_t dc = -max_dc; dc <= max_dc; ++dc) {
      if (dr == 0 && dc == 0) continue;
      if (dr * dr + dc * dc <= rad2) {
        off_dr.push_back(static_cast<int>(dr));
        off_dc.push_back(static_cast<int>(dc));
        off_lin.push_back(dr * static_cast<int64_t>(W_grid) + dc);
      }
    }
  }
  const size_t n_off = off_dr.size();
  std::vector<size_t> nbr_offsets(no + 1, 0);
  std::vector<int32_t> nbr_list;
  nbr_list.reserve(no * std::min<size_t>(n_off, 16ULL));
  for (size_t i = 0; i < no; ++i) {
    int64_t r0 = orow[i], c0 = ocol[i];
    if (r0 >= max_dr && r0 + max_dr < H && c0 >= max_dc && c0 + max_dc < W_grid) {
      const int64_t base = r0 * static_cast<int64_t>(W_grid) + c0;
      for (size_t k = 0; k < n_off; ++k) {
        int32_t j = grid_to_occ[static_cast<size_t>(base + off_lin[k])];
        if (j >= 0) nbr_list.push_back(j);
      }
    } else {
      for (size_t k = 0; k < n_off; ++k) {
        int64_t rr = r0 + off_dr[k];
        int64_t cc = c0 + off_dc[k];
        if (rr < 0 || rr >= H || cc < 0 || cc >= W_grid) continue;
        int32_t j = grid_to_occ[static_cast<size_t>(rr) * static_cast<size_t>(W_grid) + static_cast<size_t>(cc)];
        if (j >= 0) nbr_list.push_back(j);
      }
    }
    nbr_offsets[i + 1] = nbr_list.size();
  }

  double mean_el = 0.0;
  if (compute_pe && ne > 0) {
    for (size_t e = 0; e < ne; ++e) mean_el += el[e];
    mean_el /= static_cast<double>(ne);
  }

  std::vector<double> obs_pd(no), obs_pe(no), obs_pe_alt(no, NA_REAL), obs_rpe(no, NA_REAL), obs_mpd(no), obs_mntd(no);
  {
    std::vector<double> cr(ne), wp(ne), wpa(ne);
    std::vector<uint64_t> sm(static_cast<size_t>(n_sp)), nm(static_cast<size_t>(n_nodes)), bm(n_blocks * ne);
    std::vector<int> spi; spi.reserve(static_cast<size_t>(n_sp));
    fb4::ses_spatial_eval_impl<0>(orig_bits, no, n_sp, W, ne, n_po, n_tips, n_blocks,
                                  av, el, mean_el, t2sp, pop, poc, ech, coph,
                                  compute_pd, compute_pe, compute_mpd, compute_mntd,
                                  obs_pd, obs_pe, obs_pe_alt, obs_rpe, obs_mpd, obs_mntd, cr, wp, wpa, sm, nm, bm, spi);
  }

  int nc = std::max(1, std::min(n_chains, std::max(1, n_rand)));
#ifdef _OPENMP
  const int nt = std::max(1, std::min(n_threads, nc));
#else
  (void)n_threads;
#endif

  std::vector<std::vector<fb4::WelfordV4>> acc_pd(nc), acc_pe(nc), acc_mpd(nc), acc_mntd(nc);
  std::vector<std::vector<fb4::TailCntV4>> tc_peo(nc), tc_pea(nc), tc_rpe(nc);
  for (int c = 0; c < nc; ++c) {
    if (compute_pd)   acc_pd[c].resize(no);
    if (compute_pe) {
      acc_pe[c].resize(no);
      tc_peo[c].resize(no);
      tc_pea[c].resize(no);
      tc_rpe[c].resize(no);
    }
    if (compute_mpd)  acc_mpd[c].resize(no);
    if (compute_mntd) acc_mntd[c].resize(no);
  }

  int base_per = n_rand / nc, rem_per = n_rand % nc;
  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nt) if(nt > 1 && n_rand > 0)
#endif
  for (int c = 0; c < nc; ++c) {
    if (omp_err.has_error()) continue;
    try {
      int my_r = base_per + (c < rem_per ? 1 : 0);
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        fb4::ses_spatial_chain_avx2(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                    av, el, mean_el, t2sp, pop, poc, ech, coph, nbr_offsets, nbr_list,
                                    isolated_global_fallback, compute_pd, compute_pe, compute_mpd, compute_mntd,
                                    burnin_trades, thin_trades, seed, obs_pd, obs_pe, obs_pe_alt, obs_rpe, obs_mpd, obs_mntd,
                                    acc_pd[c], acc_pe[c], acc_mpd[c], acc_mntd[c], tc_peo[c], tc_pea[c], tc_rpe[c]);
      } else
#endif
      {
        fb4::ses_spatial_chain_scalar(c, my_r, orig_bits, no, n_sp, W, ne, n_po, n_tips, n_nodes, n_blocks,
                                      av, el, mean_el, t2sp, pop, poc, ech, coph, nbr_offsets, nbr_list,
                                      isolated_global_fallback, compute_pd, compute_pe, compute_mpd, compute_mntd,
                                      burnin_trades, thin_trades, seed, obs_pd, obs_pe, obs_pe_alt, obs_rpe, obs_mpd, obs_mntd,
                                      acc_pd[c], acc_pe[c], acc_mpd[c], acc_mntd[c], tc_peo[c], tc_pea[c], tc_rpe[c]);
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  auto pack_metric = [&](const std::vector<double>& obs, const std::vector<std::vector<fb4::WelfordV4>>& acc) {
    NumericVector v_obs(obs.begin(), obs.end()), v_mn(no, NA_REAL), v_sd(no, NA_REAL), v_ses(no, NA_REAL), v_p(no, NA_REAL);
    for (size_t i = 0; i < no; ++i) {
      fb4::WelfordV4 tot;
      for (int c = 0; c < nc; ++c) tot.merge(acc[c][i]);
      if (tot.n >= 2.0) {
        double sd = std::sqrt(std::max(0.0, tot.m2 / (tot.n - 1.0)));
        v_mn[i] = tot.mean;
        v_sd[i] = sd;
        double ref_sc = std::max(std::abs(obs[i]), std::abs(tot.mean));
        double sd_thr = (ref_sc > 0.0) ? (1e-12 * ref_sc) : 0.0;
        v_ses[i] = (std::isfinite(obs[i]) && sd > sd_thr) ? ((obs[i] - tot.mean) / sd) : NA_REAL;
        if (std::isfinite(obs[i])) {
          double p_hi = (static_cast<double>(tot.ge) + 1.0) / (tot.n + 1.0);
          double p_lo = (static_cast<double>(tot.le) + 1.0) / (tot.n + 1.0);
          v_p[i] = std::min(1.0, 2.0 * std::min(p_hi, p_lo));
        }
      }
    }
    return List::create(_["obs"] = v_obs, _["null_mean"] = v_mn, _["null_sd"] = v_sd, _["ses"] = v_ses, _["p_two_tailed"] = v_p);
  };

  // PE includes a second field containing the CANAPE tails.
  fb::NamedResult out(compute_pd + 2 * compute_pe + compute_mpd + compute_mntd);
  if (compute_pd)   out.add("PD", pack_metric(obs_pd, acc_pd));
  if (compute_pe) {
    out.add("PE", pack_metric(obs_pe, acc_pe));
    IntegerVector n_peo_hi(no, NA_INTEGER), n_peo_lo(no, NA_INTEGER), n_peo_val(no, NA_INTEGER);
    IntegerVector n_pea_hi(no, NA_INTEGER), n_pea_lo(no, NA_INTEGER), n_pea_val(no, NA_INTEGER);
    IntegerVector n_rpe_hi(no, NA_INTEGER), n_rpe_lo(no, NA_INTEGER), n_rpe_val(no, NA_INTEGER);
    NumericVector p_peo_hi(no, NA_REAL), p_peo_lo(no, NA_REAL);
    NumericVector p_pea_hi(no, NA_REAL), p_pea_lo(no, NA_REAL);
    NumericVector p_rpe_hi(no, NA_REAL), p_rpe_lo(no, NA_REAL);
    for (size_t i = 0; i < no; ++i) {
      fb4::TailCntV4 to, ta, tr;
      for (int c = 0; c < nc; ++c) {
        to.merge(tc_peo[c][i]);
        ta.merge(tc_pea[c][i]);
        tr.merge(tc_rpe[c][i]);
      }
      if (to.n > 0 && std::isfinite(obs_pe[i])) {
        n_peo_hi[i]  = to.ge;
        n_peo_lo[i]  = to.le;
        n_peo_val[i] = to.n;
        p_peo_hi[i]  = (static_cast<double>(to.ge) + 1.0) / (static_cast<double>(to.n) + 1.0);
        p_peo_lo[i]  = (static_cast<double>(to.le) + 1.0) / (static_cast<double>(to.n) + 1.0);
      }
      if (ta.n > 0 && std::isfinite(obs_pe_alt[i])) {
        n_pea_hi[i]  = ta.ge;
        n_pea_lo[i]  = ta.le;
        n_pea_val[i] = ta.n;
        p_pea_hi[i]  = (static_cast<double>(ta.ge) + 1.0) / (static_cast<double>(ta.n) + 1.0);
        p_pea_lo[i]  = (static_cast<double>(ta.le) + 1.0) / (static_cast<double>(ta.n) + 1.0);
      }
      if (tr.n > 0 && std::isfinite(obs_rpe[i])) {
        n_rpe_hi[i]  = tr.ge;
        n_rpe_lo[i]  = tr.le;
        n_rpe_val[i] = tr.n;
        p_rpe_hi[i]  = (static_cast<double>(tr.ge) + 1.0) / (static_cast<double>(tr.n) + 1.0);
        p_rpe_lo[i]  = (static_cast<double>(tr.le) + 1.0) / (static_cast<double>(tr.n) + 1.0);
      }
    }
    out.add("canape_tails", List::create(
      _["PE_obs"]       = NumericVector(obs_pe.begin(), obs_pe.end()),
      _["PE_alt"]       = NumericVector(obs_pe_alt.begin(), obs_pe_alt.end()),
      _["RPE"]          = NumericVector(obs_rpe.begin(), obs_rpe.end()),
      _["n_pe_o_hi"]    = n_peo_hi,
      _["n_pe_o_lo"]    = n_peo_lo,
      _["n_pe_o_valid"] = n_peo_val,
      _["n_pe_a_hi"]    = n_pea_hi,
      _["n_pe_a_lo"]    = n_pea_lo,
      _["n_pe_a_valid"] = n_pea_val,
      _["n_rpe_hi"]     = n_rpe_hi,
      _["n_rpe_lo"]     = n_rpe_lo,
      _["n_rpe_valid"]  = n_rpe_val,
      _["p_pe_o_hi"]    = p_peo_hi,
      _["p_pe_o_lo"]    = p_peo_lo,
      _["p_pe_a_hi"]    = p_pea_hi,
      _["p_pe_a_lo"]    = p_pea_lo,
      _["p_rpe_hi"]     = p_rpe_hi,
      _["p_rpe_lo"]     = p_rpe_lo
    ));
  }
  if (compute_mpd)  out.add("MPD", pack_metric(obs_mpd, acc_mpd));
  if (compute_mntd) out.add("MNTD", pack_metric(obs_mntd, acc_mntd));
  return out.finish();
}


// ============================================================================
// 7. Fuzzy Soft Bioregion Memberships & Ecotone Entropy (Log-Sum-Exp, any m > 1)
// ============================================================================
// [[Rcpp::export(rng = false)]]
List bioregions_fuzzy_gom_cpp(RawVector bits_raw,
                              double n_cells_d,
                              int n_sp,
                              IntegerVector occ_idx_1based,
                              NumericMatrix reg_freq,
                              double fuzzifier_m = 2.0,
                              int n_threads = 1) {
  if (!std::isfinite(fuzzifier_m) || fuzzifier_m <= 1.0) {
    stop("`fuzzifier_m` must be a finite number strictly greater than 1.");
  }
  const size_t nc  = static_cast<size_t>(n_cells_d);
  const size_t no  = static_cast<size_t>(occ_idx_1based.size());
  const size_t Wsp = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  const int K      = reg_freq.nrow();
  if (static_cast<size_t>(bits_raw.size()) < nc * Wsp * 8ULL) stop("Truncated `bits_raw` buffer.");
  if (K < 1 || reg_freq.ncol() != n_sp) stop("`reg_freq` dimensions must be (K x n_sp) with K >= 1.");

  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const uint64_t* bits = bits_words.data();
  const int* occ   = INTEGER(occ_idx_1based);
  for (size_t i = 0; i < no; ++i) {
    if (occ[i] < 1 || static_cast<size_t>(occ[i]) > nc) stop("`occ_idx_1based` out of range 1..n_cells.");
  }
  const double* rf_col = REAL(reg_freq);

  std::vector<double> F(static_cast<size_t>(K) * static_cast<size_t>(n_sp), 0.0);
  std::vector<double> F2(static_cast<size_t>(K), 0.0);
  for (int g = 0; g < K; ++g) {
    double s2 = 0.0;
    for (int s = 0; s < n_sp; ++s) {
      double v = rf_col[static_cast<size_t>(s) * static_cast<size_t>(K) + static_cast<size_t>(g)];
      F[static_cast<size_t>(g) * static_cast<size_t>(n_sp) + static_cast<size_t>(s)] = v;
      s2 += v * v;
    }
    F2[static_cast<size_t>(g)] = s2;
  }

  const double expo = -1.0 / (fuzzifier_m - 1.0); // Applied to log(d^2) -> exp(expo * log(d^2)) = d^{-2/(m-1)}
  const double inv_logK = (K > 1) ? (1.0 / std::log(static_cast<double>(K))) : 0.0;

  NumericMatrix mem_mat(static_cast<R_xlen_t>(nc), K);
  std::fill(mem_mat.begin(), mem_mat.end(), NA_REAL);
  NumericVector ent_vec(static_cast<R_xlen_t>(nc), NA_REAL);
  double* pm = REAL(mem_mat);
  double* pe = REAL(ent_vec);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && no >= 1024)
#endif
  {
    bool local_ok = true;
    std::vector<double> d2, lw, u;
    std::vector<int> pres_sp;
    try {
      d2.resize(static_cast<size_t>(K));
      lw.resize(static_cast<size_t>(K));
      u.resize(static_cast<size_t>(K));
      pres_sp.reserve(static_cast<size_t>(n_sp));
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(no); ++ii) {
      if (!local_ok || omp_err.has_error()) continue;
      try {
      size_t cell = static_cast<size_t>(occ[ii] - 1);
      const uint64_t* row = bits + cell * Wsp;
      pres_sp.clear();
      for (size_t w = 0; w < Wsp; ++w) {
        uint64_t b = row[w];
        int base = static_cast<int>(w << 6);
        while (b) { pres_sp.push_back(base + fb4::ctz64(b)); b &= (b - 1ULL); }
      }
      double sr = static_cast<double>(pres_sp.size());
      int zero_cnt = 0;
      for (int g = 0; g < K; ++g) {
        const double* fg = F.data() + static_cast<size_t>(g) * static_cast<size_t>(n_sp);
        double dot = 0.0;
        for (int sp : pres_sp) dot += fg[sp];
        double dist2 = std::max(0.0, sr - 2.0 * dot + F2[static_cast<size_t>(g)]);
        d2[static_cast<size_t>(g)] = dist2;
        if (dist2 <= 1e-14) ++zero_cnt;
      }

      if (zero_cnt > 0) {
        double w0 = 1.0 / static_cast<double>(zero_cnt);
        for (int g = 0; g < K; ++g) u[static_cast<size_t>(g)] = (d2[static_cast<size_t>(g)] <= 1e-14) ? w0 : 0.0;
      } else {
        // Numerically stable log-sum-exp normalization (works for ANY m > 1, including m = 1.01!)
        double max_lw = -std::numeric_limits<double>::infinity();
        for (int g = 0; g < K; ++g) {
          lw[static_cast<size_t>(g)] = expo * std::log(d2[static_cast<size_t>(g)]);
          if (lw[static_cast<size_t>(g)] > max_lw) max_lw = lw[static_cast<size_t>(g)];
        }
        double wsum = 0.0;
        for (int g = 0; g < K; ++g) {
          double wg = std::exp(lw[static_cast<size_t>(g)] - max_lw);
          u[static_cast<size_t>(g)] = wg;
          wsum += wg;
        }
        double inv_ws = (wsum > 0.0) ? (1.0 / wsum) : (1.0 / static_cast<double>(K));
        for (int g = 0; g < K; ++g) u[static_cast<size_t>(g)] *= inv_ws;
      }

      double H_ent = 0.0;
      for (int g = 0; g < K; ++g) {
        double ug = u[static_cast<size_t>(g)];
        pm[static_cast<size_t>(g) * nc + cell] = ug;
        if (ug > 1e-15) H_ent -= ug * std::log(ug);
      }
      pe[cell] = H_ent * inv_logK;
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  return List::create(_["membership"] = mem_mat, _["ecotone_entropy"] = ent_vec);
}

// Metric-aware fuzzy membership directly from a [no x K] non-negative dissimilarity matrix
// (respecting chosen taxonomic or phylogenetic Simpson/Sorensen/Jaccard dissimilarity!)
// [[Rcpp::export(rng = false)]]
List bioregions_fuzzy_dist_cpp(NumericMatrix dist_to_proto,
                               double n_cells_d,
                               IntegerVector occ_idx_1based,
                               double fuzzifier_m = 2.0,
                               int n_threads = 1) {
  if (!std::isfinite(fuzzifier_m) || fuzzifier_m <= 1.0) {
    stop("`fuzzifier_m` must be a finite number strictly greater than 1.");
  }
  const size_t nc = static_cast<size_t>(n_cells_d);
  const size_t no = static_cast<size_t>(dist_to_proto.nrow());
  const int K     = dist_to_proto.ncol();
  if (static_cast<size_t>(occ_idx_1based.size()) != no || K < 1) {
    stop("Dimension mismatch in `bioregions_fuzzy_dist_cpp`.");
  }
  const int* occ = INTEGER(occ_idx_1based);
  for (size_t i = 0; i < no; ++i) {
    if (occ[i] < 1 || static_cast<size_t>(occ[i]) > nc) stop("`occ_idx_1based` out of range.");
  }
  const double* dp = REAL(dist_to_proto);
  const double expo = -2.0 / (fuzzifier_m - 1.0); // Applied to log(d) -> d^{-2/(m-1)}
  const double inv_logK = (K > 1) ? (1.0 / std::log(static_cast<double>(K))) : 0.0;

  NumericMatrix mem_mat(static_cast<R_xlen_t>(nc), K);
  std::fill(mem_mat.begin(), mem_mat.end(), NA_REAL);
  NumericVector ent_vec(static_cast<R_xlen_t>(nc), NA_REAL);
  double* pm = REAL(mem_mat);
  double* pe = REAL(ent_vec);

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && no >= 1024)
#endif
  {
    bool local_ok = true;
    std::vector<double> d, lw, u;
    try {
      d.resize(static_cast<size_t>(K));
      lw.resize(static_cast<size_t>(K));
      u.resize(static_cast<size_t>(K));
    } catch (...) {
      local_ok = false;
      omp_err.capture();
    }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(no); ++ii) {
      if (!local_ok || omp_err.has_error()) continue;
      size_t row_i = static_cast<size_t>(ii);
      size_t cell  = static_cast<size_t>(occ[row_i] - 1);
      int zero_cnt = 0;
      for (int g = 0; g < K; ++g) {
        double dg = dp[static_cast<size_t>(g) * no + row_i];
        if (!std::isfinite(dg) || dg < 0.0) dg = 0.0;
        d[static_cast<size_t>(g)] = dg;
        if (dg <= 1e-14) ++zero_cnt;
      }
      if (zero_cnt > 0) {
        double w0 = 1.0 / static_cast<double>(zero_cnt);
        for (int g = 0; g < K; ++g) u[static_cast<size_t>(g)] = (d[static_cast<size_t>(g)] <= 1e-14) ? w0 : 0.0;
      } else {
        double max_lw = -std::numeric_limits<double>::infinity();
        for (int g = 0; g < K; ++g) {
          lw[static_cast<size_t>(g)] = expo * std::log(d[static_cast<size_t>(g)]);
          if (lw[static_cast<size_t>(g)] > max_lw) max_lw = lw[static_cast<size_t>(g)];
        }
        double wsum = 0.0;
        for (int g = 0; g < K; ++g) {
          double wg = std::exp(lw[static_cast<size_t>(g)] - max_lw);
          u[static_cast<size_t>(g)] = wg;
          wsum += wg;
        }
        double inv_ws = (wsum > 0.0) ? (1.0 / wsum) : (1.0 / static_cast<double>(K));
        for (int g = 0; g < K; ++g) u[static_cast<size_t>(g)] *= inv_ws;
      }
      double H_ent = 0.0;
      for (int g = 0; g < K; ++g) {
        double ug = u[static_cast<size_t>(g)];
        pm[static_cast<size_t>(g) * nc + cell] = ug;
        if (ug > 1e-15) H_ent -= ug * std::log(ug);
      }
      pe[cell] = H_ent * inv_logK;
    }
  }
  omp_err.rethrow_if_error();

  return List::create(_["membership"] = mem_mat, _["ecotone_entropy"] = ent_vec);
}

// ============================================================================
// 8. Separable O(H * W) 2D Gaussian KDE on Raster Grid (strict extent bounds!)
// ============================================================================
// [[Rcpp::export(rng = false)]]
NumericVector phylogeography_kde_grid_cpp(NumericVector ox,
                                          NumericVector oy,
                                          int H, int W,
                                          double xmin, double xmax,
                                          double ymin, double ymax,
                                          NumericVector dx_row_m,
                                          double dy_m,
                                          double bw_m,
                                          LogicalVector valid_mask,
                                          int n_threads = 1) {
  if (H <= 0 || W <= 0) stop("`H` and `W` must be positive.");
  if (ox.size() != oy.size()) stop("`ox` and `oy` must have equal lengths.");
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal `H`.");
  if (static_cast<size_t>(valid_mask.size()) != N) stop("`valid_mask` length must equal `H * W`.");

  NumericVector out(static_cast<R_xlen_t>(N), NA_REAL);
  if (ox.size() == 0) return out;
  if (!(xmax > xmin) || !(ymax > ymin)) stop("Invalid raster extent in `phylogeography_kde_grid_cpp`.");

  const double rx = (xmax - xmin) / static_cast<double>(W);
  const double ry = (ymax - ymin) / static_cast<double>(H);
  std::vector<double> hist(N, 0.0);
  const double* px = REAL(ox);
  const double* py = REAL(oy);
  for (R_xlen_t i = 0; i < ox.size(); ++i) {
    double x = px[i], y = py[i];
    if (!std::isfinite(x) || !std::isfinite(y)) continue;
    // Strictly reject points outside raster extent (no eastern/southern strip clamping!)
    if (x < xmin || x > xmax || y < ymin || y > ymax) continue;
    int c = (x == xmax) ? (W - 1) : static_cast<int>(std::floor((x - xmin) / rx));
    int r = (y == ymin) ? (H - 1) : static_cast<int>(std::floor((ymax - y) / ry));
    if (r >= 0 && r < H && c >= 0 && c < W) {
      hist[static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c)] += 1.0;
    }
  }

  const double bw = std::max(1e-3, bw_m);
  const double inv_2bw2 = 0.5 / (bw * bw);
  const int ry_rad = std::min(H - 1, std::max(1, static_cast<int>(std::ceil(3.5 * bw / std::max(1e-6, dy_m)))));
  std::vector<double> ky(static_cast<size_t>(2 * ry_rad + 1));
  for (int k = -ry_rad; k <= ry_rad; ++k) {
    double dm = static_cast<double>(k) * dy_m;
    ky[static_cast<size_t>(k + ry_rad)] = std::exp(-dm * dm * inv_2bw2);
  }

#ifdef _OPENMP
  const int nt = std::max(1, n_threads);
#else
  (void)n_threads;
#endif
  const double* dxr = REAL(dx_row_m);
  std::vector<double> tmp(N, 0.0);

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && H >= 32)
#endif
  for (int r = 0; r < H; ++r) {
    if (omp_err.has_error()) continue;
    try {
      double dxm = std::max(1e-6, dxr[r]);
      int rx_rad = std::min(W - 1, std::max(1, static_cast<int>(std::ceil(3.5 * bw / dxm))));
      std::vector<double> kx(static_cast<size_t>(2 * rx_rad + 1));
      for (int k = -rx_rad; k <= rx_rad; ++k) {
        double dm = static_cast<double>(k) * dxm;
        kx[static_cast<size_t>(k + rx_rad)] = std::exp(-dm * dm * inv_2bw2);
      }
      const double* src = hist.data() + static_cast<size_t>(r) * static_cast<size_t>(W);
      double* dst = tmp.data() + static_cast<size_t>(r) * static_cast<size_t>(W);
      for (int c = 0; c < W; ++c) {
        int c0 = std::max(0, c - rx_rad), c1 = std::min(W - 1, c + rx_rad);
        double acc = 0.0;
        for (int k = c0; k <= c1; ++k) acc += src[k] * kx[static_cast<size_t>(k - c + rx_rad)];
        dst[c] = acc;
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  std::vector<double> kde(N, 0.0);
  const int* vm = LOGICAL(valid_mask);
  double max_v = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(max:max_v) schedule(static) num_threads(nt) if(nt > 1 && H >= 32)
#endif
  for (int r = 0; r < H; ++r) {
    int r0 = std::max(0, r - ry_rad), r1 = std::min(H - 1, r + ry_rad);
    double* dst = kde.data() + static_cast<size_t>(r) * static_cast<size_t>(W);
    for (int k = r0; k <= r1; ++k) {
      double w = ky[static_cast<size_t>(k - r + ry_rad)];
      const double* src = tmp.data() + static_cast<size_t>(k) * static_cast<size_t>(W);
      for (int c = 0; c < W; ++c) dst[c] += w * src[c];
    }
    size_t row_off = static_cast<size_t>(r) * static_cast<size_t>(W);
    for (int c = 0; c < W; ++c) {
      if (vm[row_off + static_cast<size_t>(c)] == TRUE && dst[c] > max_v) max_v = dst[c];
    }
  }

  double* pout = REAL(out);
  double inv_m = (max_v > 0.0) ? (1.0 / max_v) : 0.0;
  for (size_t i = 0; i < N; ++i) {
    if (vm[i] == TRUE) pout[i] = kde[i] * inv_m;
  }
  return out;
}
