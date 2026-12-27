#include <Rcpp.h>
#include "fb_omp_guard.h"
#include "fb_named_result.h"
#include "fb_packed_words.h"
#include "fb_simd_popcnt.h"
#include "fb_host_ram.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <mutex>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace fbmp {

static FB_ALWAYS_INLINE int popcnt64(uint64_t x) noexcept {
  return fb_simd::popcnt64(x);
}

static FB_ALWAYS_INLINE int ctz64(uint64_t x) noexcept {
  return fb_simd::ctz64(x);
}

// Identical Xoshiro256** RNG to biodiv_v03.cpp / biodiv_v04.cpp for bit-exact parity
struct Xoshiro256MP {
  uint64_t s[4];
  static inline uint64_t sm64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  explicit Xoshiro256MP(uint64_t seed) noexcept {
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

static FB_ALWAYS_INLINE bool curveball_trade_pair(uint64_t* p1, uint64_t* p2, size_t W,
                                        Xoshiro256MP& rng, std::vector<int>& pool) {
  int k1 = 0, k2 = 0;
  for (size_t w = 0; w < W; ++w) {
    uint64_t d = p1[w] ^ p2[w];
    k1 += popcnt64(p1[w] & d);
    k2 += popcnt64(p2[w] & d);
  }
  if (k1 == 0 || k2 == 0) return false;

  uint64_t sbuf[64];
  std::vector<uint64_t> dbuf;
  uint64_t* old_p1 = sbuf;
  if (W > 64ULL) {
    dbuf.resize(W);
    old_p1 = dbuf.data();
  }
  std::memcpy(old_p1, p1, W * sizeof(uint64_t));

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
  for (size_t w = 0; w < W; ++w) {
    if (p1[w] != old_p1[w]) return true;
  }
  return false;
}

static inline double rel_tol(double a, double b) noexcept {
  return 1e-12 * std::max(std::abs(a), std::abs(b));
}

// Uniform double in [0, 1) from Xoshiro256MP (exact 53-bit IEEE-754 mantissa)
static inline double next_u01(Xoshiro256MP& rng) noexcept {
  return static_cast<double>(rng.next_u64() >> 11) * (1.0 / 9007199254740992.0);
}

// Contiguous group buckets for spatially stratified / tiled block Curveball
// Guarantees zero cross-group swaps and exact uniform selection over all within-group pairs/triples.
struct GroupBuckets {
  std::vector<size_t>   grp_off;        // G + 1
  std::vector<uint32_t> grp_members;    // no
  std::vector<int>      pair_grps;      // groups with size >= 2
  std::vector<uint64_t> cum_pairs;      // prefix sum of C(sz, 2)
  uint64_t              total_pairs = 0ULL;
  std::vector<int>      triple_grps;    // groups with size >= 3
  std::vector<uint64_t> cum_triples;    // prefix sum of C(sz, 3)
  uint64_t              total_triples = 0ULL;

  void build_from_dense_ids(const int* gids, size_t no, int n_groups) {
    const size_t G = static_cast<size_t>(std::max(0, n_groups));
    grp_off.assign(G + 1ULL, 0ULL);
    for (size_t i = 0; i < no; ++i) {
      int g = gids[i];
      if (g >= 0 && static_cast<size_t>(g) < G) grp_off[static_cast<size_t>(g) + 1ULL] += 1ULL;
    }
    for (size_t g = 0; g < G; ++g) grp_off[g + 1ULL] += grp_off[g];
    grp_members.resize(grp_off[G]);
    std::vector<size_t> cur = grp_off;
    for (size_t i = 0; i < no; ++i) {
      int g = gids[i];
      if (g >= 0 && static_cast<size_t>(g) < G) {
        grp_members[cur[static_cast<size_t>(g)]++] = static_cast<uint32_t>(i);
      }
    }

    pair_grps.clear();
    cum_pairs.clear();
    triple_grps.clear();
    cum_triples.clear();
    total_pairs = 0ULL;
    total_triples = 0ULL;

    for (size_t g = 0; g < G; ++g) {
      uint64_t sz = static_cast<uint64_t>(grp_off[g + 1ULL] - grp_off[g]);
      if (sz >= 2ULL) {
        total_pairs += (sz * (sz - 1ULL)) / 2ULL;
        pair_grps.push_back(static_cast<int>(g));
        cum_pairs.push_back(total_pairs);
      }
      if (sz >= 3ULL) {
        total_triples += (sz * (sz - 1ULL) * (sz - 2ULL)) / 6ULL;
        triple_grps.push_back(static_cast<int>(g));
        cum_triples.push_back(total_triples);
      }
    }
  }

  void build_from_keys(const std::vector<uint64_t>& keys, size_t no,
                       std::vector<std::pair<uint64_t, uint32_t>>& order_buf) {
    order_buf.resize(no);
    for (size_t i = 0; i < no; ++i) order_buf[i] = {keys[i], static_cast<uint32_t>(i)};
    std::sort(order_buf.begin(), order_buf.end());

    grp_off.clear();
    grp_members.resize(no);
    grp_off.push_back(0ULL);
    size_t i = 0;
    while (i < no) {
      uint64_t k = order_buf[i].first;
      while (i < no && order_buf[i].first == k) {
        grp_members[i] = order_buf[i].second;
        ++i;
      }
      grp_off.push_back(i);
    }

    const size_t G = grp_off.size() - 1ULL;
    pair_grps.clear();
    cum_pairs.clear();
    triple_grps.clear();
    cum_triples.clear();
    total_pairs = 0ULL;
    total_triples = 0ULL;
    for (size_t g = 0; g < G; ++g) {
      uint64_t sz = static_cast<uint64_t>(grp_off[g + 1ULL] - grp_off[g]);
      if (sz >= 2ULL) {
        total_pairs += (sz * (sz - 1ULL)) / 2ULL;
        pair_grps.push_back(static_cast<int>(g));
        cum_pairs.push_back(total_pairs);
      }
      if (sz >= 3ULL) {
        total_triples += (sz * (sz - 1ULL) * (sz - 2ULL)) / 6ULL;
        triple_grps.push_back(static_cast<int>(g));
        cum_triples.push_back(total_triples);
      }
    }
  }

  inline bool pick_pair(Xoshiro256MP& rng, size_t& r1, size_t& r2) const noexcept {
    if (total_pairs == 0ULL) return false;
    uint64_t u = rng.next_below(total_pairs);
    auto it = std::upper_bound(cum_pairs.begin(), cum_pairs.end(), u);
    size_t idx = static_cast<size_t>(it - cum_pairs.begin());
    if (idx >= pair_grps.size()) idx = pair_grps.size() - 1ULL;
    int g = pair_grps[idx];
    size_t off = grp_off[static_cast<size_t>(g)];
    size_t sz  = grp_off[static_cast<size_t>(g) + 1ULL] - off;
    size_t a = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(sz)));
    size_t b = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(sz - 1ULL)));
    if (b >= a) ++b;
    r1 = static_cast<size_t>(grp_members[off + a]);
    r2 = static_cast<size_t>(grp_members[off + b]);
    return true;
  }

  inline bool pick_triple(Xoshiro256MP& rng, size_t r[3]) const noexcept {
    if (total_triples == 0ULL) return false;
    uint64_t u = rng.next_below(total_triples);
    auto it = std::upper_bound(cum_triples.begin(), cum_triples.end(), u);
    size_t idx = static_cast<size_t>(it - cum_triples.begin());
    if (idx >= triple_grps.size()) idx = triple_grps.size() - 1ULL;
    int g = triple_grps[idx];
    size_t off = grp_off[static_cast<size_t>(g)];
    size_t sz  = grp_off[static_cast<size_t>(g) + 1ULL] - off;
    size_t a = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(sz)));
    size_t b = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(sz - 1ULL)));
    if (b >= a) ++b;
    size_t c = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(sz - 2ULL)));
    size_t lo = std::min(a, b), hi = std::max(a, b);
    if (c >= lo) ++c;
    if (c >= hi) ++c;
    r[0] = static_cast<size_t>(grp_members[off + a]);
    r[1] = static_cast<size_t>(grp_members[off + b]);
    r[2] = static_cast<size_t>(grp_members[off + c]);
    return true;
  }
};

// Build fresh per-replicate random square grid (tile_mode == 2) or regular hex tiling (tile_mode == 3)
// Exact cube-coordinate nearest-hex Voronoi assignment; zero cross-tile swaps.
static inline void build_random_tile_buckets(int tile_mode,
                                             const double* occ_x,
                                             const double* occ_y,
                                             size_t no,
                                             double xmin, double ymin,
                                             double dx, double dy,
                                             Xoshiro256MP& rng,
                                             std::vector<uint64_t>& keys_buf,
                                             std::vector<std::pair<uint64_t, uint32_t>>& order_buf,
                                             GroupBuckets& out_gb) {
  auto clamp_i32 = [](double v) noexcept -> int32_t {
    if (!std::isfinite(v)) return 0;
    if (v <= -2147483647.0) return -2147483647;
    if (v >=  2147483647.0) return  2147483647;
    return static_cast<int32_t>(v);
  };
  keys_buf.resize(no);
  if (tile_mode == 2) {
    // Random planar rectangular/square grid
    const double ox = next_u01(rng) * dx;
    const double oy = next_u01(rng) * dy;
    const double inv_dx = 1.0 / dx;
    const double inv_dy = 1.0 / dy;
    for (size_t i = 0; i < no; ++i) {
      int32_t gx = clamp_i32(std::floor((occ_x[i] - xmin - ox) * inv_dx));
      int32_t gy = clamp_i32(std::floor((occ_y[i] - ymin - oy) * inv_dy));
      keys_buf[i] = (static_cast<uint64_t>(static_cast<uint32_t>(gx)) << 32) |
                     static_cast<uint64_t>(static_cast<uint32_t>(gy));
    }
  } else {
    // Random planar regular pointy-top hexagonal tiling (center-to-center spacing s = dx)
    static constexpr double SQRT3     = 1.7320508075688772935;
    static constexpr double INV_SQRT3 = 0.5773502691896257645;
    static constexpr double TWO_OVER_SQRT3 = 1.1547005383792515290;
    const double s = dx;
    const double inv_s = 1.0 / s;
    const double ox = next_u01(rng) * s;
    const double oy = next_u01(rng) * (SQRT3 * s);
    for (size_t i = 0; i < no; ++i) {
      double px = (occ_x[i] - xmin - ox) * inv_s;
      double py = (occ_y[i] - ymin - oy) * inv_s;
      double qf = px - py * INV_SQRT3;
      double rf = py * TWO_OVER_SQRT3;
      double sf = -qf - rf;
      double rq = std::round(qf);
      double rr = std::round(rf);
      double rs = std::round(sf);
      double dq = std::abs(rq - qf);
      double dr = std::abs(rr - rf);
      double ds = std::abs(rs - sf);
      if (dq > dr && dq > ds) {
        rq = -rr - rs;
      } else if (dr > ds) {
        rr = -rq - rs;
      }
      int32_t qi = clamp_i32(rq);
      int32_t ri = clamp_i32(rr);
      keys_buf[i] = (static_cast<uint64_t>(static_cast<uint32_t>(qi)) << 32) |
                     static_cast<uint64_t>(static_cast<uint32_t>(ri));
    }
  }
  out_gb.build_from_keys(keys_buf, no, order_buf);
}

static inline bool quantize_3row_colswap_rows(uint8_t* bin_all,
                                              double* val_all,
                                              double* logq_all,
                                              const size_t r[3],
                                              int S,
                                              Xoshiro256MP& rng) noexcept {
  if (S < 2) return false;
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
    bool changed = false;
    for (int k = 0; k < 3; ++k) {
      size_t idx1 = r[k] * static_cast<size_t>(S) + static_cast<size_t>(c1);
      size_t idx2 = r[k] * static_cast<size_t>(S) + static_cast<size_t>(c2);
      if (bin_all[idx1] != bin_all[idx2] || val_all[idx1] != val_all[idx2]) changed = true;
      std::swap(bin_all[idx1], bin_all[idx2]);
      std::swap(val_all[idx1], val_all[idx2]);
      if (logq_all != nullptr) std::swap(logq_all[idx1], logq_all[idx2]);
    }
    return changed;
  }
  return false;
}

static inline void validate_bits_mp(const RawVector& bits_raw, size_t n_rows, int n_sp, const char* fn) {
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

// Exact R stats::quantile(x, p, type = 7, na.rm = TRUE) on pre-sorted finite vector
static inline double r_quantile_type7(const std::vector<double>& sv, double p) noexcept {
  const size_t n = sv.size();
  if (n == 0) return NA_REAL;
  if (n == 1) return sv[0];
  double h = p * static_cast<double>(n - 1);
  size_t lo = static_cast<size_t>(std::floor(h));
  size_t hi = static_cast<size_t>(std::ceil(h));
  if (hi >= n) hi = n - 1;
  double frac = h - static_cast<double>(lo);
  return sv[lo] + frac * (sv[hi] - sv[lo]);
}

// Open-addressed hash table mapping W-word tip bitsets -> unique clade IDs [0..U-1]
struct CladeBitsetTable {
  size_t W = 1;
  size_t U = 0;
  std::vector<uint64_t> keys;   // U * W words
  std::vector<int32_t>  table;  // power-of-2 open-addressed slots

  explicit CladeBitsetTable(size_t n_words, size_t init_cap = 256)
      : W(std::max<size_t>(1, n_words)), U(0) {
    size_t cap = 64;
    while (cap < init_cap) cap <<= 1;
    table.assign(cap, -1);
    keys.reserve(cap * W / 2);
  }

  static inline uint64_t hash_key(const uint64_t* p, size_t n_words) noexcept {
    uint64_t h = 14695981039346656037ULL;
    for (size_t w = 0; w < n_words; ++w) {
      uint64_t v = p[w];
      v ^= v >> 30; v *= 0xBF58476D1CE4E5B9ULL;
      v ^= v >> 27; v *= 0x94D049BB133111EBULL;
      h ^= v; h *= 1099511628211ULL;
    }
    return h;
  }

  inline bool eq_key(int32_t uid, const uint64_t* p) const noexcept {
    const uint64_t* q = keys.data() + static_cast<size_t>(uid) * W;
    for (size_t w = 0; w < W; ++w) {
      if (q[w] != p[w]) return false;
    }
    return true;
  }

  void rehash(size_t new_cap) {
    table.assign(new_cap, -1);
    const size_t mask = new_cap - 1ULL;
    for (size_t uid = 0; uid < U; ++uid) {
      const uint64_t* k = keys.data() + uid * W;
      size_t pos = static_cast<size_t>(hash_key(k, W)) & mask;
      while (table[pos] >= 0) pos = (pos + 1ULL) & mask;
      table[pos] = static_cast<int32_t>(uid);
    }
  }

  // Returns {uid, inserted_new}
  std::pair<int32_t, bool> find_or_insert(const uint64_t* key) {
    if ((U + 1ULL) * 2ULL >= table.size()) {
      rehash(table.size() << 1);
    }
    const size_t mask = table.size() - 1ULL;
    size_t pos = static_cast<size_t>(hash_key(key, W)) & mask;
    for (;;) {
      int32_t uid = table[pos];
      if (uid < 0) {
        int32_t nid = static_cast<int32_t>(U++);
        table[pos] = nid;
        for (size_t w = 0; w < W; ++w) keys.push_back(key[w]);
        return {nid, true};
      }
      if (eq_key(uid, key)) {
        return {uid, false};
      }
      pos = (pos + 1ULL) & mask;
    }
  }
};

struct TreeEdgeRef {
  std::vector<int32_t> clade_id;
  std::vector<double>  lo;
  std::vector<double>  la;
  bool                 la_is_const = false;
  std::vector<double>  la_rep_sum; // exact sequential repeated-add table S[k] = S[k-1] + la[0] (A15/CL-08)
};

struct UniqueCladeDAG {
  int n_sp = 0;
  size_t W = 1;
  size_t U = 0;
  size_t total_edges = 0;
  // DAG CSR for clades [0..U-1]: clades 0..n_sp-1 are singleton tips (empty children)
  // For u >= n_sp, every child ID in dag_ch[dag_off[u]..dag_off[u+1]) is strictly < u
  std::vector<size_t>  dag_off;
  std::vector<int32_t> dag_ch;
  std::vector<uint8_t> clade_used;
  std::vector<TreeEdgeRef> trees;
};

// Build global topologically sorted unique-clade DAG from M rooted trees
static UniqueCladeDAG build_unique_clade_dag(
    int n_sp,
    const List& trees_tip_to_sp0,
    const List& trees_po_parent0,
    const List& trees_po_child0,
    const List& trees_edge_child0,
    const IntegerVector& trees_n_nodes,
    const List& trees_edge_len_obs,
    const List& trees_edge_len_alt,
    const char* fn_name) {
  const int M = trees_n_nodes.size();
  if (M <= 0) stop("`multiPhylo` must contain at least 1 tree in `%s`.", fn_name);
  if (trees_tip_to_sp0.size() != M || trees_po_parent0.size() != M ||
      trees_po_child0.size() != M || trees_edge_child0.size() != M ||
      trees_edge_len_obs.size() != M || trees_edge_len_alt.size() != M) {
    stop("Tree list lengths must match `length(trees_n_nodes)` in `%s`.", fn_name);
  }

  UniqueCladeDAG dag;
  dag.n_sp = n_sp;
  dag.W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;
  dag.trees.resize(static_cast<size_t>(M));

  CladeBitsetTable tab(dag.W, static_cast<size_t>(n_sp) * 4ULL + 64ULL);
  dag.dag_off.assign(static_cast<size_t>(n_sp) + 1ULL, 0ULL);
  dag.clade_used.assign(static_cast<size_t>(n_sp), 0u);

  // Seed singleton species clades 0..n_sp-1
  std::vector<uint64_t> tmp_key(dag.W, 0ULL);
  for (int s = 0; s < n_sp; ++s) {
    std::fill(tmp_key.begin(), tmp_key.end(), 0ULL);
    tmp_key[static_cast<size_t>(s >> 6)] = (1ULL << (s & 63));
    auto ins = tab.find_or_insert(tmp_key.data());
    if (ins.first != s) stop("Internal singleton clade ID mismatch in `%s`.", fn_name);
  }

  std::vector<uint64_t> node_bits;
  std::vector<int32_t>  node_cid;
  std::vector<uint8_t>  is_edge_child;
  std::vector<int>      rem_deg;
  std::vector<int>      parent_of;
  std::vector<std::vector<int>> children_of;
  std::vector<int>      ready_q;
  std::vector<int32_t>  ch_cids;

  for (int m = 0; m < M; ++m) {
    IntegerVector t2sp_v = as<IntegerVector>(trees_tip_to_sp0[m]);
    IntegerVector pop_v  = as<IntegerVector>(trees_po_parent0[m]);
    IntegerVector poc_v  = as<IntegerVector>(trees_po_child0[m]);
    IntegerVector ech_v  = as<IntegerVector>(trees_edge_child0[m]);
    NumericVector lo_v   = as<NumericVector>(trees_edge_len_obs[m]);
    NumericVector la_v   = as<NumericVector>(trees_edge_len_alt[m]);

    const int n_nodes = trees_n_nodes[m];
    const int n_tips  = t2sp_v.size();
    const size_t n_po = static_cast<size_t>(pop_v.size());
    const size_t ne   = static_cast<size_t>(ech_v.size());

    if (n_nodes <= 0 || n_tips <= 0 || n_tips > n_nodes ||
        static_cast<size_t>(poc_v.size()) != n_po ||
        static_cast<size_t>(lo_v.size()) != ne ||
        static_cast<size_t>(la_v.size()) != ne) {
      stop("Malformed tree structure at index %d in `%s`.", m + 1, fn_name);
    }

    const int* t2sp = INTEGER(t2sp_v);
    const int* pop  = INTEGER(pop_v);
    const int* poc  = INTEGER(poc_v);
    const int* ech  = INTEGER(ech_v);
    const double* lo = REAL(lo_v);
    const double* la = REAL(la_v);

    node_bits.assign(static_cast<size_t>(n_nodes) * dag.W, 0ULL);
    node_cid.assign(static_cast<size_t>(n_nodes), -1);
    is_edge_child.assign(static_cast<size_t>(n_nodes), 0u);
    rem_deg.assign(static_cast<size_t>(n_nodes), 0);
    parent_of.assign(static_cast<size_t>(n_nodes), -1);
    children_of.assign(static_cast<size_t>(n_nodes), std::vector<int>());

    for (size_t e = 0; e < ne; ++e) {
      int ch = ech[e];
      if (ch < 0 || ch >= n_nodes) {
        stop("Out-of-range edge child node at tree %d in `%s`.", m + 1, fn_name);
      }
      is_edge_child[static_cast<size_t>(ch)] = 1u;
    }

    for (int t = 0; t < n_tips; ++t) {
      int sp = t2sp[t];
      if (sp < 0 || sp >= n_sp) {
        stop("Out-of-range tip-to-species mapping at tree %d in `%s`.", m + 1, fn_name);
      }
      node_bits[static_cast<size_t>(t) * dag.W + static_cast<size_t>(sp >> 6)] |= (1ULL << (sp & 63));
      node_cid[static_cast<size_t>(t)] = static_cast<int32_t>(sp);
    }

    for (size_t r = 0; r < n_po; ++r) {
      int p  = pop[r];
      int ch = poc[r];
      if (p < 0 || p >= n_nodes || ch < 0 || ch >= n_nodes) {
        stop("Out-of-range postorder edge at tree %d in `%s`.", m + 1, fn_name);
      }
      children_of[static_cast<size_t>(p)].push_back(ch);
      parent_of[static_cast<size_t>(ch)] = p;
      rem_deg[static_cast<size_t>(p)] += 1;
    }

    // Bottom-up Kahn topological traversal guarantees every child is hashed before its parent
    ready_q.clear();
    ready_q.reserve(static_cast<size_t>(n_nodes));
    for (int nd = 0; nd < n_nodes; ++nd) {
      if (rem_deg[static_cast<size_t>(nd)] == 0) ready_q.push_back(nd);
    }

    for (size_t qi = 0; qi < ready_q.size(); ++qi) {
      int nd = ready_q[qi];
      if (nd >= n_tips) {
        uint64_t* dst = node_bits.data() + static_cast<size_t>(nd) * dag.W;
        ch_cids.clear();
        for (int ch : children_of[static_cast<size_t>(nd)]) {
          const uint64_t* src = node_bits.data() + static_cast<size_t>(ch) * dag.W;
          for (size_t w = 0; w < dag.W; ++w) dst[w] |= src[w];
          if (node_cid[static_cast<size_t>(ch)] >= 0) {
            ch_cids.push_back(node_cid[static_cast<size_t>(ch)]);
          }
        }
        // Only register internal nodes that are referenced as an edge child (skips unused root)
        // Preserve postorder child appearance order (dedup in-place) for 0-ULP prob_union parity
        if (is_edge_child[static_cast<size_t>(nd)] && !ch_cids.empty()) {
          size_t out_n = 0;
          for (size_t a = 0; a < ch_cids.size(); ++a) {
            int32_t cand = ch_cids[a];
            bool dup = false;
            for (size_t b = 0; b < out_n; ++b) {
              if (ch_cids[b] == cand) { dup = true; break; }
            }
            if (!dup) ch_cids[out_n++] = cand;
          }
          ch_cids.resize(out_n);
          if (ch_cids.size() == 1ULL) {
            node_cid[static_cast<size_t>(nd)] = ch_cids[0];
          } else {
            auto ins = tab.find_or_insert(dst);
            node_cid[static_cast<size_t>(nd)] = ins.first;
            if (ins.second) {
              for (int32_t cid : ch_cids) dag.dag_ch.push_back(cid);
              dag.dag_off.push_back(dag.dag_ch.size());
              dag.clade_used.push_back(0u);
            }
          }
        }
      }
      int p = parent_of[static_cast<size_t>(nd)];
      if (p >= 0) {
        if (--rem_deg[static_cast<size_t>(p)] == 0) {
          ready_q.push_back(p);
        }
      }
    }

    auto& tref = dag.trees[static_cast<size_t>(m)];
    tref.clade_id.resize(ne);
    tref.lo.assign(lo, lo + ne);
    tref.la.assign(la, la + ne);
    tref.la_is_const = (ne > 0 && std::isfinite(la[0]) && la[0] > 0.0);
    for (size_t e = 1; e < ne && tref.la_is_const; ++e) {
      if (la[e] != la[0]) tref.la_is_const = false;
    }
    if (tref.la_is_const) {
      tref.la_rep_sum.assign(ne + 1ULL, 0.0);
      for (size_t k = 1; k <= ne; ++k) {
        tref.la_rep_sum[k] = tref.la_rep_sum[k - 1ULL] + la[0];
      }
    } else {
      tref.la_rep_sum.clear();
    }
    for (size_t e = 0; e < ne; ++e) {
      int32_t cid = node_cid[static_cast<size_t>(ech[e])];
      if (cid < 0) {
        stop("Unresolved clade ID at tree %d edge %d in `%s`.", m + 1, static_cast<int>(e + 1), fn_name);
      }
      tref.clade_id[e] = cid;
      dag.clade_used[static_cast<size_t>(cid)] = 1u;
    }
    dag.total_edges += ne;
  }

  dag.U = tab.U;
  return dag;
}

// Compute 64-cell block masks for all U unique clades from transposed species masks
static FB_ALWAYS_INLINE void eval_dag_block_64(const UniqueCladeDAG& dag,
                                     const uint64_t* sp_mask,
                                     uint64_t full_m,
                                     uint64_t* bm) noexcept {
  const int S = dag.n_sp;
  const size_t U = dag.U;
  if (sp_mask != bm) {
    for (int s = 0; s < S; ++s) {
      bm[static_cast<size_t>(s)] = sp_mask[static_cast<size_t>(s)] & full_m;
    }
  }
  const size_t* off = dag.dag_off.data();
  const int32_t* ch = dag.dag_ch.data();
  for (size_t u = static_cast<size_t>(S); u < U; ++u) {
    const size_t k0 = off[u];
    const size_t k1 = off[u + 1];
    uint64_t m;
    if (k1 - k0 == 2ULL) {
      m = bm[static_cast<size_t>(ch[k0])] | bm[static_cast<size_t>(ch[k0 + 1ULL])];
    } else {
      m = 0ULL;
      for (size_t k = k0; k < k1; ++k) {
        m |= bm[static_cast<size_t>(ch[k])];
      }
    }
    bm[u] = m;
  }
}

// Direct-into-bm transpose + bifurcating fast-path DAG + active non-zero clade list!
// transpose_block_64 already zero-fills padding bits [len..63], so terminal masks
// bm[0..S-1] require zero extra copy and zero `& full_m` masking.
static FB_ALWAYS_INLINE size_t eval_dag_block_64_active(const UniqueCladeDAG& dag,
                                              const uint64_t* mat,
                                              size_t i0,
                                              size_t len,
                                              uint64_t* bm,
                                              uint32_t* active_clades) noexcept {
  const int S = dag.n_sp;
  const size_t U = dag.U;
  transpose_block_64(mat, i0, len, dag.W, S, bm);
  size_t n_act = 0ULL;
  for (int s = 0; s < S; ++s) {
    if (bm[static_cast<size_t>(s)] != 0ULL) {
      active_clades[n_act++] = static_cast<uint32_t>(s);
    }
  }
  const size_t* off = dag.dag_off.data();
  const int32_t* ch = dag.dag_ch.data();
  for (size_t u = static_cast<size_t>(S); u < U; ++u) {
    const size_t k0 = off[u];
    const size_t k1 = off[u + 1];
    uint64_t m;
    if (k1 - k0 == 2ULL) {
      m = bm[static_cast<size_t>(ch[k0])] | bm[static_cast<size_t>(ch[k0 + 1ULL])];
    } else {
      m = 0ULL;
      for (size_t k = k0; k < k1; ++k) {
        m |= bm[static_cast<size_t>(ch[k])];
      }
    }
    bm[u] = m;
    if (m != 0ULL) {
      active_clades[n_act++] = static_cast<uint32_t>(u);
    }
  }
  return n_act;
}

// Pass-local inverted CSR mapping clade u -> all (dm, edge_idx) across trees [m0, m1)
// Allows sparse blocks to activate only occurring edges and iterate them via ctz64
// in STRICT ascending original edge order e (handling repeated clade IDs, 0.0 ULP exact!).
struct PassCladeEdgeCSR {
  size_t bm_cnt = 0;
  size_t max_We = 1;
  std::vector<size_t> off;
  std::vector<uint32_t> dm_arr;
  std::vector<uint32_t> e_arr;
  std::vector<size_t> tree_We;

  void build(const UniqueCladeDAG& dag, size_t m0, size_t bm_c) {
    bm_cnt = bm_c;
    const size_t U = dag.U;
    off.assign(U + 1ULL, 0ULL);
    tree_We.resize(bm_cnt);
    max_We = 1ULL;
    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const auto& tr = dag.trees[m0 + dm];
      const size_t ne = tr.clade_id.size();
      const size_t we = (ne + 63ULL) / 64ULL;
      tree_We[dm] = we;
      if (we > max_We) max_We = we;
      for (size_t e = 0; e < ne; ++e) {
        off[static_cast<size_t>(tr.clade_id[e]) + 1ULL] += 1ULL;
      }
    }
    for (size_t u = 0; u < U; ++u) off[u + 1ULL] += off[u];
    dm_arr.resize(off[U]);
    e_arr.resize(off[U]);
    std::vector<size_t> cur = off;
    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const auto& tr = dag.trees[m0 + dm];
      const size_t ne = tr.clade_id.size();
      for (size_t e = 0; e < ne; ++e) {
        size_t pos = cur[static_cast<size_t>(tr.clade_id[e])]++;
        dm_arr[pos] = static_cast<uint32_t>(dm);
        e_arr[pos]  = static_cast<uint32_t>(e);
      }
    }
  }
};

// Pass 1 across all 64-cell blocks: compute cl_rng[0..U-1] ONCE using active non-zero clades
static FB_ALWAYS_INLINE void eval_clade_ranges_64(const UniqueCladeDAG& dag,
                                        const uint64_t* mat,
                                        size_t no,
                                        const double* av,
                                        bool uniform_area,
                                        double area0,
                                        bool include_rpd,
                                        bool cache_blocks,
                                        std::vector<uint64_t>& block_cmasks,
                                        std::vector<uint32_t>& active_buf,
                                        std::vector<size_t>& active_off,
                                        std::vector<double>& cl_rng,
                                        std::vector<double>& inv_cl_rng) {
  const size_t n_blocks = (no + 63ULL) / 64ULL;
  const size_t U = dag.U;
  cl_rng.assign(U, 0.0);
  if (cache_blocks) {
    active_buf.clear();
    active_off.resize(n_blocks + 1ULL);
    active_off[0] = 0ULL;
  } else {
    if (active_buf.size() < U) active_buf.resize(U);
  }

  std::vector<uint32_t> blk_act_tmp;
  if (cache_blocks) blk_act_tmp.resize(U);

  for (size_t b = 0; b < n_blocks; ++b) {
    const size_t i0  = b * 64ULL;
    const size_t len = std::min<size_t>(64ULL, no - i0);
    uint64_t* bm = cache_blocks ? (block_cmasks.data() + b * U) : block_cmasks.data();
    uint32_t* act_ptr = cache_blocks ? blk_act_tmp.data() : active_buf.data();
    const size_t n_act = eval_dag_block_64_active(dag, mat, i0, len, bm, act_ptr);
    if (cache_blocks) {
      active_buf.insert(active_buf.end(), act_ptr, act_ptr + n_act);
      active_off[b + 1ULL] = active_buf.size();
    }

    if (!include_rpd && uniform_area) {
      for (size_t a = 0; a < n_act; ++a) {
        const size_t u = static_cast<size_t>(act_ptr[a]);
        cl_rng[u] += static_cast<double>(popcnt64(bm[u])) * area0;
      }
    } else if (!include_rpd) {
      for (size_t a = 0; a < n_act; ++a) {
        const size_t u = static_cast<size_t>(act_ptr[a]);
        uint64_t m = bm[u];
        double ar = 0.0;
        while (m) {
          ar += av[i0 + static_cast<size_t>(ctz64(m))];
          m &= (m - 1ULL);
        }
        cl_rng[u] += ar;
      }
    } else {
      for (size_t a = 0; a < n_act; ++a) {
        const size_t u = static_cast<size_t>(act_ptr[a]);
        uint64_t m = bm[u];
        while (m) {
          cl_rng[u] += av[i0 + static_cast<size_t>(ctz64(m))];
          m &= (m - 1ULL);
        }
      }
    }
  }

  inv_cl_rng.resize(U);
  for (size_t u = 0; u < U; ++u) {
    inv_cl_rng[u] = (cl_rng[u] > 0.0) ? (1.0 / cl_rng[u]) : 0.0;
  }
}

// L1-hot 64-cell block accumulation for a single tree (bit-identical to v3/v4 single-tree loops)
static FB_ALWAYS_INLINE void accum_tree_block_no_rpd_64(const TreeEdgeRef& tr,
                                              const double* w_o,
                                              const double* w_a,
                                              const uint64_t* bm,
                                              const uint64_t* active_ew_opt,
                                              size_t tree_we,
                                              size_t len,
                                              double peo64[64],
                                              double pea64[64]) noexcept {
  const uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
  const int half_len = static_cast<int>(len >> 1);
  double po64[64], pa64[64];
  std::memset(po64, 0, len * sizeof(double));
  std::memset(pa64, 0, len * sizeof(double));
  double wo_all = 0.0, wa_all = 0.0;

  const size_t ne = tr.clade_id.size();
  const int32_t* cids = tr.clade_id.data();
  if (active_ew_opt != nullptr) {
    for (size_t w = 0; w < tree_we; ++w) {
      uint64_t ew = active_ew_opt[w];
      const size_t e_base = w << 6;
      while (ew) {
        const size_t e = e_base + static_cast<size_t>(ctz64(ew));
        ew &= (ew - 1ULL);
        uint64_t m = bm[static_cast<size_t>(cids[e])];
        double weo = w_o[e], wea = w_a[e];
        if (m == full_m) {
          wo_all += weo;
          wa_all += wea;
        } else if (popcnt64(m) > half_len) {
          wo_all += weo;
          wa_all += wea;
          uint64_t um = (~m) & full_m;
          while (um) {
            int bit = ctz64(um);
            po64[bit] -= weo;
            pa64[bit] -= wea;
            um &= (um - 1ULL);
          }
        } else {
          uint64_t u = m;
          while (u) {
            int bit = ctz64(u);
            po64[bit] += weo;
            pa64[bit] += wea;
            u &= (u - 1ULL);
          }
        }
      }
    }
  } else {
    for (size_t e = 0; e < ne; ++e) {
      uint64_t m = bm[static_cast<size_t>(cids[e])];
      if (!m) continue;
      double weo = w_o[e], wea = w_a[e];
      if (m == full_m) {
        wo_all += weo;
        wa_all += wea;
      } else if (popcnt64(m) > half_len) {
        wo_all += weo;
        wa_all += wea;
        uint64_t um = (~m) & full_m;
        while (um) {
          int bit = ctz64(um);
          po64[bit] -= weo;
          pa64[bit] -= wea;
          um &= (um - 1ULL);
        }
      } else {
        uint64_t u = m;
        while (u) {
          int bit = ctz64(u);
          po64[bit] += weo;
          pa64[bit] += wea;
          u &= (u - 1ULL);
        }
      }
    }
  }
  for (size_t k = 0; k < len; ++k) {
    peo64[k] = wo_all + po64[k];
    pea64[k] = wa_all + pa64[k];
  }
}

static FB_ALWAYS_INLINE void accum_tree_block_rpd_64(const TreeEdgeRef& tr,
                                           const double* w_o,
                                           const double* w_a,
                                           const uint64_t* bm,
                                           const uint64_t* active_ew_opt,
                                           size_t tree_we,
                                           size_t len,
                                           double peo64[64],
                                           double pea64[64],
                                           double pdo64[64],
                                           double pda64[64]) noexcept {
  std::memset(peo64, 0, len * sizeof(double));
  std::memset(pea64, 0, len * sizeof(double));
  std::memset(pdo64, 0, len * sizeof(double));

  const size_t ne = tr.clade_id.size();
  const int32_t* cids = tr.clade_id.data();
  const double* lo = tr.lo.data();
  const double* la = tr.la.data();
  if (tr.la_is_const) {
    uint32_t cnt64[64];
    std::memset(cnt64, 0, len * sizeof(uint32_t));
    const double* rep_sum = tr.la_rep_sum.data();
    if (active_ew_opt != nullptr) {
      for (size_t w = 0; w < tree_we; ++w) {
        uint64_t ew = active_ew_opt[w];
        const size_t e_base = w << 6;
        while (ew) {
          const size_t e = e_base + static_cast<size_t>(ctz64(ew));
          ew &= (ew - 1ULL);
          uint64_t m = bm[static_cast<size_t>(cids[e])];
          double wo = w_o[e], wa = w_a[e], elo = lo[e];
          while (m) {
            int bit = ctz64(m);
            peo64[bit] += wo;
            pea64[bit] += wa;
            pdo64[bit] += elo;
            cnt64[bit] += 1u;
            m &= (m - 1ULL);
          }
        }
      }
    } else {
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = bm[static_cast<size_t>(cids[e])];
        if (!m) continue;
        double wo = w_o[e], wa = w_a[e], elo = lo[e];
        while (m) {
          int bit = ctz64(m);
          peo64[bit] += wo;
          pea64[bit] += wa;
          pdo64[bit] += elo;
          cnt64[bit] += 1u;
          m &= (m - 1ULL);
        }
      }
    }
    for (size_t k = 0; k < len; ++k) pda64[k] = rep_sum[cnt64[k]];
  } else {
    std::memset(pda64, 0, len * sizeof(double));
    if (active_ew_opt != nullptr) {
      for (size_t w = 0; w < tree_we; ++w) {
        uint64_t ew = active_ew_opt[w];
        const size_t e_base = w << 6;
        while (ew) {
          const size_t e = e_base + static_cast<size_t>(ctz64(ew));
          ew &= (ew - 1ULL);
          uint64_t m = bm[static_cast<size_t>(cids[e])];
          double wo = w_o[e], wa = w_a[e], elo = lo[e], ela = la[e];
          while (m) {
            int bit = ctz64(m);
            peo64[bit] += wo;
            pea64[bit] += wa;
            pdo64[bit] += elo;
            pda64[bit] += ela;
            m &= (m - 1ULL);
          }
        }
      }
    } else {
      for (size_t e = 0; e < ne; ++e) {
        uint64_t m = bm[static_cast<size_t>(cids[e])];
        if (!m) continue;
        double wo = w_o[e], wa = w_a[e], elo = lo[e], ela = la[e];
        while (m) {
          int bit = ctz64(m);
          peo64[bit] += wo;
          pea64[bit] += wa;
          pdo64[bit] += elo;
          pda64[bit] += ela;
          m &= (m - 1ULL);
        }
      }
    }
  }
}

static inline void accum_tree_block_no_rpd(const TreeEdgeRef& tr,
                                           const double* w_o,
                                           const double* w_a,
                                           const uint64_t* bm,
                                           size_t i0,
                                           size_t len,
                                           double* pe_o,
                                           double* pe_a) noexcept {
  accum_tree_block_no_rpd_64(tr, w_o, w_a, bm, nullptr, 0ULL, len, pe_o + i0, pe_a + i0);
}

static inline void accum_tree_block_rpd(const TreeEdgeRef& tr,
                                        const double* w_o,
                                        const double* w_a,
                                        const uint64_t* bm,
                                        size_t i0,
                                        size_t len,
                                        double* pe_o,
                                        double* pe_a,
                                        double* pd_o,
                                        double* pd_a) noexcept {
  accum_tree_block_rpd_64(tr, w_o, w_a, bm, nullptr, 0ULL, len,
                          pe_o + i0, pe_a + i0, pd_o + i0, pd_a + i0);
}

// Whole-kernel scalar vs AVX2+POPCNT worker for binary multiPhylo CANAPE chains
template <int SimdTag, typename CounterT>
static FB_ALWAYS_INLINE void canape_mp_chain_impl(
    int c, int my_r, int rep_base,
    const UniqueCladeDAG& dag,
    const PassCladeEdgeCSR& pass_csr,
    size_t m0, size_t bm_cnt,
    const uint64_t* orig_bits, size_t no, int n_sp, size_t W, size_t n_blocks,
    const double* av, bool uniform_area, double area0,
    bool include_rpd, bool cache_blocks,
    int burnin_trades, int thin_trades, int seed,
    int group_mode, const GroupBuckets* static_gb,
    const double* ox_ptr, const double* oy_ptr,
    double tile_xmin, double tile_ymin, double tile_dx, double tile_dy,
    const double* pass_obs_peo, const double* pass_obs_pea, const double* pass_obs_rpe,
    const double* pass_obs_pdo, const double* pass_obs_rpd,
    CounterT* glob_cnt, std::array<std::mutex, 64>* blk_locks_opt,
    uint64_t* ch_attempted_c, uint64_t* ch_effective_c, uint8_t* my_moved) {
  if (my_r <= 0) return;
  const size_t U = dag.U;
  const size_t n_cnt = include_rpd ? 8ULL : 4ULL;
  const bool rec_diag = (my_moved != nullptr);

  std::vector<uint64_t> cur(no * W);
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(n_sp));
  std::vector<uint64_t> tile_keys_buf;
  std::vector<std::pair<uint64_t, uint32_t>> tile_ord_buf;
  GroupBuckets rep_gb;

  std::vector<uint64_t> block_cmasks(cache_blocks ? (n_blocks * U) : U);
  std::vector<uint32_t> active_buf;
  std::vector<size_t> active_off;
  if (cache_blocks) {
    active_buf.reserve(std::min<size_t>(n_blocks * U, static_cast<size_t>(65536)));
  } else {
    active_buf.resize(U);
  }
  std::vector<double> cl_rng(U), inv_cl_rng(U);

  std::vector<std::vector<double>> w_o_all(bm_cnt), w_a_all(bm_cnt);
  for (size_t dm = 0; dm < bm_cnt; ++dm) {
    const size_t ne = dag.trees[m0 + dm].clade_id.size();
    w_o_all[dm].resize(ne);
    w_a_all[dm].resize(ne);
  }
  std::vector<uint64_t> tree_edge_bits(bm_cnt * pass_csr.max_We, 0ULL);
  std::vector<uint8_t>  tree_has_any(bm_cnt, 0u);
  std::vector<uint64_t> blk_masks(bm_cnt * n_cnt, 0ULL);

  Xoshiro256MP rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(c + 1) * 1000003ULL);
  if (group_mode <= 1) {
    std::memcpy(cur.data(), orig_bits, no * W * sizeof(uint64_t));
  }

  auto do_trades = [&](int n_tr, const GroupBuckets* gb_ptr, Xoshiro256MP& r_gen) {
    if (no < 2ULL || n_tr <= 0) return;
    if (gb_ptr == nullptr) {
      for (int t = 0; t < n_tr; ++t) {
        size_t r1 = static_cast<size_t>(r_gen.next_below(static_cast<uint64_t>(no)));
        size_t r2 = static_cast<size_t>(r_gen.next_below(static_cast<uint64_t>(no - 1ULL)));
        if (r2 >= r1) ++r2;
        if (rec_diag) *ch_attempted_c += 1ULL;
        if (curveball_trade_pair(cur.data() + r1 * W, cur.data() + r2 * W, W, r_gen, pool) && rec_diag) {
          *ch_effective_c += 1ULL;
          my_moved[r1] = 1u;
          my_moved[r2] = 1u;
        }
      }
    } else {
      if (gb_ptr->total_pairs == 0ULL) return;
      for (int t = 0; t < n_tr; ++t) {
        size_t r1 = 0ULL, r2 = 0ULL;
        if (!gb_ptr->pick_pair(r_gen, r1, r2)) break;
        if (rec_diag) *ch_attempted_c += 1ULL;
        if (curveball_trade_pair(cur.data() + r1 * W, cur.data() + r2 * W, W, r_gen, pool) && rec_diag) {
          *ch_effective_c += 1ULL;
          my_moved[r1] = 1u;
          my_moved[r2] = 1u;
        }
      }
    }
  };

  if (group_mode == 0) {
    do_trades(burnin_trades, nullptr, rng);
  } else if (group_mode == 1) {
    do_trades(burnin_trades, static_gb, rng);
  }

  double peo64[64], pea64[64], pdo64[64], pda64[64];

  for (int r = 0; r < my_r; ++r) {
    if (group_mode == 0) {
      if (r > 0) do_trades(thin_trades, nullptr, rng);
    } else if (group_mode == 1) {
      if (r > 0) do_trades(thin_trades, static_gb, rng);
    } else {
      const int g_rep = rep_base + r;
      Xoshiro256MP rep_rng(
        static_cast<uint64_t>(seed) + static_cast<uint64_t>(g_rep + 1) * 2654435761ULL
      );
      std::memcpy(cur.data(), orig_bits, no * W * sizeof(uint64_t));
      build_random_tile_buckets(
        group_mode, ox_ptr, oy_ptr, no, tile_xmin, tile_ymin, tile_dx, tile_dy,
        rep_rng, tile_keys_buf, tile_ord_buf, rep_gb
      );
      do_trades(burnin_trades, &rep_gb, rep_rng);
    }

    // Pass 1: Shared transpose + DAG + active clade ranges ONCE per draw
    eval_clade_ranges_64(dag, cur.data(), no, av, uniform_area, area0,
                         include_rpd, cache_blocks, block_cmasks,
                         active_buf, active_off, cl_rng, inv_cl_rng);

    // Precompute edge weights once for all bm_cnt trees in this pass
    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const auto& tr = dag.trees[m0 + dm];
      const size_t ne = tr.clade_id.size();
      double* wo = w_o_all[dm].data();
      double* wa = w_a_all[dm].data();
      const int32_t* cids = tr.clade_id.data();
      const double* lo = tr.lo.data();
      const double* la = tr.la.data();
      for (size_t e = 0; e < ne; ++e) {
        double inv = inv_cl_rng[static_cast<size_t>(cids[e])];
        wo[e] = lo[e] * inv;
        wa[e] = la[e] * inv;
      }
    }

    // Pass 2: Fused 64-cell block loop across ALL bm_cnt trees in L1 registers -> bitmask commit
    const size_t max_we = pass_csr.max_We;
    const size_t* csr_off = pass_csr.off.data();
    const uint32_t* csr_dm = pass_csr.dm_arr.data();
    const uint32_t* csr_e  = pass_csr.e_arr.data();

    for (size_t b = 0; b < n_blocks; ++b) {
      const size_t i0  = b * 64ULL;
      const size_t len = std::min<size_t>(64ULL, no - i0);
      const uint64_t* bm;
      const uint32_t* act_ptr;
      size_t n_act;
      if (cache_blocks) {
        bm = block_cmasks.data() + b * U;
        act_ptr = active_buf.data() + active_off[b];
        n_act = active_off[b + 1ULL] - active_off[b];
      } else {
        n_act = eval_dag_block_64_active(dag, cur.data(), i0, len, block_cmasks.data(), active_buf.data());
        bm = block_cmasks.data();
        act_ptr = active_buf.data();
      }

      const bool use_sparse = (n_act * 4ULL < U);
      if (use_sparse) {
        std::memset(tree_edge_bits.data(), 0, bm_cnt * max_we * sizeof(uint64_t));
        std::memset(tree_has_any.data(), 0, bm_cnt * sizeof(uint8_t));
        for (size_t a = 0; a < n_act; ++a) {
          const size_t u = static_cast<size_t>(act_ptr[a]);
          const size_t p0 = csr_off[u];
          const size_t p1 = csr_off[u + 1ULL];
          for (size_t p = p0; p < p1; ++p) {
            const uint32_t dm = csr_dm[p];
            const uint32_t e  = csr_e[p];
            tree_edge_bits[static_cast<size_t>(dm) * max_we + static_cast<size_t>(e >> 6)] |= (1ULL << (e & 63u));
            tree_has_any[dm] = 1u;
          }
        }
      }

      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        const auto& tr = dag.trees[m0 + dm];
        const double* opo = pass_obs_peo + dm * no + i0;
        const double* opa = pass_obs_pea + dm * no + i0;
        const double* orp = pass_obs_rpe + dm * no + i0;
        uint64_t* dm_masks = blk_masks.data() + dm * n_cnt;

        if (use_sparse && !tree_has_any[dm]) {
          std::memset(peo64, 0, len * sizeof(double));
          std::memset(pea64, 0, len * sizeof(double));
          if (include_rpd) {
            std::memset(pdo64, 0, len * sizeof(double));
            std::memset(pda64, 0, len * sizeof(double));
          }
        } else {
          const uint64_t* aew = use_sparse ? (tree_edge_bits.data() + dm * max_we) : nullptr;
          const size_t twe = pass_csr.tree_We[dm];
          if (!include_rpd) {
            accum_tree_block_no_rpd_64(tr, w_o_all[dm].data(), w_a_all[dm].data(),
                                       bm, aew, twe, len, peo64, pea64);
          } else {
            accum_tree_block_rpd_64(tr, w_o_all[dm].data(), w_a_all[dm].data(),
                                    bm, aew, twe, len, peo64, pea64, pdo64, pda64);
          }
        }

        if (!include_rpd) {
          uint64_t m0_go = 0ULL, m1_ga = 0ULL, m2_gr = 0ULL, m3_lr = 0ULL;
          for (size_t k = 0; k < len; ++k) {
            const uint64_t bit = 1ULL << k;
            const double peo = peo64[k];
            const double pea = pea64[k];
            if (peo >= opo[k] - rel_tol(opo[k], peo)) m0_go |= bit;
            if (pea >= opa[k] - rel_tol(opa[k], pea)) m1_ga |= bit;
            if (std::isfinite(orp[k]) && pea > 0.0) {
              const double rpe = peo / pea;
              const double tr_tol = rel_tol(orp[k], rpe);
              if (rpe >= orp[k] - tr_tol) m2_gr |= bit;
              if (rpe <= orp[k] + tr_tol) m3_lr |= bit;
            }
          }
          dm_masks[0] = m0_go;
          dm_masks[1] = m1_ga;
          dm_masks[2] = m2_gr;
          dm_masks[3] = m3_lr;
        } else {
          const double* opdo = pass_obs_pdo + dm * no + i0;
          const double* orpd = pass_obs_rpd + dm * no + i0;
          uint64_t m0_go = 0ULL, m1_ga = 0ULL, m2_gr = 0ULL, m3_lr = 0ULL;
          uint64_t m4_gp = 0ULL, m5_lp = 0ULL, m6_gd = 0ULL, m7_ld = 0ULL;
          for (size_t k = 0; k < len; ++k) {
            const uint64_t bit = 1ULL << k;
            const double peo = peo64[k];
            const double pea = pea64[k];
            const double pdo = pdo64[k];
            const double pda = pda64[k];
            if (peo >= opo[k] - rel_tol(opo[k], peo)) m0_go |= bit;
            if (pea >= opa[k] - rel_tol(opa[k], pea)) m1_ga |= bit;
            if (std::isfinite(orp[k]) && pea > 0.0) {
              const double rpe = peo / pea;
              const double tr_tol = rel_tol(orp[k], rpe);
              if (rpe >= orp[k] - tr_tol) m2_gr |= bit;
              if (rpe <= orp[k] + tr_tol) m3_lr |= bit;
            }
            const double tpd = rel_tol(opdo[k], pdo);
            if (pdo >= opdo[k] - tpd) m4_gp |= bit;
            if (pdo <= opdo[k] + tpd) m5_lp |= bit;
            if (std::isfinite(orpd[k]) && pda > 0.0) {
              const double rpd = pdo / pda;
              const double trd = rel_tol(orpd[k], rpd);
              if (rpd >= orpd[k] - trd) m6_gd |= bit;
              if (rpd <= orpd[k] + trd) m7_ld |= bit;
            }
          }
          dm_masks[0] = m0_go;
          dm_masks[1] = m1_ga;
          dm_masks[2] = m2_gr;
          dm_masks[3] = m3_lr;
          dm_masks[4] = m4_gp;
          dm_masks[5] = m5_lp;
          dm_masks[6] = m6_gd;
          dm_masks[7] = m7_ld;
        }
      }

      // Commit block b's packed exceedance bitmasks into shared block-major glob_cnt
      // Layout: glob_cnt[((b * bm_cnt + dm) * n_cnt + ch_c) * 64 + k]
      CounterT* blk_dst = glob_cnt + (b * bm_cnt) * n_cnt * 64ULL;
      if (blk_locks_opt != nullptr) {
        std::lock_guard<std::mutex> lk((*blk_locks_opt)[b & 63ULL]);
        for (size_t q = 0; q < bm_cnt * n_cnt; ++q) {
          uint64_t u = blk_masks[q];
          CounterT* dst = blk_dst + q * 64ULL;
          while (u) {
            dst[static_cast<size_t>(ctz64(u))] += static_cast<CounterT>(1);
            u &= (u - 1ULL);
          }
        }
      } else {
        for (size_t q = 0; q < bm_cnt * n_cnt; ++q) {
          uint64_t u = blk_masks[q];
          CounterT* dst = blk_dst + q * 64ULL;
          while (u) {
            dst[static_cast<size_t>(ctz64(u))] += static_cast<CounterT>(1);
            u &= (u - 1ULL);
          }
        }
      }
    }
  }
}

template <typename CounterT>
static void canape_mp_chain_scalar(
    int c, int my_r, int rep_base,
    const UniqueCladeDAG& dag, const PassCladeEdgeCSR& pass_csr,
    size_t m0, size_t bm_cnt,
    const uint64_t* orig_bits, size_t no, int n_sp, size_t W, size_t n_blocks,
    const double* av, bool uniform_area, double area0,
    bool include_rpd, bool cache_blocks,
    int burnin_trades, int thin_trades, int seed,
    int group_mode, const GroupBuckets* static_gb,
    const double* ox_ptr, const double* oy_ptr,
    double tile_xmin, double tile_ymin, double tile_dx, double tile_dy,
    const double* pass_obs_peo, const double* pass_obs_pea, const double* pass_obs_rpe,
    const double* pass_obs_pdo, const double* pass_obs_rpd,
    CounterT* glob_cnt, std::array<std::mutex, 64>* blk_locks_opt,
    uint64_t* ch_attempted_c, uint64_t* ch_effective_c, uint8_t* my_moved) {
  canape_mp_chain_impl<0, CounterT>(
    c, my_r, rep_base, dag, pass_csr, m0, bm_cnt, orig_bits, no, n_sp, W, n_blocks,
    av, uniform_area, area0, include_rpd, cache_blocks, burnin_trades, thin_trades, seed,
    group_mode, static_gb, ox_ptr, oy_ptr, tile_xmin, tile_ymin, tile_dx, tile_dy,
    pass_obs_peo, pass_obs_pea, pass_obs_rpe, pass_obs_pdo, pass_obs_rpd,
    glob_cnt, blk_locks_opt, ch_attempted_c, ch_effective_c, my_moved);
}

#if FB_HAS_X86_RUNTIME_SIMD
template <typename CounterT>
FB_TARGET_AVX2_POPCNT
static void canape_mp_chain_avx2(
    int c, int my_r, int rep_base,
    const UniqueCladeDAG& dag, const PassCladeEdgeCSR& pass_csr,
    size_t m0, size_t bm_cnt,
    const uint64_t* orig_bits, size_t no, int n_sp, size_t W, size_t n_blocks,
    const double* av, bool uniform_area, double area0,
    bool include_rpd, bool cache_blocks,
    int burnin_trades, int thin_trades, int seed,
    int group_mode, const GroupBuckets* static_gb,
    const double* ox_ptr, const double* oy_ptr,
    double tile_xmin, double tile_ymin, double tile_dx, double tile_dy,
    const double* pass_obs_peo, const double* pass_obs_pea, const double* pass_obs_rpe,
    const double* pass_obs_pdo, const double* pass_obs_rpd,
    CounterT* glob_cnt, std::array<std::mutex, 64>* blk_locks_opt,
    uint64_t* ch_attempted_c, uint64_t* ch_effective_c, uint8_t* my_moved) {
  canape_mp_chain_impl<1, CounterT>(
    c, my_r, rep_base, dag, pass_csr, m0, bm_cnt, orig_bits, no, n_sp, W, n_blocks,
    av, uniform_area, area0, include_rpd, cache_blocks, burnin_trades, thin_trades, seed,
    group_mode, static_gb, ox_ptr, oy_ptr, tile_xmin, tile_ymin, tile_dx, tile_dy,
    pass_obs_peo, pass_obs_pea, pass_obs_rpe, pass_obs_pdo, pass_obs_rpd,
    glob_cnt, blk_locks_opt, ch_attempted_c, ch_effective_c, my_moved);
}
#endif

} // namespace fbmp

// ============================================================================
// Binary multiPhylo CANAPE with Level 1 (Shared Curveball + Transpose)
// + Level 2 (Global Unique-Clade DAG) + Tree-Blocked Bounded-RAM Streaming
// ============================================================================
// [[Rcpp::export(rng = false)]]
List canape_multiphylo_v5_cpp(RawVector occ_bits_raw,
                              int n_occ,
                              int n_sp,
                              NumericVector area_occ,
                              List trees_tip_to_sp0,
                              List trees_po_parent0,
                              List trees_po_child0,
                              List trees_edge_child0,
                              IntegerVector trees_n_nodes,
                              List trees_edge_len_obs,
                              List trees_edge_len_alt,
                              bool include_rpd = false,
                              int n_rand = 999,
                              int burnin_trades = 1000,
                              int thin_trades = 100,
                              int n_chains = 8,
                              double alpha = 0.05,
                              double alpha_super = 0.01,
                              bool return_per_tree = false,
                              int tree_block = 32,
                              int seed = 123,
                              int n_threads = 1,
                              int group_mode = 0,
                              IntegerVector site_groups0 = IntegerVector::create(),
                              int n_site_groups = 0,
                              NumericVector occ_x = NumericVector::create(),
                              NumericVector occ_y = NumericVector::create(),
                              double tile_dx = 0.0,
                              double tile_dy = 0.0,
                              double ram_budget_mb = 0.0) {
  if (n_occ <= 0 || n_sp <= 0) stop("`n_occ` and `n_sp` must be positive in `canape_multiphylo_v5_cpp`.");
  const size_t no = static_cast<size_t>(n_occ);
  fbmp::validate_bits_mp(occ_bits_raw, no, n_sp, "canape_multiphylo_v5_cpp");
  if (static_cast<size_t>(area_occ.size()) != no) {
    stop("`area_occ` length must equal `n_occ` in `canape_multiphylo_v5_cpp`.");
  }
  if (n_rand < 1) stop("`n_rand` must be >= 1 in `canape_multiphylo_v5_cpp`.");
  if (group_mode < 0 || group_mode > 3) {
    stop("`group_mode` must be 0 (unconstrained), 1 (static), 2 (random_grid), or 3 (random_hex).");
  }
  fbmp::GroupBuckets static_gb;
  const double* ox_ptr = nullptr;
  const double* oy_ptr = nullptr;
  double tile_xmin = 0.0, tile_ymin = 0.0;
  if (group_mode == 1) {
    if (static_cast<size_t>(site_groups0.size()) != no || n_site_groups < 1) {
      stop("Static `site_groups0` length must equal `n_occ` with `n_site_groups >= 1`.");
    }
    static_gb.build_from_dense_ids(INTEGER(site_groups0), no, n_site_groups);
  } else if (group_mode == 2 || group_mode == 3) {
    if (static_cast<size_t>(occ_x.size()) != no || static_cast<size_t>(occ_y.size()) != no) {
      stop("Random tiling requires `occ_x` and `occ_y` of length `n_occ`.");
    }
    if (!std::isfinite(tile_dx) || tile_dx <= 0.0 ||
        (group_mode == 2 && (!std::isfinite(tile_dy) || tile_dy <= 0.0))) {
      stop("Random tiling requires strictly positive finite `tile_dx` / `tile_dy`.");
    }
    ox_ptr = REAL(occ_x);
    oy_ptr = REAL(occ_y);
    tile_xmin = ox_ptr[0];
    tile_ymin = oy_ptr[0];
    for (size_t i = 1; i < no; ++i) {
      if (ox_ptr[i] < tile_xmin) tile_xmin = ox_ptr[i];
      if (oy_ptr[i] < tile_ymin) tile_ymin = oy_ptr[i];
    }
  }
  const size_t tree_cap = static_cast<size_t>(std::max(1, tree_block));

  const auto orig_bits_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* orig_bits = orig_bits_words.data();
  const double* av = REAL(area_occ);

  bool uniform_area = (no > 0);
  double area0 = (no > 0) ? av[0] : 1.0;
  for (size_t i = 1; i < no; ++i) {
    if (av[i] != area0) { uniform_area = false; break; }
  }

  // Step 1: Build global deduplicated unique-clade DAG across all M trees
  const fbmp::UniqueCladeDAG dag = fbmp::build_unique_clade_dag(
    n_sp, trees_tip_to_sp0, trees_po_parent0, trees_po_child0,
    trees_edge_child0, trees_n_nodes, trees_edge_len_obs, trees_edge_len_alt,
    "canape_multiphylo_v5_cpp"
  );
  const size_t M = dag.trees.size();
  const size_t U = dag.U;
  const size_t W = dag.W;
  const size_t n_blocks = (no + 63ULL) / 64ULL;

  int nc = std::max(1, std::min(n_chains, n_rand));
  int nt = std::max(1, std::min(n_threads, nc));
#ifndef _OPENMP
  nt = 1;
#endif

  // Step 2: Compute observed clade ranges ONCE on orig_bits
  std::vector<double> obs_cl_rng(U, 0.0), obs_inv_rng(U, 0.0);
  {
    std::vector<uint64_t> bm_one(U);
    std::vector<uint32_t> act_one(U);
    std::vector<size_t> act_off_one;
    fbmp::eval_clade_ranges_64(dag, orig_bits, no, av, uniform_area, area0,
                               include_rpd, false, bm_one, act_one, act_off_one, obs_cl_rng, obs_inv_rng);
  }

  // Step 3: Exact cell-chunked observed posterior quantiles across ALL M trees
  // (Bounded RAM <= 64 MB even at n_occ = 100k, M = 1,000!)
  NumericVector pe_q025(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector pe_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector pe_q975(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector pea_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpe_q025(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpe_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpe_q975(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpd_q025(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpd_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpd_q975(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector pd_q025(static_cast<R_xlen_t>(include_rpd ? no : 0), NA_REAL);
  NumericVector pd_q500(static_cast<R_xlen_t>(include_rpd ? no : 0), NA_REAL);
  NumericVector pd_q975(static_cast<R_xlen_t>(include_rpd ? no : 0), NA_REAL);
  NumericVector pda_q500(static_cast<R_xlen_t>(include_rpd ? no : 0), NA_REAL);

  {
    const size_t max_chunk_cells = std::max<size_t>(
      64ULL,
      ((16ULL * 1024ULL * 1024ULL) / std::max<size_t>(1ULL, M * sizeof(double) * 4ULL)) & ~63ULL
    );
    const size_t max_blocks_bm = std::max<size_t>(
      1ULL,
      (16ULL * 1024ULL * 1024ULL) / std::max<size_t>(1ULL, U * sizeof(uint64_t))
    );
    const size_t blocks_per_chunk = std::max<size_t>(
      1ULL,
      std::min<size_t>(n_blocks, std::min<size_t>(max_blocks_bm, std::max<size_t>(1ULL, max_chunk_cells / 64ULL)))
    );

    std::vector<uint32_t> act_tmp(U);
    std::vector<uint64_t> bm_chunk(blocks_per_chunk * U);
    std::vector<double> w_o, w_a;
    std::vector<double> tmp_pe_o, tmp_pe_a, tmp_pd_o, tmp_pd_a;
    std::vector<double> sort_buf;
    sort_buf.reserve(M);

    for (size_t b0 = 0; b0 < n_blocks; b0 += blocks_per_chunk) {
      const size_t b1 = std::min(n_blocks, b0 + blocks_per_chunk);
      const size_t nb = b1 - b0;
      const size_t c0 = b0 * 64ULL;
      const size_t c1 = std::min<size_t>(no, b1 * 64ULL);
      const size_t nc_chunk = c1 - c0;

      // Transpose + DAG ONCE for blocks [b0, b1) directly into bm_chunk
      for (size_t db = 0; db < nb; ++db) {
        const size_t b = b0 + db;
        const size_t i0 = b * 64ULL;
        const size_t len = std::min<size_t>(64ULL, no - i0);
        fbmp::eval_dag_block_64_active(dag, orig_bits, i0, len, bm_chunk.data() + db * U, act_tmp.data());
      }

      std::vector<double> ch_pe(nc_chunk * M, NA_REAL);
      std::vector<double> ch_pea(nc_chunk * M, NA_REAL);
      std::vector<double> ch_rpe(nc_chunk * M, NA_REAL);
      std::vector<double> ch_rpd(nc_chunk * M, NA_REAL);
      std::vector<double> ch_pd(include_rpd ? (nc_chunk * M) : 0ULL, NA_REAL);
      std::vector<double> ch_pda(include_rpd ? (nc_chunk * M) : 0ULL, NA_REAL);

      tmp_pe_o.resize(nc_chunk);
      tmp_pe_a.resize(nc_chunk);
      tmp_pd_o.resize(nc_chunk);
      tmp_pd_a.resize(nc_chunk);

      for (size_t m = 0; m < M; ++m) {
        const auto& tr = dag.trees[m];
        const size_t ne = tr.clade_id.size();
        w_o.resize(ne);
        w_a.resize(ne);
        for (size_t e = 0; e < ne; ++e) {
          double inv = obs_inv_rng[static_cast<size_t>(tr.clade_id[e])];
          w_o[e] = tr.lo[e] * inv;
          w_a[e] = tr.la[e] * inv;
        }
        for (size_t db = 0; db < nb; ++db) {
          const size_t loc0 = db * 64ULL;
          const size_t len  = std::min<size_t>(64ULL, nc_chunk - loc0);
          const uint64_t* bm = bm_chunk.data() + db * U;
          if (!include_rpd) {
            // Exact v3 accumulation for PE_obs / PE_alt
            fbmp::accum_tree_block_no_rpd(tr, w_o.data(), w_a.data(), bm, loc0, len,
                                          tmp_pe_o.data(), tmp_pe_a.data());
            // Observed PD_obs / PD_alt for RPD quantiles (with A15/CL-08 la_rep_sum)
            std::memset(tmp_pd_o.data() + loc0, 0, len * sizeof(double));
            if (tr.la_is_const) {
              uint32_t cnt64[64];
              std::memset(cnt64, 0, len * sizeof(uint32_t));
              for (size_t e = 0; e < ne; ++e) {
                uint64_t um = bm[static_cast<size_t>(tr.clade_id[e])];
                double elo = tr.lo[e];
                while (um) {
                  int bit = fbmp::ctz64(um);
                  tmp_pd_o[loc0 + static_cast<size_t>(bit)] += elo;
                  cnt64[bit] += 1u;
                  um &= (um - 1ULL);
                }
              }
              for (size_t k = 0; k < len; ++k) tmp_pd_a[loc0 + k] = tr.la_rep_sum[cnt64[k]];
            } else {
              std::memset(tmp_pd_a.data() + loc0, 0, len * sizeof(double));
              for (size_t e = 0; e < ne; ++e) {
                uint64_t um = bm[static_cast<size_t>(tr.clade_id[e])];
                double elo = tr.lo[e], ela = tr.la[e];
                while (um) {
                  size_t idx = loc0 + static_cast<size_t>(fbmp::ctz64(um));
                  tmp_pd_o[idx] += elo;
                  tmp_pd_a[idx] += ela;
                  um &= (um - 1ULL);
                }
              }
            }
          } else {
            fbmp::accum_tree_block_rpd(tr, w_o.data(), w_a.data(), bm, loc0, len,
                                       tmp_pe_o.data(), tmp_pe_a.data(),
                                       tmp_pd_o.data(), tmp_pd_a.data());
          }
        }
        for (size_t k = 0; k < nc_chunk; ++k) {
          const size_t pos = k * M + m;
          const double po = tmp_pe_o[k];
          const double pa = tmp_pe_a[k];
          const double pdo = tmp_pd_o[k];
          const double pda = tmp_pd_a[k];
          ch_pe[pos]  = po;
          ch_pea[pos] = pa;
          ch_rpe[pos] = (pa > 0.0) ? (po / pa) : NA_REAL;
          ch_rpd[pos] = (pda > 0.0) ? (pdo / pda) : NA_REAL;
          if (include_rpd) {
            ch_pd[pos]  = pdo;
            ch_pda[pos] = pda;
          }
        }
      }

      auto fill_q3 = [&](const std::vector<double>& buf, size_t k,
                         double& q025_out, double& q500_out, double& q975_out) {
        sort_buf.clear();
        const double* row = buf.data() + k * M;
        for (size_t m = 0; m < M; ++m) {
          if (std::isfinite(row[m])) sort_buf.push_back(row[m]);
        }
        std::sort(sort_buf.begin(), sort_buf.end());
        q025_out = fbmp::r_quantile_type7(sort_buf, 0.025);
        q500_out = fbmp::r_quantile_type7(sort_buf, 0.500);
        q975_out = fbmp::r_quantile_type7(sort_buf, 0.975);
      };
      auto fill_q50 = [&](const std::vector<double>& buf, size_t k, double& q500_out) {
        sort_buf.clear();
        const double* row = buf.data() + k * M;
        for (size_t m = 0; m < M; ++m) {
          if (std::isfinite(row[m])) sort_buf.push_back(row[m]);
        }
        std::sort(sort_buf.begin(), sort_buf.end());
        q500_out = fbmp::r_quantile_type7(sort_buf, 0.500);
      };

      for (size_t k = 0; k < nc_chunk; ++k) {
        const R_xlen_t gi = static_cast<R_xlen_t>(c0 + k);
        fill_q3(ch_pe,  k, pe_q025[gi],  pe_q500[gi],  pe_q975[gi]);
        fill_q50(ch_pea, k, pea_q500[gi]);
        fill_q3(ch_rpe, k, rpe_q025[gi], rpe_q500[gi], rpe_q975[gi]);
        fill_q3(ch_rpd, k, rpd_q025[gi], rpd_q500[gi], rpd_q975[gi]);
        if (include_rpd) {
          fill_q3(ch_pd, k, pd_q025[gi], pd_q500[gi], pd_q975[gi]);
          fill_q50(ch_pda, k, pda_q500[gi]);
        }
      }
    }
  }

  // Step 4: Single-pass / memory-lean tree-blocked Curveball null randomisations
  // Shared block-partitioned exceedance counters eliminate nt-fold counter duplication
  // and full-grid sim_peo scratch while preserving 0.0-ULP 1T == NT bit-identity.
  const size_t n_cnt = include_rpd ? 8ULL : 4ULL;
  const bool use_u16 = (n_rand <= 65000);
  const size_t cnt_bytes = use_u16 ? sizeof(uint16_t) : sizeof(int32_t);
  const size_t padded_no = n_blocks * 64ULL;
  const size_t obs_bytes_per_tree = (include_rpd ? 5ULL : 3ULL) * no * sizeof(double);
  const size_t cnt_bytes_per_tree = padded_no * n_cnt * cnt_bytes;
  const size_t bytes_per_tree = std::max<size_t>(1ULL, obs_bytes_per_tree + cnt_bytes_per_tree);
  const double eff_budget_mb = fb_mem::resolve_ram_budget_mb(ram_budget_mb);
  const size_t RAM_BUDGET = fb_mem::resolve_ram_budget_bytes(ram_budget_mb);
  const size_t max_trees_budget = std::max<size_t>(1ULL, RAM_BUDGET / bytes_per_tree);
  const size_t pass_size = std::min({M, max_trees_budget, tree_cap});
  const size_t n_passes_used = (M + pass_size - 1ULL) / pass_size;

  const bool cache_blocks = (n_blocks * U * sizeof(uint64_t) * static_cast<size_t>(nt) <= 64ULL * 1024ULL * 1024ULL);
  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  std::vector<int32_t> class_counts(no * 6ULL, 0);
  std::vector<double> sum_p_peo(no, 0.0), sum_p_pea(no, 0.0);
  std::vector<double> sum_p_rhi(no, 0.0), sum_p_rlo(no, 0.0);
  std::vector<int32_t> cnt_p_rpe(no, 0);
  std::vector<double> sum_p_pdo(include_rpd ? no : 0ULL, 0.0);
  std::vector<double> sum_p_pdo_lo(include_rpd ? no : 0ULL, 0.0);
  std::vector<double> sum_p_rpd_hi(include_rpd ? no : 0ULL, 0.0);
  std::vector<double> sum_p_rpd_lo(include_rpd ? no : 0ULL, 0.0);
  std::vector<int32_t> cnt_p_rpd(include_rpd ? no : 0ULL, 0);

  IntegerMatrix per_tree_codes(return_per_tree ? static_cast<int>(no) : 0,
                               return_per_tree ? static_cast<int>(M)  : 0);
  int* ptc_ptr = return_per_tree ? INTEGER(per_tree_codes) : nullptr;

  const int base_per = n_rand / nc;
  const int rem_per  = n_rand % nc;
  const double inv_den = 1.0 / static_cast<double>(n_rand + 1);
  const double half_a  = alpha * 0.5;

  // Deterministic per-chain trade-mobility diagnostics (recorded on pass 0 only; 1T == 8T identical)
  std::vector<uint64_t> ch_attempted(static_cast<size_t>(nc), 0ULL);
  std::vector<uint64_t> ch_effective(static_cast<size_t>(nc), 0ULL);
  std::vector<uint8_t>  ch_moved(static_cast<size_t>(nc) * no, 0u);

  for (size_t m0 = 0; m0 < M; m0 += pass_size) {
    const size_t m1 = std::min(M, m0 + pass_size);
    const size_t bm_cnt = m1 - m0;

    fbmp::PassCladeEdgeCSR pass_csr;
    pass_csr.build(dag, m0, bm_cnt);

    // Precompute observed vectors for trees [m0, m1) (omit pass_obs_pda after RPD!)
    std::vector<double> pass_obs_peo(bm_cnt * no, 0.0);
    std::vector<double> pass_obs_pea(bm_cnt * no, 0.0);
    std::vector<double> pass_obs_rpe(bm_cnt * no, NA_REAL);
    std::vector<double> pass_obs_pdo(include_rpd ? bm_cnt * no : 0ULL, 0.0);
    std::vector<double> pass_obs_rpd(include_rpd ? bm_cnt * no : 0ULL, NA_REAL);

    {
      std::vector<uint64_t> bm_buf(U);
      std::vector<uint32_t> act_buf(U);
      std::vector<std::vector<double>> wo_all(bm_cnt), wa_all(bm_cnt);
      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        const auto& tr = dag.trees[m0 + dm];
        const size_t ne = tr.clade_id.size();
        wo_all[dm].resize(ne);
        wa_all[dm].resize(ne);
        for (size_t e = 0; e < ne; ++e) {
          double inv = obs_inv_rng[static_cast<size_t>(tr.clade_id[e])];
          wo_all[dm][e] = tr.lo[e] * inv;
          wa_all[dm][e] = tr.la[e] * inv;
        }
      }
      double pda64[64];
      for (size_t b = 0; b < n_blocks; ++b) {
        const size_t i0 = b * 64ULL;
        const size_t len = std::min<size_t>(64ULL, no - i0);
        fbmp::eval_dag_block_64_active(dag, orig_bits, i0, len, bm_buf.data(), act_buf.data());
        for (size_t dm = 0; dm < bm_cnt; ++dm) {
          const auto& tr = dag.trees[m0 + dm];
          double* opo = pass_obs_peo.data() + dm * no + i0;
          double* opa = pass_obs_pea.data() + dm * no + i0;
          double* orp = pass_obs_rpe.data() + dm * no + i0;
          if (!include_rpd) {
            fbmp::accum_tree_block_no_rpd_64(tr, wo_all[dm].data(), wa_all[dm].data(),
                                             bm_buf.data(), nullptr, 0ULL, len, opo, opa);
            for (size_t k = 0; k < len; ++k) {
              orp[k] = (opa[k] > 0.0) ? (opo[k] / opa[k]) : NA_REAL;
            }
          } else {
            double* opdo = pass_obs_pdo.data() + dm * no + i0;
            double* orpd = pass_obs_rpd.data() + dm * no + i0;
            fbmp::accum_tree_block_rpd_64(tr, wo_all[dm].data(), wa_all[dm].data(),
                                          bm_buf.data(), nullptr, 0ULL, len, opo, opa, opdo, pda64);
            for (size_t k = 0; k < len; ++k) {
              orp[k]  = (opa[k] > 0.0) ? (opo[k] / opa[k]) : NA_REAL;
              orpd[k] = (pda64[k] > 0.0) ? (opdo[k] / pda64[k]) : NA_REAL;
            }
          }
        }
      }
    }

    // Single shared block-major exceedance counter array: [b][dm][c][k]
    const size_t flat_cnt = n_blocks * bm_cnt * n_cnt * 64ULL;
    std::vector<uint16_t> glob_u16;
    std::vector<int32_t>  glob_i32;
    if (use_u16) glob_u16.assign(flat_cnt, 0u);
    else         glob_i32.assign(flat_cnt, 0);
    std::array<std::mutex, 64> blk_locks;
    std::array<std::mutex, 64>* blk_locks_ptr = (nt > 1) ? &blk_locks : nullptr;

    auto run_chains = [&](auto* glob_ptr) {
      using CounterT = typename std::remove_pointer<decltype(glob_ptr)>::type;
      fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nt) if(nt > 1)
#endif
      for (int c = 0; c < nc; ++c) {
        if (omp_err.has_error()) continue;
        try {
          const int my_r = base_per + (c < rem_per ? 1 : 0);
          const int rep_base = c * base_per + std::min(c, rem_per);
          const bool rec_diag = (m0 == 0ULL);
          uint8_t* my_moved = rec_diag ? (ch_moved.data() + static_cast<size_t>(c) * no) : nullptr;
          uint64_t* att_ptr = rec_diag ? &ch_attempted[static_cast<size_t>(c)] : nullptr;
          uint64_t* eff_ptr = rec_diag ? &ch_effective[static_cast<size_t>(c)] : nullptr;
          const double* opdo_ptr = include_rpd ? pass_obs_pdo.data() : nullptr;
          const double* orpd_ptr = include_rpd ? pass_obs_rpd.data() : nullptr;
#if FB_HAS_X86_RUNTIME_SIMD
          if (use_avx2) {
            fbmp::canape_mp_chain_avx2<CounterT>(
              c, my_r, rep_base, dag, pass_csr, m0, bm_cnt, orig_bits, no, n_sp, W, n_blocks,
              av, uniform_area, area0, include_rpd, cache_blocks, burnin_trades, thin_trades, seed,
              group_mode, (group_mode == 1) ? &static_gb : nullptr,
              ox_ptr, oy_ptr, tile_xmin, tile_ymin, tile_dx, tile_dy,
              pass_obs_peo.data(), pass_obs_pea.data(), pass_obs_rpe.data(), opdo_ptr, orpd_ptr,
              glob_ptr, blk_locks_ptr, att_ptr, eff_ptr, my_moved);
          } else
#endif
          {
            fbmp::canape_mp_chain_scalar<CounterT>(
              c, my_r, rep_base, dag, pass_csr, m0, bm_cnt, orig_bits, no, n_sp, W, n_blocks,
              av, uniform_area, area0, include_rpd, cache_blocks, burnin_trades, thin_trades, seed,
              group_mode, (group_mode == 1) ? &static_gb : nullptr,
              ox_ptr, oy_ptr, tile_xmin, tile_ymin, tile_dx, tile_dy,
              pass_obs_peo.data(), pass_obs_pea.data(), pass_obs_rpe.data(), opdo_ptr, orpd_ptr,
              glob_ptr, blk_locks_ptr, att_ptr, eff_ptr, my_moved);
          }
        } catch (...) {
          omp_err.capture();
        }
      }
      omp_err.rethrow_if_error();
    };

    if (use_u16) run_chains(glob_u16.data());
    else         run_chains(glob_i32.data());

    auto get_cnt = [&](size_t b, size_t dm, size_t c_idx, size_t k) -> int32_t {
      const size_t pos = ((b * bm_cnt + dm) * n_cnt + c_idx) * 64ULL + k;
      return use_u16 ? static_cast<int32_t>(glob_u16[pos]) : glob_i32[pos];
    };

    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const size_t m = m0 + dm;
      const double* orp = pass_obs_rpe.data() + dm * no;
      const double* orpd = include_rpd ? (pass_obs_rpd.data() + dm * no) : nullptr;
      for (size_t i = 0; i < no; ++i) {
        const size_t b = i >> 6;
        const size_t k = i & 63ULL;
        const int32_t go = get_cnt(b, dm, 0ULL, k);
        const int32_t ga = get_cnt(b, dm, 1ULL, k);
        const int32_t gr = get_cnt(b, dm, 2ULL, k);
        const int32_t lr = get_cnt(b, dm, 3ULL, k);

        const double denom = static_cast<double>(n_rand + 1);
        const double p_peo = include_rpd
          ? (static_cast<double>(go + 1) * inv_den)
          : (static_cast<double>(go + 1) / denom);
        const double p_pea = include_rpd
          ? (static_cast<double>(ga + 1) * inv_den)
          : (static_cast<double>(ga + 1) / denom);
        const bool rpe_fin = std::isfinite(orp[i]);
        const double p_rhi = rpe_fin
          ? (include_rpd ? (static_cast<double>(gr + 1) * inv_den) : (static_cast<double>(gr + 1) / denom))
          : NA_REAL;
        const double p_rlo = rpe_fin
          ? (include_rpd ? (static_cast<double>(lr + 1) * inv_den) : (static_cast<double>(lr + 1) / denom))
          : NA_REAL;

        // Exact Mishler et al. (2014) & canaper 6-class precedence
        const bool sig_any  = (p_peo <= alpha) || (p_pea <= alpha);
        const bool sig_both = (p_peo <= alpha_super) && (p_pea <= alpha_super);
        int code = 1;
        if (sig_any)  code = 4;
        if (sig_both) code = 5;
        if (sig_any && rpe_fin && (p_rlo <= half_a)) code = 2;
        if (sig_any && rpe_fin && (p_rhi <= half_a)) code = 3;

        class_counts[i * 6ULL + static_cast<size_t>(code)] += 1;
        if (return_per_tree) {
          ptc_ptr[m * no + i] = code;
        }

        sum_p_peo[i] += p_peo;
        sum_p_pea[i] += p_pea;
        if (rpe_fin) {
          sum_p_rhi[i] += p_rhi;
          sum_p_rlo[i] += p_rlo;
          cnt_p_rpe[i] += 1;
        }
        if (include_rpd) {
          const int32_t gpdo = get_cnt(b, dm, 4ULL, k);
          const int32_t lpdo = get_cnt(b, dm, 5ULL, k);
          const int32_t grpd = get_cnt(b, dm, 6ULL, k);
          const int32_t lrpd = get_cnt(b, dm, 7ULL, k);
          sum_p_pdo[i]    += static_cast<double>(gpdo + 1) * inv_den;
          sum_p_pdo_lo[i] += static_cast<double>(lpdo + 1) * inv_den;
          if (std::isfinite(orpd[i])) {
            sum_p_rpd_hi[i] += static_cast<double>(grpd + 1) * inv_den;
            sum_p_rpd_lo[i] += static_cast<double>(lrpd + 1) * inv_den;
            cnt_p_rpd[i]    += 1;
          }
        }
      }
    }
  }

  // Step 5: Assemble posterior class probabilities, modal class, stability, entropy & mean p-values
  NumericVector P_Unocc(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_NS(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Neo(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Paleo(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Mixed(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Super(static_cast<R_xlen_t>(no), 0.0);
  IntegerVector modal_code(static_cast<R_xlen_t>(no), 1);
  NumericVector class_stab(static_cast<R_xlen_t>(no), 0.0);
  NumericVector class_ent(static_cast<R_xlen_t>(no), 0.0);

  NumericVector p_peo_out(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector p_pea_out(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector p_rhi_out(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector p_rlo_out(static_cast<R_xlen_t>(no), NA_REAL);

  const double inv_M = 1.0 / static_cast<double>(M);
  const double inv_log5 = 1.0 / std::log(5.0);

  for (size_t i = 0; i < no; ++i) {
    const int32_t* cc = class_counts.data() + i * 6ULL;
    const R_xlen_t ri = static_cast<R_xlen_t>(i);
    P_Unocc[ri] = 0.0;
    P_NS[ri]    = static_cast<double>(cc[1]) * inv_M;
    P_Neo[ri]   = static_cast<double>(cc[2]) * inv_M;
    P_Paleo[ri] = static_cast<double>(cc[3]) * inv_M;
    P_Mixed[ri] = static_cast<double>(cc[4]) * inv_M;
    P_Super[ri] = static_cast<double>(cc[5]) * inv_M;

    int best_k = 1;
    int32_t best_c = cc[1];
    for (int k = 2; k <= 5; ++k) {
      if (cc[k] > best_c) {
        best_c = cc[k];
        best_k = k;
      }
    }
    modal_code[ri] = best_k;
    class_stab[ri] = static_cast<double>(best_c) * inv_M;

    double ent = 0.0;
    for (int k = 1; k <= 5; ++k) {
      if (cc[k] > 0) {
        double pk = static_cast<double>(cc[k]) * inv_M;
        ent -= pk * std::log(pk);
      }
    }
    double norm_ent = ent * inv_log5;
    if (norm_ent < 0.0) norm_ent = 0.0;
    if (norm_ent > 1.0) norm_ent = 1.0;
    class_ent[ri] = norm_ent;

    p_peo_out[ri] = sum_p_peo[i] * inv_M;
    p_pea_out[ri] = sum_p_pea[i] * inv_M;
    if (cnt_p_rpe[i] > 0) {
      double inv_c = 1.0 / static_cast<double>(cnt_p_rpe[i]);
      p_rhi_out[ri] = sum_p_rhi[i] * inv_c;
      p_rlo_out[ri] = sum_p_rlo[i] * inv_c;
    }
  }

  uint64_t tot_attempted = 0ULL, tot_effective = 0ULL;
  for (int c = 0; c < nc; ++c) {
    tot_attempted += ch_attempted[static_cast<size_t>(c)];
    tot_effective += ch_effective[static_cast<size_t>(c)];
  }
  int n_movable = 0;
  for (size_t i = 0; i < no; ++i) {
    bool mv = false;
    for (int c = 0; c < nc; ++c) {
      if (ch_moved[static_cast<size_t>(c) * no + i]) { mv = true; break; }
    }
    if (mv) ++n_movable;
  }
  double frozen_frac = (no > 0ULL) ? (1.0 - static_cast<double>(n_movable) / static_cast<double>(no)) : 0.0;

  List fixed = List::create(
    _["P_Unoccupied"]         = P_Unocc,
    _["P_NS"]                 = P_NS,
    _["P_Neo"]                = P_Neo,
    _["P_Paleo"]              = P_Paleo,
    _["P_Mixed"]              = P_Mixed,
    _["P_Super"]              = P_Super,
    _["modal_code"]           = modal_code,
    _["class_stability"]      = class_stab,
    _["class_entropy"]        = class_ent,
    _["PE_obs_q025"]          = pe_q025,
    _["PE_obs_q500"]          = pe_q500,
    _["PE_obs_q975"]          = pe_q975,
    _["PE_alt_q500"]          = pea_q500,
    _["RPE_q025"]             = rpe_q025,
    _["RPE_q500"]             = rpe_q500,
    _["RPE_q975"]             = rpe_q975,
    _["RPD_q025"]             = rpd_q025,
    _["RPD_q500"]             = rpd_q500,
    _["RPD_q975"]             = rpd_q975,
    _["p_pe_o_hi"]            = p_peo_out,
    _["p_pe_a_hi"]            = p_pea_out,
    _["p_rpe_hi"]             = p_rhi_out,
    _["p_rpe_lo"]             = p_rlo_out,
    _["n_unique_clades"]      = static_cast<int>(U),
    _["n_total_edges"]        = static_cast<int>(dag.total_edges),
    _["pass_size_used"]       = static_cast<int>(pass_size),
    _["n_passes_used"]        = static_cast<int>(n_passes_used),
    _["ram_budget_mb_used"]   = eff_budget_mb,
    _["attempted_trades"]     = static_cast<double>(tot_attempted),
    _["effective_trades"]     = static_cast<double>(tot_effective),
    _["n_movable_cells"]      = n_movable,
    _["frozen_cell_fraction"] = frozen_frac
  );

  fb::NamedResult out(fixed, 8 * include_rpd + return_per_tree);
  if (include_rpd) {
    NumericVector p_pdo_hi_out(static_cast<R_xlen_t>(no), NA_REAL);
    NumericVector p_pdo_lo_out(static_cast<R_xlen_t>(no), NA_REAL);
    NumericVector p_rpd_hi_out(static_cast<R_xlen_t>(no), NA_REAL);
    NumericVector p_rpd_lo_out(static_cast<R_xlen_t>(no), NA_REAL);
    for (size_t i = 0; i < no; ++i) {
      const R_xlen_t ri = static_cast<R_xlen_t>(i);
      p_pdo_hi_out[ri] = sum_p_pdo[i] * inv_M;
      p_pdo_lo_out[ri] = sum_p_pdo_lo[i] * inv_M;
      if (cnt_p_rpd[i] > 0) {
        double inv_c = 1.0 / static_cast<double>(cnt_p_rpd[i]);
        p_rpd_hi_out[ri] = sum_p_rpd_hi[i] * inv_c;
        p_rpd_lo_out[ri] = sum_p_rpd_lo[i] * inv_c;
      }
    }
    out.add("PD_obs_q025", pd_q025);
    out.add("PD_obs_q500", pd_q500);
    out.add("PD_obs_q975", pd_q975);
    out.add("PD_alt_q500", pda_q500);
    out.add("p_pd_o_hi", p_pdo_hi_out);
    out.add("p_pd_o_lo", p_pdo_lo_out);
    out.add("p_rpd_hi", p_rpd_hi_out);
    out.add("p_rpd_lo", p_rpd_lo_out);
  }

  if (return_per_tree) {
    out.add("per_tree_codes", per_tree_codes);
  }

  return out.finish();
}


// ============================================================================
// multiPhylo Probabilistic CANAPE & Phylogenetic SES Helpers
// ============================================================================
namespace fbmp {

static inline bool quantize_curveball_trade(uint8_t* r1, uint8_t* r2,
                                            double* v1, double* v2,
                                            double* lq1, double* lq2,
                                            int S, int n_bins,
                                            Xoshiro256MP& rng,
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

  bool changed = false;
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
        changed = true;
      }
    }
    for (int i = k1; i < tot; ++i) {
      int s = col_buf[static_cast<size_t>(i)];
      if (r1[s] != hi) {
        r1[s] = hi; r2[s] = lo;
        std::swap(v1[s], v2[s]);
        if (lq1 != nullptr) std::swap(lq1[s], lq2[s]);
        changed = true;
      }
    }
  }
  return changed;
}

static inline bool quantize_cycle_trade(uint8_t* r1, uint8_t* r2,
                                        double* v1, double* v2,
                                        double* lq1, double* lq2,
                                        int S, int n_bins,
                                        Xoshiro256MP& rng,
                                        std::vector<int>& diff_cols,
                                        std::vector<std::vector<int>>& adj) {
  if (n_bins <= 2 || n_bins > 256) return false;
  diff_cols.clear();
  for (int b = 0; b < n_bins; ++b) adj[static_cast<size_t>(b)].clear();
  for (int s = 0; s < S; ++s) {
    uint8_t a = r1[s], b = r2[s];
    if (a != b && a < n_bins && b < n_bins) {
      diff_cols.push_back(s);
      adj[static_cast<size_t>(a)].push_back(s);
    }
  }
  if (diff_cols.size() < 2) return false;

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
        bool changed = false;
        for (int k = cyc_start; k < plen; ++k) {
          int s = path_col[k];
          if (r1[s] != r2[s] || v1[s] != v2[s]) changed = true;
          std::swap(r1[s], r2[s]);
          std::swap(v1[s], v2[s]);
          if (lq1 != nullptr) std::swap(lq1[s], lq2[s]);
        }
        return changed;
      }
      return false;
    }
    if (plen >= n_bins) return false;
    const auto& out_edges = adj[static_cast<size_t>(cur_v)];
    if (out_edges.empty()) return false;
    int next_col = out_edges[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(out_edges.size())))];
    pos_in_path[cur_v] = plen;
    path_col[plen] = next_col;
    cur_v = static_cast<int>(r2[next_col]);
    ++plen;
  }
  return false;
}

static inline bool quantize_3row_colswap(uint8_t* bin_all,
                                         double* val_all,
                                         double* logq_all,
                                         size_t no, int S, int n_bins,
                                         Xoshiro256MP& rng,
                                         size_t out_rows[3] = nullptr) noexcept {
  if (no < 3 || S < 2 || n_bins <= 2) return false;
  size_t r[3];
  r[0] = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
  r[1] = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1)));
  if (r[1] >= r[0]) ++r[1];
  r[2] = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 2)));
  size_t lo = std::min(r[0], r[1]), hi = std::max(r[0], r[1]);
  if (r[2] >= lo) ++r[2];
  if (r[2] >= hi) ++r[2];
  if (out_rows != nullptr) { out_rows[0] = r[0]; out_rows[1] = r[1]; out_rows[2] = r[2]; }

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
    bool changed = false;
    for (int k = 0; k < 3; ++k) {
      size_t idx1 = r[k] * static_cast<size_t>(S) + static_cast<size_t>(c1);
      size_t idx2 = r[k] * static_cast<size_t>(S) + static_cast<size_t>(c2);
      if (bin_all[idx1] != bin_all[idx2] || val_all[idx1] != val_all[idx2]) changed = true;
      std::swap(bin_all[idx1], bin_all[idx2]);
      std::swap(val_all[idx1], val_all[idx2]);
      if (logq_all != nullptr) std::swap(logq_all[idx1], logq_all[idx2]);
    }
    return changed;
  }
  return false;
}

static inline double prob_to_logq(double p) noexcept {
  return (p >= 1.0)
    ? -std::numeric_limits<double>::infinity()
    : ((p <= 0.0) ? 0.0 : std::log1p(-p));
}

static inline double clade_prob_from_logq(double lq) noexcept {
  if (std::isinf(lq) && lq < 0.0) return 1.0;
  if (lq >= 0.0) return 0.0;
  double p = -std::expm1(lq);
  if (p < 0.0) p = 0.0;
  if (p > 1.0) p = 1.0;
  return p;
}

// Compute clade probabilities [0..U-1] ONCE per cell across all M posterior trees!
// Uses precomputed row_logq (zero per-draw std::log1p calls when clade_rule == 0).
static inline void eval_dag_prob_row(const UniqueCladeDAG& dag,
                                     const double* row_p,
                                     const double* row_logq,
                                     int clade_rule,
                                     std::vector<double>& node_v,
                                     std::vector<double>& clade_p) noexcept {
  const int S = dag.n_sp;
  const size_t U = dag.U;
  const size_t* off = dag.dag_off.data();
  const int32_t* ch = dag.dag_ch.data();

  if (clade_rule == 0) {
    if (row_logq != nullptr) {
      for (int s = 0; s < S; ++s) {
        clade_p[static_cast<size_t>(s)] = row_p[s];
        node_v[static_cast<size_t>(s)]  = row_logq[s];
      }
    } else {
      for (int s = 0; s < S; ++s) {
        double p = row_p[s];
        clade_p[static_cast<size_t>(s)] = p;
        node_v[static_cast<size_t>(s)]  = prob_to_logq(p);
      }
    }
    for (size_t u = static_cast<size_t>(S); u < U; ++u) {
      const size_t k0 = off[u];
      const size_t k1 = off[u + 1];
      double acc;
      if (k1 - k0 == 2ULL) {
        acc = node_v[static_cast<size_t>(ch[k0])] + node_v[static_cast<size_t>(ch[k0 + 1ULL])];
      } else {
        acc = 0.0;
        for (size_t k = k0; k < k1; ++k) {
          acc += node_v[static_cast<size_t>(ch[k])];
        }
      }
      node_v[u] = acc;
      clade_p[u] = clade_prob_from_logq(acc);
    }
  } else {
    for (int s = 0; s < S; ++s) {
      clade_p[static_cast<size_t>(s)] = row_p[s];
    }
    for (size_t u = static_cast<size_t>(S); u < U; ++u) {
      const size_t k0 = off[u];
      const size_t k1 = off[u + 1];
      double mx = 0.0;
      for (size_t k = k0; k < k1; ++k) {
        double v = clade_p[static_cast<size_t>(ch[k])];
        if (v > mx) mx = v;
      }
      clade_p[u] = mx;
    }
  }
}

struct WelfordMP {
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
  inline void merge(const WelfordMP& o) noexcept {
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

static size_t deduplicate_bitsets_mp(const uint64_t* bits, size_t n_rows, size_t W,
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

} // namespace fbmp

// ============================================================================
// Probabilistic multiPhylo CANAPE (biodiv_canape_prob)
// Level 1 (shared quantised multiset Curveball + cycle + 3-row/2-col null)
// + Level 2 (cross-tree unique-clade DAG for prob_union & max)
// ============================================================================
// [[Rcpp::export(rng = false)]]
List canape_prob_multiphylo_v5_cpp(NumericMatrix prob_occ,
                                   NumericVector area_occ,
                                   List trees_tip_to_sp0,
                                   List trees_po_parent0,
                                   List trees_po_child0,
                                   List trees_edge_child0,
                                   IntegerVector trees_n_nodes,
                                   List trees_edge_len_obs,
                                   List trees_edge_len_alt,
                                   int clade_rule = 0,
                                   int n_strata = 5,
                                   int dequant_mode = 0,
                                   int n_rand = 199,
                                   int burnin_trades = 1000,
                                   int thin_trades = 100,
                                   int n_chains = 8,
                                   double alpha = 0.05,
                                   double alpha_super = 0.01,
                                   bool return_per_tree = false,
                                   int tree_block = 32,
                                   int seed = 123,
                                   int n_threads = 1,
                                   int group_mode = 0,
                                   IntegerVector site_groups0 = IntegerVector::create(),
                                   int n_site_groups = 0,
                                   NumericVector occ_x = NumericVector::create(),
                                   NumericVector occ_y = NumericVector::create(),
                                   double tile_dx = 0.0,
                                   double tile_dy = 0.0,
                                   double ram_budget_mb = 0.0) {
  const size_t no = static_cast<size_t>(prob_occ.nrow());
  const int S     = prob_occ.ncol();
  if (no == 0 || S <= 0) stop("`prob_occ` must be non-empty in `canape_prob_multiphylo_v5_cpp`.");
  if (static_cast<size_t>(area_occ.size()) != no) {
    stop("`area_occ` length must match nrow(prob_occ) in `canape_prob_multiphylo_v5_cpp`.");
  }
  if (n_rand < 1) stop("`n_rand` must be >= 1 in `canape_prob_multiphylo_v5_cpp`.");
  if (group_mode < 0 || group_mode > 3) {
    stop("`group_mode` must be 0 (unconstrained), 1 (static), 2 (random_grid), or 3 (random_hex).");
  }
  fbmp::GroupBuckets static_gb;
  const double* ox_ptr = nullptr;
  const double* oy_ptr = nullptr;
  double tile_xmin = 0.0, tile_ymin = 0.0;
  if (group_mode == 1) {
    if (static_cast<size_t>(site_groups0.size()) != no || n_site_groups < 1) {
      stop("Static `site_groups0` length must equal `n_occ` with `n_site_groups >= 1`.");
    }
    static_gb.build_from_dense_ids(INTEGER(site_groups0), no, n_site_groups);
  } else if (group_mode == 2 || group_mode == 3) {
    if (static_cast<size_t>(occ_x.size()) != no || static_cast<size_t>(occ_y.size()) != no) {
      stop("Random tiling requires `occ_x` and `occ_y` of length `n_occ`.");
    }
    if (!std::isfinite(tile_dx) || tile_dx <= 0.0 ||
        (group_mode == 2 && (!std::isfinite(tile_dy) || tile_dy <= 0.0))) {
      stop("Random tiling requires strictly positive finite `tile_dx` / `tile_dy`.");
    }
    ox_ptr = REAL(occ_x);
    oy_ptr = REAL(occ_y);
    tile_xmin = ox_ptr[0];
    tile_ymin = oy_ptr[0];
    for (size_t i = 1; i < no; ++i) {
      if (ox_ptr[i] < tile_xmin) tile_xmin = ox_ptr[i];
      if (oy_ptr[i] < tile_ymin) tile_ymin = oy_ptr[i];
    }
  }
  const size_t tree_cap = static_cast<size_t>(std::max(1, tree_block));

  const double* Pcol = REAL(prob_occ);
  const double* av   = REAL(area_occ);

  const fbmp::UniqueCladeDAG dag = fbmp::build_unique_clade_dag(
    S, trees_tip_to_sp0, trees_po_parent0, trees_po_child0,
    trees_edge_child0, trees_n_nodes, trees_edge_len_obs, trees_edge_len_alt,
    "canape_prob_multiphylo_v5_cpp"
  );
  const size_t M = dag.trees.size();
  const size_t U = dag.U;

  // Row-major copy + quantile stratification (identical to canape_prob_quantize_cpp)
  std::vector<double> Pr(no * static_cast<size_t>(S), 0.0);
  std::vector<double> pos_vals;
  pos_vals.reserve(no * static_cast<size_t>(S) / 2ULL);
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
    if (pos_vals.front() >= pos_vals.back() - fbmp::rel_tol(pos_vals.front(), pos_vals.back()) || B_max == 1) {
      n_bins = 2;
    } else {
      n_bins = B_max + 1;
      breaks.resize(static_cast<size_t>(B_max));
      for (int b = 0; b < B_max; ++b) {
        size_t qidx = static_cast<size_t>(std::min<double>(
          static_cast<double>(pos_vals.size() - 1ULL),
          std::floor(static_cast<double>(b + 1) / static_cast<double>(B_max) *
                     static_cast<double>(pos_vals.size() - 1ULL))
        ));
        breaks[static_cast<size_t>(b)] = pos_vals[qidx];
      }
    }
  }

  std::vector<uint8_t> S_orig(no * static_cast<size_t>(S), 0u);
  std::vector<double> Logq_orig;
  if (clade_rule == 0) {
    Logq_orig.resize(no * static_cast<size_t>(S), 0.0);
    for (size_t idx = 0; idx < no * static_cast<size_t>(S); ++idx) {
      Logq_orig[idx] = fbmp::prob_to_logq(Pr[idx]);
    }
  }
  std::vector<std::vector<double>> stratum_pools(static_cast<size_t>(n_bins));
  std::vector<std::vector<double>> stratum_logq_pools(clade_rule == 0 ? static_cast<size_t>(n_bins) : 0ULL);
  for (size_t idx = 0; idx < no * static_cast<size_t>(S); ++idx) {
    double v = Pr[idx];
    if (v <= 0.0) {
      S_orig[idx] = 0u;
    } else if (n_bins == 2) {
      S_orig[idx] = 1u;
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
  // This state is allocated per worker independently of the current tree pass.
  const bool track_cur_logq = (clade_rule == 0 && (dequant_mode == 0 || group_mode > 0));
  size_t worker_bytes = Pr.size() * (sizeof(uint8_t) + sizeof(double) *
    (1ULL + static_cast<size_t>(track_cur_logq) +
     (dequant_mode == 1 ? 1ULL + static_cast<size_t>(clade_rule == 0) : 0ULL)));
  if (dequant_mode == 1) {
    for (const auto& stratum : stratum_pools) {
      worker_bytes += stratum.size() * (group_mode == 0 ?
        sizeof(double) * (1ULL + static_cast<size_t>(clade_rule == 0)) : 2ULL * sizeof(size_t));
    }
  }
  const size_t RAM_BUDGET = fb_mem::resolve_ram_budget_bytes(ram_budget_mb);
  const size_t worker_budget = std::max(RAM_BUDGET, worker_bytes);
  nt = static_cast<int>(std::min(static_cast<size_t>(nt), worker_budget / worker_bytes));
  const double* logq_orig_ptr = (clade_rule == 0) ? Logq_orig.data() : nullptr;

  // Step 1: Compute observed clade ranges ONCE on Pr across all U unique clades
  std::vector<double> obs_cl_rng(U, 0.0), obs_inv_rng(U, 0.0);
  {
    std::vector<double> nv(U), cp(U);
    for (size_t i = 0; i < no; ++i) {
      const double ai = av[i];
      fbmp::eval_dag_prob_row(
        dag, Pr.data() + i * static_cast<size_t>(S),
        (logq_orig_ptr != nullptr) ? (logq_orig_ptr + i * static_cast<size_t>(S)) : nullptr,
        clade_rule, nv, cp);
      for (size_t u = 0; u < U; ++u) obs_cl_rng[u] += cp[u] * ai;
    }
    for (size_t u = 0; u < U; ++u) {
      obs_inv_rng[u] = (obs_cl_rng[u] > 0.0) ? (1.0 / obs_cl_rng[u]) : 0.0;
    }
  }

  // Step 2: Exact cell-chunked observed posterior quantiles across ALL M trees
  NumericVector pe_q025(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector pe_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector pe_q975(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector pea_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpe_q025(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpe_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpe_q975(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpd_q025(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpd_q500(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector rpd_q975(static_cast<R_xlen_t>(no), NA_REAL);

  {
    std::vector<std::vector<double>> w_o_all(M), w_a_all(M);
    for (size_t m = 0; m < M; ++m) {
      const auto& tr = dag.trees[m];
      const size_t ne = tr.clade_id.size();
      w_o_all[m].resize(ne);
      w_a_all[m].resize(ne);
      for (size_t e = 0; e < ne; ++e) {
        double inv = obs_inv_rng[static_cast<size_t>(tr.clade_id[e])];
        w_o_all[m][e] = tr.lo[e] * inv;
        w_a_all[m][e] = tr.la[e] * inv;
      }
    }

    std::vector<double> nv(U), cp(U);
    std::vector<double> v_pe(M), v_pea(M), v_rpe(M), v_rpd(M), sort_buf;
    sort_buf.reserve(M);

    auto q3_of = [&](const std::vector<double>& arr, double& q025, double& q500, double& q975) {
      sort_buf.clear();
      for (size_t m = 0; m < M; ++m) {
        if (std::isfinite(arr[m])) sort_buf.push_back(arr[m]);
      }
      std::sort(sort_buf.begin(), sort_buf.end());
      q025 = fbmp::r_quantile_type7(sort_buf, 0.025);
      q500 = fbmp::r_quantile_type7(sort_buf, 0.500);
      q975 = fbmp::r_quantile_type7(sort_buf, 0.975);
    };

    for (size_t i = 0; i < no; ++i) {
      fbmp::eval_dag_prob_row(
        dag, Pr.data() + i * static_cast<size_t>(S),
        (logq_orig_ptr != nullptr) ? (logq_orig_ptr + i * static_cast<size_t>(S)) : nullptr,
        clade_rule, nv, cp);
      for (size_t m = 0; m < M; ++m) {
        const auto& tr = dag.trees[m];
        const size_t ne = tr.clade_id.size();
        const int32_t* cids = tr.clade_id.data();
        const double* wo = w_o_all[m].data();
        const double* wa = w_a_all[m].data();
        const double* lo = tr.lo.data();
        const double* la = tr.la.data();
        double po_v = 0.0, pa_v = 0.0, pdo_v = 0.0, pda_v = 0.0;
        for (size_t e = 0; e < ne; ++e) {
          double cie = cp[static_cast<size_t>(cids[e])];
          po_v  += cie * wo[e];
          pa_v  += cie * wa[e];
          pdo_v += cie * lo[e];
          pda_v += cie * la[e];
        }
        v_pe[m]  = po_v;
        v_pea[m] = pa_v;
        v_rpe[m] = (pa_v > 0.0) ? (po_v / pa_v) : NA_REAL;
        v_rpd[m] = (pda_v > 0.0) ? (pdo_v / pda_v) : NA_REAL;
      }
      const R_xlen_t ri = static_cast<R_xlen_t>(i);
      q3_of(v_pe,  pe_q025[ri],  pe_q500[ri],  pe_q975[ri]);
      sort_buf.clear();
      for (size_t m = 0; m < M; ++m) if (std::isfinite(v_pea[m])) sort_buf.push_back(v_pea[m]);
      std::sort(sort_buf.begin(), sort_buf.end());
      pea_q500[ri] = fbmp::r_quantile_type7(sort_buf, 0.500);
      q3_of(v_rpe, rpe_q025[ri], rpe_q500[ri], rpe_q975[ri]);
      q3_of(v_rpd, rpd_q025[ri], rpd_q500[ri], rpd_q975[ri]);
    }
  }

  // Step 3: Configurable-budget block-partitioned quantised Curveball null randomisations
  const bool use_u16 = (n_rand <= 65000);
  const size_t cnt_bytes = use_u16 ? sizeof(uint16_t) : sizeof(int32_t);
  const size_t n_blocks = (no + 63ULL) / 64ULL;
  const size_t padded_no = n_blocks * 64ULL;
  const size_t bytes_per_tree = std::max<size_t>(
    1ULL,
    3ULL * no * sizeof(double) + padded_no * 4ULL * cnt_bytes
  );
  const double eff_budget_mb = static_cast<double>(RAM_BUDGET) / 1048576.0;
  const size_t max_trees_budget = std::max<size_t>(1ULL, RAM_BUDGET / bytes_per_tree);
  const size_t pass_size = std::min({M, max_trees_budget, tree_cap});
  const size_t n_passes_used = (M + pass_size - 1ULL) / pass_size;

  const size_t cp_cache_bytes = (no > 0 && U > 0 && no <= (std::numeric_limits<size_t>::max() / U) / sizeof(double))
                                  ? (no * U * sizeof(double))
                                  : std::numeric_limits<size_t>::max();
  const bool use_cp_cache = (cp_cache_bytes <= (32ULL * 1024ULL * 1024ULL) / static_cast<size_t>(nt));

  std::vector<int32_t> class_counts(no * 6ULL, 0);
  std::vector<double> sum_p_peo(no, 0.0), sum_p_pea(no, 0.0);
  std::vector<double> sum_p_rhi(no, 0.0), sum_p_rlo(no, 0.0);
  std::vector<int32_t> cnt_p_rpe(no, 0);

  IntegerMatrix per_tree_codes(return_per_tree ? static_cast<int>(no) : 0,
                               return_per_tree ? static_cast<int>(M)  : 0);
  int* ptc_ptr = return_per_tree ? INTEGER(per_tree_codes) : nullptr;

  const int base_per = n_rand / nc;
  const int rem_per  = n_rand % nc;
  const int P_pairs  = n_bins * (n_bins - 1) / 2;
  const double inv_den = 1.0 / static_cast<double>(n_rand + 1);
  const double half_a  = alpha * 0.5;

  // Deterministic per-chain trade-mobility diagnostics (recorded on pass 0 only; 1T == 8T identical)
  std::vector<uint64_t> ch_attempted(static_cast<size_t>(nc), 0ULL);
  std::vector<uint64_t> ch_effective(static_cast<size_t>(nc), 0ULL);
  std::vector<uint8_t>  ch_moved(static_cast<size_t>(nc) * no, 0u);

  for (size_t m0 = 0; m0 < M; m0 += pass_size) {
    const size_t m1 = std::min(M, m0 + pass_size);
    const size_t bm_cnt = m1 - m0;

    std::vector<double> pass_obs_peo(bm_cnt * no, 0.0);
    std::vector<double> pass_obs_pea(bm_cnt * no, 0.0);
    std::vector<double> pass_obs_rpe(bm_cnt * no, NA_REAL);

    {
      std::vector<std::vector<double>> wo_p(bm_cnt), wa_p(bm_cnt);
      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        const auto& tr = dag.trees[m0 + dm];
        const size_t ne = tr.clade_id.size();
        wo_p[dm].resize(ne);
        wa_p[dm].resize(ne);
        for (size_t e = 0; e < ne; ++e) {
          double inv = obs_inv_rng[static_cast<size_t>(tr.clade_id[e])];
          wo_p[dm][e] = tr.lo[e] * inv;
          wa_p[dm][e] = tr.la[e] * inv;
        }
      }
      std::vector<double> nv(U), cp(U);
      for (size_t i = 0; i < no; ++i) {
        fbmp::eval_dag_prob_row(
          dag, Pr.data() + i * static_cast<size_t>(S),
          (logq_orig_ptr != nullptr) ? (logq_orig_ptr + i * static_cast<size_t>(S)) : nullptr,
          clade_rule, nv, cp);
        for (size_t dm = 0; dm < bm_cnt; ++dm) {
          const auto& tr = dag.trees[m0 + dm];
          const size_t ne = tr.clade_id.size();
          const int32_t* cids = tr.clade_id.data();
          const double* wo = wo_p[dm].data();
          const double* wa = wa_p[dm].data();
          double po_v = 0.0, pa_v = 0.0;
          for (size_t e = 0; e < ne; ++e) {
            double cie = cp[static_cast<size_t>(cids[e])];
            po_v += cie * wo[e];
            pa_v += cie * wa[e];
          }
          pass_obs_peo[dm * no + i] = po_v;
          pass_obs_pea[dm * no + i] = pa_v;
          pass_obs_rpe[dm * no + i] = (pa_v > 0.0) ? (po_v / pa_v) : NA_REAL;
        }
      }
    }

    const size_t flat_cnt = n_blocks * bm_cnt * 4ULL * 64ULL;
    std::vector<uint16_t> glob_u16;
    std::vector<int32_t>  glob_i32;
    if (use_u16) glob_u16.assign(flat_cnt, 0u);
    else         glob_i32.assign(flat_cnt, 0);
    std::array<std::mutex, 64> blk_locks;
    std::array<std::mutex, 64>* blk_locks_ptr = (nt > 1) ? &blk_locks : nullptr;

    auto run_chains = [&](auto* glob_ptr) {
      using CounterT = typename std::remove_pointer<decltype(glob_ptr)>::type;
      fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1)
#endif
      {
        bool local_ok = true;
        std::vector<uint8_t> cur_bin;
        std::vector<double>  cur_val;
        std::vector<double>  cur_logq;
        std::vector<double>  eval_buf;
        std::vector<double>  eval_logq_buf;
        std::vector<std::vector<double>> loc_pools;
        std::vector<std::vector<double>> loc_logq_pools;
        std::vector<size_t> pool_pos;
        std::vector<int> col_buf, diff_cols, p_head, p_next, p_k1;
        std::vector<std::vector<int>> adj;
        std::vector<uint64_t> tile_keys_buf;
        std::vector<std::pair<uint64_t, uint32_t>> tile_ord_buf;
        fbmp::GroupBuckets rep_gb;
        std::vector<std::vector<size_t>> grp_stratum_idx;
        std::vector<double> cl_rng, inv_cl_rng, nv, cp, cp_cache;
        std::vector<std::vector<double>> wo_p, wa_p;
        std::vector<uint64_t> blk_masks;
        try {
          cur_bin.resize(no * static_cast<size_t>(S));
          cur_val.resize(no * static_cast<size_t>(S));
          if (track_cur_logq) cur_logq.resize(no * static_cast<size_t>(S));
          if (dequant_mode == 1) {
            eval_buf.resize(no * static_cast<size_t>(S), 0.0);
            if (clade_rule == 0) eval_logq_buf.resize(no * static_cast<size_t>(S), 0.0);
            pool_pos.resize(static_cast<size_t>(n_bins), 0ULL);
          }
          p_head.assign(static_cast<size_t>(P_pairs), -1);
          p_next.assign(static_cast<size_t>(S), -1);
          p_k1.assign(static_cast<size_t>(P_pairs), 0);
          adj.resize(static_cast<size_t>(n_bins));
          col_buf.reserve(static_cast<size_t>(S));
          diff_cols.reserve(static_cast<size_t>(S));
          grp_stratum_idx.resize(static_cast<size_t>(n_bins));
          cl_rng.resize(U);
          inv_cl_rng.resize(U);
          nv.resize(U);
          cp.resize(U);
          if (use_cp_cache) cp_cache.resize(no * U);
          wo_p.resize(bm_cnt);
          wa_p.resize(bm_cnt);
          for (size_t dm = 0; dm < bm_cnt; ++dm) {
            const size_t ne = dag.trees[m0 + dm].clade_id.size();
            wo_p[dm].resize(ne);
            wa_p[dm].resize(ne);
          }
          blk_masks.resize(bm_cnt * 4ULL, 0ULL);
        } catch (...) {
          local_ok = false;
          omp_err.capture();
        }

#ifdef _OPENMP
#pragma omp for schedule(static, 1)
#endif
        for (int c = 0; c < nc; ++c) {
          if (!local_ok || omp_err.has_error()) continue;
          try {
          const int my_r = base_per + (c < rem_per ? 1 : 0);
          if (my_r <= 0) continue;
          const int rep_base = c * base_per + std::min(c, rem_per);

          fbmp::Xoshiro256MP rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(c + 1) * 1000003ULL);
          if (group_mode <= 1) {
            cur_bin = S_orig;
            cur_val = Pr;
            if (track_cur_logq) cur_logq = Logq_orig;
          }
          if (dequant_mode == 1 && group_mode == 0) {
            loc_pools = stratum_pools;
            if (clade_rule == 0) loc_logq_pools = stratum_logq_pools;
          }

          const bool rec_diag = (m0 == 0ULL);
          uint8_t* my_moved = rec_diag ? (ch_moved.data() + static_cast<size_t>(c) * no) : nullptr;
          uint64_t* my_att = rec_diag ? (ch_attempted.data() + static_cast<size_t>(c)) : nullptr;
          uint64_t* my_eff = rec_diag ? (ch_effective.data() + static_cast<size_t>(c)) : nullptr;
          auto do_trades = [&](int n_tr, const fbmp::GroupBuckets* gb_ptr, fbmp::Xoshiro256MP& r_gen) {
            if (no < 2ULL || n_tr <= 0) return;
            if (gb_ptr == nullptr) {
              for (int t = 0; t < n_tr; ++t) {
                size_t i1 = static_cast<size_t>(r_gen.next_below(static_cast<uint64_t>(no)));
                size_t i2 = static_cast<size_t>(r_gen.next_below(static_cast<uint64_t>(no - 1ULL)));
                if (i2 >= i1) ++i2;
                uint8_t* b1 = cur_bin.data() + i1 * static_cast<size_t>(S);
                uint8_t* b2 = cur_bin.data() + i2 * static_cast<size_t>(S);
                double*  v1 = cur_val.data() + i1 * static_cast<size_t>(S);
                double*  v2 = cur_val.data() + i2 * static_cast<size_t>(S);
                double* lq1 = track_cur_logq ? (cur_logq.data() + i1 * static_cast<size_t>(S)) : nullptr;
                double* lq2 = track_cur_logq ? (cur_logq.data() + i2 * static_cast<size_t>(S)) : nullptr;
                if (my_att) *my_att += 1ULL;
                bool mv_pair = fbmp::quantize_curveball_trade(b1, b2, v1, v2, lq1, lq2, S, n_bins, r_gen, col_buf, p_head, p_next, p_k1);
                bool mv_tri  = false;
                size_t tr_rows[3] = {0ULL, 0ULL, 0ULL};
                if (n_bins > 2) {
                  if (fbmp::quantize_cycle_trade(b1, b2, v1, v2, lq1, lq2, S, n_bins, r_gen, diff_cols, adj)) mv_pair = true;
                  if (no >= 3ULL && S >= 2) {
                    mv_tri = fbmp::quantize_3row_colswap(cur_bin.data(), cur_val.data(),
                                                         track_cur_logq ? cur_logq.data() : nullptr,
                                                         no, S, n_bins, r_gen, tr_rows);
                  }
                }
                if (my_eff && (mv_pair || mv_tri)) {
                  *my_eff += 1ULL;
                  if (mv_pair) { my_moved[i1] = 1u; my_moved[i2] = 1u; }
                  if (mv_tri)  { my_moved[tr_rows[0]] = 1u; my_moved[tr_rows[1]] = 1u; my_moved[tr_rows[2]] = 1u; }
                }
              }
            } else {
              if (gb_ptr->total_pairs == 0ULL) return;
              for (int t = 0; t < n_tr; ++t) {
                size_t i1 = 0ULL, i2 = 0ULL;
                if (!gb_ptr->pick_pair(r_gen, i1, i2)) break;
                uint8_t* b1 = cur_bin.data() + i1 * static_cast<size_t>(S);
                uint8_t* b2 = cur_bin.data() + i2 * static_cast<size_t>(S);
                double*  v1 = cur_val.data() + i1 * static_cast<size_t>(S);
                double*  v2 = cur_val.data() + i2 * static_cast<size_t>(S);
                double* lq1 = track_cur_logq ? (cur_logq.data() + i1 * static_cast<size_t>(S)) : nullptr;
                double* lq2 = track_cur_logq ? (cur_logq.data() + i2 * static_cast<size_t>(S)) : nullptr;
                if (my_att) *my_att += 1ULL;
                bool mv_pair = fbmp::quantize_curveball_trade(b1, b2, v1, v2, lq1, lq2, S, n_bins, r_gen, col_buf, p_head, p_next, p_k1);
                bool mv_tri  = false;
                size_t rr[3] = {0ULL, 0ULL, 0ULL};
                if (n_bins > 2) {
                  if (fbmp::quantize_cycle_trade(b1, b2, v1, v2, lq1, lq2, S, n_bins, r_gen, diff_cols, adj)) mv_pair = true;
                  if (S >= 2 && gb_ptr->total_triples > 0ULL) {
                    if (gb_ptr->pick_triple(r_gen, rr)) {
                      mv_tri = fbmp::quantize_3row_colswap_rows(cur_bin.data(), cur_val.data(),
                                                                track_cur_logq ? cur_logq.data() : nullptr,
                                                                rr, S, r_gen);
                    }
                  }
                }
                if (my_eff && (mv_pair || mv_tri)) {
                  *my_eff += 1ULL;
                  if (mv_pair) { my_moved[i1] = 1u; my_moved[i2] = 1u; }
                  if (mv_tri)  { my_moved[rr[0]] = 1u; my_moved[rr[1]] = 1u; my_moved[rr[2]] = 1u; }
                }
              }
            }
          };

          if (group_mode == 0) {
            do_trades(burnin_trades, nullptr, rng);
          } else if (group_mode == 1) {
            do_trades(burnin_trades, &static_gb, rng);
          }

          for (int r = 0; r < my_r; ++r) {
            const fbmp::GroupBuckets* active_gb = nullptr;
            fbmp::Xoshiro256MP rep_rng(0ULL);
            fbmp::Xoshiro256MP* cur_rng_ptr = &rng;
            if (group_mode == 0) {
              if (r > 0) do_trades(thin_trades, nullptr, rng);
            } else if (group_mode == 1) {
              if (r > 0) do_trades(thin_trades, &static_gb, rng);
              active_gb = &static_gb;
            } else {
              const int g_rep = rep_base + r;
              rep_rng = fbmp::Xoshiro256MP(
                static_cast<uint64_t>(seed) + static_cast<uint64_t>(g_rep + 1) * 2654435761ULL
              );
              cur_rng_ptr = &rep_rng;
              cur_bin = S_orig;
              cur_val = Pr;
              if (track_cur_logq) cur_logq = Logq_orig;
              fbmp::build_random_tile_buckets(
                group_mode, ox_ptr, oy_ptr, no, tile_xmin, tile_ymin, tile_dx, tile_dy,
                rep_rng, tile_keys_buf, tile_ord_buf, rep_gb
              );
              do_trades(burnin_trades, &rep_gb, rep_rng);
              active_gb = &rep_gb;
            }

            const double* eval_ptr = cur_val.data();
            const double* eval_logq_ptr = track_cur_logq ? cur_logq.data() : nullptr;
            if (dequant_mode == 1) {
              if (group_mode == 0) {
                for (int b = 1; b < n_bins; ++b) {
                  auto& vp = loc_pools[static_cast<size_t>(b)];
                  double* lp = (clade_rule == 0) ? loc_logq_pools[static_cast<size_t>(b)].data() : nullptr;
                  for (size_t k = vp.size(); k > 1ULL; --k) {
                    size_t j = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(k)));
                    std::swap(vp[k - 1ULL], vp[j]);
                    if (lp != nullptr) std::swap(lp[k - 1ULL], lp[j]);
                  }
                  pool_pos[static_cast<size_t>(b)] = 0ULL;
                }
                if (clade_rule == 0) {
                  for (size_t idx = 0; idx < no * static_cast<size_t>(S); ++idx) {
                    uint8_t b = cur_bin[idx];
                    if (b == 0u) {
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
                    if (b == 0u) {
                      eval_buf[idx] = 0.0;
                    } else {
                      size_t& pp = pool_pos[static_cast<size_t>(b)];
                      eval_buf[idx] = loc_pools[static_cast<size_t>(b)][pp++];
                    }
                  }
                }
              } else {
                eval_buf = cur_val;
                if (clade_rule == 0) eval_logq_buf = cur_logq;
                const size_t G = active_gb->grp_off.size() - 1ULL;
                for (size_t g = 0; g < G; ++g) {
                  for (int b = 1; b < n_bins; ++b) grp_stratum_idx[static_cast<size_t>(b)].clear();
                  for (size_t p = active_gb->grp_off[g]; p < active_gb->grp_off[g + 1ULL]; ++p) {
                    size_t row_i = static_cast<size_t>(active_gb->grp_members[p]);
                    size_t base_idx = row_i * static_cast<size_t>(S);
                    for (int s = 0; s < S; ++s) {
                      uint8_t b = cur_bin[base_idx + static_cast<size_t>(s)];
                      if (b > 0u) grp_stratum_idx[static_cast<size_t>(b)].push_back(base_idx + static_cast<size_t>(s));
                    }
                  }
                  for (int b = 1; b < n_bins; ++b) {
                    auto& idxs = grp_stratum_idx[static_cast<size_t>(b)];
                    for (size_t k = idxs.size(); k > 1ULL; --k) {
                      size_t j = static_cast<size_t>(cur_rng_ptr->next_below(static_cast<uint64_t>(k)));
                      std::swap(eval_buf[idxs[k - 1ULL]], eval_buf[idxs[j]]);
                      if (clade_rule == 0) std::swap(eval_logq_buf[idxs[k - 1ULL]], eval_logq_buf[idxs[j]]);
                    }
                  }
                }
                if (clade_rule == 0) eval_logq_ptr = eval_logq_buf.data();
              }
              eval_ptr = eval_buf.data();
            }

            // Pass 1: unique clade ranges ONCE across all bm_cnt trees (caching cp if bounded)
            cl_rng.assign(U, 0.0);
            for (size_t i = 0; i < no; ++i) {
              const double ai = av[i];
              fbmp::eval_dag_prob_row(
                dag, eval_ptr + i * static_cast<size_t>(S),
                (eval_logq_ptr != nullptr) ? (eval_logq_ptr + i * static_cast<size_t>(S)) : nullptr,
                clade_rule, nv, cp);
              if (use_cp_cache) {
                std::memcpy(cp_cache.data() + i * U, cp.data(), U * sizeof(double));
              }
              for (size_t u = 0; u < U; ++u) cl_rng[u] += cp[u] * ai;
            }
            for (size_t u = 0; u < U; ++u) {
              inv_cl_rng[u] = (cl_rng[u] > 0.0) ? (1.0 / cl_rng[u]) : 0.0;
            }
            for (size_t dm = 0; dm < bm_cnt; ++dm) {
              const auto& tr = dag.trees[m0 + dm];
              const size_t ne = tr.clade_id.size();
              for (size_t e = 0; e < ne; ++e) {
                double inv = inv_cl_rng[static_cast<size_t>(tr.clade_id[e])];
                wo_p[dm][e] = tr.lo[e] * inv;
                wa_p[dm][e] = tr.la[e] * inv;
              }
            }

            // Pass 2: 64-cell block-partitioned exceedance reduction (reuses cp_cache when available)
            for (size_t b = 0; b < n_blocks; ++b) {
              const size_t i0 = b * 64ULL;
              const size_t len = std::min<size_t>(64ULL, no - i0);
              std::memset(blk_masks.data(), 0, bm_cnt * 4ULL * sizeof(uint64_t));
              for (size_t k = 0; k < len; ++k) {
                const size_t i = i0 + k;
                const uint64_t bit = 1ULL << k;
                const double* cp_row;
                if (use_cp_cache) {
                  cp_row = cp_cache.data() + i * U;
                } else {
                  fbmp::eval_dag_prob_row(
                    dag, eval_ptr + i * static_cast<size_t>(S),
                    (eval_logq_ptr != nullptr) ? (eval_logq_ptr + i * static_cast<size_t>(S)) : nullptr,
                    clade_rule, nv, cp);
                  cp_row = cp.data();
                }
                for (size_t dm = 0; dm < bm_cnt; ++dm) {
                  const auto& tr = dag.trees[m0 + dm];
                  const size_t ne = tr.clade_id.size();
                  const int32_t* cids = tr.clade_id.data();
                  const double* wo = wo_p[dm].data();
                  const double* wa = wa_p[dm].data();
                  double po_v = 0.0, pa_v = 0.0;
                  for (size_t e = 0; e < ne; ++e) {
                    double cie = cp_row[static_cast<size_t>(cids[e])];
                    po_v += cie * wo[e];
                    pa_v += cie * wa[e];
                  }
                  const size_t idx_mi = dm * no + i;
                  const double opo = pass_obs_peo[idx_mi];
                  const double opa = pass_obs_pea[idx_mi];
                  const double orp = pass_obs_rpe[idx_mi];
                  uint64_t* dm_m = blk_masks.data() + dm * 4ULL;
                  if (po_v >= opo - fbmp::rel_tol(opo, po_v)) dm_m[0] |= bit;
                  if (pa_v >= opa - fbmp::rel_tol(opa, pa_v)) dm_m[1] |= bit;
                  if (std::isfinite(orp) && pa_v > 0.0) {
                    const double rpe = po_v / pa_v;
                    const double tr_tol = fbmp::rel_tol(orp, rpe);
                    if (rpe >= orp - tr_tol) dm_m[2] |= bit;
                    if (rpe <= orp + tr_tol) dm_m[3] |= bit;
                  }
                }
              }

              CounterT* blk_dst = glob_ptr + (b * bm_cnt) * 4ULL * 64ULL;
              if (blk_locks_ptr != nullptr) {
                std::lock_guard<std::mutex> lk((*blk_locks_ptr)[b & 63ULL]);
                for (size_t q = 0; q < bm_cnt * 4ULL; ++q) {
                  uint64_t u = blk_masks[q];
                  CounterT* dst = blk_dst + q * 64ULL;
                  while (u) {
                    dst[static_cast<size_t>(fbmp::ctz64(u))] += static_cast<CounterT>(1);
                    u &= (u - 1ULL);
                  }
                }
              } else {
                for (size_t q = 0; q < bm_cnt * 4ULL; ++q) {
                  uint64_t u = blk_masks[q];
                  CounterT* dst = blk_dst + q * 64ULL;
                  while (u) {
                    dst[static_cast<size_t>(fbmp::ctz64(u))] += static_cast<CounterT>(1);
                    u &= (u - 1ULL);
                  }
                }
              }
            }
          }
          } catch (...) {
            omp_err.capture();
          }
        }
      }
      omp_err.rethrow_if_error();
    };

    if (use_u16) run_chains(glob_u16.data());
    else         run_chains(glob_i32.data());

    auto get_cnt = [&](size_t b, size_t dm, size_t c_idx, size_t k) -> int32_t {
      const size_t pos = ((b * bm_cnt + dm) * 4ULL + c_idx) * 64ULL + k;
      return use_u16 ? static_cast<int32_t>(glob_u16[pos]) : glob_i32[pos];
    };

    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const size_t m = m0 + dm;
      const double* orp = pass_obs_rpe.data() + dm * no;
      for (size_t i = 0; i < no; ++i) {
        const size_t b = i >> 6;
        const size_t k = i & 63ULL;
        const int32_t go = get_cnt(b, dm, 0ULL, k);
        const int32_t ga = get_cnt(b, dm, 1ULL, k);
        const int32_t gr = get_cnt(b, dm, 2ULL, k);
        const int32_t lr = get_cnt(b, dm, 3ULL, k);

        // Exact * inv_den matching canape_prob_quantize_cpp bit-for-bit!
        const double p_peo = static_cast<double>(go + 1) * inv_den;
        const double p_pea = static_cast<double>(ga + 1) * inv_den;
        const bool rpe_fin = std::isfinite(orp[i]);
        const double p_rhi = rpe_fin ? (static_cast<double>(gr + 1) * inv_den) : NA_REAL;
        const double p_rlo = rpe_fin ? (static_cast<double>(lr + 1) * inv_den) : NA_REAL;

        const bool sig_any  = (p_peo <= alpha) || (p_pea <= alpha);
        const bool sig_both = (p_peo <= alpha_super) && (p_pea <= alpha_super);
        int code = 1;
        if (sig_any)  code = 4;
        if (sig_both) code = 5;
        if (sig_any && rpe_fin && (p_rlo <= half_a)) code = 2;
        if (sig_any && rpe_fin && (p_rhi <= half_a)) code = 3;

        class_counts[i * 6ULL + static_cast<size_t>(code)] += 1;
        if (return_per_tree) ptc_ptr[m * no + i] = code;

        sum_p_peo[i] += p_peo;
        sum_p_pea[i] += p_pea;
        if (rpe_fin) {
          sum_p_rhi[i] += p_rhi;
          sum_p_rlo[i] += p_rlo;
          cnt_p_rpe[i] += 1;
        }
      }
    }
  }

  NumericVector P_Unocc(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_NS(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Neo(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Paleo(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Mixed(static_cast<R_xlen_t>(no), 0.0);
  NumericVector P_Super(static_cast<R_xlen_t>(no), 0.0);
  IntegerVector modal_code(static_cast<R_xlen_t>(no), 1);
  NumericVector class_stab(static_cast<R_xlen_t>(no), 0.0);
  NumericVector class_ent(static_cast<R_xlen_t>(no), 0.0);
  NumericVector p_peo_out(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector p_pea_out(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector p_rhi_out(static_cast<R_xlen_t>(no), NA_REAL);
  NumericVector p_rlo_out(static_cast<R_xlen_t>(no), NA_REAL);

  const double inv_M = 1.0 / static_cast<double>(M);
  const double inv_log5 = 1.0 / std::log(5.0);

  for (size_t i = 0; i < no; ++i) {
    const int32_t* cc = class_counts.data() + i * 6ULL;
    const R_xlen_t ri = static_cast<R_xlen_t>(i);
    P_Unocc[ri] = 0.0;
    P_NS[ri]    = static_cast<double>(cc[1]) * inv_M;
    P_Neo[ri]   = static_cast<double>(cc[2]) * inv_M;
    P_Paleo[ri] = static_cast<double>(cc[3]) * inv_M;
    P_Mixed[ri] = static_cast<double>(cc[4]) * inv_M;
    P_Super[ri] = static_cast<double>(cc[5]) * inv_M;

    int best_k = 1;
    int32_t best_c = cc[1];
    for (int k = 2; k <= 5; ++k) {
      if (cc[k] > best_c) { best_c = cc[k]; best_k = k; }
    }
    modal_code[ri] = best_k;
    class_stab[ri] = static_cast<double>(best_c) * inv_M;

    double ent = 0.0;
    for (int k = 1; k <= 5; ++k) {
      if (cc[k] > 0) {
        double pk = static_cast<double>(cc[k]) * inv_M;
        ent -= pk * std::log(pk);
      }
    }
    double norm_ent = ent * inv_log5;
    if (norm_ent < 0.0) norm_ent = 0.0;
    if (norm_ent > 1.0) norm_ent = 1.0;
    class_ent[ri] = norm_ent;

    p_peo_out[ri] = sum_p_peo[i] * inv_M;
    p_pea_out[ri] = sum_p_pea[i] * inv_M;
    if (cnt_p_rpe[i] > 0) {
      double inv_c = 1.0 / static_cast<double>(cnt_p_rpe[i]);
      p_rhi_out[ri] = sum_p_rhi[i] * inv_c;
      p_rlo_out[ri] = sum_p_rlo[i] * inv_c;
    }
  }

  uint64_t tot_attempted = 0ULL, tot_effective = 0ULL;
  for (int c = 0; c < nc; ++c) {
    tot_attempted += ch_attempted[static_cast<size_t>(c)];
    tot_effective += ch_effective[static_cast<size_t>(c)];
  }
  int n_movable = 0;
  for (size_t i = 0; i < no; ++i) {
    bool mv = false;
    for (int c = 0; c < nc; ++c) {
      if (ch_moved[static_cast<size_t>(c) * no + i]) { mv = true; break; }
    }
    if (mv) ++n_movable;
  }
  double frozen_frac = (no > 0ULL) ? (1.0 - static_cast<double>(n_movable) / static_cast<double>(no)) : 0.0;

  List fixed = List::create(
    _["P_Unoccupied"]         = P_Unocc,
    _["P_NS"]                 = P_NS,
    _["P_Neo"]                = P_Neo,
    _["P_Paleo"]              = P_Paleo,
    _["P_Mixed"]              = P_Mixed,
    _["P_Super"]              = P_Super,
    _["modal_code"]           = modal_code,
    _["class_stability"]      = class_stab,
    _["class_entropy"]        = class_ent,
    _["PE_obs_q025"]          = pe_q025,
    _["PE_obs_q500"]          = pe_q500,
    _["PE_obs_q975"]          = pe_q975,
    _["PE_alt_q500"]          = pea_q500,
    _["RPE_q025"]             = rpe_q025,
    _["RPE_q500"]             = rpe_q500,
    _["RPE_q975"]             = rpe_q975,
    _["RPD_q025"]             = rpd_q025,
    _["RPD_q500"]             = rpd_q500,
    _["RPD_q975"]             = rpd_q975,
    _["p_pe_o_hi"]            = p_peo_out,
    _["p_pe_a_hi"]            = p_pea_out,
    _["p_rpe_hi"]             = p_rhi_out,
    _["p_rpe_lo"]             = p_rlo_out,
    _["n_unique_clades"]      = static_cast<int>(U),
    _["n_total_edges"]        = static_cast<int>(dag.total_edges),
    _["pass_size_used"]       = static_cast<int>(pass_size),
    _["n_passes_used"]        = static_cast<int>(n_passes_used),
    _["ram_budget_mb_used"]   = eff_budget_mb,
    _["attempted_trades"]     = static_cast<double>(tot_attempted),
    _["effective_trades"]     = static_cast<double>(tot_effective),
    _["n_movable_cells"]      = n_movable,
    _["frozen_cell_fraction"] = frozen_frac
  );
  fb::NamedResult out(fixed, 3 + return_per_tree);
  if (return_per_tree) out.add("per_tree_codes", per_tree_codes);
  out.add("dequant_workers_limit", nt);
  out.add("dequant_bytes_per_worker", static_cast<double>(worker_bytes));
  out.add("dequant_workspace_budget_bytes", static_cast<double>(worker_budget));
  return out.finish();
}

// ============================================================================
// Phylogenetic SES multiPhylo (biodiv_ses_phylo: tip_shuffle / curveball / spatial_swap)
// Shares every null occupancy matrix / tip permutation across all M trees,
// deduplicates unique clades for PD/PE, and streams deterministic per-chain
// Chan-Welford summaries into posterior SES quantiles + P_overdisp / P_clust.
// ============================================================================
namespace fbmp {

struct TreeCophMP {
  std::vector<double> D;
  std::vector<int>    nbr_id;
  std::vector<double> nbr_d;
};

struct TailCntMP {
  int ge = 0, le = 0, n = 0;
  inline void add(double x, double obs) noexcept {
    if (!std::isfinite(obs) || !std::isfinite(x)) return;
    ++n;
    double tol = 1e-12 * std::max(std::abs(obs), std::abs(x));
    if (x >= obs - tol) ++ge;
    if (x <= obs + tol) ++le;
  }
  inline void merge(const TailCntMP& o) noexcept {
    ge += o.ge;
    le += o.le;
    n  += o.n;
  }
};

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_mp_eval_pd_pe_impl(
    const UniqueCladeDAG& dag,
    const uint64_t* mat_b,
    const uint64_t* base_bits,
    const double* base_area,
    const uint64_t* pre_sp_blocks,
    bool use_dedup,
    size_t M_rows,
    int n_sp,
    size_t W,
    size_t n_blocks,
    int null_model,
    bool compute_pd,
    bool compute_pe,
    bool cache_blocks,
    const double* tree_mean_el_opt,
    const int* perm_opt,
    size_t m0,
    size_t bm_cnt,
    std::vector<uint64_t>& sp_mask,
    std::vector<uint64_t>& block_cmasks,
    std::vector<double>& cl_rng,
    std::vector<double>& inv_cl_rng,
    std::vector<double>& w_pe,
    std::vector<double>& pd_all,
    std::vector<double>& pe_all,
    std::vector<double>* pe_alt_all_opt,
    std::vector<double>* rpe_all_opt) {
  const size_t U = dag.U;
  const bool use_pre = (use_dedup && mat_b == base_bits);
  if (compute_pe) cl_rng.assign(U, 0.0);

  auto eval_block_dag = [&](size_t b, size_t i0, size_t len, uint64_t full_m, uint64_t* bm) noexcept {
    if (perm_opt != nullptr) {
      const uint64_t* sp_ptr;
      if (use_pre) {
        sp_ptr = pre_sp_blocks + b * static_cast<size_t>(n_sp);
      } else {
        transpose_block_64(mat_b, i0, len, W, n_sp, sp_mask.data());
        sp_ptr = sp_mask.data();
      }
      for (int s = 0; s < n_sp; ++s) {
        bm[static_cast<size_t>(s)] = sp_ptr[static_cast<size_t>(perm_opt[s])] & full_m;
      }
      eval_dag_block_64(dag, bm, full_m, bm);
    } else if (use_pre) {
      eval_dag_block_64(dag, pre_sp_blocks + b * static_cast<size_t>(n_sp), full_m, bm);
    } else {
      transpose_block_64(mat_b, i0, len, W, n_sp, bm);
      eval_dag_block_64(dag, bm, full_m, bm);
    }
  };

  // Pass 1: shared transpose + DAG OR (+ clade ranges if PE)
  for (size_t b = 0; b < n_blocks; ++b) {
    const size_t i0 = b * 64ULL;
    const size_t len = std::min<size_t>(64ULL, M_rows - i0);
    const uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
    uint64_t* bm = cache_blocks ? (block_cmasks.data() + b * U) : block_cmasks.data();
    eval_block_dag(b, i0, len, full_m, bm);

    if (compute_pe) {
      if (null_model == 2) {
        for (size_t u = 0; u < U; ++u) {
          uint64_t m = bm[u];
          while (m) {
            cl_rng[u] += base_area[i0 + static_cast<size_t>(ctz64(m))];
            m &= (m - 1ULL);
          }
        }
      } else {
        for (size_t u = 0; u < U; ++u) {
          uint64_t m = bm[u];
          if (!m) continue;
          double ar = 0.0;
          while (m) {
            ar += base_area[i0 + static_cast<size_t>(ctz64(m))];
            m &= (m - 1ULL);
          }
          cl_rng[u] += ar;
        }
      }
    } else if (!cache_blocks) {
      // PD-only streaming: accumulate directly into all bm_cnt trees for block b!
      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        const auto& tr = dag.trees[m0 + dm];
        const size_t ne = tr.clade_id.size();
        const int32_t* cids = tr.clade_id.data();
        const double* el = tr.lo.data();
        double* dst_pd = pd_all.data() + dm * M_rows;
        double pd64[64];
        std::memset(pd64, 0, len * sizeof(double));
        if (null_model == 2) {
          for (size_t e = 0; e < ne; ++e) {
            uint64_t m = bm[static_cast<size_t>(cids[e])];
            double le = el[e];
            while (m) { pd64[ctz64(m)] += le; m &= (m - 1ULL); }
          }
          std::memcpy(dst_pd + i0, pd64, len * sizeof(double));
        } else {
          double pd_base = 0.0;
          int half_len = static_cast<int>(len >> 1);
          for (size_t e = 0; e < ne; ++e) {
            uint64_t m = bm[static_cast<size_t>(cids[e])];
            if (!m) continue;
            double w = el[e];
            if (m == full_m) pd_base += w;
            else if (popcnt64(m) > half_len) {
              pd_base += w;
              uint64_t um = (~m) & full_m;
              while (um) { pd64[ctz64(um)] -= w; um &= (um - 1ULL); }
            } else {
              uint64_t u = m;
              while (u) { pd64[ctz64(u)] += w; u &= (u - 1ULL); }
            }
          }
          for (size_t k = 0; k < len; ++k) dst_pd[i0 + k] = pd_base + pd64[k];
        }
      }
    }
  }

  if (compute_pe) {
    inv_cl_rng.resize(U);
    for (size_t u = 0; u < U; ++u) inv_cl_rng[u] = (cl_rng[u] > 0.0) ? (1.0 / cl_rng[u]) : 0.0;
  }

  if (cache_blocks) {
    std::vector<double> w_pea;
    double pd64[64], pe64[64], pea64[64];
    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const auto& tr = dag.trees[m0 + dm];
      const size_t ne = tr.clade_id.size();
      const int32_t* cids = tr.clade_id.data();
      const double* el = tr.lo.data();
      const bool do_pea = (pe_alt_all_opt != nullptr && compute_pe && null_model == 2);
      const double mel = (do_pea && tree_mean_el_opt != nullptr) ? tree_mean_el_opt[m0 + dm] : 0.0;
      if (compute_pe) {
        w_pe.resize(ne);
        if (do_pea) w_pea.resize(ne);
        for (size_t e = 0; e < ne; ++e) {
          double cr = cl_rng[static_cast<size_t>(cids[e])];
          w_pe[e] = (cr > 0.0) ? (el[e] / cr) : 0.0;
          if (do_pea) w_pea[e] = (cr > 0.0) ? (mel / cr) : 0.0;
        }
      }
      double* dst_pd = compute_pd ? (pd_all.data() + dm * M_rows) : nullptr;
      double* dst_pe = compute_pe ? (pe_all.data() + dm * M_rows) : nullptr;
      double* dst_pea = do_pea ? (pe_alt_all_opt->data() + dm * M_rows) : nullptr;

      for (size_t b = 0; b < n_blocks; ++b) {
        const size_t i0 = b * 64ULL;
        const size_t len = std::min<size_t>(64ULL, M_rows - i0);
        const uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
        const uint64_t* bm = block_cmasks.data() + b * U;
        if (null_model == 2) {
          if (compute_pd) std::memset(pd64, 0, len * sizeof(double));
          if (compute_pe) std::memset(pe64, 0, len * sizeof(double));
          if (do_pea)     std::memset(pea64, 0, len * sizeof(double));
          for (size_t e = 0; e < ne; ++e) {
            uint64_t m = bm[static_cast<size_t>(cids[e])];
            if (!m) continue;
            double le = el[e], wp = compute_pe ? w_pe[e] : 0.0, wpa = do_pea ? w_pea[e] : 0.0;
            while (m) {
              int bit = ctz64(m);
              if (compute_pd) pd64[bit]  += le;
              if (compute_pe) pe64[bit]  += wp;
              if (do_pea)     pea64[bit] += wpa;
              m &= (m - 1ULL);
            }
          }
          if (compute_pd) std::memcpy(dst_pd + i0, pd64, len * sizeof(double));
          if (compute_pe) std::memcpy(dst_pe + i0, pe64, len * sizeof(double));
          if (do_pea)     std::memcpy(dst_pea + i0, pea64, len * sizeof(double));
        } else {
          if (compute_pd) std::memset(pd64, 0, len * sizeof(double));
          if (compute_pe) std::memset(pe64, 0, len * sizeof(double));
          double pd_base = 0.0, pe_base = 0.0;
          int half_len = static_cast<int>(len >> 1);
          for (size_t e = 0; e < ne; ++e) {
            uint64_t m = bm[static_cast<size_t>(cids[e])];
            if (!m) continue;
            double wd = el[e], we = compute_pe ? w_pe[e] : 0.0;
            if (m == full_m) {
              if (compute_pd) pd_base += wd;
              if (compute_pe) pe_base += we;
            } else if (popcnt64(m) > half_len) {
              if (compute_pd) pd_base += wd;
              if (compute_pe) pe_base += we;
              uint64_t um = (~m) & full_m;
              while (um) {
                int bit = ctz64(um);
                if (compute_pd) pd64[bit] -= wd;
                if (compute_pe) pe64[bit] -= we;
                um &= (um - 1ULL);
              }
            } else {
              uint64_t u = m;
              while (u) {
                int bit = ctz64(u);
                if (compute_pd) pd64[bit] += wd;
                if (compute_pe) pe64[bit] += we;
                u &= (u - 1ULL);
              }
            }
          }
          for (size_t k = 0; k < len; ++k) {
            if (compute_pd) dst_pd[i0 + k] = pd_base + pd64[k];
            if (compute_pe) dst_pe[i0 + k] = pe_base + pe64[k];
          }
        }
      }
      if (do_pea && rpe_all_opt != nullptr) {
        double* dst_rpe = rpe_all_opt->data() + dm * M_rows;
        for (size_t i = 0; i < M_rows; ++i) {
          dst_rpe[i] = (dst_pea[i] > 0.0) ? (dst_pe[i] / dst_pea[i]) : NA_REAL;
        }
      }
    }
  } else if (compute_pe) {
    // Streaming Pass 2 for PE (+ optional PD, and PE_alt/RPE when spatial_swap)
    const bool do_pea = (pe_alt_all_opt != nullptr && null_model == 2);
    std::vector<std::vector<double>> w_pe_all(bm_cnt), w_pea_all(do_pea ? bm_cnt : 0);
    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const auto& tr = dag.trees[m0 + dm];
      const size_t ne = tr.clade_id.size();
      w_pe_all[dm].resize(ne);
      if (do_pea) w_pea_all[dm].resize(ne);
      const double mel = (do_pea && tree_mean_el_opt != nullptr) ? tree_mean_el_opt[m0 + dm] : 0.0;
      for (size_t e = 0; e < ne; ++e) {
        double cr = cl_rng[static_cast<size_t>(tr.clade_id[e])];
        w_pe_all[dm][e] = (cr > 0.0) ? (tr.lo[e] / cr) : 0.0;
        if (do_pea) w_pea_all[dm][e] = (cr > 0.0) ? (mel / cr) : 0.0;
      }
    }
    double pd64[64], pe64[64], pea64[64];
    for (size_t b = 0; b < n_blocks; ++b) {
      const size_t i0 = b * 64ULL;
      const size_t len = std::min<size_t>(64ULL, M_rows - i0);
      const uint64_t full_m = (len == 64ULL) ? ~0ULL : ((1ULL << len) - 1ULL);
      uint64_t* bm = block_cmasks.data();
      eval_block_dag(b, i0, len, full_m, bm);
      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        const auto& tr = dag.trees[m0 + dm];
        const size_t ne = tr.clade_id.size();
        const int32_t* cids = tr.clade_id.data();
        const double* el = tr.lo.data();
        const double* wp_v = w_pe_all[dm].data();
        const double* wpa_v = do_pea ? w_pea_all[dm].data() : nullptr;
        double* dst_pd = compute_pd ? (pd_all.data() + dm * M_rows) : nullptr;
        double* dst_pe = pe_all.data() + dm * M_rows;
        double* dst_pea = do_pea ? (pe_alt_all_opt->data() + dm * M_rows) : nullptr;
        if (null_model == 2) {
          if (compute_pd) std::memset(pd64, 0, len * sizeof(double));
          std::memset(pe64, 0, len * sizeof(double));
          if (do_pea) std::memset(pea64, 0, len * sizeof(double));
          for (size_t e = 0; e < ne; ++e) {
            uint64_t m = bm[static_cast<size_t>(cids[e])];
            if (!m) continue;
            double le = el[e], wp = wp_v[e], wpa = do_pea ? wpa_v[e] : 0.0;
            while (m) {
              int bit = ctz64(m);
              if (compute_pd) pd64[bit]  += le;
              pe64[bit] += wp;
              if (do_pea)     pea64[bit] += wpa;
              m &= (m - 1ULL);
            }
          }
          if (compute_pd) std::memcpy(dst_pd + i0, pd64, len * sizeof(double));
          std::memcpy(dst_pe + i0, pe64, len * sizeof(double));
          if (do_pea)     std::memcpy(dst_pea + i0, pea64, len * sizeof(double));
        } else {
          if (compute_pd) std::memset(pd64, 0, len * sizeof(double));
          std::memset(pe64, 0, len * sizeof(double));
          double pd_base = 0.0, pe_base = 0.0;
          int half_len = static_cast<int>(len >> 1);
          for (size_t e = 0; e < ne; ++e) {
            uint64_t m = bm[static_cast<size_t>(cids[e])];
            if (!m) continue;
            double wd = el[e], we = wp_v[e];
            if (m == full_m) {
              if (compute_pd) pd_base += wd;
              pe_base += we;
            } else if (popcnt64(m) > half_len) {
              if (compute_pd) pd_base += wd;
              pe_base += we;
              uint64_t um = (~m) & full_m;
              while (um) {
                int bit = ctz64(um);
                if (compute_pd) pd64[bit] -= wd;
                pe64[bit] -= we;
                um &= (um - 1ULL);
              }
            } else {
              uint64_t u = m;
              while (u) {
                int bit = ctz64(u);
                if (compute_pd) pd64[bit] += wd;
                pe64[bit] += we;
                u &= (u - 1ULL);
              }
            }
          }
          for (size_t k = 0; k < len; ++k) {
            if (compute_pd) dst_pd[i0 + k] = pd_base + pd64[k];
            dst_pe[i0 + k] = pe_base + pe64[k];
          }
        }
      }
    }
    if (do_pea && rpe_all_opt != nullptr) {
      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        double* dst_pe = pe_all.data() + dm * M_rows;
        double* dst_pea = pe_alt_all_opt->data() + dm * M_rows;
        double* dst_rpe = rpe_all_opt->data() + dm * M_rows;
        for (size_t i = 0; i < M_rows; ++i) {
          dst_rpe[i] = (dst_pea[i] > 0.0) ? (dst_pe[i] / dst_pea[i]) : NA_REAL;
        }
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_mp_eval_coph_impl(
    const uint64_t* mat_b,
    const uint64_t* base_bits,
    const std::vector<std::vector<int>>& u_sp_list,
    bool use_dedup,
    size_t M_rows,
    int n_sp,
    size_t W,
    int n_nbr,
    bool compute_mpd,
    bool compute_mntd,
    const int* perm_opt,
    const int* inv_perm_opt,
    const std::vector<TreeCophMP>& cophs,
    std::vector<int>& sp_tmp,
    std::vector<int>& orig_tmp,
    std::vector<double>& mpd_all,
    std::vector<double>& mntd_all) {
  const size_t bm_cnt = cophs.size();
  if (compute_mpd)  mpd_all.assign(bm_cnt * M_rows, NA_REAL);
  if (compute_mntd) mntd_all.assign(bm_cnt * M_rows, NA_REAL);
  const bool use_pre = (use_dedup && mat_b == base_bits);

  for (size_t i = 0; i < M_rows; ++i) {
    const uint64_t* row = mat_b + i * W;
    const int* sp_arr;
    int k;
    if (use_pre) {
      sp_arr = u_sp_list[i].data();
      k = static_cast<int>(u_sp_list[i].size());
    } else {
      sp_tmp.clear();
      for (size_t w = 0; w < W; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) { sp_tmp.push_back(base + ctz64(u)); u &= (u - 1ULL); }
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

    const double n_pairs = 0.5 * static_cast<double>(k) * static_cast<double>(k - 1);
    const double k_dbl   = static_cast<double>(k);

    for (size_t dm = 0; dm < bm_cnt; ++dm) {
      const auto& tc = cophs[dm];
      if (compute_mntd) {
        double sum_nn = 0.0;
        for (int a = 0; a < k; ++a) {
          int oa = orig_tmp[static_cast<size_t>(a)];
          const int* nid = tc.nbr_id.data() + static_cast<size_t>(oa) * static_cast<size_t>(n_nbr);
          const double* nd = tc.nbr_d.data() + static_cast<size_t>(oa) * static_cast<size_t>(n_nbr);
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
        mntd_all[dm * M_rows + i] = sum_nn / k_dbl;
      }
      if (compute_mpd) {
        double sum_p = 0.0;
        for (int a = 0; a < k; ++a) {
          const double* drow = tc.D.data() + static_cast<size_t>(orig_tmp[static_cast<size_t>(a)]) * static_cast<size_t>(n_sp);
          for (int b = a + 1; b < k; ++b) sum_p += drow[orig_tmp[static_cast<size_t>(b)]];
        }
        mpd_all[dm * M_rows + i] = sum_p / n_pairs;
      }
    }
  }
}

template <int SimdTag>
static FB_ALWAYS_INLINE void ses_mp_chain_impl(
    int ch, int nc, int n_rand, int base_per_sp, int rem_per_sp,
    int null_model, int burnin_trades, int thin_trades, int seed,
    bool isolated_global_fallback,
    const UniqueCladeDAG& dag,
    const uint64_t* bits_obs,
    const uint64_t* base_bits,
    const double* base_area,
    const uint64_t* pre_sp_blocks,
    const std::vector<std::vector<int>>& u_sp_list,
    const std::vector<size_t>& nbr_offsets,
    const std::vector<int32_t>& nbr_list,
    const std::vector<TreeCophMP>& pass_coph,
    const double* tree_mean_el_opt,
    bool use_dedup, size_t no, size_t M_rows, int n_sp, size_t W, size_t n_blocks, int n_nbr,
    bool need_dag, bool need_coph, bool cache_blocks,
    bool compute_pd, bool compute_pe, bool compute_mpd, bool compute_mntd,
    bool track_sp_canape,
    const bool active[4],
    size_t m0, size_t bm_cnt, size_t s0, size_t s_len,
    const std::vector<double> obs_m[4],
    const std::vector<double>& obs_pea,
    const std::vector<double>& obs_rpe,
    WelfordMP* w_ch_ptr[4],
    TailCntMP* tc_peo_ptr,
    TailCntMP* tc_pea_ptr,
    TailCntMP* tc_rpe_ptr) {
  int r_start = 0, r_end = 0, n_sim = 0;
  if (null_model == 2) {
    n_sim = base_per_sp + (ch < rem_per_sp ? 1 : 0);
  } else {
    r_start = (n_rand * ch) / nc;
    r_end   = (n_rand * (ch + 1)) / nc;
    n_sim   = r_end - r_start;
  }
  if (n_sim <= 0) return;

  const size_t U = need_dag ? dag.U : 0ULL;
  std::vector<uint64_t> sm(static_cast<size_t>(n_sp));
  std::vector<uint64_t> bm_tmp(need_dag ? (cache_blocks ? n_blocks * U : U) : 0ULL);
  std::vector<double> cr(U), icr(U), wp;
  std::vector<int> spt, org;
  spt.reserve(static_cast<size_t>(n_sp));
  org.reserve(static_cast<size_t>(n_sp));

  std::vector<double> sim_m[4];
  std::vector<double> sim_pea, sim_rpe;
  if (compute_pd)   sim_m[0].resize(bm_cnt * M_rows);
  if (compute_pe)   sim_m[1].resize(bm_cnt * M_rows);
  if (compute_mpd)  sim_m[2].resize(bm_cnt * M_rows);
  if (compute_mntd) sim_m[3].resize(bm_cnt * M_rows);
  if (track_sp_canape) {
    sim_pea.resize(bm_cnt * M_rows);
    sim_rpe.resize(bm_cnt * M_rows);
  }

  auto accum_draw = [&]() {
    for (int mi = 0; mi < 4; ++mi) {
      if (!active[mi]) continue;
      WelfordMP* dst_w = w_ch_ptr[mi];
      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        const double* sv = sim_m[mi].data() + dm * M_rows + s0;
        const double* ov = obs_m[mi].data() + dm * M_rows + s0;
        WelfordMP* w_row = dst_w + dm * s_len;
        for (size_t k = 0; k < s_len; ++k) {
          w_row[k].add(sv[k], ov[k]);
        }
      }
    }
    if (track_sp_canape) {
      for (size_t dm = 0; dm < bm_cnt; ++dm) {
        const double* sv_o = sim_m[1].data() + dm * M_rows + s0;
        const double* ov_o = obs_m[1].data() + dm * M_rows + s0;
        const double* sv_a = sim_pea.data() + dm * M_rows + s0;
        const double* ov_a = obs_pea.data() + dm * M_rows + s0;
        const double* sv_r = sim_rpe.data() + dm * M_rows + s0;
        const double* ov_r = obs_rpe.data() + dm * M_rows + s0;
        TailCntMP* ro = tc_peo_ptr + dm * s_len;
        TailCntMP* ra = tc_pea_ptr + dm * s_len;
        TailCntMP* rr = tc_rpe_ptr + dm * s_len;
        for (size_t k = 0; k < s_len; ++k) {
          ro[k].add(sv_o[k], ov_o[k]);
          ra[k].add(sv_a[k], ov_a[k]);
          rr[k].add(sv_r[k], ov_r[k]);
        }
      }
    }
  };

  if (null_model == 0) {
    std::vector<int> perm(static_cast<size_t>(n_sp)), inv_perm(static_cast<size_t>(n_sp));
    for (int r = r_start; r < r_end; ++r) {
      Xoshiro256MP rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(r + 1) * 1000003ULL);
      for (int a = 0; a < n_sp; ++a) perm[static_cast<size_t>(a)] = a;
      for (int a = n_sp - 1; a > 0; --a) {
        int b = static_cast<int>(rng.next_below(static_cast<uint64_t>(a + 1)));
        std::swap(perm[static_cast<size_t>(a)], perm[static_cast<size_t>(b)]);
      }
      for (int a = 0; a < n_sp; ++a) inv_perm[static_cast<size_t>(perm[static_cast<size_t>(a)])] = a;

      if (need_dag) {
        ses_mp_eval_pd_pe_impl<SimdTag>(
          dag, base_bits, base_bits, base_area, pre_sp_blocks, use_dedup, M_rows, n_sp, W, n_blocks,
          null_model, compute_pd, compute_pe, cache_blocks, tree_mean_el_opt, perm.data(), m0, bm_cnt,
          sm, bm_tmp, cr, icr, wp, sim_m[0], sim_m[1], nullptr, nullptr);
      }
      if (need_coph) {
        ses_mp_eval_coph_impl<SimdTag>(
          base_bits, base_bits, u_sp_list, use_dedup, M_rows, n_sp, W, n_nbr, compute_mpd, compute_mntd,
          perm.data(), inv_perm.data(), pass_coph, spt, org, sim_m[2], sim_m[3]);
      }
      accum_draw();
    }
  } else if (null_model == 1) {
    std::vector<uint64_t> mat(no * W);
    std::memcpy(mat.data(), bits_obs, no * W * sizeof(uint64_t));
    Xoshiro256MP rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(ch + 1) * 1000003ULL);
    std::vector<int> pool;
    pool.reserve(static_cast<size_t>(n_sp));
    auto do_cb = [&](int n_tr) {
      if (no < 2ULL) return;
      for (int t = 0; t < n_tr; ++t) {
        size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
        size_t r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1ULL)));
        if (r2 >= r1) ++r2;
        curveball_trade_pair(mat.data() + r1 * W, mat.data() + r2 * W, W, rng, pool);
      }
    };
    do_cb(burnin_trades);
    for (int s = 0; s < n_sim; ++s) {
      if (s > 0) do_cb(thin_trades);
      if (need_dag) {
        ses_mp_eval_pd_pe_impl<SimdTag>(
          dag, mat.data(), base_bits, base_area, pre_sp_blocks, use_dedup, M_rows, n_sp, W, n_blocks,
          null_model, compute_pd, compute_pe, cache_blocks, tree_mean_el_opt, nullptr, m0, bm_cnt,
          sm, bm_tmp, cr, icr, wp, sim_m[0], sim_m[1], nullptr, nullptr);
      }
      if (need_coph) {
        ses_mp_eval_coph_impl<SimdTag>(
          mat.data(), base_bits, u_sp_list, use_dedup, M_rows, n_sp, W, n_nbr, compute_mpd, compute_mntd,
          nullptr, nullptr, pass_coph, spt, org, sim_m[2], sim_m[3]);
      }
      accum_draw();
    }
  } else {
    // null_model == 2: spatial_swap
    std::vector<uint64_t> mat(no * W);
    std::memcpy(mat.data(), bits_obs, no * W * sizeof(uint64_t));
    Xoshiro256MP rng(static_cast<uint64_t>(seed) + static_cast<uint64_t>(ch + 1) * 1000003ULL);
    std::vector<int> pool;
    pool.reserve(static_cast<size_t>(n_sp));
    auto do_sp = [&](int n_tr) {
      if (no < 2ULL) return;
      for (int t = 0; t < n_tr; ++t) {
        size_t r1 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no)));
        size_t o0 = nbr_offsets[r1], o1 = nbr_offsets[r1 + 1ULL];
        size_t r2;
        if (o1 > o0) {
          r2 = static_cast<size_t>(nbr_list[o0 + static_cast<size_t>(rng.next_below(static_cast<uint64_t>(o1 - o0)))]);
        } else if (isolated_global_fallback) {
          r2 = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(no - 1ULL)));
          if (r2 >= r1) ++r2;
        } else {
          continue;
        }
        curveball_trade_pair(mat.data() + r1 * W, mat.data() + r2 * W, W, rng, pool);
      }
    };
    do_sp(burnin_trades);
    for (int s = 0; s < n_sim; ++s) {
      if (s > 0) do_sp(thin_trades);
      if (need_dag) {
        ses_mp_eval_pd_pe_impl<SimdTag>(
          dag, mat.data(), base_bits, base_area, pre_sp_blocks, use_dedup, M_rows, n_sp, W, n_blocks,
          null_model, compute_pd, compute_pe, cache_blocks, tree_mean_el_opt, nullptr, m0, bm_cnt,
          sm, bm_tmp, cr, icr, wp, sim_m[0], sim_m[1],
          track_sp_canape ? &sim_pea : nullptr,
          track_sp_canape ? &sim_rpe : nullptr);
      }
      if (need_coph) {
        ses_mp_eval_coph_impl<SimdTag>(
          mat.data(), base_bits, u_sp_list, use_dedup, M_rows, n_sp, W, n_nbr, compute_mpd, compute_mntd,
          nullptr, nullptr, pass_coph, spt, org, sim_m[2], sim_m[3]);
      }
      accum_draw();
    }
  }
}

FB_NOINLINE static void ses_mp_eval_pd_pe_scalar(
    const UniqueCladeDAG& dag, const uint64_t* mat_b, const uint64_t* base_bits,
    const double* base_area, const uint64_t* pre_sp_blocks, bool use_dedup,
    size_t M_rows, int n_sp, size_t W, size_t n_blocks, int null_model,
    bool compute_pd, bool compute_pe, bool cache_blocks, const double* tree_mean_el_opt,
    const int* perm_opt, size_t m0, size_t bm_cnt,
    std::vector<uint64_t>& sp_mask, std::vector<uint64_t>& block_cmasks,
    std::vector<double>& cl_rng, std::vector<double>& inv_cl_rng, std::vector<double>& w_pe,
    std::vector<double>& pd_all, std::vector<double>& pe_all,
    std::vector<double>* pe_alt_all_opt, std::vector<double>* rpe_all_opt) {
  ses_mp_eval_pd_pe_impl<0>(dag, mat_b, base_bits, base_area, pre_sp_blocks, use_dedup,
    M_rows, n_sp, W, n_blocks, null_model, compute_pd, compute_pe, cache_blocks,
    tree_mean_el_opt, perm_opt, m0, bm_cnt, sp_mask, block_cmasks, cl_rng, inv_cl_rng,
    w_pe, pd_all, pe_all, pe_alt_all_opt, rpe_all_opt);
}

FB_NOINLINE static void ses_mp_chain_scalar(
    int ch, int nc, int n_rand, int base_per_sp, int rem_per_sp,
    int null_model, int burnin_trades, int thin_trades, int seed, bool isolated_global_fallback,
    const UniqueCladeDAG& dag, const uint64_t* bits_obs, const uint64_t* base_bits,
    const double* base_area, const uint64_t* pre_sp_blocks,
    const std::vector<std::vector<int>>& u_sp_list,
    const std::vector<size_t>& nbr_offsets, const std::vector<int32_t>& nbr_list,
    const std::vector<TreeCophMP>& pass_coph, const double* tree_mean_el_opt,
    bool use_dedup, size_t no, size_t M_rows, int n_sp, size_t W, size_t n_blocks, int n_nbr,
    bool need_dag, bool need_coph, bool cache_blocks,
    bool compute_pd, bool compute_pe, bool compute_mpd, bool compute_mntd, bool track_sp_canape,
    const bool active[4], size_t m0, size_t bm_cnt, size_t s0, size_t s_len,
    const std::vector<double> obs_m[4], const std::vector<double>& obs_pea,
    const std::vector<double>& obs_rpe, WelfordMP* w_ch_ptr[4],
    TailCntMP* tc_peo_ptr, TailCntMP* tc_pea_ptr, TailCntMP* tc_rpe_ptr) {
  ses_mp_chain_impl<0>(ch, nc, n_rand, base_per_sp, rem_per_sp,
    null_model, burnin_trades, thin_trades, seed, isolated_global_fallback,
    dag, bits_obs, base_bits, base_area, pre_sp_blocks, u_sp_list, nbr_offsets, nbr_list,
    pass_coph, tree_mean_el_opt, use_dedup, no, M_rows, n_sp, W, n_blocks, n_nbr,
    need_dag, need_coph, cache_blocks, compute_pd, compute_pe, compute_mpd, compute_mntd,
    track_sp_canape, active, m0, bm_cnt, s0, s_len, obs_m, obs_pea, obs_rpe,
    w_ch_ptr, tc_peo_ptr, tc_pea_ptr, tc_rpe_ptr);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT static void ses_mp_eval_pd_pe_avx2(
    const UniqueCladeDAG& dag, const uint64_t* mat_b, const uint64_t* base_bits,
    const double* base_area, const uint64_t* pre_sp_blocks, bool use_dedup,
    size_t M_rows, int n_sp, size_t W, size_t n_blocks, int null_model,
    bool compute_pd, bool compute_pe, bool cache_blocks, const double* tree_mean_el_opt,
    const int* perm_opt, size_t m0, size_t bm_cnt,
    std::vector<uint64_t>& sp_mask, std::vector<uint64_t>& block_cmasks,
    std::vector<double>& cl_rng, std::vector<double>& inv_cl_rng, std::vector<double>& w_pe,
    std::vector<double>& pd_all, std::vector<double>& pe_all,
    std::vector<double>* pe_alt_all_opt, std::vector<double>* rpe_all_opt) {
  ses_mp_eval_pd_pe_impl<1>(dag, mat_b, base_bits, base_area, pre_sp_blocks, use_dedup,
    M_rows, n_sp, W, n_blocks, null_model, compute_pd, compute_pe, cache_blocks,
    tree_mean_el_opt, perm_opt, m0, bm_cnt, sp_mask, block_cmasks, cl_rng, inv_cl_rng,
    w_pe, pd_all, pe_all, pe_alt_all_opt, rpe_all_opt);
}

FB_TARGET_AVX2_POPCNT static void ses_mp_chain_avx2(
    int ch, int nc, int n_rand, int base_per_sp, int rem_per_sp,
    int null_model, int burnin_trades, int thin_trades, int seed, bool isolated_global_fallback,
    const UniqueCladeDAG& dag, const uint64_t* bits_obs, const uint64_t* base_bits,
    const double* base_area, const uint64_t* pre_sp_blocks,
    const std::vector<std::vector<int>>& u_sp_list,
    const std::vector<size_t>& nbr_offsets, const std::vector<int32_t>& nbr_list,
    const std::vector<TreeCophMP>& pass_coph, const double* tree_mean_el_opt,
    bool use_dedup, size_t no, size_t M_rows, int n_sp, size_t W, size_t n_blocks, int n_nbr,
    bool need_dag, bool need_coph, bool cache_blocks,
    bool compute_pd, bool compute_pe, bool compute_mpd, bool compute_mntd, bool track_sp_canape,
    const bool active[4], size_t m0, size_t bm_cnt, size_t s0, size_t s_len,
    const std::vector<double> obs_m[4], const std::vector<double>& obs_pea,
    const std::vector<double>& obs_rpe, WelfordMP* w_ch_ptr[4],
    TailCntMP* tc_peo_ptr, TailCntMP* tc_pea_ptr, TailCntMP* tc_rpe_ptr) {
  ses_mp_chain_impl<1>(ch, nc, n_rand, base_per_sp, rem_per_sp,
    null_model, burnin_trades, thin_trades, seed, isolated_global_fallback,
    dag, bits_obs, base_bits, base_area, pre_sp_blocks, u_sp_list, nbr_offsets, nbr_list,
    pass_coph, tree_mean_el_opt, use_dedup, no, M_rows, n_sp, W, n_blocks, n_nbr,
    need_dag, need_coph, cache_blocks, compute_pd, compute_pe, compute_mpd, compute_mntd,
    track_sp_canape, active, m0, bm_cnt, s0, s_len, obs_m, obs_pea, obs_rpe,
    w_ch_ptr, tc_peo_ptr, tc_pea_ptr, tc_rpe_ptr);
}
#endif

template <int SimdTag>
static FB_ALWAYS_INLINE void grouped_cb_trades_impl(uint64_t* bits, size_t W, int n_trades,
                                          const GroupBuckets& gb, Xoshiro256MP& rng,
                                          std::vector<int>& pool) {
  if (gb.total_pairs == 0ULL) return;
  for (int t = 0; t < n_trades; ++t) {
    size_t r1 = 0ULL, r2 = 0ULL;
    if (!gb.pick_pair(rng, r1, r2)) break;
    curveball_trade_pair(bits + r1 * W, bits + r2 * W, W, rng, pool);
  }
}

FB_NOINLINE static void grouped_cb_trades_scalar(uint64_t* bits, size_t W, int n_trades,
                                                 const GroupBuckets& gb, Xoshiro256MP& rng,
                                                 std::vector<int>& pool) {
  grouped_cb_trades_impl<0>(bits, W, n_trades, gb, rng, pool);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT static void grouped_cb_trades_avx2(uint64_t* bits, size_t W, int n_trades,
                                                         const GroupBuckets& gb, Xoshiro256MP& rng,
                                                         std::vector<int>& pool) {
  grouped_cb_trades_impl<1>(bits, W, n_trades, gb, rng, pool);
}
#endif

} // namespace fbmp

// [[Rcpp::export(rng = false)]]
List ses_phylo_multiphylo_v5_cpp(RawVector occ_bits_raw,
                                 int n_occ,
                                 int n_sp,
                                 NumericVector area_occ,
                                 IntegerVector occ_rows0,
                                 IntegerVector occ_cols0,
                                 int H,
                                 int W_grid,
                                 int radius_cells,
                                 bool isolated_global_fallback,
                                 List trees_tip_to_sp0,
                                 List trees_po_parent0,
                                 List trees_po_child0,
                                 List trees_edge_child0,
                                 IntegerVector trees_n_nodes,
                                 List trees_edge_len,
                                 List trees_cophenetic,
                                 bool compute_pd = true,
                                 bool compute_pe = true,
                                 bool compute_mpd = true,
                                 bool compute_mntd = true,
                                 int null_model = 0,
                                 int n_rand = 999,
                                 int burnin_trades = 1000,
                                 int thin_trades = 100,
                                 int n_chains = 8,
                                 bool return_per_tree = false,
                                 int tree_block = 32,
                                 int seed = 123,
                                 int n_threads = 1,
                                 double ram_budget_mb = 0.0) {
  if (n_occ <= 0 || n_sp <= 0) stop("`n_occ` and `n_sp` must be positive in `ses_phylo_multiphylo_v5_cpp`.");
  const size_t no = static_cast<size_t>(n_occ);
  fbmp::validate_bits_mp(occ_bits_raw, no, n_sp, "ses_phylo_multiphylo_v5_cpp");
  if (static_cast<size_t>(area_occ.size()) != no) {
    stop("`area_occ` length must equal `n_occ` in `ses_phylo_multiphylo_v5_cpp`.");
  }
  if (null_model < 0 || null_model > 2) {
    stop("`null_model` must be 0 (tip_shuffle), 1 (curveball), or 2 (spatial_swap).");
  }
  const size_t tree_cap = static_cast<size_t>(std::max(1, tree_block));
  const bool need_dag  = compute_pd || compute_pe;
  const bool need_coph = compute_mpd || compute_mntd;
  const int n_met = (compute_pd ? 1 : 0) + (compute_pe ? 1 : 0) + (compute_mpd ? 1 : 0) + (compute_mntd ? 1 : 0);
  if (n_met == 0) stop("At least one metric must be requested in `ses_phylo_multiphylo_v5_cpp`.");

  const size_t M = static_cast<size_t>(trees_n_nodes.size());
  if (M == 0) stop("`multiPhylo` must contain at least 1 tree.");
  if (need_coph && static_cast<size_t>(trees_cophenetic.size()) != M) {
    stop("`trees_cophenetic` length must equal number of trees when MPD/MNTD is requested.");
  }

  const auto bits_obs_words = fb_bits::decode_words(RAW_RO(occ_bits_raw), occ_bits_raw.size());
  const uint64_t* bits_obs = bits_obs_words.data();
  const double* av = REAL(area_occ);
  const size_t W = (static_cast<size_t>(n_sp) + 63ULL) / 64ULL;

  // Build global UniqueCladeDAG when PD or PE is requested
  fbmp::UniqueCladeDAG dag;
  if (need_dag) {
    dag = fbmp::build_unique_clade_dag(
      n_sp, trees_tip_to_sp0, trees_po_parent0, trees_po_child0,
      trees_edge_child0, trees_n_nodes, trees_edge_len, trees_edge_len,
      "ses_phylo_multiphylo_v5_cpp"
    );
  }
  const size_t U = need_dag ? dag.U : 0ULL;

  // Spatial neighbor CSR for null_model == 2 (spatial_swap)
  std::vector<size_t> nbr_offsets;
  std::vector<int32_t> nbr_list;
  if (null_model == 2) {
    if (H <= 0 || W_grid <= 0 ||
        static_cast<size_t>(occ_rows0.size()) != no ||
        static_cast<size_t>(occ_cols0.size()) != no) {
      stop("Invalid spatial grid coordinates for `spatial_swap` in `ses_phylo_multiphylo_v5_cpp`.");
    }
    const int* orow = INTEGER(occ_rows0);
    const int* ocol = INTEGER(occ_cols0);
    std::vector<int32_t> grid_to_occ(static_cast<size_t>(H) * static_cast<size_t>(W_grid), -1);
    for (size_t i = 0; i < no; ++i) {
      int r = orow[i], c = ocol[i];
      if (r >= 0 && r < H && c >= 0 && c < W_grid) {
        grid_to_occ[static_cast<size_t>(r) * static_cast<size_t>(W_grid) + static_cast<size_t>(c)] =
          static_cast<int32_t>(i);
      }
    }
    const int64_t rad  = std::max<int64_t>(1, static_cast<int64_t>(radius_cells));
    const int64_t rad2 = rad * rad;
    const int64_t max_dr = std::min<int64_t>(rad, static_cast<int64_t>(H) - 1);
    const int64_t max_dc = std::min<int64_t>(rad, static_cast<int64_t>(W_grid) - 1);
    struct DiskOff { int dr; int dc; int64_t lin; };
    std::vector<DiskOff> disk_offs;
    disk_offs.reserve(static_cast<size_t>((2 * max_dr + 1) * (2 * max_dc + 1)));
    for (int64_t dr = -max_dr; dr <= max_dr; ++dr) {
      const int64_t rem = rad2 - dr * dr;
      for (int64_t dc = -max_dc; dc <= max_dc; ++dc) {
        if (dr == 0 && dc == 0) continue;
        if (dc * dc <= rem) {
          disk_offs.push_back({static_cast<int>(dr), static_cast<int>(dc),
                               dr * static_cast<int64_t>(W_grid) + dc});
        }
      }
    }
    nbr_offsets.assign(no + 1ULL, 0ULL);
    nbr_list.reserve(no * std::min<size_t>(disk_offs.size(), 64ULL));
    for (size_t i = 0; i < no; ++i) {
      const int64_t r0 = orow[i], c0 = ocol[i];
      if (r0 >= max_dr && r0 + max_dr < H && c0 >= max_dc && c0 + max_dc < W_grid) {
        const int64_t base = r0 * static_cast<int64_t>(W_grid) + c0;
        for (const auto& off : disk_offs) {
          int32_t j = grid_to_occ[static_cast<size_t>(base + off.lin)];
          if (j >= 0) nbr_list.push_back(j);
        }
      } else if (r0 >= 0 && r0 < H && c0 >= 0 && c0 < W_grid) {
        for (const auto& off : disk_offs) {
          const int64_t rr = r0 + off.dr;
          const int64_t cc = c0 + off.dc;
          if (rr < 0 || rr >= H || cc < 0 || cc >= W_grid) continue;
          int32_t j = grid_to_occ[static_cast<size_t>(rr) * static_cast<size_t>(W_grid) + static_cast<size_t>(cc)];
          if (j >= 0) nbr_list.push_back(j);
        }
      } else {
        int64_t rmin = std::max<int64_t>(0, r0 - rad), rmax = std::min<int64_t>(H - 1, r0 + rad);
        int64_t cmin = std::max<int64_t>(0, c0 - rad), cmax = std::min<int64_t>(W_grid - 1, c0 + rad);
        for (int64_t rr = rmin; rr <= rmax; ++rr) {
          int64_t dr = rr - r0;
          for (int64_t cc = cmin; cc <= cmax; ++cc) {
            int64_t dc = cc - c0;
            if (dr == 0 && dc == 0) continue;
            if (dr * dr + dc * dc > rad2) continue;
            int32_t j = grid_to_occ[static_cast<size_t>(rr) * static_cast<size_t>(W_grid) + static_cast<size_t>(cc)];
            if (j >= 0) nbr_list.push_back(j);
          }
        }
      }
      nbr_offsets[i + 1ULL] = nbr_list.size();
    }
  }

  // Deduplicate occupied rows ONCE under tip_shuffle (null_model == 0)
  const bool use_dedup = (null_model == 0);
  std::vector<uint64_t> u_bits;
  std::vector<int32_t>  row_to_u;
  std::vector<double>   u_area;
  size_t M_rows = no;
  const uint64_t* base_bits = bits_obs;
  const double*   base_area = av;
  if (use_dedup) {
    M_rows = fbmp::deduplicate_bitsets_mp(bits_obs, no, W, u_bits, row_to_u);
    u_area.assign(M_rows, 0.0);
    for (size_t i = 0; i < no; ++i) u_area[static_cast<size_t>(row_to_u[i])] += av[i];
    base_bits = u_bits.data();
    base_area = u_area.data();
  }
  const size_t n_blocks = (M_rows + 63ULL) / 64ULL;

  // Pre-transpose all M_rows ONCE when tip_shuffle is active
  std::vector<uint64_t> pre_sp_blocks;
  if (use_dedup && need_dag) {
    pre_sp_blocks.resize(n_blocks * static_cast<size_t>(n_sp));
    for (size_t b = 0; b < n_blocks; ++b) {
      size_t i0 = b * 64ULL;
      size_t len = std::min<size_t>(64ULL, M_rows - i0);
      fbmp::transpose_block_64(base_bits, i0, len, W, n_sp,
                               pre_sp_blocks.data() + b * static_cast<size_t>(n_sp));
    }
  }

  std::vector<std::vector<int>> u_sp_list;
  if (use_dedup && need_coph) {
    u_sp_list.resize(M_rows);
    for (size_t i = 0; i < M_rows; ++i) {
      const uint64_t* row = base_bits + i * W;
      for (size_t w = 0; w < W; ++w) {
        uint64_t u = row[w];
        int base = static_cast<int>(w << 6);
        while (u) { u_sp_list[i].push_back(base + fbmp::ctz64(u)); u &= (u - 1ULL); }
      }
    }
  }

  int nc = std::max(1, std::min(n_chains, std::max(1, n_rand)));
  int nt = std::max(1, std::min(n_threads, nc));
#ifndef _OPENMP
  nt = 1;
#endif

  const int n_nbr = std::max(0, n_sp - 1);

  auto build_tree_coph = [&](size_t m) -> fbmp::TreeCophMP {
    fbmp::TreeCophMP tc;
    NumericMatrix cm = as<NumericMatrix>(trees_cophenetic[static_cast<R_xlen_t>(m)]);
    if (cm.nrow() != n_sp || cm.ncol() != n_sp) {
      stop("Cophenetic matrix at tree %d must be n_sp x n_sp.", static_cast<int>(m + 1));
    }
    tc.D.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_sp));
    const double* p = REAL(cm);
    for (int i = 0; i < n_sp; ++i) {
      for (int j = 0; j < n_sp; ++j) {
        tc.D[static_cast<size_t>(i) * static_cast<size_t>(n_sp) + static_cast<size_t>(j)] =
          p[static_cast<size_t>(j) * static_cast<size_t>(n_sp) + static_cast<size_t>(i)];
      }
    }
    if (compute_mntd && n_sp >= 2) {
      tc.nbr_id.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_nbr));
      tc.nbr_d.resize(static_cast<size_t>(n_sp) * static_cast<size_t>(n_nbr));
      std::vector<std::pair<double, int>> tmp(static_cast<size_t>(n_nbr));
      for (int i = 0; i < n_sp; ++i) {
        int ptr = 0;
        const double* dr = tc.D.data() + static_cast<size_t>(i) * static_cast<size_t>(n_sp);
        for (int j = 0; j < n_sp; ++j) {
          if (j != i) tmp[static_cast<size_t>(ptr++)] = {dr[j], j};
        }
        std::sort(tmp.begin(), tmp.end());
        for (int k = 0; k < n_nbr; ++k) {
          tc.nbr_d[static_cast<size_t>(i) * static_cast<size_t>(n_nbr) + static_cast<size_t>(k)]  = tmp[static_cast<size_t>(k)].first;
          tc.nbr_id[static_cast<size_t>(i) * static_cast<size_t>(n_nbr) + static_cast<size_t>(k)] = tmp[static_cast<size_t>(k)].second;
        }
      }
    }
    return tc;
  };

  const bool track_sp_canape = (null_model == 2 && compute_pe);
  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;

  // Configurable RAM budget (CL-32/A16): accounts for Welford + tail counters + observed + per-thread sim + coph
  const size_t welf_bytes_per_tree = static_cast<size_t>(nc) * M_rows * static_cast<size_t>(n_met) * sizeof(fbmp::WelfordMP);
  const size_t tail_bytes_per_tree = track_sp_canape ? (static_cast<size_t>(nc) * M_rows * 3ULL * sizeof(fbmp::TailCntMP)) : 0ULL;
  const size_t obs_bytes_per_tree  = M_rows * static_cast<size_t>(n_met + (track_sp_canape ? 2 : 0)) * sizeof(double);
  const size_t sim_bytes_per_tree  = static_cast<size_t>(nt) * M_rows * static_cast<size_t>(n_met + (track_sp_canape ? 2 : 0)) * sizeof(double);
  const size_t coph_bytes_per_tree = need_coph ? (static_cast<size_t>(n_sp) * static_cast<size_t>(n_sp) * 20ULL) : 0ULL;
  const size_t bytes_per_tree = std::max<size_t>(1ULL, welf_bytes_per_tree + tail_bytes_per_tree + obs_bytes_per_tree + sim_bytes_per_tree + coph_bytes_per_tree);
  const size_t ram_budget_bytes = fb_mem::resolve_ram_budget_bytes(ram_budget_mb);
  const double eff_budget_mb = static_cast<double>(ram_budget_bytes) / (1024.0 * 1024.0);
  const size_t max_trees_budget = std::max<size_t>(1ULL, ram_budget_bytes / bytes_per_tree);
  const size_t pass_size = std::min({M, max_trees_budget, tree_cap});
  const size_t n_passes_used = (M + pass_size - 1ULL) / pass_size;

  const bool cache_blocks = need_dag && (n_blocks * U * sizeof(uint64_t) * static_cast<size_t>(nt) <= 64ULL * 1024ULL * 1024ULL);

  // Metric output collectors (indexed 0=PD, 1=PE, 2=MPD, 3=MNTD)
  const bool active[4] = {compute_pd, compute_pe, compute_mpd, compute_mntd};
  const char* met_names[4] = {"PD", "PE", "MPD", "MNTD"};

  // Check if full (M_rows x M) SES & obs buffers fit inside 128 MB; if huge, use cell-stripe quantiles
  const bool store_full_mat = (M_rows * M * static_cast<size_t>(n_met) * sizeof(double) <= 128ULL * 1024ULL * 1024ULL);
  const size_t stripe_cells = store_full_mat
    ? M_rows
    : std::max<size_t>(1ULL, (64ULL * 1024ULL * 1024ULL) / std::max<size_t>(1ULL, M * static_cast<size_t>(n_met) * sizeof(double)));

  // Final outputs at M_rows resolution (expanded to `no` at the end)
  std::vector<double> out_obs_q500[4], out_nmean[4], out_nsd[4], out_p[4];
  std::vector<double> out_ses_q025[4], out_ses_q500[4], out_ses_q975[4];
  std::vector<double> out_p_over[4], out_p_clust[4];
  std::vector<NumericMatrix> per_tree_ses(4);

  for (int mi = 0; mi < 4; ++mi) {
    if (!active[mi]) continue;
    out_obs_q500[mi].assign(M_rows, NA_REAL);
    out_nmean[mi].assign(M_rows, NA_REAL);
    out_nsd[mi].assign(M_rows, NA_REAL);
    out_p[mi].assign(M_rows, NA_REAL);
    out_ses_q025[mi].assign(M_rows, NA_REAL);
    out_ses_q500[mi].assign(M_rows, NA_REAL);
    out_ses_q975[mi].assign(M_rows, NA_REAL);
    out_p_over[mi].assign(M_rows, NA_REAL);
    out_p_clust[mi].assign(M_rows, NA_REAL);
    if (return_per_tree) {
      per_tree_ses[mi] = NumericMatrix(static_cast<int>(no), static_cast<int>(M));
      std::fill(per_tree_ses[mi].begin(), per_tree_ses[mi].end(), NA_REAL);
    }
  }

  const int base_per_sp = (n_rand > 0) ? (n_rand / nc) : 0;
  const int rem_per_sp  = (n_rand > 0) ? (n_rand % nc) : 0;

  std::vector<double> tree_mean_el;
  if (track_sp_canape) {
    tree_mean_el.assign(M, 0.0);
    for (size_t m = 0; m < M; ++m) {
      const auto& lo_m = dag.trees[m].lo;
      if (!lo_m.empty()) {
        double s_el = 0.0;
        for (double v : lo_m) s_el += v;
        tree_mean_el[m] = s_el / static_cast<double>(lo_m.size());
      }
    }
  }
  const double* tree_mean_el_ptr = track_sp_canape ? tree_mean_el.data() : nullptr;
  const uint64_t* pre_sp_ptr = pre_sp_blocks.empty() ? nullptr : pre_sp_blocks.data();
  std::vector<double> ct_obs_pea_q500, ct_obs_rpe_q500;
  std::vector<int> ct_n_peo_hi, ct_n_peo_lo, ct_n_peo_val;
  std::vector<int> ct_n_pea_hi, ct_n_pea_lo, ct_n_pea_val;
  std::vector<int> ct_n_rpe_hi, ct_n_rpe_lo, ct_n_rpe_val;
  std::vector<double> ct_p_peo_hi, ct_p_peo_lo, ct_p_pea_hi, ct_p_pea_lo, ct_p_rpe_hi, ct_p_rpe_lo;
  if (track_sp_canape) {
    ct_obs_pea_q500.assign(M_rows, NA_REAL);
    ct_obs_rpe_q500.assign(M_rows, NA_REAL);
    ct_n_peo_hi.assign(M_rows, NA_INTEGER);
    ct_n_peo_lo.assign(M_rows, NA_INTEGER);
    ct_n_peo_val.assign(M_rows, NA_INTEGER);
    ct_n_pea_hi.assign(M_rows, NA_INTEGER);
    ct_n_pea_lo.assign(M_rows, NA_INTEGER);
    ct_n_pea_val.assign(M_rows, NA_INTEGER);
    ct_n_rpe_hi.assign(M_rows, NA_INTEGER);
    ct_n_rpe_lo.assign(M_rows, NA_INTEGER);
    ct_n_rpe_val.assign(M_rows, NA_INTEGER);
    ct_p_peo_hi.assign(M_rows, NA_REAL);
    ct_p_peo_lo.assign(M_rows, NA_REAL);
    ct_p_pea_hi.assign(M_rows, NA_REAL);
    ct_p_pea_lo.assign(M_rows, NA_REAL);
    ct_p_rpe_hi.assign(M_rows, NA_REAL);
    ct_p_rpe_lo.assign(M_rows, NA_REAL);
  }

  // Cell-striped quantile loop (single stripe for all realistic workloads; multiple stripes only when M_rows*M*n_met*8 > 128 MB)
  for (size_t s0 = 0; s0 < M_rows; s0 += stripe_cells) {
    const size_t s1 = std::min(M_rows, s0 + stripe_cells);
    const size_t s_len = s1 - s0;

    std::vector<double> stripe_obs[4], stripe_ses[4];
    std::vector<double> sum_nm[4], sum_nsd[4], sum_pv[4];
    std::vector<int32_t> cnt_nm[4], cnt_p[4], cnt_obs_fin[4], cnt_over[4], cnt_clust[4];
    for (int mi = 0; mi < 4; ++mi) {
      if (!active[mi]) continue;
      stripe_obs[mi].assign(s_len * M, NA_REAL);
      stripe_ses[mi].assign(s_len * M, NA_REAL);
      sum_nm[mi].assign(s_len, 0.0);
      sum_nsd[mi].assign(s_len, 0.0);
      sum_pv[mi].assign(s_len, 0.0);
      cnt_nm[mi].assign(s_len, 0);
      cnt_p[mi].assign(s_len, 0);
      cnt_obs_fin[mi].assign(s_len, 0);
      cnt_over[mi].assign(s_len, 0);
      cnt_clust[mi].assign(s_len, 0);
    }

    std::vector<double> stripe_pea, stripe_rpe;
    std::vector<double> sum_p_peo_hi, sum_p_peo_lo, sum_p_pea_hi, sum_p_pea_lo, sum_p_rpe_hi, sum_p_rpe_lo;
    std::vector<int32_t> cnt_t_peo, cnt_t_pea, cnt_t_rpe;
    std::vector<int64_t> sum_n_peo_hi, sum_n_peo_lo, sum_n_peo_val;
    std::vector<int64_t> sum_n_pea_hi, sum_n_pea_lo, sum_n_pea_val;
    std::vector<int64_t> sum_n_rpe_hi, sum_n_rpe_lo, sum_n_rpe_val;
    if (track_sp_canape) {
      stripe_pea.assign(s_len * M, NA_REAL);
      stripe_rpe.assign(s_len * M, NA_REAL);
      sum_p_peo_hi.assign(s_len, 0.0); sum_p_peo_lo.assign(s_len, 0.0);
      sum_p_pea_hi.assign(s_len, 0.0); sum_p_pea_lo.assign(s_len, 0.0);
      sum_p_rpe_hi.assign(s_len, 0.0); sum_p_rpe_lo.assign(s_len, 0.0);
      cnt_t_peo.assign(s_len, 0); cnt_t_pea.assign(s_len, 0); cnt_t_rpe.assign(s_len, 0);
      sum_n_peo_hi.assign(s_len, 0); sum_n_peo_lo.assign(s_len, 0); sum_n_peo_val.assign(s_len, 0);
      sum_n_pea_hi.assign(s_len, 0); sum_n_pea_lo.assign(s_len, 0); sum_n_pea_val.assign(s_len, 0);
      sum_n_rpe_hi.assign(s_len, 0); sum_n_rpe_lo.assign(s_len, 0); sum_n_rpe_val.assign(s_len, 0);
    }

    for (size_t m0 = 0; m0 < M; m0 += pass_size) {
      const size_t m1 = std::min(M, m0 + pass_size);
      const size_t bm_cnt = m1 - m0;

      std::vector<fbmp::TreeCophMP> pass_coph;
      if (need_coph) {
        pass_coph.resize(bm_cnt);
        for (size_t dm = 0; dm < bm_cnt; ++dm) pass_coph[dm] = build_tree_coph(m0 + dm);
      }

      // Observed values for trees [m0, m1)
      std::vector<double> obs_m[4];
      std::vector<double> obs_pea, obs_rpe;
      if (compute_pd)   obs_m[0].assign(bm_cnt * M_rows, 0.0);
      if (compute_pe)   obs_m[1].assign(bm_cnt * M_rows, 0.0);
      if (compute_mpd)  obs_m[2].assign(bm_cnt * M_rows, NA_REAL);
      if (compute_mntd) obs_m[3].assign(bm_cnt * M_rows, NA_REAL);
      if (track_sp_canape) {
        obs_pea.assign(bm_cnt * M_rows, 0.0);
        obs_rpe.assign(bm_cnt * M_rows, NA_REAL);
      }
      {
        std::vector<uint64_t> sm(static_cast<size_t>(n_sp));
        std::vector<uint64_t> bm_tmp(need_dag ? (cache_blocks ? n_blocks * U : U) : 0ULL);
        std::vector<double> cr(U), icr(U), wp;
        std::vector<int> spt, org;
        spt.reserve(static_cast<size_t>(n_sp));
        org.reserve(static_cast<size_t>(n_sp));
        if (need_dag) {
#if FB_HAS_X86_RUNTIME_SIMD
          if (use_avx2) {
            fbmp::ses_mp_eval_pd_pe_avx2(
              dag, base_bits, base_bits, base_area, pre_sp_ptr, use_dedup, M_rows, n_sp, W, n_blocks,
              null_model, compute_pd, compute_pe, cache_blocks, tree_mean_el_ptr, nullptr, m0, bm_cnt,
              sm, bm_tmp, cr, icr, wp, obs_m[0], obs_m[1],
              track_sp_canape ? &obs_pea : nullptr,
              track_sp_canape ? &obs_rpe : nullptr);
          } else
#endif
          {
            fbmp::ses_mp_eval_pd_pe_scalar(
              dag, base_bits, base_bits, base_area, pre_sp_ptr, use_dedup, M_rows, n_sp, W, n_blocks,
              null_model, compute_pd, compute_pe, cache_blocks, tree_mean_el_ptr, nullptr, m0, bm_cnt,
              sm, bm_tmp, cr, icr, wp, obs_m[0], obs_m[1],
              track_sp_canape ? &obs_pea : nullptr,
              track_sp_canape ? &obs_rpe : nullptr);
          }
        }
        if (need_coph) {
          fbmp::ses_mp_eval_coph_impl<0>(
            base_bits, base_bits, u_sp_list, use_dedup, M_rows, n_sp, W, n_nbr, compute_mpd, compute_mntd,
            nullptr, nullptr, pass_coph, spt, org, obs_m[2], obs_m[3]);
        }
      }

      // Per-chain Welford accumulators: [ch][dm * s_len + local_i]
      std::vector<std::vector<fbmp::WelfordMP>> w_ch[4];
      for (int mi = 0; mi < 4; ++mi) {
        if (!active[mi] || n_rand <= 0) continue;
        w_ch[mi].assign(static_cast<size_t>(nc), std::vector<fbmp::WelfordMP>(bm_cnt * s_len));
      }
      std::vector<std::vector<fbmp::TailCntMP>> tc_peo_ch, tc_pea_ch, tc_rpe_ch;
      if (track_sp_canape && n_rand > 0) {
        tc_peo_ch.assign(static_cast<size_t>(nc), std::vector<fbmp::TailCntMP>(bm_cnt * s_len));
        tc_pea_ch.assign(static_cast<size_t>(nc), std::vector<fbmp::TailCntMP>(bm_cnt * s_len));
        tc_rpe_ch.assign(static_cast<size_t>(nc), std::vector<fbmp::TailCntMP>(bm_cnt * s_len));
      }

      if (n_rand > 0) {
        fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nt) if(nt > 1)
#endif
        for (int ch = 0; ch < nc; ++ch) {
          if (omp_err.has_error()) continue;
          try {
            fbmp::WelfordMP* w_ptrs[4] = {
              active[0] ? w_ch[0][static_cast<size_t>(ch)].data() : nullptr,
              active[1] ? w_ch[1][static_cast<size_t>(ch)].data() : nullptr,
              active[2] ? w_ch[2][static_cast<size_t>(ch)].data() : nullptr,
              active[3] ? w_ch[3][static_cast<size_t>(ch)].data() : nullptr
            };
            fbmp::TailCntMP* t_peo = track_sp_canape ? tc_peo_ch[static_cast<size_t>(ch)].data() : nullptr;
            fbmp::TailCntMP* t_pea = track_sp_canape ? tc_pea_ch[static_cast<size_t>(ch)].data() : nullptr;
            fbmp::TailCntMP* t_rpe = track_sp_canape ? tc_rpe_ch[static_cast<size_t>(ch)].data() : nullptr;
#if FB_HAS_X86_RUNTIME_SIMD
            if (use_avx2) {
              fbmp::ses_mp_chain_avx2(
                ch, nc, n_rand, base_per_sp, rem_per_sp,
                null_model, burnin_trades, thin_trades, seed, isolated_global_fallback,
                dag, bits_obs, base_bits, base_area, pre_sp_ptr, u_sp_list, nbr_offsets, nbr_list,
                pass_coph, tree_mean_el_ptr, use_dedup, no, M_rows, n_sp, W, n_blocks, n_nbr,
                need_dag, need_coph, cache_blocks, compute_pd, compute_pe, compute_mpd, compute_mntd,
                track_sp_canape, active, m0, bm_cnt, s0, s_len, obs_m, obs_pea, obs_rpe,
                w_ptrs, t_peo, t_pea, t_rpe);
            } else
#endif
            {
              fbmp::ses_mp_chain_scalar(
                ch, nc, n_rand, base_per_sp, rem_per_sp,
                null_model, burnin_trades, thin_trades, seed, isolated_global_fallback,
                dag, bits_obs, base_bits, base_area, pre_sp_ptr, u_sp_list, nbr_offsets, nbr_list,
                pass_coph, tree_mean_el_ptr, use_dedup, no, M_rows, n_sp, W, n_blocks, n_nbr,
                need_dag, need_coph, cache_blocks, compute_pd, compute_pe, compute_mpd, compute_mntd,
                track_sp_canape, active, m0, bm_cnt, s0, s_len, obs_m, obs_pea, obs_rpe,
                w_ptrs, t_peo, t_pea, t_rpe);
            }
          } catch (...) {
            omp_err.capture();
          }
        }
        omp_err.rethrow_if_error();
      }

      if (track_sp_canape) {
        for (size_t dm = 0; dm < bm_cnt; ++dm) {
          const size_t m = m0 + dm;
          const double* ov_o = obs_m[1].data() + dm * M_rows + s0;
          const double* ov_a = obs_pea.data() + dm * M_rows + s0;
          const double* ov_r = obs_rpe.data() + dm * M_rows + s0;
          for (size_t k = 0; k < s_len; ++k) {
            stripe_pea[k * M + m] = ov_a[k];
            stripe_rpe[k * M + m] = ov_r[k];
            if (n_rand > 0) {
              fbmp::TailCntMP to, ta, tr;
              for (int ch = 0; ch < nc; ++ch) {
                to.merge(tc_peo_ch[static_cast<size_t>(ch)][dm * s_len + k]);
                ta.merge(tc_pea_ch[static_cast<size_t>(ch)][dm * s_len + k]);
                tr.merge(tc_rpe_ch[static_cast<size_t>(ch)][dm * s_len + k]);
              }
              if (to.n > 0 && std::isfinite(ov_o[k])) {
                sum_n_peo_hi[k]  += to.ge;
                sum_n_peo_lo[k]  += to.le;
                sum_n_peo_val[k] += to.n;
                sum_p_peo_hi[k]  += (static_cast<double>(to.ge) + 1.0) / (static_cast<double>(to.n) + 1.0);
                sum_p_peo_lo[k]  += (static_cast<double>(to.le) + 1.0) / (static_cast<double>(to.n) + 1.0);
                cnt_t_peo[k]     += 1;
              }
              if (ta.n > 0 && std::isfinite(ov_a[k])) {
                sum_n_pea_hi[k]  += ta.ge;
                sum_n_pea_lo[k]  += ta.le;
                sum_n_pea_val[k] += ta.n;
                sum_p_pea_hi[k]  += (static_cast<double>(ta.ge) + 1.0) / (static_cast<double>(ta.n) + 1.0);
                sum_p_pea_lo[k]  += (static_cast<double>(ta.le) + 1.0) / (static_cast<double>(ta.n) + 1.0);
                cnt_t_pea[k]     += 1;
              }
              if (tr.n > 0 && std::isfinite(ov_r[k])) {
                sum_n_rpe_hi[k]  += tr.ge;
                sum_n_rpe_lo[k]  += tr.le;
                sum_n_rpe_val[k] += tr.n;
                sum_p_rpe_hi[k]  += (static_cast<double>(tr.ge) + 1.0) / (static_cast<double>(tr.n) + 1.0);
                sum_p_rpe_lo[k]  += (static_cast<double>(tr.le) + 1.0) / (static_cast<double>(tr.n) + 1.0);
                cnt_t_rpe[k]     += 1;
              }
            }
          }
        }
      }

      // Deterministically merge per-chain Welford accumulators for trees [m0, m1)
      for (int mi = 0; mi < 4; ++mi) {
        if (!active[mi]) continue;
        for (size_t dm = 0; dm < bm_cnt; ++dm) {
          const size_t m = m0 + dm;
          const double* ov = obs_m[mi].data() + dm * M_rows + s0;
          for (size_t k = 0; k < s_len; ++k) {
            const double ob = ov[k];
            stripe_obs[mi][k * M + m] = ob;
            if (std::isfinite(ob)) cnt_obs_fin[mi][k] += 1;
            if (n_rand > 0 && std::isfinite(ob)) {
              fbmp::WelfordMP acc;
              for (int ch = 0; ch < nc; ++ch) {
                acc.merge(w_ch[mi][static_cast<size_t>(ch)][dm * s_len + k]);
              }
              if (acc.n >= 2.0) {
                double sd_v = std::sqrt(std::max(0.0, acc.m2 / (acc.n - 1.0)));
                double ref_sc = std::max(std::abs(ob), std::abs(acc.mean));
                double sd_thr = (ref_sc > 0.0) ? (1e-12 * ref_sc) : 0.0;
                double ses_v = (sd_v > sd_thr) ? ((ob - acc.mean) / sd_v) : NA_REAL;
                double p_hi = (static_cast<double>(acc.ge) + 1.0) / (acc.n + 1.0);
                double p_lo = (static_cast<double>(acc.le) + 1.0) / (acc.n + 1.0);
                double p_2t = std::min(1.0, 2.0 * std::min(p_hi, p_lo));

                stripe_ses[mi][k * M + m] = ses_v;
                sum_nm[mi][k]  += acc.mean;
                sum_nsd[mi][k] += sd_v;
                cnt_nm[mi][k]  += 1;
                sum_pv[mi][k]  += p_2t;
                cnt_p[mi][k]   += 1;
                if (std::isfinite(ses_v) && std::isfinite(p_2t) && p_2t < 0.05) {
                  if (ses_v > 0.0) cnt_over[mi][k]  += 1;
                  if (ses_v < 0.0) cnt_clust[mi][k] += 1;
                }
              }
            }
          }
          if (return_per_tree) {
            double* pt_col = REAL(per_tree_ses[mi]) + m * no;
            if (use_dedup) {
              for (size_t i = 0; i < no; ++i) {
                size_t u = static_cast<size_t>(row_to_u[i]);
                if (u >= s0 && u < s1) {
                  pt_col[i] = stripe_ses[mi][(u - s0) * M + m];
                }
              }
            } else {
              for (size_t k = 0; k < s_len; ++k) {
                pt_col[s0 + k] = stripe_ses[mi][k * M + m];
              }
            }
          }
        }
      }
    }

    // Compute exact R Type-7 quantiles for stripe [s0, s1)
    std::vector<double> sort_buf;
    sort_buf.reserve(M);
    for (int mi = 0; mi < 4; ++mi) {
      if (!active[mi]) continue;
      for (size_t k = 0; k < s_len; ++k) {
        const size_t gi = s0 + k;
        sort_buf.clear();
        const double* orow = stripe_obs[mi].data() + k * M;
        for (size_t m = 0; m < M; ++m) if (std::isfinite(orow[m])) sort_buf.push_back(orow[m]);
        std::sort(sort_buf.begin(), sort_buf.end());
        out_obs_q500[mi][gi] = fbmp::r_quantile_type7(sort_buf, 0.500);

        sort_buf.clear();
        const double* srow = stripe_ses[mi].data() + k * M;
        for (size_t m = 0; m < M; ++m) if (std::isfinite(srow[m])) sort_buf.push_back(srow[m]);
        std::sort(sort_buf.begin(), sort_buf.end());
        out_ses_q025[mi][gi] = fbmp::r_quantile_type7(sort_buf, 0.025);
        out_ses_q500[mi][gi] = fbmp::r_quantile_type7(sort_buf, 0.500);
        out_ses_q975[mi][gi] = fbmp::r_quantile_type7(sort_buf, 0.975);

        if (cnt_nm[mi][k] > 0) {
          double inv_c = 1.0 / static_cast<double>(cnt_nm[mi][k]);
          out_nmean[mi][gi] = sum_nm[mi][k] * inv_c;
          out_nsd[mi][gi]   = sum_nsd[mi][k] * inv_c;
        }
        if (cnt_p[mi][k] > 0) {
          out_p[mi][gi] = sum_pv[mi][k] / static_cast<double>(cnt_p[mi][k]);
        }
        if (n_rand >= 2 && cnt_obs_fin[mi][k] > 0) {
          double inv_f = 1.0 / static_cast<double>(cnt_obs_fin[mi][k]);
          out_p_over[mi][gi]  = static_cast<double>(cnt_over[mi][k]) * inv_f;
          out_p_clust[mi][gi] = static_cast<double>(cnt_clust[mi][k]) * inv_f;
        }
      }
    }
    if (track_sp_canape) {
      for (size_t k = 0; k < s_len; ++k) {
        const size_t gi = s0 + k;
        sort_buf.clear();
        const double* arow = stripe_pea.data() + k * M;
        for (size_t m = 0; m < M; ++m) if (std::isfinite(arow[m])) sort_buf.push_back(arow[m]);
        std::sort(sort_buf.begin(), sort_buf.end());
        ct_obs_pea_q500[gi] = fbmp::r_quantile_type7(sort_buf, 0.500);

        sort_buf.clear();
        const double* rrow = stripe_rpe.data() + k * M;
        for (size_t m = 0; m < M; ++m) if (std::isfinite(rrow[m])) sort_buf.push_back(rrow[m]);
        std::sort(sort_buf.begin(), sort_buf.end());
        ct_obs_rpe_q500[gi] = fbmp::r_quantile_type7(sort_buf, 0.500);

        if (cnt_t_peo[k] > 0) {
          ct_n_peo_hi[gi]  = static_cast<int>(sum_n_peo_hi[k]);
          ct_n_peo_lo[gi]  = static_cast<int>(sum_n_peo_lo[k]);
          ct_n_peo_val[gi] = static_cast<int>(sum_n_peo_val[k]);
          ct_p_peo_hi[gi]  = sum_p_peo_hi[k] / static_cast<double>(cnt_t_peo[k]);
          ct_p_peo_lo[gi]  = sum_p_peo_lo[k] / static_cast<double>(cnt_t_peo[k]);
        }
        if (cnt_t_pea[k] > 0) {
          ct_n_pea_hi[gi]  = static_cast<int>(sum_n_pea_hi[k]);
          ct_n_pea_lo[gi]  = static_cast<int>(sum_n_pea_lo[k]);
          ct_n_pea_val[gi] = static_cast<int>(sum_n_pea_val[k]);
          ct_p_pea_hi[gi]  = sum_p_pea_hi[k] / static_cast<double>(cnt_t_pea[k]);
          ct_p_pea_lo[gi]  = sum_p_pea_lo[k] / static_cast<double>(cnt_t_pea[k]);
        }
        if (cnt_t_rpe[k] > 0) {
          ct_n_rpe_hi[gi]  = static_cast<int>(sum_n_rpe_hi[k]);
          ct_n_rpe_lo[gi]  = static_cast<int>(sum_n_rpe_lo[k]);
          ct_n_rpe_val[gi] = static_cast<int>(sum_n_rpe_val[k]);
          ct_p_rpe_hi[gi]  = sum_p_rpe_hi[k] / static_cast<double>(cnt_t_rpe[k]);
          ct_p_rpe_lo[gi]  = sum_p_rpe_lo[k] / static_cast<double>(cnt_t_rpe[k]);
        }
      }
    }
  }

  // Keep the requested metric order followed by the optional tails and six diagnostics.
  const int metric_count = std::count(active, active + 4, true);
  fb::NamedResult out(metric_count + track_sp_canape + 6);
  for (int mi = 0; mi < 4; ++mi) {
    if (!active[mi]) continue;
    NumericVector o_obs(static_cast<R_xlen_t>(no)), o_mn(static_cast<R_xlen_t>(no)),
                  o_sd(static_cast<R_xlen_t>(no)), o_p(static_cast<R_xlen_t>(no)),
                  o_q025(static_cast<R_xlen_t>(no)), o_q500(static_cast<R_xlen_t>(no)),
                  o_q975(static_cast<R_xlen_t>(no)), o_po(static_cast<R_xlen_t>(no)),
                  o_pc(static_cast<R_xlen_t>(no));
    for (size_t i = 0; i < no; ++i) {
      size_t u = use_dedup ? static_cast<size_t>(row_to_u[i]) : i;
      const R_xlen_t ri = static_cast<R_xlen_t>(i);
      o_obs[ri]  = out_obs_q500[mi][u];
      o_mn[ri]   = out_nmean[mi][u];
      o_sd[ri]   = out_nsd[mi][u];
      o_p[ri]    = out_p[mi][u];
      o_q025[ri] = out_ses_q025[mi][u];
      o_q500[ri] = out_ses_q500[mi][u];
      o_q975[ri] = out_ses_q975[mi][u];
      o_po[ri]   = out_p_over[mi][u];
      o_pc[ri]   = out_p_clust[mi][u];
    }
    List m_lst = List::create(
      _["obs"]          = o_obs,
      _["null_mean"]    = o_mn,
      _["null_sd"]      = o_sd,
      _["ses"]          = o_q500,
      _["p_two_tailed"] = o_p,
      _["ses_q025"]     = o_q025,
      _["ses_q500"]     = o_q500,
      _["ses_q975"]     = o_q975,
      _["p_overdisp"]   = o_po,
      _["p_clust"]      = o_pc
    );
    if (return_per_tree) {
      fb::NamedResult metric(m_lst, 1);
      metric.add("per_tree_ses", per_tree_ses[mi]);
      m_lst = metric.finish();
    }
    out.add(met_names[mi], m_lst);
  }
  if (track_sp_canape) {
    NumericVector v_peo(static_cast<R_xlen_t>(no)), v_pea(static_cast<R_xlen_t>(no)), v_rpe(static_cast<R_xlen_t>(no));
    IntegerVector vn_peo_hi(static_cast<R_xlen_t>(no)), vn_peo_lo(static_cast<R_xlen_t>(no)), vn_peo_val(static_cast<R_xlen_t>(no));
    IntegerVector vn_pea_hi(static_cast<R_xlen_t>(no)), vn_pea_lo(static_cast<R_xlen_t>(no)), vn_pea_val(static_cast<R_xlen_t>(no));
    IntegerVector vn_rpe_hi(static_cast<R_xlen_t>(no)), vn_rpe_lo(static_cast<R_xlen_t>(no)), vn_rpe_val(static_cast<R_xlen_t>(no));
    NumericVector vp_peo_hi(static_cast<R_xlen_t>(no)), vp_peo_lo(static_cast<R_xlen_t>(no));
    NumericVector vp_pea_hi(static_cast<R_xlen_t>(no)), vp_pea_lo(static_cast<R_xlen_t>(no));
    NumericVector vp_rpe_hi(static_cast<R_xlen_t>(no)), vp_rpe_lo(static_cast<R_xlen_t>(no));
    for (size_t i = 0; i < no; ++i) {
      size_t u = use_dedup ? static_cast<size_t>(row_to_u[i]) : i;
      const R_xlen_t ri = static_cast<R_xlen_t>(i);
      v_peo[ri]      = out_obs_q500[1][u];
      v_pea[ri]      = ct_obs_pea_q500[u];
      v_rpe[ri]      = ct_obs_rpe_q500[u];
      vn_peo_hi[ri]  = ct_n_peo_hi[u];
      vn_peo_lo[ri]  = ct_n_peo_lo[u];
      vn_peo_val[ri] = ct_n_peo_val[u];
      vn_pea_hi[ri]  = ct_n_pea_hi[u];
      vn_pea_lo[ri]  = ct_n_pea_lo[u];
      vn_pea_val[ri] = ct_n_pea_val[u];
      vn_rpe_hi[ri]  = ct_n_rpe_hi[u];
      vn_rpe_lo[ri]  = ct_n_rpe_lo[u];
      vn_rpe_val[ri] = ct_n_rpe_val[u];
      vp_peo_hi[ri]  = ct_p_peo_hi[u];
      vp_peo_lo[ri]  = ct_p_peo_lo[u];
      vp_pea_hi[ri]  = ct_p_pea_hi[u];
      vp_pea_lo[ri]  = ct_p_pea_lo[u];
      vp_rpe_hi[ri]  = ct_p_rpe_hi[u];
      vp_rpe_lo[ri]  = ct_p_rpe_lo[u];
    }
    out.add("canape_tails", List::create(
      _["PE_obs"]       = v_peo,
      _["PE_alt"]       = v_pea,
      _["RPE"]          = v_rpe,
      _["n_pe_o_hi"]    = vn_peo_hi,
      _["n_pe_o_lo"]    = vn_peo_lo,
      _["n_pe_o_valid"] = vn_peo_val,
      _["n_pe_a_hi"]    = vn_pea_hi,
      _["n_pe_a_lo"]    = vn_pea_lo,
      _["n_pe_a_valid"] = vn_pea_val,
      _["n_rpe_hi"]     = vn_rpe_hi,
      _["n_rpe_lo"]     = vn_rpe_lo,
      _["n_rpe_valid"]  = vn_rpe_val,
      _["p_pe_o_hi"]    = vp_peo_hi,
      _["p_pe_o_lo"]    = vp_peo_lo,
      _["p_pe_a_hi"]    = vp_pea_hi,
      _["p_pe_a_lo"]    = vp_pea_lo,
      _["p_rpe_hi"]     = vp_rpe_hi,
      _["p_rpe_lo"]     = vp_rpe_lo
    ));
  }
  out.add("n_unique_clades", static_cast<int>(U));
  out.add("n_total_edges", static_cast<int>(need_dag ? dag.total_edges : 0ULL));
  out.add("n_unique_communities", static_cast<int>(M_rows));
  out.add("pass_size_used", static_cast<int>(pass_size));
  out.add("n_passes_used", static_cast<int>(n_passes_used));
  out.add("ram_budget_mb_used", eff_budget_mb);
  return out.finish();
}


// ============================================================================
// Diagnostic Helper: Single Grouped / Tiled Binary or Quantised Draw
// Enables direct unit-test verification of exact per-group species ranges,
// cell richness/stratum multisets, and random grid/hex tile partitioning.
// ============================================================================
// [[Rcpp::export(rng = false)]]
List grouped_trade_step_cpp(IntegerMatrix bin_mat,
                            int n_bins,
                            int group_mode,
                            IntegerVector site_groups0,
                            int n_site_groups,
                            NumericVector occ_x,
                            NumericVector occ_y,
                            double tile_dx,
                            double tile_dy,
                            int n_trades = 100,
                            int seed = 1) {
  if (n_bins < 2 || n_bins > 16) stop("`n_bins` must be in [2, 16] in `grouped_trade_step_cpp`.");
  if (group_mode < 1 || group_mode > 3) stop("`group_mode` must be 1, 2, or 3 in `grouped_trade_step_cpp`.");
  const int nr = bin_mat.nrow();
  const int nc = bin_mat.ncol();
  const size_t no = static_cast<size_t>(nr);
  if (nr <= 0 || nc <= 0) stop("`bin_mat` must be non-empty.");

  fbmp::Xoshiro256MP rng(static_cast<uint64_t>(seed));
  fbmp::GroupBuckets gb;
  IntegerVector assigned_group(nr, 0);

  if (group_mode == 1) {
    if (site_groups0.size() != nr || n_site_groups < 1) {
      stop("Static `site_groups0` must match nrow(bin_mat) with n_site_groups >= 1.");
    }
    gb.build_from_dense_ids(INTEGER(site_groups0), no, n_site_groups);
    for (int i = 0; i < nr; ++i) assigned_group[i] = site_groups0[i];
  } else {
    if (occ_x.size() != nr || occ_y.size() != nr) stop("`occ_x` and `occ_y` must match nrow(bin_mat).");
    if (!std::isfinite(tile_dx) || tile_dx <= 0.0 ||
        (group_mode == 2 && (!std::isfinite(tile_dy) || tile_dy <= 0.0))) {
      stop("`tile_dx` / `tile_dy` must be positive finite.");
    }
    const double* ox = REAL(occ_x);
    const double* oy = REAL(occ_y);
    double xmin = ox[0], ymin = oy[0];
    for (size_t i = 1; i < no; ++i) {
      if (ox[i] < xmin) xmin = ox[i];
      if (oy[i] < ymin) ymin = oy[i];
    }
    std::vector<uint64_t> keys;
    std::vector<std::pair<uint64_t, uint32_t>> ord;
    fbmp::build_random_tile_buckets(group_mode, ox, oy, no, xmin, ymin, tile_dx, tile_dy, rng, keys, ord, gb);
    const size_t G = gb.grp_off.size() - 1ULL;
    for (size_t g = 0; g < G; ++g) {
      for (size_t p = gb.grp_off[g]; p < gb.grp_off[g + 1ULL]; ++p) {
        assigned_group[static_cast<R_xlen_t>(gb.grp_members[p])] = static_cast<int>(g);
      }
    }
  }

  IntegerMatrix out_mat(nr, nc);
  if (n_bins == 2) {
    // Bitwise binary grouped Curveball path
    const size_t W = (static_cast<size_t>(nc) + 63ULL) / 64ULL;
    std::vector<uint64_t> bits(no * W, 0ULL);
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < nc; ++j) {
        int b = bin_mat(i, j);
        if (b != 0 && b != 1) stop("Binary `bin_mat` must contain only 0 and 1 when `n_bins == 2`.");
        if (b == 1) bits[static_cast<size_t>(i) * W + static_cast<size_t>(j >> 6)] |= (1ULL << (j & 63));
      }
    }
    std::vector<int> pool;
    pool.reserve(static_cast<size_t>(nc));
    const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
#if FB_HAS_X86_RUNTIME_SIMD
    if (use_avx2) {
      fbmp::grouped_cb_trades_avx2(bits.data(), W, n_trades, gb, rng, pool);
    } else
#endif
    {
      fbmp::grouped_cb_trades_scalar(bits.data(), W, n_trades, gb, rng, pool);
    }
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < nc; ++j) {
        uint64_t u = bits[static_cast<size_t>(i) * W + static_cast<size_t>(j >> 6)];
        out_mat(i, j) = static_cast<int>((u >> (j & 63)) & 1ULL);
      }
    }
  } else {
    // Quantised multiset + cycle + grouped 3-row/2-col swap path
    std::vector<uint8_t> cur(no * static_cast<size_t>(nc), 0u);
    std::vector<double>  val(no * static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < nc; ++j) {
        int b = bin_mat(i, j);
        if (b == NA_INTEGER || b < 0 || b >= n_bins) {
          stop("`bin_mat` entries must be in [0, n_bins - 1].");
        }
        cur[static_cast<size_t>(i) * static_cast<size_t>(nc) + static_cast<size_t>(j)] = static_cast<uint8_t>(b);
        val[static_cast<size_t>(i) * static_cast<size_t>(nc) + static_cast<size_t>(j)] = static_cast<double>(b);
      }
    }
    const int P = n_bins * (n_bins - 1) / 2;
    std::vector<int> col_buf, diff_cols, p_head(static_cast<size_t>(P), -1),
                     p_next(static_cast<size_t>(nc), -1), p_k1(static_cast<size_t>(P), 0);
    std::vector<std::vector<int>> adj(static_cast<size_t>(n_bins));
    if (gb.total_pairs > 0ULL) {
      for (int t = 0; t < n_trades; ++t) {
        size_t i1 = 0ULL, i2 = 0ULL;
        if (!gb.pick_pair(rng, i1, i2)) break;
        uint8_t* b1 = cur.data() + i1 * static_cast<size_t>(nc);
        uint8_t* b2 = cur.data() + i2 * static_cast<size_t>(nc);
        double*  v1 = val.data() + i1 * static_cast<size_t>(nc);
        double*  v2 = val.data() + i2 * static_cast<size_t>(nc);
        fbmp::quantize_curveball_trade(b1, b2, v1, v2, nullptr, nullptr, nc, n_bins, rng, col_buf, p_head, p_next, p_k1);
        fbmp::quantize_cycle_trade(b1, b2, v1, v2, nullptr, nullptr, nc, n_bins, rng, diff_cols, adj);
        if (nc >= 2 && gb.total_triples > 0ULL) {
          size_t rr[3];
          if (gb.pick_triple(rng, rr)) {
            fbmp::quantize_3row_colswap_rows(cur.data(), val.data(), nullptr, rr, nc, rng);
          }
        }
      }
    }
    for (int i = 0; i < nr; ++i) {
      for (int j = 0; j < nc; ++j) {
        out_mat(i, j) = static_cast<int>(cur[static_cast<size_t>(i) * static_cast<size_t>(nc) + static_cast<size_t>(j)]);
      }
    }
  }

  return List::create(
    _["mat"]    = out_mat,
    _["groups"] = assigned_group
  );
}
