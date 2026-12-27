#include "fb_packed_words.h"
#include "fb_simd_popcnt.h"
#include <array>
#include <filesystem>
#include <fstream>
#include <Rcpp.h>
#include "fb_omp_guard.h"
#include "fb_named_result.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
NumericMatrix biodiv_gower_cpp(const NumericMatrix& traits, const IntegerVector& type,
                              const NumericVector& range, bool legacy, int n_threads) {
  const int species = traits.nrow();
  const int variables = traits.ncol();
  if (type.size() != variables || range.size() != variables || n_threads < 1) {
    stop("Invalid Gower trait dimensions or thread count.");
  }
  const auto entries = fb::safe_mul_size(species, species, "Gower distance output");
  if (entries > static_cast<std::size_t>(R_XLEN_T_MAX)) {
    stop("Gower output exceeds addressable R vector length.");
  }
  for (int variable = 0; variable < variables; ++variable) {
    if (type[variable] < 0 || type[variable] > 3 ||
        (type[variable] == 1 && (!std::isfinite(range[variable]) || range[variable] <= 0.0))) {
      stop("Invalid Gower trait type or scaling range.");
    }
  }
  const double* values = REAL(traits);
  const int* kind = INTEGER(type);
  const double* span = REAL(range);
  NumericMatrix result(species, species);
  double* distance = REAL(result);
  const double missing = NA_REAL;
#ifdef _OPENMP
  const int threads = std::min(n_threads, std::max(1, species));
#pragma omp parallel for schedule(static) num_threads(threads) if(threads > 1)
#endif
  for (int first = 0; first < species; ++first) {
    distance[static_cast<std::size_t>(first) * species + first] = 0.0;
    for (int second = first + 1; second < species; ++second) {
      bool observed_overlap = false;
      double numerator = 0.0;
      int denominator = 0;
      for (int variable = 0; variable < variables; ++variable) {
        const auto offset = static_cast<std::size_t>(variable) * species;
        const double a = values[offset + first];
        const double b = values[offset + second];
        if (std::isnan(a) || std::isnan(b)) continue;
        observed_overlap = true;
        const int trait = kind[variable];
        if (trait == 0 || (trait == 3 && a == 0.0 && b == 0.0)) continue;
        numerator += trait == 1 ? std::abs(a - b) / span[variable] : (a != b ? 1.0 : 0.0);
        ++denominator;
      }
      const double value = denominator > 0 ? numerator / denominator :
        (legacy && observed_overlap ? 0.0 : missing);
      distance[static_cast<std::size_t>(first) * species + second] = value;
      distance[static_cast<std::size_t>(second) * species + first] = value;
    }
  }
  return result;
}

namespace fbsf {

static inline uint64_t sm64(uint64_t& x) noexcept {
  uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static inline uint64_t mix_seed(uint64_t a, uint64_t b, uint64_t c) noexcept {
  uint64_t x = a ^ 0xBF58476D1CE4E5B9ULL;
  sm64(x); x ^= b;
  sm64(x); x ^= c;
  return sm64(x);
}

struct Xoshiro256 {
  uint64_t s[4];
  explicit Xoshiro256(uint64_t seed) noexcept {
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

// Evaluate exact biodiv_functional() metrics on a community matrix (col-major N x S)
// with optional species trait permutation `perm[s]` (identity when perm is empty).
// Strictly matches empty/singleton rules + fixed-order FE occupied-area denominators
template <typename ReadSite>
static void eval_func_one(ReadSite&& read_site, int N, int S,
                          const std::vector<int>& perm,
                          const std::vector<double>& T_raw, int n_tr_raw,
                          const std::vector<double>& T_std, int n_tr_std,
                          const std::vector<double>& D_tr,
                          const std::vector<double>& area_vec,
                          const std::vector<std::vector<int>>& edge_tips,
                          const std::vector<double>& edge_len,
                          double tot_tree_len,
                          bool do_cwm, bool do_fdis, bool do_raoq, bool do_fd, bool do_fe,
                          std::vector<double>& cwm_out,
                          std::vector<double>& fdis_out,
                          std::vector<double>& raoq_out,
                          std::vector<double>& fd_out,
                          std::vector<double>& fe_out) {
  const bool use_perm = !perm.empty();
  const bool valid_tree = (S >= 2 && tot_tree_len > 0.0 && !edge_tips.empty());
  if (do_cwm)  cwm_out.assign(static_cast<size_t>(N) * static_cast<size_t>(n_tr_raw), NA_REAL);
  if (do_fdis) fdis_out.assign(static_cast<size_t>(N), NA_REAL);
  if (do_raoq) raoq_out.assign(static_cast<size_t>(N), NA_REAL);
  // return NA_REAL for FD/FE when S < 2 or tree length == 0 (exact biodiv_functional() parity!)
  if (do_fd)   fd_out.assign(static_cast<size_t>(N), valid_tree ? 0.0 : NA_REAL);
  if (do_fe)   fe_out.assign(static_cast<size_t>(N), valid_tree ? 0.0 : NA_REAL);

  const size_t site_words = (static_cast<size_t>(N) + 63U) / 64U;
  const size_t species_words = (static_cast<size_t>(S) + 63U) / 64U;
  const bool tree_metrics = valid_tree && (do_fd || do_fe);
  std::vector<uint64_t> species_sites(tree_metrics ? static_cast<size_t>(S) * site_words : 0U, 0);
  std::vector<int> present_species;
  present_species.reserve(static_cast<size_t>(S));

  // 1. CWM, FDis, RaoQ (exact match to functional_traits_cpp in biodiv_v02.cpp!)
  std::vector<double> c_sum(static_cast<size_t>(std::max(1, n_tr_std)));
  std::vector<int> c_cnt(static_cast<size_t>(std::max(1, n_tr_std)));

  for (int i = 0; i < N; ++i) {
    const unsigned char* row = read_site(static_cast<size_t>(i));
    present_species.clear();
    for (size_t w = 0; w < species_words; ++w) {
      uint64_t word = fb_bits::load_word(row, w);
      while (word != 0) {
        const size_t species = w * 64U + static_cast<size_t>(fb_simd::ctz64(word));
        if (species >= static_cast<size_t>(S)) throw std::runtime_error("Dirty padding in a packed functional community.");
        const int mapped = use_perm ? perm[species] : static_cast<int>(species);
        present_species.push_back(mapped);
        if (tree_metrics) {
          const size_t site = static_cast<size_t>(i);
          species_sites[static_cast<size_t>(mapped) * site_words + site / 64U] |= 1ULL << (site % 64U);
        }
        word &= word - 1U;
      }
    }
    const auto& sp = present_species;
    const int k = static_cast<int>(sp.size());
    if (k == 0) continue;  // empty cell -> NA for CWM/FDis/RaoQ

    if (do_cwm) {
      for (int t = 0; t < n_tr_raw; ++t) {
        double sm = 0.0; int cnt = 0;
        for (int a = 0; a < k; ++a) {
          const double v = T_raw[static_cast<size_t>(sp[static_cast<size_t>(a)]) * static_cast<size_t>(n_tr_raw) + static_cast<size_t>(t)];
          if (std::isfinite(v)) { sm += v; ++cnt; }
        }
        if (cnt > 0) cwm_out[static_cast<size_t>(t) * static_cast<size_t>(N) + static_cast<size_t>(i)] = sm / static_cast<double>(cnt);
      }
    }

    if (do_fdis) {
      if (k == 1) {
        fdis_out[static_cast<size_t>(i)] = 0.0;
      } else {
        std::fill(c_sum.begin(), c_sum.end(), 0.0);
        std::fill(c_cnt.begin(), c_cnt.end(), 0);
        for (int a = 0; a < k; ++a) {
          const double* tr = T_std.data() + static_cast<size_t>(sp[static_cast<size_t>(a)]) * static_cast<size_t>(n_tr_std);
          for (int t = 0; t < n_tr_std; ++t) {
            if (std::isfinite(tr[t])) { c_sum[static_cast<size_t>(t)] += tr[t]; ++c_cnt[static_cast<size_t>(t)]; }
          }
        }
        for (int t = 0; t < n_tr_std; ++t) {
          c_sum[static_cast<size_t>(t)] = (c_cnt[static_cast<size_t>(t)] > 0) ? (c_sum[static_cast<size_t>(t)] / static_cast<double>(c_cnt[static_cast<size_t>(t)])) : NA_REAL;
        }
        double d_tot = 0.0; int ok_sp = 0;
        for (int a = 0; a < k; ++a) {
          const double* tr = T_std.data() + static_cast<size_t>(sp[static_cast<size_t>(a)]) * static_cast<size_t>(n_tr_std);
          double sq = 0.0; int nd = 0;
          for (int t = 0; t < n_tr_std; ++t) {
            if (std::isfinite(tr[t]) && std::isfinite(c_sum[static_cast<size_t>(t)])) {
              double df = tr[t] - c_sum[static_cast<size_t>(t)];
              sq += df * df;
              ++nd;
            }
          }
          if (nd > 0) { d_tot += std::sqrt(sq); ++ok_sp; }
        }
        if (ok_sp > 0) fdis_out[static_cast<size_t>(i)] = d_tot / static_cast<double>(ok_sp);
      }
    }

    if (do_raoq) {
      if (k == 1) {
        raoq_out[static_cast<size_t>(i)] = 0.0;
      } else {
        double sum_d = 0.0;
        for (int a = 0; a < k; ++a) {
          const int sa = sp[static_cast<size_t>(a)];
          for (int b = a + 1; b < k; ++b) {
            sum_d += D_tr[static_cast<size_t>(sa) * static_cast<size_t>(S) + static_cast<size_t>(sp[static_cast<size_t>(b)])];
          }
        }
        // RaoQ with equal abundance p_a = 1/k: sum_{a,b} p_a p_b d_{ab} = 2 * sum_{a<b} d_{ab} / k^2
        raoq_out[static_cast<size_t>(i)] = (2.0 * sum_d) / (static_cast<double>(k) * static_cast<double>(k));
      }
    }
  }

  // OR descendant occupancy by site word. Visits to occupied cells retain the
  // original ascending site order for the per-draw FE area denominator.
  if (tree_metrics) {
    const double inv_tot_len = 1.0 / tot_tree_len;
    std::vector<uint64_t> branch_sites(site_words);
    for (size_t e = 0; e < edge_tips.size(); ++e) {
      const double elen = edge_len[e];
      if (elen <= 0.0) continue;
      std::fill(branch_sites.begin(), branch_sites.end(), 0);
      for (int tip : edge_tips[e]) {
        const uint64_t* occupied = species_sites.data() + static_cast<size_t>(tip) * site_words;
        for (size_t w = 0; w < site_words; ++w) branch_sites[w] |= occupied[w];
      }
      double branch_area = 0.0;
      for (size_t w = 0; w < site_words; ++w) {
        uint64_t word = branch_sites[w];
        while (word != 0) {
          const size_t site = w * 64U + static_cast<size_t>(fb_simd::ctz64(word));
          branch_area += area_vec[site];
          word &= word - 1U;
        }
      }
      if (branch_area <= 0.0) continue;
      const double fd_add = elen * inv_tot_len;
      const double fe_add = elen / branch_area;
      for (size_t w = 0; w < site_words; ++w) {
        uint64_t word = branch_sites[w];
        while (word != 0) {
          const size_t site = w * 64U + static_cast<size_t>(fb_simd::ctz64(word));
          if (do_fd) fd_out[site] += fd_add;
          if (do_fe) fe_out[site] += fe_add;
          word &= word - 1U;
        }
      }
    }
  }
}

// A disk draw is read by contiguous groups of complete sites. The buffer is
// reused across files and is independent of the number of null draws.
class PackedDrawReader {
 public:
  PackedDrawReader(size_t n_sites, size_t row_bytes)
      : n_sites_(n_sites), row_bytes_(row_bytes),
        rows_per_read_(std::max<size_t>(1, (1U << 20) / row_bytes)),
        buffer_(std::min(n_sites, rows_per_read_) * row_bytes) {}

  void open(const std::filesystem::path& path) {
    stream_.close();
    stream_.clear();
    stream_.open(path, std::ios::binary);
    if (!stream_ || std::filesystem::file_size(path) != n_sites_ * row_bytes_) {
      throw std::runtime_error("Packed functional null draw is unreadable or has the wrong byte length.");
    }
    first_ = end_ = 0;
  }

  const unsigned char* row(size_t site) {
    if (site == end_) {
      first_ = site;
      end_ = std::min(n_sites_, first_ + rows_per_read_);
      const size_t bytes = (end_ - first_) * row_bytes_;
      stream_.read(reinterpret_cast<char*>(buffer_.data()), static_cast<std::streamsize>(bytes));
      if (!stream_) throw std::runtime_error("Short read in a packed functional null draw.");
    }
    return buffer_.data() + (site - first_) * row_bytes_;
  }

 private:
  size_t n_sites_;
  size_t row_bytes_;
  size_t rows_per_read_;
  size_t first_ = 0;
  size_t end_ = 0;
  std::vector<unsigned char> buffer_;
  std::ifstream stream_;
};

struct CompensatedSum {
  double value = 0.0;
  double correction = 0.0;

  void add(double term) noexcept {
    const double adjusted = term - correction;
    const double next = value + adjusted;
    correction = (next - value) - adjusted;
    value = next;
  }
};

struct NullMoments {
  double origin = 0.0;
  CompensatedSum mean;
  CompensatedSum squares;
  int count = 0;
  int high = 0;
  int low = 0;

  void observe(double x, double observed, bool exact) noexcept {
    ++count;
    const double tol = 1e-12 * std::max(std::fabs(observed), std::fabs(x));
    high += x >= observed - tol;
    low += x <= observed + tol;
    if (exact) {
      mean.value += x;
      return;
    }
    if (count == 1) origin = x;
    const double shifted = x - origin;
    const double difference = shifted - mean.value;
    mean.add(difference / static_cast<double>(count));
    squares.add(difference * (shifted - mean.value));
  }

  double null_mean(bool exact) const noexcept {
    return exact ? mean.value / static_cast<double>(count) : origin + mean.value;
  }
};

// Older internal callers may supply a dense binary community directly.
RawVector pack_nonzero(const IntegerMatrix& matrix) {
  const size_t sites = static_cast<size_t>(matrix.nrow());
  const size_t species = static_cast<size_t>(matrix.ncol());
  const size_t row_bytes = ((species + 63U) / 64U) * sizeof(uint64_t);
  RawVector bits(static_cast<R_xlen_t>(sites * row_bytes), 0);
  unsigned char* output = RAW(bits);
  const int* input = INTEGER(matrix);
  for (size_t s = 0; s < species; ++s) {
    const int* column = input + s * sites;
    for (size_t row = 0; row < sites; ++row) {
      if (column[row] != 0) output[row * row_bytes + s / 8U] |= 1U << (s % 8U);
    }
  }
  return bits;
}

}  // namespace fbsf

// =============================================================================
// C++17 OpenMP Functional Diversity SES (CWM, FDis, RaoQ, FD, FE)
// Continuous fastnulls chains are written to canonical packed files in one run.
// This consumer keeps the original replicate order for both accumulation modes.
// =============================================================================
// [[Rcpp::export(rng = false)]]
List ses_functional_packed_cpp(const RawVector& obs_bits,
                        int n_sites,
                        int n_species,
                        const CharacterVector& null_paths,
                        bool is_trait_shuffle,
                        const NumericMatrix& traits_raw,
                        const NumericMatrix& traits_std,
                        const NumericMatrix& dist_mat,
                        const NumericVector& area_vec,
                        const List& edge_tips_0b,
                        const NumericVector& edge_len,
                        bool do_cwm, bool do_fdis, bool do_raoq, bool do_fd, bool do_fe,
                        int n_rand,
                        int seed,
                        bool exact_two_pass = false,
                        int batch_size = 5,
                        SEXP legacy_dense_draws = R_NilValue) {
  const int N = n_sites;
  const int S = n_species;
  if (N < 1 || S < 1) stop("The observed community must contain at least one site and one species.");
  if (n_rand < 1 || batch_size < 1) stop("`n_rand` and `batch_size` must be >= 1.");
  const List legacy = Rf_isNull(legacy_dense_draws) ? List(0) : List(legacy_dense_draws);
  const bool dense_input = legacy.size() != 0;
  if (!is_trait_shuffle && (dense_input ? legacy.size() : null_paths.size()) != n_rand) {
    stop("Expected one community per null draw.");
  }
  if (dense_input) {
    for (int rep = 0; rep < n_rand; ++rep) {
      const SEXP matrix = legacy[rep];
      if (!Rf_isInteger(matrix) || !Rf_isMatrix(matrix) || Rf_nrows(matrix) != N || Rf_ncols(matrix) != S) {
        stop("`null_mats[[%d]]` must be an integer matrix with dimensions %d x %d.", rep + 1, N, S);
      }
    }
  }
  const size_t row_bytes = ((static_cast<size_t>(S) + 63U) / 64U) * sizeof(uint64_t);
  if (static_cast<size_t>(obs_bits.size()) != static_cast<size_t>(N) * row_bytes) {
    stop("The observed packed community does not match the declared dimensions.");
  }
  const bool exact = exact_two_pass || is_trait_shuffle;
  if (area_vec.size() != N) stop("`area_vec` length (%lld) must match N (%d).", static_cast<long long>(area_vec.size()), N);
  if (do_cwm && traits_raw.nrow() != S) stop("`traits_raw` nrow (%d) must match S (%d).", traits_raw.nrow(), S);
  if (do_fdis && traits_std.nrow() != S) stop("`traits_std` nrow (%d) must match S (%d).", traits_std.nrow(), S);
  if (do_raoq && (dist_mat.nrow() != S || dist_mat.ncol() != S)) {
    stop("`dist_mat` dimensions (%d x %d) must be %d x %d.", dist_mat.nrow(), dist_mat.ncol(), S, S);
  }
  if (edge_len.size() != edge_tips_0b.size()) {
    stop("`edge_len` and `edge_tips_0b` lengths must match.");
  }
  const int n_tr_raw = do_cwm ? traits_raw.ncol() : 0;
  const int n_tr_std = do_fdis ? traits_std.ncol() : 0;

  std::vector<double> T_raw(static_cast<size_t>(S) * static_cast<size_t>(n_tr_raw));
  for (int s = 0; s < S; ++s)
    for (int t = 0; t < n_tr_raw; ++t)
      T_raw[static_cast<size_t>(s) * static_cast<size_t>(n_tr_raw) + static_cast<size_t>(t)] = traits_raw(s, t);

  std::vector<double> T_std(static_cast<size_t>(S) * static_cast<size_t>(n_tr_std));
  for (int s = 0; s < S; ++s)
    for (int t = 0; t < n_tr_std; ++t)
      T_std[static_cast<size_t>(s) * static_cast<size_t>(n_tr_std) + static_cast<size_t>(t)] = traits_std(s, t);

  std::vector<double> D_tr(do_raoq ? static_cast<size_t>(S) * static_cast<size_t>(S) : 0ULL);
  if (do_raoq) {
    for (int a = 0; a < S; ++a)
      for (int b = 0; b < S; ++b)
        D_tr[static_cast<size_t>(a) * static_cast<size_t>(S) + static_cast<size_t>(b)] = dist_mat(a, b);
  }

  std::vector<double> area(static_cast<size_t>(N));
  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(area_vec[i]) || area_vec[i] <= 0.0) {
      stop("`area_vec` must contain strictly positive finite cell areas.");
    }
    area[static_cast<size_t>(i)] = area_vec[i];
  }

  const size_t E = static_cast<size_t>(edge_tips_0b.size());
  std::vector<std::vector<int>> etips(E);
  std::vector<double> elen(E, 0.0);
  double tot_len = 0.0;
  for (size_t e = 0; e < E; ++e) {
    IntegerVector tv = edge_tips_0b[static_cast<R_xlen_t>(e)];
    etips[e].reserve(static_cast<size_t>(tv.size()));
    for (R_xlen_t k = 0; k < tv.size(); ++k) {
      if (tv[k] == NA_INTEGER || tv[k] < 0 || tv[k] >= S) {
        stop("`edge_tips_0b[[%lld]]` contains out-of-range species tip index (expected 0..%d).",
             static_cast<long long>(e + 1), S - 1);
      }
      etips[e].push_back(tv[k]);
    }
    const double el = edge_len[static_cast<R_xlen_t>(e)];
    if (!std::isfinite(el) || el < 0.0) stop("`edge_len` must contain finite non-negative branch lengths.");
    elen[e] = el;
    tot_len += elen[e];
  }

  const unsigned char* observed = RAW_RO(obs_bits);
  const auto observed_row = [observed, row_bytes](size_t site) {
    return observed + site * row_bytes;
  };
  using MetricValues = std::array<std::vector<double>, 5>;
  MetricValues observed_values;
  MetricValues draw_values;
  const auto evaluate = [&](const auto& read_site, const std::vector<int>& permutation,
                            MetricValues& values) {
    fbsf::eval_func_one(read_site, N, S, permutation, T_raw, n_tr_raw, T_std, n_tr_std,
                        D_tr, area, etips, elen, tot_len,
                        do_cwm, do_fdis, do_raoq, do_fd, do_fe,
                        values[0], values[1], values[2], values[3], values[4]);
  };
  std::vector<int> permutation;
  evaluate(observed_row, permutation, observed_values);
  std::array<std::vector<fbsf::NullMoments>, 5> totals;
  for (size_t metric = 0; metric < totals.size(); ++metric) {
    totals[metric].resize(observed_values[metric].size());
  }

  std::vector<std::filesystem::path> paths;
  paths.reserve(static_cast<size_t>(null_paths.size()));
  for (R_xlen_t i = 0; i < null_paths.size(); ++i) {
    const String path = null_paths[i];
    if (path == NA_STRING) stop("Null draw paths must not be missing.");
    paths.emplace_back(std::filesystem::u8path(Rf_translateCharUTF8(path.get_sexp())));
  }
  fbsf::PackedDrawReader disk_reader(static_cast<size_t>(N), row_bytes);
  for (int pass = 0; pass < (exact ? 2 : 1); ++pass) {
    for (int begin = 0; begin < n_rand;) {
      const int end = begin + std::min(batch_size, n_rand - begin);
      for (int rep = begin; rep < end; ++rep) {
        if (is_trait_shuffle) {
          fbsf::Xoshiro256 rng(fbsf::mix_seed(static_cast<uint64_t>(seed), 0xF05EULL,
                                           static_cast<uint64_t>(rep + 1)));
          permutation.resize(static_cast<size_t>(S));
          std::iota(permutation.begin(), permutation.end(), 0);
          for (int i = S - 1; i > 0; --i) {
            const int j = static_cast<int>(rng.next_below(static_cast<uint64_t>(i + 1)));
            std::swap(permutation[static_cast<size_t>(i)], permutation[static_cast<size_t>(j)]);
          }
          evaluate(observed_row, permutation, draw_values);
        } else if (dense_input) {
          const RawVector packed = fbsf::pack_nonzero(as<IntegerMatrix>(legacy[rep]));
          const unsigned char* bytes = RAW_RO(packed);
          evaluate([bytes, row_bytes](size_t site) { return bytes + site * row_bytes; },
                   permutation, draw_values);
        } else {
          disk_reader.open(paths[static_cast<size_t>(rep)]);
          evaluate([&disk_reader](size_t site) { return disk_reader.row(site); },
                   permutation, draw_values);
        }
        for (size_t metric = 0; metric < totals.size(); ++metric) {
          const auto& values = draw_values[metric];
          const auto& reference = observed_values[metric];
          for (size_t i = 0; i < values.size(); ++i) {
            if (!std::isfinite(values[i]) || !std::isfinite(reference[i])) continue;
            auto& cell = totals[metric][i];
            if (pass == 0) {
              cell.observe(values[i], reference[i], exact);
            } else if (cell.count >= 2) {
              const double difference = values[i] - cell.null_mean(true);
              cell.squares.value += difference * difference;
            }
          }
        }
      }
      Rcpp::checkUserInterrupt();
      begin = end;
    }
  }

  const auto summarize = [&](size_t metric, size_t offset, size_t len) {
    NumericVector o_v(len), m_v(len, NA_REAL), s_v(len, NA_REAL), ses_v(len, NA_REAL), p_v(len, NA_REAL);
    IntegerVector nv_v(len, 0);
    for (size_t i = 0; i < len; ++i) {
      const auto& cell = totals[metric][offset + i];
      const double ov = observed_values[metric][offset + i];
      o_v[i] = ov;
      nv_v[i] = cell.count;
      if (cell.count == 0) continue;
      const double mu = cell.null_mean(exact);
      m_v[i] = mu;
      if (cell.count >= 2) {
        const double sd = std::sqrt(std::max(0.0, cell.squares.value / static_cast<double>(cell.count - 1)));
        s_v[i] = sd;
        const double reference_scale = std::max(std::fabs(ov), std::fabs(mu));
        const double threshold = reference_scale > 0.0 ? 1e-12 * reference_scale : 0.0;
        if (sd > threshold) ses_v[i] = (ov - mu) / sd;
      }
      const double ph = static_cast<double>(cell.high + 1) / static_cast<double>(cell.count + 1);
      const double pl = static_cast<double>(cell.low + 1) / static_cast<double>(cell.count + 1);
      p_v[i] = std::min(1.0, 2.0 * std::min(ph, pl));
    }
    return List::create(Named("obs") = o_v, Named("null_mean") = m_v, Named("null_sd") = s_v,
                        Named("ses") = ses_v, Named("p_two_tailed") = p_v, Named("n_valid") = nv_v);
  };

  fb::NamedResult out(do_fdis + do_raoq + do_fd + do_fe + do_cwm);
  if (do_fdis) out.add("FDis", summarize(1, 0, static_cast<size_t>(N)));
  if (do_raoq) out.add("RaoQ", summarize(2, 0, static_cast<size_t>(N)));
  if (do_fd)   out.add("FD", summarize(3, 0, static_cast<size_t>(N)));
  if (do_fe)   out.add("FE", summarize(4, 0, static_cast<size_t>(N)));
  if (do_cwm) {
    List cwm_list(n_tr_raw);
    for (int t = 0; t < n_tr_raw; ++t) {
      cwm_list[t] = summarize(0, static_cast<size_t>(t) * static_cast<size_t>(N), static_cast<size_t>(N));
    }
    out.add("CWM", cwm_list);
  }
  return out.finish();
}

// Preserve the internal kernel interface used by existing validation scripts.
// [[Rcpp::export(rng = false)]]
List ses_functional_cpp(const IntegerMatrix& X_obs,
                        const List& null_mats,
                        bool is_trait_shuffle,
                        const NumericMatrix& traits_raw,
                        const NumericMatrix& traits_std,
                        const NumericMatrix& dist_mat,
                        const NumericVector& area_vec,
                        const List& edge_tips_0b,
                        const NumericVector& edge_len,
                        bool do_cwm, bool do_fdis, bool do_raoq, bool do_fd, bool do_fe,
                        int n_rand,
                        int seed,
                        int n_threads) {
  (void)n_threads;
  if (n_rand < 1) stop("`n_rand` must be >= 1.");
  if (!is_trait_shuffle && null_mats.size() < 1) stop("`null_mats` must contain at least 1 null matrix.");
  const int draws = is_trait_shuffle ? n_rand : static_cast<int>(null_mats.size());
  return ses_functional_packed_cpp(fbsf::pack_nonzero(X_obs), X_obs.nrow(), X_obs.ncol(),
                                   CharacterVector(0), is_trait_shuffle, traits_raw, traits_std,
                                   dist_mat, area_vec, edge_tips_0b, edge_len, do_cwm, do_fdis,
                                   do_raoq, do_fd, do_fe, draws, seed, true, 5,
                                   is_trait_shuffle ? R_NilValue : static_cast<SEXP>(null_mats));
}
