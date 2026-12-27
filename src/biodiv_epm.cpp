// Wave 4 epm-inspired native kernels.  The R wrappers perform scientific
// input alignment; this translation unit keeps the computational paths
// allocation-free with respect to the R API inside OpenMP loops.
#include <Rcpp.h>
#include "fb_omp_guard.h"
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

// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]

namespace fb_epm {

FB_ALWAYS_INLINE int popcount64(std::uint64_t value) noexcept {
  return fb_simd::popcnt64(value);
}

FB_ALWAYS_INLINE int ctz64(std::uint64_t value) noexcept {
  return fb_simd::ctz64(value);
}

inline int effective_threads(int n_threads) {
  int threads = std::max(1, n_threads);
#ifndef _OPENMP
  threads = 1;
#endif
  return threads;
}

inline bool is_missing(double value) {
  return !std::isfinite(value);
}

// Match the R pairwise-distance oracle in both the packed and streaming paths.
// Round the product before addition even when the compiler contracts to FMA.
inline double pairwise_square(double difference) noexcept {
  const volatile double square = difference * difference;
  return square;
}

double quantile_type7(std::vector<double>& values, double probability) {
  if (values.empty()) return NA_REAL;
  std::sort(values.begin(), values.end());
  if (values.size() == 1U) return values[0];
  double position = (static_cast<double>(values.size()) - 1.0) * probability;
  std::size_t lower = static_cast<std::size_t>(std::floor(position));
  std::size_t upper = static_cast<std::size_t>(std::ceil(position));
  double fraction = position - static_cast<double>(lower);
  return values[lower] + fraction * (values[upper] - values[lower]);
}

double summarize_values(const std::vector<double>& values,
                        int summary_code,
                        int min_species) {
  if (values.empty()) return NA_REAL;

  if (summary_code == 0) {
    double total = 0.0;
    for (double value : values) total += value;
    return total / static_cast<double>(values.size());
  }

  std::vector<double> ordered(values.begin(), values.end());
  if (summary_code == 1) {
    std::sort(ordered.begin(), ordered.end());
    std::size_t middle = ordered.size() / 2U;
    if (ordered.size() % 2U == 0U) {
      return 0.5 * (ordered[middle - 1U] + ordered[middle]);
    }
    return ordered[middle];
  }

  if (static_cast<int>(values.size()) < min_species) return NA_REAL;
  for (double value : values) {
    if (!std::isfinite(value)) return NA_REAL;
  }

  if (summary_code == 2) {
    if (values.size() < 2U) return NA_REAL;
    double mean = std::accumulate(values.begin(), values.end(), 0.0) /
      static_cast<double>(values.size());
    double sum_squared = 0.0;
    for (double value : values) {
      double difference = value - mean;
      sum_squared += difference * difference;
    }
    return sum_squared / static_cast<double>(values.size() - 1U);
  }

  double first_quartile = quantile_type7(ordered, 0.25);
  double third_quartile = quantile_type7(ordered, 0.75);
  return third_quartile - first_quartile;
}

void validate_bit_buffer(const Rcpp::RawVector& bits_raw,
                         std::size_t n_cells,
                         int n_species) {
  if (n_species <= 0) Rcpp::stop("`n_species` must be positive.");
  std::size_t words = static_cast<std::size_t>((n_species + 63) / 64);
  std::size_t expected = n_cells * words * 8ULL;
  if (static_cast<std::size_t>(bits_raw.size()) != expected) {
    Rcpp::stop("`bits_raw` buffer size does not match the supplied dimensions.");
  }
  int remainder = n_species % 64;
  if (remainder != 0 && n_cells > 0U) {
    std::uint64_t allowed = (1ULL << remainder) - 1ULL;
    const unsigned char* bytes = RAW_RO(bits_raw);
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
      std::uint64_t tail = fb_bits::load_word(bytes, cell * words + words - 1U);
      if ((tail & ~allowed) != 0ULL) {
        Rcpp::stop("`bits_raw` contains species bits outside `n_species`.");
      }
    }
  }
}

void validate_tree(const Rcpp::IntegerVector& parent0,
                   const Rcpp::IntegerVector& child0,
                   const Rcpp::NumericVector& edge_length,
                   int n_tips,
                   int n_nodes,
                   std::vector<int>& parent,
                   std::vector<double>& branch_length) {
  if (n_tips < 2 || n_nodes < n_tips) {
    Rcpp::stop("The supplied phylogeny must contain at least two tips.");
  }
  if (parent0.size() != child0.size() || parent0.size() != edge_length.size()) {
    Rcpp::stop("Tree edge arrays have inconsistent lengths.");
  }
  if (parent0.size() != n_nodes - 1) {
    Rcpp::stop("A rooted tree must contain n_nodes - 1 edges.");
  }

  parent.assign(static_cast<std::size_t>(n_nodes), -1);
  branch_length.assign(static_cast<std::size_t>(n_nodes), 0.0);
  for (R_xlen_t edge = 0; edge < parent0.size(); ++edge) {
    int parent_node = parent0[edge];
    int child_node = child0[edge];
    double length = edge_length[edge];
    if (parent_node < 0 || parent_node >= n_nodes ||
        child_node < 0 || child_node >= n_nodes || parent_node == child_node) {
      Rcpp::stop("Tree edge indices are out of range.");
    }
    if (child_node < n_tips) {
      // Tips in a rooted ape tree may not have children.
      if (parent[static_cast<std::size_t>(child_node)] != -1) {
        Rcpp::stop("A tree tip has more than one parent.");
      }
    } else if (parent[static_cast<std::size_t>(child_node)] != -1) {
      Rcpp::stop("A tree node has more than one parent.");
    }
    if (!std::isfinite(length) || length < 0.0) {
      Rcpp::stop("Tree branch lengths must be finite and non-negative.");
    }
    parent[static_cast<std::size_t>(child_node)] = parent_node;
    branch_length[static_cast<std::size_t>(child_node)] = length;
  }

  int root_count = 0;
  int root_node = -1;
  for (int node = 0; node < n_nodes; ++node) {
    if (parent[static_cast<std::size_t>(node)] < 0) {
      ++root_count;
      root_node = node;
    }
  }
  if (root_count != 1 || root_node < n_tips) {
    Rcpp::stop("The supplied tree must have exactly one internal root.");
  }

  for (int tip = 0; tip < n_tips; ++tip) {
    std::vector<unsigned char> visited(static_cast<std::size_t>(n_nodes), 0U);
    int node = tip;
    while (node >= 0) {
      if (visited[static_cast<std::size_t>(node)] != 0U) {
        Rcpp::stop("The supplied tree contains a cycle.");
      }
      visited[static_cast<std::size_t>(node)] = 1U;
      node = parent[static_cast<std::size_t>(node)];
    }
  }
}

struct Xoshiro256ss {
  std::uint64_t state[4];

  static std::uint64_t splitmix64(std::uint64_t& value) {
    value += 0x9E3779B97F4A7C15ULL;
    std::uint64_t result = value;
    result = (result ^ (result >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    result = (result ^ (result >> 27U)) * 0x94D049BB133111EBULL;
    return result ^ (result >> 31U);
  }

  explicit Xoshiro256ss(std::uint64_t seed) {
    std::uint64_t value = seed;
    for (int index = 0; index < 4; ++index) state[index] = splitmix64(value);
  }

  std::uint64_t next() {
    const std::uint64_t result =
      (((state[1] * 5ULL) << 7U) |
       ((state[1] * 5ULL) >> 57U)) * 9ULL;
    const std::uint64_t temporary = state[1] << 17U;
    state[2] ^= state[0];
    state[3] ^= state[1];
    state[1] ^= state[2];
    state[0] ^= state[3];
    state[2] ^= temporary;
    state[3] = (state[3] << 45U) | (state[3] >> 19U);
    return result;
  }

  std::uint64_t bounded(std::uint64_t upper_exclusive) {
    if (upper_exclusive <= 1ULL) return 0ULL;
    const std::uint64_t limit =
      std::numeric_limits<std::uint64_t>::max() -
      (std::numeric_limits<std::uint64_t>::max() % upper_exclusive);
    std::uint64_t value = 0ULL;
    do {
      value = next();
    } while (value >= limit);
    return value % upper_exclusive;
  }
};

std::uint64_t null_seed(int seed, int repetition) {
  std::uint64_t value = static_cast<std::uint32_t>(seed);
  value ^= 0x94D049BB133111EBULL * (static_cast<std::uint64_t>(repetition) + 1ULL);
  return value;
}

void shuffle_indices(std::vector<int>& values, Xoshiro256ss& generator) {
  for (std::size_t index = values.size(); index > 1U; --index) {
    std::size_t swap_index = static_cast<std::size_t>(
      generator.bounded(static_cast<std::uint64_t>(index)));
    std::swap(values[index - 1U], values[swap_index]);
  }
}

double sample_variance_buf(const std::vector<int>& species,
                           const double* trait_ptr,
                           int n_sp,
                           int trait_index,
                           bool na_rm,
                           int min_species,
                           std::vector<double>& values) {
  values.clear();
  const std::size_t col_off = static_cast<std::size_t>(trait_index) * static_cast<std::size_t>(n_sp);
  for (int species_index : species) {
    double value = trait_ptr[col_off + static_cast<std::size_t>(species_index)];
    if (is_missing(value)) {
      if (!na_rm) return NA_REAL;
      continue;
    }
    values.push_back(value);
  }
  if (static_cast<int>(values.size()) < min_species || values.size() < 2U) return NA_REAL;
  double mean = std::accumulate(values.begin(), values.end(), 0.0) /
    static_cast<double>(values.size());
  double sum_squared = 0.0;
  for (double value : values) {
    double difference = value - mean;
    sum_squared += difference * difference;
  }
  return sum_squared / static_cast<double>(values.size() - 1U);
}

double disparity_for_species_fast(const std::vector<int>& species,
                                  const std::uint8_t* sp_complete,
                                  const double* trait_ptr,
                                  int n_sp,
                                  int n_traits,
                                  bool na_rm,
                                  int min_species,
                                  std::vector<int>& complete,
                                  std::vector<double>& val_buf) {
  complete.clear();
  for (int species_index : species) {
    const bool complete_row = (sp_complete[static_cast<std::size_t>(species_index)] != 0U);
    if (!complete_row && !na_rm) return NA_REAL;
    if (complete_row) complete.push_back(species_index);
  }
  if (static_cast<int>(complete.size()) < min_species || complete.size() < 2U) return NA_REAL;

  double result = 0.0;
  for (int trait = 0; trait < n_traits; ++trait) {
    result += sample_variance_buf(complete, trait_ptr, n_sp, trait, false, min_species, val_buf);
  }
  return result;
}

template <int SimdTag>
static FB_ALWAYS_INLINE void spatial_beta_epm_richness_impl(
    const std::uint64_t* bits,
    std::size_t cell_begin,
    std::size_t cell_end,
    std::size_t species_words,
    int* richness) noexcept {
  for (std::size_t cell = cell_begin; cell < cell_end; ++cell) {
    const std::uint64_t* row = bits + cell * species_words;
    int value = 0;
    for (std::size_t word = 0; word < species_words; ++word) value += popcount64(row[word]);
    richness[cell] = value;
  }
}

FB_NOINLINE static void spatial_beta_epm_richness_scalar(
    const std::uint64_t* bits, std::size_t cell_begin, std::size_t cell_end,
    std::size_t species_words, int* richness) noexcept {
  spatial_beta_epm_richness_impl<0>(bits, cell_begin, cell_end, species_words, richness);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT static void spatial_beta_epm_richness_avx2(
    const std::uint64_t* bits, std::size_t cell_begin, std::size_t cell_end,
    std::size_t species_words, int* richness) noexcept {
  spatial_beta_epm_richness_impl<1>(bits, cell_begin, cell_end, species_words, richness);
}
#endif

template <int SimdTag>
static FB_ALWAYS_INLINE void spatial_beta_epm_range_impl(
    std::size_t cell_begin,
    std::size_t cell_end,
    const std::uint64_t* bits,
    std::size_t species_words,
    const int* richness,
    const int* valid_cells_vec,
    const int* cell_to_value,
    int nrow,
    int ncol,
    const int* row_offsets,
    const int* column_offsets,
    std::size_t n_offsets,
    bool has_tree,
    const std::uint64_t* branch_bits,
    std::size_t edge_words,
    const double* phylo_richness,
    const double* branch_length,
    double* tax_full,
    double* tax_turn,
    double* tax_nested,
    int* neighbours,
    int* windows,
    double* phy_full,
    double* phy_turn,
    double* phy_nested) {
  std::vector<int> sites;
  sites.reserve(n_offsets + 1U);
  std::vector<std::uint64_t> site_bits;
  std::vector<std::uint64_t> tax_union(species_words, 0ULL);
  std::vector<std::uint64_t> site_branch_bits;
  std::vector<double> site_branch_pd;
  std::vector<std::uint64_t> branch_union(has_tree ? edge_words : 0U, 0ULL);

  for (std::size_t cell = cell_begin; cell < cell_end; ++cell) {
    if (richness[cell] == 0) continue;
    int grid_cell = valid_cells_vec[cell] - 1;
    int grid_row = grid_cell / ncol;
    int grid_column = grid_cell - grid_row * ncol;

    sites.clear();
    sites.push_back(static_cast<int>(cell));
    for (std::size_t offset = 0; offset < n_offsets; ++offset) {
      int candidate_row = grid_row + row_offsets[offset];
      int candidate_column = grid_column + column_offsets[offset];
      if (candidate_row < 0 || candidate_row >= nrow ||
          candidate_column < 0 || candidate_column >= ncol) continue;
      std::size_t grid_index = static_cast<std::size_t>(candidate_row) *
        static_cast<std::size_t>(ncol) + static_cast<std::size_t>(candidate_column);
      int neighbour = cell_to_value[grid_index];
      if (neighbour < 0 || richness[static_cast<std::size_t>(neighbour)] == 0) continue;
      sites.push_back(neighbour);
    }
    const std::size_t n_sites = sites.size();
    neighbours[cell] = static_cast<int>(n_sites) - 1;
    windows[cell] = static_cast<int>(n_sites);
    if (n_sites < 2U) {
      tax_full[cell] = 0.0;
      tax_turn[cell] = 0.0;
      tax_nested[cell] = 0.0;
      if (has_tree) {
        phy_full[cell] = 0.0;
        phy_turn[cell] = 0.0;
        phy_nested[cell] = 0.0;
      }
      continue;
    }

    site_bits.resize(n_sites * species_words);
    std::memset(tax_union.data(), 0, species_words * sizeof(std::uint64_t));
    int total_richness = 0;
    for (std::size_t site = 0; site < n_sites; ++site) {
      const std::size_t s_idx = static_cast<std::size_t>(sites[site]);
      total_richness += richness[s_idx];
      const std::uint64_t* source = bits + s_idx * species_words;
      std::uint64_t* destination = site_bits.data() + site * species_words;
      for (std::size_t word = 0; word < species_words; ++word) {
        const std::uint64_t wv = source[word];
        destination[word] = wv;
        tax_union[word] |= wv;
      }
    }
    int union_richness = 0;
    for (std::size_t word = 0; word < species_words; ++word) union_richness += popcount64(tax_union[word]);
    double duplicate_count = static_cast<double>(total_richness - union_richness);
    double min_differences = 0.0;
    double max_differences = 0.0;
    for (std::size_t first = 0; first < n_sites; ++first) {
      const std::uint64_t* first_bits = site_bits.data() + first * species_words;
      const int r_first = richness[static_cast<std::size_t>(sites[first])];
      for (std::size_t second = first + 1U; second < n_sites; ++second) {
        const std::uint64_t* second_bits = site_bits.data() + second * species_words;
        int shared = 0;
        for (std::size_t word = 0; word < species_words; ++word) {
          shared += popcount64(first_bits[word] & second_bits[word]);
        }
        double difference_first = static_cast<double>(r_first - shared);
        double difference_second = static_cast<double>(richness[static_cast<std::size_t>(sites[second])] - shared);
        min_differences += std::min(difference_first, difference_second);
        max_differences += std::max(difference_first, difference_second);
      }
    }
    double denominator = 2.0 * duplicate_count + min_differences + max_differences;
    if (denominator > 0.0) {
      tax_full[cell] = (min_differences + max_differences) / denominator;
      double turnover_denominator = duplicate_count + min_differences;
      tax_turn[cell] = turnover_denominator > 0.0 ?
        min_differences / turnover_denominator : 0.0;
      tax_nested[cell] = tax_full[cell] - tax_turn[cell];
    } else {
      tax_full[cell] = 0.0;
      tax_turn[cell] = 0.0;
      tax_nested[cell] = 0.0;
    }

    if (has_tree) {
      site_branch_bits.resize(n_sites * edge_words);
      site_branch_pd.resize(n_sites);
      std::memset(branch_union.data(), 0, edge_words * sizeof(std::uint64_t));
      double total_pd = 0.0;
      for (std::size_t site = 0; site < n_sites; ++site) {
        const std::size_t s_idx = static_cast<std::size_t>(sites[site]);
        const std::uint64_t* source = branch_bits + s_idx * edge_words;
        std::uint64_t* destination = site_branch_bits.data() + site * edge_words;
        for (std::size_t word = 0; word < edge_words; ++word) {
          const std::uint64_t wv = source[word];
          destination[word] = wv;
          branch_union[word] |= wv;
        }
        site_branch_pd[site] = phylo_richness[s_idx];
        total_pd += site_branch_pd[site];
      }
      double union_pd = 0.0;
      for (std::size_t w = 0; w < edge_words; ++w) {
        std::uint64_t u = branch_union[w];
        const std::size_t base = w << 6U;
        while (u) {
          union_pd += branch_length[base + static_cast<std::size_t>(ctz64(u))];
          u &= (u - 1ULL);
        }
      }
      double duplicate_pd = total_pd - union_pd;
      double min_branch_differences = 0.0;
      double max_branch_differences = 0.0;
      for (std::size_t first = 0; first < n_sites; ++first) {
        const std::uint64_t* first_bits = site_branch_bits.data() + first * edge_words;
        const double pd_first = site_branch_pd[first];
        for (std::size_t second = first + 1U; second < n_sites; ++second) {
          const std::uint64_t* second_bits = site_branch_bits.data() + second * edge_words;
          double shared_pd = 0.0;
          for (std::size_t w = 0; w < edge_words; ++w) {
            std::uint64_t u = first_bits[w] & second_bits[w];
            const std::size_t base = w << 6U;
            while (u) {
              shared_pd += branch_length[base + static_cast<std::size_t>(ctz64(u))];
              u &= (u - 1ULL);
            }
          }
          double difference_first = pd_first - shared_pd;
          double difference_second = site_branch_pd[second] - shared_pd;
          min_branch_differences += std::min(difference_first, difference_second);
          max_branch_differences += std::max(difference_first, difference_second);
        }
      }
      double phylo_denominator = 2.0 * duplicate_pd +
        min_branch_differences + max_branch_differences;
      if (phylo_denominator > 0.0) {
        phy_full[cell] = (min_branch_differences + max_branch_differences) /
          phylo_denominator;
        double turnover_denominator = duplicate_pd + min_branch_differences;
        phy_turn[cell] = turnover_denominator > 0.0 ?
          min_branch_differences / turnover_denominator : 0.0;
        phy_nested[cell] = phy_full[cell] - phy_turn[cell];
      } else {
        phy_full[cell] = 0.0;
        phy_turn[cell] = 0.0;
        phy_nested[cell] = 0.0;
      }
    }
  }
}

FB_NOINLINE static void spatial_beta_epm_range_scalar(
    std::size_t cell_begin, std::size_t cell_end, const std::uint64_t* bits,
    std::size_t species_words, const int* richness, const int* valid_cells_vec,
    const int* cell_to_value, int nrow, int ncol, const int* row_offsets,
    const int* column_offsets, std::size_t n_offsets, bool has_tree,
    const std::uint64_t* branch_bits, std::size_t edge_words, const double* phylo_richness,
    const double* branch_length, double* tax_full, double* tax_turn, double* tax_nested,
    int* neighbours, int* windows, double* phy_full, double* phy_turn, double* phy_nested) {
  spatial_beta_epm_range_impl<0>(cell_begin, cell_end, bits, species_words, richness,
    valid_cells_vec, cell_to_value, nrow, ncol, row_offsets, column_offsets, n_offsets,
    has_tree, branch_bits, edge_words, phylo_richness, branch_length, tax_full, tax_turn,
    tax_nested, neighbours, windows, phy_full, phy_turn, phy_nested);
}

#if FB_HAS_X86_RUNTIME_SIMD
FB_TARGET_AVX2_POPCNT static void spatial_beta_epm_range_avx2(
    std::size_t cell_begin, std::size_t cell_end, const std::uint64_t* bits,
    std::size_t species_words, const int* richness, const int* valid_cells_vec,
    const int* cell_to_value, int nrow, int ncol, const int* row_offsets,
    const int* column_offsets, std::size_t n_offsets, bool has_tree,
    const std::uint64_t* branch_bits, std::size_t edge_words, const double* phylo_richness,
    const double* branch_length, double* tax_full, double* tax_turn, double* tax_nested,
    int* neighbours, int* windows, double* phy_full, double* phy_turn, double* phy_nested) {
  spatial_beta_epm_range_impl<1>(cell_begin, cell_end, bits, species_words, richness,
    valid_cells_vec, cell_to_value, nrow, ncol, row_offsets, column_offsets, n_offsets,
    has_tree, branch_bits, edge_words, phylo_richness, branch_length, tax_full, tax_turn,
    tax_nested, neighbours, windows, phy_full, phy_turn, phy_nested);
}
#endif

} // namespace fb_epm

// [[Rcpp::export(rng = false)]]
Rcpp::List evol_rates_epm_cpp(
    Rcpp::RawVector bits_raw,
    double n_cells_d,
    int n_sp,
    Rcpp::IntegerVector tip_to_sp0,
    Rcpp::IntegerVector parent0,
    Rcpp::IntegerVector child0,
    Rcpp::NumericVector edge_len,
    int n_tips,
    int n_nodes,
    Rcpp::NumericMatrix patristic,
    Rcpp::IntegerVector metric_codes,
    int summary_code,
    int min_species,
    int n_rand = 0,
    int seed = 1,
    int n_threads = 1) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 ||
      std::floor(n_cells_d) != n_cells_d) {
    Rcpp::stop("`n_cells` must be a non-negative integer.");
  }
  std::size_t n_cells = static_cast<std::size_t>(n_cells_d);
  fb_epm::validate_bit_buffer(bits_raw, n_cells, n_sp);
  if (tip_to_sp0.size() != n_tips) Rcpp::stop("`tip_to_sp0` length must equal `n_tips`.");
  if (patristic.nrow() != n_sp || patristic.ncol() != n_sp) {
    Rcpp::stop("`patristic` must be an n_species by n_species matrix.");
  }
  if (summary_code < 0 || summary_code > 3) Rcpp::stop("Invalid summary function code.");
  if (min_species < 1) Rcpp::stop("`min_species` must be at least one.");
  if (n_rand < 0) Rcpp::stop("`n_rand` must be non-negative.");
  for (R_xlen_t index = 0; index < metric_codes.size(); ++index) {
    if (metric_codes[index] < 0 || metric_codes[index] > 3) {
      Rcpp::stop("Invalid evolutionary-rate metric code.");
    }
  }

  std::vector<int> parent;
  std::vector<double> branch_length;
  fb_epm::validate_tree(parent0, child0, edge_len, n_tips, n_nodes,
                         parent, branch_length);

  std::vector<int> input_to_tip(static_cast<std::size_t>(n_sp), -1);
  for (int tip = 0; tip < n_tips; ++tip) {
    int species_index = tip_to_sp0[tip];
    if (species_index < -1 || species_index >= n_sp) {
      Rcpp::stop("`tip_to_sp0` contains an invalid species index.");
    }
    if (species_index >= 0) {
      if (input_to_tip[static_cast<std::size_t>(species_index)] >= 0) {
        Rcpp::stop("Multiple tree tips map to the same input species.");
      }
      input_to_tip[static_cast<std::size_t>(species_index)] = tip;
    }
  }
  for (int species_index = 0; species_index < n_sp; ++species_index) {
    if (input_to_tip[static_cast<std::size_t>(species_index)] < 0) {
      Rcpp::stop("Every input species must map to a tree tip.");
    }
  }
  const double* patristic_ptr = REAL(patristic);
  for (int row = 0; row < n_sp; ++row) {
    for (int column = 0; column < n_sp; ++column) {
      double value = patristic_ptr[static_cast<std::size_t>(column) *
                                   static_cast<std::size_t>(n_sp) +
                                   static_cast<std::size_t>(row)];
      if (!std::isfinite(value) || value < 0.0) {
        Rcpp::stop("`patristic` must contain finite non-negative distances.");
      }
    }
  }

  // Count out-degree (number of direct children) at each node for exact Equal-Splits
  // on both bifurcating and polytomous rooted trees (Redding & Mooers 2006 / Jetz et al. 2012).
  std::vector<int> child_count(static_cast<std::size_t>(n_nodes), 0);
  for (int node = 0; node < n_nodes; ++node) {
    const int p = parent[static_cast<std::size_t>(node)];
    if (p >= 0 && p < n_nodes) {
      ++child_count[static_cast<std::size_t>(p)];
    }
  }

  Rcpp::NumericMatrix tip_rates(n_tips, 3);
  double* tip_rate_ptr = REAL(tip_rates);
  for (int tip = 0; tip < n_tips; ++tip) {
    double equal_splits = 0.0;
    double weight = 1.0;
    int node = tip;
    int steps = 0;
    while (parent[static_cast<std::size_t>(node)] >= 0) {
      equal_splits += branch_length[static_cast<std::size_t>(node)] * weight;
      const int p = parent[static_cast<std::size_t>(node)];
      const int deg_p = child_count[static_cast<std::size_t>(p)];
      weight /= static_cast<double>(deg_p > 0 ? deg_p : 1);
      node = p;
      if (++steps > n_nodes) Rcpp::stop("Tree traversal exceeded n_nodes.");
    }
    tip_rate_ptr[static_cast<std::size_t>(tip)] =
      (equal_splits == 0.0) ? R_PosInf : 1.0 / equal_splits;
    tip_rate_ptr[static_cast<std::size_t>(tip) + static_cast<std::size_t>(n_tips)] = equal_splits;
    tip_rate_ptr[static_cast<std::size_t>(tip) + 2ULL * static_cast<std::size_t>(n_tips)] =
      branch_length[static_cast<std::size_t>(tip)];
  }

  if (metric_codes.size() > static_cast<R_xlen_t>(std::numeric_limits<int>::max())) {
    Rcpp::stop("Too many evolutionary-rate metric columns.");
  }
  const int n_metric_columns = static_cast<int>(metric_codes.size());
  Rcpp::NumericMatrix metrics(static_cast<R_xlen_t>(n_cells), n_metric_columns);
  std::fill(REAL(metrics), REAL(metrics) +
            static_cast<std::size_t>(n_cells) * static_cast<std::size_t>(n_metric_columns),
            NA_REAL);

  Rcpp::NumericMatrix ses;
  bool compute_ses = n_rand > 0;
  if (compute_ses) {
    ses = Rcpp::NumericMatrix(static_cast<R_xlen_t>(n_cells), 6);
    std::fill(REAL(ses), REAL(ses) + static_cast<std::size_t>(n_cells) * 6ULL, NA_REAL);
  }

  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const std::uint64_t* bits = bits_words.data();
  const std::size_t words = static_cast<std::size_t>((n_sp + 63) / 64);
  const double* rates = REAL(tip_rates);
  double* metric_ptr = REAL(metrics);
  double* ses_ptr = compute_ses ? REAL(ses) : nullptr;
  int threads = fb_epm::effective_threads(n_threads);
  std::vector<std::vector<int>> permutations;
  if (compute_ses) {
    // One deterministic tip permutation is shared by every cell for each
    // repetition, so duplicate communities have identical null summaries.
    permutations.resize(static_cast<std::size_t>(n_rand));
    for (int repetition = 0; repetition < n_rand; ++repetition) {
      std::vector<int>& permutation = permutations[static_cast<std::size_t>(repetition)];
      permutation.resize(static_cast<std::size_t>(n_tips));
      std::iota(permutation.begin(), permutation.end(), 0);
      fb_epm::Xoshiro256ss generator(fb_epm::null_seed(seed, repetition));
      fb_epm::shuffle_indices(permutation, generator);
    }
  }

  const std::vector<int> mcodes(metric_codes.begin(), metric_codes.end());

  const int eff_threads = (threads > 1 && n_cells > 1U)
    ? static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(threads), n_cells))
    : 1;
  struct EvolScratch {
    std::vector<int> members;
    std::vector<double> values;
    std::vector<double> randomized;
    std::vector<double> null_values[2];
    std::vector<double> finite_values;
    std::uint64_t pad[8];
  };
  std::vector<EvolScratch> scratch_pool(static_cast<std::size_t>(eff_threads));
  for (int t = 0; t < eff_threads; ++t) {
    EvolScratch& sc = scratch_pool[static_cast<std::size_t>(t)];
    sc.members.reserve(static_cast<std::size_t>(n_sp));
    sc.values.reserve(static_cast<std::size_t>(n_sp));
    sc.randomized.reserve(static_cast<std::size_t>(n_sp));
    if (compute_ses) {
      sc.null_values[0].reserve(static_cast<std::size_t>(n_rand));
      sc.null_values[1].reserve(static_cast<std::size_t>(n_rand));
      sc.finite_values.reserve(static_cast<std::size_t>(n_rand));
    }
  }

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(eff_threads) if(eff_threads > 1)
#endif
  {
#ifdef _OPENMP
    const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
    const std::size_t tid = 0U;
#endif
    EvolScratch& sc = scratch_pool[tid];
    std::vector<int>& members = sc.members;
    std::vector<double>& values = sc.values;
    std::vector<double>& randomized = sc.randomized;
    std::vector<double>* null_values = sc.null_values;
    std::vector<double>& finite_values = sc.finite_values;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (std::int64_t cell_index = 0;
         cell_index < static_cast<std::int64_t>(n_cells);
         ++cell_index) {
      if (omp_err.has_error()) continue;
      try {
      std::size_t cell = static_cast<std::size_t>(cell_index);
      const std::uint64_t* row = bits + cell * words;
      members.clear();
      for (std::size_t w = 0; w < words; ++w) {
        std::uint64_t u = row[w];
        const int base = static_cast<int>(w << 6U);
        while (u) {
          members.push_back(base + fb_epm::ctz64(u));
          u &= (u - 1ULL);
        }
      }

      for (std::size_t metric_index = 0; metric_index < mcodes.size(); ++metric_index) {
        int code = mcodes[metric_index];
        double result = NA_REAL;
        if (code == 0 || code == 1) {
          values.clear();
          const int rate_column = (code == 0) ? 0 : 2;
          const std::size_t col_off = static_cast<std::size_t>(rate_column) * static_cast<std::size_t>(n_tips);
          for (int species : members) {
            int tip = input_to_tip[static_cast<std::size_t>(species)];
            values.push_back(rates[static_cast<std::size_t>(tip) + col_off]);
          }
          result = fb_epm::summarize_values(values, summary_code, min_species);
        } else {
          if (static_cast<int>(members.size()) >= min_species && members.size() >= 2U) {
            double sum = 0.0;
            double minimum = R_PosInf;
            std::size_t pair_count = 0U;
            for (std::size_t first = 0; first < members.size(); ++first) {
              const int first_species = members[first];
              for (std::size_t second = first + 1U; second < members.size(); ++second) {
                const int second_species = members[second];
                double distance = patristic_ptr[
                  static_cast<std::size_t>(second_species) * static_cast<std::size_t>(n_sp) +
                  static_cast<std::size_t>(first_species)];
                sum += distance;
                minimum = std::min(minimum, distance);
                ++pair_count;
              }
            }
            result = (code == 2) ? sum / static_cast<double>(pair_count) : minimum;
          }
        }
        metric_ptr[cell + static_cast<std::size_t>(n_cells) * static_cast<std::size_t>(metric_index)] = result;
      }

      if (compute_ses && members.size() >= static_cast<std::size_t>(min_species)) {
        double observed[2] = {NA_REAL, NA_REAL};
        for (int rate_code = 0; rate_code < 2; ++rate_code) {
          values.clear();
          const int rate_column = (rate_code == 0) ? 0 : 2;
          const std::size_t col_off = static_cast<std::size_t>(rate_column) * static_cast<std::size_t>(n_tips);
          for (int species : members) {
            int tip = input_to_tip[static_cast<std::size_t>(species)];
            values.push_back(rates[static_cast<std::size_t>(tip) + col_off]);
          }
          observed[rate_code] = fb_epm::summarize_values(values, summary_code, min_species);
        }

        double null_mean[2] = {NA_REAL, NA_REAL};
        double null_sd[2] = {NA_REAL, NA_REAL};
        null_values[0].clear();
        null_values[1].clear();
        for (int repetition = 0; repetition < n_rand; ++repetition) {
          const std::vector<int>& permutation =
            permutations[static_cast<std::size_t>(repetition)];
          for (int rate_code = 0; rate_code < 2; ++rate_code) {
            randomized.clear();
            const int rate_column = (rate_code == 0) ? 0 : 2;
            const std::size_t col_off = static_cast<std::size_t>(rate_column) * static_cast<std::size_t>(n_tips);
            for (int species : members) {
              int tip = input_to_tip[static_cast<std::size_t>(species)];
              int shuffled_tip = permutation[static_cast<std::size_t>(tip)];
              randomized.push_back(rates[static_cast<std::size_t>(shuffled_tip) + col_off]);
            }
            null_values[rate_code].push_back(
              fb_epm::summarize_values(randomized, summary_code, min_species));
          }
        }

        for (int rate_code = 0; rate_code < 2; ++rate_code) {
          finite_values.clear();
          for (double value : null_values[rate_code]) {
            if (std::isfinite(value)) finite_values.push_back(value);
          }
          if (finite_values.size() >= 1U) {
            null_mean[rate_code] = std::accumulate(finite_values.begin(), finite_values.end(), 0.0) /
              static_cast<double>(finite_values.size());
          }
          if (finite_values.size() >= 2U) {
            double mean = null_mean[rate_code];
            double sum_squared = 0.0;
            for (double value : finite_values) {
              double difference = value - mean;
              sum_squared += difference * difference;
            }
            null_sd[rate_code] = std::sqrt(sum_squared /
                                           static_cast<double>(finite_values.size() - 1U));
          }
          std::size_t offset = static_cast<std::size_t>(rate_code) * 3ULL;
          ses_ptr[cell + static_cast<std::size_t>(n_cells) * offset] = null_mean[rate_code];
          ses_ptr[cell + static_cast<std::size_t>(n_cells) * (offset + 1ULL)] = null_sd[rate_code];
          const double ref_sc = std::max(std::abs(observed[rate_code]), std::abs(null_mean[rate_code]));
          const double sd_thr = (ref_sc > 0.0) ? (1e-12 * ref_sc) : 0.0;
          if (std::isfinite(observed[rate_code]) && std::isfinite(null_mean[rate_code]) &&
              std::isfinite(null_sd[rate_code]) && null_sd[rate_code] > sd_thr) {
            ses_ptr[cell + static_cast<std::size_t>(n_cells) * (offset + 2ULL)] =
              (observed[rate_code] - null_mean[rate_code]) / null_sd[rate_code];
          }
        }
      }
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  return Rcpp::List::create(
    Rcpp::_["metrics"] = metrics,
    Rcpp::_["tip_rates"] = tip_rates,
    Rcpp::_["ses"] = compute_ses ? static_cast<SEXP>(ses) : R_NilValue);
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix disparity_epm_cpp(
    Rcpp::RawVector bits_raw,
    double n_cells_d,
    int n_sp,
    Rcpp::NumericMatrix traits,
    Rcpp::IntegerVector metric_codes,
    int min_species,
    bool na_rm,
    int n_threads = 1) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 ||
      std::floor(n_cells_d) != n_cells_d) {
    Rcpp::stop("`n_cells` must be a non-negative integer.");
  }
  std::size_t n_cells = static_cast<std::size_t>(n_cells_d);
  fb_epm::validate_bit_buffer(bits_raw, n_cells, n_sp);
  if (traits.nrow() != n_sp || traits.ncol() < 1) {
    Rcpp::stop("`traits` must have one row for every input species and at least one column.");
  }
  if (min_species < 1) Rcpp::stop("`min_species` must be at least one.");
  std::size_t output_columns = 0U;
  for (R_xlen_t index = 0; index < metric_codes.size(); ++index) {
    int code = metric_codes[index];
    if (code < 0 || code > 8) Rcpp::stop("Invalid disparity metric code.");
    output_columns += (code < 6) ? static_cast<std::size_t>(traits.ncol()) : 1U;
  }
  if (output_columns > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    Rcpp::stop("Too many disparity output columns.");
  }

  const std::size_t n_traits = static_cast<std::size_t>(traits.ncol());
  Rcpp::NumericMatrix output(static_cast<R_xlen_t>(n_cells),
                             static_cast<int>(output_columns));
  std::fill(REAL(output), REAL(output) + n_cells * output_columns, NA_REAL);
  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const std::uint64_t* bits = bits_words.data();
  const std::size_t words = static_cast<std::size_t>((n_sp + 63) / 64);
  const double* trait_ptr = REAL(traits);
  double* output_ptr = REAL(output);
  int threads = fb_epm::effective_threads(n_threads);

  const std::vector<int> mcodes(metric_codes.begin(), metric_codes.end());

  // Precompute species row completeness once outside cell loop
  std::vector<std::uint8_t> sp_complete(static_cast<std::size_t>(n_sp), 1U);
  for (int s = 0; s < n_sp; ++s) {
    for (std::size_t trait = 0; trait < n_traits; ++trait) {
      if (fb_epm::is_missing(trait_ptr[trait * static_cast<std::size_t>(n_sp) +
                                       static_cast<std::size_t>(s)])) {
        sp_complete[static_cast<std::size_t>(s)] = 0U;
        break;
      }
    }
  }

  // Precompute packed upper-triangular S x S Euclidean trait distances once for code == 6 (0.0 ULP exact)
  bool has_code6 = false;
  for (int code : mcodes) {
    if (code == 6) { has_code6 = true; break; }
  }
  std::vector<double> dist_ut;
  std::vector<std::size_t> dist_row_off;
  bool use_pre_dist = false;
  if (has_code6 && n_sp >= 2) {
    const std::uint64_t n_pairs_all =
      static_cast<std::uint64_t>(n_sp) * static_cast<std::uint64_t>(n_sp - 1) / 2ULL;
    if (n_pairs_all <= (256ULL * 1024ULL * 1024ULL) / sizeof(double)) {
      use_pre_dist = true;
      dist_ut.assign(static_cast<std::size_t>(n_pairs_all), 0.0);
      dist_row_off.resize(static_cast<std::size_t>(n_sp), 0U);
      std::size_t acc = 0U;
      for (int a = 0; a < n_sp; ++a) {
        dist_row_off[static_cast<std::size_t>(a)] = acc;
        acc += static_cast<std::size_t>(n_sp - 1 - a);
      }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) num_threads(threads) if(threads > 1 && n_sp >= 64)
#endif
      for (int a = 0; a < n_sp - 1; ++a) {
        if (sp_complete[static_cast<std::size_t>(a)] == 0U) continue;
        double* dst_row = dist_ut.data() + dist_row_off[static_cast<std::size_t>(a)];
        for (int b = a + 1; b < n_sp; ++b) {
          if (sp_complete[static_cast<std::size_t>(b)] == 0U) continue;
          double squared = 0.0;
          for (std::size_t trait = 0; trait < n_traits; ++trait) {
            const std::size_t col_off = trait * static_cast<std::size_t>(n_sp);
            const double diff = trait_ptr[col_off + static_cast<std::size_t>(a)] -
                                trait_ptr[col_off + static_cast<std::size_t>(b)];
            squared += fb_epm::pairwise_square(diff);
          }
          dst_row[static_cast<std::size_t>(b - a - 1)] = std::sqrt(squared);
        }
      }
    }
  }

  const int eff_threads = (threads > 1 && n_cells > 1U)
    ? static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(threads), n_cells))
    : 1;
  struct DispScratch {
    std::vector<int> members;
    std::vector<double> values;
    std::vector<int> complete;
    std::vector<double> centroid;
    std::uint64_t pad[8];
  };
  std::vector<DispScratch> scratch_pool(static_cast<std::size_t>(eff_threads));
  for (int t = 0; t < eff_threads; ++t) {
    DispScratch& sc = scratch_pool[static_cast<std::size_t>(t)];
    sc.members.reserve(static_cast<std::size_t>(n_sp));
    sc.values.reserve(static_cast<std::size_t>(n_sp));
    sc.complete.reserve(static_cast<std::size_t>(n_sp));
    sc.centroid.assign(n_traits, 0.0);
  }

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(eff_threads) if(eff_threads > 1)
#endif
  {
#ifdef _OPENMP
    const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
    const std::size_t tid = 0U;
#endif
    DispScratch& sc = scratch_pool[tid];
    std::vector<int>& members = sc.members;
    std::vector<double>& values = sc.values;
    std::vector<int>& complete = sc.complete;
    std::vector<double>& centroid = sc.centroid;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (std::int64_t cell_index = 0;
         cell_index < static_cast<std::int64_t>(n_cells);
         ++cell_index) {
      if (omp_err.has_error()) continue;
      try {
      std::size_t cell = static_cast<std::size_t>(cell_index);
      const std::uint64_t* row = bits + cell * words;
      members.clear();
      for (std::size_t w = 0; w < words; ++w) {
        std::uint64_t u = row[w];
        const int base = static_cast<int>(w << 6U);
        while (u) {
          members.push_back(base + fb_epm::ctz64(u));
          u &= (u - 1ULL);
        }
      }

      bool complete_ready = false;
      bool complete_invalid = false;
      auto ensure_complete = [&]() {
        if (complete_ready) return;
        complete_ready = true;
        complete_invalid = false;
        complete.clear();
        for (int species : members) {
          if (sp_complete[static_cast<std::size_t>(species)] == 0U) {
            if (!na_rm) complete_invalid = true;
          } else {
            complete.push_back(species);
          }
        }
      };

      std::size_t output_column = 0U;
      for (std::size_t metric_index = 0; metric_index < mcodes.size(); ++metric_index) {
        int code = mcodes[metric_index];
        if (code < 6) {
          for (std::size_t trait = 0; trait < n_traits; ++trait) {
            values.clear();
            bool invalid = false;
            const std::size_t col_off = trait * static_cast<std::size_t>(n_sp);
            for (int species : members) {
              double value = trait_ptr[col_off + static_cast<std::size_t>(species)];
              if (fb_epm::is_missing(value)) {
                if (!na_rm) invalid = true;
                continue;
              }
              values.push_back(value);
            }
            double result = NA_REAL;
            if (!invalid && !values.empty()) {
              if (code == 0) {
                result = std::accumulate(values.begin(), values.end(), 0.0) /
                  static_cast<double>(values.size());
              } else if (code == 1) {
                std::sort(values.begin(), values.end());
                std::size_t middle = values.size() / 2U;
                result = (values.size() % 2U == 0U) ?
                  0.5 * (values[middle - 1U] + values[middle]) : values[middle];
              } else if (static_cast<int>(values.size()) >= min_species) {
                if ((code == 2 || code == 3) && values.size() < 2U) {
                  output_ptr[cell + n_cells * output_column] = NA_REAL;
                  ++output_column;
                  continue;
                }
                double mean = std::accumulate(values.begin(), values.end(), 0.0) /
                  static_cast<double>(values.size());
                double sum_squared = 0.0;
                for (double value : values) {
                  double difference = value - mean;
                  sum_squared += difference * difference;
                }
                if (code == 2) {
                  result = sum_squared / static_cast<double>(values.size() - 1U);
                } else if (code == 3) {
                  result = std::sqrt(sum_squared / static_cast<double>(values.size() - 1U));
                } else if (code == 4) {
                  auto limits = std::minmax_element(values.begin(), values.end());
                  result = *limits.second - *limits.first;
                } else {
                  double first_quartile = fb_epm::quantile_type7(values, 0.25);
                  double third_quartile = fb_epm::quantile_type7(values, 0.75);
                  result = third_quartile - first_quartile;
                }
              }
            }
            output_ptr[cell + n_cells * output_column] = result;
            ++output_column;
          }
          continue;
        }

        ensure_complete();
        double result = NA_REAL;
        if (!complete_invalid && static_cast<int>(complete.size()) >= min_species) {
          if (code == 6 || code == 7) {
            if (complete.size() < 2U) {
              output_ptr[cell + n_cells * output_column] = NA_REAL;
              ++output_column;
              continue;
            }
          }
          if (code == 7) {
            result = 0.0;
            for (std::size_t trait = 0; trait < n_traits; ++trait) {
              const std::size_t col_off = trait * static_cast<std::size_t>(n_sp);
              double mean = 0.0;
              for (int species : complete) {
                mean += trait_ptr[col_off + static_cast<std::size_t>(species)];
              }
              mean /= static_cast<double>(complete.size());
              double sum_squared = 0.0;
              for (int species : complete) {
                double value = trait_ptr[col_off + static_cast<std::size_t>(species)];
                double difference = value - mean;
                sum_squared += difference * difference;
              }
              result += sum_squared / static_cast<double>(complete.size() - 1U);
            }
          } else if (code == 6) {
            double distance_sum = 0.0;
            std::size_t pair_count = 0U;
            if (use_pre_dist) {
              for (std::size_t first = 0; first < complete.size(); ++first) {
                const int a = complete[first];
                const double* drow = dist_ut.data() + dist_row_off[static_cast<std::size_t>(a)];
                for (std::size_t second = first + 1U; second < complete.size(); ++second) {
                  distance_sum += drow[static_cast<std::size_t>(complete[second] - a - 1)];
                  ++pair_count;
                }
              }
            } else {
              for (std::size_t first = 0; first < complete.size(); ++first) {
                const int a = complete[first];
                for (std::size_t second = first + 1U; second < complete.size(); ++second) {
                  const int b = complete[second];
                  double squared = 0.0;
                  for (std::size_t trait = 0; trait < n_traits; ++trait) {
                    const std::size_t col_off = trait * static_cast<std::size_t>(n_sp);
                    double difference = trait_ptr[col_off + static_cast<std::size_t>(a)] -
                                        trait_ptr[col_off + static_cast<std::size_t>(b)];
                    squared += fb_epm::pairwise_square(difference);
                  }
                  distance_sum += std::sqrt(squared);
                  ++pair_count;
                }
              }
            }
            result = distance_sum / static_cast<double>(pair_count);
          } else {
            std::fill(centroid.begin(), centroid.end(), 0.0);
            for (int species : complete) {
              for (std::size_t trait = 0; trait < n_traits; ++trait) {
                centroid[trait] += trait_ptr[trait * static_cast<std::size_t>(n_sp) +
                                             static_cast<std::size_t>(species)];
              }
            }
            for (double& value : centroid) value /= static_cast<double>(complete.size());
            double distance_sum = 0.0;
            for (int species : complete) {
              double squared = 0.0;
              for (std::size_t trait = 0; trait < n_traits; ++trait) {
                double value = trait_ptr[trait * static_cast<std::size_t>(n_sp) +
                                         static_cast<std::size_t>(species)];
                double difference = value - centroid[trait];
                squared += difference * difference;
              }
              distance_sum += std::sqrt(squared);
            }
            result = distance_sum / static_cast<double>(complete.size());
          }
        }
        output_ptr[cell + n_cells * output_column] = result;
        ++output_column;
      }
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  return output;
}

// [[Rcpp::export(rng = false)]]
Rcpp::List beta_disparity_epm_cpp(
    Rcpp::RawVector bits_raw,
    double n_cells_d,
    int n_sp,
    Rcpp::NumericMatrix traits,
    Rcpp::NumericVector partial,
    double total_partial,
    Rcpp::List neighbourhoods,
    int min_species,
    bool na_rm,
    int n_threads = 1) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 ||
      std::floor(n_cells_d) != n_cells_d) {
    Rcpp::stop("`n_cells` must be a non-negative integer.");
  }
  std::size_t n_cells = static_cast<std::size_t>(n_cells_d);
  fb_epm::validate_bit_buffer(bits_raw, n_cells, n_sp);
  if (traits.nrow() != n_sp || traits.ncol() < 1) {
    Rcpp::stop("`traits` dimensions do not match the occupancy matrix.");
  }
  if (partial.size() != n_sp) Rcpp::stop("`partial` must have one value per input species.");
  if (neighbourhoods.size() != static_cast<R_xlen_t>(n_cells)) {
    Rcpp::stop("`neighbourhoods` must have one entry per valid cell.");
  }
  if (min_species < 1) Rcpp::stop("`min_species` must be at least one.");
  if (!std::isfinite(total_partial) || total_partial <= 0.0) {
    Rcpp::stop("`total_partial` must be finite and positive.");
  }

  std::vector<std::vector<int>> windows(n_cells);
  for (std::size_t cell = 0; cell < n_cells; ++cell) {
    Rcpp::IntegerVector supplied = neighbourhoods[static_cast<R_xlen_t>(cell)];
    windows[cell].reserve(static_cast<std::size_t>(supplied.size()));
    for (R_xlen_t index = 0; index < supplied.size(); ++index) {
      int value = supplied[index];
      if (value == NA_INTEGER || value < 1 || static_cast<std::size_t>(value) > n_cells) {
        Rcpp::stop("`neighbourhoods` contains an out-of-range cell index.");
      }
      windows[cell].push_back(value - 1);
    }
  }

  Rcpp::NumericMatrix output(static_cast<R_xlen_t>(n_cells), 5);
  std::fill(REAL(output), REAL(output) + n_cells * 5ULL, NA_REAL);
  Rcpp::IntegerVector window_counts(static_cast<R_xlen_t>(n_cells), 0);
  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const std::uint64_t* bits = bits_words.data();
  const std::size_t words = static_cast<std::size_t>((n_sp + 63) / 64);
  const double* partial_ptr = REAL(partial);
  std::vector<double> partial_values(partial_ptr, partial_ptr + n_sp);
  const int n_traits = traits.ncol();
  const double* trait_raw = REAL(traits);
  std::vector<double> trait_buf(trait_raw, trait_raw + static_cast<std::size_t>(n_sp) * static_cast<std::size_t>(n_traits));
  const double* trait_ptr = trait_buf.data();
  double* output_ptr = REAL(output);
  int* window_count_ptr = INTEGER(window_counts);
  int threads = fb_epm::effective_threads(n_threads);

  // Precompute species completeness & per-cell partial disparity sums ONCE (0.0 ULP exact)
  std::vector<std::uint8_t> sp_complete(static_cast<std::size_t>(n_sp), 1U);
  for (int s = 0; s < n_sp; ++s) {
    for (int trait = 0; trait < n_traits; ++trait) {
      if (fb_epm::is_missing(trait_ptr[static_cast<std::size_t>(trait) * static_cast<std::size_t>(n_sp) +
                                       static_cast<std::size_t>(s)])) {
        sp_complete[static_cast<std::size_t>(s)] = 0U;
        break;
      }
    }
  }
  std::vector<std::uint8_t> cell_has_sp(n_cells, 0U);
  std::vector<double> cell_partial_sum(n_cells, NA_REAL);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if(threads > 1)
#endif
  for (std::int64_t cell_index = 0;
       cell_index < static_cast<std::int64_t>(n_cells);
       ++cell_index) {
    const std::size_t cell = static_cast<std::size_t>(cell_index);
    const std::uint64_t* row = bits + cell * words;
    double total = 0.0;
    int complete_count = 0;
    bool has_any = false;
    bool invalid_cell = false;
    for (std::size_t w = 0; w < words; ++w) {
      std::uint64_t u = row[w];
      if (!u) continue;
      has_any = true;
      const int base = static_cast<int>(w << 6U);
      while (u) {
        const int s = base + fb_epm::ctz64(u);
        u &= (u - 1ULL);
        if (sp_complete[static_cast<std::size_t>(s)] == 0U) {
          if (!na_rm) { invalid_cell = true; break; }
          continue;
        }
        ++complete_count;
        const double val = partial_values[static_cast<std::size_t>(s)];
        if (std::isfinite(val)) total += val;
      }
      if (invalid_cell) break;
    }
    cell_has_sp[cell] = has_any ? 1U : 0U;
    cell_partial_sum[cell] = (!invalid_cell && complete_count > 0) ? total : NA_REAL;
  }

  std::size_t max_window_size = 0U;
  for (std::size_t cell = 0; cell < n_cells; ++cell) {
    if (windows[cell].size() > max_window_size) max_window_size = windows[cell].size();
  }
  const int eff_threads = (threads > 1 && n_cells > 1U)
    ? static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(threads), n_cells))
    : 1;
  struct BetaDispScratch {
    std::vector<int> focal_species;
    std::vector<int> pooled_species;
    std::vector<std::uint32_t> seen_stamp;
    std::vector<double> proportions;
    std::vector<int> complete_buf;
    std::vector<double> val_buf;
    std::uint64_t pad[8];
  };
  std::vector<BetaDispScratch> scratch_pool(static_cast<std::size_t>(eff_threads));
  for (int t = 0; t < eff_threads; ++t) {
    BetaDispScratch& sc = scratch_pool[static_cast<std::size_t>(t)];
    sc.focal_species.reserve(static_cast<std::size_t>(n_sp));
    sc.pooled_species.reserve(static_cast<std::size_t>(n_sp));
    sc.seen_stamp.assign(static_cast<std::size_t>(n_sp), 0U);
    sc.proportions.reserve(max_window_size);
    sc.complete_buf.reserve(static_cast<std::size_t>(n_sp));
    sc.val_buf.reserve(static_cast<std::size_t>(n_sp));
  }

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(eff_threads) if(eff_threads > 1)
#endif
  {
#ifdef _OPENMP
    const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
    const std::size_t tid = 0U;
#endif
    BetaDispScratch& sc = scratch_pool[tid];
    std::vector<int>& focal_species = sc.focal_species;
    std::vector<int>& pooled_species = sc.pooled_species;
    std::vector<std::uint32_t>& seen_stamp = sc.seen_stamp;
    std::uint32_t cur_stamp = 0U;
    std::vector<double>& proportions = sc.proportions;
    std::vector<int>& complete_buf = sc.complete_buf;
    std::vector<double>& val_buf = sc.val_buf;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (std::int64_t cell_index = 0;
         cell_index < static_cast<std::int64_t>(n_cells);
         ++cell_index) {
      if (omp_err.has_error()) continue;
      try {
      std::size_t cell = static_cast<std::size_t>(cell_index);
      const std::uint64_t* row = bits + cell * words;
      focal_species.clear();
      int focal_complete_count = 0;
      for (std::size_t w = 0; w < words; ++w) {
        std::uint64_t u = row[w];
        const int base = static_cast<int>(w << 6U);
        while (u) {
          const int species = base + fb_epm::ctz64(u);
          u &= (u - 1ULL);
          focal_species.push_back(species);
          if (sp_complete[static_cast<std::size_t>(species)] != 0U) ++focal_complete_count;
        }
      }

      if (++cur_stamp == 0U) {
        std::fill(seen_stamp.begin(), seen_stamp.end(), 0U);
        cur_stamp = 1U;
      }
      pooled_species.clear();
      int window_count = 0;
      proportions.clear();
      proportions.reserve(windows[cell].size());
      bool invalid_window = false;
      for (int neighbour : windows[cell]) {
        const std::size_t nb = static_cast<std::size_t>(neighbour);
        if (cell_has_sp[nb] == 0U) continue;
        const std::uint64_t* neighbour_row = bits + nb * words;
        for (std::size_t w = 0; w < words; ++w) {
          std::uint64_t u = neighbour_row[w];
          const int base = static_cast<int>(w << 6U);
          while (u) {
            const int species = base + fb_epm::ctz64(u);
            u &= (u - 1ULL);
            if (seen_stamp[static_cast<std::size_t>(species)] != cur_stamp) {
              seen_stamp[static_cast<std::size_t>(species)] = cur_stamp;
              pooled_species.push_back(species);
            }
          }
        }
        const double partial_sum = cell_partial_sum[nb];
        if (std::isfinite(partial_sum)) {
          proportions.push_back(partial_sum / total_partial);
          ++window_count;
        } else if (!na_rm) {
          invalid_window = true;
        }
      }

      window_count_ptr[cell] = window_count;
      if (focal_complete_count < min_species || invalid_window) continue;

      double focal_disparity = fb_epm::disparity_for_species_fast(
        focal_species, sp_complete.data(), trait_ptr, n_sp, n_traits, na_rm, min_species,
        complete_buf, val_buf);
      double pooled_disparity = fb_epm::disparity_for_species_fast(
        pooled_species, sp_complete.data(), trait_ptr, n_sp, n_traits, na_rm, min_species,
        complete_buf, val_buf);
      double focal_partial = cell_partial_sum[cell];
      if (std::isfinite(focal_partial)) focal_partial /= total_partial;

      double window_sd = NA_REAL;
      if (proportions.size() >= 2U) {
        double mean = std::accumulate(proportions.begin(), proportions.end(), 0.0) /
          static_cast<double>(proportions.size());
        double sum_squared = 0.0;
        for (double value : proportions) {
          double difference = value - mean;
          sum_squared += difference * difference;
        }
        window_sd = std::sqrt(sum_squared /
                              static_cast<double>(proportions.size() - 1U));
      }

      output_ptr[cell] = focal_disparity;
      output_ptr[cell + n_cells] = pooled_disparity;
      output_ptr[cell + 2ULL * n_cells] = focal_partial;
      output_ptr[cell + 3ULL * n_cells] = window_sd;
      output_ptr[cell + 4ULL * n_cells] = window_sd;
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  return Rcpp::List::create(Rcpp::_["metrics"] = output,
                            Rcpp::_["n_window_cells"] = window_counts);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List spatial_beta_epm_multisite_cpp(
    Rcpp::RawVector bits_raw,
    double n_cells_d,
    int n_sp,
    Rcpp::IntegerVector valid_cells_1based,
    int nrow,
    int ncol,
    int radius_cells,
    bool has_tree,
    Rcpp::RawVector edge_bits_raw,
    Rcpp::NumericVector edge_len,
    int n_threads = 1) {
  if (!std::isfinite(n_cells_d) || n_cells_d < 0.0 ||
      std::floor(n_cells_d) != n_cells_d) {
    Rcpp::stop("`n_cells` must be a non-negative integer.");
  }
  std::size_t n_cells = static_cast<std::size_t>(n_cells_d);
  fb_epm::validate_bit_buffer(bits_raw, n_cells, n_sp);
  if (nrow <= 0 || ncol <= 0 || radius_cells < 1) {
    Rcpp::stop("Grid dimensions and `radius_cells` must be positive.");
  }
  if (valid_cells_1based.size() != static_cast<R_xlen_t>(n_cells)) {
    Rcpp::stop("`valid_cells_1based` length mismatch.");
  }
  std::size_t n_grid = static_cast<std::size_t>(nrow) * static_cast<std::size_t>(ncol);
  std::vector<int> cell_to_value(n_grid, -1);
  for (std::size_t cell = 0; cell < n_cells; ++cell) {
    int value = valid_cells_1based[static_cast<R_xlen_t>(cell)];
    if (value == NA_INTEGER || value < 1 || static_cast<std::size_t>(value) > n_grid) {
      Rcpp::stop("`valid_cells_1based` contains an out-of-range index.");
    }
    std::size_t grid_index = static_cast<std::size_t>(value - 1);
    if (cell_to_value[grid_index] >= 0) Rcpp::stop("Duplicate valid grid cells.");
    cell_to_value[grid_index] = static_cast<int>(cell);
  }

  const int row_rad = std::min(radius_cells, nrow - 1);
  const int col_rad = std::min(radius_cells, ncol - 1);
  const std::int64_t rad2 = static_cast<std::int64_t>(radius_cells) * static_cast<std::int64_t>(radius_cells);
  std::vector<int> row_offsets;
  std::vector<int> column_offsets;
  for (int row_offset = -row_rad; row_offset <= row_rad; ++row_offset) {
    for (int column_offset = -col_rad; column_offset <= col_rad; ++column_offset) {
      if (row_offset == 0 && column_offset == 0) continue;
      if (radius_cells == 1 ||
          static_cast<std::int64_t>(row_offset) * row_offset +
          static_cast<std::int64_t>(column_offset) * column_offset <= rad2) {
        row_offsets.push_back(row_offset);
        column_offsets.push_back(column_offset);
      }
    }
  }

  const auto bits_words = fb_bits::decode_words(RAW_RO(bits_raw), bits_raw.size());
  const std::uint64_t* bits = bits_words.data();
  const std::size_t species_words = static_cast<std::size_t>((n_sp + 63) / 64);
  std::vector<int> richness(n_cells, 0);
  int threads = fb_epm::effective_threads(n_threads);
  const bool use_avx2 = fb_simd::use_avx2_popcnt();
  (void)use_avx2;
  {
    const int n_chunks = std::max(1, std::min<int>(threads, static_cast<int>(std::min<std::size_t>(n_cells, 1024U))));
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(threads) if(threads > 1 && n_chunks > 1)
#endif
    for (int ch = 0; ch < n_chunks; ++ch) {
      const std::size_t c0 = (n_cells * static_cast<std::size_t>(ch)) / static_cast<std::size_t>(n_chunks);
      const std::size_t c1 = (n_cells * static_cast<std::size_t>(ch + 1)) / static_cast<std::size_t>(n_chunks);
#if FB_HAS_X86_RUNTIME_SIMD
      if (use_avx2) {
        fb_epm::spatial_beta_epm_richness_avx2(bits, c0, c1, species_words, richness.data());
      } else
#endif
      {
        fb_epm::spatial_beta_epm_richness_scalar(bits, c0, c1, species_words, richness.data());
      }
    }
  }

  std::size_t n_edges = static_cast<std::size_t>(edge_len.size());
  std::size_t edge_words = (n_edges + 63ULL) / 64ULL;
  std::vector<std::uint64_t> branch_bits;
  std::vector<double> phylo_richness;
  const double* branch_length = nullptr;
  if (has_tree) {
    if (n_edges == 0U || static_cast<std::size_t>(edge_bits_raw.size()) !=
        n_edges * species_words * 8ULL) {
      Rcpp::stop("Phylogenetic edge bitsets have inconsistent dimensions.");
    }
    for (R_xlen_t edge = 0; edge < edge_len.size(); ++edge) {
      if (!std::isfinite(edge_len[edge]) || edge_len[edge] < 0.0) {
        Rcpp::stop("Phylogenetic branch lengths must be finite and non-negative.");
      }
    }
    const auto edge_desc_words = fb_bits::decode_words(RAW_RO(edge_bits_raw), edge_bits_raw.size());
    const std::uint64_t* edge_desc = edge_desc_words.data();
    branch_bits.assign(n_cells * edge_words, 0ULL);
    phylo_richness.assign(n_cells, 0.0);
    branch_length = REAL(edge_len);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (std::int64_t cell_index = 0;
         cell_index < static_cast<std::int64_t>(n_cells);
         ++cell_index) {
      std::size_t cell = static_cast<std::size_t>(cell_index);
      const std::uint64_t* row = bits + cell * species_words;
      std::uint64_t* output_row = branch_bits.data() + cell * edge_words;
      for (std::size_t edge = 0; edge < n_edges; ++edge) {
        const std::uint64_t* edge_row = edge_desc + edge * species_words;
        bool present = false;
        for (std::size_t word = 0; word < species_words; ++word) {
          if ((row[word] & edge_row[word]) != 0ULL) {
            present = true;
            break;
          }
        }
        if (present) {
          output_row[edge >> 6U] |= (1ULL << (edge & 63U));
          phylo_richness[cell] += branch_length[edge];
        }
      }
    }
  }

  Rcpp::NumericVector taxonomic_full(static_cast<R_xlen_t>(n_cells), NA_REAL);
  Rcpp::NumericVector taxonomic_turnover(static_cast<R_xlen_t>(n_cells), NA_REAL);
  Rcpp::NumericVector taxonomic_nestedness(static_cast<R_xlen_t>(n_cells), NA_REAL);
  Rcpp::IntegerVector neighbour_count(static_cast<R_xlen_t>(n_cells), 0);
  Rcpp::IntegerVector window_count(static_cast<R_xlen_t>(n_cells), 0);
  Rcpp::NumericVector phylogenetic_full;
  Rcpp::NumericVector phylogenetic_turnover;
  Rcpp::NumericVector phylogenetic_nestedness;
  if (has_tree) {
    phylogenetic_full = Rcpp::NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL);
    phylogenetic_turnover = Rcpp::NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL);
    phylogenetic_nestedness = Rcpp::NumericVector(static_cast<R_xlen_t>(n_cells), NA_REAL);
  }
  double* tax_full = REAL(taxonomic_full);
  double* tax_turn = REAL(taxonomic_turnover);
  double* tax_nested = REAL(taxonomic_nestedness);
  int* neighbours = INTEGER(neighbour_count);
  int* windows = INTEGER(window_count);
  double* phy_full = has_tree ? REAL(phylogenetic_full) : nullptr;
  double* phy_turn = has_tree ? REAL(phylogenetic_turnover) : nullptr;
  double* phy_nested = has_tree ? REAL(phylogenetic_nestedness) : nullptr;
  const std::vector<int> valid_cells_vec(valid_cells_1based.begin(), valid_cells_1based.end());

  fb::OmpExceptionGuard omp_err;
  {
    const int n_chunks = std::max(1, std::min<int>(threads * 4, static_cast<int>(std::min<std::size_t>(n_cells, 4096U))));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1 && n_chunks > 1)
#endif
    for (int ch = 0; ch < n_chunks; ++ch) {
      if (omp_err.has_error()) continue;
      try {
        const std::size_t c0 = (n_cells * static_cast<std::size_t>(ch)) / static_cast<std::size_t>(n_chunks);
        const std::size_t c1 = (n_cells * static_cast<std::size_t>(ch + 1)) / static_cast<std::size_t>(n_chunks);
        const std::uint64_t* bb_ptr = branch_bits.empty() ? nullptr : branch_bits.data();
        const double* pr_ptr = phylo_richness.empty() ? nullptr : phylo_richness.data();
#if FB_HAS_X86_RUNTIME_SIMD
        if (use_avx2) {
          fb_epm::spatial_beta_epm_range_avx2(
            c0, c1, bits, species_words, richness.data(), valid_cells_vec.data(),
            cell_to_value.data(), nrow, ncol, row_offsets.data(), column_offsets.data(),
            row_offsets.size(), has_tree, bb_ptr, edge_words, pr_ptr, branch_length,
            tax_full, tax_turn, tax_nested, neighbours, windows, phy_full, phy_turn, phy_nested);
        } else
#endif
        {
          fb_epm::spatial_beta_epm_range_scalar(
            c0, c1, bits, species_words, richness.data(), valid_cells_vec.data(),
            cell_to_value.data(), nrow, ncol, row_offsets.data(), column_offsets.data(),
            row_offsets.size(), has_tree, bb_ptr, edge_words, pr_ptr, branch_length,
            tax_full, tax_turn, tax_nested, neighbours, windows, phy_full, phy_turn, phy_nested);
        }
      } catch (...) {
        omp_err.capture();
      }
    }
  }
  omp_err.rethrow_if_error();

  if (has_tree) {
    return Rcpp::List::create(
      Rcpp::_["TBD_sor"] = taxonomic_full,
      Rcpp::_["TBD_sim"] = taxonomic_turnover,
      Rcpp::_["TBD_nes"] = taxonomic_nestedness,
      Rcpp::_["n_neighbors"] = neighbour_count,
      Rcpp::_["n_window_cells"] = window_count,
      Rcpp::_["PBD_sor"] = phylogenetic_full,
      Rcpp::_["PBD_sim"] = phylogenetic_turnover,
      Rcpp::_["PBD_nes"] = phylogenetic_nestedness);
  }
  return Rcpp::List::create(
    Rcpp::_["TBD_sor"] = taxonomic_full,
    Rcpp::_["TBD_sim"] = taxonomic_turnover,
    Rcpp::_["TBD_nes"] = taxonomic_nestedness,
    Rcpp::_["n_neighbors"] = neighbour_count,
    Rcpp::_["n_window_cells"] = window_count);
}

// ============================================================================
// Compiled spatial neighbourhood builder for biodiv_beta_disparity (0.0 ULP exact)
// Replaces pure-R per-cell loop + expand.grid for both Chebyshev/circular
// radius_cells and projected metric radius_m windows.
// ============================================================================
// [[Rcpp::export(rng = false)]]
Rcpp::List epm_neighbourhoods_cpp(
    Rcpp::IntegerVector valid_cells_1based,
    int nrow_grid,
    int ncol_grid,
    bool use_metric,
    int radius_cells,
    double radius_m,
    double row_res,
    double col_res,
    bool include_focal) {
  if (nrow_grid <= 0 || ncol_grid <= 0) {
    Rcpp::stop("`nrow_grid` and `ncol_grid` must be positive.");
  }
  const std::size_t n_valid = static_cast<std::size_t>(valid_cells_1based.size());
  const std::uint64_t grid_size_u64 =
    static_cast<std::uint64_t>(nrow_grid) * static_cast<std::uint64_t>(ncol_grid);
  if (grid_size_u64 > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
    Rcpp::stop("`grid_meta` grid is too large for a dense cell lookup.");
  }
  const std::size_t grid_size = static_cast<std::size_t>(grid_size_u64);
  std::vector<int> dense_lookup(grid_size, 0);
  const int* vc_ptr = INTEGER(valid_cells_1based);
  for (std::size_t i = 0; i < n_valid; ++i) {
    const int gc = vc_ptr[i];
    if (gc == NA_INTEGER || gc < 1 || static_cast<std::size_t>(gc) > grid_size) {
      Rcpp::stop("`valid_cells_1based` contains an out-of-range grid cell index.");
    }
    const std::size_t idx = static_cast<std::size_t>(gc - 1);
    if (dense_lookup[idx] != 0) {
      Rcpp::stop("`valid_cells_1based` contains duplicate grid cell indices.");
    }
    dense_lookup[idx] = static_cast<int>(i + 1U);
  }

  struct GridOff { int dr; int dc; std::int64_t lin; };
  std::vector<GridOff> offsets;
  int row_rad = 0;
  int col_rad = 0;

  if (use_metric) {
    if (!std::isfinite(radius_m) || radius_m <= 0.0 ||
        !std::isfinite(row_res) || row_res <= 0.0 ||
        !std::isfinite(col_res) || col_res <= 0.0) {
      Rcpp::stop("Metric neighbourhood parameters must be finite and positive.");
    }
    row_rad = static_cast<int>(std::min<double>(
      static_cast<double>(nrow_grid - 1), std::ceil(radius_m / row_res)));
    col_rad = static_cast<int>(std::min<double>(
      static_cast<double>(ncol_grid - 1), std::ceil(radius_m / col_res)));
    const double thresh = radius_m * radius_m * (1.0 + 1e-12);
    offsets.reserve(static_cast<std::size_t>((2 * row_rad + 1) * (2 * col_rad + 1)));
    for (int dr = -row_rad; dr <= row_rad; ++dr) {
      const double dy = static_cast<double>(dr) * row_res;
      const double dy2 = dy * dy;
      for (int dc = -col_rad; dc <= col_rad; ++dc) {
        if (!include_focal && dr == 0 && dc == 0) continue;
        const double dx = static_cast<double>(dc) * col_res;
        if (dx * dx + dy2 <= thresh) {
          offsets.push_back({dr, dc,
                             static_cast<std::int64_t>(dr) * static_cast<std::int64_t>(ncol_grid) +
                             static_cast<std::int64_t>(dc)});
        }
      }
    }
  } else {
    if (radius_cells < 1) {
      Rcpp::stop("`radius_cells` must be at least 1.");
    }
    row_rad = std::min(radius_cells, nrow_grid - 1);
    col_rad = std::min(radius_cells, ncol_grid - 1);
    const std::int64_t rad2 = static_cast<std::int64_t>(radius_cells) * static_cast<std::int64_t>(radius_cells);
    offsets.reserve(static_cast<std::size_t>((2 * row_rad + 1) * (2 * col_rad + 1)));
    for (int dr = -row_rad; dr <= row_rad; ++dr) {
      const std::int64_t dr2 = static_cast<std::int64_t>(dr) * dr;
      for (int dc = -col_rad; dc <= col_rad; ++dc) {
        if (!include_focal && dr == 0 && dc == 0) continue;
        if (radius_cells == 1 || dr2 + static_cast<std::int64_t>(dc) * dc <= rad2) {
          offsets.push_back({dr, dc,
                             static_cast<std::int64_t>(dr) * static_cast<std::int64_t>(ncol_grid) +
                             static_cast<std::int64_t>(dc)});
        }
      }
    }
  }

  Rcpp::List out(static_cast<R_xlen_t>(n_valid));
  std::vector<int> nbrs;
  nbrs.reserve(offsets.size());

  for (std::size_t i = 0; i < n_valid; ++i) {
    const int gc0 = vc_ptr[i] - 1;
    const int r0 = gc0 / ncol_grid;
    const int c0 = gc0 - r0 * ncol_grid;
    nbrs.clear();
    if (r0 >= row_rad && r0 + row_rad < nrow_grid &&
        c0 >= col_rad && c0 + col_rad < ncol_grid) {
      const std::int64_t base = static_cast<std::int64_t>(gc0);
      for (const auto& off : offsets) {
        const int nb = dense_lookup[static_cast<std::size_t>(base + off.lin)];
        if (nb > 0) nbrs.push_back(nb);
      }
    } else {
      for (const auto& off : offsets) {
        const int rr = r0 + off.dr;
        const int cc = c0 + off.dc;
        if (rr < 0 || rr >= nrow_grid || cc < 0 || cc >= ncol_grid) continue;
        const int nb = dense_lookup[static_cast<std::size_t>(rr) * static_cast<std::size_t>(ncol_grid) +
                                    static_cast<std::size_t>(cc)];
        if (nb > 0) nbrs.push_back(nb);
      }
    }
    std::sort(nbrs.begin(), nbrs.end());
    Rcpp::IntegerVector vec(static_cast<R_xlen_t>(nbrs.size()));
    if (!nbrs.empty()) {
      std::memcpy(INTEGER(vec), nbrs.data(), nbrs.size() * sizeof(int));
    }
    out[static_cast<R_xlen_t>(i)] = vec;
  }

  return out;
}

