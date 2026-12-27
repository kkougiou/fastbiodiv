#ifndef FASTBIODIV_PACKED_WORDS_H
#define FASTBIODIV_PACKED_WORDS_H

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace fb_bits {

// Match the fastnulls cell_major_u64_le byte layout on every host.
inline std::uint64_t reverse_bytes(std::uint64_t word) noexcept {
  word = ((word & 0x00ff00ff00ff00ffULL) << 8) | ((word >> 8) & 0x00ff00ff00ff00ffULL);
  word = ((word & 0x0000ffff0000ffffULL) << 16) | ((word >> 16) & 0x0000ffff0000ffffULL);
  return (word << 32) | (word >> 32);
}

inline bool host_little_endian() noexcept {
  const std::uint16_t one = 1U;
  unsigned char first;
  std::memcpy(&first, &one, sizeof(first));
  return first == 1;
}

inline std::uint64_t load_word(const unsigned char* bytes, std::size_t index) noexcept {
  std::uint64_t word;
  std::memcpy(&word, bytes + sizeof(word) * index, sizeof(word));
  return host_little_endian() ? word : reverse_bytes(word);
}

// Transfer at the R boundary so SIMD and worker kernels receive live native words.
inline std::vector<std::uint64_t> decode_words(const unsigned char* bytes, std::size_t size) {
  std::vector<std::uint64_t> words(size / sizeof(std::uint64_t));
  if (words.empty()) return words;
  if (host_little_endian()) {
    std::memcpy(words.data(), bytes, words.size() * sizeof(std::uint64_t));
  } else {
    for (std::size_t i = 0; i < words.size(); ++i) words[i] = load_word(bytes, i);
  }
  return words;
}

inline void encode_words(unsigned char* bytes, const std::vector<std::uint64_t>& words) noexcept {
  if (words.empty()) return;
  if (host_little_endian()) {
    std::memcpy(bytes, words.data(), words.size() * sizeof(std::uint64_t));
  } else {
    for (std::size_t i = 0; i < words.size(); ++i) {
      const auto word = reverse_bytes(words[i]);
      std::memcpy(bytes + sizeof(word) * i, &word, sizeof(word));
    }
  }
}

} // namespace fb_bits

#endif
