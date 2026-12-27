#ifndef FASTBIODIV_FB_SIMD_POPCNT_H
#define FASTBIODIV_FB_SIMD_POPCNT_H

#include <atomic>
#include <cstdint>

// Enforce IEEE-754 non-contracted FP arithmetic under Clang so 0.0-ULP kernels
// never silently emit FMA instructions when compiled with AVX2 target attributes.
#if defined(__clang__)
#pragma clang fp contract(off)
#endif

// Portable x86-64 GCC + Clang runtime CPUID + target("avx2,popcnt") dispatch.
// Explicitly excludes ARM64, requires optimization (__OPTIMIZE__), and omits
// "fma" from all 0.0-ULP target strings.
// On MinGW Win64, force_align_arg_pointer ensures safe stack alignment without
// non-portable assembler flags in Makevars.win.
#if defined(__OPTIMIZE__) && (defined(__x86_64__) || defined(_M_X64)) && !defined(__aarch64__)
#  if defined(__clang__)
#    if defined(__has_builtin)
#      if __has_builtin(__builtin_cpu_supports) && __has_builtin(__builtin_cpu_init)
#        define FB_HAS_X86_RUNTIME_SIMD 1
#      endif
#    endif
#  elif defined(__GNUC__)
#    define FB_HAS_X86_RUNTIME_SIMD 1
#  endif
#endif

#ifndef FB_HAS_X86_RUNTIME_SIMD
#  define FB_HAS_X86_RUNTIME_SIMD 0
#endif

#if defined(__GNUC__) || defined(__clang__)
#  define FB_NOINLINE __attribute__((noinline))
#  define FB_ALWAYS_INLINE __attribute__((always_inline)) inline
#elif defined(_MSC_VER)
#  define FB_NOINLINE __declspec(noinline)
#  define FB_ALWAYS_INLINE __forceinline
#else
#  define FB_NOINLINE
#  define FB_ALWAYS_INLINE inline
#endif

#if FB_HAS_X86_RUNTIME_SIMD
#  if defined(__MINGW32__) || defined(__MINGW64__)
#    define FB_TARGET_AVX2_POPCNT __attribute__((noinline, target("avx2,popcnt"), force_align_arg_pointer))
#  else
#    define FB_TARGET_AVX2_POPCNT __attribute__((noinline, target("avx2,popcnt")))
#  endif
#else
#  define FB_TARGET_AVX2_POPCNT
#endif

namespace fb_simd {

inline bool cpu_supports_avx2_popcnt() noexcept {
#if FB_HAS_X86_RUNTIME_SIMD
  static const bool ok = []() noexcept {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("popcnt");
  }();
  return ok;
#else
  return false;
#endif
}

// Single shared flag across all translation units (C++17 inline function static)
// used exclusively by unit tests to verify 0.0-ULP scalar vs AVX2+POPCNT parity.
inline std::atomic<bool>& force_scalar_flag() noexcept {
  static std::atomic<bool> flag{false};
  return flag;
}

inline bool use_avx2_popcnt() noexcept {
  return cpu_supports_avx2_popcnt() &&
         !force_scalar_flag().load(std::memory_order_relaxed);
}

// Target-neutral inline helpers: when inlined into a FB_TARGET_AVX2_POPCNT
// kernel, GCC/Clang emit bare hardware `popcnt` / `tzcnt`/`bsf` instructions;
// when inlined into a generic kernel, they remain 100% portable x86-64/ARM64.
static FB_ALWAYS_INLINE int popcnt64(uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_popcountll(x);
#else
  x = x - ((x >> 1) & 0x5555555555555555ULL);
  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
  return static_cast<int>(
      (((x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL) * 0x0101010101010101ULL) >> 56);
#endif
}

static FB_ALWAYS_INLINE int ctz64(uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ULL) == 0ULL) {
    x >>= 1;
    ++c;
  }
  return c;
#endif
}

} // namespace fb_simd

#endif // FASTBIODIV_FB_SIMD_POPCNT_H
