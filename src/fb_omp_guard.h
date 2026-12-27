#ifndef FASTBIODIV_OMP_GUARD_H
#define FASTBIODIV_OMP_GUARD_H

#include <Rcpp.h>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <mutex>

namespace fb {

class OmpExceptionGuard {
public:
  OmpExceptionGuard() noexcept : failed_(false) {}

  inline bool has_error() const noexcept {
    return failed_.load(std::memory_order_relaxed);
  }

  inline void capture() noexcept {
    try {
      std::lock_guard<std::mutex> lk(mtx_);
      if (!eptr_) {
        eptr_ = std::current_exception();
      }
    } catch (...) {
      // Never allow an exception to escape capture() inside an OpenMP region.
    }
    failed_.store(true, std::memory_order_release);
  }

  inline void rethrow_if_error() const {
    if (failed_.load(std::memory_order_acquire)) {
      if (eptr_) {
        try {
          std::rethrow_exception(eptr_);
        } catch (const std::exception& e) {
          Rcpp::stop("OpenMP worker error: %s", e.what());
        } catch (...) {
          Rcpp::stop("Unknown OpenMP worker error.");
        }
      } else {
        Rcpp::stop("OpenMP worker error.");
      }
    }
  }

private:
  std::atomic<bool> failed_;
  std::mutex mtx_;
  std::exception_ptr eptr_;
};

static inline std::size_t safe_mul_size(std::int64_t a, std::int64_t b, const char* what) {
  if (a < 0 || b < 0) {
    Rcpp::stop("Negative dimension in %s.", what);
  }
  const std::uint64_t ua = static_cast<std::uint64_t>(a);
  const std::uint64_t ub = static_cast<std::uint64_t>(b);
  if (ua > 0ULL && ub > (std::numeric_limits<std::size_t>::max() / ua)) {
    Rcpp::stop("Dimension overflow in %s.", what);
  }
  return static_cast<std::size_t>(ua * ub);
}

} // namespace fb

#endif // FASTBIODIV_OMP_GUARD_H
