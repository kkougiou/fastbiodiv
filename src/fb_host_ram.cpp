#include "fb_host_ram.h"

#include <algorithm>
#include <cmath>
#include <cstdint>

#if defined(_WIN32)
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#elif defined(__linux__)
#  include <fstream>
#  include <sstream>
#  include <string>
#elif defined(__APPLE__)
#  include <sys/types.h>
#  include <sys/sysctl.h>
#endif

namespace fb_mem {

double avail_host_ram_mb() noexcept {
  constexpr double kFallbackMb = 2048.0;
#if defined(_WIN32)
  MEMORYSTATUSEX ms;
  ms.dwLength = sizeof(ms);
  if (GlobalMemoryStatusEx(&ms)) {
    uint64_t avail = ms.ullAvailPhys;
    if (ms.ullAvailPageFile > 0 && ms.ullAvailPageFile < avail) {
      avail = ms.ullAvailPageFile;
    }
    if (avail > 0) {
      return static_cast<double>(avail) / (1024.0 * 1024.0);
    }
  }
  return kFallbackMb;
#elif defined(__linux__)
  try {
    std::ifstream f("/proc/meminfo");
    std::string line;
    double mem_avail_kb = -1.0;
    double mem_free_kb = -1.0;
    while (std::getline(f, line)) {
      if (line.compare(0, 13, "MemAvailable:") == 0) {
        std::istringstream iss(line.substr(13));
        double val = 0.0;
        if (iss >> val && val > 0.0) {
          mem_avail_kb = val;
          break;
        }
      } else if (line.compare(0, 8, "MemFree:") == 0) {
        std::istringstream iss(line.substr(8));
        double val = 0.0;
        if (iss >> val && val > 0.0) {
          mem_free_kb = val;
        }
      }
    }
    if (mem_avail_kb > 0.0) return mem_avail_kb / 1024.0;
    if (mem_free_kb > 0.0) return mem_free_kb / 1024.0;
  } catch (...) {
  }
  return kFallbackMb;
#elif defined(__APPLE__)
  uint64_t mem_bytes = 0;
  size_t len = sizeof(mem_bytes);
  if (sysctlbyname("hw.memsize", &mem_bytes, &len, nullptr, 0) == 0 && mem_bytes > 0) {
    return (static_cast<double>(mem_bytes) * 0.5) / (1024.0 * 1024.0);
  }
  return kFallbackMb;
#else
  return kFallbackMb;
#endif
}

double resolve_ram_budget_mb(double ram_budget_mb) noexcept {
  if (std::isfinite(ram_budget_mb) && ram_budget_mb > 0.0) {
    return std::min(ram_budget_mb, 65536.0);
  }
  const double avail = avail_host_ram_mb();
  const double target = 0.15 * avail;
  return std::min(4096.0, std::max(256.0, target));
}

size_t resolve_ram_budget_bytes(double ram_budget_mb) noexcept {
  const double mb = resolve_ram_budget_mb(ram_budget_mb);
  const double bytes = mb * 1024.0 * 1024.0;
  if (!(bytes >= 1.0)) return 1ULL;
  return static_cast<size_t>(bytes);
}

} // namespace fb_mem
