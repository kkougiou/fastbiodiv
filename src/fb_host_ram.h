#ifndef FASTBIODIV_FB_HOST_RAM_H
#define FASTBIODIV_FB_HOST_RAM_H

#include <cstddef>

namespace fb_mem {

// Query available host physical/commit RAM in MiB across Windows, Linux, and macOS.
double avail_host_ram_mb() noexcept;

// Resolve RAM budget in MiB:
// - ram_budget_mb <= 0 (or non-finite): automatic clamp(0.15 * avail_host_ram_mb, 256, 4096) MiB
// - ram_budget_mb > 0: honor explicit caller budget directly (supports small budgets for multi-pass tests)
double resolve_ram_budget_mb(double ram_budget_mb) noexcept;

// Same as resolve_ram_budget_mb(), converted to bytes (>= 1 byte).
size_t resolve_ram_budget_bytes(double ram_budget_mb) noexcept;

} // namespace fb_mem

#endif // FASTBIODIV_FB_HOST_RAM_H
