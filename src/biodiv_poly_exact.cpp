// Guard against MinGW-w64 GCC Bug #54412: when a Windows user compiles with
// -O3 -march=native (enabling AVX/AVX2) without -mstackrealign, Windows x64 /
// libgomp threads have 16-byte stack alignment while 256-bit AVX register
// spills require 32-byte alignment, causing spurious 0xC0000005 access
// violations. Inert under portable CRAN builds (SSE2) and all non-MinGW targets.
#if defined(__MINGW32__) && defined(__GNUC__) && defined(__AVX__) && !defined(__clang__)
#pragma GCC target("no-avx")
#endif

#include <Rcpp.h>
#include "fb_omp_guard.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

// Fast O(m log m) x-interval sweep self-intersection detector for a single closed linear ring.
// Detects transverse edge crossings (symmetric/asymmetric bowties), strict interior vertex-on-edge
// touches, and non-consecutive repeated vertices (pinched figure-8 rings).
// Operates in bbox-normalized coordinates so coordinates up to 1e150 never overflow.
bool ring_is_self_intersecting(const double* xp,
                               const double* yp,
                               int n,
                               double r_xmin,
                               double r_xmax,
                               double r_ymin,
                               double r_ymax) {
  if (n < 4) return false;
  const double span = std::max(r_xmax - r_xmin, r_ymax - r_ymin);
  if (!(span > 0.0) || !std::isfinite(span)) return false;
  const double inv_span = 1.0 / span;

  struct Pt2 { double x, y; };
  std::vector<Pt2> pts;
  pts.reserve(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const double nx = (xp[i] - r_xmin) * inv_span;
    const double ny = (yp[i] - r_ymin) * inv_span;
    if (!pts.empty() && pts.back().x == nx && pts.back().y == ny) continue;
    pts.push_back(Pt2{nx, ny});
  }
  if (pts.size() >= 2U && pts.front().x == pts.back().x && pts.front().y == pts.back().y) {
    pts.pop_back();
  }
  const int m = static_cast<int>(pts.size());
  if (m < 4) return false;

  // 1. Detect repeated non-consecutive vertices (pinched figure-8 self-touching ring)
  std::vector<int> v_ord(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) v_ord[static_cast<size_t>(i)] = i;
  std::sort(v_ord.begin(), v_ord.end(), [&](int a, int b) {
    if (pts[static_cast<size_t>(a)].x != pts[static_cast<size_t>(b)].x) {
      return pts[static_cast<size_t>(a)].x < pts[static_cast<size_t>(b)].x;
    }
    return pts[static_cast<size_t>(a)].y < pts[static_cast<size_t>(b)].y;
  });
  for (int k = 1; k < m; ++k) {
    const Pt2& p = pts[static_cast<size_t>(v_ord[static_cast<size_t>(k - 1)])];
    const Pt2& q = pts[static_cast<size_t>(v_ord[static_cast<size_t>(k)])];
    if (p.x == q.x && p.y == q.y) return true;
  }

  // 2. X-interval sweep for proper segment crossings & strict interior vertex-on-edge touches
  struct Edge2 {
    int id;
    double x1, y1, x2, y2;
    double ex_min, ex_max, ey_min, ey_max;
  };
  std::vector<Edge2> edges;
  edges.reserve(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) {
    const int j = (i + 1 == m) ? 0 : (i + 1);
    const double x1 = pts[static_cast<size_t>(i)].x;
    const double y1 = pts[static_cast<size_t>(i)].y;
    const double x2 = pts[static_cast<size_t>(j)].x;
    const double y2 = pts[static_cast<size_t>(j)].y;
    edges.push_back(Edge2{
      i, x1, y1, x2, y2,
      std::min(x1, x2), std::max(x1, x2),
      std::min(y1, y2), std::max(y1, y2)
    });
  }

  std::vector<int> e_ord(static_cast<size_t>(m));
  for (int i = 0; i < m; ++i) e_ord[static_cast<size_t>(i)] = i;
  std::sort(e_ord.begin(), e_ord.end(), [&](int a, int b) {
    if (edges[static_cast<size_t>(a)].ex_min != edges[static_cast<size_t>(b)].ex_min) {
      return edges[static_cast<size_t>(a)].ex_min < edges[static_cast<size_t>(b)].ex_min;
    }
    return edges[static_cast<size_t>(a)].ex_max < edges[static_cast<size_t>(b)].ex_max;
  });

  auto orient2d = [](double ax, double ay, double bx, double by, double cx, double cy) -> double {
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
  };
  auto strict_interior_on_seg = [](double ax, double ay, double bx, double by, double px, double py) -> bool {
    const double dx = bx - ax;
    const double dy = by - ay;
    const double len2 = dx * dx + dy * dy;
    if (!(len2 > 0.0)) return false;
    const double cross = std::abs(dx * (py - ay) - dy * (px - ax));
    if (cross > 1e-12 * std::sqrt(len2)) return false;
    const double dot = (px - ax) * dx + (py - ay) * dy;
    return (dot > 1e-12 * len2) && (dot < (1.0 - 1e-12) * len2);
  };

  std::vector<int> active;
  active.reserve(32U);
  for (int k = 0; k < m; ++k) {
    const int ci = e_ord[static_cast<size_t>(k)];
    const Edge2& cur = edges[static_cast<size_t>(ci)];

    // Prune edges whose ex_max < cur.ex_min
    size_t wp = 0U;
    for (size_t a = 0U; a < active.size(); ++a) {
      const int ai = active[a];
      const Edge2& prev = edges[static_cast<size_t>(ai)];
      if (prev.ex_max < cur.ex_min) continue;
      active[wp++] = ai;

      // Skip adjacent ring edges (which naturally share a vertex)
      const int diff = std::abs(prev.id - cur.id);
      if (diff <= 1 || diff == m - 1) continue;
      if (prev.ey_max < cur.ey_min || cur.ey_max < prev.ey_min) continue;

      const double o1 = orient2d(prev.x1, prev.y1, prev.x2, prev.y2, cur.x1, cur.y1);
      const double o2 = orient2d(prev.x1, prev.y1, prev.x2, prev.y2, cur.x2, cur.y2);
      const double o3 = orient2d(cur.x1, cur.y1, cur.x2, cur.y2, prev.x1, prev.y1);
      const double o4 = orient2d(cur.x1, cur.y1, cur.x2, cur.y2, prev.x2, prev.y2);

      // Transverse proper crossing
      if (((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0)) &&
          ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0))) {
        return true;
      }
      // Strict interior vertex-on-edge T-crossing or collinear overlap
      if (strict_interior_on_seg(prev.x1, prev.y1, prev.x2, prev.y2, cur.x1, cur.y1) ||
          strict_interior_on_seg(prev.x1, prev.y1, prev.x2, prev.y2, cur.x2, cur.y2) ||
          strict_interior_on_seg(cur.x1, cur.y1, cur.x2, cur.y2, prev.x1, prev.y1) ||
          strict_interior_on_seg(cur.x1, cur.y1, cur.x2, cur.y2, prev.x2, prev.y2)) {
        return true;
      }
    }
    active.resize(wp);
    active.push_back(ci);
  }
  return false;
}

} // anonymous namespace

// Exact Green's Theorem / row-striped suffix-sum polygon-to-grid-cell area fraction engine.
// For every valid simple ring (exterior: +1 CCW, hole: -1 CW), integrates
//   Area(P intersect C_{r,c}) = oint_{dP intersect row r} g_c(x) dy,
// where g_c(x) = clamp(x - x0(c), 0, dx).
// Continuity of g_c(x) eliminates grid-boundary tie ambiguities; shifting origin to
// (xmin, ymin) preserves IEEE-754 precision on large projected coordinates (e.g. EPSG:3035).
// Row-striped OpenMP guarantees bit-for-bit deterministic 1T == kT output with zero atomics.
// [[Rcpp::export(rng = false)]]
NumericVector exact_poly_cell_frac_cpp(NumericVector x,
                                       NumericVector y,
                                       IntegerVector ring_start,
                                       IntegerVector ring_len,
                                       LogicalVector is_hole,
                                       int nrow,
                                       int ncol,
                                       double xmin,
                                       double ymax,
                                       double dx,
                                       double dy,
                                       int n_threads = 1) {
  if (nrow <= 0 || ncol <= 0) {
    stop("`nrow` and `ncol` must be positive integers.");
  }
  if (!(dx > 0.0) || !(dy > 0.0)) {
    stop("`dx` and `dy` must be strictly positive.");
  }
  const int n_rings = ring_start.size();
  if (ring_len.size() != n_rings || is_hole.size() != n_rings) {
    stop("`ring_start`, `ring_len`, and `is_hole` must have identical lengths.");
  }
  if (x.size() != y.size()) {
    stop("`x` and `y` must have identical lengths.");
  }
  const std::size_t ncell_sz = fb::safe_mul_size(nrow, ncol, "exact_poly_cell_frac_cpp grid");
  if (ncell_sz > static_cast<std::size_t>(std::numeric_limits<R_xlen_t>::max())) {
    stop("Grid size exceeds R vector capacity.");
  }
  const int64_t ncell = static_cast<int64_t>(ncell_sz);
  NumericVector out(ncell, 0.0);
  if (n_rings == 0) return out;

  const double* xp = REAL(x);
  const double* yp = REAL(y);
  const int* rs_p  = INTEGER(ring_start);
  const int* rl_p  = INTEGER(ring_len);
  const int* ih_p  = LOGICAL(is_hole);
  const int n_pts  = x.size();

  const double ymin = ymax - static_cast<double>(nrow) * dy;
  const double xmax = xmin + static_cast<double>(ncol) * dx;
  const double grid_w = static_cast<double>(ncol) * dx;
  const double inv_dx = 1.0 / dx;
  const double inv_dy = 1.0 / dy;
  const double inv_cell_area = 1.0 / (dx * dy);

  // Precompute ring signed orientation and row bounds once
  struct RingInfo {
    int start0;
    int len;
    double sign;
    int r_lo;
    int r_hi;
    bool active;
  };
  std::vector<RingInfo> rings(n_rings);
  for (int k = 0; k < n_rings; ++k) {
    RingInfo info;
    info.start0 = rs_p[k] - 1; // 1-based -> 0-based
    info.len    = rl_p[k];
    info.sign   = 0.0;
    info.r_lo   = nrow;
    info.r_hi   = -1;
    info.active = false;
    if (info.start0 < 0 || info.len < 3 || info.start0 + info.len > n_pts) {
      rings[k] = info;
      continue;
    }

    // Shift to first vertex for numerically stable shoelace area
    const double x0 = xp[info.start0];
    const double y0 = yp[info.start0];
    double area2 = 0.0;
    double r_xmin = x0, r_xmax = x0, r_ymin = y0, r_ymax = y0;
    for (int i = 0; i < info.len; ++i) {
      const int idx1 = info.start0 + i;
      const int idx2 = info.start0 + ((i + 1 == info.len) ? 0 : (i + 1));
      const double ax = xp[idx1] - x0;
      const double ay = yp[idx1] - y0;
      const double bx = xp[idx2] - x0;
      const double by = yp[idx2] - y0;
      area2 += ax * by - bx * ay;
      if (xp[idx1] < r_xmin) r_xmin = xp[idx1];
      if (xp[idx1] > r_xmax) r_xmax = xp[idx1];
      if (yp[idx1] < r_ymin) r_ymin = yp[idx1];
      if (yp[idx1] > r_ymax) r_ymax = yp[idx1];
    }

    // Skip rings entirely outside the raster's y-extent or entirely to the left/right
    if (r_ymax <= ymin || r_ymin >= ymax || r_xmax <= xmin || r_xmin >= xmax) {
      rings[k] = info;
      continue;
    }
    if (ring_is_self_intersecting(xp + info.start0, yp + info.start0, info.len,
                                  r_xmin, r_xmax, r_ymin, r_ymax)) {
      stop("Input polygon contains a self-intersecting ring; repair geometries with `sf::st_make_valid()` first.");
    }
    if (std::abs(area2) <= 1e-18) {
      rings[k] = info;
      continue;
    }

    // Exterior rings must integrate positively (CCW); holes negatively (CW)
    double sgn = (area2 > 0.0) ? 1.0 : -1.0;
    if (ih_p[k] == TRUE) sgn = -sgn;
    info.sign = sgn;

    // Row 0 is top [ymax - dy, ymax], row r is [ymax - (r+1)*dy, ymax - r*dy]
    // Pad by +/-1 row for IEEE-754 boundary safety; exact clip rejects empty rows
    int r_lo = static_cast<int>(std::floor((ymax - r_ymax) * inv_dy)) - 1;
    int r_hi = static_cast<int>(std::floor((ymax - r_ymin) * inv_dy)) + 1;
    if (r_lo < 0) r_lo = 0;
    if (r_hi >= nrow) r_hi = nrow - 1;
    if (r_lo <= r_hi) {
      info.r_lo   = r_lo;
      info.r_hi   = r_hi;
      info.active = true;
    }
    rings[k] = info;
  }

  double* out_p = REAL(out);

#ifdef _OPENMP
  const int use_threads = std::min(nrow, std::max(1, n_threads));
#else
  (void)n_threads;
#endif

  // Partition rows into contiguous stripes across threads: zero atomics, 100% deterministic.
  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(use_threads) if (use_threads > 1)
#endif
  {
    try {
      int tid = 0;
      int nth = 1;
#ifdef _OPENMP
      tid = omp_get_thread_num();
      nth = omp_get_num_threads();
#endif
      const int r_begin = (tid * nrow) / nth;
      const int r_end   = ((tid + 1) * nrow) / nth;
      const int n_loc_r = r_end - r_begin;

      if (n_loc_r > 0) {
        const size_t n_loc = static_cast<size_t>(n_loc_r) * static_cast<size_t>(ncol);
        std::vector<double> local_area(n_loc, 0.0);
        std::vector<double> carry_delta(n_loc, 0.0);

        for (int k = 0; k < n_rings; ++k) {
          if (omp_err.has_error()) break;
          const RingInfo& ri = rings[k];
          if (!ri.active || ri.r_hi < r_begin || ri.r_lo >= r_end) continue;

          const double sgn = ri.sign;
          const int s0 = ri.start0;
          const int len = ri.len;

          for (int i = 0; i < len; ++i) {
            const int i1 = s0 + i;
            const int i2 = s0 + ((i + 1 == len) ? 0 : (i + 1));

            const double x1 = xp[i1] - xmin;
            const double y1 = yp[i1];
            const double x2 = xp[i2] - xmin;
            const double y2 = yp[i2];
            const double edge_dy = y2 - y1;
            if (edge_dy == 0.0) continue; // Horizontal edges contribute 0 to oint g(x) dy

            const double ey_min = (y1 < y2) ? y1 : y2;
            const double ey_max = (y1 < y2) ? y2 : y1;
            if (ey_max <= ymin || ey_min >= ymax) continue;

            int er_lo = static_cast<int>(std::floor((ymax - ey_max) * inv_dy)) - 1;
            int er_hi = static_cast<int>(std::floor((ymax - ey_min) * inv_dy)) + 1;
            if (er_lo < r_begin) er_lo = r_begin;
            if (er_hi >= r_end)  er_hi = r_end - 1;
            if (er_lo > er_hi) continue;

            const double inv_edy = 1.0 / edge_dy;
            const double edge_dx = x2 - x1;

            for (int r = er_lo; r <= er_hi; ++r) {
              const double ry_top = ymax - static_cast<double>(r) * dy;
              const double ry_bot = ry_top - dy;

              // Clip segment vertically to [ry_bot, ry_top]
              double ta = (ry_bot - y1) * inv_edy;
              double tb = (ry_top - y1) * inv_edy;
              if (ta > tb) std::swap(ta, tb);
              if (ta < 0.0) ta = 0.0;
              if (tb > 1.0) tb = 1.0;
              if (tb <= ta) continue;

              // Preserve original directed orientation (ta -> tb has same dy sign as edge_dy)
              const double u0 = x1 + ta * edge_dx;
              const double v0 = y1 + ta * edge_dy;
              const double u1 = x1 + tb * edge_dx;
              const double v1 = y1 + tb * edge_dy;
              const double seg_dy = v1 - v0;
              if (seg_dy == 0.0) continue;

              const size_t row_off = static_cast<size_t>(r - r_begin) * static_cast<size_t>(ncol);
              const double seg_dx = u1 - u0;

              // Fast case: vertical or near-vertical segment within a single column (or outside x)
              const double u_lo = (u0 < u1) ? u0 : u1;
              const double u_hi = (u0 < u1) ? u1 : u0;

              if (u_hi <= 0.0) {
                // Strictly left of grid: g_c(x) == 0 for all columns
                continue;
              }
              if (u_lo >= grid_w) {
                // Strictly right of grid: g_c(x) == dx for ALL columns 0..ncol-1
                carry_delta[row_off + static_cast<size_t>(ncol - 1)] += sgn * dx * seg_dy;
                continue;
              }

              if (std::abs(seg_dx) <= 1e-15) {
                // Vertical segment inside [0, grid_w]
                int c = static_cast<int>(std::floor(u0 * inv_dx));
                if (c < 0) c = 0;
                if (c >= ncol) c = ncol - 1;
                const double x0_c = static_cast<double>(c) * dx;
                local_area[row_off + static_cast<size_t>(c)] += sgn * (u0 - x0_c) * seg_dy;
                if (c > 0) {
                  carry_delta[row_off + static_cast<size_t>(c - 1)] += sgn * dx * seg_dy;
                }
                continue;
              }

              const double inv_sdx = 1.0 / seg_dx;

              // Handle portion strictly right of grid_w if u_hi > grid_w
              if (u_hi > grid_w) {
                double s_a = (grid_w - u0) * inv_sdx;
                double s_b = (u_hi   - u0) * inv_sdx;
                if (s_a > s_b) std::swap(s_a, s_b);
                if (s_a < 0.0) s_a = 0.0;
                if (s_b > 1.0) s_b = 1.0;
                if (s_b > s_a) {
                  const double sub_dy = (s_b - s_a) * seg_dy;
                  carry_delta[row_off + static_cast<size_t>(ncol - 1)] += sgn * dx * sub_dy;
                }
              }

              // Columns intersected within [0, grid_w] (padded +/-1 for boundary float safety)
              int c_lo = static_cast<int>(std::floor(std::max(0.0, u_lo) * inv_dx)) - 1;
              int c_hi = static_cast<int>(std::floor(std::min(grid_w, u_hi) * inv_dx)) + 1;
              if (c_lo < 0) c_lo = 0;
              if (c_hi >= ncol) c_hi = ncol - 1;

              for (int c = c_lo; c <= c_hi; ++c) {
                const double cx0 = static_cast<double>(c) * dx;
                const double cx1 = cx0 + dx;
                double s_a = (cx0 - u0) * inv_sdx;
                double s_b = (cx1 - u0) * inv_sdx;
                if (s_a > s_b) std::swap(s_a, s_b);
                if (s_a < 0.0) s_a = 0.0;
                if (s_b > 1.0) s_b = 1.0;
                if (s_b <= s_a) continue;

                const double ax = u0 + s_a * seg_dx;
                const double bx = u0 + s_b * seg_dx;
                const double sub_dy = (s_b - s_a) * seg_dy;
                const double x_mid_rel = 0.5 * (ax + bx) - cx0;

                local_area[row_off + static_cast<size_t>(c)] += sgn * x_mid_rel * sub_dy;
                if (c > 0) {
                  carry_delta[row_off + static_cast<size_t>(c - 1)] += sgn * dx * sub_dy;
                }
              }
            }
          }
        }

        // Exact right-to-left suffix sum per row in this thread's stripe
        for (int r = r_begin; r < r_end; ++r) {
          const size_t loc_off = static_cast<size_t>(r - r_begin) * static_cast<size_t>(ncol);
          const int64_t glb_off = static_cast<int64_t>(r) * static_cast<int64_t>(ncol);
          double running = 0.0;
          for (int c = ncol - 1; c >= 0; --c) {
            running += carry_delta[loc_off + static_cast<size_t>(c)];
            double frac = (local_area[loc_off + static_cast<size_t>(c)] + running) * inv_cell_area;
            // Guard microscopic floating-point undershoot/overshoot (< 1e-12)
            if (frac < 0.0) frac = 0.0;
            if (frac > 1.0) frac = 1.0;
            out_p[glb_off + static_cast<int64_t>(c)] = frac;
          }
        }
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  return out;
}

namespace {

struct SfcRingView {
  const double* xp;
  const double* yp;
  int n_pts;
  bool is_hole;
  int8_t layer; // 0 = domain, 1 = PA
  // Precomputed in shifted grid coordinates (u = x - xmin, v = y - ymin)
  int8_t orient; // +1 if stored orientation matches desired (CCW ext / CW hole), -1 otherwise
  int r_lo;
  int r_hi;
  bool active;
};

struct RowSeg {
  double xa;
  double ya;
  double xb;
  double yb;
  int8_t dw;
  int8_t layer;
};

struct LeftEvent {
  double ya;
  double yb;
  int8_t dw;
  int8_t layer;
};

struct WallSlab {
  double ya;
  double yb;
  int w_dom;
  int w_pa;
};

struct XCross {
  double xm;
  int8_t dw;
  int8_t layer;
};

// Recursively traverse sf sfg/sfc R lists (POLYGON, MULTIPOLYGON, GEOMETRYCOLLECTION)
// without calling sf::st_coordinates(), storing zero-copy pointers into REALSXP matrices.
void collect_polygon_rings_sexp(SEXP poly_list,
                                int8_t layer,
                                std::vector<SfcRingView>& out,
                                std::vector<std::vector<double>>& owned_bufs) {
  if (!Rf_isNewList(poly_list)) return;
  const R_xlen_t n_rings = Rf_xlength(poly_list);
  for (R_xlen_t r = 0; r < n_rings; ++r) {
    SEXP mat = VECTOR_ELT(poly_list, r);
    if (!Rf_isMatrix(mat)) continue;
    const int nr = Rf_nrows(mat);
    const int nc = Rf_ncols(mat);
    if (nr < 3 || nc < 2) continue;

    const double* xp = nullptr;
    const double* yp = nullptr;
    if (TYPEOF(mat) == REALSXP) {
      const double* ptr = REAL(mat);
      xp = ptr;
      yp = ptr + nr;
    } else {
      // Fallback for non-double matrices (e.g. integer coords)
      NumericMatrix dm = as<NumericMatrix>(mat);
      owned_bufs.emplace_back(static_cast<size_t>(nr) * 2U);
      double* buf = owned_bufs.back().data();
      const double* ptr = REAL(dm);
      std::copy(ptr, ptr + nr, buf);
      std::copy(ptr + nr, ptr + 2 * nr, buf + nr);
      xp = buf;
      yp = buf + nr;
    }

    SfcRingView rv;
    rv.xp      = xp;
    rv.yp      = yp;
    rv.n_pts   = nr;
    rv.is_hole = (r > 0);
    rv.layer   = layer;
    rv.orient  = 0;
    rv.r_lo    = 0;
    rv.r_hi    = -1;
    rv.active  = false;
    out.push_back(rv);
  }
}

void extract_sfg_rings(SEXP obj,
                       int8_t layer,
                       std::vector<SfcRingView>& out,
                       std::vector<std::vector<double>>& owned_bufs) {
  if (obj == R_NilValue || !Rf_isNewList(obj)) return;
  if (Rf_inherits(obj, "POLYGON")) {
    collect_polygon_rings_sexp(obj, layer, out, owned_bufs);
  } else if (Rf_inherits(obj, "MULTIPOLYGON")) {
    const R_xlen_t n_parts = Rf_xlength(obj);
    for (R_xlen_t p = 0; p < n_parts; ++p) {
      collect_polygon_rings_sexp(VECTOR_ELT(obj, p), layer, out, owned_bufs);
    }
  } else if (Rf_inherits(obj, "GEOMETRYCOLLECTION")) {
    const R_xlen_t n_el = Rf_xlength(obj);
    for (R_xlen_t e = 0; e < n_el; ++e) {
      extract_sfg_rings(VECTOR_ELT(obj, e), layer, out, owned_bufs);
    }
  }
}

void extract_sfc_rings(List sfc,
                       int8_t layer,
                       std::vector<SfcRingView>& out,
                       std::vector<std::vector<double>>& owned_bufs) {
  const R_xlen_t n_feat = sfc.size();
  for (R_xlen_t i = 0; i < n_feat; ++i) {
    extract_sfg_rings(sfc[i], layer, out, owned_bufs);
  }
}

void preprocess_rings_range(std::vector<SfcRingView>& rings,
                            int k_begin,
                            int k_end,
                            int nrow,
                            double xmin,
                            double ymin,
                            double grid_w,
                            double grid_h,
                            double inv_dy,
                            int& nonfinite_out,
                            int& self_intersect_out,
                            int& active_out) {
  int local_nonfin = 0;
  int local_si = 0;
  int local_active = 0;
  for (int k = k_begin; k < k_end; ++k) {
    SfcRingView& rv = rings[static_cast<size_t>(k)];
    const double* xp = rv.xp;
    const double* yp = rv.yp;
    const int n = rv.n_pts;
    if (n < 3) continue;

    bool ok_fin = true;
    const double x0 = xp[0];
    const double y0 = yp[0];
    if (!std::isfinite(x0) || !std::isfinite(y0)) {
      local_nonfin = 1;
      continue;
    }

    double area2 = 0.0;
    double r_xmin = x0, r_xmax = x0, r_ymin = y0, r_ymax = y0;
    for (int i = 0; i < n; ++i) {
      const double xi = xp[i];
      const double yi = yp[i];
      if (!std::isfinite(xi) || !std::isfinite(yi)) {
        ok_fin = false;
        break;
      }
      const int j = (i + 1 == n) ? 0 : (i + 1);
      const double ax = xi - x0;
      const double ay = yi - y0;
      const double bx = xp[j] - x0;
      const double by = yp[j] - y0;
      area2 += ax * by - bx * ay;
      if (xi < r_xmin) r_xmin = xi;
      if (xi > r_xmax) r_xmax = xi;
      if (yi < r_ymin) r_ymin = yi;
      if (yi > r_ymax) r_ymax = yi;
    }
    if (!ok_fin) {
      local_nonfin = 1;
      continue;
    }

    const double u_min = r_xmin - xmin;
    const double u_max = r_xmax - xmin;
    const double v_min = r_ymin - ymin;
    const double v_max = r_ymax - ymin;

    // By Jordan Curve Theorem, any closed ring strictly outside the raster bbox
    // has identically zero winding number inside the raster.
    if (v_max <= 0.0 || v_min >= grid_h || u_max <= 0.0 || u_min >= grid_w) {
      continue;
    }

    // Guard against non-simple / self-intersecting rings (symmetric & asymmetric bowties)
    // BEFORE area2 <= 1e-18 would silently drop a zero-signed-area bowtie!
    if (ring_is_self_intersecting(xp, yp, n, r_xmin, r_xmax, r_ymin, r_ymax)) {
      local_si = 1;
      continue;
    }

    if (std::abs(area2) <= 1e-18) continue;

    // Desired orientation: CCW (+1) for exterior, CW (-1) for hole.
    rv.orient = (area2 > 0.0) ? (rv.is_hole ? static_cast<int8_t>(-1) : static_cast<int8_t>(1))
                              : (rv.is_hole ? static_cast<int8_t>(1) : static_cast<int8_t>(-1));

    // Clamp in double domain BEFORE int cast to avoid [conv.fpint] UB on wide polygons
    auto clamp_idx = [](double val, int lo, int hi) noexcept -> int {
      if (!std::isfinite(val)) return lo;
      if (val <= static_cast<double>(lo)) return lo;
      if (val >= static_cast<double>(hi)) return hi;
      return static_cast<int>(val);
    };
    int r_lo = clamp_idx(std::floor(static_cast<double>(nrow) - v_max * inv_dy) - 1.0, 0, nrow);
    int r_hi = clamp_idx(std::floor(static_cast<double>(nrow) - v_min * inv_dy) + 1.0, -1, nrow - 1);
    if (r_lo <= r_hi) {
      rv.r_lo = r_lo;
      rv.r_hi = r_hi;
      rv.active = true;
      local_active += 1;
    }
  }
  nonfinite_out      = local_nonfin;
  self_intersect_out = local_si;
  active_out         = local_active;
}

bool preprocess_rings(std::vector<SfcRingView>& rings,
                      int nrow,
                      double xmin,
                      double ymin,
                      double grid_w,
                      double grid_h,
                      double inv_dy,
                      int use_threads,
                      bool& has_nonfinite,
                      bool& has_self_intersect) {
  const int n_rings = static_cast<int>(rings.size());
  if (n_rings == 0) {
    has_nonfinite = false;
    has_self_intersect = false;
    return false;
  }
  if (use_threads <= 1 || n_rings < 32) {
    int nf = 0, si = 0, ac = 0;
    preprocess_rings_range(rings, 0, n_rings, nrow, xmin, ymin, grid_w, grid_h, inv_dy, nf, si, ac);
    has_nonfinite = (nf != 0);
    has_self_intersect = (si != 0);
    return (ac > 0);
  }

  int nth_cap = (use_threads > n_rings) ? n_rings : use_threads;
  std::vector<int> nf_vec(static_cast<size_t>(nth_cap), 0);
  std::vector<int> si_vec(static_cast<size_t>(nth_cap), 0);
  std::vector<int> ac_vec(static_cast<size_t>(nth_cap), 0);

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(nth_cap)
#endif
  {
    try {
      int tid = 0;
      int nth = 1;
#ifdef _OPENMP
      tid = omp_get_thread_num();
      nth = omp_get_num_threads();
#endif
      const int k_begin = (tid * n_rings) / nth;
      const int k_end   = ((tid + 1) * n_rings) / nth;
      if (k_begin < k_end) {
        preprocess_rings_range(rings, k_begin, k_end, nrow, xmin, ymin, grid_w, grid_h, inv_dy,
                               nf_vec[static_cast<size_t>(tid)],
                               si_vec[static_cast<size_t>(tid)],
                               ac_vec[static_cast<size_t>(tid)]);
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();

  int nonfinite_flag = 0;
  int si_flag = 0;
  int active_count = 0;
  for (int t = 0; t < nth_cap; ++t) {
    nonfinite_flag |= nf_vec[static_cast<size_t>(t)];
    si_flag        |= si_vec[static_cast<size_t>(t)];
    active_count   += ac_vec[static_cast<size_t>(t)];
  }
  has_nonfinite = (nonfinite_flag != 0);
  has_self_intersect = (si_flag != 0);
  return (active_count > 0);
}

void run_exact_boolean_stripe(const std::vector<const SfcRingView*>& all_rings,
                              int r_begin,
                              int r_end,
                              int nrow,
                              int ncol,
                              double xmin,
                              double ymin,
                              double dx,
                              double dy,
                              bool compute_pa,
                              double* dom_out,
                              double* pa_out) {
  const int n_loc_r = r_end - r_begin;
  if (n_loc_r <= 0) return;
  const int n_active = static_cast<int>(all_rings.size());
  const double grid_w = static_cast<double>(ncol) * dx;
  const double grid_h = static_cast<double>(nrow) * dy;
  const double inv_dx = 1.0 / dx;
  const double inv_dy = 1.0 / dy;
  const double inv_cell_area = 1.0 / (dx * dy);

  // Phase 1: Clip edges of active rings touching this thread's row stripe into per-row buckets.
  std::vector<std::vector<RowSeg>> row_segs(static_cast<size_t>(n_loc_r));

  for (int k = 0; k < n_active; ++k) {
    const SfcRingView& rv = *all_rings[static_cast<size_t>(k)];
    if (rv.r_hi < r_begin || rv.r_lo >= r_end) continue;

    const double* xp = rv.xp;
    const double* yp = rv.yp;
    const int n = rv.n_pts;
    const int8_t orient = rv.orient;
    const int8_t layer  = rv.layer;

    for (int i = 0; i < n; ++i) {
      const int j = (i + 1 == n) ? 0 : (i + 1);
      const double y1 = yp[i] - ymin;
      const double y2 = yp[j] - ymin;
      if (y1 == y2) continue; // Horizontal edges never alter horizontal-ray winding

      double x_lo_y, y_lo, x_hi_y, y_hi;
      int8_t dw;
      if (y1 > y2) {
        // Downward edge: crossing left-to-right changes winding by +orient
        dw = orient;
        x_lo_y = xp[j] - xmin;
        y_lo   = y2;
        x_hi_y = xp[i] - xmin;
        y_hi   = y1;
      } else {
        // Upward edge: crossing left-to-right changes winding by -orient
        dw = static_cast<int8_t>(-orient);
        x_lo_y = xp[i] - xmin;
        y_lo   = y1;
        x_hi_y = xp[j] - xmin;
        y_hi   = y2;
      }

      if (y_hi <= 0.0 || y_lo >= grid_h) continue;

      auto clamp_idx_e = [](double val, int lo, int hi) noexcept -> int {
        if (!std::isfinite(val)) return lo;
        if (val <= static_cast<double>(lo)) return lo;
        if (val >= static_cast<double>(hi)) return hi;
        return static_cast<int>(val);
      };
      int er_lo = clamp_idx_e(std::floor(static_cast<double>(nrow) - y_hi * inv_dy) - 1.0, r_begin, r_end);
      int er_hi = clamp_idx_e(std::floor(static_cast<double>(nrow) - y_lo * inv_dy) + 1.0, r_begin - 1, r_end - 1);
      if (er_lo > er_hi) continue;

      const double dy_e = y_hi - y_lo;
      const double dx_e = x_hi_y - x_lo_y;
      const double slope_x = dx_e / dy_e;

      for (int r = er_lo; r <= er_hi; ++r) {
        const double ry_bot = static_cast<double>(nrow - 1 - r) * dy;
        const double ry_top = static_cast<double>(nrow - r) * dy;
        if (y_hi <= ry_bot || y_lo >= ry_top) continue;

        const bool clip_lo = (y_lo < ry_bot);
        const bool clip_hi = (y_hi > ry_top);
        const double ya = clip_lo ? ry_bot : y_lo;
        const double yb = clip_hi ? ry_top : y_hi;
        if (yb <= ya) continue;

        const double xa = clip_lo ? (x_lo_y + (ry_bot - y_lo) * slope_x) : x_lo_y;
        const double xb = clip_hi ? (x_lo_y + (ry_top - y_lo) * slope_x) : x_hi_y;

        // Segments strictly to the right of the grid cannot influence columns 0..ncol-1
        if (xa >= grid_w && xb >= grid_w) continue;

        row_segs[static_cast<size_t>(r - r_begin)].push_back(
            RowSeg{xa, ya, xb, yb, dw, layer});
      }
    }
  }

  // Reusable per-thread row buffers (zero repeated large allocations)
  std::vector<std::vector<RowSeg>> col_segs(static_cast<size_t>(ncol));
  std::vector<uint8_t> col_touched(static_cast<size_t>(ncol), 0);
  std::vector<int> touched_cols;
  touched_cols.reserve(256);

  std::vector<LeftEvent> left_events;
  std::vector<double> ts, x_pts, y_pts;
  std::vector<double> y_events, y_clean;
  std::vector<int> diff_dom, diff_pa;
  std::vector<WallSlab> wall, next_wall;
  std::vector<int> active_idx;
  std::vector<XCross> x_crossings;

  // Phase 2: Exact left-to-right slab-propagating sweep for each row in this stripe.
  for (int r = r_begin; r < r_end; ++r) {
    const double ry_bot = static_cast<double>(nrow - 1 - r) * dy;
    const double ry_top = static_cast<double>(nrow - r) * dy;
    const int64_t row_off = static_cast<int64_t>(r) * static_cast<int64_t>(ncol);
    const auto& rsegs = row_segs[static_cast<size_t>(r - r_begin)];

    if (rsegs.empty()) {
      // Zero edges anywhere in this row -> winding is identically 0 across the entire row.
      if (dom_out != nullptr) {
        std::fill(dom_out + row_off, dom_out + row_off + ncol, 0.0);
      }
      if (pa_out != nullptr) {
        std::fill(pa_out + row_off, pa_out + row_off + ncol, 0.0);
      }
      continue;
    }

    // Split row segments across columns with exact once-only conservation
    left_events.clear();
    touched_cols.clear();

    auto push_col = [&](int c, const RowSeg& cs) {
      const size_t cu = static_cast<size_t>(c);
      if (!col_touched[cu]) {
        col_touched[cu] = 1;
        touched_cols.push_back(c);
      }
      col_segs[cu].push_back(cs);
    };

    for (const auto& s : rsegs) {
      const double x_min = (s.xa < s.xb) ? s.xa : s.xb;
      const double x_max = (s.xa < s.xb) ? s.xb : s.xa;

      if (x_max <= 0.0) {
        left_events.push_back(LeftEvent{s.ya, s.yb, s.dw, s.layer});
        continue;
      }
      if (x_min >= grid_w) continue;

      auto clamp_col = [](double val, int lo, int hi) noexcept -> int {
        if (!std::isfinite(val)) return lo;
        if (val <= static_cast<double>(lo)) return lo;
        if (val >= static_cast<double>(hi)) return hi;
        return static_cast<int>(val);
      };

      if (s.xa == s.xb) {
        int c = clamp_col(std::floor(s.xa * inv_dx), -1, ncol);
        if (c < 0) {
          left_events.push_back(LeftEvent{s.ya, s.yb, s.dw, s.layer});
        } else if (c < ncol) {
          const double cx0 = static_cast<double>(c) * dx;
          const double cx1 = cx0 + dx;
          const double xcl = std::min(cx1, std::max(cx0, s.xa));
          push_col(c, RowSeg{xcl, s.ya, xcl, s.yb, s.dw, s.layer});
        }
        continue;
      }

      // Fast single-column slanted path
      const int c0 = clamp_col(std::floor(x_min * inv_dx), -1, ncol);
      if (c0 >= 0 && c0 < ncol) {
        const double cx0 = static_cast<double>(c0) * dx;
        const double cx1 = cx0 + dx;
        if (x_max <= cx1) {
          const double xa_cl = std::min(cx1, std::max(cx0, s.xa));
          const double xb_cl = std::min(cx1, std::max(cx0, s.xb));
          push_col(c0, RowSeg{xa_cl, s.ya, xb_cl, s.yb, s.dw, s.layer});
          continue;
        }
      }

      // Multi-column exact split at vertical grid lines g * dx strictly in (x_min, x_max)
      int g_lo = clamp_col(std::floor(x_min * inv_dx) + 1.0, 0, ncol + 1);
      int g_hi = clamp_col(std::ceil(x_max * inv_dx) - 1.0, -1, ncol);
      while (g_lo <= ncol && static_cast<double>(g_lo) * dx <= x_min) ++g_lo;
      while (g_hi >= 0 && static_cast<double>(g_hi) * dx >= x_max) --g_hi;

      ts.clear();
      ts.push_back(0.0);
      const double inv_seg_dx = 1.0 / (s.xb - s.xa);
      for (int g = g_lo; g <= g_hi; ++g) {
        const double t = (static_cast<double>(g) * dx - s.xa) * inv_seg_dx;
        if (t > 0.0 && t < 1.0) ts.push_back(t);
      }
      ts.push_back(1.0);
      std::sort(ts.begin(), ts.end());

      const size_t nt = ts.size();
      x_pts.resize(nt);
      y_pts.resize(nt);
      x_pts[0] = s.xa;
      y_pts[0] = s.ya;
      x_pts[nt - 1U] = s.xb;
      y_pts[nt - 1U] = s.yb;
      const double seg_dx = s.xb - s.xa;
      const double seg_dy = s.yb - s.ya;
      for (size_t m = 1U; m + 1U < nt; ++m) {
        x_pts[m] = s.xa + ts[m] * seg_dx;
        y_pts[m] = s.ya + ts[m] * seg_dy;
      }

      for (size_t m = 0U; m + 1U < nt; ++m) {
        const double py0 = y_pts[m];
        const double py1 = y_pts[m + 1U];
        if (py1 <= py0) continue;
        const double px0 = x_pts[m];
        const double px1 = x_pts[m + 1U];
        const double pxm = 0.5 * (px0 + px1);
        if (pxm < 0.0) {
          left_events.push_back(LeftEvent{py0, py1, s.dw, s.layer});
        } else if (pxm < grid_w) {
          int c = static_cast<int>(std::floor(pxm * inv_dx));
          if (c < 0) c = 0;
          if (c >= ncol) c = ncol - 1;
          const double cx0 = static_cast<double>(c) * dx;
          const double cx1 = cx0 + dx;
          const double ax = std::min(cx1, std::max(cx0, px0));
          const double bx = std::min(cx1, std::max(cx0, px1));
          push_col(c, RowSeg{ax, py0, bx, py1, s.dw, s.layer});
        }
      }
    }

    // Initialize left-wall vertical winding profile W_L(0, y) at x = 0
    wall.clear();
    if (left_events.empty()) {
      wall.push_back(WallSlab{ry_bot, ry_top, 0, 0});
    } else {
      y_events.clear();
      y_events.reserve(2U + 2U * left_events.size());
      y_events.push_back(ry_bot);
      y_events.push_back(ry_top);
      for (const auto& le : left_events) {
        y_events.push_back(std::min(ry_top, std::max(ry_bot, le.ya)));
        y_events.push_back(std::min(ry_top, std::max(ry_bot, le.yb)));
      }
      std::sort(y_events.begin(), y_events.end());
      y_clean.clear();
      y_clean.push_back(ry_bot);
      for (double yv : y_events) {
        const double prev = y_clean.back();
        if (yv > prev) {
          const double ym = 0.5 * (prev + yv);
          if (ym > prev && ym < yv) y_clean.push_back(yv);
        }
      }
      if (y_clean.back() < ry_top) {
        if (y_clean.size() >= 2U) y_clean.back() = ry_top;
        else y_clean.push_back(ry_top);
      }

      const size_t ns = y_clean.size() - 1U;
      diff_dom.assign(ns + 1U, 0);
      diff_pa.assign(ns + 1U, 0);
      for (const auto& le : left_events) {
        const double ya_c = std::min(ry_top, std::max(ry_bot, le.ya));
        const double yb_c = std::min(ry_top, std::max(ry_bot, le.yb));
        if (yb_c <= ya_c) continue;
        const auto it_a = std::lower_bound(y_clean.begin(), y_clean.end(), ya_c);
        const auto it_b = std::lower_bound(y_clean.begin(), y_clean.end(), yb_c);
        size_t ia = static_cast<size_t>(it_a - y_clean.begin());
        size_t ib = static_cast<size_t>(it_b - y_clean.begin());
        if (ia > ns) ia = ns;
        if (ib > ns) ib = ns;
        while (ia > 0U && 0.5 * (y_clean[ia - 1U] + y_clean[ia]) > ya_c) --ia;
        while (ib > 0U && 0.5 * (y_clean[ib - 1U] + y_clean[ib]) > yb_c) --ib;
        if (ia < ib) {
          if (le.layer == 0) {
            diff_dom[ia] += le.dw;
            diff_dom[ib] -= le.dw;
          } else {
            diff_pa[ia] += le.dw;
            diff_pa[ib] -= le.dw;
          }
        }
      }
      int wd = 0, wp = 0;
      for (size_t s_i = 0U; s_i < ns; ++s_i) {
        wd += diff_dom[s_i];
        wp += diff_pa[s_i];
        const double sa = y_clean[s_i];
        const double sb = y_clean[s_i + 1U];
        if (!wall.empty() && wall.back().w_dom == wd && wall.back().w_pa == wp) {
          wall.back().yb = sb;
        } else {
          wall.push_back(WallSlab{sa, sb, wd, wp});
        }
      }
      if (wall.empty()) wall.push_back(WallSlab{ry_bot, ry_top, 0, 0});
    }

    // Sweep columns c = 0 .. ncol - 1 left-to-right
    for (int c = 0; c < ncol; ++c) {
      const size_t cu = static_cast<size_t>(c);
      const int64_t idx = row_off + static_cast<int64_t>(c);

      if (!col_touched[cu]) {
        // Zero edges inside cell (r, c): constant-wall or multi-slab horizontal fast path!
        if (wall.size() == 1U) {
          const double df = (wall[0].w_dom > 0) ? 1.0 : 0.0;
          const double pf = (wall[0].w_dom > 0 && wall[0].w_pa > 0) ? 1.0 : 0.0;
          if (dom_out != nullptr) dom_out[idx] = df;
          if (pa_out != nullptr)  pa_out[idx]  = compute_pa ? pf : 0.0;
        } else {
          double dh = 0.0, ph = 0.0;
          for (const auto& ws : wall) {
            const double h = ws.yb - ws.ya;
            if (ws.w_dom > 0) {
              dh += h;
              if (ws.w_pa > 0) ph += h;
            }
          }
          double df = dh * inv_dy;
          if (df < 0.0) df = 0.0;
          if (df > 1.0) df = 1.0;
          double pf = compute_pa ? (ph * inv_dy) : 0.0;
          if (pf < 0.0) pf = 0.0;
          if (pf > df)  pf = df;
          if (dom_out != nullptr) dom_out[idx] = df;
          if (pa_out != nullptr)  pa_out[idx]  = pf;
        }
        continue;
      }

      // Boundary cell: exact per-cell y-slab sweep with pairwise intersection splitting
      auto& segs = col_segs[cu];
      const int k = static_cast<int>(segs.size());
      if (k > 1) {
        std::sort(segs.begin(), segs.end(), [](const RowSeg& a, const RowSeg& b) {
          if (a.ya != b.ya) return a.ya < b.ya;
          return a.yb < b.yb;
        });
      }

      const double cx0 = static_cast<double>(c) * dx;
      const double cx1 = cx0 + dx;

      y_events.clear();
      y_events.reserve(2U + 2U * wall.size() + 2U * static_cast<size_t>(k));
      y_events.push_back(ry_bot);
      y_events.push_back(ry_top);
      for (const auto& ws : wall) {
        y_events.push_back(ws.ya);
        y_events.push_back(ws.yb);
      }
      for (int i = 0; i < k; ++i) {
        y_events.push_back(segs[static_cast<size_t>(i)].ya);
        y_events.push_back(segs[static_cast<size_t>(i)].yb);
      }

      // Pairwise exact intersections among y-overlapping segments inside this cell
      for (int i = 0; i < k; ++i) {
        const RowSeg& a = segs[static_cast<size_t>(i)];
        const double ax_min = (a.xa < a.xb) ? a.xa : a.xb;
        const double ax_max = (a.xa < a.xb) ? a.xb : a.xa;
        const double adx = a.xb - a.xa;
        const double ady = a.yb - a.ya;
        for (int j = i + 1; j < k; ++j) {
          const RowSeg& b = segs[static_cast<size_t>(j)];
          if (b.ya >= a.yb) break;
          if (b.yb <= a.ya) continue;
          const double bx_min = (b.xa < b.xb) ? b.xa : b.xb;
          const double bx_max = (b.xa < b.xb) ? b.xb : b.xa;
          if (bx_max < ax_min || bx_min > ax_max) continue;

          const double bdx = b.xb - b.xa;
          const double bdy = b.yb - b.ya;
          const double det = adx * bdy - ady * bdx;
          if (det == 0.0) continue;
          const double rx = b.xa - a.xa;
          const double ry = b.ya - a.ya;
          const double u = (rx * bdy - ry * bdx) / det;
          const double v = (rx * ady - ry * adx) / det;
          if (std::isfinite(u) && std::isfinite(v) &&
              u > 0.0 && u < 1.0 && v > 0.0 && v < 1.0) {
            const double yi = a.ya + u * ady;
            if (yi > ry_bot && yi < ry_top) {
              y_events.push_back(yi);
            }
          }
        }
      }

      std::sort(y_events.begin(), y_events.end());
      y_clean.clear();
      y_clean.push_back(ry_bot);
      for (double yv : y_events) {
        if (yv <= ry_bot || yv > ry_top) continue;
        const double prev = y_clean.back();
        if (yv > prev) {
          const double ym = 0.5 * (prev + yv);
          if (ym > prev && ym < yv) y_clean.push_back(yv);
        }
      }
      if (y_clean.back() < ry_top) {
        if (y_clean.size() >= 2U) y_clean.back() = ry_top;
        else y_clean.push_back(ry_top);
      }

      double dom_area = 0.0;
      double pa_area  = 0.0;
      next_wall.clear();
      active_idx.clear();
      int next_seg = 0;
      size_t w_ptr = 0U;
      const size_t nw = wall.size();
      const size_t ns = y_clean.size() - 1U;

      for (size_t s_i = 0U; s_i < ns; ++s_i) {
        const double ya = y_clean[s_i];
        const double yb = y_clean[s_i + 1U];
        const double h  = yb - ya;
        const double ym = 0.5 * (ya + yb);

        while (w_ptr + 1U < nw && wall[w_ptr].yb <= ym) ++w_ptr;
        int wd = wall[w_ptr].w_dom;
        int wp = wall[w_ptr].w_pa;

        while (next_seg < k && segs[static_cast<size_t>(next_seg)].ya < ym) {
          if (segs[static_cast<size_t>(next_seg)].yb > ym) {
            active_idx.push_back(next_seg);
          }
          ++next_seg;
        }

        // Compact active segments and evaluate exact x(ym)
        x_crossings.clear();
        size_t write_pos = 0U;
        for (size_t a_i = 0U; a_i < active_idx.size(); ++a_i) {
          const int si = active_idx[a_i];
          const RowSeg& sg = segs[static_cast<size_t>(si)];
          if (sg.yb <= ym) continue;
          active_idx[write_pos++] = si;
          const double t = (ym - sg.ya) / (sg.yb - sg.ya);
          double xm = sg.xa + t * (sg.xb - sg.xa);
          if (xm < cx0) xm = cx0;
          if (xm > cx1) xm = cx1;
          x_crossings.push_back(XCross{xm, sg.dw, sg.layer});
        }
        active_idx.resize(write_pos);

        const size_t nx = x_crossings.size();
        if (nx > 1U) {
          if (nx <= 16U) {
            for (size_t p = 1U; p < nx; ++p) {
              XCross key = x_crossings[p];
              size_t q = p;
              while (q > 0U && x_crossings[q - 1U].xm > key.xm) {
                x_crossings[q] = x_crossings[q - 1U];
                --q;
              }
              x_crossings[q] = key;
            }
          } else {
            std::sort(x_crossings.begin(), x_crossings.end(),
                      [](const XCross& a, const XCross& b) { return a.xm < b.xm; });
          }
        }

        double x_prev = cx0;
        for (size_t p = 0U; p < nx; ++p) {
          const XCross& xc = x_crossings[p];
          const double width = xc.xm - x_prev;
          if (width > 0.0 && wd > 0) {
            const double strip = h * width;
            dom_area += strip;
            if (wp > 0) pa_area += strip;
          }
          if (xc.layer == 0) wd += xc.dw; else wp += xc.dw;
          x_prev = xc.xm;
        }
        const double tail_w = cx1 - x_prev;
        if (tail_w > 0.0 && wd > 0) {
          const double strip = h * tail_w;
          dom_area += strip;
          if (wp > 0) pa_area += strip;
        }

        if (!next_wall.empty() &&
            next_wall.back().w_dom == wd &&
            next_wall.back().w_pa == wp) {
          next_wall.back().yb = yb;
        } else {
          next_wall.push_back(WallSlab{ya, yb, wd, wp});
        }
      }

      if (next_wall.empty()) {
        next_wall.push_back(WallSlab{ry_bot, ry_top, 0, 0});
      }
      wall.swap(next_wall);

      double df = dom_area * inv_cell_area;
      if (df < 0.0) df = 0.0;
      if (df > 1.0) df = 1.0;
      double pf = compute_pa ? (pa_area * inv_cell_area) : 0.0;
      if (pf < 0.0) pf = 0.0;
      if (pf > df)  pf = df;
      if (dom_out != nullptr) dom_out[idx] = df;
      if (pa_out != nullptr)  pa_out[idx]  = pf;
    }

    // Clear only touched column buckets for next row
    for (int tc : touched_cols) {
      const size_t tcu = static_cast<size_t>(tc);
      col_segs[tcu].clear();
      col_touched[tcu] = 0;
    }
  }
}

// Run one exact row-striped OpenMP pass over (dom_rings, pa_rings) producing exact
// union area fraction for domain and exact (union(domain) intersect union(PA)) fraction.
void run_exact_boolean_pass(const std::vector<SfcRingView>& dom_rings,
                            const std::vector<SfcRingView>& pa_rings,
                            int nrow,
                            int ncol,
                            double xmin,
                            double ymin,
                            double dx,
                            double dy,
                            int use_threads,
                            double* dom_out, // nullptr if already computed
                            double* pa_out) {
  const bool compute_pa = (pa_out != nullptr && !pa_rings.empty());

  // Build combined pointer list in canonical deterministic order: domain rings first, then PA rings.
  std::vector<const SfcRingView*> all_rings;
  all_rings.reserve(dom_rings.size() + (compute_pa ? pa_rings.size() : 0U));
  for (const auto& rv : dom_rings) {
    if (rv.active) all_rings.push_back(&rv);
  }
  if (compute_pa) {
    for (const auto& rv : pa_rings) {
      if (rv.active) all_rings.push_back(&rv);
    }
  }

  if (use_threads <= 1) {
    run_exact_boolean_stripe(all_rings, 0, nrow, nrow, ncol, xmin, ymin, dx, dy,
                             compute_pa, dom_out, pa_out);
    return;
  }

  fb::OmpExceptionGuard omp_err;
#ifdef _OPENMP
#pragma omp parallel num_threads(use_threads)
#endif
  {
    try {
      int tid = 0;
      int nth = 1;
#ifdef _OPENMP
      tid = omp_get_thread_num();
      nth = omp_get_num_threads();
#endif
      const int r_begin = (tid * nrow) / nth;
      const int r_end   = ((tid + 1) * nrow) / nth;
      if (r_begin < r_end) {
        run_exact_boolean_stripe(all_rings, r_begin, r_end, nrow, ncol, xmin, ymin, dx, dy,
                                 compute_pa, dom_out, pa_out);
      }
    } catch (...) {
      omp_err.capture();
    }
  }
  omp_err.rethrow_if_error();
}

} // namespace

// Exact pure-C++17 OpenMP polygon union & domain-intersect-PA cell area fraction engine.
// Operates directly on raw sf sfc geometry lists (zero sf::st_union, zero sf::st_intersection,
// zero sf::st_coordinates copy). Computes exact per-cell area fractions for union(domain) and
// union(domain) intersect union(PA_k) for each PA layer k, bit-identical across 1T == kT.
// [[Rcpp::export(rng = false)]]
List exact_pa_coverage_cpp(List dom_sfc,
                           List pa_sfc_list,
                           int nrow,
                           int ncol,
                           double xmin,
                           double ymax,
                           double dx,
                           double dy,
                           int n_threads = 1) {
  if (nrow <= 0 || ncol <= 0) {
    stop("`nrow` and `ncol` must be positive integers.");
  }
  if (!(dx > 0.0) || !(dy > 0.0)) {
    stop("`dx` and `dy` must be strictly positive.");
  }
  const std::size_t ncell_sz = fb::safe_mul_size(nrow, ncol, "exact_pa_coverage_cpp grid");
  if (ncell_sz > static_cast<std::size_t>(std::numeric_limits<R_xlen_t>::max())) {
    stop("Grid size exceeds R vector capacity.");
  }
  const int64_t ncell = static_cast<int64_t>(ncell_sz);
  const int n_pa = pa_sfc_list.size();

  NumericVector dom_frac(ncell, 0.0);
  List pa_frac_list(n_pa);
  for (int k = 0; k < n_pa; ++k) {
    pa_frac_list[k] = NumericVector(ncell, 0.0);
  }

  int use_threads = (n_threads > 1) ? n_threads : 1;
#ifdef _OPENMP
  if (use_threads > nrow) use_threads = nrow;
  if (use_threads < 1) use_threads = 1;
#else
  use_threads = 1;
#endif

  const double ymin   = ymax - static_cast<double>(nrow) * dy;
  const double grid_w = static_cast<double>(ncol) * dx;
  const double grid_h = static_cast<double>(nrow) * dy;
  const double inv_dy = 1.0 / dy;

  std::vector<std::vector<double>> owned_bufs;
  std::vector<SfcRingView> dom_rings;
  extract_sfc_rings(dom_sfc, 0, dom_rings, owned_bufs);

  bool dom_nonfinite = false;
  bool dom_self_intersect = false;
  const bool has_dom = preprocess_rings(dom_rings, nrow, xmin, ymin, grid_w, grid_h,
                                        inv_dy, use_threads, dom_nonfinite, dom_self_intersect);
  if (dom_nonfinite) {
    stop("`domain_poly` contains non-finite vertex coordinates.");
  }
  if (dom_self_intersect) {
    stop("`domain_poly` contains a self-intersecting ring; set `make_valid = TRUE` or repair with `sf::st_make_valid()` first.");
  }
  if (!has_dom) {
    return List::create(Named("dom_frac") = dom_frac,
                        Named("pa_frac_list") = pa_frac_list);
  }

  if (n_pa == 0) {
    std::vector<SfcRingView> empty_pa;
    run_exact_boolean_pass(dom_rings, empty_pa, nrow, ncol, xmin, ymin, dx, dy,
                           use_threads, REAL(dom_frac), nullptr);
    return List::create(Named("dom_frac") = dom_frac,
                        Named("pa_frac_list") = pa_frac_list);
  }

  for (int k = 0; k < n_pa; ++k) {
    std::vector<std::vector<double>> pa_owned;
    std::vector<SfcRingView> pa_rings;
    SEXP pa_el = pa_sfc_list[k];
    if (Rf_isNewList(pa_el)) {
      extract_sfc_rings(as<List>(pa_el), 1, pa_rings, pa_owned);
    }
    bool pa_nonfinite = false;
    bool pa_self_intersect = false;
    const bool has_pa = preprocess_rings(pa_rings, nrow, xmin, ymin, grid_w, grid_h,
                                         inv_dy, use_threads, pa_nonfinite, pa_self_intersect);
    if (pa_nonfinite) {
      stop("`pa_polys` contains non-finite vertex coordinates.");
    }
    if (pa_self_intersect) {
      stop("`pa_polys` contains a self-intersecting ring; set `make_valid = TRUE` or repair with `sf::st_make_valid()` first.");
    }

    NumericVector pa_vec = pa_frac_list[k];
    double* dom_ptr = (k == 0) ? REAL(dom_frac) : nullptr;
    if (has_pa) {
      run_exact_boolean_pass(dom_rings, pa_rings, nrow, ncol, xmin, ymin, dx, dy,
                             use_threads, dom_ptr, REAL(pa_vec));
    } else if (k == 0) {
      std::vector<SfcRingView> empty_pa;
      run_exact_boolean_pass(dom_rings, empty_pa, nrow, ncol, xmin, ymin, dx, dy,
                             use_threads, dom_ptr, nullptr);
    }
  }

  return List::create(Named("dom_frac") = dom_frac,
                      Named("pa_frac_list") = pa_frac_list);
}
