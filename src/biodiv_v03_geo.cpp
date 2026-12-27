#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <vector>

using namespace Rcpp;

namespace fb3g {

// Reusable 8-neighbour binary-heap Dijkstra on a resistance grid (64-bit safe indexing!)
static void run_dijkstra_grid(const double* res, int H, int W,
                              const double* dx_row_m, double dy_m,
                              const std::vector<int>& sources,
                              std::vector<double>& dist,
                              std::vector<int64_t>* parent_opt) {
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  const double INF = std::numeric_limits<double>::infinity();
  dist.assign(N, INF);
  if (parent_opt) parent_opt->assign(N, -1);

  using Node = std::pair<double, int64_t>;
  std::priority_queue<Node, std::vector<Node>, std::greater<Node>> pq;
  for (int s : sources) {
    if (s < 0 || static_cast<size_t>(s) >= N) continue;
    double rs = res[static_cast<size_t>(s)];
    if (!std::isfinite(rs) || rs <= 0.0) continue;
    if (dist[static_cast<size_t>(s)] > 0.0) {
      dist[static_cast<size_t>(s)] = 0.0;
      pq.push({0.0, static_cast<int64_t>(s)});
    }
  }

  static constexpr int dr[8] = {-1, -1, -1,  0, 0,  1, 1, 1};
  static constexpr int dc[8] = {-1,  0,  1, -1, 1, -1, 0, 1};
  const int64_t W64 = static_cast<int64_t>(W);

  while (!pq.empty()) {
    auto [d_u, u] = pq.top();
    pq.pop();
    if (d_u > dist[static_cast<size_t>(u)]) continue;
    int64_t r = u / W64;
    int64_t c = u - r * W64;
    double ru = res[static_cast<size_t>(u)];

    for (int k = 0; k < 8; ++k) {
      int64_t nr = r + dr[k];
      int64_t nc = c + dc[k];
      if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
      int64_t v = nr * W64 + nc;
      double rv = res[static_cast<size_t>(v)];
      if (!std::isfinite(rv) || rv <= 0.0) continue;
      double dx_m = 0.5 * (dx_row_m[r] + dx_row_m[nr]);
      double step_m = (dr[k] == 0) ? dx_m :
                      (dc[k] == 0) ? dy_m :
                                     std::hypot(dx_m, dy_m);
      double nd = d_u + 0.5 * (ru + rv) * step_m;
      if (nd < dist[static_cast<size_t>(v)]) {
        dist[static_cast<size_t>(v)] = nd;
        if (parent_opt) (*parent_opt)[static_cast<size_t>(v)] = u;
        pq.push({nd, v});
      }
    }
  }
}

} // namespace fb3g

// 3. C++17 Binary-Heap 8-Neighbour Dijkstra Cumulative Cost & Least-Cost Corridor
// [[Rcpp::export(rng = false)]]
List dijkstra_corridor_cpp(NumericVector res_grid,
                           int H, int W,
                           NumericVector dx_row_m,
                           double dy_m,
                           IntegerVector src_cells_1based,
                           IntegerVector dst_cells_1based) {
  if (H <= 0 || W <= 0) stop("`H` and `W` must be positive.");
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  if (static_cast<size_t>(res_grid.size()) != N) stop("`res_grid` length must equal H * W.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  if (!std::isfinite(dy_m) || dy_m <= 0.0) stop("`dy_m` must be strictly positive and finite.");
  const double* res = REAL(res_grid);
  const double* dxr = REAL(dx_row_m);

  std::vector<int> src(static_cast<size_t>(src_cells_1based.size()));
  for (int i = 0; i < src_cells_1based.size(); ++i) {
    int c = src_cells_1based[i];
    if (c == NA_INTEGER || c < 1 || static_cast<size_t>(c) > N) stop("`src_cells_1based` out of bounds.");
    src[static_cast<size_t>(i)] = c - 1;
  }

  std::vector<double> d_src;
  std::vector<int64_t> parent;
  fb3g::run_dijkstra_grid(res, H, W, dxr, dy_m, src, d_src, &parent);

  NumericVector cost_src(static_cast<R_xlen_t>(N), NA_REAL);
  double* csp = REAL(cost_src);
  for (size_t i = 0; i < N; ++i) if (std::isfinite(d_src[i])) csp[i] = d_src[i];

  if (dst_cells_1based.size() == 0) {
    return List::create(_["cost_src"] = cost_src);
  }

  std::vector<int> dst(static_cast<size_t>(dst_cells_1based.size()));
  for (int i = 0; i < dst_cells_1based.size(); ++i) {
    int c = dst_cells_1based[i];
    if (c == NA_INTEGER || c < 1 || static_cast<size_t>(c) > N) stop("`dst_cells_1based` out of bounds.");
    dst[static_cast<size_t>(i)] = c - 1;
  }

  // Find optimal target cell & trace exact Least-Cost Path (LCP)
  double best_lcp = std::numeric_limits<double>::infinity();
  int64_t best_target = -1;
  for (int t : dst) {
    if (t >= 0 && static_cast<size_t>(t) < N && d_src[static_cast<size_t>(t)] < best_lcp) {
      best_lcp = d_src[static_cast<size_t>(t)];
      best_target = static_cast<int64_t>(t);
    }
  }

  std::vector<int> lcp_path;
  if (best_target >= 0) {
    int64_t cur = best_target;
    while (cur >= 0) {
      lcp_path.push_back(static_cast<int>(cur + 1));
      cur = parent[static_cast<size_t>(cur)];
    }
    std::reverse(lcp_path.begin(), lcp_path.end());
  }

  // Second Dijkstra from dst to build exact additive corridor surface (cost_src + cost_dst - lcp_cost)
  std::vector<double> d_dst;
  fb3g::run_dijkstra_grid(res, H, W, dxr, dy_m, dst, d_dst, nullptr);
  NumericVector cost_dst(static_cast<R_xlen_t>(N), NA_REAL);
  NumericVector corridor(static_cast<R_xlen_t>(N), NA_REAL);
  double* cdp = REAL(cost_dst);
  double* cop = REAL(corridor);
  for (size_t i = 0; i < N; ++i) {
    if (std::isfinite(d_dst[i])) cdp[i] = d_dst[i];
    if (std::isfinite(d_src[i]) && std::isfinite(d_dst[i]) && std::isfinite(best_lcp)) {
      cop[i] = std::max(0.0, d_src[i] + d_dst[i] - best_lcp);
    }
  }

  return List::create(
    _["cost_src"]  = cost_src,
    _["cost_dst"]  = cost_dst,
    _["corridor"]  = corridor,
    _["lcp_cost"]  = std::isfinite(best_lcp) ? best_lcp : NA_REAL,
    _["lcp_cells"] = wrap(lcp_path)
  );
}
