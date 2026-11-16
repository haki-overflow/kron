#include "kron/network.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace kron {

std::array<cplx, 4> branch_admittances(const Case& c, int k) {
  const double pi = 3.14159265358979323846;
  cplx y = 1.0 / cplx(c.r[k], c.x[k]);
  cplx bc(0.0, c.b[k] / 2.0);
  double a = c.tap[k] > 0 ? c.tap[k] : 1.0;
  cplx t = std::polar(a, c.shift_deg[k] * pi / 180.0);
  return {(y + bc) / (a * a), y + bc, -y / std::conj(t), -y / t};
}

Ybus build_ybus(const Case& c) {
  Ybus Y;
  const int n = Y.n = c.n_bus;
  std::vector<std::pair<int, int>> ij;
  ij.reserve(n + 2 * c.n_branch);
  for (int i = 0; i < n; ++i) ij.emplace_back(i, i);
  for (int k = 0; k < c.n_branch; ++k)
    if (c.on[k] && c.from[k] != c.to[k]) {
      ij.emplace_back(c.from[k], c.to[k]);
      ij.emplace_back(c.to[k], c.from[k]);
    }
  std::sort(ij.begin(), ij.end());
  ij.erase(std::unique(ij.begin(), ij.end()), ij.end());
  Y.ptr.assign(n + 1, 0);
  Y.idx.resize(ij.size());
  for (size_t e = 0; e < ij.size(); ++e) {
    ++Y.ptr[ij[e].first + 1];
    Y.idx[e] = ij[e].second;
  }
  for (int i = 0; i < n; ++i) Y.ptr[i + 1] += Y.ptr[i];
  Y.val.assign(ij.size(), cplx(0.0, 0.0));
  auto at = [&](int i, int j) {
    auto first = Y.idx.begin() + Y.ptr[i], last = Y.idx.begin() + Y.ptr[i + 1];
    return static_cast<int>(std::lower_bound(first, last, j) - Y.idx.begin());
  };
  Y.diag.resize(n);
  for (int i = 0; i < n; ++i) {
    Y.diag[i] = at(i, i);
    Y.val[Y.diag[i]] = cplx(c.gs[i], c.bs[i]);
  }
  Y.y4.assign(c.n_branch, {cplx(), cplx(), cplx(), cplx()});
  Y.pos.assign(c.n_branch, {-1, -1, -1, -1});
  for (int k = 0; k < c.n_branch; ++k) {
    if (!c.on[k]) continue;
    int f = c.from[k], t = c.to[k];
    Y.y4[k] = branch_admittances(c, k);
    Y.pos[k] = {at(f, f), at(t, t), at(f, t), at(t, f)};
    for (int q = 0; q < 4; ++q) Y.val[Y.pos[k][q]] += Y.y4[k][q];
  }
  return Y;
}

JacPattern build_jacobian_pattern(const Case& c, const Ybus& Y, bool every_bus) {
  JacPattern J;
  const int n = c.n_bus;
  J.pa.assign(n, -1);
  J.pm.assign(n, -1);
  for (int i = 0; i < n; ++i)
    if (every_bus || c.type[i] != BusType::Slack) {
      J.pa[i] = static_cast<int>(J.ang.size());
      J.ang.push_back(i);
    }
  J.na = static_cast<int>(J.ang.size());
  for (int i = 0; i < n; ++i)
    if (every_bus || c.type[i] == BusType::PQ) {
      J.pm[i] = J.na + static_cast<int>(J.mag.size());
      J.mag.push_back(i);
    }
  J.N = J.na + static_cast<int>(J.mag.size());

  struct Entry { int col, row, e, block; };
  std::vector<Entry> ents;
  ents.reserve(4 * Y.idx.size());
  for (int i = 0; i < n; ++i)
    for (int e = Y.ptr[i]; e < Y.ptr[i + 1]; ++e) {
      int k = Y.idx[e];
      const int rows[4] = {J.pa[i], J.pa[i], J.pm[i], J.pm[i]};
      const int cols[4] = {J.pa[k], J.pm[k], J.pa[k], J.pm[k]};
      for (int b = 0; b < 4; ++b)
        if (rows[b] >= 0 && cols[b] >= 0) ents.push_back({cols[b], rows[b], e, b});
    }
  std::sort(ents.begin(), ents.end(), [](const Entry& a, const Entry& b) {
    return a.col != b.col ? a.col < b.col : a.row < b.row;
  });
  const int nnz = static_cast<int>(ents.size());
  J.Ap.assign(J.N + 1, 0);
  J.Ai.resize(nnz);
  J.col_of.resize(nnz);
  J.map.assign(Y.idx.size(), {-1, -1, -1, -1});
  J.diag.assign(J.N, -1);
  std::vector<int> rcount(J.N + 1, 0);
  for (int p = 0; p < nnz; ++p) {
    const Entry& x = ents[p];
    ++J.Ap[x.col + 1];
    J.Ai[p] = x.row;
    J.col_of[p] = x.col;
    J.map[x.e][x.block] = p;
    if (x.row == x.col) J.diag[x.row] = p;
    ++rcount[x.row + 1];
  }
  for (int j = 0; j < J.N; ++j) J.Ap[j + 1] += J.Ap[j];
  J.rptr.assign(J.N + 1, 0);
  for (int r = 0; r < J.N; ++r) J.rptr[r + 1] = J.rptr[r] + rcount[r + 1];
  J.rpos.resize(nnz);
  std::vector<int> fill(J.rptr.begin(), J.rptr.end() - 1);
  for (int p = 0; p < nnz; ++p) J.rpos[fill[J.Ai[p]]++] = p;
  return J;
}

CutSets find_cut_sets(const Case& c) {
  // Tarjan's bridges on depth-first searches from the slack buses (iterative). A bridge's far
  // side is the subtree below it: the buses first reached after it, a contiguous run of the
  // order of discovery.
  const int n = c.n_bus;
  std::vector<int> head(n + 1, 0);
  for (int k = 0; k < c.n_branch; ++k)
    if (c.on[k]) ++head[c.from[k] + 1], ++head[c.to[k] + 1];
  for (int i = 0; i < n; ++i) head[i + 1] += head[i];
  std::vector<int> nb(head[n]), ne(head[n]), fill(head.begin(), head.end() - 1);
  for (int k = 0; k < c.n_branch; ++k)
    if (c.on[k]) {
      nb[fill[c.from[k]]] = c.to[k];   ne[fill[c.from[k]]++] = k;
      nb[fill[c.to[k]]] = c.from[k];   ne[fill[c.to[k]]++] = k;
    }
  std::vector<int> tin(n, -1), low(n, 0), tout(n, 0), order, next(head.begin(), head.end() - 1);
  order.reserve(n);
  struct Frame { int u, edge; };
  std::vector<Frame> stack;
  std::vector<std::pair<int, int>> bridges;          // (branch, bus on the far side)
  for (int root = 0; root < n; ++root) {
    if (c.type[root] != BusType::Slack || tin[root] >= 0) continue;
    tin[root] = low[root] = static_cast<int>(order.size());
    order.push_back(root);
    stack.push_back({root, -1});
    while (!stack.empty()) {
      int u = stack.back().u, pe = stack.back().edge;
      if (next[u] < head[u + 1]) {
        int v = nb[next[u]], e = ne[next[u]];
        ++next[u];
        if (e == pe) continue;
        if (tin[v] < 0) {
          tin[v] = low[v] = static_cast<int>(order.size());
          order.push_back(v);
          stack.push_back({v, e});
        } else {
          low[u] = std::min(low[u], tin[v]);
        }
      } else {
        stack.pop_back();
        tout[u] = static_cast<int>(order.size());
        if (!stack.empty()) {
          int p = stack.back().u;
          low[p] = std::min(low[p], low[u]);
          if (low[u] > tin[p]) bridges.emplace_back(pe, u);
        }
      }
    }
  }
  std::vector<int> slack_before(order.size() + 1, 0);
  for (size_t q = 0; q < order.size(); ++q)
    slack_before[q + 1] = slack_before[q] + (c.type[order[q]] == BusType::Slack ? 1 : 0);
  std::vector<std::vector<int>> cut(c.n_branch);
  for (const auto& br : bridges) {
    int u = br.second;
    if (slack_before[tout[u]] - slack_before[tin[u]] > 0) continue;   // a slack on the far side
    cut[br.first].assign(order.begin() + tin[u], order.begin() + tout[u]);
    std::sort(cut[br.first].begin(), cut[br.first].end());
  }
  CutSets S;
  S.ptr.assign(c.n_branch + 1, 0);
  for (int k = 0; k < c.n_branch; ++k) {
    S.ptr[k + 1] = S.ptr[k] + static_cast<int>(cut[k].size());
    S.bus.insert(S.bus.end(), cut[k].begin(), cut[k].end());
  }
  return S;
}

}  // namespace kron
