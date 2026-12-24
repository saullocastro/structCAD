// Tree of axis-aligned boxes: which boxes overlap a given one.
#pragma once
#include <functional>
#include <numeric>
#include "core.hpp"
namespace sc {
struct BoxTree {
  struct Node { BBox box; int lo, hi, kid; };              // items lo..hi of `item`; children kid and kid + 1, or -1
  std::vector<BBox> b; std::vector<int> item; std::vector<Node> n;
  BoxTree() {}
  explicit BoxTree(std::vector<BBox> boxes) : b(std::move(boxes)), item(b.size()) {
    std::iota(item.begin(), item.end(), 0); if (b.empty()) return; n.push_back({BBox(), 0, (int)b.size(), -1});
    for (size_t i = 0; i < n.size(); i++) { BBox q, c; const int lo = n[i].lo, hi = n[i].hi; for (int k = lo; k < hi; k++) { const BBox &x = b[item[k]]; q.add(x); c.add((x.lo + x.hi) * 0.5); } n[i].box = q; if (hi - lo <= 4) continue;
      int ax = 0; for (int k = 1; k < 3; k++) if (c.hi[k] - c.lo[k] > c.hi[ax] - c.lo[ax]) ax = k;
      if (!(c.hi[ax] > c.lo[ax])) continue; const int mid = (lo + hi) / 2; std::nth_element(item.begin() + lo, item.begin() + mid, item.begin() + hi, [&](int x, int y) { const double p = b[x].lo[ax] + b[x].hi[ax], r = b[y].lo[ax] + b[y].hi[ax]; return p < r || (p == r && x < y); });
      n[i].kid = (int)n.size(); n.push_back({BBox(), lo, mid, -1}); n.push_back({BBox(), mid, hi, -1}); } }
  template <class F> void walk(const F &hit, const std::function<void(int)> &f) const {      // hit(box): go on inside this box?
    if (n.empty()) return; int st[128], k = 0; st[k++] = 0; while (k) { const Node &q = n[st[--k]]; if (!hit(q.box)) continue; if (q.kid >= 0) { st[k++] = q.kid + 1; st[k++] = q.kid; continue; } for (int i = q.lo; i < q.hi; i++) if (hit(b[item[i]])) f(item[i]); } }
  std::vector<int> hits(const BBox &q) const { std::vector<int> r; walk([&](const BBox &x) { return x.hits(q); }, [&](int i) { r.push_back(i); }); std::sort(r.begin(), r.end()); return r; }      // in the order of the items: results do not depend on the tree
  std::vector<int> at(const V3 &p) const { BBox q; q.add(p); return hits(q); }
};
}  // namespace sc
