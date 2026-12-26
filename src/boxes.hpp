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
  explicit BoxTree(std::vector<BBox> boxes, int leaf = 4) : b(std::move(boxes)), item(b.size()) {
    std::iota(item.begin(), item.end(), 0); if (b.empty()) return; if ((int)b.size() <= leaf) { BBox q; for (auto &x : b) q.add(x); n.push_back({q, 0, (int)b.size(), -1}); return; } std::vector<V3> mid(b.size()); for (size_t i = 0; i < b.size(); i++) mid[i] = (b[i].lo + b[i].hi) * 0.5; n.reserve(b.size()); n.push_back({BBox(), 0, (int)b.size(), -1});
    for (size_t i = 0; i < n.size(); i++) { BBox q, c; const int lo = n[i].lo, hi = n[i].hi; for (int k = lo; k < hi; k++) { q.add(b[item[k]]); c.add(mid[item[k]]); } n[i].box = q; if (hi - lo <= leaf) continue;
      int ax = 0; for (int k = 1; k < 3; k++) if (c.hi[k] - c.lo[k] > c.hi[ax] - c.lo[ax]) ax = k;
      if (!(c.hi[ax] > c.lo[ax])) continue; const double at = 0.5 * (c.lo[ax] + c.hi[ax]); int m = (int)(std::partition(item.begin() + lo, item.begin() + hi, [&](int x) { return mid[x][ax] < at; }) - item.begin());
      if (std::min(m - lo, hi - m) < (hi - lo) / 8 + 1) { m = (lo + hi) / 2; std::nth_element(item.begin() + lo, item.begin() + m, item.begin() + hi, [&](int x, int y) { const double p = mid[x][ax], r = mid[y][ax]; return p < r || (p == r && x < y); }); }      // halves of the space are cheaper than halves of the number, unless uneven
      n[i].kid = (int)n.size(); n.push_back({BBox(), lo, m, -1}); n.push_back({BBox(), m, hi, -1}); } }
  template <class F, class G> void walk(const F &hit, const G &f) const {      // hit(box): go on inside this box?
    if (n.empty()) return; int st[128], k = 0; st[k++] = 0; while (k) { const Node &q = n[st[--k]]; if (!hit(q.box)) continue; if (q.kid >= 0) { st[k++] = q.kid + 1; st[k++] = q.kid; continue; } for (int i = q.lo; i < q.hi; i++) if (hit(b[item[i]])) f(item[i]); } }
  // all pairs of items i < j whose boxes overlap
  template <class F> void pairs(const F &f) const {
    if (n.empty()) return; std::vector<std::pair<int, int>> st{{0, 0}}; while (!st.empty()) { const auto t = st.back(); st.pop_back(); const Node &p = n[t.first], &q = n[t.second]; const bool same = t.first == t.second; if (!same && !p.box.hits(q.box)) continue;
      if (same && p.kid >= 0) { st.push_back({p.kid, p.kid}); st.push_back({p.kid + 1, p.kid + 1}); st.push_back({p.kid, p.kid + 1}); continue; }
      if (p.kid >= 0 && (q.kid < 0 || p.hi - p.lo >= q.hi - q.lo)) { st.push_back({p.kid, t.second}); st.push_back({p.kid + 1, t.second}); continue; }
      if (q.kid >= 0) { st.push_back({t.first, q.kid}); st.push_back({t.first, q.kid + 1}); continue; }
      for (int i = p.lo; i < p.hi; i++) for (int j = same ? i + 1 : q.lo; j < q.hi; j++) if (b[item[i]].hits(b[item[j]])) f(std::min(item[i], item[j]), std::max(item[i], item[j])); } }
  std::vector<int> hits(const BBox &q) const { std::vector<int> r; walk([&](const BBox &x) { return x.hits(q); }, [&](int i) { r.push_back(i); }); std::sort(r.begin(), r.end()); return r; }      // in the order of the items: results do not depend on the tree
  bool touches(const BBox &q) const { int st[128], k = 0; if (!n.empty()) st[k++] = 0; while (k) { const Node &p = n[st[--k]]; if (!p.box.hits(q)) continue; if (p.kid >= 0) { st[k++] = p.kid + 1; st[k++] = p.kid; continue; } for (int i = p.lo; i < p.hi; i++) if (b[item[i]].hits(q)) return true; } return false; }      // is there any?
  std::vector<int> at(const V3 &p) const { BBox q; q.add(p); return hits(q); }
};
}  // namespace sc
