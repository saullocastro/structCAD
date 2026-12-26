// Small surroundings of an operation on a large solid (apart.cpp).
#pragma once
#include "build.hpp"
namespace sc {
struct Apart {
  Model &m; Body small; double size = 0;                     // the solid without what is far from the operation; diagonal of the whole one
  explicit Apart(Model &m_) : m(m_) {}
  bool take(const Body &a, BBox near);                       // false: there is not enough to take off. near: a box around everything that the operation changes or reads
  bool back(Body &r) const;                                  // puts what was taken off to the result of the operation on `small`; false: it is not clear where
  void remember(); bool inside(const Body &r, const BBox &near) const;      // after remember(): are all new edges of the result in the box?
  void renumber(std::map<int, int> &face) const { for (auto &l : lids) face[l.was] = l.is; }      // faces of the solid that have another number in `small`
 private:
  struct Lid { int was, is; std::vector<int> loops; /* of `was`, taken off */ }; std::vector<Lid> lids; std::vector<FaceUse> off; std::set<int> known, corners;
};
// Blends of a few edges of a large part: made on the part without what is far from them. `run` gets the solid and new numbers of faces. If anything is unusual, all goes the long way
template <class F> Body nearby(Model &m, const Body &b, const std::vector<int> &edges, double size, F run) {
  if (b.solids.size() == 1 && b.solids[0].shells.size() == 1 && b.solids[0].shells[0].size() >= 24) {
    auto around = [&](const std::vector<int> &l) { BBox q; for (int e : l) { BBox x = m.E[e].box; x.grow(m.E[e].sag); q.add(x); } q.grow(8 * size); return q; }; BBox q = around(edges); std::unique_ptr<Apart> A(new Apart(m)); bool ok = A->take(b, q);
    // the edges that go on smoothly belong to the same parts, but can reach farther
    if (ok) { const BBox w = around(smooth_chain(m, A->small, edges)); BBox u = q; u.add(w); if (u.diag() > q.diag()) { q = u; A.reset(new Apart(m)); ok = A->take(b, q); } }
    if (ok) try { A->remember(); std::map<int, int> face; A->renumber(face); Body r = run(A->small, face); if (A->inside(r, q) && A->back(r)) return r; } catch (const std::invalid_argument &) {} catch (const std::runtime_error &) {} }
  return run(b, std::map<int, int>()); }
}  // namespace sc
