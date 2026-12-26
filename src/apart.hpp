// Small surroundings of an operation on a large solid (apart.cpp).
#pragma once
#include "build.hpp"
namespace sc {
struct Apart {
  Model &m; Body small; double size = 0;                     // the solid without what is far from the operation; diagonal of the whole one
  explicit Apart(Model &m_) : m(m_) {}
  bool take(const Body &a, BBox near);                       // false: there is not enough to take off. near: a box around everything that the operation changes or reads
  bool back(Body &r);                                  // puts what was taken off to the result of the operation on `small`; false: it is not clear where
  void remember(); bool inside(const Body &r, const BBox &near) const;      // after remember(): are all new edges of the result in the box?
  bool within(const Body &r, const BBox &near) const;        // the stricter test for operations that try several ways: nothing at all has changed outside of the box, and the size, which gives the tolerances, is that of the whole solid within 1 %
  void ordered(const Body &a, const Body &q, Body &r) const; // the faces of r = back() of q in the order of a, and of q where a has none, as an operation leaves them that replaces faces in their place
  void renumber(std::map<int, int> &face) const { for (auto &l : lids) face[l.was] = l.is; }      // faces of the solid that have another number in `small`
 private:
  struct Lid { int was, is; std::vector<int> loops; /* of `was`, taken off */ }; std::vector<Lid> lids; std::vector<FaceUse> off; std::set<int> known, corners; std::map<int, int> piece;      // of a face of the result, and its number with the outlines that came back
};
// takes off what is far from the edges: the box is 8 sizes wider than the edges and all that go on smoothly from them; null if there is not enough to take off
std::unique_ptr<Apart> part_near(Model &m, const Body &b, const std::vector<int> &edges, double size, BBox &near);
// Blends of a few edges of a large part: made on the part without what is far from them. `run` gets the solid and new numbers of faces. If anything is unusual, all goes the long way
template <class F> Body nearby(Model &m, const Body &b, const std::vector<int> &edges, double size, F run) {
  if (b.solids.size() == 1 && b.solids[0].shells.size() == 1 && b.solids[0].shells[0].size() >= 24) {
    BBox q; const std::unique_ptr<Apart> A = part_near(m, b, edges, size, q);
    if (A) try { std::map<int, int> face; A->renumber(face); Body r = run(A->small, face); if (A->inside(r, q) && A->back(r)) return r; } catch (const std::invalid_argument &) {} catch (const std::runtime_error &) {} }
  return run(b, std::map<int, int>()); }
}  // namespace sc
