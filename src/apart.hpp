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
 private:
  struct Lid { int was, is; std::vector<std::vector<HE>> loops; }; std::vector<Lid> lids; std::vector<FaceUse> off; std::set<int> known;
};
}  // namespace sc
