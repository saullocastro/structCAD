  // ------------------------------------------------------------ faces that touch inside both, in a point or along a line
  // A ball or a cylinder that is tangent to a plane, for example, where the solid has no vertex or edge. The two triangulations would cut through each other at any size. From the
  // triangles that the tetrahedra could not keep, Newton's method finds where the tangents of one surface lie in the tangent plane of the point opposite; if the surfaces meet there
  // within the tolerance of the model, both faces get the point as a node. It belongs to the face with the smaller number, whose nodes are placed first.
  // Where both surfaces curve to the same side, the chords next to the point are higher than the gap. So it gets a ring of twelve triangles in each face, with corners opposite to
  // each other; farther out, at the distance d, the triangles are smaller than about d / 2, and the gap grows with d^2.
  // Along a line of contact the points are followed in both directions, up to an edge of one of the faces, which gets a node there. Both faces keep the segments between them.
  struct Spot { V3 x; int dim, id; V2 a; };      // in the face, or on the edge (a.u: fraction), or a vertex
  struct Contact { int f, g; std::vector<Spot> p; double h; std::vector<V2> rf, rg; std::vector<int> node, nf, ng; }; std::vector<Contact> *contacts = nullptr;
  // the nearest point to c on f where the surfaces are tangent; way: direction in which they stay so, or zero
  bool tangent(int f, int g, V2 &c, double size, V3 &x, V3 &y, V2 &d, V3 &way) const {
    const auto &S = m.ev().surf(m.F[f].surf), &G = m.ev().surf(m.F[g].surf); V3 su, sv, a, b; way = V3();
    auto off = [&](const V2 &p, V3 &su, V3 &sv) { S.d1(p.u, p.v, x, su, sv); d = project(G, x); y = G.eval<double>(d.u, d.v); const V3 n = G.normal(d.u, d.v); return V2{dot(n, su), dot(n, sv)}; };
    for (int it = 0; it < 30; it++) { const V2 r = off(c, su, sv); const double lu = norm(su), lv = norm(sv); if (!(lu > 0 && lv > 0)) return false; const V3 X = x; const double e = 1e-4 * size;
      const V2 ru = off({c.u + e / lu, c.v}, a, b), rv = off({c.u, c.v + e / lv}, a, b);      // Jacobian for steps of the length one on the surface, rows without the lengths of the tangents
      const double J[2][2] = {{(ru.u - r.u) / (e * lu), (rv.u - r.u) / (e * lu)}, {(ru.v - r.v) / (e * lv), (rv.v - r.v) / (e * lv)}}, R[2] = {r.u / lu, r.v / lv}; const double A = J[0][0] * J[0][0] + J[1][0] * J[1][0], B = J[0][0] * J[0][1] + J[1][0] * J[1][1], C = J[0][1] * J[0][1] + J[1][1] * J[1][1], P = J[0][0] * R[0] + J[1][0] * R[1], Q = J[0][1] * R[0] + J[1][1] * R[1], k = 1e-10 * (A + C), D = (A + k) * (C + k) - B * B;
      if (!(D > 0)) return false; double p = -((C + k) * P - B * Q) / D, w = -((A + k) * Q - B * P) / D; const double z = std::hypot(p, w); if (z > size) p *= size / z, w *= size / z; c.u += p / lu; c.v += w / lv;
      if (z < 1e-11 * size || z < 1e-13 * norm(X)) { const double low = 0.5 * (A + C - std::hypot(A - C, 2 * B)); if (low < 1e-6 * (A + C)) way = unit(A > C ? su * (-B / lu) + sv * (A / lv) : su * (C / lu) + sv * (-B / lv)); off(c, su, sv); return true; } }
    return false; }
  // a contact of the faces f < g near x, in triangles of the size d: 1 a new one, 0 a known one, -1 none
  int meets(int f, int g, const V3 &p, double d, double tol, bool point = false) {
    for (int z : {f, g}) if (slaves.count(z) || mapped.count(z) || fixed.count(z)) return 0; if (cusp(f, g)) return 0;
    auto near = [&](const V3 &x, double r) { for (auto &k : *contacts) if (k.f == f && k.g == g) for (size_t i = 0; i < k.p.size(); i++) { const V3 a = k.p[i].x, l = k.p[std::min(i + 1, k.p.size() - 1)].x - a; const double t = dot(l, l) > 0 ? std::min(1.0, std::max(0.0, dot(x - a, l) / dot(l, l))) : 0; if (norm(x - a - l * t) < r) return true; } return false; };
    if (near(p, d)) return 0; const auto &S = m.ev().surf(m.F[f].surf), &G = m.ev().surf(m.F[g].surf); V2 c = project(S, p), e; V3 x, y, way; x = S.eval<double>(c.u, c.v); if (norm(x - p) > 3 * d) return 0; e = project(G, x); if (norm(G.eval<double>(e.u, e.v) - x) > 3 * d) return 0;
    if (!tangent(f, g, c, d, x, y, e, way) || norm(x - y) > tol || norm(x - p) > 5 * d || m.locate(f, x, c, tol) != 1 || m.locate(g, y, e, tol) != 1) return -1; if (near(x, 0.5 * d) || (point && norm(way) > 0)) return 0;
    Contact k{f, g, {{x, 2, f, c}}, d, {}, {}, {}, {}, {}}; if (norm(way) > 0) follow(k, way, tol); contacts->push_back(k); if (contacts->back().p.size() == 1) ring(contacts->back(), tol); return 1; }
  double contact_tol() const { return m.tol * norm(m.bbox(M.body).hi - m.bbox(M.body).lo); }
  bool touching() {
    if (!contacts || o.quads || failed.size() > 2000) return false; const double tol = contact_tol(); bool any = false; std::set<int> fs; for (auto &q : failed) fs.insert(q.f); if (fs.size() > 40) return false; std::map<std::pair<int, int>, int> missed;
    if (failed.size() <= 50) for (auto &q : M.tri) { if (fs.count(q.first) || fs.size() > 40) continue; const BBox b = m.fbox(q.first); for (auto &z : failed) { BBox c; c.add(z.x - V3(z.d, z.d, z.d)); c.add(z.x + V3(z.d, z.d, z.d)); if (b.hits(c)) { fs.insert(q.first); break; } } }      // the triangles in the way are not always named
    for (auto &q : failed) for (int h : fs) { if (h == q.f) continue; const int f = std::min(q.f, h), g = std::max(q.f, h); int &miss = missed[{f, g}]; if (miss > 8) continue; const int r = meets(f, g, q.x, q.d, tol); if (r < 0) miss++; any = any || r > 0; }
    return any; }
  // The same where a wall is much thinner than its triangles, before any attempt fails: with small triangles beside it the point can stay unseen between two of them, and then the faces have
  // no common node. Kept are the three narrowest places of two faces. Only single points of faces without a common edge: lines, and faces that run into each other, have their own ways (nearly).
  void narrow(Narrows &N, int f, int g, const V3 &x, double e, double h) const {
    if (f == g || !(e < 0.15 * h) || (m.ev().surf(m.F[f].surf).type == ST::Plane && m.ev().surf(m.F[g].surf).type == ST::Plane)) return; auto &v = N[{std::min(f, g), std::max(f, g)}]; v.push_back({e, x, h}); std::stable_sort(v.begin(), v.end(), [](const Narrow &a, const Narrow &b) { return a.e < b.e; }); if (v.size() > 3) v.pop_back(); }
  bool touching(const Narrows &N) { if (!contacts || o.quads) return false; const double tol = contact_tol(); bool any = false; if (N.empty()) return false; std::set<std::pair<int, int>> joined; for (auto &e : e2f) for (int f : e.second) for (int g : e.second) if (f < g) joined.insert({f, g});
    for (auto &q : N) if (!joined.count(q.first)) for (auto &z : q.second) if (meets(q.first.first, q.first.second, z.x, z.h, tol, true) > 0) any = true; return any; }
  void follow(Contact &k, const V3 &way, double tol) const {
    const auto &S = m.ev().surf(m.F[k.f].surf); const Spot s0 = k.p[0]; const double step = std::min({k.h, hcurv0(k.f, s0.a), hcurv0(k.g, project(m.ev().surf(m.F[k.g].surf), s0.x))}); std::vector<Spot> side[2];
    for (int z = 0; z < 2; z++) { V3 dir = z ? way * -1.0 : way; Spot at = s0; for (int n = 0; n < 500; n++) { V2 c, d; V3 x, y, w; int in[2] = {-1, -1};
          auto go = [&](double l) { c = project(S, at.x + dir * l, &at.a); const bool ok = tangent(k.f, k.g, c, step, x, y, d, w) && norm(x - y) < tol && norm(x - at.x - dir * l) < 0.5 * step; in[0] = ok ? m.locate(k.f, x, c, tol) : -1; in[1] = ok ? m.locate(k.g, y, d, tol) : -1; return in[0] == 1 && in[1] == 1; };
          if (go(step)) { if (n && norm(x - s0.x) < 0.5 * step) return; const V3 t = unit(x - at.x); at = {x, 2, k.f, c}; side[z].push_back(at); dir = norm(w) > 0 && std::fabs(dot(w, t)) > 0.5 ? (dot(w, t) > 0 ? w : w * -1.0) : t; continue; }      // around in a circle: the point alone
          double lo = 0, hi = step; for (int it = 0; it < 60 && std::min(in[0], in[1]) != 0; it++) { const double l = 0.5 * (lo + hi); (go(l) ? lo : hi) = l; }
          const bool corner = in[0] == 0 && in[1] == 0; if (!corner && in[0] + in[1] != 1) break; const int e = edge_at(in[0] ? k.g : k.f, x, tol); if (e < 0) break; double t; m.eproject(e, x, t); const Edge &E = m.E[e]; int v = norm(m.V[E.v0].x - x) < 2 * tol ? E.v0 : norm(m.V[E.v1].x - x) < 2 * tol ? E.v1 : -1;
          // a line that is tangent to the edge at its end comes within the tolerance of it before: it goes on to the vertex, if that lies on both surfaces
          for (int z2 : {E.v0, E.v1}) { const V3 &X = m.V[z2].x; if (v >= 0 || norm(X - x) > 0.3 * step) continue; bool on = true; for (int f : {k.f, k.g}) { const auto &Q = m.ev().surf(m.F[f].surf); const V2 c2 = project(Q, X); on = on && norm(Q.eval<double>(c2.u, c2.v) - X) < tol; } if (on) v = z2; } if (corner && v < 0) break;
          if (!side[z].empty() && norm(side[z].back().x - x) < 0.3 * step) side[z].pop_back(); side[z].push_back(v >= 0 ? Spot{m.V[v].x, 0, v, {}} : Spot{m.epoint(e, t), 1, e, {t, 0}}); break; } }
    k.p.assign(side[1].rbegin(), side[1].rend()); k.p.push_back(s0); k.p.insert(k.p.end(), side[0].begin(), side[0].end()); }
  double hcurv0(int f, const V2 &c) const { const double k = curvature(m.ev().surf(m.F[f].surf), c.u, c.v); return k > 0 && o.angle > 0 ? 2 * o.angle / k : 1e300; }
  int edge_at(int f, const V3 &x, double tol) const { int r = -1; double best = 3 * tol; for (auto &l : m.F[f].loops) for (auto &h : l) { double t; if (const double d = m.eproject(h.e, x, t); d < best) best = d, r = h.e; } return r; }
  void ring(Contact &c, double tol) {
    const V2 c0 = c.p[0].a; const V3 x0 = c.p[0].x; const auto &S = m.ev().surf(m.F[c.f].surf), &G = m.ev().surf(m.F[c.g].surf); const V3 n = S.normal(c0.u, c0.v), e = unit(cross(n, std::fabs(n.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), w = cross(n, e); double r = 0.5 * c.h; const V2 cg = project(G, x0);
    for (int it = 0; it < 6; it++, r *= 0.5) { c.rf.clear(); c.rg.clear(); bool ok = true; for (int k = 0; k < 12 && ok; k++) { const double t = PI * k / 6; V2 ga = c0, gb = cg; for (double z : {1.7, 1.0}) { const V3 x = x0 + (e * std::cos(t) + w * std::sin(t)) * (z * r); ga = project(S, x, &c0); const V3 a = S.eval<double>(ga.u, ga.v); gb = project(G, a, &cg); const V3 b = G.eval<double>(gb.u, gb.v);
            ok = ok && norm(a - x) < 0.5 * r && norm(b - a) < 0.5 * r && norm(b - a) > 1e-9 * r && m.locate(c.f, a, ga, tol) == 1 && m.locate(c.g, b, gb, tol) == 1; } c.rf.push_back(ga); c.rg.push_back(gb); }
      for (auto &o2 : *contacts) if (&o2 != &c) for (auto &s : o2.p) if (norm(s.x - x0) < 3.5 * r) ok = false;
      if (ok) { c.h = 0.52 * r; return; } }
    c.rf.clear(); c.rg.clear(); }
  // nodes of the contacts, after the edges are divided; an edge that a line of contact reaches gets a node at that place
  void contact_nodes() {
    if (!contacts) return; for (auto &c : *contacts) { c.node.clear(); c.nf.clear(); c.ng.clear();
      for (auto &s : c.p) { int n = -1; if (s.dim == 0) n = vn.at(s.id); else if (s.dim == 2) n = add(s.x, {2, s.id, s.a.u, s.a.v}); else { auto &r = M.enodes.at(s.id); auto at = [&](size_t i) { return i == 0 ? 0.0 : i + 1 == r.size() ? 1.0 : M.own[r[i]].a; }; size_t i = 1; while (i + 1 < r.size() && at(i) < s.a.u) i++; const double w = at(i) - at(i - 1); size_t j = s.a.u - at(i - 1) < at(i) - s.a.u ? i - 1 : i;
            if (std::fabs(at(j) - s.a.u) < 1e-9) n = r[j]; else if (j > 0 && j + 1 < r.size() && std::fabs(at(j) - s.a.u) < 0.3 * w) { n = r[j]; M.x[n] = s.x; M.own[n].a = s.a.u; } else { n = add(s.x, {1, s.id, s.a.u, 0}); r.insert(r.begin() + i, n); } }
        c.node.push_back(n); M.touch.push_back(n); }
      for (auto &q : c.rf) c.nf.push_back(add(m.ev().surf(m.F[c.f].surf).eval<double>(q.u, q.v), {2, c.f, q.u, q.v})); for (auto &q : c.rg) c.ng.push_back(add(m.ev().surf(m.F[c.g].surf).eval<double>(q.u, q.v), {2, c.g, q.u, q.v})); } }
