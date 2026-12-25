  // ------------------------------------------------------------ faces that touch in a point inside both
  // A ball that is tangent to a plane, for example. Neither face has a vertex there, and the two triangulations would cut through each other at any size. From the triangles
  // that the tetrahedra could not keep, Newton's method finds where the tangents of one surface lie in the tangent plane of the point opposite; if the surfaces meet there
  // within the tolerance of the model, both faces get the point as a node. It belongs to the face with the smaller number, whose nodes are placed first.
  // Where both surfaces curve to the same side, the chords next to the point are higher than the gap. So it gets a ring of twelve triangles in each face, with corners opposite to
  // each other; farther out, at the distance d, the triangles are smaller than about d / 2, and the gap grows with d^2.
  struct Contact { int f, g; V3 x; V2 a; double h; int node; std::vector<V2> rf, rg; std::vector<int> nf, ng; }; std::vector<Contact> *contacts = nullptr;
  bool touching() {
    if (!contacts || o.quads || failed.size() > 2000) return false; const double tol = m.tol * norm(m.bbox(M.body).hi - m.bbox(M.body).lo); bool any = false; std::set<int> fs; for (auto &q : failed) fs.insert(q.f); if (fs.size() > 40) return false;
    for (auto &q : failed) for (int g : fs) { const int f = q.f; if (g == f || slaves.count(f) || slaves.count(g) || mapped.count(f) || mapped.count(g) || fixed.count(f) || fixed.count(g)) continue; const auto &S = m.ev().surf(m.F[f].surf), &G = m.ev().surf(m.F[g].surf);
        V2 c = project(S, q.x), d; V3 x, y; auto off = [&](const V2 &p, V3 &su, V3 &sv) { S.d1(p.u, p.v, x, su, sv); d = project(G, x); y = G.eval<double>(d.u, d.v); const V3 n = G.normal(d.u, d.v); return V2{dot(n, su), dot(n, sv)}; };
        V3 su, sv, a, b; off(c, su, sv); if (norm(x - y) > 3 * q.d || norm(x - q.x) > 3 * q.d) continue; bool ok = false;
        for (int it = 0; it < 30; it++) { const V2 r = off(c, su, sv); const double lu = norm(su), lv = norm(sv); if (!(lu > 0 && lv > 0)) break; if (std::fabs(r.u) < 1e-11 * lu && std::fabs(r.v) < 1e-11 * lv) { ok = true; break; }
          const double e = 1e-4 * q.d; const V2 ru = off({c.u + e / lu, c.v}, a, b), rv = off({c.u, c.v + e / lv}, a, b);      // Jacobian for steps of the length one on the surface, rows without the lengths of the tangents
          const double J[2][2] = {{(ru.u - r.u) / (e * lu), (rv.u - r.u) / (e * lu)}, {(ru.v - r.v) / (e * lv), (rv.v - r.v) / (e * lv)}}, R[2] = {r.u / lu, r.v / lv}; const double A = J[0][0] * J[0][0] + J[1][0] * J[1][0], B = J[0][0] * J[0][1] + J[1][0] * J[1][1], C = J[0][1] * J[0][1] + J[1][1] * J[1][1], P = J[0][0] * R[0] + J[1][0] * R[1], Q = J[0][1] * R[0] + J[1][1] * R[1], k = 1e-10 * (A + C), D = (A + k) * (C + k) - B * B;
          if (!(D > 0)) break; double p = -((C + k) * P - B * Q) / D, w = -((A + k) * Q - B * P) / D; const double z = std::hypot(p, w); if (z > q.d) p *= q.d / z, w *= q.d / z; c.u += p / lu; c.v += w / lv; if (z < 1e-13 * norm(x)) { ok = true; break; } }
        off(c, su, sv); if (!ok || norm(x - y) > tol || norm(x - q.x) > 5 * q.d || m.locate(f, x, c, tol) != 1 || m.locate(g, y, d, tol) != 1) continue; bool known = false; for (auto &k : *contacts) known = known || (((k.f == f && k.g == g) || (k.f == g && k.g == f)) && norm(k.x - x) < 0.5 * q.d); if (known) continue;
        const bool first = f < g; contacts->push_back({std::min(f, g), std::max(f, g), first ? x : y, first ? c : d, q.d, -1, {}, {}, {}, {}}); ring(contacts->back(), tol); any = true; }
    return any; }
  void ring(Contact &c, double tol) {
    const auto &S = m.ev().surf(m.F[c.f].surf), &G = m.ev().surf(m.F[c.g].surf); const V3 n = S.normal(c.a.u, c.a.v), e = unit(cross(n, std::fabs(n.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), w = cross(n, e); double r = 0.5 * c.h; const V2 cg = project(G, c.x);
    for (int it = 0; it < 6; it++, r *= 0.5) { c.rf.clear(); c.rg.clear(); bool ok = true; for (int k = 0; k < 12 && ok; k++) { const double t = PI * k / 6; V2 ga = c.a, gb = cg; for (double z : {1.7, 1.0}) { const V3 x = c.x + (e * std::cos(t) + w * std::sin(t)) * (z * r); ga = project(S, x, &c.a); const V3 a = S.eval<double>(ga.u, ga.v); gb = project(G, a, &cg); const V3 b = G.eval<double>(gb.u, gb.v);
            ok = ok && norm(a - x) < 0.5 * r && norm(b - a) < 0.5 * r && m.locate(c.f, a, ga, tol) == 1 && m.locate(c.g, b, gb, tol) == 1; } c.rf.push_back(ga); c.rg.push_back(gb); }
      for (auto &o2 : *contacts) if (&o2 != &c && norm(o2.x - c.x) < 3.5 * r) ok = false;
      if (ok) { c.h = 0.52 * r; return; } }
    c.rf.clear(); c.rg.clear(); }
  void contact_nodes() {
    if (contacts) for (auto &c : *contacts) { c.node = add(c.x, {2, c.f, c.a.u, c.a.v}); c.nf.clear(); c.ng.clear(); M.touch.push_back(c.node); for (auto &q : c.rf) c.nf.push_back(add(m.ev().surf(m.F[c.f].surf).eval<double>(q.u, q.v), {2, c.f, q.u, q.v})); for (auto &q : c.rg) c.ng.push_back(add(m.ev().surf(m.F[c.g].surf).eval<double>(q.u, q.v), {2, c.g, q.u, q.v})); } }
