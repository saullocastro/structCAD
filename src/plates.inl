// Walls of all solids of a body together (included in midsurface.cpp). Walls that go on through a step of the thickness, and walls of different solids that lie on
// each other or end against each other, form a plate. With `offset` all walls of a plate get one surface, that of the wall with the largest area, and the distance of
// their middle from it is the offset of their elements; without it every wall keeps its own surface, and the steps and contacts are listed for links.
struct Plates {
  using Key = std::pair<int, int>;                                       // solid, and a face or a wall of it
  Model &m; const bool offset; const double gap, L, tol; bool probing = true; std::vector<std::unique_ptr<Walls>> P; std::map<Key, std::vector<Key>> touch; std::vector<Key> walls; std::map<Key, int> number; std::vector<int> up;
  struct Joint { Key i, j; int f, w, e; }; std::vector<Joint> smooth; std::map<Key, int> risers; std::map<Key, int> placed; std::map<std::array<int, 3>, int> curtains;
  struct Step { int i, j, surf, face; }; std::vector<Step> steps; std::set<std::pair<int, int>> contacts;
  int find(int a) { while (up[a] != a) a = up[a] = up[up[a]]; return a; }
  void unite(int a, int b) { if (offset) up[find(a)] = find(b); }
  int num(int s, int i) const { return number.at({s, i}); }
  Walls::Wall &wall(int k) { return P[walls[k].first]->W[walls[k].second]; }
  int surf(int k) { return P[walls[k].first]->ref(walls[k].second); }
  bool together(int a, int b) { return offset && find(a) == find(b); }
  static bool parallel(const V3 &a, const V3 &b) { return std::fabs(dot(a, b)) > 0.85; }
  // the same surface near X
  bool one(int a, int b, const V3 &X) const { const auto &A = m.ev().surf(a), &B = m.ev().surf(b); const V2 c = project(A, X), d = project(B, X); const V3 x = A.eval<double>(c.u, c.v); return std::fabs(sdist(B, x)) < 10 * tol && norm(cross(A.normal(c.u, c.v), B.normal(d.u, d.v))) < 1e-7; }
  Plates(Model &m_, const Body &b, double limit, bool offs, double g) : m(m_), offset(offs), gap(g), L(m_.bbox(b).diag()), tol(1e-7 * L) {
    for (size_t k = 0; k < b.solids.size(); k++) { P.emplace_back(new Walls(m, b.solids[k], L, true)); Walls &w = *P.back(); w.id = (int)k; w.all = this; w.pairs(limit); for (size_t i = 0; i < w.W.size(); i++) number[{(int)k, (int)i}] = (int)walls.size(), up.push_back((int)walls.size()), walls.push_back({(int)k, (int)i}); }
    for (size_t a = 0; a < P.size(); a++) for (size_t c = a + 1; c < P.size(); c++) meet((int)a, (int)c);
    for (auto &w : P) for (auto &q : w->of) for (int j : q.second) unite(num(w->id, q.second[0]), num(w->id, j));
    // a first walk along all outlines finds the steps; what is not understood is said by the second one
    for (auto &w : P) for (size_t i = 0; i < w->W.size(); i++) { std::vector<int> fs = w->W[i].other; fs.push_back(w->W[i].base); for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) try { w->beyond((int)i, f, h.e); } catch (const std::invalid_argument &) {} }
    probing = false; if (offset) references(); }
  // faces of two solids that lie on each other
  void meet(int a, int c) { Walls &A = *P[a], &C = *P[c]; BBox bc; for (auto &q : C.sg) { bc.add(m.fbox(q.first).lo); bc.add(m.fbox(q.first).hi); } const double far = gap + 10 * tol; bc.grow(far); std::map<int, std::vector<std::pair<V3, double>>> S; auto pts = [&](Walls &w, int f) -> const std::vector<std::pair<V3, double>> & { auto it = S.find(f); if (it == S.end()) it = S.emplace(f, w.samples(f)).first; return it->second; };
    auto over = [&](Walls &w, int f, Walls &v, int g) { const auto &G = m.ev().surf(m.F[g].surf); for (auto &p : pts(w, f)) { const V2 k = project(G, p.first); if (norm(G.eval<double>(k.u, k.v) - p.first) < far && dot(w.outward(f, p.first), v.outward(g, p.first)) < -0.98 && m.locate(g, p.first, k, tol) > 0) return true; } return false; };
    for (auto &p : A.sg) { BBox f = m.fbox(p.first); f.grow(far); if (!f.hits(bc)) continue; for (auto &q : C.sg) { if (!f.hits(m.fbox(q.first))) continue; if (!over(A, p.first, C, q.first) && !over(C, q.first, A, p.first)) continue; touch[{a, p.first}].push_back({c, q.first}); touch[{c, q.first}].push_back({a, p.first});
        const auto u = A.of.find(p.first), v = C.of.find(q.first); if (u != A.of.end() && v != C.of.end()) for (int i : u->second) for (int j : v->second) { const int x = num(a, i), y = num(c, j); unite(x, y); contacts.insert({std::min(x, y), std::max(x, y)}); } } } }

  // ---------------------------------------------------------------------------------------------- one surface for each plate
  // distance of a surface below face f, against its outward normal, and the surface at a distance below a face
  double grows(const Walls &w, int f, const V3 &X) const { const auto &q = m.ev().surf(m.F[f].surf); const V2 c = project(q, X); auto r = q; const double h = 1e-3 * L; if (q.type == ST::Torus) r.b += h; else r.a += h; return dot(r.eval<double>(c.u, c.v) - q.eval<double>(c.u, c.v), w.outward(f, X)) > 0 ? 1 : -1; }
  Expr depth(const Walls &w, int f, int s, const V3 &X) { const auto a = m.surfs[m.F[f].surf], b = m.surfs[s]; if (a.type != b.type) Walls::fail("the sheet of " + Walls::nm(f) + " has another kind of surface than the face, near " + Walls::at(X));
    switch (a.type) { case ST::Plane: { const E3 n = unit(cross(a.ex, a.ey)) * Expr((double)w.sg.at(f)); if (norm(cross(w.outward(f, X), w.normal(s, X))) > 1e-9) Walls::fail("the thickness of the wall of " + Walls::nm(f) + " varies where a smooth joint needs a constant distance from its sheet, near " + Walls::at(X) + "; joints='links' keeps every wall at its middle"); return dot(n, a.o - b.o); }
      case ST::Cone: { const Expr r = b.a + b.b * dot(a.o - b.o, b.ez); return (a.a - r) / sqrt(Expr(1.0) + a.b * a.b) * Expr(grows(w, f, X)); }
      case ST::Sphere: return (a.a - b.a) * Expr(grows(w, f, X)); case ST::Torus: return (a.b - b.b) * Expr(grows(w, f, X));
      default: return ((a.hasoff ? a.off : Expr(0.0)) - (b.hasoff ? b.off : Expr(0.0))) * Expr((double)w.sg.at(f)); } }
  int below(const Walls &w, int f, const Expr &d, const V3 &X) { Surf<Expr> r = m.surfs[m.F[f].surf]; switch (r.type) { case ST::Plane: r.o = r.o - unit(cross(r.ex, r.ey)) * (d * Expr((double)w.sg.at(f))); break; case ST::Cone: r.a = r.a - d * sqrt(Expr(1.0) + r.b * r.b) * Expr(grows(w, f, X)); break; case ST::Sphere: r.a = r.a - d * Expr(grows(w, f, X)); break;
      case ST::Torus: r.b = r.b - d * Expr(grows(w, f, X)); break; default: r.off = (r.hasoff ? r.off : Expr(0.0)) - d * Expr((double)w.sg.at(f)); r.hasoff = true; } return m.add_surf(r); }
  void references() { std::map<int, std::vector<int>> pl; for (size_t k = 0; k < walls.size(); k++) pl[find((int)k)].push_back((int)k); std::vector<std::pair<double, int>> order; auto place = [&](int k) { const int f = wall(k).base; const V2 c = m.interior_uv(f); return m.ev().surf(m.F[f].surf).eval<double>(c.u, c.v); };
    for (auto &q : pl) { int best = -1; double A = -1; for (int a : q.second) { double s = 0; for (int b : q.second) if (one(wall(a).mid, wall(b).mid, place(a))) s += wall(b).area; if (s > A * (1 + 1e-6)) A = s, best = a; } order.push_back({-A, q.first}); const int s = wall(best).mid; for (int a : q.second) if (!one(s, wall(a).mid, place(a))) wall(a).ref = s; else wall(a).mid = s; }
    std::sort(order.begin(), order.end()); std::set<int> done; for (auto &o : order) { if (done.count(o.second)) continue; done.insert(o.second); std::vector<int> st{o.second};
      while (!st.empty()) { const int p = st.back(); st.pop_back(); for (auto &z : smooth) for (int side : {0, 1}) { const Key &i = side ? z.j : z.i, &j = side ? z.i : z.j; const int f = side ? z.w : z.f, g = side ? z.f : z.w, a = number.at(i), b = number.at(j); if (find(a) != p || find(b) == p) continue; const V3 X = m.epoint(z.e, 0.5); const Walls &w = *P[i.first]; const V3 n = w.outward(f, X);
            auto hit = [&](int s) { V3 y = X; const auto &q = m.ev().surf(s); for (int it = 0; it < 30; it++) { const V2 c = project(q, y); const V3 k = q.normal(c.u, c.v); const double h = dot(k, q.eval<double>(c.u, c.v) - y) / dot(k, n); y = y + n * h; if (std::fabs(h) < 1e-3 * tol) break; } return dot(y - X, n); };
            const bool same = std::fabs(hit(surf(a)) - hit(surf(b))) < 10 * tol; const int q = find(b); if (!same) { if (done.count(q)) Walls::fail("no single surface fits all walls that are joined smoothly near " + Walls::at(X) + "; joints='links' keeps every wall at its middle"); const int s = below(w, g, depth(w, f, surf(a), X), X); for (int k : pl[q]) wall(k).ref = s; }
            if (!done.count(q)) done.insert(q), st.push_back(q); } } } }

  // ---------------------------------------------------------------------------------------------- borders of the walls of a plate
  // surface of the normals of s along an edge that is a line, or a circle around the axis of s; -1 if there is none
  int curtain(int s, int e) { const std::array<int, 3> key{s, e, 0}; auto it = curtains.find(key); if (it != curtains.end()) return it->second; const Edge E = m.E[e]; if (E.curve < 0) return -1; const V3 X = m.epoint(e, 0.5); const Curve<Expr> c = m.curves[E.curve]; const Curve<double> C = m.ev().curve(E.curve); const auto &S = m.ev().surf(s); const V2 k = project(S, X); const V3 n = S.normal(k.u, k.v); Surf<Expr> r; r.type = ST::Plane; r.o = c.o;
    if (c.type == CT::Line) { const Surf<Expr> q = m.surfs[s]; if (q.type == ST::Plane) r.ex = unit(c.ex), r.ey = unit(cross(q.ex, q.ey)); else { Expr u, v; Proj<Expr>::uv(q, S, c.o, nullptr, u, v); r.ex = unit(c.ex); r.ey = q.normal(u, v); } }
    else if (c.type == CT::Ellipse && is(c.a - c.b, 0)) { const V3 z = unit(cross(C.ex, C.ey)); if (std::fabs(dot(z, n)) < 1e-9) r.ex = c.ex, r.ey = c.ey; else if (S.type == ST::Plane && norm(cross(z, n)) < 1e-9) { r.type = ST::Cone; r.ex = c.ex; r.ey = c.ey; r.ez = cross(c.ex, c.ey); r.a = c.a; r.b = Expr(0.0); } else return -1; } else return -1;
    return curtains[key] = m.add_surf(r); }
  // where the thickness jumps: the face of the step if it stands on the surface s, else half way up the step
  int border(int k, const Walls &w, int s, int f, int g, const V3 &X, int e0, int e1) { const Key key{k, s}; auto it = placed.find(key); if (it != placed.end()) return it->second; const V3 N = w.normal(s, X); const Surf<Expr> r = m.surfs[m.F[k].surf]; const auto &R = m.ev().surf(m.F[k].surf); const V2 c = project(R, X); if (std::fabs(dot(R.normal(c.u, c.v), N)) < 1e-9) return placed[key] = m.F[k].surf;
    const Surf<Expr> a = m.surfs[m.F[f].surf], b = m.surfs[m.F[g].surf], q = m.surfs[s]; if (a.type == ST::Plane && b.type == ST::Plane && q.type == ST::Plane) { const E3 n = unit(cross(q.ex, q.ey)), o = a.o + n * (dot(n, b.o - a.o) * Expr(0.5)); Surf<Expr> z = r;
      if (r.type == ST::Plane) { const E3 l = unit(cross(r.ex, r.ey)), d = n - l * dot(l, n); z.o = r.o + d * (dot(n, o - r.o) / dot(n, d)); z.ex = unit(cross(l, n)); z.ey = n; return placed[key] = m.add_surf(z); }
      if (r.type == ST::Cone && norm(cross(unit(R.ez), N)) < 1e-9) { z.a = r.a + r.b * dot(o - r.o, r.ez); z.b = Expr(0.0); return placed[key] = m.add_surf(z); } }
    // half way between two parallel lines or two circles with one axis
    const int c0 = m.E[e0].curve, c1 = m.E[e1].curve; if (q.type == ST::Plane && c0 >= 0 && c1 >= 0) { const Curve<Expr> a = m.curves[c0], b = m.curves[c1]; const auto &A = m.ev().curve(c0), &B = m.ev().curve(c1); const E3 n = unit(cross(q.ex, q.ey)); Surf<Expr> z;
      if (a.type == CT::Line && b.type == CT::Line && norm(cross(unit(A.ex), unit(B.ex))) < 1e-9) { z.type = ST::Plane; const E3 l = unit(a.ex), d = a.o - b.o; z.o = b.o + (d - l * dot(d, l)) * Expr(0.5); z.ex = l; z.ey = n; return placed[key] = m.add_surf(z); }
      if (a.type == CT::Ellipse && b.type == CT::Ellipse && is(a.a - a.b, 0) && is(b.a - b.b, 0) && std::fabs(dot(unit(cross(A.ex, A.ey)), N)) > 1 - 1e-12 && norm(cross(A.o - B.o, N)) < tol) { z.type = ST::Cone; z.o = a.o; z.ex = a.ex; z.ey = a.ey; z.ez = cross(a.ex, a.ey); z.a = (a.a + b.a) * Expr(0.5); z.b = Expr(0.0); return placed[key] = m.add_surf(z); } }
    const int e = std::min(e0, e1), t = curtain(s, e); if (t < 0) Walls::fail("the thickness changes along " + Walls::nm(k) + " near " + Walls::at(X) + ", whose border is neither straight nor a circle"); return placed[key] = t; }
};

// a plate of another solid ends with this one: a web stands under its border, whose sheet takes the place of the end
bool Walls::flush(int i, int f, int e, Term &r) { if (all->P.size() < 2) return false; const auto &q = ef[e]; if (q.size() != 2) return false; const int w = q[0] == f ? q[1] : q[0]; if (of.count(w)) return false; std::vector<int> fs = W[i].other; fs.push_back(W[i].base); const V3 X = m.epoint(e, 0.5), T = unit(m.etangent(e, 0.5)), n = outward(w, X);
  for (int s : fs) { const auto it = all->touch.find({id, s}); if (it == all->touch.end()) continue; for (auto &c : it->second) { Walls &B = *all->P[c.first]; if (B.of.count(c.second)) continue; const auto &G = B.sf(c.second); bool in = true; for (double t : {0.05, 0.5, 0.95}) { const V3 x = m.epoint(e, t); const auto &F = sf(s); const V2 a = project(F, x); const V3 y = F.eval<double>(a.u, a.v); const V2 b = project(G, y); if (norm(G.eval<double>(b.u, b.v) - y) > all->gap + 10 * tol || m.locate(c.second, y, b, 10 * tol) < 0) in = false; } if (!in) continue;
      for (auto &l : m.F[c.second].loops) for (auto &h : l) for (int g : B.ef[h.e]) { const auto o = B.of.find(g); if (o == B.of.end()) continue; const int j = B.partner(o->second, X), S = B.ref(j); const V3 N = normal(S, X); if (std::fabs(dot(N, T)) > 0.1 || std::fabs(dot(N, n)) < 0.9 || std::fabs(sdist(su(S), X)) > B.W[j].t + tol) continue; r.kind = 1; r.surf = S; r.face = w; return true; } } }
  return false; }
// face w beyond an edge of f belongs to wall j: true if both are parts of one plate
bool Walls::stepped(int i, int f, int e, int j, int w, int last, std::vector<int> passed, Term &r) { const V3 X = m.epoint(e, 0.5), Y = m.epoint(last, 0.5), n = outward(f, X), k = outward(w, Y); const int a = all->num(id, i), b = all->num(id, j);
  if (passed.empty()) { if (dot(n, k) < 0.85) return false; if (smooth(e, f, w)) { if (all->probing) all->smooth.push_back({{id, i}, {id, j}, f, w, e}); } if (!all->together(a, b)) return false; r.kind = 2; r.surf = all->curtain(ref(i), e); if (r.surf < 0) r.surf = across(i, j, e, f); return true; }
  if (dot(n, k) < 0.85 || !Plates::parallel(normal(W[i].mid, X), normal(W[j].mid, Y))) return false; const V3 N = normal(ref(i), X); int p = -1; double best = 2; for (int q : passed) { const double c = std::fabs(dot(normal(m.F[q].surf, X), N)); if (c < best - 1e-9 || (c < best + 1e-9 && q < p)) best = std::min(c, best), p = q; }
  if (all->probing) { all->unite(a, b); for (int q : passed) all->risers[{id, q}] = i; } r.kind = 0; r.face = p; if (all->probing) { r.surf = m.F[p].surf; return true; }
  r.surf = all->border(p, *this, ref(i), f, w, X, e, last); all->steps.push_back({a, b, r.surf, r.surf == m.F[p].surf ? p : -1}); return true; }
// face w ends the wall i and lies on a face of another solid
bool Walls::touching(int i, int w, const V3 &X, Term &r) { const auto it = all->touch.find({id, w}); if (it == all->touch.end()) return false; const V3 N = normal(ref(i), X);
  for (auto &c : it->second) { Walls &B = *all->P[c.first]; const auto &G = B.sf(c.second); const V2 b = project(G, X); if (norm(G.eval<double>(b.u, b.v) - X) > all->gap + 10 * tol || m.locate(c.second, X, b, 10 * tol) < 0) continue; const auto o = B.of.find(c.second);
    if (o != B.of.end()) { const int j = B.partner(o->second, X); if (Plates::parallel(N, normal(B.ref(j), X))) continue; r.kind = 1; r.surf = B.ref(j); return true; }
    int j = -1; double best = 1e300; for (auto &l : m.F[c.second].loops) for (auto &h : l) for (int g : B.ef[h.e]) { const auto q = B.of.find(g); if (q == B.of.end()) continue; double t; const double d = m.eproject(h.e, X, t); if (d < best) best = d, j = B.partner(q->second, X); } if (j < 0) continue;
    if (Plates::parallel(N, normal(B.ref(j), X))) { const int a = all->num(id, i), b2 = all->num(B.id, j); if (all->probing) all->unite(a, b2); else all->steps.push_back({a, b2, m.F[w].surf, -1}); r.kind = 0; r.surf = m.F[w].surf; return true; }
    r.kind = 1; r.surf = B.ref(j); return true; }
  return false; }
// a web that runs across a step of a plate
bool Walls::riser(int i, int w, int e, Term &r) { const auto it = all->risers.find({id, w}); if (it == all->risers.end() || all->together(all->num(id, i), all->num(id, it->second))) return false; const V3 X = m.epoint(e, 0.5); if (Plates::parallel(normal(ref(it->second), X), normal(ref(i), X))) return false; if (!all->offset) { if (std::fabs(dot(normal(m.F[w].surf, X), normal(ref(i), X))) > 0.3) return false; r.kind = 0; r.surf = m.F[w].surf; return true; }
  const int s = ref(it->second); r.kind = 1; r.wall = it->second; r.surf = s; return true; }
// the wall ends: its other side w lies behind the faces of the rim. A wall that comes back to the same side was interrupted by a thick part
Walls::Term Walls::rim(int i, int f, int e, int w, int last, const std::vector<int> &passed, Term &r) { const V3 X = m.epoint(e, 0.5), Y = m.epoint(last, 0.5); if (dot(outward(f, X), outward(w, Y)) > 0) return ended(i, passed, X); const V3 N = normal(ref(i), X); int p = -1; double best = 2; for (int q : passed) { const double c = std::fabs(dot(normal(m.F[q].surf, X), N)); if (c < best - 1e-9 || (c < best + 1e-9 && q < p)) best = std::min(c, best), p = q; }
  r.kind = 0; r.face = p; r.surf = all->probing ? m.F[p].surf : all->border(p, *this, ref(i), f, w, X, e, last); return r; }
// a thick part of the solid begins at one of these faces
Walls::Term Walls::ended(int i, const std::vector<int> &passed, const V3 &X) { for (int w : passed) if (std::fabs(dot(normal(m.F[w].surf, X), normal(ref(i), X))) < 0.3) { Term r; r.face = w; r.surf = m.F[w].surf; return r; } fail("the end of a wall near " + at(X) + " is not understood"); }

int Walls::number(int i) const { return !all ? i : W[i].t0 >= 0 ? (int)all->walls.size() : all->num(id, i); }
// sheet on the face w of a step, between the sheets of both sides, with the thickness of the thinner wall a
int Walls::strip(int w, int a, int b) { const int k = W[a].t < W[b].t ? a : b; const V3 X = m.epoint(m.F[W[k].base].loops[0][0].e, 0.5); const Expr d = all->depth(*this, W[k].base, m.F[W[k].other[0]].surf, X) * Expr(0.5); const V3 Y = m.epoint(m.F[w].loops[0][0].e, 0.5); Wall s; s.base = w; s.other = {-1}; s.mid = m.F[w].surf; s.t = std::max(W[a].t, W[b].t); s.t0 = all->below(*this, w, d, Y); s.t1 = all->below(*this, w, d * Expr(-1.0), Y); W.push_back(s); return outline((int)W.size() - 1, w); }

py::dict plates(Model &M, const Body &b, double limit, bool offset, double gap, bool strips) { Plates P(M, b, limit, offset, gap); py::dict r; py::list w, s, c, z; for (size_t k = 0; k < P.walls.size(); k++) { Walls &q = *P.P[P.walls[k].first]; const int i = P.walls[k].second; std::vector<int> o; for (int f : q.W[i].other) o.push_back(q.outline(i, f)); const int s = q.outline(i, q.W[i].base); w.append(py::make_tuple(q.id, s, o, q.within(s, o), q.ref(i), P.find((int)k), q.W[i].t)); }
  std::set<Plates::Key> done; if (strips) { py::list t; for (auto &q : P.steps) { if (P.walls[q.i].first != P.walls[q.j].first || q.face < 0 || !done.insert({P.walls[q.i].first, q.face}).second) continue; t.append(P.P[P.walls[q.i].first]->strip(q.face, P.walls[q.i].second, P.walls[q.j].second)); } r["strips"] = t; }
  for (auto &q : P.steps) s.append(py::make_tuple(q.i, q.j, q.surf)); for (auto &q : P.contacts) c.append(py::make_tuple(q.first, q.second)); for (auto &q : P.P) z.append(q->single);
  r["walls"] = w; r["steps"] = s; r["contacts"] = c; r["single"] = z; return r; }
