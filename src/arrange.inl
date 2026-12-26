// Offsets with sharp joints whose faces vanish, split or meet for the first time, without a cell for every face, edge and corner (included by offset.cpp).
// The border of such an offset lies on the moved, continued surfaces and on the surfaces that stay. They are made whole, or as large as the part needs, and divided by
// each other. A piece belongs to the border if the offset lies on one side of it only. That is decided from the given solid alone: a point is swept
//   by a face    if its foot is on the face, nearer than the distance;
//   by an edge   if it is in the angle between the normals there and nearer to both continued faces than their distances;
//   by a corner  in the same way, for all faces that meet there: any number.
// places on a face: one inside, and the middle of its largest facets
std::vector<V2> samples(Model &m, int f) {
  std::vector<V2> P{m.interior_uv(f)}; const Facets &T = m.facets(f); std::vector<std::pair<double, size_t>> size; for (size_t i = 0; i < T.t.size(); i++) size.push_back({-norm(cross(T.x[T.t[i][1]] - T.x[T.t[i][0]], T.x[T.t[i][2]] - T.x[T.t[i][0]])), i}); std::sort(size.begin(), size.end());
  for (size_t i = 0; i < std::min<size_t>(3, size.size()); i++) { const auto &k = T.t[size[i].second]; P.push_back((T.uv[k[0]] + T.uv[k[1]] + T.uv[k[2]]) * (1 / 3.0)); }
  return P; }

struct Arranged : Offset {
  using Offset::Offset; Solid S; double z = 0, eps = 0; std::map<int, double> out;      // z: outwards 1, inwards -1; out: sign of `level` that is outside
  struct Sheet { Surf<Expr> s; std::vector<int> of; Body b; bool part = false; };      // a moved surface and the faces that lie on it; part: only the moved face itself
  struct Empty : std::runtime_error { Empty() : std::runtime_error("nothing is left") {} };
  std::vector<Sheet> sheets; int count = 0;

  // Height over a surface along its normal, continued so that its levels are the moved surfaces; positive away from the axis or the centre
  static double level(const Surf<double> &s, const V3 &X) {
    const V3 r = X - s.o; if (s.type == ST::Plane) return dot(unit(cross(s.ex, s.ey)), r); if (s.type == ST::Sphere) return norm(r) - s.a; if (s.type == ST::Nurbs) return sdist(s, X);
    const double v = dot(r, s.ez), q = norm(r - s.ez * v); if (s.type == ST::Cone) return (q - s.a - s.b * v) / std::sqrt(1 + s.b * s.b); if (s.type == ST::Apex) return q * std::cos(s.a) - v * std::sin(s.a); return std::hypot(q - s.a, v) - s.b; }
  double high(int f, const V3 &X) const { return z * out.at(f) * level(m.ev().surf(m.F[f].surf), X); }      // to the side of the motion
  double t(int f) const { return std::fabs(d(f)); }

  // the moved surface, or false if nothing is left of it
  bool shifted(int f, Surf<Expr> &s) {
    const Expr e = dist.at(f) * out.at(f); s = m.surfs[m.F[f].surf]; s.grid.reset(); s.bez.reset(); if (still(f)) return true; const double least = 1e-6 * L;
    switch (s.type) {
      case ST::Plane: s.o = s.o + unit(cross(s.ex, s.ey)) * e; return true;
      case ST::Cone: s.a = s.a + e * sqrt(Expr(1.0) + s.b * s.b); return val(s.b) != 0 || val(s.a) > least;
      case ST::Apex: s.o = s.o - s.ez * (e / sin(s.a)); return true;
      case ST::Sphere: s.a = s.a + e; return val(s.a) > least;
      case ST::Torus: s.b = s.b + e; return val(s.b) > least;
      default: return true; } }
  // A ring that closes in the middle, or a spline surface, is not made whole: the moved face alone will do if all its borders are smooth, as those of a blend at a corner. Its neighbours go on there.
  bool partial(int f, const Surf<Expr> &s) {
    if (still(f) || !(s.type == ST::Nurbs || (s.type == ST::Torus && val(s.b) >= val(s.a) - 1e-6 * L))) return false; for (auto &l : lo[f]) for (auto &h : l) if (bend(h.e)) { const V2 c = m.interior_uv(f); const std::string at = where(m.ev().surf(m.F[f].surf).eval<double>(c.u, c.v));
      fail(s.type == ST::Nurbs ? "spline faces with sharp edges cannot be moved when the topology changes " + at : "the distance is too large: a ring closes in the middle " + at); } return true; }
  Body patch(int f) {
    if (!cells) { cells.reset(new Cells(m, b, dist)); cells->prepare(S); } std::vector<std::vector<HE>> l; for (auto &k : lo[f]) { l.emplace_back(); for (auto &h : k) l.back().push_back({cells->edge(h.e, f), h.rev}); } Body r; r.faces = {m.add_face(cells->sf.at(f), l)}; return r; }
  std::unique_ptr<Cells> cells;                             // moves the edges of these faces
  static bool one_surface(const Surf<Expr> &a, const Surf<Expr> &b, double tol, double L) {
    auto kind = [](ST t) { return t == ST::Apex ? ST::Cone : t; }; if (kind(a.type) != kind(b.type) || a.type == ST::Nurbs) return false; auto num = [](const Surf<Expr> &s) { Surf<double> r; r.type = s.type; r.o = val(s.o); r.ex = val(s.ex); r.ey = val(s.ey); r.ez = val(s.ez); r.a = val(s.a); r.b = val(s.b); return r; };
    const Surf<double> p = num(a), q = num(b); for (int i = 0; i < 9; i++) { const double u = 2.4 * i, v = L * (0.13 + 0.11 * i); V3 X; const V3 k = p.ex * std::cos(u) + p.ey * std::sin(u);      // points of p
      if (p.type == ST::Plane) X = p.o + k * v; else if (p.type == ST::Cone) X = p.o + k * (p.a + p.b * v * (p.b < 0 ? -1 : 1)) + p.ez * (v * (p.b < 0 ? -1 : 1)); else if (p.type == ST::Apex) X = p.o + (k * std::sin(p.a) + p.ez * std::cos(p.a)) * v;
      else if (p.type == ST::Sphere) X = p.o + (k * std::cos(i - 4.0) + cross(p.ex, p.ey) * std::sin(i - 4.0)) * p.a; else X = p.o + k * (p.a + p.b * std::cos(1.7 * i)) + p.ez * (p.b * std::sin(1.7 * i));
      if (std::fabs(level(q, X)) > tol) return false; } return true; }

  // The surface as a sheet that reaches beyond the box B on all sides
  Body sheet(const Surf<Expr> &s, const BBox &B) {
    const V3 o = val(s.o); auto range = [&](const V3 &a, double &lo, double &hi) { lo = 1e300, hi = -1e300; for (int i = 0; i < 8; i++) { const double w = dot(V3(i & 1 ? B.lo.x : B.hi.x, i & 2 ? B.lo.y : B.hi.y, i & 4 ? B.lo.z : B.hi.z) - o, a); lo = std::min(lo, w), hi = std::max(hi, w); } lo -= (0.02 + 0.0031 * (count = (count + 1) % 97)) * L; hi += (0.0213 + 0.0031 * count) * L; };      // no two sheets end in one place
    auto round = [&](const Body &b) { Body r; for (auto &q : b.solids) for (auto &h : q.shells) for (auto &u : h) if (m.surfs[m.F[u.f].surf].type != ST::Plane) r.faces.push_back(u.f); return r; };
    if (s.type == ST::Plane) { const E3 x = unit(s.ex), y = unit(s.ey - x * dot(s.ey, x)); double a, b, c, e; range(val(x), a, b); range(val(y), c, e); return mk_face(m, {mk_polyline(m, {s.o + x * a + y * c, s.o + x * b + y * c, s.o + x * b + y * e, s.o + x * a + y * e}, true)}); }
    if (s.type == ST::Sphere) return round(mk_sphere(m, s.o, s.ex, s.ey, s.a)); if (s.type == ST::Torus) return round(mk_torus(m, s.o, s.ez, &s.ex, s.a, s.b));
    double lo, hi; range(val(s.ez), lo, hi); E3 c = s.o; Expr r0 = s.a, k = s.b; if (s.type == ST::Apex) r0 = Expr(0.0), k = tan(s.a);
    const double end = val(k) ? -val(r0) / val(k) : 0, slack = 1e-3 * L; Expr v0(lo), v1(hi);      // a cone ends at its tip
    if (val(k) > 0 && lo < end + slack) { if (hi < end + slack) return {}; v0 = -(r0 / k); } if (val(k) < 0 && hi > end - slack) { if (lo > end - slack) return {}; v1 = -(r0 / k); }
    const bool tip0 = val(k) > 0 && !v0.isconst(), tip1 = val(k) < 0 && !v1.isconst(), t0 = tip0 || (val(k) > 0 && val(v0) == end), t1 = tip1 || (val(k) < 0 && val(v1) == end);
    return round(mk_frustum(m, c + s.ez * v0, s.ez, &s.ex, t0 ? Expr(0.0) : r0 + k * v0, t1 ? Expr(0.0) : r0 + k * v1, v1 - v0, val(k) != 0)); }

  // the plane or cylinder across the faces at a smooth edge; false where both faces lie on one surface, or at other curves
  bool across(int e, int f, Surf<Expr> &s) {
    const int g = ef[e][0] == f ? ef[e][1] : ef[e][0]; if (Surf<Expr> a, b; !shifted(f, a) || !shifted(g, b) || one_surface(a, b, 0.1 * tol, L)) return false;
    const Edge &E = m.E[e]; const E3 P = m.vexpr(E.v0), n = normal(f, sg[f], P); s = Surf<Expr>(); s.type = ST::Plane; s.o = P;
    if (straight(e)) { const E3 T = unit(m.vexpr(E.v1) - P); s.ex = T; s.ey = n; return true; }
    if (E.curve < 0) return false; const Curve<Expr> &c = m.curves[E.curve]; if (c.type != CT::Ellipse || std::fabs(val(c.a) - val(c.b)) > 1e-9 * L) return false;
    const E3 k = unit(cross(c.ex, c.ey)); s.o = c.o; s.ex = c.ex; s.ey = c.ey; if (std::fabs(dot(val(n), val(k))) > 0.9) { s.type = ST::Cone; s.ez = k; s.ey = cross(k, c.ex); s.a = c.a; s.b = Expr(0.0); } return true; }

  // Does the way from the foot P to X leave through the continuation of a face that stays, beside the face? The layer of its neighbour ends there.
  bool trimmed(const std::vector<int> &beside, const V3 &P, const V3 &X) {
    for (int g : beside) { const double a = high(g, P), b = high(g, X); if (!(b > eps * 1e-3) || a > tol) continue; const auto &G = m.ev().surf(m.F[g].surf); const V3 C = P + (X - P) * (a < 0 ? a / (a - b) : 0.0); V2 uv; sdist(G, C, &uv); if (m.locate(g, G.eval<double>(uv.u, uv.v), uv, tol) <= 0) return true; } return false; }
  bool seen(const V3 &P, const V3 &X) { if (plugged(P, X)) return false; for (double w : {0.95, 0.02, 0.5, 0.75, 0.25, 0.1}) if (z * m.classify(S, P + (X - P) * w, tol) > 0) return false; return true; }      // the straight way lies on the side to which the faces move
  // Does an edge or a corner between the faces fs still reach X at the distance D? Past a pointed one the continued faces run on over the whole part. It has to be the nearest place of one of them,
  // and no foot of X on the others may be nearer: the way from there is blocked. Both readings are tried; `strict`: it has to be the nearest place of all of them.
  bool strict = false;
  std::map<int, std::pair<double, bool>> reach; V3 last{1e300, 0, 0};       // distance of the face; is it at the inner side of the face?
  bool reaches(const std::vector<int> &fs, const V3 &X, double D) {
    if (norm(X - last) > 0) reach.clear(), last = X; bool any = false;
    for (int f : fs) { auto it = reach.find(f); if (it == reach.end()) { const auto &F = m.ev().surf(m.F[f].surf); V2 uv; double r = std::fabs(sdist(F, X, &uv)), w; const bool in = m.locate(f, F.eval<double>(uv.u, uv.v), uv, tol) >= 0;
        if (!in) { r = 1e300; for (auto &l : lo[f]) for (auto &e : l) r = std::min(r, m.eproject(e.e, X, w)); } it = reach.emplace(f, std::make_pair(r, in)).first; }
      if (D <= it->second.first + tol) any = true; else if (strict || it->second.second) return false; }
    return any; }
  std::map<int, std::vector<int>> quiet;                    // faces that stay beside a face
  V3 into(int e, int f, double w, V3 *T = nullptr) { HE he{e, false}; for (auto &l : lo[f]) for (auto &h : l) if (h.e == e) he = h; const V3 k = unit(m.etangent(e, w)); if (T) *T = k; return cross(outward(f, sg[f], m.epoint(e, w)), k * (he.rev ? -1. : 1.)); }
  // Where a smooth seam crosses the end of an edge, as at a rounded corner with draft, the next face takes over in the plane of the seam and its normal; that need not be normal to the edge.
  struct Seam { int f, next; V3 o, n; }; std::map<int, std::vector<Seam>> seams;
  bool beyond(int e, int f, const V3 &X) { if (auto it = seams.find(e); it != seams.end()) for (auto &q : it->second) if (q.f == f && dot(X - q.o, q.n) > 0) return high(q.next, X) > t(q.next); return high(f, X) > t(f); }
  bool swept(const V3 &X) {
    for (auto &q : sg) { const int f = q.first; if (!t(f)) continue; const double h = high(f, X); if (h < -tol || h > t(f)) continue; const auto &F = m.ev().surf(m.F[f].surf); V2 uv; sdist(F, X, &uv); const V3 P = F.eval<double>(uv.u, uv.v); if (std::fabs(norm(X - P) - std::fabs(h)) > 10 * tol) continue;
      if (m.locate(f, P, uv, tol) >= 0 && !trimmed(quiet[f], P, X) && seen(P, X)) return true; }
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1]; if (!grows.count(e)) continue; if (beyond(e, f, X) || beyond(e, g, X)) continue; double w; const double D = m.eproject(e, X, w); const V3 P = m.epoint(e, w), r = X - P; V3 T; const V3 a = into(e, f, w, &T), b = into(e, g, w);
      if (std::fabs(dot(r, T)) > 1e-6 * D + tol || dot(r, a) > 1e-7 * D + tol || dot(r, b) > 1e-7 * D + tol) continue; if (reaches({f, g}, X, norm(r)) && !trimmed(near_[e], P, X) && seen(P, X)) return true; }
    for (auto &q : run) { const int e = q.first, f = q.second.first, g = q.second.second; const double h = high(f, X); if (h < 0 || h > t(f) || high(g, X) < 0) continue; double w; const double D = m.eproject(e, X, w); const V3 P = m.epoint(e, w), r = X - P; V3 T; const V3 a = into(e, f, w, &T);
      if (std::fabs(dot(r, T)) > 1e-6 * D + tol || dot(r, a) > 1e-7 * D + tol || !reaches({f}, X, D) || !seen(P, X)) continue; return true; }
    for (auto &q : fans) { const int v = q.first; const V3 r = X - at(v); const double D = norm(r); for (auto &fan : q.second) { bool in = true, any = false; double most = 0; for (auto &c : fan) { const double h = high(c.f, X); if (h > t(c.f)) { in = false; break; } any = any || t(c.f) > 0; most = std::max(most, h); }
      if (!in || !any || most <= 0) continue; for (auto &c : fan) { const Edge &E = m.E[c.e]; const V3 k = unit(m.etangent(c.e, E.v0 == v ? 0. : 1.)) * (E.v0 == v ? 1. : -1.); if (dot(r, k) > 1e-7 * D + tol) { in = false; break; } }
      // a face around more than half a turn: its edges lead away, but the direction over its middle comes nearer
      for (auto &c : fan) { if (!in) break; if (tip(c.f, v)) continue; const auto &F = m.ev().surf(m.F[c.f].surf); const V3 n = outward(c.f, 1, at(v)), k = r - n * dot(r, n); if (norm(k) < 1e-6 * D + tol) continue; const V3 Y = at(v) + unit(k) * (1e-4 * L); V2 uv; sdist(F, Y, &uv); if (m.locate(c.f, F.eval<double>(uv.u, uv.v), uv, tol) > 0) in = false; }
      std::vector<int> fs; for (auto &c : fan) fs.push_back(c.f); if (in && reaches(fs, X, D) && seen(at(v), X)) return true; } }
    return false; }
  bool tip(int f, int v) { const auto &F = m.ev().surf(m.F[f].surf); return F.type == ST::Apex && norm(F.o - at(v)) < tol; }
  std::map<int, std::pair<int, int>> run;                   // edges where the layer of a face runs on to an open one that stays on the other side: moving, open face
  std::set<int> grows; std::map<int, std::vector<int>> near_;
  bool within(const V3 &X) { const int c = m.classify(S, X, std::min(tol, 0.2 * eps)); return z > 0 ? c >= 0 || swept(X) : c > 0 && !swept(X); }

  void read_all(const Solid &s) {
    S = s; read(s); for (auto &q : dist) if (val(q.second) != 0) { const double k = val(q.second) > 0 ? 1 : -1; if (z && z != k) fail("faces that move in and out cannot be combined when the topology changes"); z = k; } eps = 5 * tol;                 // next to a tangency the moved surfaces are close to each other
   
    for (auto &q : sg) { const int f = q.first; const V2 c = m.interior_uv(f); const auto &F = m.ev().surf(m.F[f].surf); const V3 X = F.eval<double>(c.u, c.v), n = F.normal(c.u, c.v) * double(q.second); out[f] = level(F, X + n * eps) > level(F, X - n * eps) ? 1 : -1; }
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1], c = bend(e); if (!c && std::fabs(d(f) - d(g)) > 1e-12 * L) fail("faces that join smoothly need the same distance " + where(m.E[e])); if ((c == 2 || c == z) && (t(f) || t(g))) grows.insert(e); if (c == -z && !t(f) != !t(g)) run[e] = t(f) ? std::make_pair(f, g) : std::make_pair(g, f); }
    for (int e : grows) for (int v : {m.E[e].v0, m.E[e].v1}) for (auto &fan : fans[v]) for (auto &c : fan) if (!bend(c.e)) for (int i : {0, 1}) { const int f = ef[c.e][i]; if (f != ef[e][0] && f != ef[e][1]) continue;
      const V3 n = -into(c.e, f, m.E[c.e].v0 == v ? 0 : 1); if (std::fabs(dot(n, unit(m.etangent(e, m.E[e].v0 == v ? 0 : 1)))) > 0.5) seams[e].push_back({f, ef[c.e][1 - i], at(v), n}); }
    std::map<int, std::set<int>> meet; std::map<int, std::set<int>> next; for (auto &q : ef) if (bend(q.first) == z) for (int i : {0, 1}) next[q.second[i]].insert(q.second[1 - i]); for (auto &q : fans) for (auto &fan : q.second) for (auto &c : fan) if (!t(c.f)) meet[q.first].insert(c.f);
    for (auto &q : ef) { std::set<int> k; for (int v : {m.E[q.first].v0, m.E[q.first].v1}) if (meet.count(v)) for (int g : meet[v]) if (g != q.second[0] && g != q.second[1] && (next[g].count(q.second[0]) || next[g].count(q.second[1]))) k.insert(g); near_[q.first] = {k.begin(), k.end()}; for (int i : {0, 1}) if (!t(q.second[i]) && t(q.second[1 - i]) && bend(q.first) == z) quiet[q.second[1 - i]].push_back(q.second[i]); } }

  // Does the way from P to X leave through a hole of a plane face that stays? A pocket whose rim is open ends there, whatever moves inside.
  std::vector<std::pair<int, std::vector<V3>>> holes; std::vector<int> ends; bool more = false;      // ends: open planes with the whole part on one side; more: the layer ends at them everywhere, and unmoved neighbours of open faces divide as well
  bool plugged(const V3 &P, const V3 &X) {
    for (int g : ends) if (high(g, X) > eps * 1e-3) return true;
    for (auto &q : holes) { const double a = high(q.first, P), b = high(q.first, X); if (!(b > eps * 1e-3) || a > tol) continue; const V3 C = P + (X - P) * (a < 0 ? a / (a - b) : 0.0), n = m.F[q.first].surf >= 0 ? unit(cross(m.ev().surf(m.F[q.first].surf).ex, m.ev().surf(m.F[q.first].surf).ey)) : V3(); double turn = 0;
      for (size_t i = 0; i < q.second.size(); i++) { const V3 u = q.second[i] - C, w = q.second[(i + 1) % q.second.size()] - C; turn += std::atan2(dot(cross(u, w), n), dot(u, w)); } if (std::fabs(turn) > 3) return true; } return false; }

  Body make(double far) {                                   // far: from the part to the sides of the box
    holes.clear(); ends.clear(); for (auto &q : sg) { const int f = q.first; if (t(f) || m.ev().surf(m.F[f].surf).type != ST::Plane) continue;
      if (more && z > 0) { bool one = true; for (auto &k : sg) for (const V3 &x : m.facets(k.first).x) one = one && high(f, x) < tol; if (one) ends.push_back(f); }
      if (lo[f].size() < 2) continue; std::vector<std::vector<V3>> k; std::vector<double> A; const auto &F = m.ev().surf(m.F[f].surf); const V3 n = cross(F.ex, F.ey);
      for (auto &l : lo[f]) { std::vector<V3> x; V3 s(0, 0, 0); for (auto &h : l) for (int i = 0; i < 16; i++) x.push_back(m.epoint(h.e, h.rev ? 1 - i / 16.0 : i / 16.0)); for (size_t i = 0; i < x.size(); i++) s = s + cross(x[i] - x[0], x[(i + 1) % x.size()] - x[0]); A.push_back(std::fabs(dot(s, n))); k.push_back(x); }
      for (size_t i = 0; i < k.size(); i++) if (i != size_t(std::max_element(A.begin(), A.end()) - A.begin())) holes.push_back({f, k[i]}); }
    sheets.clear(); for (auto &q : sg) { Surf<Expr> s; if (!shifted(q.first, s)) continue; if (partial(q.first, s)) { sheets.push_back({s, {q.first}, {}, true}); continue; } bool have = false; for (auto &k : sheets) if (!k.part && one_surface(k.s, s, 0.1 * tol, L)) { k.of.push_back(q.first); have = true; break; } if (!have) sheets.push_back({s, {q.first}, {}}); }
    std::vector<Body> all; std::vector<Surf<Expr>> cuts; BBox B = m.bbox(b); const V3 mid = (B.lo + B.hi) * 0.5; for (int i = 0; i < 3; i++) B.lo[i] -= far * (1 + 0.013 * i), B.hi[i] += far * (1.007 + 0.017 * i);
    // The sides of the box are sheets as well: no curve ends inside of a piece within it, and what lies outside is left out
    for (int i = 0; i < 6; i++) { V3 n(0, 0, 0), x(0, 0, 0); n[i % 3] = 1; x[(i + 1) % 3] = 1; Surf<Expr> s; s.type = ST::Plane; V3 o = mid; o[i % 3] = i < 3 ? B.lo[i] : B.hi[i - 3]; s.o = E3(o); s.ex = E3(x); s.ey = E3(cross(n, x)); all.push_back(sheet(s, B)); }
    // At a smooth edge the moved surfaces touch and do not divide each other: a sheet across them does
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1]; if (bend(e) || (still(f) && still(g))) continue; Surf<Expr> s; if (!across(e, f, s)) continue; if (std::any_of(cuts.begin(), cuts.end(), [&](const Surf<Expr> &k) { return one_surface(k, s, 0.1 * tol, L); })) continue; cuts.push_back(s); all.push_back(sheet(s, B)); }
    // A smooth edge that ends at a step: above the step the continued face reaches beyond its smooth neighbour below. What is swept there ends in a ledge, normal to the edge at its end
    for (auto &q : fans) for (auto &fan : q.second) { if (std::none_of(fan.begin(), fan.end(), [&](auto &c) { Surf<Expr> s; return !bend(c.e) && across(c.e, ef[c.e][0], s); })) continue;
      for (auto &c : fan) { if (!grows.count(c.e)) continue; Surf<Expr> s; s.type = ST::Plane; s.o = m.vexpr(q.first); const int f = ef[c.e][0], g = ef[c.e][1]; s.ex = unit(normal(f, sg[f], s.o)); const E3 n = normal(g, sg[g], s.o); s.ey = unit(n - s.ex * dot(n, s.ex));
        if (std::any_of(cuts.begin(), cuts.end(), [&](const Surf<Expr> &k) { return one_surface(k, s, 0.1 * tol, L); })) continue; cuts.push_back(s); all.push_back(sheet(s, B)); } }
    if (more) for (auto &q : ef) for (int i : {0, 1}) if (const int f = q.second[i]; t(f) && !t(q.second[1 - i]) && bend(q.first) && m.ev().surf(m.F[f].surf).type != ST::Nurbs) { const Surf<Expr> s = m.surfs[m.F[f].surf];
      if (std::any_of(cuts.begin(), cuts.end(), [&](const Surf<Expr> &k) { return one_surface(k, s, 0.1 * tol, L); }) || std::any_of(sheets.begin(), sheets.end(), [&](const Sheet &k) { return one_surface(k.s, s, 0.1 * tol, L); })) continue; cuts.push_back(s); all.push_back(sheet(s, B)); }
    for (auto &k : sheets) { k.b = k.part ? patch(k.of[0]) : sheet(k.s, B); if (k.b.faces.empty()) continue; for (int f : k.b.faces) { m.F[f].tags = m.F[k.of[0]].tags; } all.push_back(k.b); }
    const Body first = all[0]; all.erase(all.begin()); const Body cut = mk_boolean_many(m, first, all, BoolOp::Fuse);
    std::vector<int> keep; const auto choose = [&] { keep.clear(); last = V3(1e300, 0, 0); for (int f : cut.faces) { const auto &F = m.ev().surf(m.F[f].surf); const std::vector<V2> P = samples(m, f);
      if (const V2 c = P[0]; !B.has(F.eval<double>(c.u, c.v))) continue; int say = -1; for (auto &c : P) { const V3 X = F.eval<double>(c.u, c.v), n = F.normal(c.u, c.v); const int now = within(X + n * eps) != within(X - n * eps); if (say >= 0 && now != say) fail("the distance is too large: moved faces meet in a way that cannot be resolved " + where(X)); say = now; } if (say) keep.push_back(f); } };
    // beside a tangency the next surface can be nearer than the step to both sides: then again with smaller ones
    const double step = eps; for (int turn = 0;; turn++) { strict = turn % 2; eps = step * std::pow(0.1, turn / 2); try { choose(); eps = step; break; } catch (const std::invalid_argument &) { eps = step; if (turn == 5) throw; } }
    if (keep.empty()) { if (z < 0) throw Empty(); fail("the moved faces do not close"); } return mk_unify(m, mk_solid(m, keep)); }

  Body run_all(const Solid &s) {
    read_all(s); std::string why; const bool open = std::any_of(sg.begin(), sg.end(), [&](auto &q) { return !t(q.first); }); for (int turn = 0; turn < (open ? 4 : 2); turn++) { const double k = turn % 2 ? 9.0 : 3.0; more = turn > 1; Body r; try { r = make(k * dmax); } catch (const Empty &) { fail("the distance is too large: nothing is left"); } catch (const std::exception &e) { why = e.what(); if (why.rfind("offset: ", 0) == 0) why = why.substr(8); continue; } const std::vector<Defect> R = defects(m, r, 1e-6 * m.bbox(r).diag()); if (R.empty()) return r; why = "a defect " + where(R[0].at); }
    fail(why.find("too large") != std::string::npos ? why : "the distance is too large: the moved faces do not close (" + why + ")"); }
};

// Offsets with round joints in the same way. The border of what lies nearer than the distance consists of parts of the moved faces, of pipes around the edges and of balls around the corners, each only as far
// as the normals of its face, edge or corner reach: these patches meet along common curves and touch nowhere else. A piece belongs to the border if no place of the solid is nearer than the distance.
struct Rounded : Cells {
  using Cells::Cells;
  // The patch joins its neighbours smoothly, where a common place alone is not enough: it gets the edge `rim_` of the moved face and the arcs and the pole of the patch beside it.
  std::vector<int> arcs;
  Body share(const Body &b, int rim_) {
    std::vector<int> have = arcs; have.push_back(rim_); Body r; for (int f : b.faces) { auto l = m.F[f].loops; for (auto &k : l) for (auto &h : k) { bool found = false; const V3 a = at(m.E[h.e].v0), b = at(m.E[h.e].v1), c = m.epoint(h.e, 0.5);
        for (int q : have) if (norm(m.epoint(q, 0.5) - c) < tol) { const bool same = norm(at(m.E[q].v0) - a) + norm(at(m.E[q].v1) - b) < tol, back = norm(at(m.E[q].v0) - b) + norm(at(m.E[q].v1) - a) < tol; if (same || back) { h = {q, h.rev != back}; found = true; break; } }
        if (found) continue; for (int *v : {&m.E[h.e].v0, &m.E[h.e].v1}) for (int q : have) for (int w : {m.E[q].v0, m.E[q].v1}) if (norm(at(w) - at(*v)) < tol) *v = w; arcs.push_back(h.e); have.push_back(h.e); }
      r.faces.push_back(m.add_face(m.F[f].surf, l, m.F[f].tags)); }
    return r; }
  // A rim narrower than the distance: the pipe around it runs through its own axis. What lies beyond the axis is nearer to the other side of the rim, so each arc ends at the axis, in a pole of the surface.
  // False if the pipe stays on one side of the axis.
  bool clipped(int e, std::vector<Body> &all) {
    side_curves(e); if (!rim.count(e)) return false; const int f = ef[e][0], g = ef[e][1]; radius(f); const Curve<Expr> k = rim[e]; const E3 A = m.vexpr(m.E[e].v0), z = cross(k.ex, k.ey), n[2] = {towards(f, A), towards(g, A)}; const double R = val(k.a), t = val(rad), least = 1e-6 * L; if (R >= t + least) return false;
    if (R > t - least) fail("the distance is the radius of the edge, where a round joint closes to a point " + where(m.E[e]));
    const double w = std::acos(-R / t); double a[2]; for (int i = 0; i < 2; i++) a[i] = std::atan2(dot(val(n[i]), val(z)), dot(val(n[i]), val(k.ex))); const double turn = std::remainder(a[1] - a[0], 2 * PI); bool any = false; std::vector<Body> made; std::vector<int> to;
    for (int i = 0; i < 2; i++) { const double go = i ? -turn : turn; double best = 1e300, at = 0; for (double c : {w, -w}) { double x = std::fmod((c - a[i]) * (go > 0 ? 1 : -1), 2 * PI); if (x < 0) x += 2 * PI; if (x < best) best = x, at = c; } if (best > std::fabs(go)) continue; any = true; if (R + t * std::cos(a[i]) < least) continue;
      const E3 pole = k.o + z * (sqrt(rad * rad - k.a * k.a) * (at > 0 ? 1.0 : -1.0)), x = n[i], q = (pole - A) / rad; Curve<Expr> c; c.type = CT::Ellipse; c.o = A; c.ex = x; c.ey = unit(q - x * dot(x, q)); c.a = c.b = rad; c.t1 = best;
      Body b; b.edges = {m.add_edge(m.add_curve(c), m.add_vertex(A + x * rad), m.add_vertex(pole), 0, best)}; made.push_back(share(mk_revolve(m, b, k.o, k.t1 > 0 ? z : -z, Expr(std::fabs(k.t1)), false), edge(e, i ? g : f))); to.push_back(i ? g : f); }
    // The moved face and the patch belong to one sheet, which is not divided by itself: they touch along the whole rim. Another rim in the same face may cross the first one, and then it is a sheet of its own.
    for (size_t i = 0; i < made.size(); i++) { const Body &b = made[i]; for (int h : b.faces) m.F[h].tags = {"joint"}; BBox x = m.bbox(b); x.grow(10 * tol); auto &with = rims[to[i]]; bool free = true; for (auto &q : with) free = free && (norm(q.first - val(k.o)) < tol || !q.second.hits(x));
      if (free) { with.push_back({val(k.o), x}); auto &s = all[own.at(to[i])].faces; s.insert(s.end(), b.faces.begin(), b.faces.end()); } else all.push_back(b); }
    return any; }
  std::map<int, size_t> own; std::map<int, std::vector<std::pair<V3, BBox>>> rims;      // the sheet of a moved face, and the clipped rims in it

  Body run_all(const Solid &s) {
    if (!prepare(s)) { Body b; b.solids = {s}; return b; } double t = 0; for (auto &q : sg) { if (t && std::fabs(std::fabs(d(q.first)) - t) > 1e-12 * L) fail("round joints need the same distance everywhere when the topology changes"); t = std::fabs(d(q.first)); }
    std::vector<Body> all; auto put = [&](int f) { Body b; b.faces = {f}; all.push_back(b); };
    for (auto &q : sg) { const int f = q.first; if (dead.count(f)) continue; std::vector<std::vector<HE>> l; for (auto &k : lo[f]) { l.emplace_back(); for (auto &h : k) l.back().push_back({edge(h.e, f), h.rev}); } own[f] = all.size(); put(m.add_face(sf[f], l, m.F[f].tags)); }
    for (int e : grows) { if (clipped(e, all)) continue; const Edge E = m.E[e]; const int f = ef[e][0], g = ef[e][1]; if (dead.count(f) || dead.count(g)) fail("a face with a smaller radius of curvature than the distance ends at a sharp edge " + where(E)); section(e, E.v0); section(e, E.v1); const Chain a = cap.at({e, E.v0}), b = cap.at({e, E.v1}); make_pipe(e); put(m.add_face(pipe[e], {{{edge(e, f), false}, b[0], {edge(e, g), true}, back(a[0])}}, {"joint"})); }
    for (auto &q : ball_) put(q.second); if (all.empty()) fail("the distance is too large: nothing is left");
    const Body first = all[0]; all.erase(all.begin()); const Body cut = all.empty() ? first : mk_boolean_many(m, first, all, BoolOp::Fuse); Body old; for (auto &q : sg) old.faces.push_back(q.first); Near N(m, old); std::vector<int> stay;
    for (int f : cut.faces) { const auto &F = m.ev().surf(m.F[f].surf); int say = -1; for (auto &c : samples(m, f)) { const V3 X = F.eval<double>(c.u, c.v); const int now = N.nearest(X, t).d > t - 1e-6 * L && m.classify(s, X, tol) * dir < 0; if (say >= 0 && now != say) fail("the distance is too large: moved faces meet in a way that cannot be resolved " + where(X)); say = now; } if (say) stay.push_back(f); }
    if (stay.empty()) fail("the distance is too large: nothing is left"); return intact(mk_unify(m, mk_solid(m, stay))); }
};
