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
  std::unique_ptr<Inside> part; int side(const V3 &X, double tl) { if (!part) part.reset(new Inside(m, S)); return part->classify(X, tl); }      // of the part: 1 in, 0 on, -1 out

  // One answer for a whole cell. A pointed joint can end where no surface is, so the places in one cell do not always agree. Then the definition leaves a choice between what every joint sweeps (`sure`: nearer than
  // the distance) and what the continued faces bound (`loose`). The cell belongs to the joint if one place is swept and none is beyond the bounds, else it stays out if no place is sure; else there is no answer.
  struct Cut { Body b; BBox B; int more; std::vector<std::pair<int, std::vector<V3>>> holes; std::vector<int> ends; bool wrong[2] = {false, false}; }; std::deque<Cut> done;      // what the attempts have divided; wrong: every piece got one answer, and the body is not the offset
  bool covered(const V3 &X, bool &moving) { const int c = side(X, std::min(tol, 0.2 * eps)); moving = z > 0 ? c < 0 : c > 0; return !moving || swept(X); }
  // The same with the answers of earlier readings and of the same pieces in other divisions: what the loose one does not reach the strict one does not reach either, and both agree about the faces
  std::map<std::array<long long, 4>, char> said; bool covered(const Cut &c, const V3 &X, bool &moving) {
    enum { Still = 1, Out, Face, Joint }; const auto r = [&](double x) { return std::llround(x / (1e-9 * L)); }; const std::array<long long, 4> key{r(X.x), r(X.y), r(X.z), 8 * std::llround(whole_step / eps) + 2 * c.more + single}; const auto it = said.find(key); const char old = it == said.end() ? 0 : it->second;
    if (old) { moving = old != Still; if (old != Joint || !strict) return old != Out; } direct = false; const bool in = covered(X, moving); if (!strict) said[key] = !moving ? Still : !in ? Out : direct ? Face : Joint; return in; }
  bool direct = false; double whole_step = 0;               // direct: the last place was swept by a face, not by a joint
  static double away(const BBox &b, const V3 &X) { double s = 0; for (int i = 0; i < 3; i++) { const double d = std::max({b.lo[i] - X[i], X[i] - b.hi[i], 0.0}); s += d * d; } return std::sqrt(s); }
  int hit = -1; bool sure(const V3 &X) {      // hit: the face that was found last is asked first
    auto by = [&](int f) { if (!t(f)) return false; const double h = high(f, X); if (h < -tol || h > t(f)) return false; const auto &F = m.ev().surf(m.F[f].surf); V2 uv; sdist(F, X, &uv); const V3 P = F.eval<double>(uv.u, uv.v); return std::fabs(norm(X - P) - std::fabs(h)) < 10 * tol && m.locate(f, P, uv, tol) >= 0 && !trimmed(quiet[f], P, X) && seen(P, X); };
    if (hit >= 0 && by(hit)) return true; for (auto &q : sg) if (q.first != hit && by(q.first)) { hit = q.first; return true; }
    for (int e : grows) { double w; const double T = std::min(t(ef[e][0]), t(ef[e][1])) - tol; if (away(m.ebox(ef[e][0]), X) < T && m.eproject(e, X, w, T) < T && !trimmed(near_[e], m.epoint(e, w), X) && seen(m.epoint(e, w), X)) return true; }
    for (auto &q : fans) for (auto &fan : q.second) for (auto &c : fan) if (tip(c.f, q.first) && norm(X - at(q.first)) < t(c.f) - tol && seen(at(q.first), X)) return true; return false; }
  // Can a joint reach X? The nearest place of a face is on its border (not at a smooth edge, where another part of the same wall goes on), X is not farther than the distances from all faces that meet there, and the straight way is free; that another face is nearer does not count
  bool loose(const V3 &X) {
    if (swept(X)) return true; const bool old = strict; strict = !old; last.x = 1e300; bool r = swept(X); strict = old; bounded = false; r = r || swept(X); bounded = true; last.x = 1e300; return r && bounds(X) > 0; }
  // Faces that are pieces of one surface count as one: where a seam divides a cylinder is no property of the part
  std::map<int, int> surface_of; std::map<int, std::vector<int>> on; std::set<int> bent; void pieces() {      // bent: surfaces with an edge or a corner where a joint can start
    if (surface_of.empty()) for (auto &q : sg) { int &r = surface_of[q.first] = q.first; for (auto &k : sg) if (k.first < r && sg[k.first] == q.second && one_surface(m.surfs[m.F[k.first].surf], m.surfs[m.F[q.first].surf], 0.1 * tol, L)) r = k.first; on[r].push_back(q.first); }
    if (bent.empty()) { bent.insert(-1); std::set<int> v; for (auto &q : ef) if (bend(q.first)) v.insert({m.E[q.first].v0, m.E[q.first].v1}); for (auto &q : fans) for (auto &fan : q.second) for (auto &c : fan) if (tip(c.f, q.first)) v.insert(q.first); for (auto &q : ef) if (v.count(m.E[q.first].v0) || v.count(m.E[q.first].v1)) for (int f : q.second) bent.insert(surface_of[f]); } }
  int bounds(const V3 &X) { // the second of the conditions above, from distances alone. Pieces of one surface count as one face; no joint is longer than six distances.
  // The definition is silent, and both answers are allowed, where another face of the same corner is nearer, and past the plane of an open face near by, where the wall may end,
  // but not farther than two distances from every face.
  // 0: not reached, 1: perhaps, 2: certainly in the joint, well within the distances from all faces that meet there
    pieces();
    struct Foot { double D = 1e300, w = 0; int e = -1; }; std::map<int, Foot> near; for (auto &q : sg) { const int f = q.first, r = surface_of[f]; if (!t(f) || (judging && !bent.count(r)) || high(f, X) > t(f)) continue; Foot &k = near[r]; if (k.e >= 0 && away(m.ebox(f), X) > k.D) continue; for (auto &l : lo[f]) for (auto &h : l) { double w; const double D = m.eproject(h.e, X, w, k.D); if (D < k.D) k = {D, w, h.e}; } }
    int r = 0; for (auto &q : near) { const auto &k = q.second; if (k.e < 0 || (!judging && k.D > 6 * t(q.first))) continue; const V3 P = m.epoint(k.e, k.w); std::set<int> fs(ef[k.e].begin(), ef[k.e].end()); bool real = bend(k.e); for (int v : {m.E[k.e].v0, m.E[k.e].v1}) if (norm(at(v) - P) < 10 * tol) for (auto &fan : fans[v]) for (auto &c : fan) fs.insert(c.f), real = real || bend(c.e) || tip(c.f, v);
      if (!real) continue; int below = 0; bool nearer = false;
      // a joint is spanned by the outward normals of its faces, a n + b m with a, b >= 0, and the heights over two of them have the sum (a + b) (1 + n m): a place behind all faces is in none, whatever else the definition leaves open
      if (judging && std::all_of(fs.begin(), fs.end(), [&](int g) { return high(g, X) < -10 * tol; })) continue;
      for (int g : fs) { below += high(g, X) < t(g); if (!t(g) || surface_of[g] == q.first) continue; const auto &F = m.ev().surf(m.F[g].surf); V2 uv; double D = std::fabs(sdist(F, X, &uv)); if (m.locate(g, F.eval<double>(uv.u, uv.v), uv, tol) < 0) { D = 1e300; if (const auto i = near.find(surface_of[g]); i != near.end()) D = i->second.D; } nearer = nearer || D < k.D - 1e-3 * L; }
      if (nearer) { if (below > 1) r = std::max(r, 1); continue; }
      if (k.D <= 1.5 * t(q.first) && std::any_of(fs.begin(), fs.end(), [&](int g) { return !t(g); })) r = std::max(r, 1);      // beside the rim of an open face the wall may end across the face or in the open plane
      bool in = true, past = false; for (int g : fs) in = in && high(g, X) <= t(g) + tol; for (auto &g : sg) if (!in && !t(g.first) && high(g.first, X) * high(g.first, P) < 0) { double D = 3 * dmax, w; for (auto &l : lo[g.first]) for (auto &h : l) D = std::min(D, m.eproject(h.e, X, w, D)); past = past || D < 3 * dmax; }
      // at the corner of an open face the joint of the others may stop at it or go on
      if (judging && !in && !past && k.D <= 6 * t(q.first) && std::any_of(fs.begin(), fs.end(), [&](int g) { return !t(g); }) && std::all_of(fs.begin(), fs.end(), [&](int g) { return !t(g) || high(g, X) <= t(g) + tol; })) past = true;
      in = in || past; for (int i = 1; i < 25 && in; i++) in = z * side(P + (X - P) * (i / 25.0), tol) <= 0; if (!in || !seen(P, X)) continue; bool well = !past && k.D <= 6 * t(q.first);
      // the moved surface of another face near by may cut the joint off, as three moved planes meet at the corner of a skew edge, or the joint goes on beside it
      if (well) for (auto &g : sg) { const int f = g.first; if (!t(f) || fs.count(f) || high(f, X) <= t(f) || high(f, P) >= 0) continue; V2 uv; const auto &F = m.ev().surf(m.F[f].surf); double D = std::fabs(sdist(F, P, &uv)), w; if (m.locate(f, F.eval<double>(uv.u, uv.v), uv, tol) < 0) { D = 1e300; for (auto &l : lo[f]) for (auto &h : l) D = std::min(D, m.eproject(h.e, P, w, D)); } if (D < k.D) { well = false; break; } }
      for (int g : fs) well = well && t(g) > 0 && high(g, X) < 0.98 * t(g) && high(g, X) > 0.2 * k.D; r = std::max(r, well ? 2 : 1); }
    if (r == 1 && !judging && std::none_of(near.begin(), near.end(), [&](auto &q) { return q.second.D < 2 * t(q.first); })) r = 0; return r; }
  // Is the body what the definition says at places all around the edges, where the two conditions agree? This does not use swept(), which has decided about the cells
  bool agrees(const Body &r) {
    std::deque<Inside> now; for (auto &q : r.solids) now.emplace_back(m, q);
    unsigned long long k = 88172645463325252ull; auto u = [&] { k ^= k << 13; k ^= k >> 7; k ^= k << 17; return double(k >> 11) / 9007199254740992.0; }; auto good = [&](const V3 &X) { bool moving; covered(X, moving); const int say = !moving || sure(X) ? 2 : bounds(X); const bool low = say == 2, up = say > 0; if (low != up) return true; int in = 0; for (auto &q : now) in = std::max(in, q.classify(X, tol) + 1); return in == 1 || (in == 2) == (z > 0 ? low : !low); };
    BBox B = m.bbox(b); B.grow(z > 0 ? 1.5 * dmax : 0); for (int i = 0; i < 1000; i++) if (!good(V3(B.lo.x + u() * (B.hi.x - B.lo.x), B.lo.y + u() * (B.hi.y - B.lo.y), B.lo.z + u() * (B.hi.z - B.lo.z)))) return false;
    const double part[] = {0.5, 0.85, 0.97, 1.03, 1.2, 1.6}; int n = 0; auto about = [&](const V3 &X, const V3 &N) { return X + N * (dmax * part[n++ % 6]) + V3(2 * u() - 1, 2 * u() - 1, 2 * u() - 1) * (0.3 * dmax); };
    for (auto &q : ef) for (int i = 0; i < 60; i++) { const V3 X = m.epoint(q.first, u()), N = outward(q.second[0], sg[q.second[0]], X) * u() + outward(q.second[1], sg[q.second[1]], X) * u(); if (!good(about(X, unit(N) * z))) return false; }
    for (auto &q : sg) { const Facets &F = m.facets(q.first); const auto &G = m.ev().surf(m.F[q.first].surf); for (int i = 0; i < 60; i++) { const auto &k = F.t[size_t(u() * F.t.size())]; double a = u(), b = u(); if (a + b > 1) a = 1 - a, b = 1 - b; const V2 c = F.uv[k[0]] * (1 - a - b) + F.uv[k[1]] * a + F.uv[k[2]] * b; if (!good(about(G.eval<double>(c.u, c.v), G.normal(c.u, c.v) * (q.second * z)))) return false; } }
    return true; }
  bool judging = false;                                     // then a doubtful place stays doubtful, however far away
  // What the definition says of a place, by distances alone: 2 it belongs to the layer, 0 it does not, 1 the definition leaves a choice.
  // Past the plane of an open face the wall may end, but only near that face.
  int says(const V3 &X) {
    bool moving; { const int c = side(X, tol); moving = z > 0 ? c < 0 : c > 0; } if (!moving) return 2; if (!sure(X)) if (const int r = joints ? 0 : bounds(X); r < 2) return r;
    for (auto &q : sg) if (!t(q.first) && high(q.first, X) > 0) { double D = 3 * dmax, w; for (auto &l : lo[q.first]) for (auto &h : l) D = std::min(D, m.eproject(h.e, X, w, D)); if (D < 3 * dmax) return 1; } return 2; }
  // Does the definition give the other answer as well in the cell around X, which no surface and no moved surface divides? A pointed joint can end where no surface is; then a body
  // whose border are the moved faces takes the whole cell or nothing of it, and both are right. What is nearer than the distance to a face is no matter of joints.
  bool undivided(const V3 &X, int say) {
    if (joints || sure(X)) return false; unsigned long long k = 88172645463325252ull; auto u = [&] { k ^= k << 13; k ^= k >> 7; k ^= k << 17; return double(k >> 11) / 9007199254740992.0; };
    struct Side { int f; bool out, past; }; std::vector<Side> here; for (auto &q : sg) { const double h = high(q.first, X); here.push_back({q.first, h > 0, h > t(q.first)}); }
    auto same = [&](const V3 &Y) { for (auto &q : here) { const double h = high(q.f, Y); if ((h > 0) != q.out || (h > t(q.f)) != q.past) return false; } return true; };
    for (int i = 0; i < 1500; i++) { const V3 v = V3(2 * u() - 1, 2 * u() - 1, 2 * u() - 1), Y = X + v * (dmax * (i % 3 == 0 ? 1.5 : i % 3 == 1 ? 0.5 : 0.15)); if (!same(Y)) continue; bool way = true; for (int j = 1; j < 40 && way; j++) way = same(X + (Y - X) * (j / 40.0)); if (way && says(Y) == 2 - say) return true; }
    return false; }
  // Every wrong piece of a body has a wrong border, which consists of faces of the body. So places on both sides of all its faces find it: the first one that disagrees, or nothing.
  // r should still consist of the pieces of the Boolean: a wrong one that is small would hide in a large united face
  bool honest(const Body &r, V3 &bad, int many = 0) {      // many: so many places for each face as well, for results that were not decided at every place
    const auto keep = ends; ends.clear(); judging = true; bool ok = true; const double step = std::min(2e-3 * L, 0.05 * dmax);
    auto good = [&](const V3 &X, bool in) { if (in == (z > 0) && sure(X)) return true; const int say = says(X); if (say == 1 || in == (z > 0 ? say == 2 : say == 0)) return true;
      int now = -1; for (auto &s : r.solids) now = std::max(now, m.classify(s, X, tol)); if (now != (in ? 1 : -1) || undivided(X, say)) return true; bad = X; return false; };      // past a thin part the place is on its other side
    auto look = [&](int f, int sign, const V2 &c, double h) { const auto &F = m.ev().surf(m.F[f].surf); const V3 X = F.eval<double>(c.u, c.v), N = F.normal(c.u, c.v) * double(sign); return good(X - N * h, true) && good(X + N * h, false); };
    // up to n places spread over the area of a face, of those that `wanted` picks
    auto spread = [&](const FaceUse &u, int n, auto wanted) { const Facets &T = m.facets(u.f); const auto &F = m.ev().surf(m.F[u.f].surf); std::vector<double> A{0}; for (auto &k : T.t) A.push_back(A.back() + norm(cross(T.x[k[1]] - T.x[k[0]], T.x[k[2]] - T.x[k[0]]))); int asked = 0;
      for (int i = 0; i < 10 * n && asked < n && ok; i++) { const double w = std::fmod(0.5 + i * 0.6180339887, 1) * A.back(); const auto &k = T.t[std::min(A.size() - 2, size_t(std::upper_bound(A.begin(), A.end(), w) - A.begin()) - 1)]; double a = std::fmod(0.5 + i * 0.7548776662, 1), b = std::fmod(0.5 + i * 0.5698402910, 1); if (a + b > 1) a = 1 - a, b = 1 - b;
        const V2 c = T.uv[k[0]] * (1 - a - b) + T.uv[k[1]] * a + T.uv[k[2]] * b; if (wanted(F.eval<double>(c.u, c.v))) asked++, ok = look(u.f, u.sign, c, step * (i % 3 + 1)); } };
    for (auto &s : r.solids) for (auto &h : s.shells) for (auto &u : h) if (ok) { const auto &F = m.ev().surf(m.F[u.f].surf); const auto P = samples(m, u.f); for (size_t i = P.size() == 3 && F.type == ST::Plane; i < P.size(); i++) ok = ok && look(u.f, u.sign, P[i], step); if (many) spread(u, many, [](const V3 &) { return true; });
      // a face in the plane of an open one ends the layers there: far from the open face they go on
      if (ok && F.type == ST::Plane) for (auto &q : sg) { if (t(q.first) || m.ev().surf(m.F[q.first].surf).type != ST::Plane) continue; const Facets &T = m.facets(u.f); bool on = true; for (int i : T.t[0]) on = on && std::fabs(high(q.first, T.x[i])) < tol; if (!on) continue;
        spread(u, 60, [&](const V3 &X) { double D = 3 * dmax, w; for (auto &l : lo[q.first]) for (auto &h : l) D = std::min(D, m.eproject(h.e, X, w, D)); return !(D < 3 * dmax); }); break; } }
    ends = keep; judging = false; return ok; }
  // The other way round: a piece that is missing leaves no face of its own, only a hole that nobody cut into a large face (the hollow of a boss, closed at its foot). So places at the distance from
  // every moved face of the part itself, a little before and behind it, have to be on the side of r that the definition gives them.
  bool complete(const Body &r, V3 &bad, int n) {
    const auto keep = ends; ends.clear(); judging = true; bool ok = true; const double step = std::min(2e-3 * L, 0.05 * dmax);
    for (auto &q : sg) { const double d = t(q.first); if (!d || !ok) continue; const Facets &T = m.facets(q.first); const auto &F = m.ev().surf(m.F[q.first].surf); std::vector<double> A{0}; for (auto &k : T.t) A.push_back(A.back() + norm(cross(T.x[k[1]] - T.x[k[0]], T.x[k[2]] - T.x[k[0]])));
      for (int i = 0; i < n && ok; i++) { const double w = std::fmod(0.5 + i * 0.6180339887, 1) * A.back(); const auto &k = T.t[std::min(A.size() - 2, size_t(std::upper_bound(A.begin(), A.end(), w) - A.begin()) - 1)]; double a = std::fmod(0.5 + i * 0.7548776662, 1), b = std::fmod(0.5 + i * 0.5698402910, 1); if (a + b > 1) a = 1 - a, b = 1 - b;
        const V2 c = T.uv[k[0]] * (1 - a - b) + T.uv[k[1]] * a + T.uv[k[2]] * b; const V3 X = F.eval<double>(c.u, c.v), N = F.normal(c.u, c.v) * double(q.second * z);
        for (double h : {-step, step}) { const V3 Y = X + N * (d + h); int now = -1; for (auto &s : r.solids) now = std::max(now, m.classify(s, Y, tol)); if (now == 0) continue; const bool in = now > 0; if (in == (z > 0) && sure(Y)) continue;
          const int say = says(Y); if (say == 1 || in == (z > 0 ? say == 2 : say == 0) || undivided(Y, say)) continue; bad = Y; ok = false; break; } } }
    ends = keep; judging = false; return ok; }
  // the pieces between a cell that is covered and one that is not
  std::vector<int> between_cells(Cut &c, bool reading) {
    holes = c.holes; ends = c.ends; more = c.more; strict = reading; last = V3(1e300, 0, 0); std::map<int, int> nr; std::vector<int> fs; struct Use { int f; double a; bool rev; }; std::map<int, std::vector<Use>> at_edge;
    for (int f : c.b.faces) { const V2 q = m.interior_uv(f); if (!c.B.has(m.ev().surf(m.F[f].surf).eval<double>(q.u, q.v))) continue; nr[f] = (int)fs.size(); fs.push_back(f); for (auto &l : m.F[f].loops) for (auto &h : l) at_edge[h.e].push_back({f, 0, h.rev}); }
    std::vector<int> up(2 * fs.size()); for (size_t i = 0; i < up.size(); i++) up[i] = (int)i; auto root = [&](int i) { while (up[i] != i) i = up[i] = up[up[i]]; return i; };      // 2 i: the side of the normal of the piece i, 2 i + 1: the other one
    for (auto &q : at_edge) { const int e = q.first; const V3 X = m.epoint(e, 0.5), T = unit(m.etangent(e, 0.5)); V3 x, y; const double step = std::min(1e-3 * L, 0.05 * m.E[e].len);
      for (auto &u : q.second) { const auto &F = m.ev().surf(m.F[u.f].surf); const V2 a = project(F, X); const V3 d = cross(F.normal(a.u, a.v), T) * (u.rev ? -1. : 1.); const V2 b = project(F, X + d * step); V3 r = F.eval<double>(b.u, b.v) - X; r = r - T * dot(r, T); if (&u == &q.second[0]) x = unit(r), y = cross(T, x); u.a = std::atan2(dot(r, y), dot(r, x)); if (u.a < -1e-12) u.a += 2 * PI; }      // slightly beside the edge, where faces that touch there have parted
      std::sort(q.second.begin(), q.second.end(), [](const Use &a, const Use &b) { return a.a < b.a; }); const size_t n = q.second.size(); for (size_t i = 0; i < n; i++) { const Use &a = q.second[i], &b = q.second[(i + 1) % n]; up[root(2 * nr[a.f] + (a.rev ? 1 : 0))] = root(2 * nr[b.f] + (b.rev ? 0 : 1)); } }
    struct Vote { V3 X; bool in, moving; }; std::map<int, std::vector<Vote>> votes; std::map<int, bool> say;
    for (int f : fs) { const auto &F = m.ev().surf(m.F[f].surf); int i = -1; for (auto &p : samples(m, f)) { i++; for (int k : {0, 1}) { Vote v; v.X = F.eval<double>(p.u, p.v) + F.normal(p.u, p.v) * (k ? -eps : eps); v.in = covered(c, v.X, v.moving); votes[root(2 * nr[f] + k)].push_back(v); } } }
    for (auto &q : votes) { bool any = false, all = true; for (auto &v : q.second) any = any || v.in, all = all && v.in; bool in = any; const Vote *bad = nullptr;
      if (any && !all) { for (auto &v : q.second) if (!v.in && !loose(v.X)) { in = false; bad = &v; break; } if (!in) for (auto &v : q.second) if (v.in && (!v.moving || sure(v.X))) fail("the distance is too large: moved faces meet in a way that cannot be resolved " + where(bad->X)); } say[q.first] = in; }
    std::vector<int> r; for (int f : fs) if (say[root(2 * nr[f])] != say[root(2 * nr[f] + 1)]) r.push_back(f); if (r.empty()) fail("the moved faces do not close"); return r; }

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
  bool seen(const V3 &P, const V3 &X) { if (plugged(P, X)) return false; for (double w : {0.95, 0.02, 0.5, 0.75, 0.25, 0.1}) if (z * side(P + (X - P) * w, tol) > 0) return false; return true; }      // the straight way lies on the side to which the faces move
  // Does an edge or a corner between the faces fs still reach X at the distance D? Past a pointed one the continued faces run on over the whole part. It has to be the nearest place of one of them,
  // and no foot of X on the others may be nearer: the way from there is blocked. Both readings are tried; `strict`: it has to be the nearest place of all of them.
  bool single = false;                                      // the faces at the edge alone, without the other pieces of their surfaces
  bool strict = false, bounded = true;                      // bounded = false: neither this nor the end of an edge counts, see loose()
  std::map<int, std::pair<double, bool>> reach; V3 last{1e300, 0, 0};       // distance of the face; is it at the inner side of the face?
  bool reaches(const std::vector<int> &fs, const V3 &X, double D) {
    if (!bounded) return true;
    if (norm(X - last) > 0) reach.clear(), last = X; bool any = false;
    pieces(); for (int f0 : fs) { const int f = single ? f0 : surface_of[f0]; const std::vector<int> &same = single ? fs : on[f]; auto it = reach.find(f); if (it == reach.end()) { const auto &F = m.ev().surf(m.F[f].surf); V2 uv; double r = std::fabs(sdist(F, X, &uv)), w; bool in = false; const V3 P = F.eval<double>(uv.u, uv.v);
        for (int g : same) in = in || (!single || g == f) && m.locate(g, P, g == f ? uv : project(m.ev().surf(m.F[g].surf), P), tol) >= 0;
        if (!in) { r = 1e300; for (int g : same) if (!single || g == f) for (auto &l : lo[g]) for (auto &e : l) r = std::min(r, m.eproject(e.e, X, w, r)); } it = reach.emplace(f, std::make_pair(r, in)).first; }
      if (D <= it->second.first + tol) any = true; else if (strict || it->second.second) return false; }
    return any; }
  std::map<int, std::vector<int>> quiet;                    // faces that stay beside a face
  V3 into(int e, int f, double w, V3 *T = nullptr) { HE he{e, false}; for (auto &l : lo[f]) for (auto &h : l) if (h.e == e) he = h; const V3 k = unit(m.etangent(e, w)); if (T) *T = k; return cross(outward(f, sg[f], m.epoint(e, w)), k * (he.rev ? -1. : 1.)); }
  // Where a smooth seam crosses the end of an edge, as at a rounded corner with draft, the next face takes over in the plane of the seam and its normal; that need not be normal to the edge.
  struct Seam { int f, next; V3 o, n; }; std::map<int, std::vector<Seam>> seams;
  bool beyond(int e, int f, const V3 &X) { if (auto it = seams.find(e); it != seams.end()) for (auto &q : it->second) if (q.f == f && dot(X - q.o, q.n) > 0) return high(q.next, X) > t(q.next); return high(f, X) > t(f); }
  bool swept(const V3 &X) {
    for (auto &q : sg) { const int f = q.first; if (!t(f)) continue; const double h = high(f, X); if (h < -tol || h > t(f)) continue; const auto &F = m.ev().surf(m.F[f].surf); V2 uv; sdist(F, X, &uv); const V3 P = F.eval<double>(uv.u, uv.v); if (std::fabs(norm(X - P) - std::fabs(h)) > 10 * tol) continue;
      if (m.locate(f, P, uv, tol) >= 0 && !trimmed(quiet[f], P, X) && seen(P, X)) { direct = true; return true; } }
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1]; if (!grows.count(e)) continue; if (beyond(e, f, X) || beyond(e, g, X)) continue; double w; const double D = m.eproject(e, X, w); const V3 P = m.epoint(e, w), r = X - P; if (bounded && std::fabs(dot(r, unit(m.etangent(e, w)))) > 1e-6 * D + tol) continue; const V3 a = into(e, f, w), b = into(e, g, w);
      if (dot(r, a) > 1e-7 * D + tol || dot(r, b) > 1e-7 * D + tol) continue; if (reaches({f, g}, X, norm(r)) && !trimmed(near_[e], P, X) && seen(P, X)) return true; }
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

  void read_all(const Solid &s) {
    S = s; part.reset(); read(s); for (auto &q : dist) if (val(q.second) != 0) { const double k = val(q.second) > 0 ? 1 : -1; if (z && z != k) fail("faces that move in and out cannot be combined when the topology changes"); z = k; } eps = 5 * tol;                 // next to a tangency the moved surfaces are close to each other
   
    for (auto &q : sg) { const int f = q.first; const V2 c = m.interior_uv(f); const auto &F = m.ev().surf(m.F[f].surf); const V3 X = F.eval<double>(c.u, c.v), n = F.normal(c.u, c.v) * double(q.second); out[f] = level(F, X + n * eps) > level(F, X - n * eps) ? 1 : -1; }
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1], c = bend(e); if (!c && std::fabs(d(f) - d(g)) > 1e-12 * L) fail("faces that join smoothly need the same distance " + where(m.E[e])); if ((c == 2 || c == z) && (t(f) || t(g))) grows.insert(e); if (c == -z && !t(f) != !t(g)) run[e] = t(f) ? std::make_pair(f, g) : std::make_pair(g, f); }
    for (int e : grows) for (int v : {m.E[e].v0, m.E[e].v1}) for (auto &fan : fans[v]) for (auto &c : fan) if (!bend(c.e)) for (int i : {0, 1}) { const int f = ef[c.e][i]; if (f != ef[e][0] && f != ef[e][1]) continue;
      const V3 n = -into(c.e, f, m.E[c.e].v0 == v ? 0 : 1); if (std::fabs(dot(n, unit(m.etangent(e, m.E[e].v0 == v ? 0 : 1)))) > 0.5) seams[e].push_back({f, ef[c.e][1 - i], at(v), n}); }
    std::map<int, std::set<int>> meet; std::map<int, std::set<int>> next; for (auto &q : ef) if (bend(q.first) == z) for (int i : {0, 1}) next[q.second[i]].insert(q.second[1 - i]); for (auto &q : fans) for (auto &fan : q.second) for (auto &c : fan) if (!t(c.f)) meet[q.first].insert(c.f);
    for (auto &q : ef) { std::set<int> k; for (int v : {m.E[q.first].v0, m.E[q.first].v1}) if (meet.count(v)) for (int g : meet[v]) if (g != q.second[0] && g != q.second[1] && (next[g].count(q.second[0]) || next[g].count(q.second[1]))) k.insert(g); near_[q.first] = {k.begin(), k.end()}; for (int i : {0, 1}) if (!t(q.second[i]) && t(q.second[1 - i]) && bend(q.first) == z) quiet[q.second[1 - i]].push_back(q.second[i]); } }

  // Does the way from P to X leave through a hole of a plane face that stays? A pocket whose rim is open ends there, whatever moves inside.
  std::vector<std::pair<int, std::vector<V3>>> holes; std::vector<int> ends; int more = 0;      // ends: open planes with the whole part on one side; more: unmoved neighbours of open faces divide as well, and the layer ends at these planes everywhere (1) or nowhere (2)
  bool plugged(const V3 &P, const V3 &X) {
    for (int g : ends) if (high(g, X) > eps * 1e-3) return true;
    for (auto &q : holes) { const double a = high(q.first, P), b = high(q.first, X); if (!(b > eps * 1e-3) || a > tol) continue; const V3 C = P + (X - P) * (a < 0 ? a / (a - b) : 0.0), n = m.F[q.first].surf >= 0 ? unit(cross(m.ev().surf(m.F[q.first].surf).ex, m.ev().surf(m.F[q.first].surf).ey)) : V3(); double turn = 0;
      for (size_t i = 0; i < q.second.size(); i++) { const V3 u = q.second[i] - C, w = q.second[(i + 1) % q.second.size()] - C; turn += std::atan2(dot(cross(u, w), n), dot(u, w)); } if (std::fabs(turn) > 3) return true; } return false; }

  void rims() {                                             // what ends the layers at open planes
    holes.clear(); ends.clear(); for (auto &q : sg) { const int f = q.first; if (t(f) || m.ev().surf(m.F[f].surf).type != ST::Plane) continue;
      if (more == 1 && z > 0) { bool one = true; for (auto &k : sg) for (const V3 &x : m.facets(k.first).x) one = one && high(f, x) < tol; if (one) ends.push_back(f); }
      if (lo[f].size() < 2) continue; std::vector<std::vector<V3>> k; std::vector<double> A; const auto &F = m.ev().surf(m.F[f].surf); const V3 n = cross(F.ex, F.ey);
      for (auto &l : lo[f]) { std::vector<V3> x; V3 s(0, 0, 0); for (auto &h : l) for (int i = 0; i < 16; i++) x.push_back(m.epoint(h.e, h.rev ? 1 - i / 16.0 : i / 16.0)); for (size_t i = 0; i < x.size(); i++) s = s + cross(x[i] - x[0], x[(i + 1) % x.size()] - x[0]); A.push_back(std::fabs(dot(s, n))); k.push_back(x); }
      for (size_t i = 0; i < k.size(); i++) if (i != size_t(std::max_element(A.begin(), A.end()) - A.begin())) holes.push_back({f, k[i]}); } }

  void divide(double far) {                                 // all sheets and the sides of the box, fused; far: from the part to the sides of the box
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
    const Body first = all[0]; all.erase(all.begin()); const Body cut = mk_boolean_many(m, first, all, BoolOp::Fuse); done.push_back({cut, B, more, holes, ends}); }

  Body choose(Cut &c0) {                                    // the pieces with the layer on one side only
    const Body &cut = c0.b; const BBox &B = c0.B;
    int stuck = -1; std::vector<int> keep; const auto pick = [&] { keep.clear(); last = V3(1e300, 0, 0); std::vector<int> order = cut.faces; if (stuck >= 0) order.insert(order.begin(), stuck);      // where the last choice failed this one fails first
      for (size_t i = 0; i < order.size(); i++) { const int f = order[i]; const auto &F = m.ev().surf(m.F[f].surf); const std::vector<V2> P = samples(m, f);
      if (const V2 c = P[0]; !B.has(F.eval<double>(c.u, c.v))) continue; int say = -1; for (size_t j = 0; j < P.size(); j++) { const V2 &c = P[j]; const V3 X = F.eval<double>(c.u, c.v), n = F.normal(c.u, c.v); bool moving; const int now = covered(c0, X + n * eps, moving) != covered(c0, X - n * eps, moving); if (say >= 0 && now != say) { stuck = f; fail("the distance is too large: moved faces meet in a way that cannot be resolved " + where(X)); } say = now; } if (say && (f != stuck || i)) keep.push_back(f); } };
    // beside a tangency the next surface can be nearer than the step to both sides: then again with smaller ones
    const double step = eps; for (int turn = 0;; turn++) { strict = turn % 2; eps = step * std::pow(0.1, turn / 2); try { pick(); eps = step; break; } catch (const std::invalid_argument &) { eps = step; if (turn == 5) throw; } }
    if (keep.empty()) { if (z < 0) throw Empty(); fail("the moved faces do not close"); } return mk_solid(m, keep); }

  // Ways to the body, from the usual one on; the first body that the definition confirms is taken. A division serves all readings.
  Body run_all(const Solid &s) {
    read_all(s); pieces(); std::string why; const double step = whole_step = eps; const bool open = std::any_of(sg.begin(), sg.end(), [&](auto &q) { return !t(q.first); }), several = std::any_of(on.begin(), on.end(), [](auto &q) { return q.second.size() > 1; });
    // Two sizes of the box; with open faces their unmoved neighbours as well. Of 2000 requests no other size made one that these did not make
    struct Way { double far; int more, cut; }; std::vector<Way> ways{{3, 0, -1}, {9, 0, -1}}; if (open) ways.push_back({3, 1, -1}), ways.push_back({3, 2, -1}); Body found;
    auto say = [&](const std::exception &e) { why = e.what(); if (why.rfind("offset: ", 0) == 0) why = why.substr(8); };
    auto pick = [&](Way &w, bool alone) { more = w.more; single = alone; if (w.cut == -2) return false; try { if (w.cut < 0) { w.cut = -2; rims(); if (more == 2 && ways[2].cut >= 0) { const Cut &o = done[ways[2].cut]; done.push_back({o.b, o.B, more, holes, ends, {}}); } else divide(w.far * dmax); w.cut = (int)done.size() - 1; }
        Cut &c = done[w.cut]; holes = c.holes; ends = c.ends; const Body raw = choose(c); V3 at; const bool ok = honest(raw, at, 30) && complete(raw, at, 16); if (!ok) { c.wrong[alone] = true; why = "the moved faces do not close " + where(at); return false; }
        found = mk_unify(m, raw); const std::vector<Defect> R = defects(m, found, 1e-6 * m.bbox(found).diag()); if (R.empty()) return true; why = "a defect " + where(R[0].at); } catch (const Empty &) { fail("the distance is too large: nothing is left"); } catch (const std::exception &e) { say(e); } return false; };
    // Read as cells. Where the definition leaves a choice, rounding must not make it: all divisions, both readings and other steps have to give one volume. Smaller steps only confirm.
    // 1: found, 0: no body, 2: more than one. Whether layers end at the plane of an open face (kind) is a choice too, and never mixed
    std::vector<double> given_up;                           // volumes of bodies that are not the offset
    auto cells = [&](int kind, bool alone) { single = alone; found = Body(); std::vector<int> same; double V = 0; bool two = false;
      for (auto &c : done) { if (c.more != kind || c.wrong[alone]) continue; int good = 0; std::vector<int> no; for (int k = 0; k < 4 && !two && (k < 2 || good); k++) { eps = step * (k > 1 ? 0.2 : 1);
          try { const std::vector<int> now = between_cells(c, k % 2); if (now == same) { good++; continue; } if (now == no) continue; const Body raw = mk_solid(m, now); const double v = props(m, raw, 3, V3(0, 0, 0), false).v[0]; if (!same.empty() && std::fabs(v / V - 1) <= 1e-9) { good++; continue; }
            if (std::any_of(given_up.begin(), given_up.end(), [&](double w) { return std::fabs(v / w - 1) <= 1e-9; })) continue; Body r; 
            if (V3 at; !honest(raw, at) || !complete(raw, at, 16) || (r = mk_unify(m, raw), !agrees(r)) || !honest(r, at, 100) || !defects(m, r, 1e-6 * m.bbox(r).diag()).empty()) { no = now; given_up.push_back(v); continue; }
            good++; if (same.empty()) found = r, V = v, same = now; else two = true; } catch (const std::exception &) {} } }
      eps = step; return two ? 2 : same.empty() ? 0 : 1; };
    // the faces at an edge alone, as long as this gives a body
    for (auto &w : ways) if (w.more < 2 && pick(w, true)) return found; const std::string first = why; int n[3];
    for (int k : {0, 1}) { n[k] = cells(k, true); if (n[k] == 1) return found; if (n[k] == 2 && (!several || cells(k, false) != 1)) fail("the distance is too large: moved faces meet in more than one way" + (first.find(" near") == std::string::npos ? "" : first.substr(first.find(" near")))); if (n[k] == 2) return found; }
    // all pieces of a surface as one face; and layers that go on beyond the plane of an open face
    for (auto &w : ways) if (w.more == 2 ? pick(w, true) : several && !w.more && pick(w, false)) return found; if (open && cells(2, true) == 1) return found;
    fail(first.find("too large") != std::string::npos ? first : "the distance is too large: the moved faces do not close (" + first + ")"); }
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

  // A cone that ends at its tip before it reaches a narrow rim: the moved face goes on to the tip, where its seams meet. False if nothing is left of it, or if the rim is no complete circle
  bool to_tip(int f, std::vector<std::vector<HE>> &l) {
    int ends = -1; std::set<int> V; for (auto &k : lo[f]) for (auto &h : k) if (side_curves(h.e); lost.count({h.e, f})) V.insert(m.E[h.e].v0), V.insert(m.E[h.e].v1); if (V.empty()) return true; if (m.surfs[m.F[f].surf].type == ST::Apex) return false;      // the cone up to its tip is narrower than its rim
    for (auto &k : lo[f]) for (auto &h : k) if (!lost.count({h.e, f})) { const Edge &E = m.E[h.e]; const bool a = V.count(E.v0), b = V.count(E.v1); if (a && b) return false; if (!a && !b) continue; if (bend(h.e)) fail("a cone ends at its tip beside a sharp edge " + where(E)); if (ends < 0) { const Surf<Expr> &s = m.surfs[sf.at(f)]; ends = m.add_vertex(s.o - s.ez * (s.a / s.b)); } crown[{h.e, a ? E.v0 : E.v1}] = ends; }
    // As mk_revolve makes a tip: the normal of its chart points to the axis, that of a cone away from it, so the outline goes the other way round; and ex shows to the middle of the face, away from the cut of the angle, with the window of the chart around it
    if (ends < 0) return false; Surf<Expr> s = m.surfs[sf.at(f)]; s.o = s.o - s.ez * (s.a / s.b); if (val(s.b) < 0) s.ez = -s.ez, s.ey = -s.ey, s.b = -s.b; s.type = ST::Apex; s.a = atan(s.b); s.b = Expr(0.0); s.u0 = 0; s.u1 = 1; s.v0 = -1; s.v1 = 1;
    { const V3 x = val(s.ex), y = val(s.ey), o = val(s.o); const auto &F = m.ev().surf(m.F[f].surf); auto angle = [&](const V3 &P) { return std::atan2(dot(P - o, y), dot(P - o, x)); }; const V2 c = m.interior_uv(f); const double mid = angle(F.eval<double>(c.u, c.v)); double low = 0, high = 0;
      for (auto &k : lo[f]) for (auto &h : k) for (int i = 0; i <= 8; i++) { const double g = std::remainder(angle(m.epoint(h.e, i / 8.0)) - mid, 2 * PI); low = std::min(low, g), high = std::max(high, g); } const double g = mid + (low + high) / 2; const E3 ex = s.ex * std::cos(g) + s.ey * std::sin(g); s.ey = s.ey * std::cos(g) - s.ex * std::sin(g); s.ex = ex; } sf[f] = m.add_surf(s); for (auto &k : lo[f]) { l.emplace_back(); for (auto &h : k) if (!lost.count({h.e, f})) put_side(l.back(), {edge(h.e, f), h.rev}); std::reverse(l.back().begin(), l.back().end()); for (auto &h : l.back()) h.rev = !h.rev; } return true; }

  Body run_all(const Solid &s) {
    whole = true; if (!prepare(s)) { Body b; b.solids = {s}; return b; } double t = 0; for (auto &q : sg) { if (t && std::fabs(std::fabs(d(q.first)) - t) > 1e-12 * L) fail("round joints need the same distance everywhere when the topology changes"); t = std::fabs(d(q.first)); }
    std::vector<Body> all; auto put = [&](int f) { Body b; b.faces = {f}; all.push_back(b); };
    for (int e : grows) { side_curves(e); if (strips.count(e)) make_pipe(e); } unfold(); for (Row &R : rows) divide(R, [&](int e, int f) { return edge(e, f); });      // folds divide the edges of the moved faces as well
    for (auto &q : sg) { const int f = q.first; if (dead.count(f)) continue; std::vector<std::vector<HE>> l; if (!to_tip(f, l)) { dead.insert(f); continue; } if (l.empty()) for (auto &k : lo[f]) { l.emplace_back(); for (auto &h : k) { put_side(l.back(), {edge(h.e, f), h.rev}); if (const auto i = ins.find({f, h.rev ? m.E[h.e].v0 : m.E[h.e].v1, h.e}); i != ins.end()) l.back().insert(l.back().end(), i->second.begin(), i->second.end()); } } own[f] = all.size(); put(m.add_face(sf[f], l, m.F[f].tags)); }
    for (int e : grows) { if (clipped(e, all)) continue; const Edge E = m.E[e]; const int f = ef[e][0], g = ef[e][1]; section(e, E.v0); section(e, E.v1); const Chain a = cap.at({e, E.v0}), b = cap.at({e, E.v1}); make_pipe(e); if (!row_of.count(e)) put(m.add_face(pipe[e], {{{edge(e, f), false}, b[0], {edge(e, g), true}, back(a[0])}}, {"joint"})); }
    for (Row &R : rows) { Body b; b.faces = pipe_faces(R); all.push_back(b); }      // one sheet, which is not divided by itself: its parts share the curve where they cross
    for (auto &q : ball_) put(q.second); for (int f : caps) put(f); if (all.empty()) fail("the distance is too large: nothing is left");
    // The time of the Boolean grows with the spline patches: with 360 rows of control points it took 4 s, with 900 more than 100
    int rows_ = 0; for (auto &b : all) for (int f : b.faces) if (const auto &S = m.surfs[m.F[f].surf]; S.type == ST::Nurbs) rows_ += S.nu; if (rows_ > 600) fail("the round joints along bent edges have too many pieces for a new topology");
    const Body first = all[0]; all.erase(all.begin()); const Body cut = all.empty() ? first : mk_boolean_many(m, first, all, BoolOp::Fuse); Body old; for (auto &q : sg) old.faces.push_back(q.first); Near N(m, old); std::vector<int> stay;
    for (int f : cut.faces) { const auto &F = m.ev().surf(m.F[f].surf); int say = -1; for (auto &c : samples(m, f)) { const V3 X = F.eval<double>(c.u, c.v); const int now = N.nearest(X, t).d > t - 1e-6 * L && m.classify(s, X, tol) * dir < 0; if (say >= 0 && now != say) fail("the distance is too large: moved faces meet in a way that cannot be resolved " + where(X)); say = now; } if (say) stay.push_back(f); }
    if (stay.empty()) fail("the distance is too large: nothing is left"); raw = mk_solid(m, stay); return intact(mk_unify(m, raw)); }
};
