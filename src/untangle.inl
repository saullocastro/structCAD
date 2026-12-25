  // ------------------------------------------------------------ edges of a face whose polygons cross in the chart
  // Two edges that touch, or meet at a tiny angle, are nearer to each other than their polygons are to the edges, at any size: next to a common tangent the gap falls as fast as
  // the height of the arcs. With nodes opposite to each other the polygons keep the order of the edges, since both arcs then have the same span. So the ends of two segments that
  // cross are carried to the other edge: the nearest node moves there, or a new one is made if that node has a partner already. Edges that are far apart for their
  // segments are divided. Nothing leaves the geometry. The fractions of all changed edges are kept in `given` for the next attempt.
  std::map<int, std::vector<double>> *given = nullptr;
  bool untangle(const std::vector<int> &fs) {
    if (!given) return false; std::map<int, std::vector<double>> fr; std::map<int, std::set<double>> held; std::set<int> fixed_e; for (auto &g : groups) fixed_e.insert(g.begin(), g.end()); for (int f : mapped) for (auto &h : m.F[f].loops[0]) fixed_e.insert(h.e);
    for (auto &q : elink) { fixed_e.insert(q.first); for (auto &k : q.second) fixed_e.insert(k.to); } for (auto &q : o.ecount) fixed_e.insert(q.first);
    auto of = [&](int e) -> std::vector<double> & { auto it = fr.find(e); if (it != fr.end()) return it->second; const auto &n = M.enodes.at(e); auto &r = fr[e]; r.push_back(0); for (size_t i = 1; i + 1 < n.size(); i++) r.push_back(M.own[n[i]].a); r.push_back(1); return r; };
    struct Sg { int e; double f0, f1; V3 x0, x1; V2 a, b; int v0, v1; };
    // chart polygons of the edges, with the vertices at their ends
    auto segs = [&](int f) { std::vector<Sg> R; const auto &S = m.ev().surf(m.F[f].surf); std::set<int> seen; for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &E = m.E[h.e]; if (!seen.insert(h.e).second) continue; const auto &t = of(h.e); const int n = (int)t.size();
        std::vector<V3> x(n); std::vector<V2> p(n); for (int i = 0; i < n; i++) x[i] = i == 0 ? m.V[E.v0].x : i == n - 1 ? m.V[E.v1].x : m.epoint(h.e, t[i]); const V2 g0 = project(S, m.epoint(h.e, 0.5)); V2 g = g0; for (int i = n / 2; i < n; i++) p[i] = g = project(S, x[i], &g); g = g0; for (int i = n / 2; i-- > 0;) p[i] = g = project(S, x[i], &g);
        for (int i = 0; i + 1 < n; i++) R.push_back({h.e, t[i], t[i + 1], x[i], x[i + 1], p[i], p[i + 1], i ? -1 : E.v0, i + 2 < n ? -1 : E.v1}); } return R; };
    std::set<int> todo(fs.begin(), fs.end()); bool changed = false;
    for (int round = 0; round < 40 && !todo.empty(); round++) { std::set<int> next; auto touch = [&](int e) { changed = true; for (int f : e2f[e]) next.insert(f); };
      for (int f : todo) { if (mapped.count(f) || slaves.count(f)) continue; const auto L = segs(f); std::vector<BBox> b(L.size()); for (size_t i = 0; i < L.size(); i++) { b[i].add({L[i].a.u, L[i].a.v, 0}); b[i].add({L[i].b.u, L[i].b.v, 0}); }
        auto carry = [&](const V3 &X, double from, int efrom, bool strong, const Sg &s, double len) {      // the point X of another edge gets a partner on the edge of s
          if (fixed_e.count(s.e)) return false; double t; const double d = m.eproject(s.e, X, t); if (!(d < 0.35 * len) || !(t > 0 && t < 1)) return false; auto &r = of(s.e); const double el = m.E[s.e].len; size_t k = std::lower_bound(r.begin(), r.end(), t) - r.begin(); if (k > 0 && (k == r.size() || t - r[k - 1] < r[k] - t)) k--;
          if (std::fabs(r[k] - t) < 1e-9) { if (strong) held[s.e].insert(r[k]); return false; } const bool end = k == 0 || k + 1 == r.size(), lock = held[s.e].count(r[k]) > 0; const double near = std::fabs(r[k] - t) * el;
          if (!strong && near < 0.3 * len && (end || lock)) return false;       // that node goes the other way
          if (near < 0.3 * len && !end && !lock) r[k] = t; else { if (r.size() > 4000 || near < 1e-7 * el) return false; r.insert(std::upper_bound(r.begin(), r.end(), t), t); }
          held[s.e].insert(t); if (efrom >= 0) held[efrom].insert(from); touch(s.e); return true; };
        auto live = [&](const Sg &s) { const auto &r = of(s.e); auto i = std::lower_bound(r.begin(), r.end(), s.f0); return i != r.end() && *i == s.f0 && i + 1 != r.end() && i[1] == s.f1; };
        BoxTree(b).pairs([&](int i, int j) { const Sg &s = L[i], &q = L[j]; if (s.e == q.e && (s.f1 == q.f0 || s.f0 == q.f1)) return; for (int v : {s.v0, s.v1}) if (v >= 0 && (v == q.v0 || v == q.v1)) return;
          const double o1 = orient2(s.a, s.b, q.a), o2 = orient2(s.a, s.b, q.b), o3 = orient2(q.a, q.b, s.a), o4 = orient2(q.a, q.b, s.b); if ((o1 > 0 && o2 > 0) || (o1 < 0 && o2 < 0) || (o3 > 0 && o4 > 0) || (o3 < 0 && o4 < 0) || (o1 == 0 && o2 == 0)) return;
          if (!live(s) || !live(q)) return; const double ls = norm(s.x1 - s.x0), lq = norm(q.x1 - q.x0), len = std::min(ls, lq); bool did = false;
          if (s.e != q.e) for (int pass = 0; pass < 3 && !did; pass++) for (int z = 0; z < 4; z++) { const Sg &A = z < 2 ? s : q, &B = z < 2 ? q : s; const double t = z % 2 ? A.f1 : A.f0; const bool vert = (z % 2 ? A.v1 : A.v0) >= 0, lock = held[A.e].count(t) > 0; if ((vert ? 0 : lock ? 1 : 2) != pass) continue; if (carry(z % 2 ? A.x1 : A.x0, t, A.e, pass < 2, B, len)) did = true; }
          if (did || !live(s) || !live(q)) return;
          auto high = [&](const Sg &w) { return fixed_e.count(w.e) ? 0.0 : norm(m.epoint(w.e, 0.5 * (w.f0 + w.f1)) - (w.x0 + w.x1) * 0.5); }; const Sg &w = high(s) >= high(q) ? s : q; if (!(high(w) > 1e-9 * m.E[w.e].len)) return; auto &r = of(w.e); if (r.size() > 4000) return; r.insert(std::upper_bound(r.begin(), r.end(), w.f0), 0.5 * (w.f0 + w.f1)); touch(w.e); }); }
      todo.swap(next); }
    if (!changed) return false; for (auto &q : fr) { const auto &n = M.enodes.at(q.first); bool same = n.size() == q.second.size(); for (size_t i = 1; same && i + 1 < n.size(); i++) same = M.own[n[i]].a == q.second[i]; if (!same) (*given)[q.first] = q.second; }
    return true; }
