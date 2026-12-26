#include "cdt.hpp"
namespace sc {
// The determinant without the products that cancel, as an exact sum of doubles: six products with their rounding errors [Shewchuk 1997]. Reached only next to zero.
double orient2_exact(const V2 &a, const V2 &b, const V2 &c) {
  const double f[6][2] = {{a.u, b.v}, {-a.u, c.v}, {-c.u, b.v}, {-a.v, b.u}, {a.v, c.u}, {c.v, b.u}}; double e[12]; int n = 0;      // e: parts of growing size that do not overlap
  auto add = [&](double q) { int m = 0; for (int i = 0; i < n; i++) { const double x = q + e[i], t = x - q, y = (q - (x - t)) + (e[i] - t); if (y != 0) e[m++] = y; q = x; } if (q != 0) e[m++] = q; n = m; };
  for (auto &p : f) { const double x = p[0] * p[1]; add(std::fma(p[0], p[1], -x)); add(x); }
  double q = 0; for (int i = 0; i < n; i++) q += e[i]; return q > 0 ? std::max(q, 1e-300) : q < 0 ? std::min(q, -1e-300) : 0; }
static inline bool in_circle(const V2 &a, const V2 &b, const V2 &c, const V2 &d) {
  const double ax = a.u - d.u, ay = a.v - d.v, bx = b.u - d.u, by = b.v - d.v, cx = c.u - d.u, cy = c.v - d.v, A = ax * ax + ay * ay, B = bx * bx + by * by, C = cx * cx + cy * cy;
  const double bc = bx * cy, cb = cx * by, ca = cx * ay, ac = ax * cy, ab = ax * by, ba = bx * ay, q = A * (bc - cb) + B * (ca - ac) + C * (ab - ba);
  const double m = A * (std::fabs(bc) + std::fabs(cb)) + B * (std::fabs(ca) + std::fabs(ac)) + C * (std::fabs(ab) + std::fabs(ba));      // sizes before cancellation
  return std::fabs(q) > 2e-15 * m && q > 0; }               // on one circle within rounding (holes!): both diagonals will do, and flips always make progress
bool Tri2::incircle(int a, int b, int c_, int d) const { return in_circle(p[a], p[b], p[c_], p[d]); }
void Tri2::link(int a, int ia, int b) {
  n[a][ia] = b; if (b < 0) return; int x = t[a][next3(ia)], y = t[a][prev3(ia)];
  for (int k = 0; k < 3; k++) if (t[b][next3(k)] == y && t[b][prev3(k)] == x) { n[b][k] = a; return; } }
int Tri2::locate(const V2 &q, int h) const {
  if (h < 0 || h >= (int)t.size() || !alive[h]) { h = (int)t.size() - 1; while (!alive[h]) h--; }
  unsigned rnd = 1;
  for (size_t it = 0; it < 4 * t.size() + 10; it++) { bool mv = false; rnd = rnd * 1103515245u + 12345u; int k0 = (rnd >> 16) % 3;
    for (int k = 0; k < 3; k++) { int i = (k + k0) % 3; if (n[h][i] >= 0 && orient2(p[t[h][next3(i)]], p[t[h][prev3(i)]], q) < 0) { h = n[h][i]; mv = true; break; } }
    if (!mv) return h; }
  for (size_t a = 0; a < t.size(); a++) if (alive[a]) { bool in = true; for (int i = 0; i < 3; i++) if (orient2(p[t[a][next3(i)]], p[t[a][prev3(i)]], q) < 0) in = false; if (in) return (int)a; }
  return -1; }
bool Tri2::flip(int a, int ia) {
  int b = n[a][ia]; if (b < 0) return false; int ib = 0; while (n[b][ib] != a || t[b][next3(ib)] != t[a][prev3(ia)]) if (++ib == 3) return false;
  int va = t[a][ia], x = t[a][next3(ia)], y = t[a][prev3(ia)], vb = t[b][ib];
  int nax = n[a][next3(ia)], nay = n[a][prev3(ia)], nbx = n[b][prev3(ib)], nby = n[b][next3(ib)];   // nax: across edge y-va ; nay: across va-x
  int cax = c[a][next3(ia)], cay = c[a][prev3(ia)], cbx = c[b][prev3(ib)], cby = c[b][next3(ib)];   // nbx: across y-vb ; nby: across vb-x
  t[a] = {va, x, vb}; c[a] = {cby, -1, cay}; t[b] = {vb, y, va}; c[b] = {cax, -1, cbx};
  link(a, 0, nby); link(a, 2, nay); link(b, 0, nax); link(b, 2, nbx); n[a][1] = b; n[b][1] = a;
  v2t[va] = a; v2t[x] = a; v2t[vb] = b; v2t[y] = b; return true; }
void Tri2::legalize(std::vector<std::pair<int, int>> &st) {     // pairs (triangle, vertex opposite to the edge to be tested)
  size_t cnt = 0, lim = 200 * t.size() + 1000;
  while (!st.empty() && cnt++ < lim) { auto q = st.back(); st.pop_back(); int a = q.first, i = 0; while (i < 3 && t[a][i] != q.second) i++; if (i == 3) continue;
    const int b = n[a][i]; if (b < 0 || c[a][i] >= 0) continue; auto &ta = t[a], &tb = t[b], &na = n[a], &nb = n[b], &ca = c[a], &cb = c[b]; int j = 0; while (nb[j] != a) j++; const int d = tb[j];
    if (!in_circle(p[ta[0]], p[ta[1]], p[ta[2]], p[d])) continue; const int v = q.second, i1 = next3(i), i2 = prev3(i), j1 = next3(j), j2 = prev3(j), x = ta[i1], y = ta[i2];
    if (tb[j1] != y) flip(a, i);                            // two triangles with two common edges
    else {                                                  // flip() in place: the triangles beyond v-x and d-y keep their neighbour, only the other two get a new one
      const int nay = na[i2], nax = na[i1], nby = nb[j1], nbx = nb[j2], cay = ca[i2], cax = ca[i1], cby = cb[j1], cbx = cb[j2]; auto swap = [&](int o, int from, int to, int e) { if (o < 0) return; for (int k = 0; k < 3; k++) if (n[o][k] == from && t[o][next3(k)] == e) { n[o][k] = to; return; } };
      swap(nby, b, a, d); swap(nax, a, b, v); ta = {v, x, d}; ca = {cby, -1, cay}; na = {nby, b, nay}; tb = {d, y, v}; cb = {cax, -1, cbx}; nb = {nax, a, nbx}; v2t[v] = v2t[x] = a; v2t[d] = v2t[y] = b; }
    st.push_back({a, v}); st.push_back({b, v}); } }
void Tri2::insert(int iv, int hint) {
  int a = locate(p[iv], hint); if (a < 0) throw std::runtime_error("cdt: point location failed");
  int on = -1; for (int i = 0; i < 3; i++) if (orient2(p[t[a][next3(i)]], p[t[a][prev3(i)]], p[iv]) == 0) { if (on >= 0) throw std::runtime_error("cdt: duplicate point"); on = i; }
  auto nw = [&]() { t.push_back({}); n.push_back({-1, -1, -1}); c.push_back({-1, -1, -1}); alive.push_back(1); return (int)t.size() - 1; };
  auto &st = todo; st.clear();
  if (on < 0 || n[a][on] < 0) { int x = t[a][0], y = t[a][1], z = t[a][2]; auto na = n[a], ca = c[a]; int b = nw(), d = nw();
    t[a] = {iv, x, y}; c[a] = {ca[2], -1, -1}; t[b] = {iv, y, z}; c[b] = {ca[0], -1, -1}; t[d] = {iv, z, x}; c[d] = {ca[1], -1, -1};
    link(a, 0, na[2]); link(b, 0, na[0]); link(d, 0, na[1]); n[a][1] = b; n[a][2] = d; n[b][1] = d; n[b][2] = a; n[d][1] = a; n[d][2] = b;
    v2t[iv] = a; v2t[x] = a; v2t[y] = b; v2t[z] = d; st = {{a, iv}, {b, iv}, {d, iv}}; }
  else { split_edge(a, on, iv); around(iv, [&](int q, int) { st.push_back({q, iv}); return false; }); }
  legalize(st); }
void Tri2::split_edge(int a, int on, int iv) {               // new vertex iv on the edge opposite to corner `on` of a (interior edge)
  auto nw = [&]() { t.push_back({}); n.push_back({-1, -1, -1}); c.push_back({-1, -1, -1}); alive.push_back(1); return (int)t.size() - 1; };
  int b = n[a][on], j = 0; while (n[b][j] != a) j++; int va = t[a][on], x = t[a][next3(on)], y = t[a][prev3(on)], vb = t[b][j], ce = c[a][on];
    int n1 = n[a][next3(on)], c1 = c[a][next3(on)], n2 = n[a][prev3(on)], c2 = c[a][prev3(on)];          // across y-va, va-x
    int n3 = n[b][next3(j)], c3 = c[b][next3(j)], n4 = n[b][prev3(j)], c4 = c[b][prev3(j)];              // across x-vb, vb-y
    int d = nw(), e = nw();
    t[a] = {iv, va, x}; c[a] = {c2, ce, -1}; t[d] = {iv, y, va}; c[d] = {c1, -1, ce}; t[b] = {iv, x, vb}; c[b] = {c3, -1, ce}; t[e] = {iv, vb, y}; c[e] = {c4, ce, -1};
    link(a, 0, n2); link(d, 0, n1); link(b, 0, n3); link(e, 0, n4); n[a][1] = b; n[a][2] = d; n[d][1] = a; n[d][2] = e; n[b][1] = e; n[b][2] = a; n[e][1] = d; n[e][2] = b;
    v2t[iv] = a; v2t[va] = a; v2t[x] = a; v2t[y] = d; v2t[vb] = b; }
void Tri2::build(const std::vector<V2> &pts) {
  p = pts; int m = (int)pts.size(); double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
  for (auto &q : p) { lo[0] = std::min(lo[0], q.u); hi[0] = std::max(hi[0], q.u); lo[1] = std::min(lo[1], q.v); hi[1] = std::max(hi[1], q.v); }
  double L = std::max(hi[0] - lo[0], hi[1] - lo[1]) * 50 + 1e-9; V2 cc{(lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2};
  p.push_back({cc.u - 2 * L, cc.v - L}); p.push_back({cc.u + 2 * L, cc.v - L}); p.push_back({cc.u, cc.v + 2 * L});
  t = {{m, m + 1, m + 2}}; n = {{-1, -1, -1}}; c = {{-1, -1, -1}}; alive = {1}; t.reserve(2 * m + 1); n.reserve(2 * m + 1); c.reserve(2 * m + 1); alive.reserve(2 * m + 1); v2t.assign(m + 3, 0);
  // Neighbours follow each other, in strips. Many points in rounds, each four times the one before, taken by chance: a front that moves over the face would flip the long triangles
  // behind it again and again.
  std::vector<int> level(m, 0), number(1, m); if (m > 1000) { int top = 0; for (int k = m; k > 50; k /= 4) top++; number.assign(top + 1, 0); for (int i = 0; i < m; i++) { unsigned x = (unsigned)(i + 1) * 2654435769u; x ^= x >> 15; x *= 2246822519u; x ^= x >> 13; int l = top; while (l > 0 && (x & 3) == 0) l--, x >>= 2; level[i] = l; number[l]++; } }
  std::vector<int> strips; for (int k : number) strips.push_back(std::max(1, (int)std::sqrt(k / 2.0)));
  auto key = [&](int i) { const int g = strips[level[i]], a = std::min(g - 1, int((p[i].u - lo[0]) / (hi[0] - lo[0] + 1e-300) * g)); const double b = (p[i].v - lo[1]) / (hi[1] - lo[1] + 1e-300); return std::make_pair((level[i] << 24) + a, a % 2 ? -b : b); };
  std::vector<std::pair<std::pair<int, double>, int>> o(m); for (int i = 0; i < m; i++) o[i] = {key(i), i}; std::sort(o.begin(), o.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
  int h = 0; for (auto &i : o) { insert(i.second, h); h = v2t[i.second]; } }
std::vector<int> Tri2::star(int v) const { std::vector<int> r; star(v, r); return r; }
void Tri2::star(int v, std::vector<int> &r) const {
  r.clear(); int a0 = v2t[v], a = a0; 
  do { r.push_back(a); int i = 0; while (t[a][i] != v) i++; a = n[a][next3(i)]; } while (a >= 0 && a != a0 && r.size() < t.size() + 1);
  if (a < 0) { a = a0; while (true) { int i = 0; while (t[a][i] != v) i++; a = n[a][prev3(i)]; if (a < 0 || a == a0) break; r.push_back(a); } } }
int Tri2::find_edge(int a, int b, int &i) const {
  int r = -1; around(a, [&](int q, int k) { if (t[q][next3(k)] != b) return false; i = prev3(k); r = q; return true; }); return r; }
// Flips along a long line, whose crossing edges cr are given from a to b, in one walk and not with a new search after each: only those that leave one crossing less. The triangles
// that the line passes stay in their order, and after a flip the walk goes one back.
bool Tri2::shorten(int a, int b, const std::vector<std::pair<int, int>> &cr) {
  std::vector<int> s; for (auto &q : cr) s.push_back(q.first); s.push_back(n[cr.back().first][cr.back().second]); std::vector<int> all = s; const int m = (int)s.size(); std::vector<int> next(m), prev(m); for (int i = 0; i < m; i++) next[i] = i + 1 < m ? i + 1 : -1, prev[i] = i - 1; bool any = false;
  auto side = [&](int v) { return v == a || v == b ? 0.0 : orient2(p[a], p[b], p[v]); }; auto apart = [&](int x, int y) { const double u = side(x), w = side(y); return (u > 0 && w < 0) || (u < 0 && w > 0); };
  for (int i = 0; next[i] >= 0;) { const int A = s[i], B = s[next[i]]; int k = 0; while (k < 3 && !(n[A][k] == B && apart(t[A][next3(k)], t[A][prev3(k)]))) k++; if (k == 3 || c[A][k] >= 0) return any; int j = 0; while (n[B][j] != A || t[B][next3(j)] != t[A][prev3(k)]) if (++j == 3) return any;
    const int va = t[A][k], vb = t[B][j], x = t[A][next3(k)], y = t[A][prev3(k)]; if (apart(va, vb) || !(orient2(p[va], p[x], p[vb]) > 0 && orient2(p[vb], p[y], p[va]) > 0)) { i = next[i]; continue; }
    const double u = side(va), w = side(vb), h = u != 0 ? u : w; if (!flip(A, k)) return any; any = true; if (h == 0) break;      // h = 0: the line itself. Else the new side is beyond it and the triangle with the corner on the other side stays
    s[i] = (side(x) > 0) == (h > 0) ? B : A; const int z = next[i]; next[i] = next[z]; if (next[i] >= 0) prev[next[i]] = i; if (prev[i] >= 0) i = prev[i]; }
  // The new triangles are all at one end of the line. Delaunay flips among them, and only there, spread them over both.
  s = all; std::sort(s.begin(), s.end()); std::vector<std::pair<int, int>> st; for (int q : s) for (int v : t[q]) st.push_back({q, v}); for (size_t k = 0, lim = 100 * s.size(); !st.empty() && k < lim; k++) { const auto q = st.back(); st.pop_back(); int i = 0; while (i < 3 && t[q.first][i] != q.second) i++; if (i == 3 || c[q.first][i] >= 0) continue;
    const int A = q.first, B = n[A][i]; if (B < 0 || !std::binary_search(s.begin(), s.end(), B)) continue; int j = 0; while (n[B][j] != A || t[B][next3(j)] != t[A][prev3(i)]) if (++j == 3) break; if (j == 3) continue; const int va = t[A][i], vb = t[B][j], x = t[A][next3(i)], y = t[A][prev3(i)];
    if (!any || apart(x, y) || apart(va, vb) || !incircle(va, x, y, vb) || !(orient2(p[va], p[x], p[vb]) > 0 && orient2(p[vb], p[y], p[va]) > 0) || !flip(A, i)) continue; for (int v : {va, vb}) st.push_back({A, v}), st.push_back({B, v}); }
  return any; }
bool Tri2::constrain(int a, int b, int id) {
  for (size_t it = 0; it < 20 * t.size() + 100; it++) {
    auto mark = [id](int &k) { if (id || k < 0) k = id; };      // a side that is only kept (0) does not undo one that bounds the face
    int i, q = find_edge(a, b, i); if (q >= 0) { mark(c[q][i]); int r = n[q][i]; if (r >= 0) for (int k = 0; k < 3; k++) if (n[r][k] == q && t[r][next3(k)] == b) mark(c[r][k]); return true; }
    q = find_edge(b, a, i); if (q >= 0) { mark(c[q][i]); return true; }
    // crossing edges, collected from a to b; flip the first one that is flippable
    std::vector<std::pair<int, int>> cr; int cur = -1, ci = -1;
    for (int s : star(a)) { int k = 0; while (t[s][k] != a) k++; int x = t[s][next3(k)], y = t[s][prev3(k)];
      double ox = orient2(p[a], p[b], p[x]), oy = orient2(p[a], p[b], p[y]);
      if (ox == 0 && dot2(p[x] - p[a], p[b] - p[a]) > 0) return constrain(a, x, id) && constrain(x, b, id);
      if (ox < 0 && oy > 0) { cur = s; ci = k; break; } }
    if (cur < 0) return false;
    while (true) { cr.push_back({cur, ci}); int nx = n[cur][ci]; if (nx < 0) return false; int j = 0; while (n[nx][j] != cur) j++; int d = t[nx][j]; if (d == b) break;
      double od = orient2(p[a], p[b], p[d]); if (od == 0) return constrain(a, d, id) && constrain(d, b, id);
      cur = nx; ci = od > 0 ? next3(j) : prev3(j);
      // continue across the edge separating the end points of a-b: opposite to the vertex on the same side as d
      { int v1 = t[cur][next3(ci)], v2 = t[cur][prev3(ci)]; double o1 = orient2(p[a], p[b], p[v1]), o2 = orient2(p[a], p[b], p[v2]); if (!((o1 < 0 && o2 > 0) || (o1 > 0 && o2 < 0))) ci = od > 0 ? prev3(j) : next3(j); }
      if (cr.size() > t.size()) return false; }
    if (cr.size() >= 32 && shorten(a, b, cr)) continue;
    // Flips in turn can go round in a circle. After many of them, first those that remove a crossing, else one by chance.
    const bool late = it > 2 * t.size() + 50; bool done = false; size_t off = late ? (it * 2654435761u >> 7) % cr.size() : it % cr.size();
    for (int pass = late ? 0 : 1; pass < 2 && !done; pass++) for (size_t k = 0; k < cr.size() && !done; k++) { auto q2 = cr[(k + off) % cr.size()]; int A = q2.first, ia = q2.second, B = n[A][ia]; if (c[A][ia] >= 0) return false; int j = 0; while (n[B][j] != A) j++;
      int va = t[A][ia], vb = t[B][j], x = t[A][next3(ia)], y = t[A][prev3(ia)];
      if (!pass) { const double u = orient2(p[a], p[b], p[va]), w = orient2(p[a], p[b], p[vb]); if ((u > 0 && w < 0) || (u < 0 && w > 0)) continue; }
      if (orient2(p[va], p[x], p[vb]) > 0 && orient2(p[vb], p[y], p[va]) > 0) { flip(A, ia); done = true; } }
    if (!done) return false; }
  return false; }
}  // namespace sc
