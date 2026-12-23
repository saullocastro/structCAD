// Geometry export data for the Python writers: analytic definitions at the current parameters.
#include "io.hpp"
#include "build.hpp"
#include <pybind11/stl.h>
namespace sc {
// Offset of a NURBS surface as a B-spline of degree 7 for other programs: many cannot offset a surface with repeated knots.
static Surf<double> plain_spline(const Surf<double> &s) {
  const int p = 7; V3 a = s.cp[0], b = a; for (auto &q : s.cp) for (int i = 0; i < 3; i++) a[i] = std::min(a[i], q[i]), b[i] = std::max(b[i], q[i]); const double size = norm(b - a); const auto bu = rough(*s.ku, s.pu), bv = rough(*s.kv, s.pv);
  for (int n = 8;; n *= 2) {
    std::vector<double> t, K; std::vector<std::vector<double>> inv; for (int i = 0; i <= n; i++) t.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n); interp_matrix(t, p, K, inv);
    auto grid = [&](const std::vector<double> &br, std::vector<double> &x, std::vector<double> &k) { x.clear(); k.assign(p + 1, br[0]); for (size_t c = 0; c + 1 < br.size(); c++) { double w = br[c + 1] - br[c]; for (int i = c ? 1 : 0; i <= n; i++) x.push_back(i == n ? br[c + 1] : br[c] + w * t[i]); for (double q : K) if (q > 0 && q < 1) k.push_back(br[c] + w * q); for (int i = 0; i < (c + 2 < br.size() ? p : p + 1); i++) k.push_back(br[c + 1]); } };
    std::vector<double> x, y, ku, kv; grid(bu, x, ku); grid(bv, y, kv); const int N = (int)x.size(), M = (int)y.size(); std::vector<V3> P(N * M), Q(N * M), R(N * M); for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) P[i * M + j] = s.eval<double>(x[i], y[j]);
    for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) { int c = std::min(i / n, N / n - 1), r = i - c * n; if (r == 0 || r == n) Q[i * M + j] = P[i * M + j]; else for (int k = 0; k <= n; k++) Q[i * M + j] += P[(c * n + k) * M + j] * inv[r][k]; }
    for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) { int c = std::min(j / n, M / n - 1), r = j - c * n; if (r == 0 || r == n) R[i * M + j] = Q[i * M + j]; else for (int k = 0; k <= n; k++) R[i * M + j] += Q[i * M + c * n + k] * inv[r][k]; }
    Surf<double> f; f.type = ST::Nurbs; f.pu = f.pv = p; f.nu = N; f.nv = M; f.ku = std::make_shared<std::vector<double>>(ku); f.kv = std::make_shared<std::vector<double>>(kv); f.cp = R; double err = 0;
    for (int i = 0; i + 1 < N; i++) for (int j = 0; j + 1 < M; j++) { double u = 0.5 * (x[i] + x[i + 1]), v = 0.5 * (y[j] + y[j + 1]); err = std::max(err, norm(f.eval<double>(u, v) - s.eval<double>(u, v))); }
    if (err < 1e-9 * size || n >= 64) return f; } }
 namespace py = pybind11;
static py::tuple t3(const V3 &v) { return py::make_tuple(v.x, v.y, v.z); }
void bind_io(py::module_ &mod) {
  mod.def("surface_data", [](Model &m, int f) { const auto &s0 = m.ev().surf(m.F.at(f).surf); const Surf<double> s = s0.hasoff ? plain_spline(s0) : s0; py::dict d; static const char *nm[] = {"plane", "cone", "apex", "sphere", "torus", "nurbs"}; d["type"] = nm[(int)s.type]; d["o"] = t3(s.o); d["ex"] = t3(s.ex); d["ey"] = t3(s.ey); d["ez"] = t3(s.ez); d["a"] = s.a; d["b"] = s.b; if (s.type == ST::Nurbs) { d["pu"] = s.pu; d["pv"] = s.pv; d["nu"] = s.nu; d["nv"] = s.nv; d["ku"] = *s.ku; d["kv"] = *s.kv; py::list c; for (auto &p : s.cp) c.append(t3(p)); d["cp"] = c; d["w"] = s.w; } return d; });
  mod.def("curve_data", [](Model &m, int e, const std::vector<double> &at) { const Edge &q = m.E.at(e); py::dict d; if (q.curve < 0) { d["type"] = "intersection"; py::list p; if (!at.empty()) { for (double f : at) p.append(t3(m.epoint(e, f))); d["points"] = p; return d; } int n = std::max<int>(16, 3 * (int)q.poly.size()); if (q.poly.size() == 2 && q.sag < 1e-14 * q.len) { d["type"] = "segment"; n = 1; } for (int i = 0; i <= n; i++) p.append(t3(m.epoint(e, double(i) / n))); d["points"] = p; return d; } const auto &c = m.ev().curve(q.curve); d["type"] = c.type == CT::Line ? "line" : c.type == CT::Ellipse ? "ellipse" : "nurbs"; d["o"] = t3(c.o); d["ex"] = t3(c.ex); d["ey"] = t3(c.ey); d["a"] = c.a; d["b"] = c.b; d["t0"] = q.t0; d["t1"] = q.t1; if (c.type == CT::Nurbs) { d["p"] = c.p; d["k"] = *c.k; py::list l; for (auto &p : c.cp) l.append(t3(p)); d["cp"] = l; d["w"] = c.w; } return d; }, py::arg("model"), py::arg("edge"), py::arg("at") = std::vector<double>());
}
}  // namespace sc
