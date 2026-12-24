// Some OCCT cases of bench.py without Python, to show what the calls through pythonocc cost.  overhead out/overhead_cpp.json
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GProp_GProps.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <functional>
#include <vector>
#include <gp_Ax2.hxx>
using clk = std::chrono::steady_clock;
static TopoDS_Shape box(double a, double b, double c) { return BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), a, b, c).Shape(); }
static TopoDS_Shape cyl(double x, double y, double z, double r, double h) { return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, z), gp_Dir(0, 0, 1)), r, h).Shape(); }
static TopoDS_Shape cut(const TopoDS_Shape &a, const std::vector<TopoDS_Shape> &t) {
  BRepAlgoAPI_Cut f; TopTools_ListOfShape la, lt; la.Append(a); for (auto &q : t) lt.Append(q);
  f.SetArguments(la); f.SetTools(lt); f.SetRunParallel(false); f.SetFuzzyValue(0.); f.SetNonDestructive(false); f.SetGlue(BOPAlgo_GlueOff); f.SetUseOBB(false); f.SetCheckInverted(true); f.Build(); return f.Shape(); }
static double volume(const TopoDS_Shape &s) { GProp_GProps g; BRepGProp::VolumeProperties(s, g, 1e-9); return g.Mass(); }
int main(int, char **argv) {
  FILE *o = std::fopen(argv[1], "w"); std::fprintf(o, "{"); const char *sep = "";
  auto time = [&](const char *name, int inner, std::function<void()> prep, std::function<void()> f) {
    std::vector<double> t; const auto t0 = clk::now();
    while (t.size() < 25 && (t.size() < 3 || std::chrono::duration<double>(clk::now() - t0).count() < 2)) { prep(); auto a = clk::now(); for (int i = 0; i < inner; i++) f(); t.push_back(std::chrono::duration<double>(clk::now() - a).count() / inner); }
    std::sort(t.begin(), t.end()); std::fprintf(o, "%s\n \"%s\": {\"best\": %.9g, \"median\": %.9g, \"runs\": %zu}", sep, name, t[0], t[t.size() / 2], t.size()); sep = ","; };
  TopoDS_Shape a, r; std::vector<TopoDS_Shape> t; auto none = [] {};
  time("box", 20, none, [&] { r = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 1, 2, 3).Shape(); });
  time("cylinder", 20, none, [&] { r = cyl(0, 0, 0, 1, 2); });
  time("block - cylinder", 1, [&] { a = box(4, 3, 1); t = {cyl(2, 1.5, -1, .5, 3)}; }, [&] { r = cut(a, t); });
  for (int n : {10, 100}) { const int A = n == 10 ? 5 : 10, B = n / A; char k[80];
    auto prep = [&] { a = box(A, B, .3); t.clear(); for (int i = 0; i < A; i++) for (int j = 0; j < B; j++) t.push_back(cyl(i + .5, j + .5, -.1, .3, 1)); };
    std::snprintf(k, 80, "plate, holes one by one | %d", n); time(k, 1, prep, [&] { r = a; for (auto &q : t) r = cut(r, {q}); });
    std::snprintf(k, 80, "plate, holes together | %d", n); time(k, 1, prep, [&] { r = cut(a, t); });
    std::snprintf(k, 80, "mass properties, plate | %d", n); double v = 0; time(k, 1, [&] { prep(); r = cut(a, t); }, [&] { v = volume(r); }); }
  TopTools_IndexedMapOfShape e;
  time("block, 12 edges rounded", 1, [&] { a = box(3, 2, 1); e.Clear(); TopExp::MapShapes(a, TopAbs_EDGE, e); }, [&] { BRepFilletAPI_MakeFillet f(a); for (int i = 1; i <= e.Extent(); i++) f.Add(.2, TopoDS::Edge(e(i))); r = f.Shape(); });
  std::fprintf(o, "\n}\n"); std::fclose(o); }
