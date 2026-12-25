// Lists what OCCT reads of the dimensions, tolerances, datums, materials and validation properties of a STEP file; or writes a file with them:
//   occt_pmi FILE.step            occt_pmi --write FILE.step
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GProp_GProps.hxx>
#include <Interface_Static.hxx>
#include <NCollection_IndexedMap.hxx>
#include <STEPCAFControl_Reader.hxx>
#include <STEPCAFControl_Writer.hxx>
#include <TCollection_HAsciiString.hxx>
#include <TDF_LabelSequence.hxx>
#include <TDataStd_Name.hxx>
#include <TDataStd_TreeNode.hxx>
#include <TDocStd_Document.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <XCAFDimTolObjects_DatumObject.hxx>
#include <XCAFDimTolObjects_DimensionObject.hxx>
#include <XCAFDimTolObjects_GeomToleranceObject.hxx>
#include <XCAFDoc.hxx>
#include <XCAFDoc_Area.hxx>
#include <XCAFDoc_Centroid.hxx>
#include <XCAFDoc_Datum.hxx>
#include <XCAFDoc_DimTolTool.hxx>
#include <XCAFDoc_Dimension.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_GeomTolerance.hxx>
#include <XCAFDoc_MaterialTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>
#include <XCAFDoc_Volume.hxx>
#include <cstdio>
#include <cstring>

static void where(const Handle(XCAFDoc_ShapeTool) & st, const TDF_LabelSequence &q) {
  for (int i = 1; i <= q.Length(); i++) {
    const TopoDS_Shape s = st->GetShape(q.Value(i)); GProp_GProps p;
    if (s.IsNull()) { printf(" [no shape]"); continue; }
    if (s.ShapeType() == TopAbs_FACE) BRepGProp::SurfaceProperties(s, p); else if (s.ShapeType() == TopAbs_EDGE) BRepGProp::LinearProperties(s, p); else BRepGProp::VolumeProperties(s, p);
    const gp_Pnt c = p.CentreOfMass(); printf(" [%s %.6g %.6g %.6g]", s.ShapeType() == TopAbs_FACE ? "face" : s.ShapeType() == TopAbs_EDGE ? "edge" : "shape", c.X() + 0.0, c.Y() + 0.0, c.Z() + 0.0);
  }
  printf("\n");
}

static int list(const char *file) {
  Handle(TDocStd_Document) doc = new TDocStd_Document("XCAF"); STEPCAFControl_Reader r; r.SetGDTMode(true); r.SetMatMode(true); r.SetPropsMode(true); r.SetNameMode(true); r.SetLayerMode(true); r.SetColorMode(true);
  if (r.ReadFile(file) != IFSelect_RetDone || !r.Transfer(doc)) { printf("not read\n"); return 1; }
  auto st = XCAFDoc_DocumentTool::ShapeTool(doc->Main()); auto dt = XCAFDoc_DocumentTool::DimTolTool(doc->Main()); TDF_LabelSequence L, a, b;
  dt->GetDimensionLabels(L);
  for (int i = 1; i <= L.Length(); i++) { Handle(XCAFDoc_Dimension) d; if (!L.Value(i).FindAttribute(XCAFDoc_Dimension::GetID(), d)) continue; auto o = d->GetObject(); if (o.IsNull()) { printf("dimension without object\n"); continue; }
    printf("dimension type=%d value=%.10g", (int)o->GetType(), o->GetValue()); if (o->IsDimWithPlusMinusTolerance()) printf(" tol=%+.10g/%+.10g", o->GetUpperTolValue(), o->GetLowerTolValue());
    if (o->IsDimWithRange()) printf(" range=%.10g..%.10g", o->GetLowerBound(), o->GetUpperBound());
    bool h; XCAFDimTolObjects_DimensionFormVariance f; XCAFDimTolObjects_DimensionGrade g; if (o->IsDimWithClassOfTolerance() && o->GetClassOfTolerance(h, f, g)) printf(" class=%s,%d,%d", h ? "hole" : "shaft", (int)f, (int)g);
    for (auto m : o->GetModifiers()) printf(" modifier=%d", (int)m); for (int k = 1; k <= o->NbDescriptions() - 0; k++) printf(" note=%s", o->GetDescription(k - 1)->ToCString());
    dt->GetRefShapeLabel(L.Value(i), a, b); printf(" from"); where(st, a); if (b.Length()) { printf("   to"); where(st, b); } }
  L.Clear(); dt->GetGeomToleranceLabels(L);
  for (int i = 1; i <= L.Length(); i++) { Handle(XCAFDoc_GeomTolerance) d; if (!L.Value(i).FindAttribute(XCAFDoc_GeomTolerance::GetID(), d)) continue; auto o = d->GetObject(); if (o.IsNull()) continue;
    printf("tolerance type=%d value=%.10g zone=%d material=%d", (int)o->GetType(), o->GetValue(), (int)o->GetTypeOfValue(), (int)o->GetMaterialRequirementModifier()); for (auto m : o->GetModifiers()) printf(" modifier=%d", (int)m);
    TDF_LabelSequence D; dt->GetDatumWithObjectOfTolerLabels(L.Value(i), D); for (int k = 1; k <= D.Length(); k++) { Handle(XCAFDoc_Datum) q; if (D.Value(k).FindAttribute(XCAFDoc_Datum::GetID(), q) && !q->GetObject().IsNull()) { printf(" datum=%s:%d", q->GetObject()->GetName()->ToCString(), q->GetObject()->GetPosition()); for (auto m : q->GetObject()->GetModifiers()) printf("(%d)", (int)m); } }
    dt->GetRefShapeLabel(L.Value(i), a, b); printf(" on"); where(st, a); }
  L.Clear(); dt->GetDatumLabels(L);
  for (int i = 1; i <= L.Length(); i++) { Handle(XCAFDoc_Datum) d; if (!L.Value(i).FindAttribute(XCAFDoc_Datum::GetID(), d) || d->GetObject().IsNull()) continue; dt->GetRefShapeLabel(L.Value(i), a, b); printf("datum %s on", d->GetObject()->GetName()->ToCString()); where(st, a); }
  TDF_LabelSequence S; st->GetShapes(S);
  for (int i = 1; i <= S.Length(); i++) { const TDF_Label l = S.Value(i); Handle(TCollection_HAsciiString) n, x, y, z; double rho; Handle(TDataStd_Name) name; if (!l.FindAttribute(TDataStd_Name::GetID(), name)) name = new TDataStd_Name; printf("shape \"%s\"", TCollection_AsciiString(name->Get(), '?').ToCString());
    Handle(TDataStd_TreeNode) t; if (l.FindAttribute(XCAFDoc::MaterialRefGUID(), t) && t->HasFather() && XCAFDoc_MaterialTool::GetMaterial(t->Father()->Label(), n, x, rho, y, z)) printf(" material=%s|%s density=%.10g|%s|%s", n->ToCString(), x.IsNull() ? "" : x->ToCString(), rho, y.IsNull() ? "" : y->ToCString(), z.IsNull() ? "" : z->ToCString());
    double v; if (XCAFDoc_Volume::Get(l, v)) printf(" volume=%.12g", v); if (XCAFDoc_Area::Get(l, v)) printf(" area=%.12g", v); gp_Pnt c; if (XCAFDoc_Centroid::Get(l, c)) printf(" centroid=%.10g,%.10g,%.10g", c.X(), c.Y(), c.Z()); GProp_GProps p, q; BRepGProp::VolumeProperties(st->GetShape(l), p); BRepGProp::SurfaceProperties(st->GetShape(l), q); printf(" measured volume=%.12g area=%.12g\n", p.Mass(), q.Mass()); }
  return 0; }

static int write(const char *file) {
  const TopoDS_Shape s = BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(60, 40, 10).Shape(), BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(20, 20, -1), gp_Dir(0, 0, 1)), 5, 20).Shape()).Shape();
  Handle(TDocStd_Document) doc = new TDocStd_Document("XCAF"); auto st = XCAFDoc_DocumentTool::ShapeTool(doc->Main()); auto dt = XCAFDoc_DocumentTool::DimTolTool(doc->Main()); const TDF_Label l = st->AddShape(s, false); TDF_Label cyl, top, bottom;
  TopTools_IndexedMapOfShape F; TopExp::MapShapes(s, TopAbs_FACE, F);
  for (int i = 1; i <= F.Extent(); i++) { BRepAdaptor_Surface a(TopoDS::Face(F(i))); if (a.GetType() == GeomAbs_Cylinder) cyl = st->AddSubShape(l, F(i)); else if (std::fabs(a.Plane().Axis().Direction().Z()) > .5) (a.Plane().Location().Z() > 5 ? top : bottom) = st->AddSubShape(l, F(i)); }
  auto dimension = [&](XCAFDimTolObjects_DimensionType t, double v, const std::function<void(const Handle(XCAFDimTolObjects_DimensionObject) &)> &f) { const TDF_Label d = dt->AddDimension(); Handle(XCAFDimTolObjects_DimensionObject) o = new XCAFDimTolObjects_DimensionObject; o->SetType(t); o->SetValue(v); f(o); XCAFDoc_Dimension::Set(d)->SetObject(o); return d; };
  dt->SetDimension(cyl, dimension(XCAFDimTolObjects_DimensionType_Size_Diameter, 10, [](auto &o) { o->SetClassOfTolerance(true, XCAFDimTolObjects_DimensionFormVariance_H, XCAFDimTolObjects_DimensionGrade_IT7); }));
  dt->SetDimension(bottom, top, dimension(XCAFDimTolObjects_DimensionType_Location_LinearDistance, 10, [](auto &o) { o->SetUpperTolValue(.1); o->SetLowerTolValue(-.2); }));
  const TDF_Label D = dt->AddDatum(); Handle(XCAFDimTolObjects_DatumObject) A = new XCAFDimTolObjects_DatumObject; A->SetName(new TCollection_HAsciiString("A")); A->SetPosition(1); XCAFDoc_Datum::Set(D)->SetObject(A); TDF_LabelSequence q; q.Append(bottom); dt->SetDatum(q, D);
  { const TDF_Label g = dt->AddGeomTolerance(); Handle(XCAFDimTolObjects_GeomToleranceObject) o = new XCAFDimTolObjects_GeomToleranceObject; o->SetType(XCAFDimTolObjects_GeomToleranceType_Position); o->SetTypeOfValue(XCAFDimTolObjects_GeomToleranceTypeValue_Diameter); o->SetValue(.05); o->SetMaterialRequirementModifier(XCAFDimTolObjects_GeomToleranceMatReqModif_M); XCAFDoc_GeomTolerance::Set(g)->SetObject(o); dt->SetGeomTolerance(cyl, g); dt->SetDatumToGeomTol(D, g); }
  { const TDF_Label g = dt->AddGeomTolerance(); Handle(XCAFDimTolObjects_GeomToleranceObject) o = new XCAFDimTolObjects_GeomToleranceObject; o->SetType(XCAFDimTolObjects_GeomToleranceType_Flatness); o->SetValue(.02); XCAFDoc_GeomTolerance::Set(g)->SetObject(o); dt->SetGeomTolerance(top, g); }
  XCAFDoc_DocumentTool::MaterialTool(doc->Main())->SetMaterial(l, new TCollection_HAsciiString("steel"), new TCollection_HAsciiString("S355"), 7.85, new TCollection_HAsciiString("density measure"), new TCollection_HAsciiString("POSITIVE_RATIO_MEASURE"));
  GProp_GProps v, a; BRepGProp::VolumeProperties(s, v); BRepGProp::SurfaceProperties(s, a); XCAFDoc_Volume::Set(l, v.Mass()); XCAFDoc_Area::Set(l, a.Mass()); XCAFDoc_Centroid::Set(l, v.CentreOfMass());
  STEPCAFControl_Writer w; Interface_Static::SetIVal("write.step.schema", 5); w.SetDimTolMode(true); w.SetMaterialMode(true); w.SetPropsMode(true); w.SetNameMode(true);
  return w.Transfer(doc) && w.Write(file) == IFSelect_RetDone ? 0 : 1; }

int main(int n, char **a) { return n == 3 && !std::strcmp(a[1], "--write") ? write(a[2]) : n == 2 ? list(a[1]) : 2; }
