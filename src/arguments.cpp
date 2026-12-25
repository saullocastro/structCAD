// Quick look at the arguments of the public functions. It only says that they are plainly good; everything else goes to python/structcad/arguments.py, which
// writes the messages. A Python check of the numbers of a cylinder takes half as long as the cylinder itself, this one a hundredth.
#include "build.hpp"
#include "pyconv.hpp"
namespace sc {
namespace {
PyTypeObject *expr_t = nullptr, *body_t = nullptr; PyObject *s_b = nullptr, *s_model = nullptr;
bool number(PyObject *x, double &v) {
  if (PyFloat_Check(x)) v = PyFloat_AS_DOUBLE(x); else if (PyLong_CheckExact(x)) { v = PyLong_AsDouble(x); if (v == -1 && PyErr_Occurred()) { PyErr_Clear(); return false; } } else if (Py_TYPE(x) == expr_t) v = py::handle(x).cast<const Expr &>().c; else return false;
  return std::isfinite(v); }
bool point(PyObject *x, double (&v)[3]) {
  const bool t = PyTuple_CheckExact(x); if (!t && !PyList_CheckExact(x)) return false; if (Py_SIZE(x) != 3) return false; for (int i = 0; i < 3; i++) if (!number(t ? PyTuple_GET_ITEM(x, i) : PyList_GET_ITEM(x, i), v[i])) return false; return true; }
bool shape(PyObject *x, bool content) {
  if (PyFloat_Check(x) || PyLong_Check(x) || PyUnicode_Check(x) || PySequence_Check(x)) return false; PyObject *b = PyObject_GetAttr(x, s_b); if (!b) { PyErr_Clear(); return false; } bool ok = Py_TYPE(b) == body_t;
  if (ok && content) { const Body &q = py::handle(b).cast<const Body &>(); ok = !q.solids.empty() || !q.faces.empty() || !q.edges.empty() || !q.verts.empty(); } Py_DECREF(b); return ok; }
// n number, p positive, o not negative, z not zero, P point, D direction, M direction or height, S shape, C shape that is not empty, N plane or shape, V name or direction, L list of points, . anything
bool good(char c, int least, PyObject *x) {
  double v, p[3]; switch (c) {
    case '.': return true; case 'n': return number(x, v); case 'p': return number(x, v) && v > 0; case 'o': return number(x, v) && v >= 0; case 'z': return number(x, v) && v != 0; case 'P': return point(x, p); case 'S': case 'C': return shape(x, c == 'C');
    case 'M': if (number(x, v)) return v != 0; [[fallthrough]]; case 'D': { if (!point(x, p)) return false; const double n = p[0] * p[0] + p[1] * p[1] + p[2] * p[2]; return n > 0 && std::isfinite(n); }
    case 'N': return PyTuple_CheckExact(x) ? Py_SIZE(x) == 2 && good('P', 0, PyTuple_GET_ITEM(x, 0)) && good('D', 0, PyTuple_GET_ITEM(x, 1)) : shape(x, false); case 'V': return PyUnicode_Check(x) || good('D', 0, x);
    case 'L': { const bool t = PyTuple_CheckExact(x); if ((!t && !PyList_CheckExact(x)) || Py_SIZE(x) < least) return false; for (Py_ssize_t i = 0; i < Py_SIZE(x); i++) if (!point(t ? PyTuple_GET_ITEM(x, i) : PyList_GET_ITEM(x, i), p)) return false; return true; }
    default: return false; } }
// good_arguments(codes, named, args, kw): codes has three letters for each argument in order: the kind, "?" if it may be None, and the least length of a list. The
// last three belong to all further arguments. named: the same by name.
PyObject *good_arguments(PyObject *, PyObject *const *a, Py_ssize_t n) {
  if (n != 4 || !PyBytes_Check(a[0]) || !PyDict_Check(a[1]) || !PyTuple_Check(a[2]) || !PyDict_Check(a[3])) { PyErr_SetString(PyExc_TypeError, "good_arguments(codes, named, args, kw)"); return nullptr; }
  auto one = [](const char *c, PyObject *x) { return (x == Py_None && c[1] == '?') || good(c[0], c[2] - '0', x); }; const char *c = PyBytes_AS_STRING(a[0]); const Py_ssize_t m = PyBytes_GET_SIZE(a[0]) / 3 - 1;
  for (Py_ssize_t i = 0; i < PyTuple_GET_SIZE(a[2]); i++) if (!one(c + 3 * std::min(i, m), PyTuple_GET_ITEM(a[2], i))) Py_RETURN_FALSE;
  PyObject *k, *x; Py_ssize_t at = 0; if (PyDict_GET_SIZE(a[3])) while (PyDict_Next(a[3], &at, &k, &x)) { PyObject *q = PyDict_GetItem(a[1], k); if (!q || !one(PyBytes_AS_STRING(q), x)) Py_RETURN_FALSE; }
  Py_RETURN_TRUE; }
// Whether all expressions, shapes and entities in nested tuples, lists and dictionaries belong to the model; false also when that is not clear.
bool owned(const Graph *g, PyObject *model, PyObject *x) {
  if (PyFloat_Check(x) || PyLong_Check(x) || x == Py_None || PyUnicode_Check(x)) return true; if (Py_TYPE(x) == expr_t) { const Expr &e = py::handle(x).cast<const Expr &>(); return !e.g || e.g == g; }
  if (PyTuple_CheckExact(x) || PyList_CheckExact(x)) { const bool t = PyTuple_CheckExact(x); for (Py_ssize_t i = 0; i < Py_SIZE(x); i++) if (!owned(g, model, t ? PyTuple_GET_ITEM(x, i) : PyList_GET_ITEM(x, i))) return false; return true; }
  if (PyDict_Check(x)) { PyObject *k, *y; Py_ssize_t at = 0; while (PyDict_Next(x, &at, &k, &y)) if (!owned(g, model, y)) return false; return true; }
  if (PyFunction_Check(x)) return true; PyObject *m = PyObject_GetAttr(x, s_model); if (!m) { PyErr_Clear(); return false; } Py_DECREF(m); return m == model; }
PyObject *all_owned(PyObject *, PyObject *const *a, Py_ssize_t n) {
  if (n != 4) { PyErr_SetString(PyExc_TypeError, "all_owned(core, model, args, kw)"); return nullptr; } const Model &m = py::handle(a[0]).cast<const Model &>(); if (owned(&m.g, a[1], a[2]) && owned(&m.g, a[1], a[3])) Py_RETURN_TRUE; Py_RETURN_FALSE; }
PyMethodDef methods[] = {{"good_arguments", (PyCFunction)(void (*)(void))good_arguments, METH_FASTCALL, "Whether all arguments are plainly good."}, {"all_owned", (PyCFunction)(void (*)(void))all_owned, METH_FASTCALL, "Whether all arguments belong to the model."}, {nullptr, nullptr, 0, nullptr}};
}  // namespace

void bind_arguments(py::module_ &m) {
  expr_t = (PyTypeObject *)py::type::of<Expr>().ptr(); body_t = (PyTypeObject *)py::type::of<Body>().ptr(); s_b = PyUnicode_InternFromString("_b"); s_model = PyUnicode_InternFromString("model"); PyModule_AddFunctions(m.ptr(), methods); }
}  // namespace sc
