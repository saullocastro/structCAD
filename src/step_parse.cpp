// Entities of a STEP file (ISO 10303-21) as Python objects, for step_in.parse.
#include <pybind11/pybind11.h>
#include <charconv>
#include <map>
#include <string>
#include "io.hpp"
namespace sc {
namespace py = pybind11;
namespace {
struct Reader {
  const char *p, *end; py::handle Ref, Enum, text;           // text: function for strings with codes of the standard
  bool word(char c) const { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '!'; }
  [[noreturn]] void bad(const char *q) const { throw py::value_error("STEP: cannot read " + std::string(py::repr(py::reinterpret_steal<py::object>(PyUnicode_DecodeLatin1(q, std::min<long>(40, end - q), nullptr))))); }
  void space() { while (p < end) { if (*p == ' ' || (*p >= '\t' && *p <= '\r')) p++; else if (*p == '/' && p + 1 < end && p[1] == '*') { const char *q = p + 2; while (q + 1 < end && !(q[0] == '*' && q[1] == '/')) q++; if (q + 1 >= end) bad(p); p = q + 2; } else break; } }
  char peek() { space(); return p < end ? *p : '\0'; }
  std::string name() { std::string s; while (p < end && word(*p)) s += (char)(*p >= 'a' && *p <= 'z' ? *p - 32 : *p), p++; return s; }
  py::object number() {
    const char *b = p, *q = p; bool real = false; if (q < end && (*q == '+' || *q == '-')) q++; const char *d = q; while (q < end && *q >= '0' && *q <= '9') q++; if (q == d) bad(b);
    if (q < end && *q == '.') { real = true; q++; while (q < end && *q >= '0' && *q <= '9') q++; } if (q < end && (*q == 'e' || *q == 'E')) { const char *r = q + 1; if (r < end && (*r == '+' || *r == '-')) r++; if (r < end && *r >= '0' && *r <= '9') { real = true; while (r < end && *r >= '0' && *r <= '9') r++; q = r; } }
    p = q; const char *f = *b == '+' ? b + 1 : b; if (!real) { if (q - f < 18) { long long v = 0; std::from_chars(f, q, v); return py::reinterpret_steal<py::object>(PyLong_FromLongLong(v)); } return py::reinterpret_steal<py::object>(PyLong_FromString(std::string(f, q).c_str(), nullptr, 10)); }
    double v = 0; if (std::from_chars(f, q, v).ec != std::errc()) v = PyFloat_AsDouble(py::float_(py::str(std::string(f, q))).ptr()); return py::float_(v); }
  py::object string() {
    const char *b = p++; std::string s; bool codes = false; for (;; p++) { if (p >= end) bad(b); if (*p == '\'') { if (p + 1 < end && p[1] == '\'') { s += '\''; p++; continue; } p++; break; } if (*p == '\n' || *p == '\r') continue; codes |= *p == '\\'; s += *p; }
    py::object u = py::reinterpret_steal<py::object>(PyUnicode_DecodeLatin1(s.data(), (Py_ssize_t)s.size(), nullptr)); return codes ? text(u) : u; }
  py::object value() {
    const char c = peek(), *b = p; if (c == '\'') return string(); if (c == '(') return list(); if (c == '$' || c == '*') { p++; return py::none(); }
    if (c == '#') { p++; long long n = 0; const auto r = std::from_chars(p, end, n); if (r.ec != std::errc() || *p == '-') bad(b); p = r.ptr; return Ref(n); }
    if (c == '.') { p++; const std::string s = name(); if (s.empty() || p >= end || *p != '.') bad(b); p++; return Enum(s); }
    if (c == '"') { const char *q = p + 1; while (q < end && *q != '"') q++; if (q >= end) bad(b); p = q + 1; return py::str(std::string(b, p)); }
    if (word(c) && !(c >= '0' && c <= '9')) { const std::string s = name(); if (peek() != '(') bad(b); return py::make_tuple(s, list()); }
    return number(); }
  py::list list() { py::list r; p++; for (;;) { const char c = peek(); if (c == ')') { p++; return r; } if (c == ',') { p++; continue; } if (c == '\0' || c == ';') bad(p); r.append(value()); } }
};
}  // namespace
void bind_step(py::module_ &mod) {
  // section: text between DATA; and ENDSEC;, in latin-1. Returns {number: {name: arguments}}.
  mod.def("parse_step", [](const py::bytes &section, const py::object &Ref, const py::object &Enum, const py::object &text, py::dict out) {
    char *s; Py_ssize_t n; PyBytes_AsStringAndSize(section.ptr(), &s, &n); Reader R{s, s + n, Ref, Enum, text}; std::map<std::string, py::str> names; auto key = [&](const std::string &k) { auto it = names.find(k); return it != names.end() ? it->second : names.emplace(k, py::str(k)).first->second; };
    while (R.peek()) { const char *b = R.p; long long id = 0; if (*R.p != '#') throw py::value_error("STEP: an entity was expected near " + std::string(py::repr(py::reinterpret_steal<py::object>(PyUnicode_DecodeLatin1(b, std::min<long>(40, R.end - b), nullptr))))); const auto r = std::from_chars(R.p + 1, R.end, id); if (r.ec != std::errc()) R.bad(b); R.p = r.ptr; if (R.peek() != '=') R.bad(b); R.p++;
      py::dict e; const bool many = R.peek() == '('; if (many) R.p++; while (R.word(R.peek())) { const std::string k = R.name(); if (R.peek() != '(') R.bad(b); e[key(k)] = R.list(); } if (many) { if (R.peek() != ')') R.bad(b); R.p++; }
      if (R.peek() != ';') throw py::value_error("STEP: entity #" + std::to_string(id) + " is not closed"); R.p++; out[py::int_(id)] = e; } });
}
}  // namespace sc
