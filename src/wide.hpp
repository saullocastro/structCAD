// Four numbers at a time. The same operations in the same order as in the scalar code give the same digits.
#pragma once
namespace sc {
#if defined(__x86_64__) && defined(__gnu_linux__) && !defined(__clang__)
#define SC_WIDE __attribute__((target_clones("avx", "default")))
#else
#define SC_WIDE
#endif
#define SC_IN static inline __attribute__((always_inline))
typedef double D4 __attribute__((vector_size(32), aligned(8), may_alias));
typedef long long L4 __attribute__((vector_size(32), aligned(8), may_alias));
SC_IN void cross4(const D4* a, const D4* b, D4* r) {
  r[0] = a[1] * b[2] - a[2] * b[1];
  r[1] = a[2] * b[0] - a[0] * b[2];
  r[2] = a[0] * b[1] - a[1] * b[0];
}
SC_IN void dot4(const D4* a, const D4* b, D4& r) { r = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
SC_IN void least4(const D4& a, D4& m) { m = a < m ? a : m; }
}  // namespace sc
