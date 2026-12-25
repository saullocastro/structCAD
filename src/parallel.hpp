// Independent work on several processors: f(0) ... f(n - 1), each writing to its own place, so that the result does not depend on the number of threads.
#pragma once
#include <algorithm>
#include <cstdlib>
#include <exception>
#include <vector>
#if !defined(__EMSCRIPTEN__) || defined(__EMSCRIPTEN_PTHREADS__)
#include <atomic>
#include <mutex>
#include <system_error>
#include <thread>
#define SC_THREADS 1
#endif
namespace sc {
// OMP_NUM_THREADS, read at every call; without it at most 4, as a computer may be shared
inline int threads() {
#ifdef SC_THREADS
  if (const char *s = std::getenv("OMP_NUM_THREADS")) if (const int n = std::atoi(s); n > 0) return n < 256 ? n : 256;
  const int n = (int)std::thread::hardware_concurrency(); return n < 1 ? 1 : n < 4 ? n : 4;
#else
  return 1;
#endif
}
// If some calls fail, the exception of the smallest index is thrown, the one that a loop would meet first
template <class F> void parallel(size_t n, const F &f) {
#ifdef SC_THREADS
  if (const size_t k = std::min(n, (size_t)threads()); k > 1) {
    std::atomic<size_t> next{0}, stop{n}; std::mutex lock; std::exception_ptr e;
    auto work = [&]() { for (size_t i; (i = next++) < stop;) try { f(i); } catch (...) { std::lock_guard<std::mutex> g(lock); if (i < stop) { stop = i; e = std::current_exception(); } } };
    std::vector<std::thread> T; for (size_t i = 1; i < k; i++) try { T.emplace_back(work); } catch (const std::system_error &) { break; }      // no more threads: the others do the work
    work(); for (auto &t : T) t.join(); if (e) std::rethrow_exception(e); return; }
#endif
  for (size_t i = 0; i < n; i++) f(i); }
}  // namespace sc
