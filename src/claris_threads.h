#ifndef CLARIS_THREADS_H
#define CLARIS_THREADS_H

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <mutex>
#include <thread>
#include <vector>

namespace claris_par {

inline int resolve_threads(int n_threads) noexcept {
  if (n_threads <= 1) return 1;
  unsigned int hw = std::thread::hardware_concurrency();
  int cap = (hw > 0u) ? static_cast<int>(hw) : 1;
  return std::max(1, std::min(n_threads, cap));
}

// Static-chunk parallel_for over [0, n); callback receives (int i, int tid)
template <typename Fn>
inline void parallel_for_static(int n, int n_threads, Fn&& fn) {
  const int T = std::min(resolve_threads(n_threads), std::max(1, n));
  if (T <= 1 || n <= 1) {
    for (int i = 0; i < n; ++i) fn(i, 0);
    return;
  }
  std::vector<std::thread> workers;
  workers.reserve(static_cast<size_t>(T - 1));
  const int base = n / T;
  const int rem = n % T;
  int start = 0;
  for (int t = 0; t < T; ++t) {
    const int len = base + (t < rem ? 1 : 0);
    const int beg = start;
    const int end = start + len;
    start = end;
    if (t == T - 1) {
      for (int i = beg; i < end; ++i) fn(i, t);
    } else {
      workers.emplace_back([beg, end, t, &fn]() {
        for (int i = beg; i < end; ++i) fn(i, t);
      });
    }
  }
  for (auto& w : workers) w.join();
}

// Range-based static parallel_for over [0, n); callback receives (int beg, int end, int tid)
template <typename Fn>
inline void parallel_for_ranges(int n, int n_threads, Fn&& fn) {
  const int T = std::min(resolve_threads(n_threads), std::max(1, n));
  if (T <= 1 || n <= 1) {
    if (n > 0) fn(0, n, 0);
    return;
  }
  std::vector<std::thread> workers;
  workers.reserve(static_cast<size_t>(T - 1));
  const int base = n / T;
  const int rem = n % T;
  int start = 0;
  for (int t = 0; t < T; ++t) {
    const int len = base + (t < rem ? 1 : 0);
    const int beg = start;
    const int end = start + len;
    start = end;
    if (t == T - 1) {
      fn(beg, end, t);
    } else {
      workers.emplace_back([beg, end, t, &fn]() { fn(beg, end, t); });
    }
  }
  for (auto& w : workers) w.join();
}

// Dynamic-chunk parallel_for over [0, n); callback receives (int i, int tid)
template <typename Fn>
inline void parallel_for_dynamic(int n, int chunk, int n_threads, Fn&& fn) {
  const int T = std::min(resolve_threads(n_threads), std::max(1, n));
  if (T <= 1 || n <= 1) {
    for (int i = 0; i < n; ++i) fn(i, 0);
    return;
  }
  const int ch = std::max(1, chunk);
  std::atomic<int> next_idx{0};
  auto worker = [&](int tid) {
    while (true) {
      const int beg = next_idx.fetch_add(ch, std::memory_order_relaxed);
      if (beg >= n) break;
      const int end = std::min(n, beg + ch);
      for (int i = beg; i < end; ++i) fn(i, tid);
    }
  };
  std::vector<std::thread> workers;
  workers.reserve(static_cast<size_t>(T - 1));
  for (int t = 0; t < T - 1; ++t) {
    workers.emplace_back(worker, t);
  }
  worker(T - 1);
  for (auto& w : workers) w.join();
}

// Reusable C++17 sense-reversing barrier (portable across Apple Clang, GCC, MinGW)
struct SpinBarrier {
  const int count;
  std::atomic<int> arrived{0};
  std::atomic<int> generation{0};

  explicit SpinBarrier(int n_threads) noexcept : count(n_threads) {}

  inline void wait() noexcept {
    const int gen = generation.load(std::memory_order_acquire);
    if (arrived.fetch_add(1, std::memory_order_acq_rel) == count - 1) {
      arrived.store(0, std::memory_order_relaxed);
      generation.store(gen + 1, std::memory_order_release);
    } else {
      int spins = 0;
      while (generation.load(std::memory_order_acquire) == gen) {
        if (++spins > 1024) {
          std::this_thread::yield();
          spins = 0;
        }
      }
    }
  }
};

} // namespace claris_par

#endif // CLARIS_THREADS_H
