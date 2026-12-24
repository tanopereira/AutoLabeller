#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <thread>
#include <utility>
#include <vector>
#include "claris_threads.h"

using namespace Rcpp;

// Fast deterministic RNG helper for mid-near and further pair sampling
static inline uint64_t splitmix64(uint64_t& x) noexcept {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Compute squared Euclidean distance between two row-major float vectors
static inline float row_sqdist_f(const float* a, const float* b, int P) noexcept {
  float acc = 0.0f;
  for (int p = 0; p < P; ++p) {
    float diff = a[p] - b[p];
    acc += diff * diff;
  }
  return acc;
}

struct PacPair {
  int32_t u;
  int32_t v;
};

// Select PaCMAP Near (locally scaled), Mid-Near (2nd closest of 6), and Further pairs in C++17
// Bitwise-deterministic across any n_threads >= 1 (per-row independent RNG seeds).
// [[Rcpp::export]]
List select_pacmap_pairs_cpp(
  NumericMatrix X_coords,
  IntegerMatrix knn_idx,
  NumericMatrix knn_dist,
  int n_nb,
  int n_mn,
  int n_fp,
  int seed = 42,
  int n_threads = 1
) {
  const int N = X_coords.nrow();
  const int P = X_coords.ncol();
  const int k_avail = knn_idx.ncol();
  const int T = (N >= 512) ? claris_par::resolve_threads(n_threads) : 1;

  // Copy R matrices into row-major C++ buffers on main thread (thread-safe & cache-friendly)
  std::vector<float> X_rm(static_cast<size_t>(N) * static_cast<size_t>(P));
  const double* Xptr = REAL(X_coords);
  for (int p = 0; p < P; ++p) {
    const double* col = Xptr + static_cast<size_t>(p) * static_cast<size_t>(N);
    for (int i = 0; i < N; ++i) {
      X_rm[static_cast<size_t>(i) * static_cast<size_t>(P) + static_cast<size_t>(p)] =
        static_cast<float>(col[i]);
    }
  }

  std::vector<int32_t> k_idx(static_cast<size_t>(N) * static_cast<size_t>(k_avail));
  std::vector<float> k_dst(static_cast<size_t>(N) * static_cast<size_t>(k_avail));
  const int* idx_ptr = INTEGER(knn_idx);
  const double* dst_ptr = REAL(knn_dist);
  for (int c = 0; c < k_avail; ++c) {
    const int* icol = idx_ptr + static_cast<size_t>(c) * static_cast<size_t>(N);
    const double* dcol = dst_ptr + static_cast<size_t>(c) * static_cast<size_t>(N);
    for (int i = 0; i < N; ++i) {
      const size_t pos = static_cast<size_t>(i) * static_cast<size_t>(k_avail) + static_cast<size_t>(c);
      k_idx[pos] = static_cast<int32_t>(icol[i] - 1); // 0-based
      k_dst[pos] = static_cast<float>(dcol[i]);
    }
  }

  // 1. Local neighborhood scale sigma_i = mean of 4th..6th NN distances (skipping self col 0)
  std::vector<float> sigma(N, 1.0f);
  const int c_start = (k_avail > 4) ? 4 : 1;
  const int c_end = std::min(k_avail - 1, c_start + 2);
  claris_par::parallel_for_static(N, T, [&](int i, int) {
    const float* row_d = k_dst.data() + static_cast<size_t>(i) * static_cast<size_t>(k_avail);
    float s = 0.0f;
    int cnt = 0;
    for (int c = c_start; c <= c_end; ++c) {
      float d = row_d[c];
      if (std::isfinite(d) && d > 0.0f) {
        s += d;
        cnt++;
      }
    }
    float sig = (cnt > 0) ? (s / static_cast<float>(cnt)) : 1.0f;
    if (sig < 1e-8f) sig = 1e-8f;
    sigma[i] = sig;
  });

  // 2. Near pairs: pick top eff_nb locally scaled neighbors per point
  const int eff_nb = std::min(n_nb, std::max(1, k_avail - 1));
  std::vector<int32_t> nb_slots(static_cast<size_t>(N) * static_cast<size_t>(eff_nb), -1);
  std::vector<int> nb_cnt(N, 0);

  claris_par::parallel_for_ranges(N, T, [&](int beg, int end, int) {
    std::vector<std::pair<float, int32_t>> cands;
    cands.reserve(static_cast<size_t>(k_avail));
    for (int i = beg; i < end; ++i) {
      cands.clear();
      const int32_t* row_j = k_idx.data() + static_cast<size_t>(i) * static_cast<size_t>(k_avail);
      const float* row_d = k_dst.data() + static_cast<size_t>(i) * static_cast<size_t>(k_avail);
      const float inv_si = 1.0f / sigma[i];
      for (int c = 0; c < k_avail; ++c) {
        const int32_t j = row_j[c];
        if (j < 0 || j >= N || j == i) continue;
        const float d = row_d[c];
        const float scaled = (d * d) * inv_si / sigma[j];
        cands.emplace_back(scaled, j);
      }
      const int take = std::min(eff_nb, static_cast<int>(cands.size()));
      if (take > 0) {
        std::partial_sort(cands.begin(), cands.begin() + take, cands.end());
        int32_t* out = nb_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(eff_nb);
        for (int m = 0; m < take; ++m) {
          out[m] = cands[m].second;
        }
        nb_cnt[i] = take;
      }
    }
  });

  // 3. Mid-Near pairs: for each point and each of n_mn slots, sample 6 points & pick 2nd closest
  const uint64_t base_seed = static_cast<uint64_t>(seed) + 123456789ULL;
  const int eff_mn = (n_mn > 0 && N >= 7) ? n_mn : 0;
  std::vector<int32_t> mn_slots(static_cast<size_t>(N) * static_cast<size_t>(eff_mn), -1);
  std::vector<int> mn_cnt(N, 0);

  if (eff_mn > 0) {
    claris_par::parallel_for_ranges(N, T, [&](int beg, int end, int) {
      std::pair<float, int32_t> sample6[6];
      for (int i = beg; i < end; ++i) {
        uint64_t rng_state = base_seed ^ (static_cast<uint64_t>(i + 1) * 0x9E3779B97F4A7C15ULL);
        const float* xi = X_rm.data() + static_cast<size_t>(i) * static_cast<size_t>(P);
        int32_t* out = mn_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(eff_mn);
        int added = 0;
        for (int m = 0; m < eff_mn; ++m) {
          int picked = 0;
          int tries = 0;
          while (picked < 6 && tries < 60) {
            int32_t cand = static_cast<int32_t>(splitmix64(rng_state) % static_cast<uint64_t>(N));
            tries++;
            if (cand == i) continue;
            bool dup = false;
            for (int q = 0; q < picked; ++q) {
              if (sample6[q].second == cand) { dup = true; break; }
            }
            if (dup) continue;
            const float* xc = X_rm.data() + static_cast<size_t>(cand) * static_cast<size_t>(P);
            sample6[picked] = std::make_pair(row_sqdist_f(xi, xc, P), cand);
            picked++;
          }
          if (picked >= 2) {
            std::sort(sample6, sample6 + picked);
            out[added++] = sample6[1].second; // 2nd closest of 6
          }
        }
        mn_cnt[i] = added;
      }
    });
  }

  // 4. Further pairs: sample n_fp random non-neighbors per point
  const int eff_fp = (n_fp > 0 && N >= 4) ? n_fp : 0;
  std::vector<int32_t> fp_slots(static_cast<size_t>(N) * static_cast<size_t>(eff_fp), -1);
  std::vector<int> fp_cnt(N, 0);

  if (eff_fp > 0) {
    claris_par::parallel_for_ranges(N, T, [&](int beg, int end, int) {
      for (int i = beg; i < end; ++i) {
        uint64_t rng_state = (base_seed ^ 0xBF58476D1CE4E5B9ULL) ^
                             (static_cast<uint64_t>(i + 1) * 0x94D049BB133111EBULL);
        const int32_t* excl = nb_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(eff_nb);
        const int n_excl = nb_cnt[i];
        int32_t* out = fp_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(eff_fp);
        int added = 0;
        int tries = 0;
        while (added < eff_fp && tries < eff_fp * 8) {
          int32_t cand = static_cast<int32_t>(splitmix64(rng_state) % static_cast<uint64_t>(N));
          tries++;
          if (cand == i) continue;
          bool is_nb = false;
          for (int q = 0; q < n_excl; ++q) {
            if (excl[q] == cand) { is_nb = true; break; }
          }
          if (is_nb) continue;
          out[added++] = cand;
        }
        fp_cnt[i] = added;
      }
    });
  }

  // Flatten compactly into R integer matrices on the main thread
  int tot_nb = 0, tot_mn = 0, tot_fp = 0;
  for (int i = 0; i < N; ++i) {
    tot_nb += nb_cnt[i];
    tot_mn += mn_cnt[i];
    tot_fp += fp_cnt[i];
  }

  IntegerMatrix nb_mat(tot_nb, 2);
  {
    int* c0 = INTEGER(nb_mat);
    int* c1 = c0 + tot_nb;
    int pos = 0;
    for (int i = 0; i < N; ++i) {
      const int32_t* src = nb_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(eff_nb);
      const int cnt = nb_cnt[i];
      for (int m = 0; m < cnt; ++m) {
        c0[pos] = i;
        c1[pos] = src[m];
        pos++;
      }
    }
  }

  IntegerMatrix mn_mat(tot_mn, 2);
  if (tot_mn > 0) {
    int* c0 = INTEGER(mn_mat);
    int* c1 = c0 + tot_mn;
    int pos = 0;
    for (int i = 0; i < N; ++i) {
      const int32_t* src = mn_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(eff_mn);
      const int cnt = mn_cnt[i];
      for (int m = 0; m < cnt; ++m) {
        c0[pos] = i;
        c1[pos] = src[m];
        pos++;
      }
    }
  }

  IntegerMatrix fp_mat(tot_fp, 2);
  if (tot_fp > 0) {
    int* c0 = INTEGER(fp_mat);
    int* c1 = c0 + tot_fp;
    int pos = 0;
    for (int i = 0; i < N; ++i) {
      const int32_t* src = fp_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(eff_fp);
      const int cnt = fp_cnt[i];
      for (int m = 0; m < cnt; ++m) {
        c0[pos] = i;
        c1[pos] = src[m];
        pos++;
      }
    }
  }

  return List::create(
    Named("pair_nb") = nb_mat,
    Named("pair_mn") = mn_mat,
    Named("pair_fp") = fp_mat
  );
}

// 3-Phase PaCMAP Adam optimizer supporting arbitrary embedding dimension D >= 2.
// Uses compact float32 working buffers and portable C++17 std::thread parallelism
// with deterministic thread-local gradient accumulation + fused Adam reduction.
// [[Rcpp::export]]
NumericMatrix pacmap_optimize_cpp(
  NumericMatrix Y_init,
  IntegerMatrix pair_nb,
  IntegerMatrix pair_mn,
  IntegerMatrix pair_fp,
  int n_p1 = 100,
  int n_p2 = 100,
  int n_p3 = 250,
  double lr = 1.0,
  double beta1 = 0.9,
  double beta2 = 0.999,
  double eps = 1e-7,
  int n_threads = 1
) {
  const int N = Y_init.nrow();
  const int D = Y_init.ncol();
  const size_t ND = static_cast<size_t>(N) * static_cast<size_t>(D);

  // Row-major float32 layout halves cache footprint for random pair scatter-adds
  std::vector<float> Y(ND, 0.0f);
  const double* y_in = REAL(Y_init);
  for (int d = 0; d < D; ++d) {
    const double* col = y_in + static_cast<size_t>(d) * static_cast<size_t>(N);
    for (int i = 0; i < N; ++i) {
      Y[static_cast<size_t>(i) * static_cast<size_t>(D) + static_cast<size_t>(d)] =
        static_cast<float>(col[i]);
    }
  }

  std::vector<float> m_adam(ND, 0.0f);
  std::vector<float> v_adam(ND, 0.0f);

  const int n_nb = pair_nb.nrow();
  const int n_mn = pair_mn.nrow();
  const int n_fp = pair_fp.nrow();

  std::vector<PacPair> nb_p(n_nb);
  if (n_nb > 0) {
    const int* c0 = INTEGER(pair_nb);
    const int* c1 = c0 + n_nb;
    for (int k = 0; k < n_nb; ++k) nb_p[k] = PacPair{c0[k], c1[k]};
  }

  std::vector<PacPair> mn_p(n_mn);
  if (n_mn > 0) {
    const int* c0 = INTEGER(pair_mn);
    const int* c1 = c0 + n_mn;
    for (int k = 0; k < n_mn; ++k) mn_p[k] = PacPair{c0[k], c1[k]};
  }

  std::vector<PacPair> fp_p(n_fp);
  if (n_fp > 0) {
    const int* c0 = INTEGER(pair_fp);
    const int* c1 = c0 + n_fp;
    for (int k = 0; k < n_fp; ++k) fp_p[k] = PacPair{c0[k], c1[k]};
  }

  const int total_iters = n_p1 + n_p2 + n_p3;
  const float b1_f = static_cast<float>(beta1);
  const float b2_f = static_cast<float>(beta2);
  const float one_m_b1 = 1.0f - b1_f;
  const float one_m_b2 = 1.0f - b2_f;
  const float eps_f = static_cast<float>(eps);

  // Cap thread-local gradient pool at <= 128 MB to preserve linear-memory budget
  int T = (N >= 256 && ND > 0) ? claris_par::resolve_threads(n_threads) : 1;
  if (T > 1) {
    const size_t bytes_per_buf = std::max<size_t>(1, ND * sizeof(float));
    const size_t max_bufs = std::max<size_t>(1, (128ULL * 1024ULL * 1024ULL) / bytes_per_buf);
    if (static_cast<size_t>(T) > max_bufs) T = static_cast<int>(max_bufs);
  }

  // Precompute per-epoch schedule scalars once
  std::vector<float> sched_c_nb(total_iters);
  std::vector<float> sched_c_mn(total_iters);
  std::vector<float> sched_c_fp(total_iters);
  std::vector<float> sched_lr_t(total_iters);
  double b1_pow = 1.0;
  double b2_pow = 1.0;
  for (int it = 0; it < total_iters; ++it) {
    double w_nb = 1.0, w_mn = 0.0, w_fp = 1.0;
    if (it < n_p1) {
      double frac = (n_p1 > 0) ? (static_cast<double>(it) / static_cast<double>(n_p1)) : 1.0;
      w_nb = 2.0;
      w_mn = 1000.0 * (1.0 - frac) + 3.0 * frac;
      w_fp = 1.0;
    } else if (it < n_p1 + n_p2) {
      w_nb = 3.0;
      w_mn = 3.0;
      w_fp = 1.0;
    }
    sched_c_nb[it] = static_cast<float>(20.0 * w_nb);
    sched_c_mn[it] = static_cast<float>(20000.0 * w_mn);
    sched_c_fp[it] = static_cast<float>(-2.0 * w_fp);
    b1_pow *= beta1;
    b2_pow *= beta2;
    sched_lr_t[it] = static_cast<float>(lr * std::sqrt(1.0 - b2_pow) / (1.0 - b1_pow));
  }

  auto accum_pairs = [D](const PacPair* pairs, int beg, int end,
                         const float* Yp, float* gp,
                         float c_scale, float shift) noexcept {
    for (int k = beg; k < end; ++k) {
      const size_t oi = static_cast<size_t>(pairs[k].u) * static_cast<size_t>(D);
      const size_t oj = static_cast<size_t>(pairs[k].v) * static_cast<size_t>(D);
      const float* yi = Yp + oi;
      const float* yj = Yp + oj;
      float d_tilde = 1.0f;
      for (int d = 0; d < D; ++d) {
        float diff = yi[d] - yj[d];
        d_tilde += diff * diff;
      }
      const float denom = shift + d_tilde;
      const float mult = c_scale / (denom * denom);
      float* gi = gp + oi;
      float* gj = gp + oj;
      for (int d = 0; d < D; ++d) {
        float g = mult * (yi[d] - yj[d]);
        gi[d] += g;
        gj[d] -= g;
      }
    }
  };

  if (T <= 1) {
    std::vector<float> grad(ND, 0.0f);
    for (int it = 0; it < total_iters; ++it) {
      std::fill(grad.begin(), grad.end(), 0.0f);
      if (sched_c_nb[it] > 0.0f) accum_pairs(nb_p.data(), 0, n_nb, Y.data(), grad.data(), sched_c_nb[it], 10.0f);
      if (sched_c_mn[it] > 0.0f) accum_pairs(mn_p.data(), 0, n_mn, Y.data(), grad.data(), sched_c_mn[it], 10000.0f);
      if (sched_c_fp[it] < 0.0f) accum_pairs(fp_p.data(), 0, n_fp, Y.data(), grad.data(), sched_c_fp[it], 1.0f);

      const float lr_t = sched_lr_t[it];
      for (size_t idx = 0; idx < ND; ++idx) {
        const float g = grad[idx];
        const float m = b1_f * m_adam[idx] + one_m_b1 * g;
        const float v = b2_f * v_adam[idx] + one_m_b2 * (g * g);
        m_adam[idx] = m;
        v_adam[idx] = v;
        Y[idx] -= lr_t * m / (std::sqrt(v) + eps_f);
      }
    }
  } else {
    // Persistent worker team across all epochs: 0 thread-spawn overhead per epoch
    std::vector<std::vector<float>> grads(static_cast<size_t>(T), std::vector<float>(ND, 0.0f));
    claris_par::SpinBarrier barrier(T);

    auto slice_bounds = [T](int total, int tid, int& beg, int& end) noexcept {
      const int base = total / T;
      const int rem = total % T;
      beg = tid * base + std::min(tid, rem);
      end = beg + base + (tid < rem ? 1 : 0);
    };
    auto slice_bounds_sz = [T](size_t total, int tid, size_t& beg, size_t& end) noexcept {
      const size_t base = total / static_cast<size_t>(T);
      const size_t rem = total % static_cast<size_t>(T);
      const size_t ut = static_cast<size_t>(tid);
      beg = ut * base + std::min(ut, rem);
      end = beg + base + (ut < rem ? 1u : 0u);
    };

    auto worker = [&](int tid) {
      int nb_beg = 0, nb_end = 0;
      int mn_beg = 0, mn_end = 0;
      int fp_beg = 0, fp_end = 0;
      size_t nd_beg = 0, nd_end = 0;
      slice_bounds(n_nb, tid, nb_beg, nb_end);
      slice_bounds(n_mn, tid, mn_beg, mn_end);
      slice_bounds(n_fp, tid, fp_beg, fp_end);
      slice_bounds_sz(ND, tid, nd_beg, nd_end);

      float* my_grad = grads[static_cast<size_t>(tid)].data();

      for (int it = 0; it < total_iters; ++it) {
        std::memset(my_grad, 0, ND * sizeof(float));
        if (sched_c_nb[it] > 0.0f && nb_beg < nb_end) {
          accum_pairs(nb_p.data(), nb_beg, nb_end, Y.data(), my_grad, sched_c_nb[it], 10.0f);
        }
        if (sched_c_mn[it] > 0.0f && mn_beg < mn_end) {
          accum_pairs(mn_p.data(), mn_beg, mn_end, Y.data(), my_grad, sched_c_mn[it], 10000.0f);
        }
        if (sched_c_fp[it] < 0.0f && fp_beg < fp_end) {
          accum_pairs(fp_p.data(), fp_beg, fp_end, Y.data(), my_grad, sched_c_fp[it], 1.0f);
        }

        barrier.wait();

        // Fused thread-local gradient reduction + Adam update on disjoint slice [nd_beg, nd_end)
        const float lr_t = sched_lr_t[it];
        for (size_t idx = nd_beg; idx < nd_end; ++idx) {
          float g = 0.0f;
          for (int t = 0; t < T; ++t) {
            g += grads[static_cast<size_t>(t)][idx];
          }
          const float m = b1_f * m_adam[idx] + one_m_b1 * g;
          const float v = b2_f * v_adam[idx] + one_m_b2 * (g * g);
          m_adam[idx] = m;
          v_adam[idx] = v;
          Y[idx] -= lr_t * m / (std::sqrt(v) + eps_f);
        }

        barrier.wait();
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

  NumericMatrix out(N, D);
  double* out_ptr = REAL(out);
  for (int d = 0; d < D; ++d) {
    double* col = out_ptr + static_cast<size_t>(d) * static_cast<size_t>(N);
    for (int i = 0; i < N; ++i) {
      col[i] = static_cast<double>(Y[static_cast<size_t>(i) * static_cast<size_t>(D) + static_cast<size_t>(d)]);
    }
  }
  return out;
}
