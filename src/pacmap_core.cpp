#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <random>

using namespace Rcpp;

// Fast deterministic RNG helper for mid-near and further pair sampling
static inline uint64_t splitmix64(uint64_t& x) {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Compute squared Euclidean distance between rows i and j of an N x P matrix (column-major)
static inline double row_sqdist(const double* X, int N, int P, int i, int j) {
  double acc = 0.0;
  for (int p = 0; p < P; ++p) {
    double diff = X[p * N + i] - X[p * N + j];
    acc += diff * diff;
  }
  return acc;
}

// Select PaCMAP Near (locally scaled), Mid-Near (2nd closest of 6), and Further pairs in C++
// [[Rcpp::export]]
List select_pacmap_pairs_cpp(
  NumericMatrix X_coords,
  IntegerMatrix knn_idx,
  NumericMatrix knn_dist,
  int n_nb,
  int n_mn,
  int n_fp,
  int seed = 42
) {
  const int N = X_coords.nrow();
  const int P = X_coords.ncol();
  const int k_avail = knn_idx.ncol();
  const double* Xptr = REAL(X_coords);

  // 1. Local neighborhood scale sigma_i = mean of 4th..6th NN distances (skipping self col 0)
  std::vector<double> sigma(N, 1.0);
  int c_start = (k_avail > 4) ? 4 : 1;
  int c_end = std::min(k_avail - 1, c_start + 2);
  for (int i = 0; i < N; ++i) {
    double s = 0.0;
    int cnt = 0;
    for (int c = c_start; c <= c_end; ++c) {
      double d = knn_dist(i, c);
      if (std::isfinite(d) && d > 0.0) {
        s += d;
        cnt++;
      }
    }
    sigma[i] = (cnt > 0) ? (s / cnt) : 1.0;
    if (sigma[i] < 1e-8) sigma[i] = 1e-8;
  }

  // 2. Near pairs: pick top n_nb scaled neighbors per point
  int eff_nb = std::min(n_nb, std::max(1, k_avail - 1));
  std::vector<int> nb_i;
  std::vector<int> nb_j;
  nb_i.reserve(static_cast<size_t>(N) * eff_nb);
  nb_j.reserve(static_cast<size_t>(N) * eff_nb);

  std::vector<std::pair<double, int>> cands;
  cands.reserve(k_avail);

  // Keep per-node neighbor set for excluding near neighbors from Further pairs
  std::vector<std::vector<int>> nb_lookup(N);

  for (int i = 0; i < N; ++i) {
    cands.clear();
    for (int c = 0; c < k_avail; ++c) {
      int j = knn_idx(i, c) - 1; // convert 1-based R index to 0-based
      if (j < 0 || j >= N || j == i) continue;
      double d = knn_dist(i, c);
      double scaled = (d * d) / (sigma[i] * sigma[j]);
      cands.emplace_back(scaled, j);
    }
    int take = std::min(eff_nb, static_cast<int>(cands.size()));
    if (take > 0) {
      std::partial_sort(cands.begin(), cands.begin() + take, cands.end());
      nb_lookup[i].reserve(take);
      for (int m = 0; m < take; ++m) {
        nb_i.push_back(i);
        nb_j.push_back(cands[m].second);
        nb_lookup[i].push_back(cands[m].second);
      }
    }
  }

  // 3. Mid-Near pairs: for each point and each of n_mn slots, sample 6 points & pick 2nd closest
  uint64_t rng_state = static_cast<uint64_t>(seed) + 123456789ULL;
  std::vector<int> mn_i;
  std::vector<int> mn_j;
  mn_i.reserve(static_cast<size_t>(N) * std::max(0, n_mn));
  mn_j.reserve(static_cast<size_t>(N) * std::max(0, n_mn));

  if (n_mn > 0 && N >= 7) {
    std::pair<double, int> sample6[6];
    for (int i = 0; i < N; ++i) {
      for (int m = 0; m < n_mn; ++m) {
        int picked = 0;
        int tries = 0;
        while (picked < 6 && tries < 60) {
          int cand = static_cast<int>(splitmix64(rng_state) % static_cast<uint64_t>(N));
          tries++;
          if (cand == i) continue;
          bool dup = false;
          for (int q = 0; q < picked; ++q) {
            if (sample6[q].second == cand) { dup = true; break; }
          }
          if (dup) continue;
          sample6[picked] = std::make_pair(row_sqdist(Xptr, N, P, i, cand), cand);
          picked++;
        }
        if (picked >= 2) {
          std::sort(sample6, sample6 + picked);
          mn_i.push_back(i);
          mn_j.push_back(sample6[1].second); // 2nd closest of 6
        }
      }
    }
  }

  // 4. Further pairs: sample n_fp random non-neighbors per point
  std::vector<int> fp_i;
  std::vector<int> fp_j;
  fp_i.reserve(static_cast<size_t>(N) * std::max(0, n_fp));
  fp_j.reserve(static_cast<size_t>(N) * std::max(0, n_fp));

  if (n_fp > 0 && N >= 4) {
    for (int i = 0; i < N; ++i) {
      int added = 0;
      int tries = 0;
      const auto& excl = nb_lookup[i];
      while (added < n_fp && tries < n_fp * 8) {
        int cand = static_cast<int>(splitmix64(rng_state) % static_cast<uint64_t>(N));
        tries++;
        if (cand == i) continue;
        bool is_nb = false;
        for (int v : excl) {
          if (v == cand) { is_nb = true; break; }
        }
        if (is_nb) continue;
        fp_i.push_back(i);
        fp_j.push_back(cand);
        added++;
      }
    }
  }

  IntegerMatrix nb_mat(static_cast<int>(nb_i.size()), 2);
  for (size_t k = 0; k < nb_i.size(); ++k) { nb_mat(k, 0) = nb_i[k]; nb_mat(k, 1) = nb_j[k]; }

  IntegerMatrix mn_mat(static_cast<int>(mn_i.size()), 2);
  for (size_t k = 0; k < mn_i.size(); ++k) { mn_mat(k, 0) = mn_i[k]; mn_mat(k, 1) = mn_j[k]; }

  IntegerMatrix fp_mat(static_cast<int>(fp_i.size()), 2);
  for (size_t k = 0; k < fp_i.size(); ++k) { fp_mat(k, 0) = fp_i[k]; fp_mat(k, 1) = fp_j[k]; }

  return List::create(
    Named("pair_nb") = nb_mat,
    Named("pair_mn") = mn_mat,
    Named("pair_fp") = fp_mat
  );
}

// 3-Phase PaCMAP Adam optimizer supporting arbitrary embedding dimension D >= 2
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
  double eps = 1e-7
) {
  const int N = Y_init.nrow();
  const int D = Y_init.ncol();
  const size_t ND = static_cast<size_t>(N) * static_cast<size_t>(D);

  // Row-major layout for cache-friendly pair gradient updates
  std::vector<double> Y(ND, 0.0);
  for (int i = 0; i < N; ++i) {
    for (int d = 0; d < D; ++d) {
      Y[static_cast<size_t>(i) * D + d] = Y_init(i, d);
    }
  }

  std::vector<double> grad(ND, 0.0);
  std::vector<double> m_adam(ND, 0.0);
  std::vector<double> v_adam(ND, 0.0);

  const int n_nb = pair_nb.nrow();
  const int n_mn = pair_mn.nrow();
  const int n_fp = pair_fp.nrow();

  std::vector<int> nb_u(n_nb), nb_v(n_nb);
  for (int k = 0; k < n_nb; ++k) { nb_u[k] = pair_nb(k, 0); nb_v[k] = pair_nb(k, 1); }

  std::vector<int> mn_u(n_mn), mn_v(n_mn);
  for (int k = 0; k < n_mn; ++k) { mn_u[k] = pair_mn(k, 0); mn_v[k] = pair_mn(k, 1); }

  std::vector<int> fp_u(n_fp), fp_v(n_fp);
  for (int k = 0; k < n_fp; ++k) { fp_u[k] = pair_fp(k, 0); fp_v[k] = pair_fp(k, 1); }

  const int total_iters = n_p1 + n_p2 + n_p3;
  double b1_pow = 1.0;
  double b2_pow = 1.0;

  for (int it = 0; it < total_iters; ++it) {
    double w_nb = 1.0;
    double w_mn = 0.0;
    double w_fp = 1.0;

    if (it < n_p1) {
      double frac = (n_p1 > 0) ? (static_cast<double>(it) / static_cast<double>(n_p1)) : 1.0;
      w_nb = 2.0;
      w_mn = 1000.0 * (1.0 - frac) + 3.0 * frac;
      w_fp = 1.0;
    } else if (it < n_p1 + n_p2) {
      w_nb = 3.0;
      w_mn = 3.0;
      w_fp = 1.0;
    } else {
      w_nb = 1.0;
      w_mn = 0.0;
      w_fp = 1.0;
    }

    std::fill(grad.begin(), grad.end(), 0.0);

    // Near pair attractive gradients: d/dy_i [ w_nb * d_tilde / (10 + d_tilde) ]
    if (w_nb > 0.0) {
      const double c_nb = 20.0 * w_nb;
      for (int k = 0; k < n_nb; ++k) {
        const size_t oi = static_cast<size_t>(nb_u[k]) * D;
        const size_t oj = static_cast<size_t>(nb_v[k]) * D;
        double d_tilde = 1.0;
        for (int d = 0; d < D; ++d) {
          double diff = Y[oi + d] - Y[oj + d];
          d_tilde += diff * diff;
        }
        double denom = 10.0 + d_tilde;
        double mult = c_nb / (denom * denom);
        for (int d = 0; d < D; ++d) {
          double g = mult * (Y[oi + d] - Y[oj + d]);
          grad[oi + d] += g;
          grad[oj + d] -= g;
        }
      }
    }

    // Mid-near pair attractive gradients: d/dy_i [ w_mn * d_tilde / (10000 + d_tilde) ]
    if (w_mn > 0.0) {
      const double c_mn = 20000.0 * w_mn;
      for (int k = 0; k < n_mn; ++k) {
        const size_t oi = static_cast<size_t>(mn_u[k]) * D;
        const size_t oj = static_cast<size_t>(mn_v[k]) * D;
        double d_tilde = 1.0;
        for (int d = 0; d < D; ++d) {
          double diff = Y[oi + d] - Y[oj + d];
          d_tilde += diff * diff;
        }
        double denom = 10000.0 + d_tilde;
        double mult = c_mn / (denom * denom);
        for (int d = 0; d < D; ++d) {
          double g = mult * (Y[oi + d] - Y[oj + d]);
          grad[oi + d] += g;
          grad[oj + d] -= g;
        }
      }
    }

    // Further pair repulsive gradients: d/dy_i [ w_fp / (1 + d_tilde) ]
    if (w_fp > 0.0) {
      const double c_fp = -2.0 * w_fp;
      for (int k = 0; k < n_fp; ++k) {
        const size_t oi = static_cast<size_t>(fp_u[k]) * D;
        const size_t oj = static_cast<size_t>(fp_v[k]) * D;
        double d_tilde = 1.0;
        for (int d = 0; d < D; ++d) {
          double diff = Y[oi + d] - Y[oj + d];
          d_tilde += diff * diff;
        }
        double denom = 1.0 + d_tilde;
        double mult = c_fp / (denom * denom);
        for (int d = 0; d < D; ++d) {
          double g = mult * (Y[oi + d] - Y[oj + d]);
          grad[oi + d] += g;
          grad[oj + d] -= g;
        }
      }
    }

    // Adam update
    b1_pow *= beta1;
    b2_pow *= beta2;
    const double lr_t = lr * std::sqrt(1.0 - b2_pow) / (1.0 - b1_pow);
    const double one_m_b1 = 1.0 - beta1;
    const double one_m_b2 = 1.0 - beta2;

    for (size_t idx = 0; idx < ND; ++idx) {
      double g = grad[idx];
      m_adam[idx] = beta1 * m_adam[idx] + one_m_b1 * g;
      v_adam[idx] = beta2 * v_adam[idx] + one_m_b2 * (g * g);
      Y[idx] -= lr_t * m_adam[idx] / (std::sqrt(v_adam[idx]) + eps);
    }
  }

  NumericMatrix out(N, D);
  for (int i = 0; i < N; ++i) {
    for (int d = 0; d < D; ++d) {
      out(i, d) = Y[static_cast<size_t>(i) * D + d];
    }
  }
  return out;
}
