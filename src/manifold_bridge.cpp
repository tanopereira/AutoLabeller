#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>
#include "claris_threads.h"

using namespace Rcpp;

namespace claris_mf {

static inline uint64_t splitmix64(uint64_t x) noexcept {
  uint64_t z = (x + 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Row-major feature space supporting continuous coordinates plus optional
// reliability-weighted nominal Hamming mismatch.
struct ManifoldSpace {
  int n_rows = 0;
  int d_cont = 0;
  int c_nom = 0;
  std::vector<float> coords;         // n_rows * d_cont row-major
  std::vector<uint16_t> nom_slots;   // n_rows * c_nom row-major
  std::vector<float> nom_rho;        // n_rows * c_nom row-major
  std::vector<float> nu_nom;         // c_nom

  void reset() {
    n_rows = 0;
    d_cont = 0;
    c_nom = 0;
    coords.clear();
    nom_slots.clear();
    nom_rho.clear();
    nu_nom.clear();
  }

  void init_from_r(const NumericMatrix& X,
                   const Nullable<IntegerMatrix>& nom_slots_r,
                   const Nullable<NumericMatrix>& nom_rho_r,
                   const Nullable<NumericVector>& nu_nom_r) {
    reset();
    n_rows = X.nrow();
    d_cont = X.ncol();
    if (n_rows <= 0) return;

    coords.assign(static_cast<size_t>(n_rows) * static_cast<size_t>(d_cont), 0.0f);
    const double* xp = REAL(X);
    for (int j = 0; j < d_cont; ++j) {
      const double* col = xp + static_cast<size_t>(j) * static_cast<size_t>(n_rows);
      for (int i = 0; i < n_rows; ++i) {
        double v = col[i];
        coords[static_cast<size_t>(i) * static_cast<size_t>(d_cont) + static_cast<size_t>(j)] =
            std::isfinite(v) ? static_cast<float>(v) : 0.0f;
      }
    }

    if (nom_slots_r.isNotNull() && nom_rho_r.isNotNull() && nu_nom_r.isNotNull()) {
      IntegerMatrix ns(nom_slots_r);
      NumericMatrix nr(nom_rho_r);
      NumericVector nu(nu_nom_r);
      if (ns.nrow() == n_rows && ns.ncol() > 0 &&
          nr.nrow() == n_rows && nr.ncol() == ns.ncol() &&
          nu.size() == ns.ncol()) {
        c_nom = ns.ncol();
        const size_t tot = static_cast<size_t>(n_rows) * static_cast<size_t>(c_nom);
        nom_slots.assign(tot, 0u);
        nom_rho.assign(tot, 0.0f);
        nu_nom.assign(static_cast<size_t>(c_nom), 1.0f);
        for (int c = 0; c < c_nom; ++c) {
          double w = nu[c];
          nu_nom[c] = (std::isfinite(w) && w > 0.0) ? static_cast<float>(w) : 0.0f;
          for (int i = 0; i < n_rows; ++i) {
            int s_val = ns(i, c);
            double r_val = nr(i, c);
            size_t idx = static_cast<size_t>(i) * static_cast<size_t>(c_nom) + static_cast<size_t>(c);
            nom_slots[idx] = (s_val == NA_INTEGER || s_val < 0)
                                 ? static_cast<uint16_t>(65535u)
                                 : static_cast<uint16_t>(std::min(s_val, 65534));
            nom_rho[idx] = std::isfinite(r_val) ? static_cast<float>(std::max(0.0, r_val)) : 0.0f;
          }
        }
      }
    }
  }

  inline const float* row_ptr(int i) const noexcept {
    return coords.data() + static_cast<size_t>(i) * static_cast<size_t>(d_cont);
  }
  inline const uint16_t* nom_slot_ptr(int i) const noexcept {
    return (c_nom > 0) ? (nom_slots.data() + static_cast<size_t>(i) * static_cast<size_t>(c_nom)) : nullptr;
  }
  inline const float* nom_rho_ptr(int i) const noexcept {
    return (c_nom > 0) ? (nom_rho.data() + static_cast<size_t>(i) * static_cast<size_t>(c_nom)) : nullptr;
  }

  inline float dist_sq_raw(const float* xi, const uint16_t* si, const float* ri,
                           const float* xj, const uint16_t* sj, const float* rj) const noexcept {
    float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
    int m = 0;
    for (; m + 3 < d_cont; m += 4) {
      float d0 = xi[m] - xj[m];
      float d1 = xi[m + 1] - xj[m + 1];
      float d2 = xi[m + 2] - xj[m + 2];
      float d3 = xi[m + 3] - xj[m + 3];
      s0 += d0 * d0;
      s1 += d1 * d1;
      s2 += d2 * d2;
      s3 += d3 * d3;
    }
    float dp = (s0 + s1) + (s2 + s3);
    for (; m < d_cont; ++m) {
      float dm = xi[m] - xj[m];
      dp += dm * dm;
    }
    float dn = 0.0f;
    if (c_nom > 0 && si && sj && ri && rj) {
      for (int c = 0; c < c_nom; ++c) {
        if (si[c] != sj[c]) dn += nu_nom[c] * ri[c] * rj[c];
      }
    }
    float tot = dp + dn;
    return (tot > 0.0f) ? tot : 0.0f;
  }

  inline float dist_sq(int i, int j) const noexcept {
    return dist_sq_raw(row_ptr(i), nom_slot_ptr(i), nom_rho_ptr(i),
                       row_ptr(j), nom_slot_ptr(j), nom_rho_ptr(j));
  }

  inline float dist_sq_to_query(int j, const float* qx, const uint16_t* qs, const float* qr) const noexcept {
    return dist_sq_raw(qx, qs, qr, row_ptr(j), nom_slot_ptr(j), nom_rho_ptr(j));
  }
};

struct NbrEntry {
  float dist = std::numeric_limits<float>::infinity();
  int32_t id = -1;
  uint8_t is_new = 0u;
};

struct DistId {
  float dist = std::numeric_limits<float>::infinity();
  int32_t id = -1;
};

inline bool dist_id_less(const DistId& a, const DistId& b) noexcept {
  return (a.dist != b.dist) ? (a.dist < b.dist) : (a.id < b.id);
}

inline bool nbr_less(const NbrEntry& a, const NbrEntry& b) noexcept {
  return (a.dist != b.dist) ? (a.dist < b.dist) : (a.id < b.id);
}

struct SparseEdge {
  int32_t u = 0;
  int32_t v = 0;
  float raw_dist = 0.0f;
  float mr_dist = 0.0f;
  float fuzzy_dist = 0.0f;
  float fuzzy_w = 0.0f;
};

// Bitwise thread-count-deterministic NN-Descent k-NN graph + CSR beam search index.
class DeterministicNNDescent {
public:
  int n_rows = 0;
  int k_nbrs = 0;
  std::vector<int32_t> knn_ids;
  std::vector<float> knn_d2;

  std::vector<int32_t> adj_offsets;
  std::vector<int32_t> adj_ids;
  std::vector<int32_t> entry_seeds;

  void reset() {
    n_rows = 0;
    k_nbrs = 0;
    knn_ids.clear();
    knn_d2.clear();
    adj_offsets.clear();
    adj_ids.clear();
    entry_seeds.clear();
  }

  void build(const ManifoldSpace& space,
             int k_req = 16,
             uint64_t seed = 42ULL,
             int max_iters = 10,
             double delta = 0.002,
             int max_cand_cap = 16,
             bool build_search_graph = true,
             int n_threads = 1) {
    reset();
    n_rows = space.n_rows;
    if (n_rows <= 1) return;
    k_nbrs = std::clamp(k_req, 1, n_rows - 1);
    const int T = claris_par::resolve_threads(n_threads);

    knn_ids.assign(static_cast<size_t>(n_rows) * static_cast<size_t>(k_nbrs), -1);
    knn_d2.assign(static_cast<size_t>(n_rows) * static_cast<size_t>(k_nbrs),
                  std::numeric_limits<float>::infinity());

    constexpr int kExactThresh = 512;
    if (n_rows <= kExactThresh || n_rows <= 3 * k_nbrs) {
      const int t_ex = (n_rows >= 32) ? T : 1;
      claris_par::parallel_for_static(n_rows, t_ex, [&](int i, int) {
        std::vector<DistId> heap;
        heap.reserve(k_nbrs);
        auto max_cmp = [](const DistId& a, const DistId& b) noexcept { return dist_id_less(a, b); };
        for (int j = 0; j < n_rows; ++j) {
          if (j == i) continue;
          float d2 = space.dist_sq(i, j);
          DistId cand{d2, j};
          if (static_cast<int>(heap.size()) < k_nbrs) {
            heap.push_back(cand);
            if (static_cast<int>(heap.size()) == k_nbrs) {
              std::make_heap(heap.begin(), heap.end(), max_cmp);
            }
          } else if (dist_id_less(cand, heap[0])) {
            std::pop_heap(heap.begin(), heap.end(), max_cmp);
            heap.back() = cand;
            std::push_heap(heap.begin(), heap.end(), max_cmp);
          }
        }
        std::sort(heap.begin(), heap.end(), dist_id_less);
        const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k_nbrs);
        for (int t = 0; t < k_nbrs; ++t) {
          knn_ids[base + static_cast<size_t>(t)] = heap[t].id;
          knn_d2[base + static_cast<size_t>(t)] = heap[t].dist;
        }
      });
      if (build_search_graph) finalize_search_graph(space, seed, T);
      return;
    }

    std::vector<NbrEntry> graph(static_cast<size_t>(n_rows) * static_cast<size_t>(k_nbrs));

    const int t_init = (n_rows >= 256) ? T : 1;
    claris_par::parallel_for_static(n_rows, t_init, [&](int i, int) {
      std::vector<int32_t> picked;
      picked.reserve(k_nbrs);
      uint64_t st = seed ^ (static_cast<uint64_t>(i + 1) * 0x9E3779B97F4A7C15ULL);
      for (int t = 0; t < k_nbrs; ++t) {
        int32_t j = -1;
        for (int tries = 0; tries < 64; ++tries) {
          st = splitmix64(st + static_cast<uint64_t>(tries) * 0xBF58476D1CE4E5B9ULL + 1ULL);
          int32_t cand = static_cast<int32_t>(st % static_cast<uint64_t>(n_rows));
          if (cand == i) continue;
          bool dup = false;
          for (int32_t p : picked) {
            if (p == cand) { dup = true; break; }
          }
          if (!dup) { j = cand; break; }
        }
        if (j < 0) {
          j = (i + t + 1) % n_rows;
          while (j == i || std::find(picked.begin(), picked.end(), j) != picked.end()) {
            j = (j + 1) % n_rows;
          }
        }
        picked.push_back(j);
      }
      NbrEntry* row = graph.data() + static_cast<size_t>(i) * static_cast<size_t>(k_nbrs);
      for (int t = 0; t < k_nbrs; ++t) {
        row[t] = NbrEntry{space.dist_sq(i, picked[t]), picked[t], 1u};
      }
      std::sort(row, row + k_nbrs, nbr_less);
    });

    const int rho_cap = std::clamp(max_cand_cap, 4, std::max(4, k_nbrs));
    const int kChunk = 2048;

    struct CandProposal {
      int32_t target;
      int32_t nbr;
      float dist;
    };

    std::vector<std::vector<int32_t>> new_fwd(n_rows), old_fwd(n_rows);
    std::vector<std::vector<int32_t>> new_rev(n_rows), old_rev(n_rows);
    std::vector<float> worst_d(n_rows, std::numeric_limits<float>::infinity());
    std::vector<int32_t> worst_id(n_rows, std::numeric_limits<int32_t>::max());

    auto cap_list_det = [](std::vector<int32_t>& vec, int cap, uint64_t hseed) {
      if (static_cast<int>(vec.size()) <= cap) return;
      std::vector<std::pair<uint64_t, int32_t>> keyed;
      keyed.reserve(vec.size());
      for (int32_t id : vec) {
        keyed.emplace_back(splitmix64(hseed ^ static_cast<uint64_t>(id + 1)), id);
      }
      std::nth_element(keyed.begin(), keyed.begin() + cap, keyed.end(),
                       [](const auto& a, const auto& b) {
                         return (a.first != b.first) ? (a.first < b.first) : (a.second < b.second);
                       });
      vec.resize(cap);
      for (int t = 0; t < cap; ++t) vec[t] = keyed[t].second;
      std::sort(vec.begin(), vec.end());
    };

    auto insert_sorted = [&](NbrEntry* row, float d, int32_t nbr) -> bool {
      const NbrEntry& last = row[k_nbrs - 1];
      if (d > last.dist || (d == last.dist && nbr >= last.id)) return false;
      for (int t = 0; t < k_nbrs; ++t) {
        if (row[t].id == nbr) return false;
      }
      int pos = k_nbrs - 1;
      while (pos > 0 && (d < row[pos - 1].dist || (d == row[pos - 1].dist && nbr < row[pos - 1].id))) {
        row[pos] = row[pos - 1];
        --pos;
      }
      row[pos] = NbrEntry{d, nbr, 1u};
      return true;
    };

    for (int it = 0; it < max_iters; ++it) {
      const uint64_t it_seed = splitmix64(seed + static_cast<uint64_t>(it + 1) * 0xD1B54A32D192ED03ULL);

      for (int i = 0; i < n_rows; ++i) {
        new_fwd[i].clear();
        old_fwd[i].clear();
        new_rev[i].clear();
        old_rev[i].clear();
        NbrEntry* row = graph.data() + static_cast<size_t>(i) * static_cast<size_t>(k_nbrs);
        worst_d[i] = row[k_nbrs - 1].dist;
        worst_id[i] = row[k_nbrs - 1].id;
        for (int t = 0; t < k_nbrs; ++t) {
          if (row[t].id < 0) continue;
          if (row[t].is_new) new_fwd[i].push_back(row[t].id);
          else old_fwd[i].push_back(row[t].id);
        }
        if (static_cast<int>(new_fwd[i].size()) > rho_cap) {
          cap_list_det(new_fwd[i], rho_cap, it_seed ^ (static_cast<uint64_t>(i) << 32) ^ 11ULL);
          for (int t = 0; t < k_nbrs; ++t) {
            if (row[t].is_new && std::binary_search(new_fwd[i].begin(), new_fwd[i].end(), row[t].id)) {
              row[t].is_new = 0u;
            }
          }
        } else {
          std::sort(new_fwd[i].begin(), new_fwd[i].end());
          for (int t = 0; t < k_nbrs; ++t) row[t].is_new = 0u;
        }
        std::sort(old_fwd[i].begin(), old_fwd[i].end());
        cap_list_det(old_fwd[i], rho_cap, it_seed ^ (static_cast<uint64_t>(i) << 32) ^ 23ULL);
      }

      for (int i = 0; i < n_rows; ++i) {
        for (int32_t j : new_fwd[i]) new_rev[j].push_back(i);
        for (int32_t j : old_fwd[i]) old_rev[j].push_back(i);
      }

      std::vector<NbrEntry> graph_next = graph;
      int64_t total_updates = 0;

      for (int h0 = 0; h0 < n_rows; h0 += kChunk) {
        const int h1 = std::min(n_rows, h0 + kChunk);
        const int ch_len = h1 - h0;
        std::vector<std::vector<CandProposal>> chunk_props(ch_len);

        const int t_ch = (ch_len >= 64) ? T : 1;
        claris_par::parallel_for_dynamic(ch_len, 32, t_ch, [&](int ci, int) {
          const int hub = h0 + ci;
          std::vector<int32_t> n_list = new_fwd[hub];
          std::vector<int32_t> nr = new_rev[hub];
          cap_list_det(nr, rho_cap, it_seed ^ (static_cast<uint64_t>(hub) << 32) ^ 37ULL);
          n_list.insert(n_list.end(), nr.begin(), nr.end());
          std::sort(n_list.begin(), n_list.end());
          n_list.erase(std::unique(n_list.begin(), n_list.end()), n_list.end());
          if (n_list.empty()) return;

          std::vector<int32_t> o_list = old_fwd[hub];
          std::vector<int32_t> orv = old_rev[hub];
          cap_list_det(orv, rho_cap, it_seed ^ (static_cast<uint64_t>(hub) << 32) ^ 53ULL);
          o_list.insert(o_list.end(), orv.begin(), orv.end());
          std::sort(o_list.begin(), o_list.end());
          o_list.erase(std::unique(o_list.begin(), o_list.end()), o_list.end());

          auto& out_vec = chunk_props[ci];
          const int ns = static_cast<int>(n_list.size());
          const int os = static_cast<int>(o_list.size());

          for (int a = 0; a < ns; ++a) {
            const int32_t u = n_list[a];
            const float wu = worst_d[u];
            const int32_t wiu = worst_id[u];
            for (int b = a + 1; b < ns; ++b) {
              const int32_t v = n_list[b];
              const float d2 = space.dist_sq(u, v);
              if (d2 < wu || (d2 == wu && v < wiu)) out_vec.push_back(CandProposal{u, v, d2});
              if (d2 < worst_d[v] || (d2 == worst_d[v] && u < worst_id[v])) out_vec.push_back(CandProposal{v, u, d2});
            }
          }
          for (int a = 0; a < ns; ++a) {
            const int32_t u = n_list[a];
            const float wu = worst_d[u];
            const int32_t wiu = worst_id[u];
            for (int b = 0; b < os; ++b) {
              const int32_t v = o_list[b];
              if (u == v) continue;
              const float d2 = space.dist_sq(u, v);
              if (d2 < wu || (d2 == wu && v < wiu)) out_vec.push_back(CandProposal{u, v, d2});
              if (d2 < worst_d[v] || (d2 == worst_d[v] && u < worst_id[v])) out_vec.push_back(CandProposal{v, u, d2});
            }
          }
        });

        for (int ci = 0; ci < ch_len; ++ci) {
          for (const auto& p : chunk_props[ci]) {
            NbrEntry* dst = graph_next.data() + static_cast<size_t>(p.target) * static_cast<size_t>(k_nbrs);
            if (insert_sorted(dst, p.dist, p.nbr)) ++total_updates;
          }
        }
      }

      graph.swap(graph_next);
      const double upd_rate = static_cast<double>(total_updates) /
                              static_cast<double>(std::max<int64_t>(1, static_cast<int64_t>(n_rows) * k_nbrs));
      if (upd_rate < delta) break;
    }

    for (int i = 0; i < n_rows; ++i) {
      const NbrEntry* row = graph.data() + static_cast<size_t>(i) * static_cast<size_t>(k_nbrs);
      const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k_nbrs);
      for (int t = 0; t < k_nbrs; ++t) {
        knn_ids[base + static_cast<size_t>(t)] = row[t].id;
        knn_d2[base + static_cast<size_t>(t)] = row[t].dist;
      }
    }

    if (build_search_graph) finalize_search_graph(space, seed, T);
  }

  void finalize_search_graph(const ManifoldSpace& space, uint64_t seed, int n_threads = 1) {
    adj_offsets.clear();
    adj_ids.clear();
    entry_seeds.clear();
    if (n_rows <= 0 || k_nbrs <= 0) return;

    const int deg_cap = std::min(n_rows - 1, std::max(16, 2 * k_nbrs));
    std::vector<std::vector<DistId>> rev_lists(n_rows);
    for (int i = 0; i < n_rows; ++i) {
      const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k_nbrs);
      for (int t = 0; t < k_nbrs; ++t) {
        int32_t j = knn_ids[base + static_cast<size_t>(t)];
        if (j >= 0 && j < n_rows && j != i) {
          rev_lists[j].push_back(DistId{knn_d2[base + static_cast<size_t>(t)], i});
        }
      }
    }

    adj_offsets.assign(static_cast<size_t>(n_rows) + 1u, 0);
    std::vector<std::vector<int32_t>> merged_adj(n_rows);
    const int t_fin = (n_rows >= 256) ? claris_par::resolve_threads(n_threads) : 1;
    claris_par::parallel_for_static(n_rows, t_fin, [&](int i, int) {
      std::vector<DistId> all;
      all.reserve(static_cast<size_t>(k_nbrs) + rev_lists[i].size());
      const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k_nbrs);
      for (int t = 0; t < k_nbrs; ++t) {
        int32_t j = knn_ids[base + static_cast<size_t>(t)];
        if (j >= 0 && j < n_rows && j != i) {
          all.push_back(DistId{knn_d2[base + static_cast<size_t>(t)], j});
        }
      }
      all.insert(all.end(), rev_lists[i].begin(), rev_lists[i].end());
      std::sort(all.begin(), all.end(), dist_id_less);
      auto& dst = merged_adj[i];
      dst.reserve(std::min(static_cast<int>(all.size()), deg_cap));
      for (const auto& e : all) {
        bool dup = false;
        for (int32_t prev : dst) {
          if (prev == e.id) { dup = true; break; }
        }
        if (!dup) {
          dst.push_back(e.id);
          if (static_cast<int>(dst.size()) >= deg_cap) break;
        }
      }
    });

    int32_t tot_e = 0;
    for (int i = 0; i < n_rows; ++i) {
      adj_offsets[i] = tot_e;
      tot_e += static_cast<int32_t>(merged_adj[i].size());
    }
    adj_offsets[n_rows] = tot_e;
    adj_ids.resize(static_cast<size_t>(tot_e));
    for (int i = 0; i < n_rows; ++i) {
      if (!merged_adj[i].empty()) {
        std::memcpy(adj_ids.data() + adj_offsets[i], merged_adj[i].data(),
                    merged_adj[i].size() * sizeof(int32_t));
      }
    }

    const int n_seeds = std::min(n_rows, 32);
    const int n_pool = std::min(n_rows, 256);
    std::vector<int32_t> pool(n_pool);
    for (int p = 0; p < n_pool; ++p) {
      pool[p] = static_cast<int32_t>((static_cast<int64_t>(p) * n_rows) / n_pool);
    }
    entry_seeds.reserve(n_seeds);
    int32_t first = pool[static_cast<size_t>(splitmix64(seed + 777ULL) % static_cast<uint64_t>(n_pool))];
    entry_seeds.push_back(first);
    std::vector<float> min_d(n_pool, std::numeric_limits<float>::infinity());
    for (int s = 1; s < n_seeds; ++s) {
      int32_t prev = entry_seeds.back();
      float best_d = -1.0f;
      int32_t best_id = -1;
      for (int p = 0; p < n_pool; ++p) {
        int32_t cand = pool[p];
        float d = space.dist_sq(cand, prev);
        if (d < min_d[p]) min_d[p] = d;
        if (min_d[p] > best_d || (min_d[p] == best_d && cand < best_id)) {
          best_d = min_d[p];
          best_id = cand;
        }
      }
      if (best_id < 0 || best_d <= 0.0f) break;
      entry_seeds.push_back(best_id);
    }
    std::sort(entry_seeds.begin(), entry_seeds.end());
    entry_seeds.erase(std::unique(entry_seeds.begin(), entry_seeds.end()), entry_seeds.end());
  }

  struct QueryScratch {
    std::vector<uint32_t> vis_stamp;
    uint32_t cur_stamp = 0u;
    std::vector<DistId> cand_heap;
    std::vector<DistId> ef_heap;
    std::vector<DistId> out_heap;

    void prepare(int n) {
      if (static_cast<int>(vis_stamp.size()) < n) {
        vis_stamp.assign(static_cast<size_t>(n), 0u);
        cur_stamp = 1u;
      } else {
        ++cur_stamp;
        if (cur_stamp == 0u) {
          std::fill(vis_stamp.begin(), vis_stamp.end(), 0u);
          cur_stamp = 1u;
        }
      }
      cand_heap.clear();
      ef_heap.clear();
      out_heap.clear();
    }
  };

  void query_knn(const ManifoldSpace& space,
                 const float* qx,
                 const uint16_t* qs,
                 const float* qr,
                 int k_out,
                 int ef_search,
                 QueryScratch& sc,
                 std::vector<DistId>& out) const {
    out.clear();
    if (n_rows <= 0 || k_out <= 0) return;
    const int k_use = std::min(k_out, n_rows);
    auto max_cmp = [](const DistId& a, const DistId& b) noexcept { return dist_id_less(a, b); };
    auto min_cmp = [](const DistId& a, const DistId& b) noexcept { return dist_id_less(b, a); };

    if (n_rows <= 1024 || adj_offsets.size() != static_cast<size_t>(n_rows) + 1u || entry_seeds.empty()) {
      sc.out_heap.clear();
      sc.out_heap.reserve(k_use);
      for (int32_t j = 0; j < n_rows; ++j) {
        float d2 = space.dist_sq_to_query(j, qx, qs, qr);
        DistId c{d2, j};
        if (static_cast<int>(sc.out_heap.size()) < k_use) {
          sc.out_heap.push_back(c);
          if (static_cast<int>(sc.out_heap.size()) == k_use) {
            std::make_heap(sc.out_heap.begin(), sc.out_heap.end(), max_cmp);
          }
        } else if (dist_id_less(c, sc.out_heap[0])) {
          std::pop_heap(sc.out_heap.begin(), sc.out_heap.end(), max_cmp);
          sc.out_heap.back() = c;
          std::push_heap(sc.out_heap.begin(), sc.out_heap.end(), max_cmp);
        }
      }
      std::sort(sc.out_heap.begin(), sc.out_heap.end(), dist_id_less);
      out = sc.out_heap;
      return;
    }

    const int ef = std::clamp(std::max(ef_search, k_use * 2), std::max(16, k_use), n_rows);
    sc.prepare(n_rows);
    sc.cand_heap.reserve(ef * 2);
    sc.ef_heap.reserve(ef);
    sc.out_heap.reserve(k_use);

    auto push_node = [&](int32_t id) {
      if (sc.vis_stamp[id] == sc.cur_stamp) return;
      sc.vis_stamp[id] = sc.cur_stamp;
      float d2 = space.dist_sq_to_query(id, qx, qs, qr);
      DistId c{d2, id};

      bool add_to_ef = false;
      if (static_cast<int>(sc.ef_heap.size()) < ef) {
        sc.ef_heap.push_back(c);
        if (static_cast<int>(sc.ef_heap.size()) == ef) {
          std::make_heap(sc.ef_heap.begin(), sc.ef_heap.end(), max_cmp);
        }
        add_to_ef = true;
      } else if (dist_id_less(c, sc.ef_heap[0])) {
        std::pop_heap(sc.ef_heap.begin(), sc.ef_heap.end(), max_cmp);
        sc.ef_heap.back() = c;
        std::push_heap(sc.ef_heap.begin(), sc.ef_heap.end(), max_cmp);
        add_to_ef = true;
      }

      bool add_to_out = false;
      if (static_cast<int>(sc.out_heap.size()) < k_use) {
        sc.out_heap.push_back(c);
        if (static_cast<int>(sc.out_heap.size()) == k_use) {
          std::make_heap(sc.out_heap.begin(), sc.out_heap.end(), max_cmp);
        }
        add_to_out = true;
      } else if (dist_id_less(c, sc.out_heap[0])) {
        std::pop_heap(sc.out_heap.begin(), sc.out_heap.end(), max_cmp);
        sc.out_heap.back() = c;
        std::push_heap(sc.out_heap.begin(), sc.out_heap.end(), max_cmp);
        add_to_out = true;
      }

      if (add_to_ef || add_to_out) {
        sc.cand_heap.push_back(c);
        std::push_heap(sc.cand_heap.begin(), sc.cand_heap.end(), min_cmp);
      }
    };

    for (int32_t s : entry_seeds) push_node(s);

    const int max_expansions = std::min(n_rows, std::max(ef * 6, 256));
    int expansions = 0;
    while (!sc.cand_heap.empty() && expansions < max_expansions) {
      std::pop_heap(sc.cand_heap.begin(), sc.cand_heap.end(), min_cmp);
      DistId cur = sc.cand_heap.back();
      sc.cand_heap.pop_back();

      const bool ef_full = (static_cast<int>(sc.ef_heap.size()) >= ef);
      const bool out_full = (static_cast<int>(sc.out_heap.size()) >= k_use);
      if (ef_full && out_full) {
        float stop_d = std::max(sc.ef_heap[0].dist, sc.out_heap[0].dist);
        if (cur.dist > stop_d) break;
      }

      ++expansions;
      const int32_t beg = adj_offsets[cur.id];
      const int32_t end = adj_offsets[cur.id + 1];
      for (int32_t p = beg; p < end; ++p) {
        push_node(adj_ids[p]);
      }
    }

    std::sort(sc.out_heap.begin(), sc.out_heap.end(), dist_id_less);
    out = sc.out_heap;
  }
};

struct FuzzyManifoldMetrics {
  int n_rows = 0;
  int core_k = 6;
  std::vector<float> rho;
  std::vector<float> sigma;
  std::vector<float> core_dist;
  float median_core = 1.0f;
  float median_mr = 1.0f;
  std::vector<SparseEdge> edges;

  void compute(const DeterministicNNDescent& nn, int core_k_req = 6, int n_threads = 1) {
    n_rows = nn.n_rows;
    const int k = nn.k_nbrs;
    edges.clear();
    if (n_rows <= 1 || k <= 0) return;

    core_k = std::clamp(core_k_req, 2, k);
    rho.assign(n_rows, 0.0f);
    sigma.assign(n_rows, 1.0f);
    core_dist.assign(n_rows, 0.0f);

    const double target = std::log2(static_cast<double>(std::max(2, k)));
    std::vector<float> dir_p(static_cast<size_t>(n_rows) * static_cast<size_t>(k), 0.0f);

    const int t_f = (n_rows >= 256) ? claris_par::resolve_threads(n_threads) : 1;
    claris_par::parallel_for_static(n_rows, t_f, [&](int i, int) {
      const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k);
      float r_min_pos = 0.0f;
      for (int t = 0; t < k; ++t) {
        float rt = std::sqrt(std::max(0.0f, nn.knn_d2[base + static_cast<size_t>(t)]));
        if (rt > 1e-7f) {
          r_min_pos = rt;
          break;
        }
      }
      rho[i] = r_min_pos;
      core_dist[i] = std::sqrt(std::max(0.0f, nn.knn_d2[base + static_cast<size_t>(core_k - 1)]));
      float r_max = std::sqrt(std::max(0.0f, nn.knn_d2[base + static_cast<size_t>(k - 1)]));

      double lo = 1e-5, hi = std::max(1.0, static_cast<double>(r_max - r_min_pos) * 4.0);
      double sig = 1.0;
      if (r_max > r_min_pos + 1e-7f) {
        for (int iter = 0; iter < 20; ++iter) {
          double mid = 0.5 * (lo + hi);
          double s = 0.0;
          for (int t = 0; t < k; ++t) {
            double rt = std::sqrt(std::max(0.0, static_cast<double>(nn.knn_d2[base + static_cast<size_t>(t)])));
            double d = std::max(0.0, rt - static_cast<double>(r_min_pos));
            s += (d <= 0.0) ? 1.0 : std::exp(-d / mid);
          }
          if (s > target) hi = mid;
          else lo = mid;
        }
        sig = std::max(1e-5, 0.5 * (lo + hi));
      }
      sigma[i] = static_cast<float>(sig);
      for (int t = 0; t < k; ++t) {
        double rt = std::sqrt(std::max(0.0, static_cast<double>(nn.knn_d2[base + static_cast<size_t>(t)])));
        double d = std::max(0.0, rt - static_cast<double>(r_min_pos));
        dir_p[base + static_cast<size_t>(t)] = static_cast<float>((d <= 0.0) ? 1.0 : std::exp(-d / sig));
      }
    });

    {
      std::vector<float> ctmp = core_dist;
      std::nth_element(ctmp.begin(), ctmp.begin() + ctmp.size() / 2, ctmp.end());
      median_core = std::max(1e-5f, ctmp[ctmp.size() / 2]);
    }

    struct DirEdge {
      int32_t u;
      int32_t v;
      float raw_d;
      float p_val;
    };
    std::vector<DirEdge> raw_e;
    raw_e.reserve(static_cast<size_t>(n_rows) * static_cast<size_t>(k));
    for (int i = 0; i < n_rows; ++i) {
      const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k);
      for (int t = 0; t < k; ++t) {
        int32_t j = nn.knn_ids[base + static_cast<size_t>(t)];
        if (j < 0 || j >= n_rows || j == i) continue;
        float r_ij = std::sqrt(std::max(0.0f, nn.knn_d2[base + static_cast<size_t>(t)]));
        raw_e.push_back(DirEdge{std::min<int32_t>(i, j), std::max<int32_t>(i, j),
                                r_ij, dir_p[base + static_cast<size_t>(t)]});
      }
    }
    std::sort(raw_e.begin(), raw_e.end(), [](const DirEdge& a, const DirEdge& b) noexcept {
      return (a.u != b.u) ? (a.u < b.u) : (a.v < b.v);
    });

    edges.reserve(raw_e.size());
    size_t idx = 0;
    while (idx < raw_e.size()) {
      int32_t u = raw_e[idx].u;
      int32_t v = raw_e[idx].v;
      float r_uv = raw_e[idx].raw_d;
      float p1 = raw_e[idx].p_val;
      float p2 = 0.0f;
      ++idx;
      while (idx < raw_e.size() && raw_e[idx].u == u && raw_e[idx].v == v) {
        p2 = std::max(p2, raw_e[idx].p_val);
        r_uv = std::min(r_uv, raw_e[idx].raw_d);
        ++idx;
      }
      float fw = std::clamp(p1 + p2 - p1 * p2, 1e-6f, 1.0f);
      float fd = -std::log(fw);
      float mr = std::max({core_dist[u], core_dist[v], r_uv});
      edges.push_back(SparseEdge{u, v, r_uv, mr, fd, fw});
    }

    if (!edges.empty()) {
      std::vector<float> mtmp;
      mtmp.reserve(edges.size());
      for (const auto& e : edges) mtmp.push_back(e.mr_dist);
      std::nth_element(mtmp.begin(), mtmp.begin() + mtmp.size() / 2, mtmp.end());
      median_mr = std::max(1e-5f, mtmp[mtmp.size() / 2]);
    }
  }
};

class GenieMST {
public:
  struct MSTEdge {
    int32_t u = 0;
    int32_t v = 0;
    float w = 0.0f;
  };

  struct MergeStep {
    int32_t left = -1;
    int32_t right = -1;
    float weight = 0.0f;
    int32_t size = 0;
  };

  int n_nodes = 0;
  float gini_threshold = 0.45f;
  float median_mst_edge = 1.0f;
  std::vector<MSTEdge> mst_edges;
  std::vector<MergeStep> merges;

  int lca_log = 0;
  std::vector<int32_t> tree_depth;
  std::vector<float> node_height;
  std::vector<int32_t> up_table;

  void reset() {
    n_nodes = 0;
    median_mst_edge = 1.0f;
    mst_edges.clear();
    merges.clear();
    lca_log = 0;
    tree_depth.clear();
    node_height.clear();
    up_table.clear();
  }

  struct GiniFenwick {
    int max_sz = 0;
    int64_t m_active = 0;
    int64_t n_total = 0;
    int64_t pair_abs_sum = 0;
    std::vector<int64_t> bit_cnt;
    std::vector<int64_t> bit_sum;

    void init(int n) {
      max_sz = std::max(1, n);
      m_active = 0;
      n_total = 0;
      pair_abs_sum = 0;
      bit_cnt.assign(static_cast<size_t>(max_sz) + 1u, 0);
      bit_sum.assign(static_cast<size_t>(max_sz) + 1u, 0);
    }

    inline void bit_add(int idx, int64_t dc, int64_t ds) noexcept {
      for (; idx <= max_sz; idx += idx & -idx) {
        bit_cnt[idx] += dc;
        bit_sum[idx] += ds;
      }
    }

    inline std::pair<int64_t, int64_t> bit_prefix(int idx) const noexcept {
      int64_t c = 0, s = 0;
      for (; idx > 0; idx -= idx & -idx) {
        c += bit_cnt[idx];
        s += bit_sum[idx];
      }
      return {c, s};
    }

    inline void add_cluster(int sz) noexcept {
      auto pr = bit_prefix(sz - 1);
      int64_t c_less = pr.first;
      int64_t s_less = pr.second;
      int64_t c_ge = m_active - c_less;
      int64_t s_ge = n_total - s_less;
      pair_abs_sum += (c_less * static_cast<int64_t>(sz) - s_less) +
                      (s_ge - c_ge * static_cast<int64_t>(sz));
      bit_add(sz, 1, static_cast<int64_t>(sz));
      ++m_active;
      n_total += static_cast<int64_t>(sz);
    }

    inline void remove_cluster(int sz) noexcept {
      bit_add(sz, -1, -static_cast<int64_t>(sz));
      --m_active;
      n_total -= static_cast<int64_t>(sz);
      auto pr = bit_prefix(sz - 1);
      int64_t c_less = pr.first;
      int64_t s_less = pr.second;
      int64_t c_ge = m_active - c_less;
      int64_t s_ge = n_total - s_less;
      pair_abs_sum -= (c_less * static_cast<int64_t>(sz) - s_less) +
                      (s_ge - c_ge * static_cast<int64_t>(sz));
    }

    inline double gini() const noexcept {
      if (m_active <= 1 || n_total <= 0) return 0.0;
      return static_cast<double>(pair_abs_sum) /
             (static_cast<double>(m_active - 1) * static_cast<double>(n_total));
    }
  };

  void build_from_edges(int n,
                        std::vector<MSTEdge> cand_edges,
                        float g_thr = 0.45f,
                        const ManifoldSpace* space_for_bridge = nullptr,
                        bool build_lca = false) {
    reset();
    n_nodes = n;
    gini_threshold = std::clamp(g_thr, 0.0f, 1.0f);
    if (n <= 1) return;

    for (auto& e : cand_edges) {
      if (e.u > e.v) std::swap(e.u, e.v);
      if (!std::isfinite(e.w) || e.w < 0.0f) e.w = 0.0f;
    }
    std::sort(cand_edges.begin(), cand_edges.end(), [](const MSTEdge& a, const MSTEdge& b) noexcept {
      if (a.w != b.w) return a.w < b.w;
      if (a.u != b.u) return a.u < b.u;
      return a.v < b.v;
    });

    std::vector<int32_t> dsu(n);
    std::vector<int32_t> dsu_sz(n, 1);
    std::iota(dsu.begin(), dsu.end(), 0);
    auto find_rt = [&](int32_t x) {
      while (dsu[x] != x) {
        dsu[x] = dsu[dsu[x]];
        x = dsu[x];
      }
      return x;
    };

    mst_edges.reserve(n - 1);
    float max_w = 0.0f;
    for (const auto& e : cand_edges) {
      if (e.u < 0 || e.v < 0 || e.u >= n || e.v >= n || e.u == e.v) continue;
      int32_t ru = find_rt(e.u), rv = find_rt(e.v);
      if (ru == rv) continue;
      if (dsu_sz[ru] < dsu_sz[rv]) std::swap(ru, rv);
      dsu[rv] = ru;
      dsu_sz[ru] += dsu_sz[rv];
      mst_edges.push_back(e);
      if (e.w > max_w) max_w = e.w;
      if (static_cast<int>(mst_edges.size()) == n - 1) break;
    }

    if (static_cast<int>(mst_edges.size()) < n - 1) {
      std::vector<int32_t> comp_rep;
      int32_t main_comp = -1;
      int32_t main_sz = -1;
      for (int32_t i = 0; i < n; ++i) {
        if (find_rt(i) == i) {
          comp_rep.push_back(i);
          if (dsu_sz[i] > main_sz || (dsu_sz[i] == main_sz && i < main_comp)) {
            main_sz = dsu_sz[i];
            main_comp = i;
          }
        }
      }
      const float bridge_floor = (max_w > 1e-6f) ? (max_w * 1.25f) : 1.0f;
      for (int32_t rep : comp_rep) {
        if (rep == main_comp) continue;
        float bw = bridge_floor;
        if (space_for_bridge) {
          float d = std::sqrt(std::max(0.0f, space_for_bridge->dist_sq(rep, main_comp)));
          bw = std::max(bridge_floor, d);
        }
        mst_edges.push_back(MSTEdge{std::min(rep, main_comp), std::max(rep, main_comp), bw});
      }
    }

    std::sort(mst_edges.begin(), mst_edges.end(), [](const MSTEdge& a, const MSTEdge& b) noexcept {
      if (a.w != b.w) return a.w < b.w;
      if (a.u != b.u) return a.u < b.u;
      return a.v < b.v;
    });

    if (!mst_edges.empty()) {
      median_mst_edge = std::max(1e-6f, mst_edges[mst_edges.size() / 2].w);
    }

    run_genie_on_mst();
    if (build_lca) build_lca_table();
  }

  std::vector<int32_t> cut_clusters(int k_clusters) const {
    std::vector<int32_t> labels(n_nodes, 0);
    if (n_nodes <= 1) return labels;
    const int k_use = std::clamp(k_clusters, 1, n_nodes);
    const int n_apply = std::min(static_cast<int>(merges.size()), n_nodes - k_use);

    const int tot_nodes = 2 * n_nodes - 1;
    std::vector<int32_t> parent(tot_nodes);
    std::iota(parent.begin(), parent.end(), 0);
    for (int t = 0; t < n_apply; ++t) {
      int32_t nid = n_nodes + t;
      parent[merges[t].left] = nid;
      parent[merges[t].right] = nid;
    }
    auto find_rt = [&](int32_t x) {
      while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
      }
      return x;
    };

    std::vector<int32_t> root_of(n_nodes);
    std::vector<int32_t> unique_roots;
    unique_roots.reserve(k_use);
    for (int32_t i = 0; i < n_nodes; ++i) {
      root_of[i] = find_rt(i);
      unique_roots.push_back(root_of[i]);
    }
    std::sort(unique_roots.begin(), unique_roots.end());
    unique_roots.erase(std::unique(unique_roots.begin(), unique_roots.end()), unique_roots.end());

    const int nc = static_cast<int>(unique_roots.size());
    std::vector<int32_t> c_sz(nc, 0);
    std::vector<int32_t> c_min(nc, n_nodes);
    for (int32_t i = 0; i < n_nodes; ++i) {
      int idx = static_cast<int>(std::lower_bound(unique_roots.begin(), unique_roots.end(), root_of[i]) -
                                 unique_roots.begin());
      c_sz[idx]++;
      if (i < c_min[idx]) c_min[idx] = i;
    }
    std::vector<int> order(nc);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) noexcept {
      if (c_sz[a] != c_sz[b]) return c_sz[a] > c_sz[b];
      return c_min[a] < c_min[b];
    });
    std::vector<int32_t> remap(nc, 0);
    for (int r = 0; r < nc; ++r) remap[order[r]] = r;

    for (int32_t i = 0; i < n_nodes; ++i) {
      int idx = static_cast<int>(std::lower_bound(unique_roots.begin(), unique_roots.end(), root_of[i]) -
                                 unique_roots.begin());
      labels[i] = remap[idx];
    }
    return labels;
  }

  void build_lca_table() {
    tree_depth.clear();
    node_height.clear();
    up_table.clear();
    lca_log = 0;
    if (n_nodes <= 1 || static_cast<int>(merges.size()) != n_nodes - 1) return;

    const int tot = 2 * n_nodes - 1;
    lca_log = 1;
    while ((1 << lca_log) <= tot) ++lca_log;

    tree_depth.assign(tot, 0);
    node_height.assign(tot, 0.0f);
    up_table.assign(static_cast<size_t>(lca_log) * static_cast<size_t>(tot), tot - 1);

    up_table[tot - 1] = tot - 1;
    for (int t = 0; t < n_nodes - 1; ++t) {
      int32_t nid = n_nodes + t;
      node_height[nid] = merges[t].weight;
      up_table[merges[t].left] = nid;
      up_table[merges[t].right] = nid;
    }
    tree_depth[tot - 1] = 0;
    for (int v = tot - 2; v >= 0; --v) {
      tree_depth[v] = tree_depth[up_table[v]] + 1;
    }
    for (int k = 1; k < lca_log; ++k) {
      const size_t prev_off = static_cast<size_t>(k - 1) * static_cast<size_t>(tot);
      const size_t cur_off = static_cast<size_t>(k) * static_cast<size_t>(tot);
      for (int v = 0; v < tot; ++v) {
        up_table[cur_off + static_cast<size_t>(v)] =
            up_table[prev_off + static_cast<size_t>(up_table[prev_off + static_cast<size_t>(v)])];
      }
    }
  }

  inline float barrier_height(int32_t u, int32_t v) const noexcept {
    if (u == v || lca_log <= 0 || u < 0 || v < 0 || u >= n_nodes || v >= n_nodes) return 0.0f;
    const int tot = 2 * n_nodes - 1;
    int32_t a = u, b = v;
    if (tree_depth[a] < tree_depth[b]) std::swap(a, b);
    int diff = tree_depth[a] - tree_depth[b];
    for (int k = 0; k < lca_log && diff > 0; ++k) {
      if (diff & 1) a = up_table[static_cast<size_t>(k) * static_cast<size_t>(tot) + static_cast<size_t>(a)];
      diff >>= 1;
    }
    if (a == b) return node_height[a];
    for (int k = lca_log - 1; k >= 0; --k) {
      int32_t pa = up_table[static_cast<size_t>(k) * static_cast<size_t>(tot) + static_cast<size_t>(a)];
      int32_t pb = up_table[static_cast<size_t>(k) * static_cast<size_t>(tot) + static_cast<size_t>(b)];
      if (pa != pb) {
        a = pa;
        b = pb;
      }
    }
    return node_height[up_table[a]];
  }

private:
  void run_genie_on_mst() {
    merges.clear();
    if (n_nodes <= 1 || static_cast<int>(mst_edges.size()) != n_nodes - 1) return;
    merges.reserve(n_nodes - 1);

    const int n_e = static_cast<int>(mst_edges.size());
    std::vector<int32_t> parent(n_nodes);
    std::vector<int32_t> c_sz(n_nodes, 1);
    std::vector<int32_t> c_min_id(n_nodes);
    std::vector<int32_t> dend_node(n_nodes);
    std::iota(parent.begin(), parent.end(), 0);
    std::iota(c_min_id.begin(), c_min_id.end(), 0);
    std::iota(dend_node.begin(), dend_node.end(), 0);

    auto find_rt = [&](int32_t x) {
      while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
      }
      return x;
    };

    if (gini_threshold >= 0.999999f) {
      for (int t = 0; t < n_e; ++t) {
        int32_t ru = find_rt(mst_edges[t].u);
        int32_t rv = find_rt(mst_edges[t].v);
        if (ru == rv) continue;
        int32_t nid = n_nodes + static_cast<int32_t>(merges.size());
        merges.push_back(MergeStep{dend_node[ru], dend_node[rv], mst_edges[t].w, c_sz[ru] + c_sz[rv]});
        if (c_sz[ru] < c_sz[rv]) std::swap(ru, rv);
        parent[rv] = ru;
        c_sz[ru] += c_sz[rv];
        dend_node[ru] = nid;
      }
      return;
    }

    struct IncEdge {
      float w;
      int32_t eid;
    };
    struct IncGreater {
      bool operator()(const IncEdge& a, const IncEdge& b) const noexcept {
        return (a.w != b.w) ? (a.w > b.w) : (a.eid > b.eid);
      }
    };
    using EdgeHeap = std::priority_queue<IncEdge, std::vector<IncEdge>, IncGreater>;
    std::vector<EdgeHeap> c_edges(n_nodes);
    for (int32_t eid = 0; eid < n_e; ++eid) {
      c_edges[mst_edges[eid].u].push(IncEdge{mst_edges[eid].w, eid});
      c_edges[mst_edges[eid].v].push(IncEdge{mst_edges[eid].w, eid});
    }

    auto peek_best_edge = [&](int32_t r) -> IncEdge {
      auto& pq = c_edges[r];
      while (!pq.empty()) {
        IncEdge top = pq.top();
        if (find_rt(mst_edges[top.eid].u) != find_rt(mst_edges[top.eid].v)) return top;
        pq.pop();
      }
      return IncEdge{std::numeric_limits<float>::infinity(), -1};
    };

    struct ClusterKey {
      int32_t sz;
      float min_w;
      int32_t min_id;
      int32_t root;
    };
    struct ClusterGreater {
      bool operator()(const ClusterKey& a, const ClusterKey& b) const noexcept {
        if (a.sz != b.sz) return a.sz > b.sz;
        if (a.min_w != b.min_w) return a.min_w > b.min_w;
        return a.min_id > b.min_id;
      }
    };
    std::priority_queue<ClusterKey, std::vector<ClusterKey>, ClusterGreater> small_pq;

    GiniFenwick fenw;
    fenw.init(n_nodes);
    for (int32_t i = 0; i < n_nodes; ++i) {
      fenw.add_cluster(1);
      IncEdge be = peek_best_edge(i);
      small_pq.push(ClusterKey{1, be.w, i, i});
    }

    int next_mst = 0;
    for (int step = 0; step < n_e; ++step) {
      int32_t chosen_eid = -1;
      const double g_cur = fenw.gini();
      if (g_cur <= static_cast<double>(gini_threshold)) {
        while (next_mst < n_e) {
          if (find_rt(mst_edges[next_mst].u) != find_rt(mst_edges[next_mst].v)) {
            chosen_eid = next_mst++;
            break;
          }
          ++next_mst;
        }
      } else {
        while (!small_pq.empty()) {
          ClusterKey ck = small_pq.top();
          small_pq.pop();
          if (parent[ck.root] != ck.root || c_sz[ck.root] != ck.sz) continue;
          IncEdge be = peek_best_edge(ck.root);
          if (be.eid < 0) continue;
          if (be.w != ck.min_w) {
            small_pq.push(ClusterKey{c_sz[ck.root], be.w, c_min_id[ck.root], ck.root});
            continue;
          }
          chosen_eid = be.eid;
          break;
        }
        if (chosen_eid < 0) {
          while (next_mst < n_e) {
            if (find_rt(mst_edges[next_mst].u) != find_rt(mst_edges[next_mst].v)) {
              chosen_eid = next_mst++;
              break;
            }
            ++next_mst;
          }
        }
      }
      if (chosen_eid < 0) break;

      int32_t ru = find_rt(mst_edges[chosen_eid].u);
      int32_t rv = find_rt(mst_edges[chosen_eid].v);
      if (ru == rv) continue;

      const int32_t su = c_sz[ru];
      const int32_t sv = c_sz[rv];
      fenw.remove_cluster(su);
      fenw.remove_cluster(sv);
      fenw.add_cluster(su + sv);

      int32_t nid = n_nodes + static_cast<int32_t>(merges.size());
      merges.push_back(MergeStep{dend_node[ru], dend_node[rv], mst_edges[chosen_eid].w, su + sv});

      if (c_edges[ru].size() < c_edges[rv].size()) std::swap(ru, rv);
      parent[rv] = ru;
      c_sz[ru] = su + sv;
      c_min_id[ru] = std::min(c_min_id[ru], c_min_id[rv]);
      dend_node[ru] = nid;
      while (!c_edges[rv].empty()) {
        c_edges[ru].push(c_edges[rv].top());
        c_edges[rv].pop();
      }
      IncEdge be_new = peek_best_edge(ru);
      if (be_new.eid >= 0) {
        small_pq.push(ClusterKey{c_sz[ru], be_new.w, c_min_id[ru], ru});
      }
    }
  }
};

} // namespace claris_mf

using namespace claris_mf;

//' Bitwise Thread-Deterministic C++17 NN-Descent k-NN
//' @param X Numeric matrix (N x D)
//' @param nom_slots Optional integer matrix of 0-based nominal category slots
//' @param nom_rho Optional numeric matrix of nominal reliability weights
//' @param nu_nom Optional numeric vector of nominal column weights
//' @param k Number of nearest neighbors (default 16)
//' @param seed Deterministic integer seed (default 42)
//' @param build_search_graph Logical; build CSR search graph for inductive queries
//' @param n_threads Number of C++17 worker threads (default 1)
//' @return List with 1-based `idx`, `dist`, and optional CSR graph arrays
//' @export
// [[Rcpp::export]]
List cpp_deterministic_knn(
    NumericMatrix X,
    Nullable<IntegerMatrix> nom_slots = R_NilValue,
    Nullable<NumericMatrix> nom_rho = R_NilValue,
    Nullable<NumericVector> nu_nom = R_NilValue,
    int k = 16,
    int seed = 42,
    bool build_search_graph = true,
    int n_threads = 1
) {
  ManifoldSpace space;
  space.init_from_r(X, nom_slots, nom_rho, nu_nom);
  const int n = space.n_rows;
  if (n <= 1) {
    return List::create(
      Named("idx") = IntegerMatrix(n, 0),
      Named("dist") = NumericMatrix(n, 0)
    );
  }

  DeterministicNNDescent nn;
  nn.build(space, k, static_cast<uint64_t>(seed), 10, 0.002, std::min(k, 16), build_search_graph, n_threads);
  const int kk = nn.k_nbrs;

  IntegerMatrix idx_mat(n, kk);
  NumericMatrix dist_mat(n, kk);
  for (int i = 0; i < n; ++i) {
    const size_t base = static_cast<size_t>(i) * static_cast<size_t>(kk);
    for (int t = 0; t < kk; ++t) {
      idx_mat(i, t) = nn.knn_ids[base + static_cast<size_t>(t)] + 1; // 1-based R index
      dist_mat(i, t) = std::sqrt(std::max(0.0f, nn.knn_d2[base + static_cast<size_t>(t)]));
    }
  }

  if (!build_search_graph) {
    return List::create(Named("idx") = idx_mat, Named("dist") = dist_mat);
  }

  return List::create(
    Named("idx") = idx_mat,
    Named("dist") = dist_mat,
    Named("adj_offsets") = IntegerVector(nn.adj_offsets.begin(), nn.adj_offsets.end()),
    Named("adj_ids") = IntegerVector(nn.adj_ids.begin(), nn.adj_ids.end()),
    Named("entry_seeds") = IntegerVector(nn.entry_seeds.begin(), nn.entry_seeds.end())
  );
}

//' C++17 Fuzzy Mutual-Reachability Genie-MST & Binary-Lifting LCA Tree
//' @param X Numeric matrix (N x D)
//' @param nom_slots Optional integer matrix of 0-based nominal category slots
//' @param nom_rho Optional numeric matrix of nominal reliability weights
//' @param nu_nom Optional numeric vector of nominal column weights
//' @param k Number of neighbors (default 16)
//' @param gini_threshold Genie-MST Gini threshold (default 0.45)
//' @param k_clusters Number of clusters to cut (default 2)
//' @param seed Deterministic integer seed (default 42)
//' @param fuzzy_weight Weight on UMAP fuzzy union distance (default 0.35)
//' @param n_threads Number of C++17 worker threads (default 1)
//' @return List with `labels`, `core_dist`, `median_core`, `median_mr`, `median_mst_edge`, merge tree, and CSR graph
//' @export
// [[Rcpp::export]]
List cpp_fuzzy_mreach_genie(
    NumericMatrix X,
    Nullable<IntegerMatrix> nom_slots = R_NilValue,
    Nullable<NumericMatrix> nom_rho = R_NilValue,
    Nullable<NumericVector> nu_nom = R_NilValue,
    int k = 16,
    double gini_threshold = 0.45,
    int k_clusters = 2,
    int seed = 42,
    double fuzzy_weight = 0.35,
    int n_threads = 1
) {
  ManifoldSpace space;
  space.init_from_r(X, nom_slots, nom_rho, nu_nom);
  const int n = space.n_rows;
  if (n <= 1) {
    return List::create(Named("labels") = IntegerVector(n, 1));
  }

  DeterministicNNDescent nn;
  const int k_use = std::clamp(k, 4, std::min(32, n - 1));
  nn.build(space, k_use, static_cast<uint64_t>(seed), 10, 0.002, std::min(k_use, 16), true, n_threads);

  FuzzyManifoldMetrics fuzzy;
  fuzzy.compute(nn, std::clamp(k_use / 2, 4, 8), n_threads);

  std::vector<GenieMST::MSTEdge> edges;
  edges.reserve(fuzzy.edges.size());
  const float fw = static_cast<float>(std::max(0.0, fuzzy_weight));
  for (const auto& e : fuzzy.edges) {
    float w_e = (e.mr_dist / fuzzy.median_mr) + fw * e.fuzzy_dist;
    edges.push_back(GenieMST::MSTEdge{e.u, e.v, w_e});
  }

  GenieMST gmst;
  gmst.build_from_edges(n, std::move(edges), static_cast<float>(gini_threshold), &space, false);
  std::vector<int32_t> labs = gmst.cut_clusters(std::clamp(k_clusters, 1, n));

  IntegerVector labels_r(n);
  for (int i = 0; i < n; ++i) labels_r[i] = labs[i] + 1;

  const int n_m = static_cast<int>(gmst.merges.size());
  IntegerVector m_left(n_m), m_right(n_m);
  NumericVector m_weight(n_m);
  for (int t = 0; t < n_m; ++t) {
    m_left[t] = gmst.merges[t].left;
    m_right[t] = gmst.merges[t].right;
    m_weight[t] = static_cast<double>(gmst.merges[t].weight);
  }

  return List::create(
    Named("labels") = labels_r,
    Named("core_dist") = NumericVector(fuzzy.core_dist.begin(), fuzzy.core_dist.end()),
    Named("median_core") = static_cast<double>(fuzzy.median_core),
    Named("median_mr") = static_cast<double>(fuzzy.median_mr),
    Named("median_mst_edge") = static_cast<double>(gmst.median_mst_edge),
    Named("merge_left") = m_left,
    Named("merge_right") = m_right,
    Named("merge_weight") = m_weight,
    Named("adj_offsets") = IntegerVector(nn.adj_offsets.begin(), nn.adj_offsets.end()),
    Named("adj_ids") = IntegerVector(nn.adj_ids.begin(), nn.adj_ids.end()),
    Named("entry_seeds") = IntegerVector(nn.entry_seeds.begin(), nn.entry_seeds.end())
  );
}

//' Exact O(log N) Binary-Lifting LCA Barrier Heights Between Observation Pairs
//' @param merge_left Integer vector of left merge children
//' @param merge_right Integer vector of right merge children
//' @param merge_weight Numeric vector of merge weights
//' @param n_nodes Number of leaf observations
//' @param pairs_u 1-based integer vector of first indices
//' @param pairs_v 1-based integer vector of second indices
//' @return Numeric vector of minimax barrier heights
//' @export
// [[Rcpp::export]]
NumericVector cpp_lca_barrier_pairs(
    IntegerVector merge_left,
    IntegerVector merge_right,
    NumericVector merge_weight,
    int n_nodes,
    IntegerVector pairs_u,
    IntegerVector pairs_v
) {
  const int n_q = std::min(pairs_u.size(), pairs_v.size());
  NumericVector out(n_q, 0.0);
  if (n_nodes <= 1 || merge_left.size() != n_nodes - 1 || n_q <= 0) return out;

  GenieMST gmst;
  gmst.n_nodes = n_nodes;
  gmst.merges.resize(n_nodes - 1);
  for (int t = 0; t < n_nodes - 1; ++t) {
    gmst.merges[t] = GenieMST::MergeStep{
      merge_left[t], merge_right[t], static_cast<float>(merge_weight[t]), 0
    };
  }
  gmst.build_lca_table();

  for (int q = 0; q < n_q; ++q) {
    int32_t u = pairs_u[q] - 1;
    int32_t v = pairs_v[q] - 1;
    out[q] = static_cast<double>(gmst.barrier_height(u, v));
  }
  return out;
}

//' Fast Inductive Out-of-Sample Cluster Projection and OOD Detection
//' @param X_ref Reference continuous matrix
//' @param nom_slots_ref Optional reference nominal slots
//' @param nom_rho_ref Optional reference nominal reliability weights
//' @param nu_nom Optional nominal column weights
//' @param adj_offsets CSR adjacency offsets
//' @param adj_ids CSR adjacency neighbor IDs
//' @param entry_seeds Deterministic search entry seeds
//' @param core_dist_ref Reference core distances
//' @param median_core Median training core distance
//' @param labels_ref Reference 1-based cluster IDs
//' @param X_new Query continuous matrix
//' @param nom_slots_new Optional query nominal slots
//' @param nom_rho_new Optional query nominal reliability weights
//' @param k_probe Number of neighbors to probe (default 10)
//' @param n_threads Number of C++17 worker threads (default 1)
//' @param margin_ref Optional reference bootstrap LOO stability margins (length n_ref)
//' @param stability_ref Optional reference bootstrap LOO stability scores (length n_ref)
//' @param exclude_self Logical; skip self index `rid == q` for leave-one-out training queries (default FALSE)
//' @return List with `predicted_cluster`, `neighbor_agreement`, `vote_margin`, `vote_entropy`, `projected_margin`, `projected_stability`, `log_core_dist`, `bridge_score`, `nearest_id`, `nearest_dist`
//' @export
// [[Rcpp::export]]
List cpp_query_manifold_inductive(
    NumericMatrix X_ref,
    Nullable<IntegerMatrix> nom_slots_ref,
    Nullable<NumericMatrix> nom_rho_ref,
    Nullable<NumericVector> nu_nom,
    IntegerVector adj_offsets,
    IntegerVector adj_ids,
    IntegerVector entry_seeds,
    NumericVector core_dist_ref,
    double median_core,
    IntegerVector labels_ref,
    NumericMatrix X_new,
    Nullable<IntegerMatrix> nom_slots_new = R_NilValue,
    Nullable<NumericMatrix> nom_rho_new = R_NilValue,
    int k_probe = 10,
    int n_threads = 1,
    Nullable<NumericVector> margin_ref = R_NilValue,
    Nullable<NumericVector> stability_ref = R_NilValue,
    bool exclude_self = false
) {
  ManifoldSpace ref_space;
  ref_space.init_from_r(X_ref, nom_slots_ref, nom_rho_ref, nu_nom);
  ManifoldSpace qry_space;
  qry_space.init_from_r(X_new, nom_slots_new, nom_rho_new, nu_nom);

  const int n_ref = ref_space.n_rows;
  const int n_q = qry_space.n_rows;
  const float med_core_f = static_cast<float>(std::max(1e-5, median_core));

  DeterministicNNDescent nn;
  nn.n_rows = n_ref;
  nn.k_nbrs = std::clamp(k_probe, 1, std::max(1, n_ref - 1));
  nn.adj_offsets.assign(adj_offsets.begin(), adj_offsets.end());
  nn.adj_ids.assign(adj_ids.begin(), adj_ids.end());
  nn.entry_seeds.assign(entry_seeds.begin(), entry_seeds.end());

  // Copy read-only R vectors into plain C++ arrays before spawning worker threads
  std::vector<double> core_ref_v(core_dist_ref.begin(), core_dist_ref.end());
  std::vector<int> labs_ref_v(labels_ref.begin(), labels_ref.end());

  std::vector<double> margin_ref_v;
  if (margin_ref.isNotNull()) {
    NumericVector mv(margin_ref);
    if (mv.size() == n_ref) margin_ref_v.assign(mv.begin(), mv.end());
  }
  std::vector<double> stab_ref_v;
  if (stability_ref.isNotNull()) {
    NumericVector sv(stability_ref);
    if (sv.size() == n_ref) stab_ref_v.assign(sv.begin(), sv.end());
  }
  const bool has_margin_ref = !margin_ref_v.empty();
  const bool has_stab_ref = !stab_ref_v.empty();

  int max_lab = 1;
  for (size_t i = 0; i < labs_ref_v.size(); ++i) {
    if (labs_ref_v[i] != NA_INTEGER && labs_ref_v[i] > max_lab) max_lab = labs_ref_v[i];
  }

  std::vector<int> pred_cluster_v(n_q, 1);
  std::vector<double> nbr_agree_v(n_q, 0.0);
  std::vector<double> vote_margin_v(n_q, 0.0);
  std::vector<double> vote_entropy_v(n_q, 0.0);
  std::vector<double> proj_margin_v(n_q, NA_REAL);
  std::vector<double> proj_stab_v(n_q, NA_REAL);
  std::vector<double> log_core_v(n_q, 0.0);
  std::vector<double> bridge_v(n_q, 0.0);
  std::vector<int> nearest_id_v(n_q, 1);
  std::vector<double> nearest_dist_v(n_q, 0.0);

  const int kp = std::clamp(k_probe, 1, std::max(1, n_ref));
  const int kp_query = exclude_self ? std::min(n_ref, kp + 1) : kp;
  const int ef = std::max(32, kp_query * 4);
  const double inv_log_k = (max_lab > 1) ? (1.0 / std::log(static_cast<double>(max_lab))) : 0.0;
  const int T = (n_q >= 64) ? claris_par::resolve_threads(n_threads) : 1;

  claris_par::parallel_for_ranges(n_q, T, [&](int beg, int end, int) {
    DeterministicNNDescent::QueryScratch sc;
    std::vector<DistId> raw_nbrs;
    std::vector<DistId> nbrs;
    nbrs.reserve(static_cast<size_t>(kp_query));
    std::vector<double> votes(static_cast<size_t>(max_lab) + 1u, 0.0);

    for (int q = beg; q < end; ++q) {
      nn.query_knn(ref_space,
                   qry_space.row_ptr(q),
                   qry_space.nom_slot_ptr(q),
                   qry_space.nom_rho_ptr(q),
                   kp_query, ef, sc, raw_nbrs);
      nbrs.clear();
      if (exclude_self) {
        for (const auto& nb : raw_nbrs) {
          if (nb.id == q) continue;
          nbrs.push_back(nb);
          if (static_cast<int>(nbrs.size()) >= kp) break;
        }
        if (nbrs.empty()) nbrs = raw_nbrs;
      } else {
        nbrs = raw_nbrs;
      }
      if (nbrs.empty()) continue;

      const int m = static_cast<int>(nbrs.size());
      const int32_t id0 = nbrs[0].id;
      const float d0 = std::sqrt(std::max(0.0f, nbrs[0].dist));
      const int core_idx = std::min(m - 1, std::max(0, kp / 2));
      const float d_core_q = std::sqrt(std::max(0.0f, nbrs[core_idx].dist));

      nearest_id_v[q] = id0 + 1;
      nearest_dist_v[q] = static_cast<double>(d0);
      log_core_v[q] = std::log1p(static_cast<double>(d_core_q) / static_cast<double>(med_core_f));
      float local_ref_core = (static_cast<size_t>(id0) < core_ref_v.size() &&
                              std::isfinite(core_ref_v[id0]) && core_ref_v[id0] > 1e-5)
                                 ? static_cast<float>(core_ref_v[id0])
                                 : med_core_f;
      bridge_v[q] = std::log1p(static_cast<double>(d0) / static_cast<double>(std::max(1e-5f, local_ref_core)));

      std::fill(votes.begin(), votes.end(), 0.0);
      double w_sum = 0.0;
      double m_num = 0.0, m_den = 0.0;
      double s_num = 0.0, s_den = 0.0;
      const double scale = std::max(1e-5, static_cast<double>(d_core_q));
      for (int t = 0; t < m; ++t) {
        int32_t rid = nbrs[t].id;
        double dt = std::sqrt(std::max(0.0f, nbrs[t].dist));
        double wt = std::exp(-dt / scale);
        int lab = labs_ref_v[rid];
        if (lab != NA_INTEGER && lab >= 1 && lab <= max_lab) {
          votes[lab] += wt;
          w_sum += wt;
        }
        if (has_margin_ref) {
          double mv = margin_ref_v[rid];
          if (std::isfinite(mv)) {
            m_num += wt * mv;
            m_den += wt;
          }
        }
        if (has_stab_ref) {
          double sv = stab_ref_v[rid];
          if (std::isfinite(sv)) {
            s_num += wt * sv;
            s_den += wt;
          }
        }
      }
      int best_c = 1;
      double best_v = -1.0;
      double second_v = 0.0;
      for (int c = 1; c <= max_lab; ++c) {
        double vc = votes[c];
        if (vc > best_v) {
          if (best_v > 0.0) second_v = best_v;
          best_v = vc;
          best_c = c;
        } else if (vc > second_v) {
          second_v = vc;
        }
      }
      pred_cluster_v[q] = best_c;
      if (w_sum > 0.0) {
        const double inv_w = 1.0 / w_sum;
        nbr_agree_v[q] = best_v * inv_w;
        vote_margin_v[q] = std::max(0.0, (best_v - second_v) * inv_w);
        if (inv_log_k > 0.0) {
          double ent = 0.0;
          for (int c = 1; c <= max_lab; ++c) {
            double pc = votes[c] * inv_w;
            if (pc > 1e-12) ent -= pc * std::log(pc);
          }
          vote_entropy_v[q] = std::clamp(ent * inv_log_k, 0.0, 1.0);
        }
      }
      if (m_den > 0.0) proj_margin_v[q] = m_num / m_den;
      if (s_den > 0.0) proj_stab_v[q] = s_num / s_den;
    }
  });

  return List::create(
    Named("predicted_cluster") = IntegerVector(pred_cluster_v.begin(), pred_cluster_v.end()),
    Named("neighbor_agreement") = NumericVector(nbr_agree_v.begin(), nbr_agree_v.end()),
    Named("vote_margin") = NumericVector(vote_margin_v.begin(), vote_margin_v.end()),
    Named("vote_entropy") = NumericVector(vote_entropy_v.begin(), vote_entropy_v.end()),
    Named("projected_margin") = NumericVector(proj_margin_v.begin(), proj_margin_v.end()),
    Named("projected_stability") = NumericVector(proj_stab_v.begin(), proj_stab_v.end()),
    Named("log_core_dist") = NumericVector(log_core_v.begin(), log_core_v.end()),
    Named("bridge_score") = NumericVector(bridge_v.begin(), bridge_v.end()),
    Named("nearest_id") = IntegerVector(nearest_id_v.begin(), nearest_id_v.end()),
    Named("nearest_dist") = NumericVector(nearest_dist_v.begin(), nearest_dist_v.end())
  );
}

//' Fast NN-Descent Entity-Cluster / Replicate-Gap Detector
//' @param X Numeric matrix (N x D)
//' @param labels Integer cluster/class labels
//' @param k_cv Number of CV folds (default 5)
//' @param seed Deterministic integer seed (default 42)
//' @param n_threads Number of C++17 worker threads (default 1)
//' @return List with `clustered`, `clustered_rows`, `n_groups`, `group_id`, and `fold_of`
//' @export
// [[Rcpp::export]]
List cpp_detect_entity_clusters(
    NumericMatrix X,
    IntegerVector labels,
    int k_cv = 5,
    int seed = 42,
    int n_threads = 1
) {
  const int N = X.nrow();
  const int D = X.ncol();
  IntegerVector group_id(N);
  std::iota(group_id.begin(), group_id.end(), 1);
  IntegerVector fold_of(N, 1);

  auto make_stratified = [&]() {
    int max_c = 1;
    for (int i = 0; i < N; ++i) {
      if (labels[i] != NA_INTEGER && labels[i] > max_c) max_c = labels[i];
    }
    std::vector<std::vector<int>> by_cls(static_cast<size_t>(max_c) + 1u);
    for (int i = 0; i < N; ++i) {
      int c = (labels[i] != NA_INTEGER && labels[i] >= 1) ? labels[i] : 1;
      by_cls[c].push_back(i);
    }
    int kf = std::clamp(k_cv, 2, std::max(2, N));
    for (int c = 1; c <= max_c; ++c) {
      auto& vec = by_cls[c];
      std::vector<std::pair<uint64_t, int>> keyed;
      keyed.reserve(vec.size());
      for (int idx : vec) {
        keyed.emplace_back(splitmix64(static_cast<uint64_t>(seed) ^ (static_cast<uint64_t>(idx + 1) * 0x9E3779B97F4A7C15ULL)), idx);
      }
      std::sort(keyed.begin(), keyed.end());
      for (size_t t = 0; t < keyed.size(); ++t) {
        fold_of[keyed[t].second] = static_cast<int>(t % static_cast<size_t>(kf)) + 1;
      }
    }
  };

  if (N < 30 || D < 2 || k_cv < 2) {
    make_stratified();
    return List::create(
      Named("clustered") = false,
      Named("clustered_rows") = 0,
      Named("n_groups") = N,
      Named("group_id") = group_id,
      Named("fold_of") = fold_of
    );
  }

  // Standardize columns and scale by 1/sqrt(D)
  NumericMatrix Z(N, D);
  const float inv_sqrt_d = 1.0f / std::sqrt(static_cast<float>(D));
  for (int j = 0; j < D; ++j) {
    double s = 0.0, ss = 0.0;
    int cnt = 0;
    for (int i = 0; i < N; ++i) {
      double v = X(i, j);
      if (std::isfinite(v)) { s += v; ss += v * v; ++cnt; }
    }
    double mu = (cnt > 0) ? (s / cnt) : 0.0;
    double var = (cnt > 1) ? std::max(0.0, (ss / cnt) - mu * mu) : 1.0;
    double sd = (var > 1e-12) ? std::sqrt(var) : 1.0;
    for (int i = 0; i < N; ++i) {
      double v = X(i, j);
      Z(i, j) = std::isfinite(v) ? ((v - mu) / sd) * inv_sqrt_d : 0.0;
    }
  }

  ManifoldSpace sp;
  sp.init_from_r(Z, R_NilValue, R_NilValue, R_NilValue);

  const int n_bg = std::min(N, 256);
  std::vector<int> bg_idx(n_bg);
  for (int i = 0; i < n_bg; ++i) bg_idx[i] = static_cast<int>((static_cast<int64_t>(i) * N) / n_bg);
  std::vector<float> bg_d2;
  bg_d2.reserve(static_cast<size_t>(n_bg) * static_cast<size_t>(n_bg - 1) / 2u);
  for (int a = 0; a < n_bg; ++a) {
    for (int b = a + 1; b < n_bg; ++b) {
      bg_d2.push_back(sp.dist_sq(bg_idx[a], bg_idx[b]));
    }
  }
  if (bg_d2.empty()) {
    make_stratified();
    return List::create(
      Named("clustered") = false, Named("clustered_rows") = 0,
      Named("n_groups") = N, Named("group_id") = group_id, Named("fold_of") = fold_of
    );
  }
  std::nth_element(bg_d2.begin(), bg_d2.begin() + bg_d2.size() / 2, bg_d2.end());
  const float med_pair = bg_d2[bg_d2.size() / 2];
  if (!std::isfinite(med_pair) || med_pair <= 1e-5f) {
    make_stratified();
    return List::create(
      Named("clustered") = false, Named("clustered_rows") = 0,
      Named("n_groups") = N, Named("group_id") = group_id, Named("fold_of") = fold_of
    );
  }

  const int k_nn = std::min(16, N - 1);
  DeterministicNNDescent nn;
  nn.build(sp, k_nn, static_cast<uint64_t>(seed) ^ 0xA5A5A5A5ULL, 8, 0.003, 12, false, n_threads);

  int max_c = 1;
  for (int i = 0; i < N; ++i) {
    if (labels[i] != NA_INTEGER && labels[i] > max_c) max_c = labels[i];
  }
  std::vector<int> cnt(static_cast<size_t>(max_c) + 1u, 0);
  for (int i = 0; i < N; ++i) {
    int c = (labels[i] != NA_INTEGER && labels[i] >= 1) ? labels[i] : 1;
    cnt[c]++;
  }
  double base_agree = 0.0;
  for (int c = 1; c <= max_c; ++c) {
    double pc = static_cast<double>(cnt[c]) / static_cast<double>(N);
    base_agree += pc * pc;
  }

  const float dim_scale = std::pow(static_cast<float>(k_nn) / static_cast<float>(std::max(k_nn + 1, N)),
                                   2.0f / static_cast<float>(std::max(4, D)));
  const float thr_close = std::min(0.01f, 0.025f * dim_scale) * med_pair;
  const float thr_diam = 2.0f * thr_close;
  const float iid_ratio_1_k = std::pow(1.0f / static_cast<float>(std::max(2, k_nn)),
                                       2.0f / static_cast<float>(std::max(2, D)));
  const float gap_ratio_thr = std::min(0.15f, 0.30f * iid_ratio_1_k);

  int n_close = 0, n_close_agree = 0, n_gap = 0;
  for (int i = 0; i < N; ++i) {
    const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k_nn);
    int32_t j = nn.knn_ids[base];
    float d2 = nn.knn_d2[base];
    float d2_far = nn.knn_d2[base + static_cast<size_t>(k_nn - 1)];
    if (j >= 0 && d2 < thr_close) {
      ++n_close;
      if (labels[i] == labels[j]) ++n_close_agree;
      if (d2 < 0.002f * med_pair || (d2_far > 1e-6f && d2 < gap_ratio_thr * d2_far)) ++n_gap;
    }
  }

  const double frac_close = static_cast<double>(n_close) / static_cast<double>(N);
  const double agree_close = (n_close > 0) ? (static_cast<double>(n_close_agree) / static_cast<double>(n_close)) : 0.0;
  const double gap_frac = (n_close > 0) ? (static_cast<double>(n_gap) / static_cast<double>(n_close)) : 0.0;
  if (frac_close < 0.25 || agree_close < std::max(0.92, base_agree + 0.15) || gap_frac < 0.45) {
    make_stratified();
    return List::create(
      Named("clustered") = false, Named("clustered_rows") = 0,
      Named("n_groups") = N, Named("group_id") = group_id, Named("fold_of") = fold_of
    );
  }

  struct PairEdge { float d; int32_t u; int32_t v; };
  std::vector<PairEdge> edges;
  edges.reserve(static_cast<size_t>(N) * 4u);
  for (int i = 0; i < N; ++i) {
    const size_t base = static_cast<size_t>(i) * static_cast<size_t>(k_nn);
    for (int t = 0; t < k_nn; ++t) {
      int32_t j = nn.knn_ids[base + static_cast<size_t>(t)];
      float d2 = nn.knn_d2[base + static_cast<size_t>(t)];
      if (j < 0 || d2 >= thr_close) break;
      if (labels[i] == labels[j]) {
        edges.push_back(PairEdge{d2, std::min<int32_t>(i, j), std::max<int32_t>(i, j)});
      }
    }
  }
  std::sort(edges.begin(), edges.end(), [](const PairEdge& a, const PairEdge& b) noexcept {
    if (a.d != b.d) return a.d < b.d;
    if (a.u != b.u) return a.u < b.u;
    return a.v < b.v;
  });

  const int max_gsz = std::clamp(N / (10 * k_cv), 4, 32);
  std::vector<int32_t> uf(N);
  std::iota(uf.begin(), uf.end(), 0);
  std::vector<std::vector<int32_t>> members(N);
  for (int i = 0; i < N; ++i) members[i].push_back(i);
  auto find_rt = [&](int32_t x) {
    while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; }
    return x;
  };
  for (const auto& e : edges) {
    int32_t ru = find_rt(e.u), rv = find_rt(e.v);
    if (ru == rv) continue;
    if (static_cast<int>(members[ru].size() + members[rv].size()) > max_gsz) continue;
    bool ok = true;
    const int su = static_cast<int>(members[ru].size());
    const int sv = static_cast<int>(members[rv].size());
    const int step_u = (su > 16) ? (su / 16) : 1;
    const int step_v = (sv > 16) ? (sv / 16) : 1;
    for (int ia = 0; ia < su && ok; ia += step_u) {
      for (int ib = 0; ib < sv; ib += step_v) {
        if (sp.dist_sq(members[ru][ia], members[rv][ib]) >= thr_diam) { ok = false; break; }
      }
    }
    if (!ok) continue;
    if (members[ru].size() < members[rv].size()) std::swap(ru, rv);
    uf[rv] = ru;
    members[ru].insert(members[ru].end(), members[rv].begin(), members[rv].end());
    members[rv].clear();
  }

  std::vector<std::vector<int32_t>> comp_rows;
  comp_rows.reserve(N);
  int n_in_dup = 0;
  for (int i = 0; i < N; ++i) {
    if (uf[i] != i || members[i].empty()) continue;
    if (members[i].size() >= 2u) n_in_dup += static_cast<int>(members[i].size());
    std::sort(members[i].begin(), members[i].end());
    comp_rows.push_back(std::move(members[i]));
  }
  const int n_comp = static_cast<int>(comp_rows.size());
  if (n_in_dup < static_cast<int>(std::ceil(0.20 * N)) || n_comp < 2 * k_cv) {
    make_stratified();
    return List::create(
      Named("clustered") = false, Named("clustered_rows") = 0,
      Named("n_groups") = N, Named("group_id") = group_id, Named("fold_of") = fold_of
    );
  }

  // Assign entire groups to folds, balanced by class and size
  std::vector<int> fold_load(static_cast<size_t>(k_cv), 0);
  std::vector<int> order(n_comp);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) noexcept {
    int la = labels[comp_rows[a][0]];
    int lb = labels[comp_rows[b][0]];
    if (la != lb) return la < lb;
    if (comp_rows[a].size() != comp_rows[b].size()) return comp_rows[a].size() > comp_rows[b].size();
    return comp_rows[a][0] < comp_rows[b][0];
  });

  int gid = 1;
  for (int cid : order) {
    int best_f = 0;
    for (int f = 1; f < k_cv; ++f) {
      if (fold_load[f] < fold_load[best_f]) best_f = f;
    }
    for (int32_t r : comp_rows[cid]) {
      group_id[r] = gid;
      fold_of[r] = best_f + 1;
    }
    fold_load[best_f] += static_cast<int>(comp_rows[cid].size());
    ++gid;
  }

  return List::create(
    Named("clustered") = true,
    Named("clustered_rows") = n_in_dup,
    Named("n_groups") = n_comp,
    Named("group_id") = group_id,
    Named("fold_of") = fold_of
  );
}

//' Fast O(N alpha(N)) Exact hclust Dendrogram Cut
//'
//' Replaces base R's O(N^2) `stats::cutree()` with an exact Disjoint-Set Union
//' cut over `hc$merge`, returning identical 1..k labels ordered by first appearance.
//' @param merge Integer `(N - 1) x 2` merge matrix from an `hclust` object
//' @param k Number of clusters to cut into (`1 <= k <= N`)
//' @return Integer vector of length `N` with cluster labels in `1..k`
//' @export
// [[Rcpp::export]]
IntegerVector cpp_fast_cutree(IntegerMatrix merge, int k) {
  const int n_merges_total = merge.nrow();
  const int n = n_merges_total + 1;
  if (n <= 0) return IntegerVector(0);
  const int k_use = std::clamp(k, 1, n);
  if (k_use == 1) return IntegerVector(n, 1);
  if (k_use == n) {
    IntegerVector out(n);
    for (int i = 0; i < n; ++i) out[i] = i + 1;
    return out;
  }

  const int stop_merges = n - k_use;
  // Nodes 0..n-1 are leaves; nodes n..n+stop_merges-1 are internal merge nodes
  const int total_nodes = n + stop_merges;
  std::vector<int32_t> parent(static_cast<size_t>(total_nodes));
  std::iota(parent.begin(), parent.end(), 0);

  auto find_root = [&](int32_t x) noexcept {
    int32_t r = x;
    while (parent[r] != r) r = parent[r];
    while (parent[x] != r) {
      int32_t nxt = parent[x];
      parent[x] = r;
      x = nxt;
    }
    return r;
  };

  const int* col0 = INTEGER(merge);
  const int* col1 = col0 + n_merges_total;
  for (int m = 0; m < stop_merges; ++m) {
    const int a = col0[m];
    const int b = col1[m];
    const int32_t na = (a < 0) ? (-a - 1) : (n + a - 1);
    const int32_t nb = (b < 0) ? (-b - 1) : (n + b - 1);
    const int32_t node_m = n + m;
    parent[find_root(na)] = node_m;
    parent[find_root(nb)] = node_m;
  }

  // Assign deterministic 1..k labels ordered by first observation appearance (exact stats::cutree match)
  std::vector<int32_t> root_label(static_cast<size_t>(total_nodes), 0);
  IntegerVector out(n);
  int32_t next_lab = 0;
  for (int i = 0; i < n; ++i) {
    const int32_t r = find_root(i);
    int32_t lbl = root_label[r];
    if (lbl == 0) {
      lbl = ++next_lab;
      root_label[r] = lbl;
    }
    out[i] = lbl;
  }
  return out;
}
