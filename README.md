# AutoLabeller

[![R-CMD-check](https://github.com/tanopereira/AutoLabeller/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tanopereira/AutoLabeller/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25393517.svg)](https://doi.org/10.5281/zenodo.25393517)
[![R-universe](https://tanopereira.r-universe.dev/badges/AutoLabeller)](https://tanopereira.r-universe.dev/AutoLabeller)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**AutoLabeller** is an R consensus-clustering and cluster-interpretation toolkit built for messy, multi-scale tabular, image, and sparse biological datasets ($10^2\text{–}10^7+$ rows) where global PCA/K-Means washes out local microstructure and single-pass UMAP or Leiden fuses subtle or unbalanced sub-populations.

It combines:
1. **Direct $\lceil \log_2(D) \rceil$ Multi-Metric UMAP & Frontier Zoom**: Projects directly inside UMAP (`n_components = ceiling(log2(D))`) across stochastic metrics (`euclidean`, `manhattan`, `cosine`, `tsss`), with optional recursive zooming and Sarle bimodality weighting—plus native sparse `Matrix::dgCMatrix` support (`select_hvg_sparse`).
2. **Scalable $O(N \cdot \text{iter} \cdot c)$ Consensus & Bootstrap Stability**: Encodes ensemble label tables via MCA ($\chi^2$), one-hot `tsss`, or vectorized sparse-kNN—avoiding $O(N^2)$ dissimilarity matrices—and computes exact $O(N \cdot \text{iter} \cdot K)$ per-observation bootstrap stability and transition margins (`compute_cluster_stability`).
3. **Explainability Grounding (OOF + TreeSHAP + Rule Induction)**: Uses out-of-fold XGBoost confusion to merge unexplainable UMAP tears (`oof_refine`), generates **Global** and **Contrastive Sibling** TreeSHAP explanations (`explain_clusters_shap`), and induces concise auditable IF-THEN rules (`extract_cluster_rules`) in original feature units.

---

## Installation (R Package — Zero Python Required)

`AutoLabeller` is a standalone R / C++17 package with compiled `src/manifold_bridge.cpp` (bitwise-deterministic NN-Descent, UMAP fuzzy + mutual-reachability Genie-MST, $O(\log N)$ LCA barriers, inductive OOD projection, and entity-cluster replicate detection) and `src/pacmap_core.cpp` (pure-C++ PaCMAP).

```r
# Option A: Pre-compiled binaries via R-universe (no C++ compiler needed once published)
install.packages("AutoLabeller", repos = c(
  "https://tanopereira.r-universe.dev",
  "https://cloud.r-project.org"
))

# Option B: Install directly from GitHub
# install.packages("remotes")
remotes::install_github("tanopereira/AutoLabeller")

# Option C: Install from a local clone
# R CMD INSTALL .
```

### Quickstart (One-Call Package API)

```r
library(AutoLabeller)

# Works on dense matrices, mixed numeric/categorical data.frames, or sparse dgCMatrix
fit <- autolabeller(
  iris[, 1:4],
  k = 3L,
  embedder = "hybrid",       # "umap", "pacmap", "diffusion", or "hybrid"
  cutter = "lumbermark",     # "genie" or "lumbermark" (preserves <1% rare subtypes)
  iter = 25L,
  oof_refine = TRUE,
  compute_stability = TRUE,  # exact O(N * iter * K) LOO bootstrap stability & margin
  compute_rules = TRUE,      # cliff-audited depth-2 IF-THEN rules in original units
  compute_shap = TRUE        # Global + Contrastive Sibling TreeSHAP
)

summary(fit)

# General built-in visualizers (work on ANY autolabeller_fit object)
plot(fit, type = "embedding", color_by = "margin") # or "cluster", "stability", "transitional"
plot(fit, type = "stability")                      # per-cluster LOO margin & transition cutoff
plot(fit, type = "rules")                          # induced IF-THEN rule F1 & cliff audit
plot(fit, type = "barriers")                       # inter-cluster C++ Genie-MST LCA barriers
plot(fit, type = "shap")                           # Global TreeSHAP top drivers

# Standalone zero-dependency interactive HTML explorer for any fitted object
autolabeller_report(fit, file = "autolabeller_report.html", open = TRUE)

# Fast inductive out-of-sample projection + OOD detection (saveRDS-safe, no refit)
pred <- predict(fit, newdata = iris[1:10, 1:4])
print(pred)
```

### Single-Cell Integration (`Seurat` & `SingleCellExperiment`)

```r
# Annotates meta.data / colData with cluster, stability, margin, transitional, top_rival
# and stores induced biomarker rules, TreeSHAP & inductive OOD index in @misc / metadata()
seurat_obj <- autolabeller_seurat(seurat_obj, k = 9L, embedder = "hybrid", cutter = "lumbermark")
sce_obj    <- autolabeller_sce(sce_obj, k = 9L, embedder = "hybrid", cutter = "lumbermark")
```

---

## Standalone Script Usage & Requirements

R $\ge 4.1$ with the following CRAN packages:

```r
install.packages(c(
  "Rcpp", "Matrix", "uwot", "deadwood", "genieclust", "lumbermark",
  "rnndescent", "RSpectra", "FNN", "irlba", "xgboost", "dplyr", "magrittr"
))
```

Optional packages (`Suggests` / benchmark scripts): `testthat`, `knitr`, `rmarkdown`, `progress`, `ggplot2`, `GGally`, `SeuratObject`, `SingleCellExperiment`, `SummarizedExperiment`, `S4Vectors`, `palmerpenguins`, `mlbench`, `cluster`, `igraph`, `data.table`, `readxl`.

---

## Quickstart (V2 — Recommended)

### 1. Fixed-$K$ Clustering + TreeSHAP Explanations

```r
source("Consensus_with_UMAP_v2.R")

df <- iris[, 1:4]

# 1. Define a recursive divisive MST spec (Lumbermark)
spec <- lumbermark_spec_v2(
  k = 3,
  recurse = TRUE,
  randomize = TRUE,
  threshold = 0.025,
  n_neighbors = 15
)

# 2. Build a bootstrapped ensemble across subsamples
set.seed(42)
ens <- build_cluster_ensemble_v2(df, spec, iter = 30)

# 3. Resolve consensus via sparse-kNN co-association + XGBoost OOF refinement
res <- resolve_consensus(
  ens,
  k_final = 3,
  n_neighbors = 15,
  method = "sparse_knn",
  oof_refine = TRUE
)

table(res$clusters$cluster)

# 4. Explain clusters in original feature units (Global + Contrastive Sibling TreeSHAP)
shap <- explain_clusters_shap(res, top_n = 3L)
print(shap, top_k = 3L)

# 5. Visualize the consensus embedding
plot_consensus(res, ncol = 2)
```

### 2. Automatic-$K$ Discovery (`estimate_k = TRUE`)

When the true number of clusters is unknown, set `k` to an upper bound (`k = 10`), enable `estimate_k = TRUE`, and let `oof_refine = TRUE` merge UMAP-torn fragments whose raw features cannot be separated in 5-fold XGBoost cross-validation:

```r
spec_auto <- lumbermark_spec_v2(
  k = 10,
  estimate_k = TRUE,
  recurse = TRUE,
  randomize = TRUE,
  threshold = 0.02
)

ens_auto <- build_cluster_ensemble_v2(df, spec_auto, iter = 30)
res_auto <- resolve_consensus(ens_auto, estimate_k = TRUE, oof_refine = TRUE)

length(unique(res_auto$clusters$cluster))
```

### 3. Genie+ Alternative (`clustering_spec_v2`)

If you prefer Genie clustering (agglomerative MST cut with a Gini imbalance constraint) instead of divisive Lumbermark, swap the spec constructor:

```r
spec_genie <- clustering_spec_v2(k = 6, gini = 0.3, recurse = TRUE, randomize = TRUE)
ens_genie  <- build_cluster_ensemble_v2(df, spec_genie, iter = 30)
res_genie  <- resolve_consensus(ens_genie, k_final = 6)
```

---

## V2 Parameter Guide

### Spec Parameters (`lumbermark_spec_v2` / `clustering_spec_v2`)

| Parameter | Default | Role |
|---|---|---|
| `k` | `10` | Target cluster count (or upper bound when `estimate_k = TRUE`). |
| `threshold` | `0.025` | Pareto minimum leaf fraction: leaves smaller than `threshold * N` are not split further during frontier recursion. |
| `max_splits` | `k + 2` | Maximum recursive binary/sub-cluster splits per bootstrap sample. |
| `recurse` | `TRUE` | Enable frontier-queue recursive UMAP zooming (`FALSE` runs single-level UMAP). |
| `randomize` | `TRUE` | Jitter UMAP metric (`euclidean`/`manhattan`/`cosine`), `n_neighbors`, `min_dist`, and feature columns per iteration. |
| `local_scale` | `"robust_bimodal"` | Per-branch scaling: `"robust_bimodal"` (median/IQR + Sarle bimodality weights), `"robust"` (median/IQR only), or `"none"`. |
| `col_subsample` | `0.85` | Fraction of columns kept per recursive split when `randomize = TRUE` (random subspace diversity). |
| `adaptive_neighbors` | `TRUE` | Scales effective `n_neighbors` down as `round(1.1 * sqrt(n_sub))` inside smaller child leaves. |
| `mst_M` | `NULL` (`~log2(n)`) | Mutual-reachability smoothing `M` passed to `deadwood::mst(..., M = mst_M)` to resist bridge outliers. |
| `min_gap_ratio` | `1.8` | Minimum 3-NN cross-boundary / internal-median ratio in UMAP space required to accept a recursive split. |
| `min_cluster_size` | `3L` | Minimum cluster size enforced in Lumbermark / sub-clustering cuts. |
| `min_cluster_factor` | `0.015` | Lumbermark minimum cluster fraction (`> 0`). Lower to `0.005` for ultra-rare `< 1%` pockets. |

### Consensus Parameters (`resolve_consensus`)

| Parameter | Default | Role |
|---|---|---|
| `k_final` | `spec$k` | Target final clusters (ignored as a hard cap when `estimate_k = TRUE`). |
| `method` | `"sparse_knn"` | `"sparse_knn"` (SVD + FNN + exact co-association edges), `"mca_umap"` (cosine UMAP directly on MCA matrix), or `"onehot"` (V1 `tsss` UMAP). |
| `oof_refine` | `TRUE` | Over-cluster by `overcluster_factor`, then merge pairs with high 5-fold `xgb.cv` mutual confusion on raw features. |
| `overcluster_factor` | `1.35` | Multiplier for initial consensus over-clustering (`k_init = ceiling(k_final * overcluster_factor)`) before OOF merging. |
| `merge_threshold` | `NULL` (`0.12` / `0.22`) | Mutual OOF confusion probability above which two clusters merge (`0.12` when `estimate_k = TRUE`, `0.22` when `k_final` is fixed). |

---

## Practical Tuning Recipes

- **Highly unbalanced / rare micro-clusters (`1%–5%` of data)**:
  Use `lumbermark_spec_v2(threshold = 0.01, min_cluster_factor = 0.005, min_cluster_size = 2L, max_splits = 12L)`. Avoid `clustering_spec(..., gini = 0.3)` alone for `< 3%` groups—Genie's Gini regularization tends to merge tiny outliers into large neighbors.
- **Heavy-tailed or noisy tabular features**:
  Keep `local_scale = "robust_bimodal"` and `mst_M = 5L`. Median/IQR scaling prevents extreme $t$-distributed spikes from shrinking core distances, and Sarle's bimodality weights down-weight symmetric/heavy-tailed noise automatically.
- **Large datasets ($N > 10,000$ rows)**:
  Use `method = "sparse_knn"` (memory stays $O(N \cdot k)$) or `method = "mca_umap"` (zero $N \times N$ allocation), increase `n_neighbors = 30`, set `iter = 20–30`, and raise `threshold = 0.02`.
- **Smooth continuous gradients being over-split**:
  Increase `min_gap_ratio = 2.5` and lower `merge_threshold = 0.10` in `resolve_consensus(..., oof_refine = TRUE)`.
- **Choosing `iter` (Speed vs. Convergence)**:
  With default `0.68` subsampling, `iter < 8` still leaves points unsampled or thinly covered; `iter = 12–20` hits the empirical speed/quality sweet spot (`Mean ARI = 0.9017` across convergence benchmarks at `iter = 20`); `iter = 30–50` adds stability on complex nested manifolds (watch live progress via `[:bar] :current/:total (:percent)`).

---

## Extending AutoLabeller with a Custom Algorithm (S3)

Both V1 ([Consensus_with_UMAP_sod.R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP_sod.R)) and V2 ([Consensus_with_UMAP_v2.R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP_v2.R)) dispatch clustering steps through S3 generics (`cluster_embedding`, `subcluster_embedding`, `fit_clusters`, `resolve_consensus`). To plug in a new algorithm—such as K-Means—you only define a spec constructor and `cluster_embedding`:

```r
source("Consensus_with_UMAP_sod.R")

kmeans_spec <- function(k = 3, n_neighbors = 15, metric = "euclidean",
                        randomize = TRUE, recurse = TRUE, threshold = 0.05) {
  structure(
    list(k = k, n_neighbors = n_neighbors, metric = metric,
         randomize = randomize, recurse = recurse, estimate_k = FALSE,
         threshold = threshold, max_depth = k - 1L, verbose = FALSE),
    class = "kmeans_spec"
  )
}

cluster_embedding.kmeans_spec <- function(spec, emb, k = spec$k, ...) {
  stats::kmeans(emb, centers = max(1L, min(k, nrow(unique(emb)))), nstart = 5)$cluster
}

ens <- build_cluster_ensemble(iris[, 1:4], kmeans_spec(k = 3), iter = 10)
res <- resolve_consensus(ens, k_final = 3, n_neighbors = 15)
```

Frontier/recursive zooming, bootstrap aggregation, consensus embedding, and XGBoost/TreeSHAP modeling are inherited automatically.

---

## Repository Layout & Verification

| File | Purpose |
|---|---|
| [Consensus_with_UMAP_v2.R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP_v2.R) | Recommended V2 engine (MCA, frontier recursion, Sarle bimodality, M-MST, sparse `dgCMatrix`, stability, OOF merge, TreeSHAP, IF-THEN rules). |
| [pacmap_core.cpp](file:///Users/tano/git/AutoLabeller/pacmap_core.cpp) / [embedders_native.R](file:///Users/tano/git/AutoLabeller/embedders_native.R) | Zero-Python pure-C++ PaCMAP (`Rcpp` + `rnndescent`), Self-Tuning Lazy Diffusion Maps (`RSpectra`), and `embedder_spec_v2` (`umap` / `pacmap` / `diffusion` / `hybrid`). |
| [Consensus_with_UMAP_sod.R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP_sod.R) | V1 modular S3 engine (backwards-compatible `clustering_spec` / `build_cluster_ensemble` / `resolve_consensus`). |
| [Consensus_with_UMAP_refactored.R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP_refactored.R) | Monolithic legacy API (`make_table` / `get_consensus`) matching original seed parity. |
| [Consensus_with_UMAP (1).R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP%20(1).R) | Original baseline script (kept untouched for regression/equivalence verification). |
| [PAPER.md](file:///Users/tano/git/AutoLabeller/PAPER.md) | Working academic manuscript covering architecture, scalability (`60K -> 20M`), stability, SHAP/rules, and all 5 benchmarks. |
| [ARTICLE.md](file:///Users/tano/git/AutoLabeller/ARTICLE.md) | Technical deep-dive on how AutoLabeller works, why it works, and external benchmarks. |
| [benchmark_external.R](file:///Users/tano/git/AutoLabeller/benchmark_external.R) | 8-method benchmark across `palmerpenguins`, NASA `Shuttle`, nested microstructure, and $t_3$ noise. |
| [benchmark_iteration_progress.R](file:///Users/tano/git/AutoLabeller/benchmark_iteration_progress.R) | Iteration convergence curve (`iter = 1 -> 50`) tracking coverage, ARI, NMI, Minority F1, and stability. |
| [benchmark_gagolewski_leiden.R](file:///Users/tano/git/AutoLabeller/benchmark_gagolewski_leiden.R) | 7-method x 7-dataset head-to-head across Gagolewski's `clustering-data-v1` suite + `Nested_Micro` vs `PCA + SNN + Leiden`. |
| [benchmark_mnist_60k.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k.R) | Strict zero-warning 8-method benchmark on full 60,000-row MNIST (`60K x 651, K=10`) + `60K -> 20M` memory scaling. |
| [benchmark_mnist_60k_autok.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k_autok.R) | Unknown-`K` (`Auto-K`, `estimate_k = TRUE`) evaluation on full 60,000-row MNIST comparing V1, V2 (`no-OOF` / `OOF`, `k<=15` & `k<=20`), and untuned Leiden. |
| [benchmark_pbmc3k.R](file:///Users/tano/git/AutoLabeller/benchmark_pbmc3k.R) | Single-cell biological validation on 10x Genomics PBMC 3k (`dgCMatrix`), demonstrating rare cell recovery, bootstrap stability, Contrastive TreeSHAP, and 1–2 gene gating rules. |
| [benchmark_biology_suite.R](file:///Users/tano/git/AutoLabeller/benchmark_biology_suite.R) | 3-modality biomedical suite (`TCGA Pan-Cancer RNA-Seq`, `Mice Cortex Proteomics`, `Breast Cancer Cytology`) with stability-vs-error validation, SHAP, and biomarker rules. |
| [benchmark_embedders.R](file:///Users/tano/git/AutoLabeller/benchmark_embedders.R) | Zero-Python embedder modularity benchmark comparing `UMAP`, pure-C++ `PaCMAP`, `Diffusion Maps`, and `Hybrid` across 5 datasets. |
| [compare_v1_v2.R](file:///Users/tano/git/AutoLabeller/compare_v1_v2.R) | Head-to-head V1 vs V2 comparison and TreeSHAP showcase. |
| [compare_lumbermark_genie.R](file:///Users/tano/git/AutoLabeller/compare_lumbermark_genie.R) | Genie vs Lumbermark comparison on highly unbalanced Iris (`50 / 50 / 3`). |
| [test_v2.R](file:///Users/tano/git/AutoLabeller/test_v2.R) / [test_sod.R](file:///Users/tano/git/AutoLabeller/test_sod.R) | Automated unit & integration test suites (`Rscript test_v2.R`, `Rscript test_sod.R`). |

Run the full verification checks:

```bash
Rscript test_v2.R
Rscript benchmark_pbmc3k.R
Rscript benchmark_biology_suite.R
```

---

## Citation

If you use **AutoLabeller** in academic or biological research, please cite:

```bibtex
@software{pereira2026autolabeller,
  author       = {Pereira, Gustavo},
  title        = {{AutoLabeller: Explainable Multi-Metric Manifold Consensus Clustering}},
  year         = {2026},
  version      = {0.2.1},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25393517},
  url          = {https://doi.org/10.5281/zenodo.25393517}
}
```
