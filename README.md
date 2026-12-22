# CLARIS (`claris`)

[![R-CMD-check](https://github.com/tanopereira/claris/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tanopereira/claris/actions/workflows/R-CMD-check.yaml)
[![Interactive Demo](https://img.shields.io/badge/Interactive_Demo-Live_Cohorts-059669.svg)](https://tanopereira.github.io/claris/)
[![Preprint PDF](https://img.shields.io/badge/Preprint-PDF_(22_pp.)-1E3A8A.svg)](paper/CLARIS_Preprint.pdf)
[![Preprint DOI](https://img.shields.io/badge/Preprint_DOI-10.5281%2Fzenodo.25467488-1E3A8A.svg)](https://doi.org/10.5281/zenodo.25467488)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25393516.svg)](https://doi.org/10.5281/zenodo.25393516)
[![R-universe](https://tanopereira.r-universe.dev/badges/claris)](https://tanopereira.r-universe.dev/claris)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE.md)

**CLARIS** (**C**onsensus **L**inear-memory **A**uto-$K$, **R**ule **I**nduction, and **S**tability triage) is a self-contained, zero-Python R/C++17 framework for multi-metric manifold consensus clustering, parameter-free model selection, sample-level uncertainty triage, and falsifiable biomarker rule discovery across dense, mixed-type, and sparse single-cell (`Matrix::dgCMatrix`) datasets ($10^2\text{–}10^7+$ rows).

![CLARIS Single-Cell Discovery Walkthrough on 10x Genomics PBMC 3k](figures/fig1_pbmc3k_run.png)

## Highlights

1. **Direct $d = \lceil \log_2(D) \rceil$ Multi-Metric Manifold Projection**: Projects directly inside UMAP (`uwot`), pure-C++ arbitrary-$d$ **PaCMAP**, positive semi-definite **Self-Tuning Lazy Diffusion Maps**, or **Hybrid Multi-Embedder Consensus** across stochastic metrics (`euclidean`, `manhattan`, `cosine`, and non-negative `tsss`), avoiding PCA compression of `< 1%` rare populations.
2. **Linear-Memory $O(N \cdot B \cdot c)$ MCA Consensus & Pluggable Cutters**: Implements an exact inverse-prevalence weighted co-association kernel ($\approx 1/p_\ell$ rare-cluster upweighting with missingness orthogonality), paired with decoupled Stage-1 / Stage-2 cutters (`"genie"`, `"lumbermark"`, `"hdbscan"`, `"leiden"`).
3. **Parameter-Free `SWS` Auto-$K$ & Exact $O(N \cdot B \cdot K)$ LOO Stability Triage**: Balances consensus geometric compactness against scale-invariant leave-one-out bootstrap transition margins (`Triage AUROC = 0.862–1.000` across the aligned clinical cohorts for flagging misclassified samples before inspecting ground truth).
4. **Falsifiable Explanatory Grounding & Inductive OOD Deployment**: Combines replicate-safe temperature-calibrated OOF XGBoost pruning, **Global & Contrastive Sibling TreeSHAP**, **cliff-audited IF-THEN biomarker gates** (with exact 1D Fisher categorical subset splits), and `saveRDS`-safe C++17 NN-Descent + $O(\log N)$ LCA barrier indexing (`predict(fit, newdata)`).

Full mathematical proofs, FACS-sorted & 4-donor `Harmony` single-cell validations, 15-cohort biomedical evaluations, and scalability benchmarks are detailed in **[PAPER.md](PAPER.md)** (archival preprint DOI: **[10.5281/zenodo.25467488](https://doi.org/10.5281/zenodo.25467488)**; compiled 22-page PDF: **[paper/CLARIS_Preprint.pdf](paper/CLARIS_Preprint.pdf)**; live interactive oncology & single-cell explorer: **https://tanopereira.github.io/claris/**).

---

## Installation (Zero Python Required)

```r
# Option A: Pre-compiled binaries via R-universe
install.packages("claris", repos = c(
  "https://tanopereira.r-universe.dev",
  "https://cloud.r-project.org"
))

# Option B: Install directly from GitHub
# install.packages("remotes")
remotes::install_github("tanopereira/claris")

# Option C: Install from a local clone
# R CMD INSTALL .
```

*(Note: `autolabeller()`, `autolabeller_seurat()`, `autolabeller_sce()`, and `autolabeller_report()` are retained as backward-compatible aliases.)*

---

## Quickstart

```r
library(claris)

# Works on dense matrices, mixed numeric/categorical data.frames, or sparse dgCMatrix
fit <- claris(
  iris[, 1:4],
  k = 3L,
  embedder = "hybrid",       # "umap", "pacmap", "diffusion", or "hybrid"
  cutter = "genie",          # "genie", "lumbermark", "hdbscan", or "leiden"
  iter = 25L,
  estimate_k = FALSE,        # set TRUE (with k = k_max) for blind SWS Auto-K
  min_cluster_frac = 0.05,   # lower (e.g. 0.005-0.02) for rare <5% Auto-K discovery
  oof_refine = TRUE,
  compute_stability = TRUE,  # exact O(N * iter * K) LOO stability, margin & top_rival
  compute_rules = TRUE,      # cliff-audited depth-2 IF-THEN rules in native units
  compute_shap = TRUE        # Global + Contrastive Sibling TreeSHAP
)

summary(fit)

# Built-in publication diagnostics (ggplot2 when installed, base-R fallback otherwise)
plot(fit, type = "embedding", color_by = "cluster", show_rivals = TRUE)
plot(fit, type = "embedding", color_by = "margin")
plot(fit, type = "stability")
plot(fit, type = "rules")
plot(fit, type = "barriers")
plot(fit, type = "shap")

# Standalone zero-dependency offline interactive HTML explorer
claris_report(fit, file = "claris_report.html", open = TRUE)

# Millisecond C++17 inductive out-of-sample projection + OOD alerting
pred <- predict(fit, newdata = iris[1:10, 1:4])
print(pred)
```

### Single-Cell Integration (`Seurat` & `SingleCellExperiment`)

```r
# Sparse scRNA-seq with < 1% rare lineages (e.g., Platelets & Dendritic Cells)
seurat_obj <- claris_seurat(
  seurat_obj,
  k = 10L,
  embedder = "hybrid",
  cutter = "leiden",
  consensus_cutter = "lumbermark"
)

sce_obj <- claris_sce(
  sce_obj,
  k = 10L,
  embedder = "hybrid",
  cutter = "leiden",
  consensus_cutter = "lumbermark"
)
```

---

## Mode, Embedder & Cutter Selection Guide

| Regime | Recommended Configuration |
| :--- | :--- |
| **Dense clinical / omics tables (known $K$)** | `claris(X, k = K, embedder = "pacmap", cutter = "genie")` (or `embedder = "umap"` for bulk transcriptomics) |
| **Blind unknown-$K$ discovery ($N \le 10{,}000$)** | `claris(X, k = 12, estimate_k = TRUE, embedder = "hybrid", cutter = "hdbscan")` |
| **Blind unknown-$K$ discovery (large $N$, $O(N \cdot k_{\text{nn}})$)** | `claris(X, k = 12, estimate_k = TRUE, embedder = "hybrid", cutter = "leiden")` |
| **Sparse scRNA-seq (`dgCMatrix`) with `< 1%` rare populations** | `claris(X_hvg, k = 10, embedder = "hybrid", cutter = "leiden", consensus_cutter = "lumbermark")` |
| **Smooth interlocking manifolds** | `claris(X, k = K, embedder = "pacmap")` |
| **20:1 density imbalance / multi-scale nested regimes** | `claris(X, k = K, recurse = TRUE)` (opt-in `CLARIS-Zoom`; default `recurse = FALSE` runs `CLARIS-Flat`) |

---

## Reproducing Manuscript Benchmarks & Tests

See [benchmarks/README.md](benchmarks/README.md) for dataset notes and optional CLI flags (`--dataset`, `--step`, `--cache-dir`, `--aggregate`).

```bash
# Full unit test suite (89 core + optional Seurat/SCE assertions, 0 warnings)
Rscript -e 'testthat::test_local(".")'

# Biomedical benchmarks (Section 3 of PAPER.md)
Rscript benchmarks/benchmark_pbmc3k.R
Rscript benchmarks/benchmark_medical_expanded.R
Rscript benchmarks/benchmark_medical_autok.R

# Scalability & geometric stress benchmarks (Appendix A of PAPER.md)
Rscript benchmarks/benchmark_mnist_60k.R
Rscript benchmarks/benchmark_mnist_60k_autok.R
Rscript benchmarks/benchmark_gagolewski_leiden.R
Rscript benchmarks/benchmark_embedders.R
Rscript benchmarks/benchmark_external.R
Rscript benchmarks/benchmark_iteration_progress.R
```

---

## Citation

If you use **CLARIS** (`claris`) in academic, clinical, or biological research, please cite the preprint and/or software archive:

```bibtex
@misc{pereira2026claris_preprint,
  author       = {Pereira, Gustavo},
  title        = {{CLARIS: Consensus Linear-Memory Auto-K, Rule Induction, and Stability Triage on Multi-Metric $\lceil\log_2(D)\rceil$ Manifolds}},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25467488},
  url          = {https://doi.org/10.5281/zenodo.25467488}
}

@software{pereira2026claris,
  author       = {Pereira, Gustavo},
  title        = {{CLARIS: Consensus Linear-Memory Auto-K, Rule Induction, and Stability Triage}},
  year         = {2026},
  version      = {0.3.1},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25393516},
  url          = {https://doi.org/10.5281/zenodo.25393516}
}
```
