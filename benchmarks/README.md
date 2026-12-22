# CLARIS Benchmark Suite

Reproducibility scripts for the empirical evaluations in [PAPER.md](../PAPER.md). All scripts use the installed `claris` package (`library(claris)`) and enforce zero-warning execution.

## Prerequisites

Install `claris` first (see the root [README.md](../README.md)), plus the optional R packages used by baseline methods and dataset loaders as needed:

```r
install.packages(c(
  "data.table", "readxl", "igraph", "dbscan", "mclust",
  "cluster", "harmony", "palmerpenguins", "mlbench"
))
```

Most scripts download public benchmark datasets on demand (10x Genomics PBMC 3k, UCI/TCGA cohorts, Gagolewski `clustering-data-v1`, MNIST) into temporary directories.

## Scripts

### Section 3 — Biomedical & Clinical Cohorts

| Script | Scope | CLI Options |
| :--- | :--- | :--- |
| `benchmark_pbmc3k.R` | 10x Genomics PBMC 3k sparse `dgCMatrix` (`N = 2,638`), rare lineage recovery, LOO stability, TreeSHAP & IF-THEN gates | — |
| `benchmark_zheng_facs.R` | Physically FACS-sorted scRNA-seq (`Zheng_Rare_CD34` 0.83% HSPCs & `Zhengmix8eq` 8 PBMC types; zero marker-gating circularity) | `--data-dir <dir>`, `--out-dir <dir>`, `--iter <B>` |
| `benchmark_baron_harmony.R` | 4-donor human pancreas (`Baron et al., 2016`, `GSE84133`, `N = 8,569`, 14 types): raw vs. zero-Python `Harmony + CLARIS` | `--data-dir <dir>`, `--out-dir <dir>`, `--iter <B>` |
| `benchmark_medical_expanded.R` | 5-modality Fixed-$K$ benchmark (`tcga`, `wdbc`, `mice`, `dermatology`, `ctg`) across 9 paradigms + triage AUROC | `--dataset <key>`, `--cache-dir <dir>`, `--aggregate` |
| `benchmark_medical_autok.R` | Blind Unknown-$K$ (`SWS` Auto-$K$, $k_{\max} = 12$) across the 5 clinical cohorts vs. Leiden, `mclust`, and HDBSCAN | `--dataset <key>`, `--cache-dir <dir>`, `--aggregate` |
| `benchmark_uci15_suite.R` | Expanded $M = 15$ pre-registered biomedical suite (10 additional UCI cohorts + 5 core cohorts) with Friedman/Nemenyi tests | `--data-dir <dir>`, `--out-dir <dir>`, `--orig5-rds <path>` |
| `benchmark_biology_suite.R` | Focused 3-cohort biomedical walkthrough (`TCGA`, `Mice Cortex`, `Breast Cancer Wisconsin`) with SHAP & rules | — |

### Appendix A — Scalability, Embedders & Geometric Stress Tests

| Script | Scope | CLI Options |
| :--- | :--- | :--- |
| `benchmark_mnist_60k.R` | Full 60,000-row MNIST Fixed-$K$ (`K = 10`) scalability & accuracy vs. PCA+KMeans, Genie, and Leiden | `--step <prep\|baselines\|ens_a\|ens_b\|resolve_onehot\|resolve_mca\|aggregate>`, `--cache-dir <dir>` |
| `benchmark_mnist_60k_autok.R` | Full 60,000-row MNIST blind `SWS` Auto-$K$ ($k_{\max} \in \{15, 20\}$) vs. untuned Leiden | `--step <baselines\|ens15_a\|ens15_b\|resolve15_onehot\|resolve15_mca\|ens20_a\|ens20_b\|resolve20_mca\|aggregate>`, `--cache-dir <dir>` |
| `benchmark_gagolewski_leiden.R` | Gagolewski `clustering-data-v1` + `Nested_Micro` (`CLARIS-Flat` vs. `CLARIS-Zoom` vs. Leiden & classical baselines) | `--dataset <key>`, `--cache-dir <dir>`, `--aggregate` |
| `benchmark_embedders.R` | Zero-Python embedder ablation (`umap`, `pacmap`, `diffusion`, `hybrid`) | `--dataset <key>`, `--cache-dir <dir>`, `--aggregate` |
| `benchmark_external.R` | Controlled & external tabular benchmarks (`palmerpenguins`, Statlog Shuttle, nested stress suites) | `--dataset <key>`, `--cache-dir <dir>`, `--aggregate` |
| `benchmark_iteration_progress.R` | Bootstrap ensemble convergence curve ($B = 1 \to 50$) | `--dataset <key>`, `--cache-dir <dir>`, `--aggregate` |

## Usage Examples

Run from the repository root (invoking any script without flags runs its full default suite in-process):

```bash
# Single-cell PBMC 3k walkthrough
Rscript benchmarks/benchmark_pbmc3k.R

# Run one clinical cohort with caching, then aggregate
Rscript benchmarks/benchmark_medical_expanded.R --dataset dermatology --cache-dir /tmp/claris_bench
Rscript benchmarks/benchmark_medical_expanded.R --aggregate --cache-dir /tmp/claris_bench

# Blind Auto-K across clinical cohorts
Rscript benchmarks/benchmark_medical_autok.R --dataset wdbc --cache-dir /tmp/claris_bench
```
