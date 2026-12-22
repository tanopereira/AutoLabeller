# CLARIS: Consensus Linear-Memory Auto-$K$, Rule Induction, and Stability Triage on Multi-Metric $\lceil \log_2(D) \rceil$ Manifolds

**Gustavo Pereira** · ORCID: [0009-0007-5319-7504](https://orcid.org/0009-0007-5319-7504)  
Independent Researcher, Stockholm, Sweden · Correspondence: [tanopereira@gmail.com](mailto:tanopereira@gmail.com)

> **Manuscript (v2)** — A zero-Python R/C++17 framework for multi-metric consensus clustering, parameter-free Stability-Weighted Silhouette (`SWS`) model selection, exact $O(N \cdot B \cdot K)$ leave-one-out uncertainty triage, and cliff-audited biomarker rule induction, validated across experimentally independent FACS-sorted scRNA-seq (`Zhengmix8eq`, `Zheng_Rare_CD34`), 4-donor multi-batch human pancreas scRNA-seq (`Baron`, `N = 8,569` with `Harmony`), 10x PBMC 3k, and 15 pre-registered dense biomedical cohorts, with large-scale and geometric stress benchmarks in Appendix A.
> **Preprint DOI, Software & Interactive Demo**: Preprint DOI: [10.5281/zenodo.25467488](https://doi.org/10.5281/zenodo.25467488) · Software: [https://github.com/tanopereira/claris](https://github.com/tanopereira/claris) (`claris v0.3.1`, DOI: [10.5281/zenodo.25393516](https://doi.org/10.5281/zenodo.25393516)) · Interactive Demo: [https://tanopereira.github.io/claris/](https://tanopereira.github.io/claris/)

---

## Abstract

Unsupervised clustering underpins single-cell immunology, tumor subtyping, and clinical cohort stratification, yet prevailing workflows (`PCA + SNN + Leiden` with one-vs-rest marker lists) can attenuate `< 1%` rare populations during global PCA compression, require heuristic resolution tuning without intrinsic cluster-count ($K$) selection, lack label-free per-sample reliability scores, incur $O(N^2)$ memory under classical consensus clustering, and emit univariate marker rankings rather than auditable decision gates.

We present **CLARIS** (**C**onsensus **L**inear-memory **A**uto-$K$, **R**ule **I**nduction, and **S**tability triage), a zero-Python R/C++17 framework (`claris`, with `Seurat`/`SingleCellExperiment` adapters) for dense, mixed, and sparse (`Matrix::dgCMatrix`) cohorts. CLARIS projects subsamples into $d = \lceil \log_2(D) \rceil$ dimensions across randomized metrics (`UMAP`, pure-C++17 `PaCMAP`, `Lazy Diffusion Maps`, `Hybrid`) and decoupled Stage-1/Stage-2 cutters (`Genie`, `Lumbermark`, `HDBSCAN`, `Leiden`). We prove that $O(N \cdot B \cdot c)$ Multiple Correspondence Analysis (MCA) encoding induces an inverse-prevalence weighted co-association kernel ($\approx 1/p_\ell$ rare-subtype upweighting, exact missingness orthogonality), derive an exact $O(N \cdot B \cdot K)$ leave-one-out (LOO) stability margin, introduce **Stability-Weighted Silhouette (`SWS`) Auto-$K$**, and extract Contrastive Sibling TreeSHAP and cliff-audited IF-THEN biomarker gates.

On physically FACS-sorted scRNA-seq (zero marker-gating circularity), CLARIS recovers `0.83%` `CD34+` progenitors at **`Rare F1 = 0.902`** (vs. `0.347` tuned Leiden; `0.993` Triage AUROC) and leads `Zhengmix8eq` (`0.826–0.880` Triage AUROC). Downstream of `Harmony` on 4-donor human pancreas (`N = 8,569`, 14 types), `Harmony + CLARIS` achieves **`ARI = 0.931`**, **`Macro-F1 = 0.854`**, and **2.5× higher `< 1%` Rare F1 (`0.664` vs. `0.265`)** with textbook native-gene gates (`INS`, `SST`, `PPY`, `TPSAB1`). Across 15 pre-registered biomedical cohorts, blind `SWS` Auto-$K$ achieves statistically significant Friedman ARI superiority ($p = 0.041$) while cutting `|ΔK|` error up to 2×, and we characterize explicit low-$D$ tabular boundaries and confounder detection (`HCV`, `0.970` Triage AUROC).

---

## 1. Introduction

Unsupervised discovery sits at the center of quantitative biology and translational medicine: resolving `< 1%` rare immune states in single-cell transcriptomics, stratifying human tumors from bulk RNA-seq, separating overlapping dermatoses from histopathology scores, triaging borderline fine-needle aspirates, and mapping signaling perturbations in proteomics. Moving from exploratory low-dimensional plots to falsifiable biological or clinical hypotheses exposes five recurring methodological gaps:

1. **Global PCA Compression of Rare Subtypes**: Prevailing single-cell and omics workflows (`Seurat`, Satija et al., 2015; `Scanpy`, Wolf et al., 2018) project high-dimensional matrices through global PCA before constructing a single-metric $k$NN / Shared Nearest Neighbor (SNN) graph and maximizing modularity via Leiden (Traag et al., 2019). Because global PCA orders axes by total population variance, rare subpopulations ($\pi_r \ll 1$) whose between-group variance falls below dominant lineage or technical axes are attenuated before graph construction begins.
2. **Resolution Sensitivity & Lack of Principled Auto-$K$**: Modularity maximization provides no intrinsic cluster-count estimator: default `resolution = 1.0` routinely over-fragments clinical tables (splitting a 2-class breast cytology cohort into 6 clusters and a 3-state fetal monitoring cohort into 12), whereas manual resolution tuning lacks an objective stopping criterion. Conversely, pruning clusters solely via supervised out-of-fold (`OOF`) classification tests *feature separability* rather than *density separation*, retaining arbitrary splits across continuous clouds.
3. **Absence of Sample-Level Unsupervised Reliability**: Biological cohorts interleave discrete cell types or disease entities (e.g., megakaryocytes/platelets, lichen planus) with continuous developmental or diagnostic transitions (e.g., naive-to-memory T-cell differentiation, seborrheic dermatitis vs. pityriasis rosea). Single-pass hard partitions offer clinicians no label-free confidence metric separating high-confidence core samples from ambiguous boundary cases.
4. **Consensus Memory Scaling & Runtime Portability**: Resampling-based consensus clustering (Monti et al., 2003; Fred & Jain, 2005) mitigates single-seed and single-metric variance, yet dense $N \times N$ co-association matrices require $26.82\text{ GiB}$ at $N = 60\text{K}$ and $\approx 3.2\text{ PB}$ at $N = 20\text{M}$. Simultaneously, modern nonlinear embedders such as PaCMAP (Wang et al., 2021) and PHATE (Moon et al., 2019) typically rely on Python/`reticulate` bridges that hinder self-contained R/Bioconductor deployment.
5. **Univariate Marker Lists vs. Auditable Decision Gates**: One-vs-rest Wilcoxon marker rankings list dozens of correlated features without interaction structure. Designing flow-cytometry panels, targeted qPCR assays, or clinical pathology checklists instead requires **contrastive sibling attributions** (isolating what separates a cluster from its nearest rival) and **cliff-audited IF-THEN rules** in native measurement units—which simultaneously guard against silent preprocessing artifacts.

### 1.1 Summary of Contributions

**CLARIS** (**C**onsensus **L**inear-memory **A**uto-$K$, **R**ule **I**nduction, and **S**tability triage) addresses all five gaps within a self-contained, zero-Python R/C++17 package (`claris v0.3.1`, including native `Seurat` and `SingleCellExperiment` adapters):
- **Theoretical & Algorithmic Contributions**: (i) PCA-free direct $d = \lceil \log_2(D) \rceil$ multi-metric manifold projection; (ii) an algebraic equivalence proof (Proposition 1) showing that $O(N \cdot B \cdot c)$ MCA consensus encoding induces an inverse-prevalence weighted co-association kernel with exact missingness orthogonality; (iii) an exact $O(N \cdot B \cdot K)$ leave-one-out bootstrap stability and rival-margin identity (Proposition 2); (iv) **Stability-Weighted Silhouette (`SWS`) Auto-$K$**, a parameter-free criterion coupling embedding compactness with scale-invariant LOO stability; (v) zero-Python C++17 implementations of arbitrary-$d$ PaCMAP, positive semi-definite Self-Tuning Lazy Diffusion Maps, decoupled Stage-1/Stage-2 cutters, and an inductive NN-Descent + $O(\log N)$ LCA barrier index; and (vi) cliff-audited IF-THEN rule induction with exact 1D Fisher categorical subset partitioning (Fisher, 1958).
- **Evaluation Protocol & Empirical Scope**: We adopt a rank- and regret-based cross-modality evaluation protocol (Section 3.1; Demšar, 2006; Vinh et al., 2010; Gagolewski, 2022) overcoming the statistical pitfalls of averaging ARI across heterogeneous cohorts, benchmark both **Fixed-$K$** and **Blind Unknown-$K$** discovery across **six biomedical modalities**, validate unsupervised error-triage AUROC, and characterize an explicit negative boundary (`Cardiotocography`) where intrinsic manifold density is orthogonal to clinical risk grading.

---

## 2. Mathematical Framework & Architecture

```mermaid
flowchart TD
    A["Biological Matrix X (Dense, Mixed, or Sparse dgCMatrix, N x D)"] --> B["Bootstrap Subsampling (B runs, fraction rho)"]
    B --> C["Zero-Python Multi-Metric Manifold Embedder (UMAP / C++ PaCMAP / Lazy Diffusion / Hybrid), d = ceil(log2(D))"]
    C --> D["Pluggable Stage-1 Cutter (Genie / Lumbermark / HDBSCAN / Leiden + Optional Frontier Zoom)"]
    D --> E["Ensemble Table T (N x B, missing for unsampled)"]
    E --> F["O(N*B*c) Consensus Encoding (MCA Chi-Sq / One-Hot TSSS / Sparse-kNN)"]
    F --> G["Consensus Embedding in ceil(log2(D_ens)) + MST Dendrogram"]
    G --> H["Parameter-Free SWS Auto-K Selection (estimate_k = TRUE) or Fixed-K Cut"]
    H --> I["Replicate-Safe, Temp-Calibrated OOF XGBoost Pruning (oof_refine)"]
    E --> J["Exact O(N*B*K) LOO Stability, Margin & Rival Identification"]
    I --> J
    I --> K["Global & Contrastive Sibling TreeSHAP + Cliff-Audited IF-THEN Rules"]
    I --> L["C++17 Inductive Manifold Bridge (NN-Descent + O(log N) LCA Barriers)"]
```

#### Notation Summary
| Symbol | Meaning |
| :--- | :--- |
| $N, D$ | Number of observations (rows) and input features (columns) in $X \in \mathbb{R}^{N \times D}$ |
| $d$ | Direct manifold embedding dimension, $d = \max(2, \lceil \log_2(\max(2, D)) \rceil)$ |
| $B, \rho, k_0$ | Number of bootstrap ensemble iterations (`iter`), without-replacement subsample fraction (default $\rho = 0.68$), and baseline $k$NN neighborhood size (`n_neighbors`, default $k_0 = 15$) |
| $\mathcal{O}_t, c_t$ (or $c$) | Index set of observations sampled in iteration $t \in \{1, \dots, B\}$ and number of Stage-1 clusters produced in run $t$, indexed by $\ell \in \{1, \dots, c_t\}$ ($c_t \approx K$ in Fixed-$K$, or up to $k_{\max}$ in Auto-$K$) |
| $K, k_{\max}, \hat{y}_i$ | Final number of Stage-2 consensus clusters ($K$, indexed by $k \in \{1, \dots, K\}$), blind Auto-$K$ search ceiling ($k_{\max}$), and observation $i$'s final consensus cluster assignment $\hat{y}_i \in \{1, \dots, K\}$ |
| $T, Z$ | $N \times B$ bootstrap label table (`"missing"` for $i \notin \mathcal{O}_t$) and $N \times (\sum_{t=1}^B c_t)$ MCA-encoded consensus matrix |
| $p_{t,\ell}$ | Empirical prevalence of bootstrap cluster $\ell$ within clean sampled subset $\mathcal{O}_t^{\text{clean}} = \{i \in \mathcal{O}_t : T_{it} \neq \text{"Noise"}\}$ |
| $s_i, r_i, m_i, \tilde{m}_i$ | Per-observation exact LOO stability $s_i$, strongest rival affinity $r_i$, raw margin $m_i = s_i - r_i$, and normalized margin $\tilde{m}_i = (s_i - r_i)/\max(\varepsilon, s_i + r_i)$ ($\varepsilon = 10^{-8}$) |
| $n_{\min}, \alpha_{\min}$ | Minimum absolute cluster size floor ($n_{\min}$) and minimum prevalence fraction ($\alpha_{\min}$, `min_cluster_frac`, default `0.05`) enforced on candidate `SWS` Auto-$K$ cuts |

### 2.1 Why Direct $d = \lceil \log_2(D) \rceil$ Projection Outperforms Global PCA for Rare Subtypes

Consider a biological cohort $X \in \mathbb{R}^{N \times D}$ comprising major populations with covariance $\Sigma_{\text{major}}$ and a rare biological subtype of prevalence $\pi_r = n_r / N \ll 1$ shifted by $\delta_r = \mu_{\text{rare}} - \mu_{\text{major}} \in \mathbb{R}^D$ from the major-population mean. Its between-group contribution to the global covariance $\Sigma = (1 - \pi_r)\Sigma_{\text{major}} + \pi_r\Sigma_{\text{rare}} + \pi_r (1 - \pi_r)\,\delta_r \delta_r^\top + \Sigma_{\text{noise}}$ scales linearly in $\pi_r$. Consequently, when $\delta_r$ is orthogonal to the top-$m$ eigenvectors of $\Sigma_{\text{major}} + \Sigma_{\text{noise}}$, global linear PCA keeping the top $m$ principal components discards the rare subtype's discriminant direction whenever:

$$\pi_r (1 - \pi_r)\, \|\delta_r\|_2^2 \;<\; \lambda_{m+1}(\Sigma_{\text{major}} + \Sigma_{\text{noise}})$$

For a `0.7%` platelet population ($\pi_r = 0.007$) in high-dimensional scRNA-seq, even a strong marker shift can fall below technical or major-lineage eigenvalues. By contrast, a local $k_{\text{nn}}$-nearest-neighbor ($k$NN) graph computed directly in the original (or locally scaled) feature space preserves the rare subtype as a connected local clique whenever $n_r = \pi_r N \gtrsim k_{\text{nn}}$, independently of $\Sigma_{\text{major}}$.

Rather than compressing into 2D/3D (which forces topological self-intersections when $K$ is moderate or large) or retaining $50\text{D}$ (where spatial-tree MST indexing degrades toward $O(N^2)$), CLARIS projects directly inside each nonlinear embedder into:

$$d = \max\!\left(2,\; \left\lceil \log_2(\max(2, D)) \right\rceil\right)$$

This logarithmic rule satisfies two geometric constraints simultaneously:
- **Combinatorial separation capacity**: An ambient space of dimension $d = \lceil \log_2(D) \rceil$ provides $2^d \ge D$ orthants (`11D` for $2{,}004$ HVGs, `7D` for 77 proteins, `6D` for 34 dermatology features), preventing the 2D/3D crowding problem while remaining compact.
- **Near-linear spatial-tree MST complexity**: Exact Euclidean Dual-Tree Boruvka MST construction (`deadwood::mst`, Gagolewski, 2026b; `genieclust`, Gagolewski, 2021) relies on spatial partitioning trees ($k$-d / cover trees) and executes in $O(\kappa(d)\, N \log N)$. Spatial-tree pruning remains efficient in low-to-moderate dimensions ($d \le 12$, which covers all tabular and HVG-selected datasets up to $D \le 2^{12} = 4{,}096$), avoiding the curse-of-dimensionality collapse toward $O(N^2)$ pairwise scanning observed in $50\text{D}$ spaces such as `PCA(50)`.

#### Multi-Metric Tensor Ensembling & TSSS Geometry
In each bootstrap iteration $t = 1, \dots, B$, CLARIS draws a without-replacement subsample $\mathcal{O}_t \subset \{1, \dots, N\}$ of size $\lfloor \rho N \rfloor$ (default $\rho = 0.68$), randomizes neighborhood size $k_t \sim \max(5, \text{Poisson}(k_0))$ around baseline $k$NN degree $k_0$ (`n_neighbors`, default $k_0 = 15$, adaptively capped at $\min(k_0, \text{round}(0.8\sqrt{|\mathcal{O}_t|}))$ on small subsamples), optionally subsamples features (`col_subsample`), and samples a dissimilarity metric $\operatorname{dist}_t \in \{\ell_2, \ell_1, \text{cosine}, \text{TSSS}\}$. Here **Triangle Area Similarity–Sector Area Similarity (TSSS)** combines angular and radial discrepancies:

$$\text{TS}(x, y) = \frac{1}{2}\|x\|_2 \|y\|_2 \sin(\theta_{xy} + 10^\circ), \qquad \text{SS}(x, y) = \pi \bigl(\|x - y\|_2 + \bigl|\,\|x\|_2 - \|y\|_2\,\bigr|\bigr)^2 \frac{\theta_{xy} + 10^\circ}{360^\circ}$$

$$\text{TSSS}(x, y) = \text{TS}(x, y) \cdot \text{SS}(x, y)$$

where $\theta_{xy} \in [0^\circ, 90^\circ]$ is the angle in degrees between non-negative vectors $x, y \in \mathbb{R}_{\ge 0}^D$, and the $+10^\circ$ offset (Heidarian & Dinneen, 2016) prevents collinear vectors ($\theta_{xy} = 0^\circ$) with distinct magnitudes from collapsing $\sin(\theta_{xy})$—and hence $\text{TSSS}$—to zero. Because $\sin(\theta_{xy} + 10^\circ)$ vanishes at $\theta_{xy} = 170^\circ$ and turns negative for anti-parallel signed vectors ($\theta_{xy} > 170^\circ$), CLARIS automatically restricts `"tsss"` to strictly non-negative inputs (sparse scRNA-seq counts, raw log-expression matrices, pixel arrays, and one-hot consensus encodings, where $\theta_{xy} + 10^\circ \in [10^\circ, 100^\circ]$ guarantees $\sin(\theta_{xy} + 10^\circ) \ge 0.173 > 0$) and samples from $\{\ell_2, \ell_1, \text{cosine}\}$ whenever centered scaling introduces negative coordinates. Averaging clusterings induced by this metric pool acts as a variance-reducing ensemble over local geometries: cosine ignores library-size scaling, $\ell_1$ resists heavy-tailed assay outliers, $\ell_2$ preserves isotropic Euclidean basins, and TSSS jointly penalizes magnitude and angular drift on non-negative data.

#### Mixed-Unit Robust Scaling & Span-Heterogeneity Guard
Inside dense embeddings, CLARIS provides robust median/IQR scaling with leverage clamping ($[-6, 6]$), smooth monotone signed-log / algebraic soft-clip scaling (`z_soft`, which standardizes $z_0 = (x - c)/s$, applies $\text{sign}(z_0)\log(1 + |z_0|)$ and re-standardizes to $z_1$ whenever $|\text{skew}(z_0)| > 1.5$ and $n_{\text{unique}} > 16$, and bounds extreme leverage via the algebraic soft-clip $z_1 / \sqrt{1 + (z_1/8)^2}$), and squared Sarle bimodality weighting $b_j = (\text{skew}_j^2 + 1) / \text{kurt}_j$. For genuinely homogeneous sparse matrices (such as pixel intensities in $[0, 255]$ where many border pixels have $\text{IQR} = 0$), a global-scale guard prevents $1/\text{sd}$ noise blow-up—strictly requiring **all** column spans to be homogeneous:

$$\frac{\max_j \text{span}(X_{\cdot, j})}{\text{median}_j \text{span}(X_{\cdot, j})} \le 10.0$$

Using $\max_j$ rather than a high quantile is critical in mixed clinical tables: as demonstrated empirically on Dermatology (Section 3.4), a single continuous feature (`age` in $[0, 75]$) paired with 33 ordinal biopsy scores in $[0, 3]$ yields $\max / \text{median} = 25.0 > 10.0$ (correctly triggering per-column scaling), whereas a 95th-percentile check would miss `age` and allow it to dominate distances by $> 200\times$.

### 2.2 Zero-Python Embedder Modularity (Unified Graph-Objective Formulation)

CLARIS dispatches manifold projection through S3 generics with **zero Python or `reticulate` dependencies**, supporting dense matrices and native sparse `Matrix::dgCMatrix` to produce an embedding matrix $Y \in \mathbb{R}^{N \times d}$ with row coordinates $y_i \in \mathbb{R}^d$:

1. **Stochastic UMAP (`uwot::umap2`, McInnes et al., 2018)**: Minimizes the fuzzy simplicial-set cross-entropy:
   $$\mathcal{L}_{\text{UMAP}}(Y) = \sum_{i \neq j} \left[w_{ij}\log\frac{w_{ij}}{q_{ij}} + (1 - w_{ij})\log\frac{1 - w_{ij}}{1 - q_{ij}}\right]$$
   where $w_{ij} \in [0, 1]$ is the symmetrized high-dimensional fuzzy $k$NN affinity (via NN-Descent; Dong et al., 2011) and $q_{ij} = (1 + a\|y_i - y_j\|_2^{2b})^{-1}$ is the low-dimensional Cauchy-like affinity, with randomized neighborhood size $k_t$, `min_dist`, and dissimilarity `metric` across bootstrap replicates.
2. **Pure-C++ Arbitrary-$d$ PaCMAP (C++17 + `rnndescent`)**: Implements PaCMAP (Wang et al., 2021) directly in C++17 for arbitrary $d = \lceil \log_2(D) \rceil$. Given multi-metric $k$NN distances $\delta_{ij} = \operatorname{dist}(x_i, x_j)$ from `rnndescent` and local scales $\sigma_i = \frac{1}{3}\sum_{m=4}^{6} \operatorname{dist}(x_i, x_{i,(m)})$ (mean distance to the 4th–6th nearest neighbors $x_{i,(m)}$ of $x_i$), it builds three index pair sets: **Near** pairs $\mathcal{N}$ (top locally scaled neighbors minimizing $\hat{\delta}_{ij}^2 = \delta_{ij}^2 / (\sigma_i \sigma_j)$), **Mid-Near** pairs $\mathcal{M}$ (2nd-closest of 6 random candidates per slot to anchor global topology), and **Further** pairs $\mathcal{F}$ (random non-neighbor pairs supplying repulsion). A 3-phase C++ Adam optimizer minimizes:
   $$\mathcal{L}_{\text{PaCMAP}}(Y) = w_{\text{NB}}\!\sum_{(i,j)\in\mathcal{N}} \frac{\tilde{d}_{ij}}{10 + \tilde{d}_{ij}} + w_{\text{MN}}\!\sum_{(i,j)\in\mathcal{M}} \frac{\tilde{d}_{ij}}{10000 + \tilde{d}_{ij}} + w_{\text{FP}}\!\sum_{(i,j)\in\mathcal{F}} \frac{1}{1 + \tilde{d}_{ij}}, \qquad \tilde{d}_{ij} = 1 + \|y_i - y_j\|_2^2$$
   where $\tilde{d}_{ij}$ is the smoothed squared Euclidean distance in the $d$-dimensional embedding $Y$, and $(w_{\text{NB}}, w_{\text{MN}}, w_{\text{FP}})$ are the phase-scheduled weights for Near, Mid-Near, and Further pairs: Phase 1 fixes $(w_{\text{NB}}, w_{\text{FP}}) = (2, 1)$ while linearly annealing $w_{\text{MN}}: 1000 \to 3$ to establish global layout, Phase 2 sets $(3, 3, 1)$ for mid-scale structure, and Phase 3 sets $(1, 0, 1)$ for sharp local separation.
3. **Self-Tuning Lazy Diffusion Maps (`diffusion_embed` via `rnndescent` + `RSpectra`)**: Constructs a sparse self-tuning Gaussian affinity $K_{ij} = \exp(-\delta_{ij}^2 / (\sigma_i \sigma_j))$ (Zelnik-Manor & Perona, 2004) with diagonal degree matrix $D_{\text{deg}} = \operatorname{diag}(\deg_1, \dots, \deg_N)$ where $\deg_i = \sum_j K_{ij}$, and forms the **lazy symmetric diffusion operator**:
   $$S_{\text{lazy}} = \frac{1}{2}\!\left(I + D_{\text{deg}}^{-1/2} K D_{\text{deg}}^{-1/2}\right)$$
   **Spectral Remark**: Because $D_{\text{deg}}^{-1/2} K D_{\text{deg}}^{-1/2}$ is symmetric with spectrum in $[-1, 1]$, $S_{\text{lazy}}$ is strictly **positive semi-definite** with eigenvalues $0 \le \lambda_N \le \dots \le \lambda_1 = 1$ and unit-norm eigenvectors $u_1, \dots, u_N$. Laziness eliminates negative-eigenvalue oscillations and Lanczos stagnation on disconnected graphs; defining the degree-normalized eigenfunctions $\phi_m(i) = \deg_i^{-1/2} u_{m,i}$, the top $d$ non-trivial diffusion coordinates $\psi_m(i) = \lambda_m^{t_{\text{diff}}} \phi_m(i)$ ($m = 2, \dots, d+1$, with diffusion time $t_{\text{diff}} \sim \text{Uniform}(1.0, 2.0)$ across randomized bootstrap replicates, computed via `RSpectra::eigs_sym` with a single global RMS scalar rather than per-column SD normalization so all $\lambda_m^{t_{\text{diff}}}$ mode ratios are preserved) embed the *rank-$d$ truncated* multi-scale diffusion distance (Coifman & Lafon, 2006) up to a global scalar factor:
   $$\mathcal{D}_{t_{\text{diff}}}^2(i, j) \approx \sum_{m=2}^{d+1} \lambda_m^{2t_{\text{diff}}}\bigl(\phi_m(i) - \phi_m(j)\bigr)^2 = \sum_{m=2}^{d+1} \bigl(\psi_m(i) - \psi_m(j)\bigr)^2$$
4. **Hybrid Multi-Embedder Consensus (`embedder = "hybrid"`)**: Randomly draws from `{"umap", "pacmap", "diffusion"}` across bootstrap runs $t = 1, \dots, B$, fusing UMAP's sharp local separation, PaCMAP's global anchoring, and Diffusion Maps' trajectory smoothness within a single consensus table.

### 2.3 Linear-Memory $O(N \cdot B \cdot c)$ Consensus & Rare-Subtype Reweighting

Instead of materializing an $N \times N$ co-association matrix $A$, CLARIS stores bootstrap labels in an $N \times B$ table $T$ (with `"missing"` for unsampled rows $i \notin \mathcal{O}_t$) and constructs an $N \times (\sum_{t=1}^B c_t)$ encoded matrix $Z$ ($c_t \approx K$). Under **Multiple Correspondence Analysis (`encode_ensemble_mca`)**, let $\mathcal{O}_t^{\text{clean}} = \{i \in \mathcal{O}_t : T_{it} \neq \text{"Noise"}\}$ denote the non-noise sampled subset in iteration $t$. For each observed cluster label $\ell \in \{1, \dots, c_t\}$ with empirical prevalence $p_{t,\ell} = |\{i \in \mathcal{O}_t^{\text{clean}} : T_{it} = \ell\}| / |\mathcal{O}_t^{\text{clean}}|$ (satisfying $\sum_{\ell=1}^{c_t} p_{t,\ell} = 1$), the entry $Z_{i,(t,\ell)}$ is:

$$Z_{i,(t,\ell)} = \begin{cases} \dfrac{1 - p_{t,\ell}}{\sqrt{p_{t,\ell} + \epsilon}}, & i \in \mathcal{O}_t^{\text{clean}} \text{ and } T_{it} = \ell, \\[8pt] \dfrac{-p_{t,\ell}}{\sqrt{p_{t,\ell} + \epsilon}}, & i \in \mathcal{O}_t^{\text{clean}} \text{ and } T_{it} \neq \ell, \\[8pt] 0, & i \notin \mathcal{O}_t^{\text{clean}} \text{ (unsampled or Noise)}, \end{cases} \qquad (\epsilon = 0.01)$$

**Proposition 1 (Inverse-Prevalence Co-Association & Missingness Orthogonality).** *For any two observations $i, j \in \{1, \dots, N\}$, the inner product of their MCA-encoded consensus rows equals a centered, inverse-prevalence weighted co-association kernel over their jointly assigned non-noise iterations $\mathcal{O}_{ij} = \{t : i, j \in \mathcal{O}_t^{\text{clean}}\}$:*

$$\langle Z_{i,\cdot},\, Z_{j,\cdot} \rangle \;=\; \sum_{t \in \mathcal{O}_{ij}} \left[\frac{\mathbb{I}(T_{it} = T_{jt})}{p_{t, T_{it}} + \epsilon} - 1 + O\!\left(\frac{\epsilon}{\min_\ell p_{t,\ell}}\right)\right]$$

*Proof.* In any iteration $t \notin \mathcal{O}_{ij}$, at least one of $Z_{i,(t,\cdot)}$ or $Z_{j,(t,\cdot)}$ is identically zero, contributing $0$ to the inner product (exact **missingness orthogonality**, eliminating spurious attraction among unsampled or `"Noise"` rows). For $t \in \mathcal{O}_{ij}$, let $a = T_{it}$ and $b = T_{jt}$. Using $\sum_{\ell=1}^{c_t} p_{t,\ell} = 1$, expanding $(p_{t,\ell} + \epsilon)^{-1} = p_{t,\ell}^{-1}(1 + O(\epsilon / \min_\ell p_{t,\ell}))$ as $\epsilon \to 0^+$ yields:
$$\begin{aligned}
\sum_{\ell=1}^{c_t} Z_{i,(t,\ell)} Z_{j,(t,\ell)} &= \sum_{\ell=1}^{c_t} \frac{(\mathbb{I}(\ell=a) - p_{t,\ell})(\mathbb{I}(\ell=b) - p_{t,\ell})}{p_{t,\ell} + \epsilon} \\
&= \frac{\mathbb{I}(a = b)}{p_{t,a} + \epsilon} - \frac{p_{t,a}}{p_{t,a} + \epsilon} - \frac{p_{t,b}}{p_{t,b} + \epsilon} + \sum_{\ell=1}^{c_t} \frac{p_{t,\ell}^2}{p_{t,\ell} + \epsilon} = \frac{\mathbb{I}(a = b)}{p_{t,a} + \epsilon} - 1 + O\!\left(\frac{\epsilon}{\min_\ell p_{t,\ell}}\right). \quad \square
\end{aligned}$$

Proposition 1 explains two key empirical properties: (1) storage drops from $O(N^2)$ to $O(N \cdot B \cdot c)$ (e.g., $31.29\text{ GiB}$ vs. $3.2\text{ PB}$ at $N = 20\text{M}$), and (2) co-clustering inside a rare replicate cluster ($p_\ell = 0.01$, such as Platelets or Dendritic Cells) receives weight $1 / (p_\ell + \epsilon) = 1 / (0.01 + 0.01) = 50\times$ (capped at $1 / \epsilon = 100\times$ as $p_\ell \to 0^+$) rather than uniform unit weight, preventing rare lineages from being drowned out during consensus embedding.

### 2.4 Pluggable Stage-1 Cutters (`Genie`, `Lumbermark`, `HDBSCAN`, `Leiden`) & C++17 LCA Barriers

On both bootstrap embeddings and the final consensus embedding, CLARIS's default MST path constructs a mutual-reachability minimum spanning tree using $M$-th nearest-neighbor core distance $\text{core}_M(i)$ (default $M = 2$ in multi-embedder consensus and adaptive $M = \min(5, \max(2, \text{round}(\log_2 n)))$ in standalone UMAP consensus; Gagolewski, 2026b):

$$d_{\text{mreach}}(i, j) = \max\!\bigl(\text{core}_M(i),\; \text{core}_M(j),\; \|y_i - y_j\|_2\bigr)$$

which pushes low-density bridge noise apart before MST construction. Because CLARIS decouples **Stage-1 bootstrap replicate partitioning** from **Stage-2 consensus resolution** (Section 2.3 & 2.6), `claris()` supports four modular, zero-Python cutters spanning MST, density, and graph-modularity paradigms:
- **Gini-Constrained Single Linkage (`cutter = "genie"`, default; `genieclust`, Gagolewski, 2021)**: At each merge step, greedily merges the shortest MST edge unless the active cluster-size Gini index exceeds threshold $g \in (0, 1]$:
  $$G(s_1, \dots, s_m) = \frac{\sum_{a < b} |s_a - s_b|}{(m - 1)\sum_{a=1}^m s_a} \le g$$
  When violated, `Genie` merges the smallest cluster with its nearest neighbor—preventing single-linkage chaining while maintaining balanced macro partitions in near-$O(N \log N)$ time.
- **Divisive Minimum-Edge Cutting (`cutter = "lumbermark"`, opt-in; Gagolewski, 2026a)**: Removes the longest MST edges subject only to a minimum cluster size floor, preserving `< 1%` minority pockets (such as Platelets in PBMC 3k or 20:1 imbalanced benchmarks) that Gini regularization would prematurely absorb.
- **Stage-1 Density Clustering (`cutter = "hdbscan"`, opt-in; `dbscan`, Campello et al., 2013; Hahsler et al., 2019)**: Runs HDBSCAN on each low-dimensional ($d = \lceil \log_2(D) \rceil$) bootstrap manifold embedding with randomized `minPts` around `min_pts = 8`, letting each replicate discover its intrinsic density modes without fixing $K$. Crucially, HDBSCAN's noise assignments (`0` $\to$ `"Noise"`) feed directly into **Proposition 1 (missingness orthogonality)**—mapping ambiguous boundary/bridge points to the zero vector in MCA rather than corrupting cluster centroids—while Stage-2 consensus (`Genie` / `SWS Auto-K`) resolves the final partition cleanly. Note that `dbscan 1.3.1` executes mutual-reachability Prim's MST in $O(N)$ RAM (avoiding dense `dist()` OOM) but $O(N^2)$ time, making it ideal for $N \le 10{,}000$.
- **Stage-1 SNN Modularity (`cutter = "leiden"`, opt-in; `rnndescent` + `igraph`, Traag et al., 2019)**: Builds an $O(N \cdot k_{\text{nn}})$ Jaccard SNN graph on each $d$-dimensional replicate embedding and runs Leiden with randomized resolution `res ~ U(0.5, 1.5)` across bootstrap iterations (eliminating single-resolution tuning), pairing linear time/memory scaling with Stage-2 consensus resolution (`consensus_cutter = "genie"` for balanced dense tables or `"lumbermark"` for `< 1%` rare sparse lineages).

**Single-Pass (`CLARIS-Flat`) vs. Recursive Frontier Zooming (`CLARIS-Zoom`)**: By default (`recurse = FALSE`, denoted **`CLARIS-Flat`**), each bootstrap iteration embeds all sampled observations once and cuts directly—the mode used throughout Sections 3.2–3.5. When global manifold geometry compresses fine nested microstructure (or extreme 20:1 density imbalance and heavy nuisance features dominate global distances), enabling **`recurse = TRUE`** (**`CLARIS-Zoom`**) runs a breadth-first frontier queue inside each bootstrap iteration: it isolates one candidate cluster at a time, recomputes fresh local robust scaling and a dedicated $d$-dimensional manifold embedding on that subset alone, and accepts a child split only if the embedding gap ratio confirms a genuine geometric separation (evaluated in Appendices A.2, A.4, and A.5).

For out-of-sample deployment (`predict(fit, newdata)`), CLARIS's C++17 inductive manifold bridge constructs a serialization-safe deterministic mixed-type NN-Descent CSR graph (`claris_manifold_index`, storing `core_dist_ref`, dendrogram `merge_left`/`merge_right`/`merge_weight`, and precomputed inter-cluster `cluster_barriers`) and uses a binary-lifting **Lowest Common Ancestor (LCA)** table over the $2N - 1$ Genie dendrogram nodes to return the Genie merge-step barrier height joining $u, v$ in $O(\log N)$ time—reducing to the exact single-linkage minimax barrier $B(u, v) = \min_{\text{path } P: u \leadsto v} \max_{e \in P} w(e)$ when $g = 1$—while projecting unseen queries inductively with OOD core/bridge scores.

### 2.5 Exact $O(N \cdot B \cdot K)$ Per-Observation Bootstrap Stability & Transition Margin

Let $\hat{y}_1, \dots, \hat{y}_N \in \{1, \dots, K\}$ denote the **Stage-2 final consensus cluster assignments**, whereas $\ell = T_{it} \in \{1, \dots, c_t\} \cup \{\text{"Noise"}\}$ denotes observation $i$'s **Stage-1 bootstrap cluster label** in iteration $t$ (whose arbitrary integer ID need not align across runs or with $\{1, \dots, K\}$). For each iteration $t$ and each final consensus cluster $k \in \{1, \dots, K\}$, let $C_k^{(t)} = \{j \in \mathcal{O}_t : \hat{y}_j = k\}$ denote the sampled members of final cluster $k$ in run $t$, with total count $N_{t,k} = |C_k^{(t)}|$ and non-noise Stage-1 $\times$ Stage-2 contingency count $n_{t,\ell,k} = |\{j \in C_k^{(t)} : T_{jt} = \ell\}|$ for $\ell \neq \text{"Noise"}$ (with $n_{t,\text{"Noise"},k} \equiv 0$, so `"Noise"` observations under Stage-1 `HDBSCAN` are counted in $N_{t,k}$ and $\mathcal{T}_{i,k}$ with zero co-association and never match another `"Noise"` label). Because $n_{t,\ell,k}$ counts how many members of final cluster $k$ shared bootstrap bucket $\ell$ during run $t$ (never equating $\ell$ with $k$), it is completely invariant to label switching across bootstrap replicates.

**Proposition 2 (Exact Linear-Time Leave-One-Out Co-Association Identity).** *For any observation $i \in \mathcal{O}_t$ with Stage-1 bootstrap label $\ell = T_{it}$ and Stage-2 consensus assignment $\hat{y}_i \in \{1, \dots, K\}$, and any candidate final consensus cluster $k \in \{1, \dots, K\}$ with $|C_k^{(t)} \setminus \{i\}| > 0$, the exact leave-one-out average co-association between $i$ and final cluster $k$ in iteration $t$ satisfies:*

$$a_{i,k}(t) \;:=\; \frac{1}{|C_k^{(t)} \setminus \{i\}|} \sum_{j \in C_k^{(t)} \setminus \{i\}} \mathbb{I}\bigl(T_{it} = T_{jt} \land T_{it} \neq \text{"Noise"}\bigr) \;\equiv\; \begin{cases} \dfrac{n_{t,\ell,k} - \mathbb{I}(k = \hat{y}_i)}{N_{t,k} - \mathbb{I}(k = \hat{y}_i)}, & T_{it} \neq \text{"Noise"}, \\[8pt] 0, & T_{it} = \text{"Noise"}. \end{cases}$$

*Proof.* Both $k$ and $\hat{y}_i$ index the disjoint final consensus clusters $\{1, \dots, K\}$. If $T_{it} = \text{"Noise"}$, the indicator $\mathbb{I}(T_{it} = T_{jt} \land T_{it} \neq \text{"Noise"})$ vanishes identically for all $j$, giving $a_{i,k}(t) = 0$. Otherwise, when querying observation $i$'s **own** consensus cluster ($k = \hat{y}_i$), $i \in C_k^{(t)}$ was counted once in the denominator $N_{t,k}$ and—since $i$ trivially shares its own non-noise bootstrap label $\ell = T_{it}$ with itself—once in the numerator $n_{t,\ell,k}$; subtracting $\mathbb{I}(k = \hat{y}_i) = 1$ from top and bottom removes the trivial self-pair $(i, i)$ exactly. Conversely, when querying any **rival** consensus cluster ($k \neq \hat{y}_i$), $i \notin C_k^{(t)}$ was never counted in $n_{t,\ell,k}$ or $N_{t,k}$, so $\mathbb{I}(k = \hat{y}_i) = 0$ leaves $\frac{n_{t,\ell,k}}{N_{t,k}}$ unchanged. Evaluating across all $i = 1, \dots, N$, $t = 1, \dots, B$, and $k = 1, \dots, K$ requires $O(N \cdot B \cdot K)$ operations and $O(B \cdot K \cdot c_{\max})$ scratch space instead of $O(N^2 \cdot B)$. $\square$

Averaging $a_{i,k}(t)$ over valid iterations $\mathcal{T}_{i,k} = \{t : i \in \mathcal{O}_t,\, N_{t,k} - \mathbb{I}(k = \hat{y}_i) > 0\}$ gives per-observation **stability** $s_i = \bar{a}_{i, \hat{y}_i} \in [0, 1]$, **strongest rival** $r_i^* = \arg\max_{k \neq \hat{y}_i} \bar{a}_{i, k}$ with rival affinity $r_i = \bar{a}_{i, r_i^*}$, **raw margin** $m_i = s_i - r_i \in [-1, 1]$, and **scale-invariant normalized margin** (implemented as `max(1e-8, s_i + r_i)` in the denominator):

$$\tilde{m}_i = \frac{s_i - r_i}{\max(\varepsilon,\, s_i + r_i)} \in [-1, 1] \qquad (\varepsilon = 10^{-8})$$

Empirically, Proposition 2 matches brute-force $O(N^2 \cdot B)$ leave-one-out co-association to machine epsilon ($2.22 \times 10^{-16}$). Low margins ($m_i < 0.25$) automatically flag transitional cells or borderline clinical biopsies and identify the exact rival entity $r_i^*$ they bridge toward.

### 2.6 Parameter-Free Stability-Weighted Silhouette (`SWS`) Auto-$K$

Choosing the cluster count $K \in \{2, \dots, k_{\max}\}$ without ground truth faces a fundamental asymmetry:
- **Pure geometric criteria on UMAP embeddings over-split**: Because consensus UMAP (`min_dist = 0`) contracts local neighborhoods tightly, raw Silhouette $\overline{\text{Sil}}_{\text{emb}}(K)$ (Rousseeuw, 1987) frequently increases monotonically up to $k_{\max}$.
- **Pure normalized stability margin under-splits**: Merging two well-separated true modes into one macro-cluster ($K < K^*$) yields zero cross-cluster leakage ($r_i = 0 \implies \tilde{m}_i = 1$), always favoring $K = 2$.
- **Pure supervised OOF confusion (`refine_clusters_oof`) over-splits continuous clouds**: An XGBoost classifier can separate two arbitrary halves of a unimodal Gaussian or clinical cloud with $< 5\%$ OOF error, confusing feature separability with density separation.

To resolve all three failure modes without tunable penalty constants, CLARIS sweeps cuts $C^{(K)}$ for $K = 2, \dots, k_{\max}$ along the already-constructed consensus MST dendrogram—subject to a user-configurable minimum cluster prevalence floor $\min_k |C_k^{(K)}| \ge \max(n_{\min}, \lfloor \alpha_{\min} N \rfloor)$ (`min_cluster_frac` $\alpha_{\min}$, default `0.05` for macro-populations and lowerable to e.g. `0.005–0.025` for rare `< 5%` subtype discovery; Appendix A.4)—and maximizes the **Stability-Weighted Silhouette (`SWS`)**:

$$\text{SWS}(K) = \max\!\bigl(0,\; \overline{\text{Sil}}_{\text{emb}}(K)\bigr) \;\cdot\; \max\!\bigl(0,\; \overline{\tilde{m}}_{\text{LOO}}(K)\bigr) \;\in\; [0, 1], \qquad K^* = \arg\max_{K \in \mathcal{K}_{\text{valid}}} \text{SWS}(K)$$

Why $\text{SWS}(K)$ works:
1. **Scale invariance to replicate resolution**: Because bootstrap replicates are cut at $k_{\max} \ge K$, a true cluster $C_k$ may be sub-divided into $m$ pieces within each replicate ($s_i \approx 1/m$). Raw margin $s_i - r_i$ scales down by $1/m$, whereas normalized margin $\tilde{m}_i = (s_i - r_i)/\max(\varepsilon, s_i + r_i)$ remains $\approx 1$ whenever inter-cluster leakage $r_i \approx 0$—and collapses sharply the instant $K > K^*$ slices inside a coherent mode where bootstrap replicates straddle the artificial cut.
2. **Minimax balance**: Under-splitting ($K < K^*$) merges separated consensus blobs and depresses $\overline{\text{Sil}}_{\text{emb}}(K)$, while over-splitting ($K > K^*$) inflates cross-cut leakage and collapses $\overline{\tilde{m}}_{\text{LOO}}(K)$. Their dimensionless product peaks sharply at $K^*$ (illustrated empirically on bulk RNA-seq and cytology cohorts in **Figure 4A**).
3. **Linear-time scaling**: $\overline{\tilde{m}}_{\text{LOO}}(K)$ uses Proposition 2 in $O(N \cdot B \cdot K)$, and $\overline{\text{Sil}}_{\text{emb}}(K)$ computes exact pairwise silhouette for $N \le 1{,}500$ (or deterministic cluster-stratified $1{,}500$-row silhouette for larger $N$), adding $< 0.1\text{s}$ total with zero extra embeddings.

### 2.7 Explanatory Grounding: Calibrated OOF Pruning, Contrastive TreeSHAP & Cliff-Audited Rules

CLARIS grounds every partition in original biological units via three interlocking statistical modules:
1. **Replicate-Safe, Temperature-Calibrated OOF Refinement**: Uses C++17 entity-replicate detection to prevent technical-replicate leakage across CV folds, fits histogram XGBoost (`tree_method = "hist"`, Chen & Guestrin, 2016), applies Laplace-smoothed out-of-fold temperature scaling (minimizing negative log-likelihood on calibrated logits $\beta^* z_i$; Guo et al., 2017), and merges unexplainable splits whose symmetric confusion $C_{ab} = \frac{1}{2}(P(b \mid a) + P(a \mid b)) \ge \tau$ (`merge_threshold`: when `NULL` [default], sets $\tau = 0.12$ with pruning enabled under `estimate_k = TRUE` and disables forced merging below $K$ under `estimate_k = FALSE` so fixed-$K$ stops at the requested $K$; passing an explicit numeric $\tau \in (0, 1)$, e.g., `0.22`, opts into OOF pruning below $K$).
2. **Global & Contrastive Sibling TreeSHAP (`explain_clusters_shap`)**: Computes multi-class Global TreeSHAP drivers $\phi_j^{(k)}(x_i)$ satisfying exact Shapley additivity $\sum_j \phi_j^{(k)}(x_i) = f_k(x_i) - \mathbb{E}[f_k]$ (Lundberg et al., 2020), then trains binary classifiers between every nearest-neighbor cluster pair $(a, b)$ to extract **Contrastive Sibling TreeSHAP**—isolating the minimal nonlinear feature shifts distinguishing sister states (e.g., NK vs. cytotoxic CD8 T cells, or seborrheic dermatitis vs. pityriasis rosea).
3. **Cliff-Audited IF-THEN Biomarker Rule Induction (`extract_cluster_rules`)**: Fits a class-balanced depth-2 binary tree (`scale_pos_weight = n_neg / n_pos`) on original features—incorporating **exact 1D Fisher optimal categorical subset splits** (sorting nominal categories by empirical cluster rate and scanning exact contiguous subsets; Fisher, 1958) and densifying only top discriminative columns on `dgCMatrix`. Every primary numeric threshold $t^*$ is then audited out-of-fold (`audit_rule_cliff`) across 5 stratified folds by partitioning each side ($x < t^*$ and $x \ge t^*$) into a near band (closest $25\%$ of samples to $t^*$, clamped to $[3, 100]$) and a far band (remaining $75\%$), and comparing the empirical probability jump across the boundary against the average within-side drift:
   $$\Delta_{\text{local}} = \bigl|\bar{y}_{\text{right,near}} - \bar{y}_{\text{left,near}}\bigr|, \qquad \Delta_{\text{within}} = \frac{1}{2}\Bigl(\bigl|\bar{y}_{\text{left,near}} - \bar{y}_{\text{left,far}}\bigr| + \bigl|\bar{y}_{\text{right,near}} - \bar{y}_{\text{right,far}}\bigr|\Bigr)$$
   $$\text{cliff\_ratio} = \frac{\Delta_{\text{local}}}{\Delta_{\text{within}} + 0.05} \in [0, 20]$$
   A split is flagged `is_sharp_cliff = TRUE` only when OOF log-loss gain exceeds a Bonferroni floor in $\ge k_{\text{folds}} - 1$ folds, $\Delta_{\text{local}} \ge 0.25$, and `cliff_ratio >= 2.0` (reported alongside `Precision`, `Recall`, `F1`, `Support`, and `fold_support`), separating genuine biological switch-like gates (e.g., `TCGA` and `Dermatology`, `cliff_ratio = 3.89–18.00`) from arbitrary thresholds cut across smooth continuums (e.g., `Cardiotocography`, `cliff_ratio = 0.33–1.60`).

---

## 3. Biomedical & Clinical Evaluation

### 3.1 Benchmark Methodology: Why We Do Not Rely on Plain Mean ARI

A recurring methodological flaw in clustering benchmarks is summarizing heterogeneous datasets solely by arithmetic mean Adjusted Rand Index (ARI; Hubert & Arabie, 1985). As established by Demšar (2006), Vinh et al. (2010), and Gagolewski (2022):
1. **Incommensurability across $(N, K, \text{overlap})$**: A `+0.10` ARI gain on an overlapping 8-class proteomics cohort ($0.20 \to 0.30$) is not linearly comparable to `+0.10` on a crisp 2-class cytology cohort ($0.85 \to 0.95$).
2. **Quadratic pair-counting blindness to rare subtypes**: Because ARI counts pairs $\binom{n_{ij}}{2}$, a cluster of size $n_k$ contributes weight $\propto n_k^2$. Deleting a `0.7%` platelet population alters ARI by `< 0.005`.
3. **Inapplicability of geometric/harmonic means to ARI**: Because $\text{ARI} \in [-1, 1]$ regularly takes zero or negative values (worse than chance), geometric and harmonic means across datasets are mathematically undefined or collapse to zero.

Following Demšar (2006) and Vinh et al. (2010), we therefore evaluate every dataset with a complementary quartet—**ARI**, exact hypergeometric **AMI** (chance-corrected information-theoretic agreement), **1-to-1 Hungarian Macro-F1** (equal per-class harmonic mean of precision and recall under optimal bipartite assignment; Kuhn, 1955, directly correcting ARI's $n_k^2$ bias), and **Minority-Class F1**—plus **Unsupervised Margin Triage AUROC** (Section 3.4). Across datasets, we aggregate via **Mean Rank** (invariant to scale, $N$, $K$, and negative values; paired with Friedman $\chi^2$), **Median (IQR)**, and **Mean Gap-to-Best (Regret)** $\frac{1}{M}\sum_{d=1}^M (\max_m s_{d,m} - s_{d,\text{method}})$, reporting arithmetic mean only as a secondary reference.

All CLARIS benchmarks across Sections 3.2–3.5 and Appendix A were executed under `claris v0.3.1` (`R 4.6.2`, `uwot 0.2.5`, `rnndescent 0.3.0`, `RSpectra 0.16-2`, `deadwood 0.9.2`, `genieclust 1.3.0`, `lumbermark 0.9.1`, `igraph 2.3.4`, `dbscan 1.3.1`, `mclust 6.1.4`, `xgboost 3.2.1.1`) with strict zero-warning enforcement (`Total warnings: 0`). Because multi-threaded manifold SGD introduces modest run-to-run variance even under fixed seeds, Figures 1–4 and the interactive companion reports load the exact cached `claris v0.3.1` fits underlying Tables 3.2–3.5.

---

### 3.2 Single-Cell Transcriptomics: 10x Genomics PBMC 3k

Raw 10x Genomics PBMC 3k counts (`2,700 cells × 32,738 genes`, `97.41%` sparse; 10x Genomics, 2016) were filtered by standard QC (`200 <= n_genes <= 2500`, `pct_mt < 5%` $\to 2{,}638$ cells) and reduced via variance-stabilized log-Fano `select_hvg_sparse` to `2,004` highly variable genes (`98.35%` sparse `dgCMatrix`). Clustering quality was evaluated against canonical marker-gated masks across 8 immune lineages, including rare **Dendritic Cells (`FCER1A+ CST3+`, `1.29%`, $n=34$)** and **Platelets (`PPBP+ PF4+`, `0.72%`, $n=19$)**:

| Method (Direct Sparse `dgCMatrix`, `Total warnings: 0`) | `K_pred` | Mean F1 (8 lineages) | Rare Pop F1 (`Plt + DC`) | Platelet F1 (`0.72%`) | DC F1 (`1.29%`) | B-cell F1 | FCGR3A Mono | NK F1 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| PCA(30) + HDBSCAN (`minPts=10`, `44.5%` noise) | 2 | 0.3103 | 0.0424 | 0.0302 | 0.0546 | 0.3827 | 0.3628 | 0.2278 |
| PCA(30) + SNN + Leiden (`res=0.5`) | 6 | 0.6054 | 0.4718 | 0.1310 | **0.8125** | 0.8740 | 0.7409 | 0.4860 |
| **PCA(30) + SNN + Leiden (`res=1.0`)** | 9 | **0.7600** | **0.8062** | 0.8000 | **0.8125** | 0.8740 | 0.7688 | 0.8961 |
| CLARIS (Sparse `SWS` Auto-K: `Genie+` / `Stage1-HDBSCAN`) | 2 | 0.2730 / 0.2502 | 0.0525 / 0.0228 | 0.0145 / 0.0157 | 0.0905 / 0.0300 | 0.2509 / 0.2596 | 0.3528 / 0.3236 | 0.1408 / 0.1455 |
| CLARIS (Sparse `SWS` Auto-K: `Stage1-Leiden`) | 3 | 0.3698 | 0.0544 | 0.0182 | 0.0907 | 0.8842 | 0.3508 | 0.1665 |
| **CLARIS (Sparse Hybrid + `Stage1-Leiden` $\to$ `Lumbermark`, `K=9`)** | 9 | **0.7456** | **0.8062** | **0.8125** | 0.8000 | 0.8822 | **0.8133** | 0.9150 |
| CLARIS (Sparse Hybrid + `Stage1-Leiden` $\to$ `Lumbermark`, `K=10`) | 10 | 0.7323 | 0.7398 | 0.7429 | 0.7368 | 0.8832 | 0.8095 | 0.9150 |
| CLARIS (Sparse PaCMAP + `Lumbermark`, `K=9`) | 9 | 0.6920 | 0.7976 | **0.8125** | 0.7826 | **0.8900** | 0.3664 | 0.9156 |
| CLARIS (Sparse UMAP + `Lumbermark`, `K=9`) | 9 | 0.6830 | 0.7562 | **0.8125** | 0.7000 | 0.8832 | 0.3655 | **0.9221** |
| CLARIS (Sparse Diffusion + `Lumbermark`, `K=9`) | 9 | 0.6666 | 0.6716 | **0.8125** | 0.5306 | 0.8766 | 0.8076 | 0.6697 |
| CLARIS (Sparse UMAP + `Stage1-HDBSCAN` $\to$ `Lumbermark`, `K=9`) | 9 | 0.6643 | 0.7711 | **0.8125** | 0.7297 | 0.8808 | 0.3650 | 0.8896 |
| CLARIS (Sparse Hybrid + `Lumbermark`, `K=9`) | 9 | 0.6010 | 0.4142 | 0.0784 | 0.7500 | 0.8850 | 0.4375 | 0.9191 |

Decoupling Stage-1 replicate partitioning (`cutter`) from Stage-2 consensus cutting (`consensus_cutter`) delivers a clear synergistic gain on sparse scRNA-seq: **`Hybrid + Stage1-Leiden` $\to$ `Stage2-Lumbermark`** reaches **`Mean F1 = 0.7456` and `Rare Pop F1 = 0.8062` at `K = 9`** (and `Mean F1 = 0.7323` at `K = 10`), **tying tuned `Leiden (res = 1.0)` on combined Rare Pop F1 (`0.8062`) while beating it on `< 1%` Platelets (`0.8125` vs. `0.8000`), B cells (`0.8822` vs. `0.8740`), FCGR3A+ Monocytes (`0.8133` vs. `0.7688`), and NK cells (`0.9150` vs. `0.8961`)** in `13.4s` with strict $O(N \cdot k_{\text{nn}})$ Stage-1 memory scaling (and matching closely under Stage-2 `Genie` at `0.7454`). Likewise, **`PaCMAP + Lumbermark`** achieves `Rare Pop F1 = 0.7976` (`Plt = 0.8125`, `DC = 0.7826`, top `B = 0.8900`), **`UMAP + Stage1-HDBSCAN` $\to$ `Stage2-Lumbermark`** lifts standalone `PCA(30) + HDBSCAN` from `Mean F1 = 0.3103` (`Rare F1 = 0.0424`, `44.5%` noise) to **`0.6643`** (`Rare F1 = 0.7711`, `Plt = 0.8125`), and **`Diffusion + Lumbermark`** recovers Platelets (`0.8125`) and FCGR3A+ Monocytes (`0.8076`) in `6.4s`. Notably, under blind global **`SWS` Auto-$K$** at the default macro floor (`min_cluster_frac = 0.05`, $\lfloor 0.05 N \rfloor$), CLARIS converges to the top-level hematopoietic super-compartments (`K = 2` Lymphoid vs. Myeloid, or `K = 3` B / T+NK / Myeloid with `B F1 = 0.8842`), where global Silhouette and stability margin peak—confirming why `< 1%` sub-lineages inside nested immune hierarchies benefit from explicit $K$ (or a rare-population `min_cluster_frac`) with `consensus_cutter = "lumbermark"`.

#### Integrated Stability, Contrastive TreeSHAP & Cliff-Audited 1–2 Gene Gating Rules (`Hybrid + Stage1-Leiden` $\to$ `Stage2-Lumbermark`, `K = 10`)
| Cluster ($n$) | Dominant Lineage | Stability | Median Margin | `% Trans.` | Top Rival | Global SHAP Top-3 Genes | Induced 1–2 Gene Gating Rule | Rule Prec / Rec / F1 (Root `Cliff`) |
| :---: | :--- | :---: | :---: | :---: | :---: | :--- | :--- | :---: |
| **7** (`16`) | `Platelet_rare` (`0.61%`) | **0.8016** | **0.7657** | **0.0%** | 9 (`CD4_T`) | `RUFY1`, `S100A4`, `SDPR` | `SDPR >= 2.08 AND PF4 >= 3.29` | **`1.000 / 0.812 / 0.897`** (`1.28`) |
| **5** (`42`) | `DC_rare` (`1.59%`) | 0.6451 | **0.7236** | 19.0% | 4 (`CD14_Mono`) | `FCER1A`, `AIF1`, `HLA-DQA1` | `FCER1A >= 0.815 AND LYZ >= 1.7` | `0.825 / 0.786 / 0.805` (`1.66`) |
| **2** (`155`) | `NK_cell` | **0.7142** | **0.7041** | **1.9%** | 6 (`Cyto. CD8_T`) | `GNLY`, `GZMB`, `NKG7` | `GNLY >= 2.47 AND CD3D < 2.61` | **`0.818 / 0.955 / 0.881`** (`0.64`) |
| **10** (`145`) | `FCGR3A_Mono` | 0.6676 | **0.6503** | **0.0%** | 4 (`CD14_Mono`) | `LST1`, `AIF1`, `FCGR3A` | `LST1 >= 3.17 AND LYZ < 4.5` | `0.733 / 0.966 / 0.833` (`0.38`) |
| **6** (`122`) | `Cytotoxic CD8_T` | 0.6763 | **0.6134** | **9.8%** | 8 (`Eff. CD8_T`) | `GZMH`, `NKG7`, `CD3D` | `NKG7 >= 3.56 AND FCER1G < 2.38` | `0.563 / 0.951 / 0.707` (`4.51`, `TRUE`) |
| **1** (`342`) | `B_cell` | 0.5059 | **0.5255** | 12.6% | 9 (`CD4_T`) | `CD79A`, `MS4A1`, `CD79B` | `CD79A >= 1.69 AND HLA-DRA >= 2.39` | **`0.975 / 0.930 / 0.952`** (`2.75`, `TRUE`) |
| **3** (`129`) | `Naive CD8B+ T` | 0.5838 | **0.5225** | 10.1% | 9 (`CD4_T`) | `CD8B`, `S100A4`, `CCL5` | `CD8B >= 1.43 AND CCL5 < 1.75` | **`0.791 / 0.938 / 0.858`** (`3.19`, `TRUE`) |
| **4** (`493`) | `CD14_Mono` | 0.3768 | 0.3875 | 22.3% | 5 (`DC`) | `LYZ`, `S100A9`, `S100A8` | `LYZ >= 3.51 AND S100A8 >= 1.51` | **`0.957 / 0.947 / 0.952`** (`2.31`, `TRUE`) |
| **8** (`283`) | `Eff./Mem CD8_T` | 0.3761 | 0.2743 | 43.5% | 6 (`Cyto. CD8_T`) | `CCL5`, `GZMK`, `NKG7` | `CCL5 >= 2.09 AND GZMB < 1.84` | `0.708 / 0.933 / 0.805` (`3.03`, `TRUE`) |
| **9** (`911`) | `CD4_T Continuum` | 0.2147 | 0.1143 | 99.9% | 7 | `CD3D`, `CCL5`, `IL7R` | `HLA-DRA < 2.53 AND CCL5 < 2.31` | `0.730 / 0.978 / 0.836` (`1.78`) |

All ten clusters map to canonical PBMC immune states with `5/5`-fold support (**Figure 1**): discrete lineages (`C7 Platelets` at `0.0%` transitional, `SDPR >= 2.08 AND PF4 >= 3.29` at `100%` precision, `F1 = 0.897`; `C10 FCGR3A+ Mono` at `0.0%`; `C2 NK_cell` at `1.9%`; `C1 B_cell` at `12.6%`, `cliff = 2.75`, `F1 = 0.952`; `C4 CD14_Mono` `cliff = 2.31`, `F1 = 0.952`) separate sharply from the continuous T-cell activation gradient (`C8 Eff./Mem CD8_T` at `43.5%` and `C9 CD4_T` at `99.9%` transitional). Notice also why root `cliff_ratio` distinguishes sharp single-feature boundaries (`C6 NKG7`, `cliff = 4.51`; `C3 CD8B`, `cliff = 3.19`; `C1 CD79A`, `cliff = 2.75`) from conjunctive two-gene gates (`GNLY >= 2.47 AND CD3D < 2.61`, `F1 = 0.881`, root `cliff = 0.64`, **Figure 1D**): `GNLY` is co-expressed across NK and cytotoxic `CD8_T` cells and therefore requires the negative second clause (`CD3D < 2.61`) to isolate NK cells. Contrastive Sibling TreeSHAP pinpoints the canonical lineage discriminators for every sister pair: **`CD3D, TYROBP, FCER1G`** (`NK vs Cytotoxic CD8_T`), **`FCGR3A, LGALS2, LYZ`** (`FCGR3A+ vs CD14+ Mono`), **`FCER1A, FCN1, TYROBP`** (`DC vs CD14+ Mono`), and **`CD8B, CTSW, S100A4`** (`Naive CD8B+ vs CD4_T`).

#### Worked Example: Anatomy of a `CLARIS` Run & Its Consensus Embedding

A complete discovery, uncertainty-triage, and biomarker-gating run executes in a single R call (or directly on `Seurat` / `SingleCellExperiment` objects via `claris_seurat()` and `claris_sce()`):

```r
fit <- claris(
  X_hvg,                           # 2,638 x 2,004 sparse Matrix::dgCMatrix
  k = 10L, embedder = "hybrid",
  cutter = "leiden", consensus_cutter = "lumbermark",
  iter = 20L, compute_shap = TRUE
)

plot(fit, type = "embedding", color_by = "cluster", show_rivals = TRUE)
plot(fit, type = "embedding", color_by = "margin")
fit$stability$cluster_summary      # Per-lineage stability, median margin, % transitional, top_rival
fit$rules$rules                    # Induced IF-THEN gates (in-sample prec/rec/F1; OOF fold_support/gain & cliff_ratio)
```

Unlike a standard single-pass UMAP plot of raw features, `fit$consensus$emb` embeds the **inverse-prevalence MCA consensus matrix $Z$** in $\lceil \log_2(D_{\text{ens}}) \rceil = 8\text{D}$ space (Proposition 1). Projecting that consensus manifold to 2D (**Figure 1A–B**) reveals both the discovered partition and its topological uncertainty structure: well-isolated islands (`C7 Platelets`, `C5 Dendritic`, `C2 NK Cells`, `C10 FCGR3A+ Mono`, `C1 B Cells`) exhibit high LOO stability margins ($m_i > 0.52$) with sparse rival bridges, whereas the differentiating T-cell subpopulations (`C9 CD4 T`, `C8 Eff./Mem CD8 T`) form a connected low-margin continuum ($m_i < 0.25$) linked by explicit `top_rival` transitions (**Figure 1C**).

![Figure 1: Single-cell transcriptomics discovery walkthrough on 10x Genomics PBMC 3k ($N = 2{,}638$ cells, $K = 10$). (A) 2D UMAP view of the $8\text{D}$ MCA consensus embedding showing all ten discovered immune states and dashed top-rival lineage bridges. (B) Sample-level unsupervised leave-one-out (LOO) stability margin $m_i = s_i - r_i$ across the same embedding, separating high-confidence discrete immune islands from the low-margin T-cell activation bridge ($m_i < 0.25$). (C) Per-cluster median and IQR LOO margin paired with transitional cell percentage. (D) Contrastive two-gene clinical gate (`GNLY >= 2.47 AND CD3D < 2.61`, $\text{F1} = 0.881$) isolating NK cells from `GNLY+` Cytotoxic CD8 T rivals in native log-expression units.](figures/fig1_pbmc3k_run.png)

#### 3.2.2 Experimentally Independent FACS-Sorted Single-Cell Validation (Zheng et al., 2017; Duò et al., 2018)

Because marker-gated PBMC 3k masks rely on gene-expression thresholds, we next validate CLARIS against **physically bead/FACS-sorted ground-truth labels** from Zheng et al. (2017) using purely unsupervised `select_hvg_sparse(n_top = 2000)` with zero hand-picked `keep_features`: (i) **`Zheng_Rare_CD34`** ($N = 3{,}025$ cells: `1,000` B cells, `1,000` CD14+ Monocytes, `1,000` CD56+ NK cells, plus **`25` (`0.83%`) physically sorted `CD34+` hematopoietic stem/progenitor cells**, $K = 4$), and (ii) **`Zhengmix8eq`** (Duò et al., 2018; $N = 4{,}000$ cells: `500` cells each across all 8 sorted PBMC populations, including four notoriously overlapping CD4+/Memory/Naive/Regulatory T-cell subsets, $K = 8$; **Figure 5A**):

| Method (Unsupervised 2,000 Sparse HVGs) | `Zheng_Rare_CD34` (`0.83%` FACS `CD34+`) Rare F1 / ARI / AUROC | `Zhengmix8eq` (8 FACS PBMC Types) ARI / AMI / Macro-F1 / AUROC |
| :--- | :---: | :---: |
| `PCA(30) + K-Means` | `0.0430` / `0.8883` / — | `0.2706` / `0.6101` / `0.5316` / — |
| `PCA(30) + HDBSCAN (minPts=10)` | `0.0220` / `0.4953` / — | `0.0888` / `0.2011` / `0.3125` / — |
| `PCA(30) + SNN + Leiden (res=0.5)` | `0.0443` / **`0.9710`** / — | `0.3225` / `0.6402` / `0.5945` / — |
| `PCA(30) + SNN + Leiden (tuned-K)` | `0.3471` / `0.9458` / — | `0.3785` / `0.5680` / `0.5882` / — |
| `CLARIS (PaCMAP + Lumbermark)` | **`0.9020`** / `0.5668` / **`0.9934`** | `0.2237` / `0.4904` / `0.4711` / **`0.8804`** |
| `CLARIS (UMAP + Stage1-Leiden -> Lumbermark)` | `0.0244` / `0.4086` / `0.5242` | `0.3982` / `0.5903` / `0.6097` / `0.8541` |
| **`CLARIS (Hybrid + Stage1-Leiden -> Lumbermark)`** | `0.0496` / `0.8944` / `0.9409` | **`0.4061` / `0.6413` / `0.6247`** / `0.8260` |

Two complementary mechanisms emerge cleanly under zero circularity: (1) on `Zheng_Rare_CD34`, global PCA baselines either completely lose the `0.83%` `CD34+` stem cells (`0.022–0.044` F1) or fragment them (`0.347` tuned Leiden), whereas **`CLARIS (PaCMAP + Lumbermark)`** isolates the physically sorted `CD34+` pocket at **`Rare F1 = 0.9020`** with **`Triage AUROC = 0.9934`**; and (2) on the balanced 8-lineage `Zhengmix8eq` benchmark, **`CLARIS (Hybrid + Stage1-Leiden -> Lumbermark)`** outperforms every baseline on ARI (`0.4061`), AMI (`0.6413`), and Macro-F1 (`0.6247`) while recovering `496/500` B cells (`CD79A >= 1.81`), `493/500` CD14+ Monocytes (`S100A9 >= 1.34`), and `496/500` CD56+ NK cells (`GNLY >= 3.78`), automatically flagging the overlapping FACS T-cell continuum via low cliff ratio (`0.058`) and achieving **`0.826–0.880` label-free Triage AUROC** against true FACS misclassifications.

#### 3.2.3 Multi-Donor Batch Integration: Human Pancreas (Baron et al., 2016, 4 Donors, $N = 8{,}569$)

Real multi-donor scRNA-seq cohorts exhibit donor-level batch effects that single-sample clustering does not remove. On the 4-donor human pancreas atlas of Baron et al. (2016; `GSE84133`, $N = 8{,}569$ cells $\times 20{,}125$ genes, $K = 14$ expert-annotated pancreatic cell types including five `< 1%` rare lineages: `macrophage 0.64%`, `mast 0.29%`, `epsilon 0.21%`, `schwann 0.15%`, `t_cell 0.08%`), we benchmark raw unintegrated counts alongside zero-Python `Harmony` batch correction (`harmony::RunHarmony` across the 4 donors in `1.23s`; Korsunsky et al., 2019; **Figure 5B**):

| Regime & Method ($N = 8{,}569$, $K = 14$, 4 Human Donors) | `K_pred` | Cell-Type ARI | AMI | Macro-F1 (14 types) | Rare F1 (`< 1%`, 5 types) | Donor `BatchARI` ($\downarrow$) | Time (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Unintegrated:* `PCA(30) + SNN + Leiden (res=1.0)` | 18 | `0.5551` | `0.7947` | `0.6958` | `0.4250` | `0.1781` | `0.3` |
| *Unintegrated:* `PCA(30) + SNN + Leiden (tuned 0.4)` | 14 | `0.6669` | `0.8286` | `0.6840` | `0.4109` | `0.1584` | `1.0` |
| *Unintegrated:* `CLARIS (Hybrid+Leiden -> Lumbermark)` | 14 | `0.6401` | `0.8061` | `0.6176` | `0.2283` | `0.1575` | `39.7` |
| *Harmony:* `Harmony(30) + K-Means` | 14 | `0.7895` | `0.8431` | `0.7026` | `0.3814` | **`0.0321`** | `0.3` |
| *Harmony:* `Harmony(30) + SNN + Leiden (res=1.0)` | 14 | `0.7537` | `0.8408` | `0.6862` | `0.2661` | `0.0387` | `0.4` |
| *Harmony:* `Harmony(30) + SNN + Leiden (tuned 0.9)` | 14 | `0.8757` | `0.8729` | `0.7003` | `0.2645` | `0.0381` | `2.9` |
| *Harmony:* `Harmony + CLARIS (UMAP+Leiden -> Lumb)` | 14 | `0.9287` | `0.9047` | `0.7920` | `0.5069` | `0.0398` | `21.1` |
| *Harmony:* `Harmony + CLARIS (PaCMAP+Leiden -> Lumb)` | 14 | `0.9217` | `0.8998` | `0.7897` | `0.5030` | `0.0371` | `19.1` |
| ***Harmony:* `Harmony + CLARIS (Hybrid+Leiden -> Lumb)`** | 14 | **`0.9310`** | **`0.9106`** | **`0.8539`** | **`0.6641`** | `0.0378` | `12.6` |

Without batch integration, both `PCA + Leiden` (`BatchARI = 0.158–0.178`) and raw `CLARIS` (`BatchARI = 0.1575`, `Triage AUROC = 0.7725` flagging donor-split errors) split major endocrine types by donor. Composing CLARIS directly downstream of `Harmony(30)` reduces donor `BatchARI` $4\times$ to `0.0378` while lifting **`Harmony + CLARIS (Hybrid)`** to **`ARI = 0.9310`**, **`AMI = 0.9106`**, **`Macro-F1 = 0.8539`** (`+0.154` over tuned `Harmony + Leiden`), and **`2.5×` higher `< 1%` Rare-Lineage F1 (`0.6641` vs. `0.2645`)** in `12.6s`—recovering `55/55` Macrophages, `25/29` Mast cells (`0.29%`), and `13/15` Schwann cells (`0.15%`). Extracting rules directly on the native sparse gene matrix (`X_hvg`) for the `Harmony + CLARIS` partition recovers canonical pancreatic lineage markers with `5/5` fold support: **Beta (`2,466/2,479`)**: `INS >= 5.31 AND IFITM3 < 2.21` (`F1 = 0.974`); **Delta (`581/601`)**: `SST >= 5.77 AND IL32 < 1.96` (`F1 = 0.963`, `cliff = 4.52`); **Gamma (`253/264`)**: `PPY >= 4.17 AND GCG < 5.17` (`F1 = 0.970`, `cliff = 4.60`); **Alpha (`2,252/2,272`)**: `TTR >= 4.44 AND INS < 5.83` (`F1 = 0.958`); **Ductal (`904/910`)**: `KRT19 >= 1.24 AND CTRB2 < 4.38`; **Acinar (`945/1,140`)**: `SPINK1 >= 3.08 AND REG1A >= 1.54` (`F1 = 0.966`); **Activated Stellate (`278/287`)**: `COL6A2 >= 1.57 AND COL6A3 >= 0.429`; **Endothelial (`250/251`)**: `PLVAP >= 1.15 AND SERPINA1 < 2.56`; **Mast (`25/29`, `0.29%`)**: `TPSAB1 >= 1.25 AND IGFBP7 < 0.82` (`Prec = 1.000`, `F1 = 0.982`, `cliff = 3.40`); and **Macrophage (`55/55`, `0.64%`)**: `TYROBP >= 1.77 AND AHNAK < 3.21` (`F1 = 0.909`). *(Note: once `Harmony` resolves `94%+` of cells cleanly, remaining errors are mostly absorbed `epsilon` cells in `alpha` that appear locally compact in 30D Harmony space, yielding `Triage AUROC = 0.487`.)*

---

### 3.3 Five Labeled Clinical & Multi-Omics Cohorts — Default `Genie` Cutter

We evaluate nine fixed-$K$ methods under an identical, hyperparameter-frozen protocol across five distinct labeled biomedical modalities (`iter = 25`, `Total warnings: 0`)—spanning centroid (`PCA + K-Means`), agglomerative (`PCA + Ward.D2`, Ward, 1963), probabilistic model-based (`PCA + GMM / mclust`, Scrucca et al., 2023), direct MST (`Direct Genie`), graph-modularity (`PCA + SNN + Leiden`), and CLARIS (`UMAP`, `PaCMAP C++`, `Hybrid`) holding CLARIS's **default MST cutter (`cutter = "genie"`)** fixed across all five cohorts (followed by a complete four-cutter ablation):
1. **TCGA Pan-Cancer Bulk RNA-Seq** (Weinstein et al., 2013; UCI #401): $N = 801 \times 20{,}531$ genes (top `2,000` unsupervised HVGs), $K = 5$ tumors (`BRCA, KIRC, LUAD, PRAD, COAD`).
2. **Breast Cancer Wisconsin FNA Cytology** (Street et al., 1993; UCI #17): $N = 569 \times 30$ nuclear morphology features, $K = 2$ (`Benign = 357, Malignant = 212`).
3. **Clinical Dermatology & Histopathology** (Güvenir et al., 1998; UCI #33): $N = 366 \times 34$ clinical + microscopic biopsy features (`8` real missing ages), $K = 6$ overlapping erythemato-squamous diseases including rare `5.5%` *Pityriasis Rubra Pilaris* ($n = 20$).
4. **Neuroscience Cortex Proteomics** (Higuera et al., 2015; UCI #342): $N = 1{,}080 \times 77$ nuclear proteins with `1,396` real missing assays, $K = 8$ Down-syndrome / Memantine / learning cohorts.
5. **Obstetric Cardiotocography Fetal Monitoring** (Ayres-de-Campos et al., 2000; UCI #193): $N = 2{,}126 \times 21$ fetal heart-rate & uterine-contraction telemetry features, $K = 3$ severely imbalanced clinical states (`Normal 77.8%`, `Suspect 13.9%`, `Pathologic 8.3%`).

#### Per-Dataset Fixed-$K$ Performance (ARI / AMI / Macro-F1)

| Dataset (`N, D, K`) | `PCA + KMeans` | `PCA + Ward.D2` | `PCA + mclust` | `Direct Genie` | `Leiden (res=1.0)` | `Leiden (tuned-K)` | `CLARIS (UMAP)` | `CLARIS (PaCMAP)` | `CLARIS (Hybrid)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TCGA Pan-Cancer** (`801, 2000, 5`) | `0.9869` / `0.9806` / `0.9949` | `0.9925` / `0.9906` / `0.9979` | `0.8268` / `0.8915` / `0.9502` | `0.9963` / `0.9947` / `0.9990` | `0.8878` / `0.9405` / `0.9812` (`K=6`) | `0.8878` / `0.9405` / `0.9812` (`K=6`) | **`1.0000` / `1.0000` / `1.0000`** | `0.9925` / `0.9906` / `0.9979` | `0.8280` / `0.8921` / `0.9519` |
| **Dermatology** (`366, 34, 6`) | `0.7054` / `0.8507` / `0.7428` | `0.7561` / `0.8712` / `0.7625` | `0.6776` / `0.7113` / `0.6743` | `0.7412` / `0.8240` / `0.8484` | `0.8275` / `0.8901` / `0.7772` (`K=5`) | `0.8842` / `0.8901` / `0.9391` | `0.9309` / `0.9241` / `0.9549` | **`0.9368` / `0.9315` / `0.9574`** | `0.9235` / `0.9155` / `0.9566` |
| **Breast Cancer** (`569, 30, 2`) | `0.6707` / `0.5540` / `0.9018` | `0.5750` / `0.4562` / `0.8683` | `0.2075` / `0.1300` / `0.7005` | `0.4302` / `0.4302` / `0.7969` | `0.2965` / `0.4132` / `0.6409` (`K=6`) | `0.6950` / `0.5717` / `0.9112` | `0.4964` / `0.4815` / `0.8286` | **`0.7734` / `0.6688` / `0.9349`** | `-0.0083` / `0.1786` / `0.5515` |
| **Mice Proteomics** (`1080, 77, 8`) | `0.1312` / `0.2369` / `0.3165` | `0.1664` / `0.2906` / `0.2954` | `0.1203` / `0.2868` / `0.3636` | **`0.3114` / `0.5187` / `0.4602`** | `0.2139` / `0.4060` / `0.4180` (`K=9`) | `0.2468` / `0.4327` / `0.3982` (`K=9`) | `0.1949` / `0.3773` / `0.3940` | `0.2141` / `0.4088` / `0.3955` | `0.1728` / `0.3720` / `0.4383` (`MinF1=0.480`) |
| **Cardiotocography** (`2126, 21, 3`) | **`0.1716` / `0.2001` / `0.5701`** | `0.1110` / `0.1554` / `0.5305` | `0.0897` / `0.0997` / `0.4942` | `0.0318` / `0.0104` / `0.3531` | `0.0291` / `0.1472` / `0.4027` (`K=12`) | `0.0092` / `0.0105` / `0.3304` | `-0.0309` / `0.0804` / `0.3263` | `0.0074` / `0.0403` / `0.3548` | `-0.0606` / `0.0436` / `0.3247` |

#### Cross-Modality Aggregation: Mean Rank, Median (IQR), and Mean Gap-to-Best (Regret)
Across all 9 fixed-$K$ methods and 5 labeled biomedical cohorts (including the hard `Cardiotocography` cohort; Friedman $\chi^2_{\text{ARI}} = 11.59, p = 0.1707$; $\chi^2_{\text{AMI}} = 10.55, p = 0.2288$; $\chi^2_{\text{MacroF1}} = 6.77, p = 0.5617$):

| Method | **ARI Mean Rank** | **ARI Median (IQR)** | **ARI Mean Regret** | ARI Mean | **AMI Mean Rank** | **AMI Median (IQR)** | **AMI Mean Regret** | **Macro-F1 Mean Rank** | **Macro-F1 Median** | **Min-F1 Mean Rank** | **Min-F1 Median** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CLARIS (PaCMAP C++)** | **3.1** (`2/5` Top-2) | **0.7734** (0.723) | **0.0538** | **0.5848** | **3.1** | **0.6688** (0.523) | **0.0558** | **3.1** | **0.9349** | 4.4 | **0.9163** |
| Direct Genie (Z) | 4.0 (`2/5` Top-2) | 0.4302 (0.430) | 0.1365 | 0.5022 | 5.2 | 0.5187 (0.394) | 0.1082 | 4.0 | 0.7969 | 5.2 | 0.7112 |
| PCA(30) + SNN + Leiden (`tuned-K`) | 4.1 (`2/5` Top-2) | 0.6950 (0.637) | 0.0940 | 0.5446 | 4.6 | 0.5717 (0.457) | 0.0947 | 4.7 | 0.9112 | 5.6 | 0.8878 |
| **CLARIS (UMAP)** | 4.2 (`2/5` Top-2) | 0.4964 (0.736) | 0.1204 | 0.5183 | 3.4 | 0.4815 (0.547) | 0.0912 | 4.6 | 0.8286 | 4.8 | 0.7602 |
| PCA(30) + Ward.D2 (Z) | 4.5 (`1/5` Top-2) | 0.5750 (0.590) | 0.1184 | 0.5202 | 4.7 | 0.4562 (0.581) | 0.1110 | 5.1 | 0.7625 | 4.8 | 0.8283 |
| PCA(30) + K-Means (Z) | 5.0 (`1/5` Top-2) | 0.6707 (0.534) | 0.1055 | 0.5332 | 5.0 | 0.5540 (0.614) | 0.0994 | 5.0 | 0.7428 | **4.3** | 0.8728 |
| PCA(30) + SNN + Leiden (`res=1.0`) | 5.5 (`0/5` Top-2) | 0.2965 (0.614) | 0.1877 | 0.4510 | 5.0 | 0.4132 (0.484) | 0.1044 | 5.5 | 0.6409 | 5.2 | 0.7381 |
| **CLARIS (Hybrid)** | 7.0 (`0/5` Top-2) | 0.1728 (0.836) | 0.2676 | 0.3711 | 6.2 | 0.3720 (0.714) | 0.1835 | 6.0 | 0.5515 | 5.2 | 0.6319 |
| PCA(30) + GMM / `mclust` (Fixed-$K$) | 7.6 (`0/5` Top-2) | 0.2075 (0.557) | 0.2543 | 0.3844 | 7.8 | 0.2868 (0.581) | 0.2400 | 7.0 | 0.6743 | 5.5 | 0.5108 |

**Why Rank, Median, and Regret Matter** (**Figure 2**): Across all nine paradigms, pure-C++ **`CLARIS (PaCMAP C++)`** ranks **`#1` on ARI** (`Mean Rank 3.1`, `Median ARI 0.7734`, `Mean ARI 0.5848`, **`1.75×` lower ARI regret (`0.0538` vs. `0.0940`)** than resolution-tuned Leiden, **`2.2×` lower than `Ward.D2` (`0.1184`)**, and **`4.7×` lower than `mclust` GMM (`0.2543`)**), **`#1` on AMI** (`Mean Rank 3.1`, `Median AMI 0.6688`, `Regret 0.0558`), and **`#1` on Macro-F1** (`Mean Rank 3.1`, `Median Macro-F1 0.9349`), while `CLARIS (UMAP)` achieves perfect **`1.0000` (`801/801`)** on TCGA and `#2` AMI Mean Rank (`3.4`). `mclust` GMM ranks last (`#9/9`) on ARI, AMI, and Macro-F1 because heavy-tailed, non-Gaussian clinical manifolds (`Breast Cancer 0.2075`, `Mice 0.1203`) violate Gaussian component assumptions. Crucially, on Minority-F1, `PCA + K-Means` achieves the highest raw arithmetic mean (`0.7536` vs. `PaCMAP` `0.6959`) solely due to the single `Cardiotocography` outlier (`0.5561` vs. `0.2404`), even though K-Means trails `CLARIS (PaCMAP C++)` in cross-cohort Median Minority-F1 (`0.8728` vs. **`0.9163`**)—directly illustrating why arithmetic averaging across heterogeneous biomedical cohorts misleads.

![Figure 2: Cross-modality Fixed-$K$ benchmark across nine clustering paradigms and five core clinical/multi-omics cohorts (see Section 3.6 and Figure 5C for the $M = 15$ No-Free-Lunch expansion). (A) Multi-criterion Mean Rank leaderboard across ARI, 1-to-1 Hungarian Macro-F1, and AMI annotated with cross-cohort Median ARI and Mean Regret. (B) Per-cohort ARI and (Macro-F1) performance matrix showing CLARIS's top ranking across cancer transcriptomics, dermatology histopathology, and breast cytology, alongside the overlapping cortex proteomics and orthogonal Cardiotocography fetal-monitoring cohorts.](figures/fig2_fixedk_benchmark.png)

#### Fixed-$K$ Four-Cutter Ablation Across All 5 Cohorts (`Genie` vs. `Lumbermark` vs. `Stage1-HDBSCAN` vs. `Stage1-Leiden`)
To verify there is no per-dataset cutter cherry-picking and test cutter modularity, we evaluated all four Stage-1 cutters identically across all five labeled cohorts (`iter = 25`):
- **Default `Genie` beats `Lumbermark` on dense overlapping tables**: Under `PaCMAP` and `UMAP`, `Genie` achieves **Median ARI `0.7734` / `0.4964`** (Mean `0.5848` / `0.5183`, Median Macro-F1 `0.9349` / `0.8286`) vs. `Lumbermark` **Median ARI `0.1486`** (`UMAP`, Mean `0.4245`, Median Macro-F1 `0.4932`) and `0.0156` (`Hybrid`, Mean `0.3382`)—matching closely on crisp separated cohorts (`TCGA 0.9963` vs. `1.0000`), but peeling peripheral outliers on overlapping clinical tables (`Breast Cancer -0.0119`, `Mice 0.1486`).
- **Density- and modularity-based Stage-1 cutters (`HDBSCAN`, `Leiden`)**: Under Fixed-$K$, **`Hybrid + Stage1-HDBSCAN`** achieves the **highest overall cross-cohort metrics across every tested variant (`Median ARI = 0.7795`, `Mean ARI = 0.6098`, `Median AMI = 0.6891`, `Median Macro-F1 = 0.9363`, `Median Min-F1 = 0.9173`)**—recovering `TCGA 0.9925` (`Triage AUROC = 1.0000`), `Dermatology 0.9318`, and `Breast Cancer 0.7795` (`94.20%` acc., `Triage AUROC = 0.9025`) by routing `15.7%` ambiguous boundary points to MCA zero via Proposition 1 (and `UMAP + Stage1-HDBSCAN` reaches `Median ARI = 0.6670`, `Median Min-F1 = 0.8874`). Meanwhile, `UMAP + Stage1-Leiden` achieves `Median ARI = 0.4603` (`Mean ARI = 0.5007`), `CLARIS (Diffusion)` achieves `Median ARI = 0.4105` (`Mean ARI = 0.4387`), and on sparse scRNA-seq (`PBMC 3k`, `0.72%` Platelets) or 20:1 imbalanced manifolds (`sipu/unbalance`, Appendix A.2) where `< 1%` true rare populations fall below `Genie`'s Gini floor, opt-in `Lumbermark` remains decisive (`Platelet F1 = 0.8125` vs. `0.0145`).

---

### 3.4 Clinical Interpretability, Unsupervised Triage AUROC & Negative Boundary Analysis

#### Unsupervised Stability-Margin Triage AUROC (Computed Strictly Before Seeing Ground Truth)

In real discovery, researchers without ground-truth labels need to know *which assignments to trust* and *which borderline cases to flag for manual review*. CLARIS scores every observation with an unsupervised transition margin $m_i = s_i - r_i$ (Section 2.5) derived strictly from bootstrap co-association before any labels are inspected. To test whether low margins genuinely catch clustering errors, we adapt failure-prediction AUROC from uncertainty quantification (Hendrycks & Gimpel, 2017): after aligning predicted clusters to ground-truth classes via optimal 1-to-1 Hungarian matching, we measure how accurately ranking observations from **lowest to highest margin** ($-m_i$) separates misclassified samples from correctly clustered ones. An AUROC of `1.0` means every mistake sits at the bottom of unsupervised stability (perfect error triage), `0.5` is random, and `< 0.5` signals that the unsupervised manifold is coherent along an axis orthogonal to the external clinical labels.

| Biomedical Cohort | Method | Correct Mean Margin | Misclassified Mean Margin | Margin Ratio | **Triage AUROC** | Cliff-Audited Rule Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **TCGA Pan-Cancer** | Fixed-$K$ `Hybrid` (`PaCMAP`) | `0.8035` (`0.8668`) | `-0.5088` (`0.5332`) | *(neg. err)* (`1.63×`) | **`1.0000`** (`0.8917`) | 5/5 `is_sharp_cliff = TRUE` (`cliff = 3.89–18.00`; `UMAP`: `801/801`) |
| **Dermatology** | `PaCMAP` (`UMAP` / `Hybrid`) | `0.6198` (`0.5793` / `0.6548`) | `0.1841` (`0.1316` / `0.2218`) | `3.37×` (**`4.40×`** / `2.95×`) | **`0.9537`** (`0.9514` / `0.9430`) | 4 crisp `TRUE` (`6.25–12.68`), SD/PR pair `FALSE` (`1.72–2.31`) |
| **Breast Cancer** | `Hybrid` (`UMAP` / `PaCMAP`) | `0.2869` (`0.6685` / `0.6867`) | `-0.2482` (`-0.0952` / `0.3676`) | *(neg. err)* (`neg.` / `1.87×`) | **`0.9844`** (`0.9597` / `0.8615`) | `concave_points_mean >= 0.053 AND perimeter_worst >= 91.4` (`F1 = 0.932`, `5/5`) |
| **Mice Proteomics** | `Hybrid` (`UMAP` / `PaCMAP`) | `0.2709` (`0.3585` / `0.3834`) | `0.1633` (`0.2160` / `0.3083`) | `1.66×` (`1.66×` / `1.24×`) | `0.6419` (`0.6358` / `0.5666`) | 3/8 `TRUE` (`2.81–6.59`), 5/8 overlapping `FALSE` |
| **Cardiotocography** *(negative)* | `PaCMAP` (`UMAP` / `Hybrid`) | `0.2510` (`0.1388` / `0.1261`) | `0.4065` (`0.2898` / `0.3662`) | `0.62×` (`0.48×` / `0.34×`) | `0.2658` (`0.2262` / `0.2251`) | 0/3 `TRUE` (`cliff = 0.33–1.60`) |

Four domain-specific scientific findings emerge across the five cohorts:
1. **Dermatology Histopathology (Diagnostic Biopsy Gates & Automated Preprocessing Verification)**: All three CLARIS variants sweep `#1–#3` (`PaCMAP C++`: `96.17%` accuracy, `ARI = 0.9368`, `100%` recovery of rare `5.5%` *Pityriasis Rubra Pilaris*, **`Triage AUROC = 0.9537`**, with **all `14/14` misclassified biopsies lying strictly along the *Seborrheic Dermatitis* $\leftrightarrow$ *Pityriasis Rosea* differential-diagnosis bridge**; **Figure 3A–B**). CLARIS induces four `100%`-precision, `5/5`-fold cliff-verified biopsy rules: *Lichen Planus* (`band_like_infiltrate >= 2 AND vacuolisation_basal_layer >= 1`, `F1 = 0.993, cliff = 8.72`), *Chronic Dermatitis* (`fibrosis_papillary_dermis >= 1 AND band_like_infiltrate < 1`, `F1 = 0.990, cliff = 12.68`), *Pityriasis Rubra Pilaris* (`perifollicular_parakeratosis >= 1 AND itching < 2`, `F1 = 0.974, cliff = 6.25`), and *Psoriasis* (`thinning_suprapapillary_epidermis >= 1 AND clubbing_rete_ridges >= 1`, `F1 = 0.968, cliff = 9.66`). Simultaneously, it flags the overlapping *Seborrheic Dermatitis* vs. *Pityriasis Rosea* pair with the lowest median stability margins (`0.369 / 0.330`, `24.6% / 24.5%` transitional), mutual `top_rival`, and non-cliff verdicts (`FALSE`, `cliff = 1.72–2.31`). Furthermore, during initial development when the homogeneous-span guard checked the 95th percentile rather than the maximum of column spans (Section 2.1), TreeSHAP immediately revealed that `age` dominated 4/6 clusters—demonstrating explainability as an active safeguard against preprocessing defects.
2. **TCGA Pan-Cancer & Breast Cancer Cytology**: On TCGA, Fixed-$K$ `CLARIS (UMAP)` recovers all `801/801` tumors (`ARI = 1.0000`, `5/5` sharp-cliff rules `F1 = 0.982–0.997`, `cliff = 3.89–18.00`), while on Fixed-$K$ `CLARIS (PaCMAP C++)` (`799/801`, `ARI = 0.9925`, `Triage AUROC = 0.8917`) and `CLARIS (Hybrid)` (`ARI = 0.8280`, **`Triage AUROC = 1.0000`**, misclassified mean margin `-0.5088` vs. `+0.8035`) unsupervised stability isolates misclassified tumors cleanly (`Hybrid + Stage1-HDBSCAN` likewise reaches `ARI = 0.9925, Triage AUROC = 1.0000`). On Breast Cancer, `CLARIS (PaCMAP C++)` ranks `#1` across all nine methods (`94.02%` acc., `ARI = 0.7734`, `MinF1 = 0.9163`) and induces transparent cytology rules (`concave_points_mean >= 0.053 AND perimeter_worst >= 91.4`, `Prec = 0.915, F1 = 0.932`; Benign `concave_points_mean < 0.053 AND area_se < 45.5`, `Prec = 0.989, F1 = 0.954`), with unsupervised stability flagging misclassified biopsies at **`Triage AUROC = 0.8615–0.9844`** (`PaCMAP 0.8615`, `UMAP 0.9597`, `Hybrid 0.9844`, where misclassified biopsies carry negative mean margins `-0.0952` and `-0.2482`).
3. **Neuroscience Proteomics with 1,396 Missing Assays**: `CLARIS (Hybrid)` achieves **`#1` Minority-F1 (`0.4800` vs. tuned Leiden `0.2848`)** across all nine methods (`Macro-F1 = 0.4383`, `Triage AUROC = 0.6419`), while `CLARIS (PaCMAP C++)` (`ARI = 0.2141`) induces cliff-verified rules grounded in canonical Down-syndrome trisomy and synaptic-plasticity proteins reported by Higuera et al. (`SOD1_N`, `CaNA_N`, `pPKCG_N`, `Tau_N`, `pNUMB_N`, `pPKCAB_N`, `pJNK_N`, `SHH_N`, `PSD95_N`).
4. **Honest Negative Boundary on Cardiotocography**: All manifold/graph algorithms (`Leiden tuned-K = 0.0092`, `Direct Genie = 0.0318`, `CLARIS PaCMAP = 0.0074`, `UMAP = -0.0309`) score near zero against the 3 clinician-graded risk states (`Normal / Suspect / Pathologic`). Rule induction reveals *why* immediately: unsupervised manifold density separates physiological fetal movement (`fetal_movement >= 0.00441`, mean stability `0.862`, `6.7%` transitional)—an axis orthogonal to obstetric severity grading. Crucially, **`Triage AUROC = 0.2658`** (`0.1844–0.2658` across all four CLARIS embedders; **Figure 3C**) confirms an essential scientific boundary: **bootstrap stability quantifies geometric cluster coherence, not alignment with an external clinical label axis**, while `audit_rule_cliff` (**Figure 3D**) simultaneously warns that all three CTG cluster splits are non-cliff continuums (`0/3 TRUE`, `cliff_ratio = 0.33–1.60`).

![Figure 3: Clinical biopsy consensus manifold, unsupervised error triage, and cliff-audited diagnostic switches (`CLARIS PaCMAP C++`, exact fits underlying Tables 3.3–3.4). (A) Clinical Dermatology consensus embedding ($N = 366, K = 6$; $\text{ARI} = 0.9368$, $96.17\%$ accuracy): four cliff-verified dermatoses form isolated pure islands, while all $14/14$ misclassified biopsies (black-rimmed triangles) sit strictly along the Seborrheic Dermatitis $\leftrightarrow$ Pityriasis Rosea differential-diagnosis bridge. (B) Sample-level LOO stability margins $m_i = s_i - r_i$ flag those borderline biopsies strictly before inspecting ground truth ($\text{Triage AUROC} = 0.9537$). (C) Patient-level unsupervised LOO margin distributions for correctly clustered vs. misclassified observations across aligned clinical cohorts (Dermatology $\text{AUROC} = 0.9537$, Breast Cancer $\text{AUROC} = 0.8615$) vs. the orthogonal Cardiotocography cohort ($\text{AUROC} = 0.2658$). (D) Empirical cluster-rate jump across stratified boundary bands straddling threshold $t^*$, contrasting sharp diagnostic switches (`is_sharp_cliff = TRUE`, `cliff = 8.72–12.68`) against smooth non-cliff continuums (`cliff = 1.60`, `FALSE`).](figures/fig3_clinical_triage.png)

---

### 3.5 Blind Unknown-$K$ Discovery: Stability-Weighted Silhouette (`SWS`) Auto-$K$

To evaluate realistic discovery where true $K$ is unknown, we supply every CLARIS Auto-$K$ run a single fixed, dataset-agnostic ceiling `k_max = 12` (`iter = 20`, `estimate_k = TRUE`, zero access to true $K$) and benchmark against three canonical unknown-$K$ paradigms—graph modularity (**`PCA(30) + SNN + Leiden (res = 1.0)`**, re-run under the Auto-$K$ benchmark RNG stream, yielding identical $K$ on all five cohorts and a `0.005` stochastic Leiden shift on `Cardiotocography`), probabilistic model-based clustering (**`PCA(30) + GMM / mclust (BIC, G = 2..12)`**), and density-based clustering (**`PCA(30) + HDBSCAN (minPts = 10)`**)—as well as CLARIS's opt-in Stage-1 **`HDBSCAN`** and **`Leiden`** cutters. Each dataset cell reports **`K_pred / ARI / Macro-F1`** (with bold highlighting exact $K$ recovery or the best score per row):

| Dataset (`True K`) | `Leiden (res=1.0)` | `mclust (BIC)` | `HDBSCAN (minPts=10)` | **SWS (`UMAP+OOF`, Genie)** | **SWS (`Hybrid+OOF`, Genie)** | **SWS (`Hybrid + Stage1-HDBSCAN`)** | **SWS (`Hybrid + Stage1-Leiden`)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TCGA Pan-Cancer** (`5`) | `6` / `0.8878` / `0.9812` | `9` / `0.7156` / `0.7839` | **`5` / `0.9760` / `0.9882`** | **`5`** / `0.8356` / `0.9535` | **`5`** / `0.8554` / `0.9326` | **`5`** / `0.8554` / `0.9326` | **`5`** / `0.8308` / `0.9532` |
| **Dermatology** (`6`) | `5` / `0.8275` / `0.7772` | `7` / `0.7374` / **`0.8149`** | `3` / `0.2400` / `0.4530` | `4` / `0.7515` / `0.6004` | `5` / **`0.8509`** / `0.7794` | `4` / `0.7707` / `0.6030` | `4` / `0.8227` / `0.5902` |
| **Breast Cancer** (`2`) | `6` / `0.2965` / `0.6409` | `5` / `0.1094` / `0.5282` | `0` / `0.0000` / `0.3855` *(100% noise)* | **`2`** / `0.7544` / `0.9283` | **`2`** / `0.4552` / `0.8093` | **`2` / `0.7795` / `0.9363`** | **`2`** / `0.4924` / `0.8290` |
| **Mice Proteomics** (`8`) | `9` / `0.2139` / **`0.4180`** | `9` / `0.1358` / `0.3798` | `2` / `0.0128` / `0.0908` | `7` / `0.2344` / `0.3494` | `9` / `0.2422` / `0.3840` | `9` / **`0.2584`** / `0.3980` | `4` / `0.1868` / `0.2133` |
| **Cardiotocography** (`3`) | `12` / `0.0344` / `0.4151` | `12` / `0.0507` / `0.3658` | **`3` / `0.1596`** / `0.4067` | `6` / `0.0165` / **`0.4313`** | `2` / `0.1293` / `0.3910` | `6` / `0.0279` / `0.4232` | `6` / `0.0294` / `0.3933` |
| **Exact $K$ / Mean $\|\Delta K\|$** | `0/5` / `3.20` | `0/5` / `3.60` | **`2/5`** / `2.20` | **`2/5`** / `1.20` | **`2/5` / `0.60`** | **`2/5`** / `1.20` | **`2/5`** / `1.80` |
| **Med ARI / Med AMI** | `0.2965` / `0.4132` | `0.1358` / `0.3181` | `0.1596` / `0.0957` | `0.7515` / `0.6646` | `0.4552` / `0.4496` | **`0.7707` / `0.6891`** | `0.4924` / `0.4343` |
| **Med MF1 / Mean ARI** | `0.6409` / `0.4520` | `0.5282` / `0.3498` | `0.4067` / `0.2777` | `0.6004` / `0.5185` | **`0.7794`** / `0.5066` | `0.6030` / **`0.5384`** | `0.5902` / `0.4724` |

**Takeaways**:
- **Outperforming all three classical unknown-$K$ paradigms (`Leiden`, `mclust` BIC, standalone `HDBSCAN`)**: `mclust` BIC systematically over-splits non-Gaussian biological modes (`0/5` exact $K$, `Mean |ΔK| = 3.60`, `Med ARI = 0.1358`), standalone `PCA + HDBSCAN` excels on well-separated bulk RNA-seq (`TCGA 5/5, ARI = 0.9760`) but collapses on overlapping 30D clinical manifolds (`Breast Cancer K = 0` with `100%` noise, `Mice K = 2/8, ARI = 0.0128`), and `Leiden (res = 1.0)` over-fragments (`0/5` exact $K$, `Mean |ΔK| = 3.20`, `Med ARI = 0.2965`). By contrast, every CLARIS `SWS` Auto-$K$ variant beats all three external baselines on both `Mean |ΔK|` and `Med ARI`: **`SWS Auto-K (Hybrid + OOF, Genie)`** cuts `Mean |ΔK|` to **`0.60`** (`5.3×` lower than `Leiden`, `6.0×` lower than `mclust`; `Exact K = 2/5`, `Med Macro-F1 = 0.7794`, `Dermatology 5/6 ARI = 0.8509`), and **`SWS Auto-K (UMAP + OOF, Genie)`** achieves `Med ARI = 0.7515` (`Med AMI = 0.6646`, `Mean |ΔK| = 1.20`, exact `TCGA 5/5` and `Breast Cancer 2/2`).
- **Boundary-denoising synergy of `Stage1-HDBSCAN` + Proposition 1 + `SWS` Auto-$K$**: Moving HDBSCAN from raw 30D PCA *inside* CLARIS's $d$-dimensional manifold replicates converts its noise assignments from a failure mode into an automatic boundary denoiser (mapping ambiguous bridge points to MCA zero via Proposition 1). Blind **`SWS (Hybrid + Stage1-HDBSCAN)`** achieves the highest **`Med ARI = 0.7707`**, **`Med AMI = 0.6891`**, and **`Mean ARI = 0.5384`** (`+0.261` over standalone HDBSCAN; exact `TCGA 5/5` at `0.8554` ARI, exact `Breast Cancer 2/2` at **`0.7795` ARI / `0.9363` MF1**, and `Mice 9/8` at **`0.2584` ARI**), while **`UMAP + Stage1-HDBSCAN`** achieves `Mean |ΔK| = 0.80` (`Med ARI = 0.6954`).
- **Linear-time Stage-1 graph-modularity option (`Stage1-Leiden`)**: **`UMAP + Stage1-Leiden`** achieves **`Mean |ΔK| = 1.00`**, **`Med ARI = 0.7290`**, and **`Mean ARI = 0.5396`** (`Exact K = 2/5`)—and `Hybrid + Stage1-Leiden` recovers exact `TCGA 5/5` and `Breast Cancer 2/2` (`Mean |ΔK| = 1.80`)—while retaining strict $O(N \cdot k_{\text{nn}})$ time and RAM scaling beyond `dbscan::hdbscan`'s $O(N^2)$ Prim MST regime.
- **Value of `oof_refine` and `Lumbermark` Auto-$K$ ablation**: Removing `oof_refine` from `Hybrid (Genie)` degrades `Mean |ΔK|` from **`0.60` to `2.00`** (`Mean ARI`: `0.5066` $\to$ `0.4703`). Similarly, repeating blind `SWS + OOF` with `cutter = "lumbermark"` rescues `Lumbermark` from Fixed-$K$ outlier peeling—lifting `Hybrid + Lumbermark` from Fixed-$K$ `Med ARI 0.0156` to **`0.7016`** (`Mean |ΔK| = 2.00`, `Med MF1 = 0.7836`, `Mean ARI = 0.5407`, still beating `Leiden res = 1.0`, `mclust`, and standalone `HDBSCAN`).

---

### 3.6 Expanded $M = 15$ Pre-Registered Biomedical Suite: Statistical Power, No-Free-Lunch Boundaries & Confounder Auditing

Because $M = 5$ cohorts lack statistical power for omnibus rank tests (Section 3.3 Friedman $p = 0.171$), we pre-registered and evaluated **10 additional public UCI biomedical cohorts** (Kelly et al., 2023) under the exact same frozen Fixed-$K$ (`iter = 25`) and Blind Auto-$K$ (`k_max = 12`, `iter = 20`) protocols—bringing the dense suite to **$M = 15$ cohorts** spanning $D = 5$ to $D = 2{,}000$: `HCV Clinical Blood Panel` (`615×12, K=5`, UCI #571), `Parkinson's Vocal` (`195×22, K=2`, UCI #174), `New-Thyroid` (`215×5, K=3`, UCI #102), `E. coli Proteins` (`336×7, K=8`, UCI #39), `Yeast Proteins` (`1,484×8, K=10`, UCI #110), `Breast Tissue EIS` (`106×9, K=6`, UCI #192), `Vertebral Orthopedics` (`310×6, K=3`, UCI #212), `Cleveland Heart` (`303×13, K=2`, UCI #45), `Breast Cancer Coimbra` (`116×9, K=2`, UCI #451), and `TCGA Glioma Grading` (`839×23, K=2`, UCI #759).

#### Blind Unknown-$K$ Discovery Across All $M = 15$ Cohorts (Friedman ARI $\chi^2 = 14.62, \text{df} = 7, p = 0.0413$)

| Blind Unknown-$K$ Method ($M = 15$ Cohorts, `k_max = 12`) | Exact $K$ (`/15`) | Mean $\|\Delta K\|$ ($\downarrow$) | Median ARI | Median AMI | Median Macro-F1 | Mean ARI | ARI Mean Rank |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CLARIS Auto-K (Hybrid + Stage1-HDBSCAN)`** | `4/15` | **`2.07`** | **`0.2538`** | **`0.4479`** | **`0.5531`** | **`0.3222`** | `3.83` |
| **`CLARIS Auto-K (Hybrid + OOF)`** | **`5/15`** | **`2.07`** | `0.1860` | `0.3551` | `0.4550` | `0.3040` | `4.00` |
| `CLARIS Auto-K (Hybrid, no-OOF)` | `4/15` | `2.80` | `0.2268` | `0.3210` | `0.5256` | **`0.3222`** | `3.90` |
| `CLARIS Auto-K (UMAP + OOF)` | `4/15` | `2.87` | `0.1810` | `0.3861` | `0.4368` | `0.3050` | `4.90` |
| `CLARIS Auto-K (Hybrid + Stage1-Leiden)` | `3/15` | `2.87` | `0.1868` | `0.3205` | `0.5027` | `0.2984` | `4.57` |
| `PCA(30) + SNN + Leiden (res = 1.0)` | `1/15` | `3.33` | `0.2139` | `0.3296` | `0.5494` | `0.3044` | **`3.53`** |
| `PCA(30) + GMM / mclust (BIC, G = 2..12)` | `2/15` | `3.73` | `0.1541` | `0.2673` | `0.4547` | `0.2952` | `4.93` |
| `PCA(30) + HDBSCAN (minPts = 10)` | `3/15` | `4.27` | `0.0227` | `0.0954` | `0.3556` | `0.1496` | `6.33` |

Across all 15 cohorts (**Figure 4B**), **blind `SWS` Auto-$K$ achieves statistically significant Friedman ARI superiority ($\chi^2 = 14.62, \text{df} = 7, p = 0.0413$)** over standalone `HDBSCAN` (`Mean ARI 0.3222` vs. `0.1496`) and `mclust BIC` (`0.2952`), recovers exact $K$ **$5\times$ more often than default Leiden (`5/15` vs. `1/15`)**, cuts `Mean |ΔK|` from `3.33–4.27` down to **`2.07`**, and leads Median ARI (`0.2538`), Median AMI (`0.4479`), and Median Macro-F1 (`0.5531`).

![Figure 4: Parameter-free Stability-Weighted Silhouette (`SWS`) Auto-$K$ decomposition and $M = 15$ blind biomedical discovery frontier. (A) Empirical $\text{SWS}(K)$ curves ($k_{\max} = 12$) on TCGA Pan-Cancer ($K^* = 5$) and Breast Cancer FNA Cytology ($K^* = 2$), showing how normalized LOO margin collapses as soon as $K > K^*$ slices inside a coherent mode so $\text{SWS}(K)$ peaks cleanly at $K^*$ without penalty hyperparameters. (B) Cross-modality cluster-count error (Mean $|\Delta K|$) vs. Median ARI across all $M = 15$ pre-registered biomedical cohorts (Friedman ARI $\chi^2 = 14.62, p = 0.0413$), showing CLARIS's `SWS` Auto-$K$ methods (`Hybrid + Stage1-HDBSCAN`: `4/15` exact $K$, `Mean |ΔK| = 2.07`, `Med ARI = 0.254`; `Hybrid + OOF`: `5/15` exact $K$, `Mean |ΔK| = 2.07`) dominating the top-left Pareto-optimal blind discovery zone over untuned Leiden (`1/15`, `3.33`), `mclust` BIC (`2/15`, `3.73`), and standalone HDBSCAN (`3/15`, `4.27`).](figures/fig4_sws_autok.png)

#### Honest No-Free-Lunch Regime Analysis on Fixed-$K$ Tabular Cohorts ($M = 15$) & Confounder Exposure
When true $K$ is supplied across all 15 heterogeneous cohorts (including 8 low-dimensional $D \in [5, 13]$ clinical tables), omnibus Friedman tests show **no single fixed-$K$ clustering family dominates universally** (ARI $\chi^2 = 4.02, p = 0.856$; AMI $\chi^2 = 11.47, p = 0.176$; Macro-F1 $\chi^2 = 5.37, p = 0.717$). Instead, the 15 cohorts separate cleanly by geometry (**Figure 5C**):
- **Continuous multi-dimensional omics, histopathology & biomechanics (7/15 #1 ARI wins for CLARIS vs. 3 K-Means, 2 `mclust`, 2 Genie, 1 Leiden, 0 Ward):** CLARIS leads on `TCGA Pan-Cancer` (`1.0000`), `Dermatology` (`0.9368`), `Breast Cancer WDBC` (`0.7734`), **`Vertebral_Ortho` (`0.6356` Hybrid vs. `0.5256` `mclust` / `0.2114` K-Means)**, **`BreastTissue_EIS` (`0.4752` Hybrid vs. `0.3616` `mclust`)**, `Parkinsons_Vocal` (`0.1768` UMAP vs. `-0.0978` K-Means), and `BreastCancer_Coimbra` (`0.0778`).
- **Low-$D$ Gaussian ellipsoids & binary clinical indicator matrices:** Parametric `mclust` dominates 5-feature `New-Thyroid` (`ARI = 0.8933` vs. CLARIS `0.2138`), and linear `K-Means` leads binary-heavy `Cleveland Heart` (`0.4381` vs. `0.1072`) and `TCGA_Glioma_Grading` (`0.4691` vs. `0.0269`, where 20 of 23 features are binary 0/1 mutation indicators—though CLARIS's induced rule still isolates a `100%`-precision GBM gate `IDH1 < 1 AND ATRX < 1`).
- **Automated confounder exposure & 15-cohort Triage AUROC generalization:** On `HCV_Clinical_Panel`, every unsupervised method scores low ARI (`0.02–0.22`) against the 5 imbalanced liver-disease stages because patient `Sex` dominates blood-panel variance; CLARIS's TreeSHAP and IF-THEN gate (`Sex < 2 AND AST < 52.6`, `F1 = 0.991`, `cliff = TRUE`) **immediately exposes the sex confounder**, while its unsupervised LOO margin flags diseased Hepatitis/Fibrosis/Cirrhosis patients (`57%–63%` transitional vs. `15.2%` for Blood Donors) at **`Triage AUROC = 0.9703` (`PaCMAP`) / `0.9500` (`UMAP`)**. Across all 15 cohorts (**Figure 5C**), best-embedder Triage AUROC exceeds `0.50` on **14/15 cohorts**, exceeds `0.62` on **11/15 cohorts**, and reaches **`>= 0.70` on 8/15 cohorts (`>= 0.78` on 7/15)**—including all `7/7` cohorts where CLARIS ranks `#1` in Fixed-$K$ ARI (`TCGA 1.000`, `WDBC 0.984`, `Dermatology 0.954`, `Vertebral 0.855`, `BreastTissue 0.832`, `Parkinsons 0.781`, `Coimbra 0.710`) plus sex-confounded `HCV` (`0.970`), while `Mice` (`0.642`), `Heart` (`0.664`), and `New-Thyroid` (`0.626`) remain above random and orthogonal `Cardiotocography` (`0.266`) cleanly flags label-axis misalignment.

![Figure 5: Preprint v2 independent validation across FACS-sorted scRNA-seq, 4-donor batch integration, and the $M = 15$ pre-registered biomedical regime map. (A) Physically FACS-sorted scRNA-seq (zero marker-gating circularity): `CLARIS (PaCMAP + Lumbermark)` recovers `0.83%` `CD34+` HSPCs at `Rare F1 = 0.902` (`Triage AUROC = 0.993`) vs. `0.347` tuned Leiden and `0.044` default Leiden, while `CLARIS (Hybrid)` leads 8-type `Zhengmix8eq` (`Macro-F1 = 0.625`, `ARI = 0.406`, `Triage AUROC = 0.826`). (B) Multi-donor human pancreas (`Baron`, 4 donors, $N = 8{,}569$, 14 cell types): composing CLARIS downstream of `Harmony` reduces donor `BatchARI` $4\times$ (`0.158 -> 0.038`) and lifts `ARI = 0.931`, `Macro-F1 = 0.854`, and `< 1%` `Rare F1 = 0.664` (`2.5×` `Harmony + Leiden`). (C) Label-free unsupervised error-triage AUROC and Fixed-$K$ regime map across all $M = 15$ pre-registered biomedical cohorts, showing `8/15` cohorts at `AUROC >= 0.70` (`11/15 > 0.62`), every CLARIS Fixed-$K$ winner in the top 8, `HCV` confounder triage (`0.970`), and the orthogonal `Cardiotocography` boundary (`0.266`).](figures/fig5_v2_validation.png)

---

## 4. Discussion, Broader Feasibility & Limitations

### 4.1 Role as an Aid to Quantitative Biological & Clinical Research
CLARIS is designed as an **end-to-end hypothesis-generation and falsification pipeline**:
- **Zero-Python accessibility in R**: Native C++17 PaCMAP and inductive manifold indexing alongside `uwot`, `rnndescent`, `RSpectra`, `deadwood`, and `xgboost` integrate directly with `Seurat` (`claris_seurat()`) and `SingleCellExperiment` (`claris_sce()`), plus interactive offline HTML exploration (`claris_report()`).
- **Built-in falsifiability and clinical triage**: Combining `SWS Auto-K`, `compute_cluster_stability` (`Triage AUROC = 0.862–1.000` on aligned cohorts), `oof_refine`, and `audit_rule_cliff` warns researchers against over-clustering, separates discrete lineages from continuous transitions, and flags non-cliff splits (`Cardiotocography`, overlapping dermatoses).
- **Actionable experimental panels**: Contrastive Sibling TreeSHAP and depth-2 cliff-audited gates translate high-dimensional manifolds into testable 1–2 feature wet-lab or pathology rules (`SDPR >= 2.08 AND PF4 >= 3.29`, `GNLY >= 2.47 AND CD3D < 2.61`, `band_like_infiltrate >= 2 AND vacuolisation_basal_layer >= 1`).

### 4.2 Broader Cross-Domain Feasibility
Although motivated by biological discovery, the $O(N \cdot B \cdot c)$ consensus scaling (Appendix A.1: $31.29\text{ GiB}$ at $N = 20\text{M}$ vs. $\approx 3.2\text{ PB}$ for $N \times N$ matrices), exact 1D Fisher categorical subset splits, and cliff-audited rule induction make CLARIS directly feasible in non-biological domains requiring interpretable rare-regime discovery—including **industrial and aerospace telemetry fault diagnosis** (Appendix A.4), **automated rule discovery for anomaly and fraud/risk detection**, **large-scale behavioral segmentation**, and **astronomical or materials catalog discovery**.

### 4.3 Limitations & Practical Guidance
1. **Compute trade-off & large-scale tractability**: Running `iter = 20–25` stochastic manifold embeddings is slower than a single `PCA + SNN + Leiden` pass (`7–14s` vs. `0.1–0.3s` on $N \approx 1{,}000$). For rapid interactive exploration when resolution tuning is acceptable, `PCA + SNN + Leiden` remains faster; CLARIS shines when reproducibility, Auto-$K$, uncertainty triage, and biomarker rules justify seconds of compute. Crucially, unlike classical $O(N^2)$ consensus or pairwise-dissimilarity pipelines that confine researchers to studying a few hundred or a few thousand observations at a time, CLARIS's $O(N \cdot B \cdot c)$ linear-memory consensus encoding—paired with $O(N \log N)$ Dual-Tree MSTs (or $O(N \cdot k_{\text{nn}})$ Stage-1 Leiden) and inductive `predict()` projection—makes it practical to analyze large cohorts of tens of thousands to multi-million rows directly (`60,000`-row MNIST in `0.09 GiB` consensus RAM; `31.29 GiB` at $N = 20\text{M}$, Appendix A.1).
2. **Geometric vs. external-label alignment**: As `Cardiotocography` demonstrates, unsupervised clustering recovers *intrinsic geometric modes*, which may be orthogonal to an external clinical risk grading. In such settings, high bootstrap stability reflects geometric coherence rather than label accuracy; checking induced TreeSHAP drivers and `is_sharp_cliff` flags immediately exposes the mismatch.
3. **Mode, embedder & cutter selection**: On high-dimensional single-cell RNA-seq, use sparse `Hybrid` with `cutter = "leiden", consensus_cutter = "lumbermark"` (`Zhengmix8eq` #1, `PBMC 3k Rare F1 = 0.806`, and `Harmony + CLARIS` on 4-donor pancreas `ARI = 0.931`, `Rare F1 = 0.664`) or `PaCMAP + Lumbermark` for extreme `< 1%` isolated rare pockets (`Zheng_Rare_CD34 = 0.902`); on multi-donor scRNA-seq cohorts, integrate donor batches first (e.g., zero-Python `Harmony`) and pass the harmonized embedding to `claris()` while extracting IF-THEN rules on native genes; for blind `SWS Auto-K`, use **`Hybrid + Stage1-HDBSCAN`** (`M = 15` #1 Med ARI `0.254` / Med AMI `0.448`, `Mean |ΔK| = 2.07`) or **`Hybrid + OOF`** (`Exact K = 5/15`, `Mean |ΔK| = 2.07`); on very low-dimensional ($D \le 10$) Gaussian or binary-indicator clinical tables, classical parametric (`mclust`) or linear (`K-Means`) methods remain competitive baselines (`Section 3.6`); and enable **`CLARIS-Zoom` (`recurse = TRUE`)** when extreme 20:1 density imbalance (`sipu/unbalance`, `+0.293` ARI) masks nested modes (Appendix A.5).
4. **Post-clustering inference ("double-dipping") caveat**: Evaluating OOF XGBoost accuracy, TreeSHAP attributions, and IF-THEN rule metrics on the same feature matrix $X$ used to construct the clusters guards against overfitting the *explainer* to the labels, **not** against post-selection bias when testing whether clusters represent statistically distinct populations (Gao et al., 2024; Neufeld et al., 2024). Even partitioning a unimodal cloud can yield high OOF classification accuracy across the induced boundary; consequently, CLARIS's cliff audit (`cliff_ratio`) and LOO stability margins should be treated as **diagnostic falsification heuristics** for hypothesis generation, whereas formal $p$-values require independent validation cohorts or selective-inference / data-thinning tests.
5. **Exact mathematical identities vs. pragmatic heuristics**: Proposition 1 (inverse-prevalence MCA consensus kernel with exact missingness orthogonality), Proposition 2 (exact $O(N \cdot B \cdot K)$ LOO stability margin), and 1D Fisher categorical prefix optimality are exact algebraic results. By contrast, choosing $d = \lceil \log_2(D) \rceil$ (a low-dimensional spatial-tree sweet spot rather than an intrinsic manifold-dimension estimator) and maximizing $\text{SWS}(K)$ are empirically validated heuristics—and multi-threaded `rnndescent`/`uwot` optimization introduces minor run-to-run variance even under fixed seeds unless single-threaded execution is enforced.

---

## 5. Software & Data Availability

`claris v0.3.1` is archived on Zenodo (software DOI: [10.5281/zenodo.25393516](https://doi.org/10.5281/zenodo.25393516); archival preprint DOI: [10.5281/zenodo.25467488](https://doi.org/10.5281/zenodo.25467488)) and openly available as an installable zero-Python R/C++17 package at [https://github.com/tanopereira/claris](https://github.com/tanopereira/claris) (and via R-universe at [https://tanopereira.r-universe.dev](https://tanopereira.r-universe.dev)), together with deterministic scripts reproducing every biomedical cohort evaluation (Section 3) and scalability/geometric benchmark (Appendix A). All benchmark datasets evaluated in this work are publicly accessible from 10x Genomics, GEO (`GSE84133`), the UCI Machine Learning Repository, `palmerpenguins` (Horst et al., 2020), `mlbench` (Leisch & Dimitriadou, 2026), and the `clustering-data-v1` benchmark archive (Gagolewski, 2022).

---

## References

- 10x Genomics (2016). *3k PBMCs from a Healthy Donor*. Public single-cell transcriptomics dataset.
- Ayres-de-Campos, D., Bernardes, J., Garrido, A., Marques-de-Sá, J., & Pereira-Leite, L. (2000). *SisPorto 2.0: a program for automated analysis of cardiotocograms*. Journal of Maternal-Fetal Medicine, 9(5), 311–318 (UCI #193).
- Baron, M., Veres, A., Wolock, S. L., Faust, A. L., Gaujoux, R., Vetere, A., Ryu, J. H., Wagner, B. K., Shen-Orr, S. S., Klein, A. M., Melton, D. A., & Yanai, I. (2016). *A single-cell transcriptomic map of the human and mouse pancreas reveals inter- and intra-cell population structure*. Cell Systems, 3(4), 346–360 (`GSE84133`).
- Campello, R. J. G. B., Moulavi, D., & Sander, J. (2013). *Density-based clustering based on hierarchical density estimates*. In *PAKDD 2013*, Lecture Notes in Computer Science, 7819, 160–172.
- Catlett, J. (1992). *Statlog (Shuttle)* [Dataset]. UCI Machine Learning Repository (UCI #148). `doi:10.24432/C5WS31`.
- Chen, T., & Guestrin, C. (2016). *XGBoost: A scalable tree boosting system*. In *Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 785–794).
- Coifman, R. R., & Lafon, S. (2006). *Diffusion maps*. Applied and Computational Harmonic Analysis, 21(1), 5–30.
- Demšar, J. (2006). *Statistical comparisons of classifiers over multiple data sets*. Journal of Machine Learning Research, 7, 1–30.
- Dong, W., Moses, C., & Li, K. (2011). *Efficient k-nearest neighbor graph construction for generic similarity measures*. In *Proceedings of the 20th International Conference on World Wide Web (WWW)* (pp. 577–586).
- Duò, A., Robinson, M. D., & Soneson, C. (2018). *A systematic performance evaluation of clustering methods for single-cell RNA-seq data*. F1000Research, 7, 1141.
- Fisher, W. D. (1958). *On grouping for maximum homogeneity*. Journal of the American Statistical Association, 53(284), 789–798.
- Fred, A. L. N., & Jain, A. K. (2005). *Combining multiple clusterings using evidence accumulation*. IEEE Transactions on Pattern Analysis and Machine Intelligence, 27(6), 835–850.
- Gagolewski, M. (2021). *genieclust: Fast and robust hierarchical clustering*. SoftwareX, 15, 100722.
- Gagolewski, M. (2022). *A framework for benchmarking clustering algorithms*. SoftwareX, 20, 101270 (`clustering-data-v1` v1.2.0).
- Gagolewski, M. (2026a). *lumbermark: Resistant Clustering via Chopping Up Mutual Reachability Minimum Spanning Trees*. R package version 0.9.1. `doi:10.32614/CRAN.package.lumbermark`.
- Gagolewski, M. (2026b). *deadwood: Outlier Detection via Pruning Mutual Reachability Minimum Spanning Trees*. R package version 0.9.2. `doi:10.32614/CRAN.package.deadwood`.
- Gao, L. L., Bien, J., & Witten, D. (2024). *Selective inference for hierarchical clustering*. Journal of the American Statistical Association, 119(545), 332–342.
- Guo, C., Pleiss, G., Sun, Y., & Weinberger, K. Q. (2017). *On calibration of modern neural networks*. In *Proceedings of the 34th International Conference on Machine Learning (ICML)*, PMLR 70, 1321–1330.
- Güvenir, H. A., Demiröz, G., & İlter, N. (1998). *Learning differential diagnosis of erythemato-squamous diseases using voting feature intervals*. Artificial Intelligence in Medicine, 13(3), 147–165 (UCI #33).
- Hahsler, M., Piekenbrock, M., & Doran, D. (2019). *dbscan: Fast density-based clustering with R*. Journal of Statistical Software, 91(1), 1–30. `doi:10.18637/jss.v091.i01`.
- Heidarian, A., & Dinneen, M. J. (2016). *A hybrid geometric approach for measuring similarity level among documents and document clustering*. In *IEEE Second International Conference on Big Data Computing Service and Applications (BigDataService)* (pp. 142–151).
- Hendrycks, D., & Gimpel, K. (2017). *A baseline for detecting misclassified and out-of-distribution examples in neural networks*. In *International Conference on Learning Representations (ICLR)*.
- Higuera, C., Gardiner, K. J., & Cios, K. J. (2015). *Self-organizing feature maps identify proteins critical to learning in a mouse model of Down syndrome*. PLOS ONE, 10(6), e0129126 (UCI #342).
- Horst, A. M., Hill, A. P., & Gorman, K. B. (2020). *palmerpenguins: Palmer Archipelago (Antarctica) penguin data*. R package. `doi:10.5281/zenodo.3960218`.
- Hubert, L., & Arabie, P. (1985). *Comparing partitions*. Journal of Classification, 2(1), 193–218.
- Kelly, M., Longjohn, R., & Nottingham, K. (2023). *The UCI Machine Learning Repository* (Datasets #39, #45, #102, #110, #174, #192, #212, #451, #571, #759). `https://archive.ics.uci.edu`.
- Korsunsky, I., Millard, N., Fan, J., Slowikowski, K., Zhang, F., Wei, K., Baglaenko, Y., Brenner, M., Loh, P.-r., & Raychaudhuri, S. (2019). *Fast, sensitive and accurate integration of single-cell data with Harmony*. Nature Methods, 16(12), 1289–1296.
- Kuhn, H. W. (1955). *The Hungarian method for the assignment problem*. Naval Research Logistics Quarterly, 2(1–2), 83–97.
- Leisch, F., & Dimitriadou, E. (2026). *mlbench: Machine Learning Benchmark Problems*. R package version 2.1-11. `doi:10.32614/CRAN.package.mlbench`.
- Lundberg, S. M., et al. (2020). *From local explanations to global understanding with explainable AI for trees*. Nature Machine Intelligence, 2(1), 56–67.
- McInnes, L., Healy, J., & Melville, J. (2018). *UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction*. arXiv:1802.03426.
- Monti, S., Tamayo, P., Mesirov, J., & Golub, T. (2003). *Consensus clustering: A resampling-based method for class discovery and visualization of gene expression microarray data*. Machine Learning, 52(1–2), 91–118.
- Moon, K. R., et al. (2019). *Visualizing structure and transitions in high-dimensional biological data*. Nature Biotechnology, 37(12), 1482–1492.
- Neufeld, A., Gao, L. L., Popp, J., Battle, A., & Witten, D. (2024). *Inference after latent variable estimation for single-cell RNA sequencing data*. Biostatistics, 25(1), 270–287.
- Rousseeuw, P. J. (1987). *Silhouettes: a graphical aid to the interpretation and validation of cluster analysis*. Journal of Computational and Applied Mathematics, 20, 53–65.
- Satija, R., Farrell, J. A., Gennert, D., Schier, A. F., & Regev, A. (2015). *Spatial reconstruction of single-cell gene expression data*. Nature Biotechnology, 33(5), 495–502.
- Scrucca, L., Fraley, C., Murphy, T. B., & Raftery, A. E. (2023). *Model-Based Clustering, Classification, and Density Estimation Using mclust in R*. Chapman and Hall/CRC. `doi:10.1201/9781003277965`.
- Street, W. N., Wolberg, W. H., & Mangasarian, O. L. (1993). *Nuclear feature extraction for breast tumor diagnosis*. IS&T/SPIE Electronic Imaging, 1905, 861–870 (UCI #17).
- Traag, V. A., Waltman, L., & van Eck, N. J. (2019). *From Louvain to Leiden: guaranteeing well-connected communities*. Scientific Reports, 9, 5233.
- Vinh, N. X., Epps, J., & Bailey, J. (2010). *Information theoretic measures for clusterings comparison: Variants, properties, normalization and correction for chance*. Journal of Machine Learning Research, 11, 2837–2854.
- Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). *Understanding how dimension reduction tools work: An empirical approach to deciphering t-SNE, UMAP, TriMap, and PaCMAP for data visualization*. Journal of Machine Learning Research, 22(201), 1–73.
- Ward, J. H., Jr. (1963). *Hierarchical grouping to optimize an objective function*. Journal of the American Statistical Association, 58(301), 236–244.
- Weinstein, J. N., et al. (2013). *The Cancer Genome Atlas Pan-Cancer analysis project*. Nature Genetics, 45(10), 1113–1120 (UCI #401).
- Wolf, F. A., Angerer, P., & Theis, F. J. (2018). *SCANPY: large-scale single-cell gene expression data analysis*. Genome Biology, 19, 15.
- Zelnik-Manor, L., & Perona, P. (2004). *Self-tuning spectral clustering*. Advances in Neural Information Processing Systems, 17, 1601–1608.
- Zheng, G. X. Y., Terry, J. M., Belgrader, P., Ryvkin, P., Bent, Z. W., Wilson, R., Ziraldo, S. B., Wheeler, T. D., McDermott, G. P., Zhu, J., et al. (2017). *Massively parallel digital transcriptional profiling of single cells*. Nature Communications, 8, 14049.

---

## Appendix A: General Scalability, Non-Biological & Synthetic Stress Benchmarks

> **Wall-Clock Timing Note**: Runtimes (`Time (s)*`) across Appendices A.1–A.4 were collected under `claris v0.3.1` while concurrent heavy background processes were active on the host machine; thread-pool contention disproportionately slows multi-threaded manifold runs, so timings should be treated as indicative rather than dedicated-hardware measurements.

### A.1 Full 60,000-Row MNIST (Fixed-$K$ & `SWS` Auto-$K$) and $60\text{K} \to 20\text{M}$ Memory Scaling

To test high-dimensional manifold accuracy and linear memory scaling, we evaluate all **60,000 training images** from Gagolewski's `mnist/digits70k` (`v1.2.0`, `D = 651` active pixels, `K = 10`, `Total warnings: 0`, exact 1-to-1 bipartite matching accuracy):

| Scale (N) | Dense N × N float64 Dissimilarity | CLARIS N × 20 + N × 200 (`iter = 20, K = 10`) | Reduction Factor |
| :--- | :---: | :---: | :---: |
| N = 60,000 (MNIST-60K) | 26.82 GiB | **0.09 GiB** | ≈ 286× |
| N = 20,000,000 | 2,980,232 GiB (≈ 3.2 PB) | **31.29 GiB** | ≈ 95,238× |

#### Fixed-$K$ (`K = 10` Supplied)
| Method | `K_pred` | ARI | NMI | 1-to-1 Accuracy | Minority F1 | Time (s)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **CLARIS-Flat (One-Hot `tsss`, `iter=20`)** | **10** | **0.9239** | **0.9118** | **96.48%** | 0.9604 | 211.81 |
| PCA(50) + SNN + Leiden (Raw `/255`, `tuned-K`) | 10 | 0.9187 | 0.9055 | 96.22% | 0.9571 | 35.06 |
| **CLARIS-Flat (MCA + OOF, `iter=20`)** | **10** | 0.8995 | 0.8949 | 95.29% | 0.9612 | 226.24 |
| PCA(50) + SNN + Leiden (Raw `/255`, `res=1.0`) | 12 | 0.8503 | 0.8713 | 86.07% | 0.9566 | 7.01 |
| CLARIS-Flat (MCA, `no-OOF`, `iter=20`) | **10** | 0.8414 | 0.8658 | 92.40% | **0.9613** | 211.49 |
| PCA(50) + SNN + Leiden (Z-Scaled, `tuned-K`) | 11 | 0.8212 | 0.8314 | 89.12% | 0.8936 | 34.36 |
| PCA(50) + K-Means (Raw `/255`) | 10 | 0.3605 | 0.4900 | 51.32% | 0.2767 | 36.04 |
| PCA(50) + K-Means (Z-Scaled) | 10 | 0.3228 | 0.4330 | 50.02% | 0.4000 | 39.41 |
| PCA(50) + Direct Genie (Raw `/255`) | 10 | 0.3005 | 0.6417 | 49.95% | 0.5830 | 14.28 |

#### Unknown-$K$ (`SWS` Auto-$K$, `K = 10` Not Supplied)
| Method | `K_pred` (`K=10`) | ARI | NMI | 1-to-1 Accuracy | Minority F1 | Time (s)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **CLARIS-Flat (MCA `no-OOF`, `k<=15`)** | **10** | **0.9250** | **0.9125** | **96.54%** | **0.9627** | 357.43 |
| **CLARIS-Flat (MCA + OOF, `k<=15`)** | **10** | **0.9250** | **0.9125** | **96.54%** | 0.9624 | 360.58 |
| **CLARIS-Flat (MCA + OOF, `k<=20`)** | **10** | **0.9250** | 0.9124 | **96.54%** | 0.9616 | 456.37 |
| **CLARIS-Flat (One-Hot `tsss`, `k<=15`)** | **10** | 0.9245 | 0.9122 | 96.51% | 0.9616 | 355.87 |
| PCA(50) + SNN + Leiden (Raw `/255`, `res=1.0`) | 13 | 0.8552 | 0.8722 | 87.42% | 0.7884 | 6.93 |
| PCA(50) + SNN + Leiden (Z-Scaled, `res=1.0`) | 18 | 0.6558 | 0.7570 | 66.68% | 0.6834 | 8.21 |

Under Fixed-$K$, One-Hot `tsss` leads on strictly balanced 10-digit classes (`96.48%` accuracy, `0.9239` ARI vs. tuned Leiden `0.9187`), whereas MCA's $1/p_\ell$ rare-cluster upweighting (Proposition 1) achieves the highest Minority-F1 (`0.9612–0.9613`, with `MCA + OOF` reaching `95.29%` accuracy). Under blind **`SWS` Auto-$K$**, **every CLARIS configuration recovers exact `K = 10/10` at `96.51%–96.54%` unsupervised accuracy (`0.9245–0.9250` ARI, `MinF1 = 0.9616–0.9627`)**—invariant across consensus encoding (`MCA` vs. One-Hot `tsss`), OOF refinement (`no-OOF` vs. `+ OOF`), and upper ceiling (`k_max = 15` vs. `k_max = 20`).

### A.2 Gagolewski `clustering-data-v1` Geometric Suite & `PCA + SNN + Leiden`

Evaluated across six datasets from `clustering-data-v1` (`v1.2.0`; Gagolewski, 2022) plus nuisance-dominated `Nested_Micro-5` (`14` `sd = 4.0` nuisance columns; `iter = 25`, `Total warnings: 0`, excluding ground-truth noise label `0`):

| Dataset (`N, D, K`) | PCA + KMeans | Direct Genie | Direct Lumbermark | PCA + SNN + Leiden (`res=1.0`) | PCA + SNN + Leiden (`tuned-K`) | CLARIS-Flat (Genie) | CLARIS-Zoom (Lumbermark) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `fcps/atom` (`800, 3, 2`) | 0.1778 | **1.0000** | **1.0000** | 0.2582 (`K=9`) | **1.0000** (`K=2`) | **1.0000** | **1.0000** |
| `fcps/chainlink` (`1000, 3, 2`) | -0.0007 | **1.0000** | **1.0000** | 0.1266 (`K=16`) | **1.0000** (`K=2`) | -0.0008 | 0.2222 |
| `sipu/unbalance` (`6500, 2, 8`) | 0.7398 | 0.6164 | **0.9999** | 0.2329 (`K=24`) | 0.6067 (`K=10`) | 0.6183 | 0.9113 |
| `other/hdbscan` (`2309, 2, 6`) | 0.7143 | 0.7084 | 0.0000 | 0.5064 (`K=18`) | **0.8467** (`K=7`) | 0.4992 | 0.6856 |
| `uci/wdbc` (`569, 30, 2`) | 0.6707 | 0.4302 | 0.0097 | 0.3030 (`K=6`) | **0.7008** (`K=2`) | 0.4860 | -0.0195 |
| `uci/statlog` (`2310, 18, 7`) | **0.4639** | 0.4386 | 0.0010 | 0.4368 (`K=19`) | 0.3246 (`K=7`) | 0.2891 | 0.2214 |
| `Nested_Micro-5` (`1000, 18, 5`) | 0.0240 | 0.0948 | -0.0060 | 0.0340 (`K=6`) | 0.0377 (`K=6`) | **0.5913** | 0.5750 |
| **Median ARI / Mean ARI (7 sets)** | `0.4639` / `0.3985` | `0.6164` / `0.6126` | `0.0097` / `0.4292` | `0.2582` / `0.2711` | **`0.7008` / `0.6452`** (`NMI=0.702`) | `0.4992` / `0.4976` | `0.5750` / `0.5137` (`NMI=0.641`) |

Across these seven low-dimensional geometric and nuisance-stress suites, `CLARIS-Zoom (Lumbermark)` reaches `1.0000` on `fcps/atom`, lifts `sipu/unbalance` to `0.9113` (beating tuned Leiden `0.6067` by `+0.305` ARI), and rescues `Direct Lumbermark` on noisy `other/hdbscan` ($0.0000 \to 0.6856$), while `CLARIS-Flat (Genie)` sweeps **`#1` on nuisance-dominated `Nested_Micro-5` (`0.5913` vs. tuned Leiden `0.0377`)**; meanwhile, resolution-tuned `PCA + SNN + Leiden` leads overall on the 2D/3D Euclidean manifold subset (`0.7008` Median ARI), whereas untuned `Leiden (res = 1.0)` over-fragments every benchmark (`0.2582` Median ARI) and UMAP-only `fcps/chainlink` is resolved cleanly by switching embedder to pure-C++ `PaCMAP` or `Diffusion` (`1.0000`, Appendix A.3).

### A.3 Zero-Python Embedder Modularity Ablation (`UMAP` vs. Pure-C++ `PaCMAP` vs. `Diffusion` vs. `Hybrid`)

Holding the consensus engine, $d = \lceil \log_2(D) \rceil$ projection, `oof_refine = FALSE`, and within-dataset MST cutter (`genie` vs. `lumbermark`) and `local_scale` fixed across all four embedders (`iter = 20`, `Total warnings: 0`, zero Python):

| Dataset (`N, D, K`) | `UMAP` (ARI) | `PaCMAP` Pure-C++ (ARI) | `Diffusion` Pure-C++ (ARI) | `Hybrid` Mixed (ARI) |
| :--- | :---: | :---: | :---: | :---: |
| `fcps/chainlink` (`1000, 3, 2`) | 0.4040 (`7.83s`) | **1.0000** (`1.79s`) | **1.0000** (`0.95s`) | 0.9920 (`3.69s`) |
| `sipu/unbalance` (`6500, 2, 8`, non-rec.) | 0.0724 (`15.83s`) | **0.7858** (`12.77s`) | -0.0031 (`5.64s`) | 0.0645 (`12.57s`) |
| `uci/wdbc` (`569, 30, 2`) | **0.7607** (`11.41s`) | 0.1381 (`2.58s`) | 0.3092 (`1.15s`) | 0.3291 (`4.52s`) |
| `Nested_Micro-5` (`1000, 18, 5`) | **0.9237** (`11.72s`) | 0.5794 (`3.16s`) | 0.9214 (`1.58s`) | 0.9208 (`4.27s`) |
| **Median ARI / Mean ARI (`Mean Time*`)** | `0.5824` / `0.5402` (`11.70s`) | **`0.6826` / `0.6258`** (`5.08s`) | `0.6153` / `0.5569` (`2.33s`) | `0.6250` / `0.5766` (`6.26s`) |

Pure-C++ `PaCMAP` ranks `#1` overall (`Median ARI = 0.6826`, `5.08s` mean runtime—$2.3\times$ faster than UMAP), resolving single-pass UMAP's interlocking-ring (`fcps/chainlink`: `1.0000` vs. `0.4040`) and non-recursive density-imbalance (`sipu/unbalance`: `0.7858` vs. `0.0724`) bottlenecks. Eigenvalue-weighted `Lazy Diffusion Maps` (Section 2.2) reaches `1.0000` on `fcps/chainlink` and `0.9214` on `Nested_Micro-5` in just `2.33s` mean runtime (`Median ARI = 0.6153`), `UMAP` leads on `uci/wdbc` (`0.7607`) and `Nested_Micro-5` (`0.9237`), and `Hybrid` ranks `#2` (`0.6250`) while anchoring blind `SWS` Auto-$K$ (`Mean |ΔK| = 0.60`, Section 3.5).

### A.4 Mixed-Unit, Spacecraft Telemetry & Heavy-Tailed Stress Suite

We evaluate four datasets spanning real physical units, imbalanced spacecraft telemetry, nested sub-regimes, and heavy-tailed Student-$t_3$ distractors (`iter = 12`, `Total warnings: 0`): `PalmerPenguins` ($N=344, D=4, K=3$, smallest class `20.1%`; Horst et al., 2020), `NASA_Shuttle` ($N=1{,}500, D=9, K=4$, smallest class `3.0%`; Catlett, 1992; UCI #148), `Nested_Micro-6` ($N=1{,}200, D=12, K=6$, smallest classes `3.3%` and `5.0%`), and `HeavyTail_t3` ($N=900, D=14, K=4$, 6 Student-$t_3$ noise columns, smallest class `3.9%`).

#### Fixed-$K$ Comparison (True $K$ Supplied to All Eight Methods)

| Method (Fixed-$K$) | ARI Mean Rank | Median ARI | Mean Regret | `PalmerPenguins` ($K=3$) | `NASA_Shuttle` ($K=4$) | `Nested_Micro-6` ($K=6$) | `HeavyTail_t3` ($K=4$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Single UMAP + Lumbermark | **2.25** | **0.9531** | **0.0760** | **0.9313** | 0.2565 | **0.9750** | 0.9866 |
| Ward.D2 (Z-Scaled) | 2.75 | 0.8783 | 0.0974 | 0.9062 | 0.4012 | 0.8722 | 0.8844 |
| K-Means (Z-Scaled) | 3.88 | 0.8122 | 0.1473 | 0.7803 | 0.2399 | 0.8442 | **1.0000** |
| **CLARIS-Flat** | 4.00 | 0.6513 | 0.1934 | 0.5073 | **0.5473** | 0.8700 | 0.7553 |
| PCA + K-Means | 4.38 | 0.7026 | 0.1900 | 0.7803 | 0.4575 | 0.8309 | 0.6250 |
| PAM / K-Medoids (Z-Scaled) | 5.00 | 0.7625 | 0.1972 | 0.7624 | 0.3208 | 0.8192 | 0.7626 |
| **CLARIS-Zoom** | 6.25 | 0.5316 | 0.3182 | 0.5058 | 0.1968 | 0.9210 | 0.5573 |
| K-Means (Raw) | 7.50 | 0.2767 | 0.5234 | 0.3157 | 0.2377 | 0.2305 | 0.5763 |

When true $K$ is known at a low replicate budget (`iter = 12`, `cutter = "lumbermark"`), `CLARIS-Flat` ranks `#1` on imbalanced `NASA_Shuttle` (`0.5473` vs. `Single UMAP + Lumbermark` `0.2565`) and `CLARIS-Zoom` achieves `0.9210` on `Nested_Micro-6`, while `Single UMAP + Lumbermark` and `Ward.D2` lead on the low-dimensional synthetic and `PalmerPenguins` benchmarks (where `CLARIS-Flat` converges to `0.9387` ARI at $B = 30\text{–}50$, Appendix A.4.2).

#### A.4.1 Unknown-$K$ (`SWS` Auto-$K$): Effect of `min_cluster_frac` Across All Four Datasets

Next, we hide true $K$ (`k_max = K_true + 3`, `cutter = "lumbermark"`, `iter = 12`) and vary only `min_cluster_frac`—the minimum cluster size as a fraction of $N$ (`0.05` = `5%` default vs. `0.02` = `2%`). Each dataset cell reports `ARI (predicted K)`:

| Auto-$K$ Mode | `min_cluster_frac` | Median ARI | `PalmerPenguins` (True $K=3$, `20%` min.) | `NASA_Shuttle` (True $K=4$, `3.0%` min.) | `Nested_Micro-6` (True $K=6$, `3.3%` min.) | `HeavyTail_t3` (True $K=4$, `3.9%` min.) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `CLARIS-Flat` | `0.05` *(default)* | 0.8376 | **0.7941** (`K=4`) | 0.2145 (`K=3`) | 0.8911 (`K=4`) | 0.8810 (`K=3`) |
| `CLARIS-Flat` | `0.02` | **0.8959** | **0.7941** (`K=4`) | 0.2145 (`K=3`) | **0.9977 (`K=6`)** | **1.0000 (`K=4`)** |
| `CLARIS-Zoom` | `0.05` *(default)* | 0.3896 | 0.6456 (`K=2`) | 0.2459 (`K=2`) | 0.2834 (`K=3`) | 0.4959 (`K=2`) |
| `CLARIS-Zoom` | `0.02` | 0.4715 | 0.6456 (`K=2`) | **0.2974** (`K=7`) | 0.2834 (`K=3`) | 0.7351 (**`K=4`**) |

The effect matches the prevalence of the smallest true class in each dataset:
- On `PalmerPenguins` (smallest species `20.1% > 5%`), changing `min_cluster_frac` from `0.05` to `0.02` has zero effect (`0.7941` and `0.6456` ARI).
- On `Nested_Micro-6` (`3.3%` smallest class) and `HeavyTail_t3` (`3.9%` smallest class), the default `5%` floor rejects any cut containing `< 5%` clusters, forcing `SWS` to stop at `K = 3–4`. Lowering `min_cluster_frac` to `0.02` (`2%`) allows `SWS` to evaluate those candidate cuts, recovering exact `K = 6` (`0.9977` ARI) on `Nested_Micro-6` and exact `K = 4` (`1.0000` ARI) on `HeavyTail_t3` under `CLARIS-Flat` (lifting Median ARI across the four datasets from `0.8376` to `0.8959`).

#### A.4.2 Bootstrap Ensemble Convergence ($B = 1 \to 50$ Replicates)

Finally, sweeping bootstrap replicate count $B$ from `1` to `50` on default `CLARIS-Flat` ($\rho = 0.68$ subsample fraction per run) shows how quickly unsampled rows vanish and partitions stabilize relative to a $B = 50$ reference run:

| Bootstrap Replicates ($B$) | Median Unsampled Rows | `PalmerPenguins` ARI | `NASA_Shuttle` ARI | `Nested_Micro-6` (Auto-$K$) ARI | Median ARI (3 sets) | Median ARI vs. $B=50$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1` | 32.00% | 0.4601 | 0.0709 | 0.0151 (`K=2`) | 0.0709 | 0.0207 |
| `8` | 0.07% | 0.9206 | 0.1467 | 0.4249 (`K=2`) | 0.4249 | 0.3501 |
| `12` | **0.00%** | 0.7982 | 0.6051 | 0.6206 (`K=3`) | 0.6206 | 0.7950 |
| `20` | **0.00%** | 0.5073 | **0.6072** | 0.6061 (`K=3`) | 0.6061 | 0.5571 |
| `30` | **0.00%** | **0.9387** | 0.0337 | **0.9050 (`K=6`)** | **0.9050** | 0.8812 |
| `50` | **0.00%** | **0.9387** | 0.4974 | 0.7981 (`K=5`) | 0.7981 | **1.0000** |

Every observation is sampled at least once by $B = 12$ (`0.00%` unsampled across all three datasets), with `PalmerPenguins` converging to `0.9387` ARI by $B = 30\text{–}50$ and `Nested_Micro-6` Auto-$K$ resolving all six nested populations (`0.9050` ARI) at $B = 30$.

### A.5 What Happens When We Recurse? (`CLARIS-Flat` vs. `CLARIS-Zoom`)

To characterize when recursive frontier zooming (`recurse = TRUE`, Section 2.4) helps versus when single-pass `CLARIS-Flat` (`recurse = FALSE`, default) is preferable, we compared both modes across all six biomedical cohorts (`iter = 20`, `Total warnings: 0`, `min_gap_ratio = 1.5`) alongside the imbalanced and telemetry benchmarks from Appendices A.2 and A.4 (using UMAP-based `Flat` `UMAP+OOF` uniformly across all five dense biomedical Auto-$K$ rows for an apples-to-apples comparison against UMAP-based `CLARIS-Zoom`):

| Dataset (Regime) | `Flat` Fixed-$K$ | `Zoom` Fixed-$K$ | `Flat` Auto-$K$ (`K / ARI`)\* | `Zoom` Auto-$K$ (`K / ARI`) | Zoom Leaves / Run | Empirical Regime Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`sipu/unbalance`** *(20:1 imbalanced density, App. A.2)* | `0.6183` | **`0.9113`** | — | — | ~8–10 | **Zoom wins (+0.293)**: isolates tiny dense pockets masked by 20× macro blobs |
| **`NASA_Shuttle`** *(imbalanced spacecraft telemetry, App. A.4)* | **`0.5473`** | `0.1968` | `3/4` / `0.2145` *(frac=0.05)* | `7/4` / **`0.2974`** *(frac=0.02)* | ~7–9 | **Flat wins Fixed-$K$ (+0.351)**; Zoom edges Auto-$K$ at `frac=0.02` |
| **`TCGA Pan-Cancer`** *(crisp 5-class bulk RNA-seq)* | **`1.0000`** | `0.8356` | `5/5` / `0.8356` | `5/5` / `0.8356` | `11.8` | **Flat wins Fixed-$K$ (+0.164)**; tie under UMAP Auto-$K$ (`5/5`) |
| **`Breast Cancer`** *(2-class clinical cytology)* | `0.4964` | **`0.5024`** | **`2/2` / `0.7544`** | `2/2` / `0.5024` | `9.9` | **Flat wins Auto-$K$ (+0.252)**; SWS + OOF collapses `9.9` leaves to exact `K = 2` |
| **`Dermatology`** *(small $N = 366$, 6 overlapping classes)* | `0.9309` | **`0.9556`** | `4/6` / `0.7515` | **`5/6` / `0.8629`** | `14.3` | **Zoom wins (+0.025 Fixed, +0.111 Auto)**: child re-scaling separates SD/PR overlap |
| **`Mice Proteomics`** *(overlapping 8-class proteomics)* | `0.1949` | **`0.2243`** | `7/8` / **`0.2344`** | **`8/8`** / `0.2243` | `23.0` | **Near tie**; noisy overlapping clouds trigger `23` leaves (`8/8` K) |
| **`Cardiotocography`** *(axis-misaligned clinical grades)* | `-0.0309` | `-0.1175` | `6/3` / `0.0165` | `6/3` / `0.0598` | `13.0` | **Flat / Zoom near 0**: recursion cannot resolve label-axis orthogonality |
| **`10x PBMC 3k`** *(sparse scRNA-seq, `K = 9`, Mean F1)* | **`0.6830–0.7456`** | `0.5307` (`Plt = 0.019`) | `K = 2–3` | `K = 3` (`0.3639`) | `3.4` | **Flat wins (+0.15–0.21)**: gap gate halts early (`3.4` leaves) on continuous T/myeloid manifolds |

*\*Note: All five dense biomedical rows in the `Flat` Auto-$K$ column report `UMAP+OOF` (`Genie`, Section 3.5) uniformly to match UMAP-based `CLARIS-Zoom`; switching `Flat` Auto-$K$ to `Hybrid+OOF` (`Genie`) achieves `5/5, ARI = 0.8554` on `TCGA Pan-Cancer`, `5/6, ARI = 0.8509` on `Dermatology`, and `2/3, ARI = 0.1293` on `Cardiotocography` (Section 3.5).*

**Practical Takeaway**: Because direct $d = \lceil \log_2(D) \rceil$ projection already avoids 2D/3D crowding, **single-pass `CLARIS-Flat` (`recurse = FALSE`) should remain the default** on standard clinical, high-dimensional bulk/single-cell RNA-seq, and telemetry cohorts—where it is $3\text{–}5\times$ faster and avoids over-fragmentation on sparse or continuous manifolds (`TCGA`, `Breast Cancer`, `PBMC 3k`, `NASA_Shuttle`). Enable **`CLARIS-Zoom` (`recurse = TRUE`)** specifically when **extreme density imbalance (20:1) or fine overlapping sub-structure** benefits from child-level robust re-scaling (`sipu/unbalance`, `Dermatology`, `Nested_Micro-6`).
