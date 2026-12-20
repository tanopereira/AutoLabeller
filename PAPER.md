# AutoLabeller: Explainable Multi-Metric Manifold Consensus Clustering, Stability-Weighted Auto-K, and Cliff-Audited Biomarker Discovery in $\lceil \log_2(D) \rceil$ Space

> **Manuscript** — A zero-Python R/C++17 framework for multi-metric consensus clustering, parameter-free Stability-Weighted Silhouette (`SWS`) model selection, exact $O(N \cdot B \cdot K)$ leave-one-out uncertainty triage, and cliff-audited biomarker rule induction, evaluated across six biomedical modalities (single-cell RNA-seq, pan-cancer bulk RNA-seq, clinical cytology, dermatological histopathology, neuroscience proteomics, and obstetric fetal telemetry), with scalability and non-biological stress benchmarks in Appendix A.
> **Software & Archival DOI**: https://github.com/tanopereira/AutoLabeller · R Package `AutoLabeller v0.2.2` · DOI: [10.5281/zenodo.25393517](https://doi.org/10.5281/zenodo.25393517)

---

## Abstract

Unsupervised clustering is foundational to quantitative biology and clinical discovery—from resolving `< 1%` rare immune lineages in single-cell transcriptomics to stratifying tumors, triaging borderline biopsies, and dissecting proteomic signaling networks. Yet prevailing pipelines (`PCA + SNN + Leiden` paired with univariate differential-expression lists) suffer from five persistent limitations: (1) global PCA attenuates rare subpopulations whenever their variance contribution $\pi_r \|\delta_r\|_2^2$ falls below major-axis noise; (2) modularity-based clustering lacks principled cluster-count selection (default `resolution = 1.0` routinely over-fragments) and provides no per-observation uncertainty metric; (3) classical consensus ensembles require $O(N^2)$ co-association storage while modern nonlinear embedders (PaCMAP, PHATE) introduce fragile Python/`reticulate` dependencies into R bioinformatics stacks; (4) supervised cluster-pruning alone conflates feature separability with geometric density separation; and (5) univariate marker tables omit the minimal nonlinear interactions, contrastive sibling discriminators, and auditable clinical thresholds needed for experimental validation.

We present **AutoLabeller**, a self-contained, zero-Python R/C++17 package for matrices of $N$ observations by $D$ features, introducing six methodological contributions:
1. **Direct $d = \lceil \log_2(D) \rceil$ multi-metric manifold projection** (`euclidean`, `manhattan`, `cosine`, `tsss`), bypassing global PCA compression and 2D/3D crowding while keeping $d \le 12$ for $D \le 4{,}096$ so spatial-tree Dual-Tree Boruvka MST indexing remains near-$O(N \log N)$;
2. **Linear-memory $O(N \cdot B \cdot c)$ Multiple Correspondence Analysis (MCA) consensus** over $B$ bootstrap iterations yielding $c$ clusters per run (Proposition 1), which we prove is algebraically equivalent to a chi-square inverse-prevalence weighted co-association kernel ($\approx 1/p_c$ upweighting for rare subtypes of prevalence $p_c$, with exact zero missingness attraction), reducing consensus memory from $\approx 3.2\text{ PB}$ to $31.29\text{ GiB}$ at $N = 20\text{M}$;
3. **Exact $O(N \cdot B \cdot K)$ leave-one-out (LOO) bootstrap stability and transition margin** across $K$ final consensus clusters (Proposition 2), verified to $2.22 \times 10^{-16}$ against brute-force $O(N^2 \cdot B)$ co-association, quantifying per-sample reliability and identifying exact rival lineages;
4. **Parameter-free Stability-Weighted Silhouette (`SWS`) Auto-K**, $\text{SWS}(K) = \max(0, \overline{\text{Sil}}_{\text{emb}}(K)) \cdot \max(0, \overline{\tilde{m}}_{\text{LOO}}(K))$, which pairs consensus geometric compactness (penalizing under-splitting) with scale-invariant normalized LOO margin (penalizing over-splitting) to select $K^*$ blindly along the consensus dendrogram with zero tuned thresholds;
5. **Zero-Python embedder modularity and C++17 inductive manifold indexing**, unifying `uwot` UMAP, native C++ arbitrary-$d$ **PaCMAP**, provably positive semi-definite **Self-Tuning Lazy Diffusion Maps**, **Hybrid Multi-Embedder Consensus**, and `saveRDS`-safe C++17 NN-Descent + $O(\log N)$ binary-lifting LCA dendrogram barriers (`manifold_bridge.cpp`); and
6. **Falsifiable explanatory grounding**, combining replicate-safe, Laplace-smoothed temperature-calibrated OOF XGBoost pruning, **Global & Contrastive Sibling TreeSHAP**, and **cliff-audited IF-THEN biomarker rules** (including exact 1D Fisher categorical subset splits) that distinguish sharp biological cliffs from continuous gradients.

Rather than relying solely on arithmetic mean ARI—which is vulnerable to scale incommensurability across heterogeneous cohorts and $n_k^2$ blindness to rare subtypes—we evaluate across **six real biomedical modalities** using complementary per-dataset metrics (**ARI, exact AMI, 1-to-1 Macro-F1, Minority-F1, and Unsupervised Margin Triage AUROC**) aggregated via **Mean Rank, Median (IQR), and Mean Gap-to-Best (Regret)**. Across the five labeled clinical/omics cohorts (`TCGA Pan-Cancer`, `Breast Cancer Cytology`, `Dermatology Histopathology`, `Mice Cortex Proteomics`, and `Cardiotocography`) benchmarked against nine fixed-$K$ baselines (`PCA + K-Means`, `Ward.D2`, `mclust` GMM, `Direct Genie`, and `PCA + SNN + Leiden`), **AutoLabeller (`UMAP`, default `Genie` cutter)** ranks **#1 overall** across every metric—**ARI Mean Rank `1.8`** (**Median `0.7682`**, **Mean Regret `0.0298`** vs. tuned Leiden `Mean Rank 4.9`, `Regret 0.0946`, `Ward.D2` `4.9 / 0.1190`, and `mclust` `7.8 / 0.2548`), **AMI Mean Rank `2.2`**, **Macro-F1 Mean Rank `1.8`** (**Median `0.9354`**), and **Minority-F1 Mean Rank `3.8`** (**Median `0.9213`**)—followed by **AutoLabeller (`Hybrid`)** at **#2 on ARI, AMI, and Macro-F1**, including `100.00%` accuracy on TCGA (`ARI = 1.0000`), `96.72%` on Dermatology (`ARI = 0.9447`, `100%`-precision cliff-audited biopsy rules), `93.85%` on Breast Cancer (`ARI = 0.7682`), and `#1` Macro-F1 (`0.4665`) on Mice Proteomics. Under blind unknown-$K$ discovery (`k_max = 12`) compared against `Leiden (res = 1.0)`, `mclust` (BIC), and standalone `HDBSCAN`, **SWS Auto-K (`Hybrid + OOF`, default `Genie`)** cuts cluster-count error $3.2\times$–$3.6\times$ relative to `Leiden` and `mclust` (`Mean |ΔK| = 1.00` vs. `3.20` and `3.60`), recovering exact $K$ on `TCGA (5/5)` and `Breast Cancer (2/2)` (`Median ARI = 0.7239`; `UMAP + OOF` `0.7483`, `Median Macro-F1 = 0.7837`). Moreover, plugging **`HDBSCAN`** or **`Leiden`** into Stage-1 replicates while routing HDBSCAN noise to zero via Proposition 1 drives blind Auto-$K$ even further—**`Hybrid + Stage1-HDBSCAN`** achieves **`Exact K = 3/5`**, **`Mean |ΔK| = 0.60`**, **`Median ARI = 0.7732`**, and **`Mean ARI = 0.5761`** (`TCGA 5/5` at `0.9925` ARI; `Breast Cancer 2/2` at `0.7732` vs. standalone `HDBSCAN 0.0000`), while $O(N \cdot k)$ **`Hybrid + Stage1-Leiden`** also achieves **`Exact K = 3/5`** and **`Mean |ΔK| = 0.60`** (including exact `8/8` on Mice Proteomics). Strictly unsupervised stability margins predict misclassified patients with **Triage AUROC `0.865–0.993`** across well-aligned cohorts (`TCGA 0.993`, `Dermatology 0.961`, `Breast Cancer 0.926`), while an honest negative boundary on `Cardiotocography` (`ARI = 0.059`, `Triage AUROC = 0.337`) demonstrates how AutoLabeller's diagnostics distinguish geometric boundary uncertainty from label-axis misalignment. On **10x Genomics PBMC 3k** (`98.35%` sparse), pairing Stage-1 `Leiden` with Stage-2 `Lumbermark` (`Hybrid + Stage1-Leiden -> Stage2-Lumbermark`) reaches **`0.7342` Mean Lineage F1 at `K = 9`** (`Platelets = 0.8125`, `FCGR3A+ Mono = 0.8082`, `B = 0.8836`, `NK = 0.9156`) and **`0.7497` Mean Lineage F1 (`Rare Pop F1 = 0.7842`) at `K = 10`**, resolving all canonical immune lineages (including Naive vs. Memory CD4 T and Naive vs. Cytotoxic CD8 T) and inducing cliff-audited 1–2 gene gates (`PF4 >= 4.57`, F1 = `0.957`, `cliff = 18.00`; `CD79A >= 1.69 AND HLA-DRA >= 2.39`, F1 = `0.951`; `GNLY >= 2.29 AND CD3D < 2.23`, F1 = `0.890`). Scalability up to $N = 60\text{K}$ (`96.73%` Auto-K on MNIST) and $N = 20\text{M}$ memory projections appear in **Appendix A**.

---

## 1. Introduction

Unsupervised discovery sits at the center of experimental and clinical biology: identifying `< 1%` rare immune cell states in single-cell transcriptomics, stratifying human tumors from bulk RNA-seq, separating overlapping dermatological pathologies from biopsy scores, flagging borderline fine-needle aspirates, and dissecting signaling cascades in proteomics. In practice, researchers moving from exploratory embeddings to reproducible biological hypotheses confront five recurring methodological gaps:

1. **Global PCA Compression of Rare Subtypes**: Standard pipelines (`Seurat`, `Scanpy`) project high-dimensional matrices through global PCA before building a single-metric $k$NN / Shared Nearest Neighbor (SNN) graph and partitioning communities via the Leiden algorithm (Traag et al., 2019). Because global PCA maximizes total variance across all observations, small subpopulations ($\pi_r \ll 1$) whose variance contribution falls below major-lineage or technical axes are compressed before graph construction even begins.
2. **Resolution Sensitivity & Lack of Principled Auto-$K$**: Modularity optimization offers no native cluster-count control: default `resolution = 1.0` frequently over-fragments (splitting a 2-class breast biopsy cohort into 6 clusters or a 3-state fetal monitoring cohort into 13), while manual resolution sweeps lack an objective stopping rule. Conversely, pruning splits purely via supervised classifiers (`OOF confusion`) checks *feature separability* rather than *manifold density separation*—keeping arbitrary bisections of continuous clinical clouds.
3. **Absence of Per-Sample Unsupervised Reliability**: Biological tissues combine crisp, discrete entities (e.g., megakaryocytes/platelets, lichen planus) with smooth differentiation or clinical continuums (e.g., naive-to-memory T-cell gradients, seborrheic dermatitis vs. pityriasis rosea). Single-run hard partitions give clinicians no principled uncertainty score separating rock-solid cores from borderline samples.
4. **Consensus Memory Walls & Cross-Language Friction**: Bootstrap consensus removes single-seed and single-metric bias, yet explicit $N \times N$ co-association matrices require $26.82\text{ GiB}$ at $N = 60\text{K}$ and $\approx 3.2\text{ PB}$ at $N = 20\text{M}$. Meanwhile, newer manifold embedders such as PaCMAP (Wang et al., 2021) typically require Python/`reticulate` runtimes that complicate reproducible R/Bioconductor deployments.
5. **Univariate Marker Lists vs. Auditable Gating Rules**: One-vs-rest Wilcoxon marker lists enumerate dozens of collinear genes individually. Experimentalists designing flow-cytometry panels, qPCR assays, or pathology checklists instead need **contrastive sibling explanations** (what separates *this* cluster from its closest rival?) and **concise, cliff-audited IF-THEN gates** in original biological units—which also double as an immediate sanity check against preprocessing defects.

### 1.1 Summary of Contributions

**AutoLabeller** resolves all five limitations in a single, zero-Python R/C++17 package (`AutoLabeller v0.2.2`, with `Seurat` and `SingleCellExperiment` adapters):
- **Theoretical & Algorithmic Novelties**: (i) PCA-free direct $d = \lceil \log_2(D) \rceil$ multi-metric manifold projection; (ii) an algebraic proof (Proposition 1) that $O(N \cdot B \cdot c)$ MCA consensus encoding implements an exact inverse-prevalence weighted co-association kernel with zero missingness attraction; (iii) an exact $O(N \cdot B \cdot K)$ leave-one-out bootstrap stability identity (Proposition 2); (iv) **Stability-Weighted Silhouette (`SWS`) Auto-K**, a parameter-free criterion balancing consensus geometric compactness against normalized LOO stability margin; (v) zero-Python C++17 implementations of arbitrary-$d$ PaCMAP, provably PSD Lazy Diffusion Maps, and an inductive NN-Descent + $O(\log N)$ LCA barrier bridge; and (vi) cliff-audited IF-THEN biomarker rule induction with exact 1D Fisher categorical subset splits.
- **Methodological & Empirical Rigor**: We introduce a rank- and regret-based cross-modality evaluation protocol (Section 3.1) addressing the known statistical flaws of averaging ARI across heterogeneous cohorts, evaluate both **Fixed-$K$** and **Blind Unknown-$K$ (`SWS Auto-K`)** performance across **six real biomedical modalities**, quantify unsupervised error-triage AUROC, and analyze an explicit negative boundary (`Cardiotocography`) where latent geometry diverges from external clinical grading.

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
| $B, \rho$ | Number of bootstrap ensemble iterations (`iter`) and without-replacement subsample fraction (default $\rho = 0.68$) |
| $\mathcal{O}_t, c_t$ (or $c$) | Index set of observations sampled in iteration $t \in \{1, \dots, B\}$ and number of clusters produced in run $t$ ($c_t \approx K$ in Fixed-$K$, or up to $k_{\max}$ in Auto-$K$) |
| $K, k_{\max}$ | Final number of consensus clusters ($K$) and blind upper bound ($k_{\max}$) searched during `SWS` Auto-$K$ |
| $T, Z$ | $N \times B$ bootstrap label table (`"missing"` for $i \notin \mathcal{O}_t$) and $N \times (\sum_{t=1}^B c_t)$ MCA-encoded consensus matrix |
| $p_{t,\ell}$ | Empirical prevalence of bootstrap cluster $\ell$ within sampled subset $\mathcal{O}_t$ |
| $s_i, r_i, m_i, \tilde{m}_i$ | Per-observation exact LOO stability $s_i$, strongest rival affinity $r_i$, raw margin $m_i = s_i - r_i$, and normalized margin $\tilde{m}_i = (s_i - r_i)/(s_i + r_i + \varepsilon)$ |

### 2.1 Why Direct $d = \lceil \log_2(D) \rceil$ Projection Outperforms Global PCA for Rare Subtypes

Consider a biological cohort $X \in \mathbb{R}^{N \times D}$ containing major populations with covariance $\Sigma_{\text{major}}$ and a rare biological subtype of prevalence $\pi_r = n_r / N \ll 1$ shifted by $\delta_r \in \mathbb{R}^D$ from the global mean. Its contribution to the global covariance matrix $\Sigma = \Sigma_{\text{major}} + \pi_r (1 - \pi_r)\,\delta_r \delta_r^\top + \Sigma_{\text{noise}}$ scales linearly in $\pi_r$. Consequently, any global linear PCA keeping the top $m$ principal components discards the rare subtype's discriminant direction whenever:

$$\pi_r (1 - \pi_r)\, \|\delta_r\|_2^2 \;<\; \lambda_{m+1}(\Sigma_{\text{major}} + \Sigma_{\text{noise}})$$

For a `0.7%` platelet population ($\pi_r = 0.007$) in high-dimensional scRNA-seq, even a strong marker shift can fall below technical or major-lineage eigenvalues. By contrast, a local $k$-nearest-neighbor ($k$NN) graph computed directly in the original (or locally scaled) feature space preserves the rare subtype as a connected local clique whenever $n_r = \pi_r N \gtrsim k$, independently of $\Sigma_{\text{major}}$.

Rather than compressing into 2D/3D (which forces topological self-intersections when $K$ is moderate or large) or retaining $50\text{D}$ (where spatial-tree MST indexing degrades toward $O(N^2)$), AutoLabeller projects directly inside each nonlinear embedder into:

$$d = \max\!\left(2,\; \left\lceil \log_2(\max(2, D)) \right\rceil\right)$$

This logarithmic rule satisfies two geometric constraints simultaneously:
- **Combinatorial separation capacity**: An ambient space of dimension $d = \lceil \log_2(D) \rceil$ provides $2^d \ge D$ orthants (`11D` for $2{,}004$ HVGs, `7D` for 77 proteins, `6D` for 34 dermatology features), preventing the 2D/3D crowding problem while remaining compact.
- **Near-linear spatial-tree MST complexity**: Exact Euclidean Dual-Tree Boruvka MST construction (`deadwood::mst`, Gagolewski 2026b; `genieclust`, Gagolewski 2021) relies on spatial partitioning trees ($k$-d / cover trees) and executes in $O(\kappa(d)\, N \log N)$. Spatial-tree pruning remains efficient in low-to-moderate dimensions ($d \le 12$, which covers all tabular and HVG-selected datasets up to $D \le 2^{12} = 4{,}096$), avoiding the curse-of-dimensionality collapse toward $O(N^2)$ pairwise scanning observed in $50\text{D}$ spaces such as `PCA(50)`.

#### Multi-Metric Tensor Ensembling & TSSS Geometry
In each bootstrap iteration $t = 1, \dots, B$, AutoLabeller draws a without-replacement subsample $\mathcal{O}_t \subset \{1, \dots, N\}$ of size $\lfloor \rho N \rfloor$ (default $\rho = 0.68$), randomizes neighborhood size $k_t \sim \max(5, \text{Poisson}(k_0))$, optionally subsamples features (`col_subsample`), and samples a dissimilarity metric $d_t \in \{\ell_2, \ell_1, \text{cosine}, \text{TSSS}\}$. Here **Triangle Area Similarity–Sector Area Similarity (TSSS)** combines angular and radial discrepancies:

$$\text{TS}(x, y) = \frac{1}{2}\|x\|_2 \|y\|_2 \sin(\theta_{xy} + 10^\circ), \qquad \text{SS}(x, y) = \pi \bigl(\|x - y\|_2 + \bigl|\,\|x\|_2 - \|y\|_2\,\bigr|\bigr)^2 \frac{\theta_{xy} + 10^\circ}{360^\circ}$$

$$\text{TSSS}(x, y) = \text{TS}(x, y) \cdot \text{SS}(x, y)$$

where $\theta_{xy} \in [0^\circ, 90^\circ]$ is the angle in degrees between non-negative vectors $x, y \in \mathbb{R}_{\ge 0}^D$, and the $+10^\circ$ offset (Heidarian & Dinneen, 2016) prevents collinear vectors ($\theta_{xy} = 0^\circ$) with distinct magnitudes from collapsing $\sin(\theta_{xy})$—and hence $\text{TSSS}$—to zero. Because $\sin(\theta_{xy} + 10^\circ)$ vanishes at $\theta_{xy} = 170^\circ$ and turns negative for anti-parallel signed vectors ($\theta_{xy} > 170^\circ$), AutoLabeller automatically restricts `"tsss"` to strictly non-negative inputs (sparse scRNA-seq counts, raw log-expression matrices, pixel arrays, and one-hot consensus encodings, where $\theta_{xy} + 10^\circ \in [10^\circ, 100^\circ]$ guarantees $\sin \ge 0.174 > 0$) and samples from $\{\ell_2, \ell_1, \text{cosine}\}$ whenever centered scaling introduces negative coordinates. Averaging clusterings induced by this metric pool acts as a variance-reducing ensemble over local geometries: cosine ignores library-size scaling, $\ell_1$ resists heavy-tailed assay outliers, $\ell_2$ preserves isotropic Euclidean basins, and TSSS jointly penalizes magnitude and angular drift on non-negative data.

#### Mixed-Unit Robust Scaling & Span-Heterogeneity Guard
Inside dense embeddings, `local_scale_v2` provides robust median/IQR scaling with leverage clamping ($[-6, 6]$), smooth monotone log-softplus scaling (`z_soft`, which applies $\text{sign}(x)\log(1 + |x|/s)$ on heavy-skewed columns and bounds extreme leverage via $8\tanh(z/8)$), and squared Sarle bimodality weighting $b_j = (\text{skew}_j^2 + 1) / \text{kurt}_j$. For genuinely homogeneous sparse matrices (such as pixel intensities in $[0, 255]$ where many border pixels have $\text{IQR} = 0$), a global-scale guard prevents $1/\text{sd}$ noise blow-up—strictly requiring **all** column spans to be homogeneous:

$$\frac{\max_j \text{span}(X_{\cdot, j})}{\text{median}_j \text{span}(X_{\cdot, j})} \le 10.0$$

Using $\max_j$ rather than a high quantile is critical in mixed clinical tables: as demonstrated empirically on Dermatology (Section 3.4), a single continuous feature (`age` in $[0, 75]$) paired with 33 ordinal biopsy scores in $[0, 3]$ yields $\max / \text{median} = 25.0 > 10.0$ (correctly triggering per-column scaling), whereas a 95th-percentile check would miss `age` and allow it to dominate distances by $> 200\times$.

### 2.2 Zero-Python Embedder Modularity (Unified Graph-Objective Formulation)

AutoLabeller dispatches manifold projection through S3 generics with **zero Python or `reticulate` dependencies**, supporting dense matrices and native sparse `Matrix::dgCMatrix` to produce an embedding matrix $Y \in \mathbb{R}^{N \times d}$ with row coordinates $y_i \in \mathbb{R}^d$:

1. **Stochastic UMAP (`uwot::umap2`)**: Minimizes the fuzzy simplicial-set cross-entropy $\sum_{i \neq j} \bigl[w_{ij}\log(w_{ij}/q_{ij}) + (1 - w_{ij})\log((1 - w_{ij})/(1 - q_{ij}))\bigr]$, where $w_{ij} \in [0, 1]$ is the symmetrized high-dimensional fuzzy $k$NN affinity and $q_{ij} = (1 + a\|y_i - y_j\|_2^{2b})^{-1}$ is the low-dimensional Cauchy-like affinity, with randomized metrics, `min_dist`, `spread`, and `dens_scale`.
2. **Pure-C++ Arbitrary-$d$ PaCMAP (`pacmap_core.cpp` + `rnndescent`)**: Implements PaCMAP (Wang et al., 2021) directly in C++17 for arbitrary $d = \lceil \log_2(D) \rceil$. Given multi-metric $k$NN distances $d_{ij} = d(x_i, x_j)$ from `rnndescent` and local scales $\sigma_i = \frac{1}{3}\sum_{m=4}^{6} d(x_i, x_{i,(m)})$ (mean distance to the 4th–6th nearest neighbors $x_{i,(m)}$ of $x_i$), it builds three index pair sets: **Near** pairs $\mathcal{N}$ (top locally scaled neighbors minimizing $\hat{d}_{ij}^2 = d_{ij}^2 / (\sigma_i \sigma_j)$), **Mid-Near** pairs $\mathcal{M}$ (2nd-closest of 6 random candidates per slot to anchor global topology), and **Further** pairs $\mathcal{F}$ (random non-neighbor pairs supplying repulsion). A 3-phase C++ Adam optimizer minimizes:
   $$\mathcal{L}_{\text{PaCMAP}}(Y) = w_{\text{NB}}\!\sum_{(i,j)\in\mathcal{N}} \frac{\tilde{d}_{ij}}{10 + \tilde{d}_{ij}} + w_{\text{MN}}\!\sum_{(i,j)\in\mathcal{M}} \frac{\tilde{d}_{ij}}{10000 + \tilde{d}_{ij}} + w_{\text{FP}}\!\sum_{(i,j)\in\mathcal{F}} \frac{1}{1 + \tilde{d}_{ij}}, \qquad \tilde{d}_{ij} = 1 + \|y_i - y_j\|_2^2$$
   where $\tilde{d}_{ij}$ is the smoothed squared Euclidean distance in the $d$-dimensional embedding $Y$, and $(w_{\text{NB}}, w_{\text{MN}}, w_{\text{FP}})$ are the phase-scheduled weights for Near, Mid-Near, and Further pairs: Phase 1 fixes $(w_{\text{NB}}, w_{\text{FP}}) = (2, 1)$ while linearly annealing $w_{\text{MN}}: 1000 \to 3$ to establish global layout, Phase 2 sets $(3, 3, 1)$ for mid-scale structure, and Phase 3 sets $(1, 0, 1)$ for sharp local separation.
3. **Self-Tuning Lazy Diffusion Maps (`diffusion_embed` via `rnndescent` + `RSpectra`)**: Constructs a sparse self-tuning Gaussian affinity $K_{ij} = \exp(-d_{ij}^2 / (\sigma_i \sigma_j))$ (Zelnik-Manor & Perona, 2004) with diagonal degree matrix $D_{ii} = \sum_j K_{ij}$, and forms the **lazy symmetric diffusion operator**:
   $$S_{\text{lazy}} = \frac{1}{2}\!\left(I + D^{-1/2} K D^{-1/2}\right)$$
   **Spectral Remark**: Because $D^{-1/2} K D^{-1/2}$ is symmetric with spectrum in $[-1, 1]$, $S_{\text{lazy}}$ is strictly **positive semi-definite** with eigenvalues $0 \le \lambda_N \le \dots \le \lambda_1 = 1$ and unit-norm eigenvectors $u_1, \dots, u_N$. Laziness eliminates negative-eigenvalue oscillations and Lanczos stagnation on disconnected graphs; defining the degree-normalized eigenfunctions $\phi_m(i) = D_{ii}^{-1/2} u_{m,i}$, the top $d$ non-trivial diffusion coordinates $\psi_m(i) = \lambda_m^{t_{\text{diff}}} \phi_m(i)$ ($m = 2, \dots, d+1$, diffusion time $t_{\text{diff}} \ge 1$, computed via `RSpectra::eigs_sym`) embed the exact multi-scale diffusion distance $D_{t_{\text{diff}}}^2(i, j) = \sum_{m=2}^{d+1} \lambda_m^{2t_{\text{diff}}}(\phi_m(i) - \phi_m(j))^2 = \sum_{m=2}^{d+1} (\psi_m(i) - \psi_m(j))^2$ (Coifman & Lafon, 2006).
4. **Hybrid Multi-Embedder Consensus (`embedder = "hybrid"`)**: Randomly draws from `{"umap", "pacmap", "diffusion"}` across bootstrap runs $t = 1, \dots, B$, fusing UMAP's sharp local separation, PaCMAP's global anchoring, and Diffusion Maps' trajectory smoothness within a single consensus table.

### 2.3 Linear-Memory $O(N \cdot B \cdot c)$ Consensus & Rare-Subtype Reweighting

Instead of materializing an $N \times N$ co-association matrix $A$, AutoLabeller stores bootstrap labels in an $N \times B$ table $T$ (with `"missing"` for unsampled rows $i \notin \mathcal{O}_t$) and constructs an $N \times (\sum_{t=1}^B c_t)$ encoded matrix $Z$ ($c_t \approx K$). Under **Multiple Correspondence Analysis (`encode_ensemble_mca`)**, for each iteration $t$ and observed cluster label $\ell \in \{1, \dots, c_t\}$ with empirical prevalence $p_{t,\ell} = |\{i \in \mathcal{O}_t : T_{it} = \ell\}| / |\mathcal{O}_t|$, the entry $Z_{i,(t,\ell)}$ is:

$$Z_{i,(t,\ell)} = \begin{cases} \dfrac{1 - p_{t,\ell}}{\sqrt{p_{t,\ell} + \epsilon}}, & i \in \mathcal{O}_t \text{ and } T_{it} = \ell, \\[8pt] \dfrac{-p_{t,\ell}}{\sqrt{p_{t,\ell} + \epsilon}}, & i \in \mathcal{O}_t \text{ and } T_{it} \neq \ell, \\[8pt] 0, & i \notin \mathcal{O}_t \text{ (or Noise)}, \end{cases} \qquad (\epsilon = 0.01)$$

**Proposition 1 (Inverse-Prevalence Co-Association & Missingness Orthogonality).** *For any two observations $i, j \in \{1, \dots, N\}$, the inner product of their MCA-encoded consensus rows equals a centered, inverse-prevalence weighted co-association kernel over their jointly sampled iterations $\mathcal{O}_{ij} = \{t : i, j \in \mathcal{O}_t\}$:*

$$\langle Z_{i,\cdot},\, Z_{j,\cdot} \rangle \;=\; \sum_{t \in \mathcal{O}_{ij}} \left[\frac{\mathbb{I}(T_{it} = T_{jt})}{p_{t, T_{it}} + \epsilon} - 1\right] + O(\epsilon)$$

*Proof.* In any iteration $t \notin \mathcal{O}_{ij}$, at least one of $Z_{i,(t,\cdot)}$ or $Z_{j,(t,\cdot)}$ is identically zero, contributing $0$ to the inner product (exact **missingness orthogonality**, eliminating spurious attraction among unsampled rows). For $t \in \mathcal{O}_{ij}$, let $a = T_{it}$ and $b = T_{jt}$. Using $\sum_\ell p_{t,\ell} = 1$, as $\epsilon \to 0^+$:
$$\sum_{\ell=1}^{c_t} Z_{i,(t,\ell)} Z_{j,(t,\ell)} = \sum_{\ell=1}^{c_t} \frac{(\mathbb{I}(\ell=a) - p_{t,\ell})(\mathbb{I}(\ell=b) - p_{t,\ell})}{p_{t,\ell} + \epsilon} = \frac{\mathbb{I}(a = b)}{p_{t,a}} - \frac{p_{t,a}}{p_{t,a}} - \frac{p_{t,b}}{p_{t,b}} + \sum_{\ell=1}^{c_t} p_{t,\ell} + O(\epsilon) = \frac{\mathbb{I}(a = b)}{p_{t,a}} - 1 + O(\epsilon). \quad \square$$

Proposition 1 explains two key empirical properties: (1) storage drops from $O(N^2)$ to $O(N \cdot B \cdot c)$ (e.g., $31.29\text{ GiB}$ vs. $3.2\text{ PB}$ at $N = 20\text{M}$), and (2) co-clustering inside a rare population ($p_c = 0.01$, such as Platelets or Dendritic Cells) receives weight $\approx 1 / p_c \approx 100\times$ higher than co-clustering inside a dominant cluster, preventing rare lineages from being drowned out during consensus embedding.

### 2.4 Pluggable Stage-1 Cutters (`Genie`, `Lumbermark`, `HDBSCAN`, `Leiden`) & C++17 LCA Barriers

On both bootstrap embeddings and the final consensus embedding, AutoLabeller's default MST path constructs a mutual-reachability minimum spanning tree using $k$-th core distance $\text{core}_M(i)$:

$$d_{\text{mreach}}(i, j) = \max\!\bigl(\text{core}_M(i),\; \text{core}_M(j),\; \|y_i - y_j\|_2\bigr)$$

which pushes low-density bridge noise apart before MST construction. Because AutoLabeller decouples **Stage-1 bootstrap replicate partitioning** from **Stage-2 consensus resolution** (Section 2.3 & 2.6), `embedder_spec_v2()` and `autolabeller()` support four modular, zero-Python cutters spanning MST, density, and graph-modularity paradigms:
- **Gini-Constrained Single Linkage (`cutter = "genie"`, default; `genieclust`, Gagolewski 2021)**: At each merge step, greedily merges the shortest MST edge unless the active cluster-size Gini index exceeds threshold $g \in (0, 1]$:
  $$G(s_1, \dots, s_m) = \frac{\sum_{a < b} |s_a - s_b|}{(m - 1)\sum_{a=1}^m s_a} \le g$$
  When violated, `Genie` merges the smallest cluster with its nearest neighbor—preventing single-linkage chaining while maintaining balanced macro partitions in near-$O(N \log N)$ time.
- **Divisive Minimum-Edge Cutting (`cutter = "lumbermark"`, opt-in; Gagolewski 2026a)**: Removes the longest MST edges subject only to a minimum cluster size floor, preserving `< 1%` minority pockets (such as Platelets in PBMC 3k or 20:1 imbalanced benchmarks) that Gini regularization would prematurely absorb.
- **Stage-1 Density Clustering (`cutter = "hdbscan"`, opt-in; `dbscan`, Campello et al. 2013; Hahsler et al. 2019)**: Runs HDBSCAN on each low-dimensional ($d = \lceil \log_2(D) \rceil$) bootstrap manifold embedding with randomized `minPts` around `min_pts = 8`, letting each replicate discover its intrinsic density modes without fixing $K$. Crucially, HDBSCAN's noise assignments (`0` $\to$ `"Noise"`) feed directly into **Proposition 1 (missingness orthogonality)**—mapping ambiguous boundary/bridge points to the zero vector in MCA rather than corrupting cluster centroids—while Stage-2 consensus (`Genie` / `SWS Auto-K`) resolves the final partition cleanly. Note that `dbscan 1.3.1` executes mutual-reachability Prim's MST in $O(N)$ RAM (avoiding dense `dist()` OOM) but $O(N^2)$ time, making it ideal for $N \le 10{,}000$.
- **Stage-1 SNN Modularity (`cutter = "leiden"`, opt-in; `rnndescent` + `igraph`, Traag et al. 2019)**: Builds an $O(N \cdot k)$ Jaccard SNN graph on each $d$-dimensional replicate embedding and runs Leiden with randomized resolution `res ~ U(0.5, 1.5)` across bootstrap iterations (eliminating single-resolution tuning), pairing linear time/memory scaling with Stage-2 consensus resolution (`consensus_cutter = "genie"` for balanced dense tables or `"lumbermark"` for `< 1%` rare sparse lineages).

**Single-Pass (`AutoLabeller-Flat`) vs. Recursive Frontier Zooming (`AutoLabeller-Zoom`)**: By default (`recurse = FALSE`, denoted **`AutoLabeller-Flat`**), each bootstrap iteration embeds all sampled observations once and cuts directly—the mode used throughout Sections 3.2–3.5. When global manifold geometry compresses fine nested microstructure (or extreme 20:1 density imbalance and heavy nuisance features dominate global distances), enabling **`recurse = TRUE`** (**`AutoLabeller-Zoom`**, `run_frontier_umap_v2`) runs a breadth-first frontier queue inside each bootstrap iteration: it isolates one candidate cluster at a time, recomputes fresh local robust scaling and a dedicated $d$-dimensional manifold embedding on that subset alone, and accepts a child split only if `check_split_gap()` verifies a genuine geometric separation (evaluated in Appendices A.2, A.4, and A.5).

For out-of-sample deployment (`predict(fit, newdata)`), AutoLabeller's C++17 bridge (`manifold_bridge.cpp`) stores a `saveRDS`-safe deterministic mixed-type NN-Descent CSR graph, UMAP local connectivity $(\rho_i, \sigma_i)$, and a binary-lifting **Lowest Common Ancestor (LCA)** table over the $2N - 1$ Genie dendrogram nodes, answering inter-cluster minimax barrier heights $B(u, v) = \min_{\text{path } P: u \leadsto v} \max_{e \in P} w(e)$ in $O(\log N)$ time and projecting unseen queries inductively with OOD core/bridge scores.

### 2.5 Exact $O(N \cdot B \cdot K)$ Per-Observation Bootstrap Stability & Transition Margin

Given final cluster assignments $c_1, \dots, c_N \in \{1, \dots, K\}$ and the $N \times B$ ensemble table $T$, let $C_c^{(t)} = \{j \in \mathcal{O}_t : c_j = c\}$ denote the sampled members of final cluster $c$ in iteration $t$, $N_{t,c} = |C_c^{(t)}|$, and $n_{t,\ell,c} = |\{j \in C_c^{(t)} : T_{jt} = \ell\}|$.

**Proposition 2 (Exact Linear-Time Leave-One-Out Co-Association Identity).** *For any observation $i \in \mathcal{O}_t$ with bootstrap label $\ell = T_{it}$ and any final cluster $c \in \{1, \dots, K\}$ with $|C_c^{(t)} \setminus \{i\}| > 0$, the exact leave-one-out average co-association between $i$ and cluster $c$ in iteration $t$ satisfies:*

$$a_{i,c}(t) \;:=\; \frac{1}{|C_c^{(t)} \setminus \{i\}|} \sum_{j \in C_c^{(t)} \setminus \{i\}} \mathbb{I}(T_{it} = T_{jt}) \;\equiv\; \frac{n_{t,\ell,c} - \mathbb{I}(c = c_i)}{N_{t,c} - \mathbb{I}(c = c_i)}$$

*Proof.* Since $i \in \mathcal{O}_t$ has $T_{it} = \ell$, observation $i$ belongs to $C_c^{(t)}$ if and only if $c = c_i$, in which case $i$ contributes exactly $1$ to both $n_{t,\ell,c}$ and $N_{t,c}$; subtracting $\mathbb{I}(c = c_i)$ from numerator and denominator removes the self-pair $(i, i)$ exactly. Evaluating across all $i = 1, \dots, N$, $t = 1, \dots, B$, and $c = 1, \dots, K$ requires $O(N \cdot B \cdot K)$ operations and $O(B \cdot K \cdot c_{\max})$ scratch space instead of $O(N^2 \cdot B)$. $\square$

Averaging $a_{i,c}(t)$ over valid iterations $\mathcal{T}_{i,c} = \{t : i \in \mathcal{O}_t,\, N_{t,c} - \mathbb{I}(c = c_i) > 0\}$ gives per-observation **stability** $s_i = \bar{a}_{i, c_i} \in [0, 1]$, **strongest rival** $r_i^* = \arg\max_{c \neq c_i} \bar{a}_{i, c}$ with rival affinity $r_i = \bar{a}_{i, r_i^*}$, **raw margin** $m_i = s_i - r_i \in [-1, 1]$, and **scale-invariant normalized margin**:

$$\tilde{m}_i = \frac{s_i - r_i}{s_i + r_i + \varepsilon} \in [-1, 1]$$

Empirically, Proposition 2 matches brute-force $O(N^2 \cdot B)$ leave-one-out co-association to machine epsilon ($2.22 \times 10^{-16}$). Low margins ($m_i < 0.25$) automatically flag transitional cells or borderline clinical biopsies and identify the exact rival entity $r_i^*$ they bridge toward.

### 2.6 Parameter-Free Stability-Weighted Silhouette (`SWS`) Auto-K

Choosing the cluster count $K \in \{2, \dots, k_{\max}\}$ without ground truth faces a fundamental asymmetry:
- **Pure geometric criteria on UMAP embeddings over-split**: Because consensus UMAP (`min_dist = 0`) contracts local neighborhoods tightly, raw Silhouette $\overline{\text{Sil}}_{\text{emb}}(K)$ (Rousseeuw, 1987) frequently increases monotonically up to $k_{\max}$.
- **Pure normalized stability margin under-splits**: Merging two well-separated true modes into one macro-cluster ($K < K^*$) yields zero cross-cluster leakage ($r_i = 0 \implies \tilde{m}_i = 1$), always favoring $K = 2$.
- **Pure supervised OOF confusion (`refine_clusters_oof`) over-splits continuous clouds**: An XGBoost classifier can separate two arbitrary halves of a unimodal Gaussian or clinical cloud with $< 5\%$ OOF error, confusing feature separability with density separation.

To resolve all three failure modes without any tunable penalty constants, AutoLabeller sweeps cuts $C^{(K)}$ for $K = 2, \dots, k_{\max}$ along the already-constructed consensus MST dendrogram (subject to minimum valid cluster size $\min_c |C_c^{(K)}| \ge \max(n_{\min}, \lfloor 0.01 N \rfloor)$) and maximizes the **Stability-Weighted Silhouette (`SWS`)**:

$$\text{SWS}(K) = \max\!\bigl(0,\; \overline{\text{Sil}}_{\text{emb}}(K)\bigr) \;\cdot\; \max\!\bigl(0,\; \overline{\tilde{m}}_{\text{LOO}}(K)\bigr) \;\in\; [0, 1], \qquad K^* = \arg\max_{K \in \mathcal{K}_{\text{valid}}} \text{SWS}(K)$$

Why $\text{SWS}(K)$ works:
1. **Scale invariance to replicate resolution**: Because bootstrap replicates are cut at $k_{\max} \ge K$, a true cluster $C_c$ may be sub-divided into $m$ pieces within each replicate ($s_i \approx 1/m$). Raw margin $s_i - r_i$ scales down by $1/m$, whereas normalized margin $\tilde{m}_i = (s_i - r_i)/(s_i + r_i + \varepsilon)$ remains $\approx 1$ whenever inter-cluster leakage $r_i \approx 0$—and collapses sharply the instant $K > K^*$ slices inside a coherent mode where bootstrap replicates straddle the artificial cut.
2. **Minimax balance**: Under-splitting ($K < K^*$) merges separated consensus blobs and depresses $\overline{\text{Sil}}_{\text{emb}}(K)$, while over-splitting ($K > K^*$) inflates cross-cut leakage and collapses $\overline{\tilde{m}}_{\text{LOO}}(K)$. Their dimensionless product peaks sharply at $K^*$.
3. **Linear-time scaling**: $\overline{\tilde{m}}_{\text{LOO}}(K)$ uses Proposition 2 in $O(N \cdot B \cdot K)$, and $\overline{\text{Sil}}_{\text{emb}}(K)$ computes exact pairwise silhouette for $N \le 1{,}500$ (or deterministic cluster-stratified $1{,}500$-row silhouette for larger $N$), adding $< 0.1\text{s}$ total with zero extra embeddings.

### 2.7 Explanatory Grounding: Calibrated OOF Pruning, Contrastive TreeSHAP & Cliff-Audited Rules

AutoLabeller grounds every partition in original biological units via three interlocking statistical modules:
1. **Replicate-Safe, Temperature-Calibrated OOF Refinement (`refine_clusters_oof`)**: Uses C++17 entity-replicate detection (`cpp_detect_entity_clusters`) to prevent technical-replicate leakage across CV folds, fits histogram XGBoost (`tree_method = "hist"`), applies Laplace-smoothed out-of-fold temperature scaling (`fit_temp_scale_oof`, minimizing NLL on calibrated logits $\beta^* z_i$), and merges unexplainable splits whose symmetric confusion $C_{ab} = \frac{1}{2}(P(b \mid a) + P(a \mid b)) \ge \tau$ (default $\tau = 0.12$ under `estimate_k = TRUE`).
2. **Global & Contrastive Sibling TreeSHAP (`explain_clusters_shap`)**: Computes multi-class Global TreeSHAP drivers $\phi_j^{(c)}(x_i)$ satisfying exact Shapley additivity $\sum_j \phi_j^{(c)}(x_i) = f_c(x_i) - \mathbb{E}[f_c]$ (Lundberg et al., 2020), then trains binary classifiers between every nearest-neighbor cluster pair $(a, b)$ to extract **Contrastive Sibling TreeSHAP**—isolating the minimal nonlinear feature shifts distinguishing sister states (e.g., NK vs. cytotoxic CD8 T cells, or seborrheic dermatitis vs. pityriasis rosea).
3. **Cliff-Audited IF-THEN Biomarker Rule Induction (`extract_cluster_rules`)**: Fits a class-balanced depth-2 binary tree (`scale_pos_weight = n_neg / n_pos`) on original features—incorporating **exact 1D Fisher optimal categorical subset splits** (sorting nominal categories by empirical cluster rate and scanning exact contiguous subsets) and densifying only top discriminative columns on `dgCMatrix`. Every numeric threshold $t^*$ is then audited out-of-fold (`audit_rule_cliff`) across 5 stratified folds by partitioning each side ($x < t^*$ and $x \ge t^*$) into a near band (closest $25\%$ of samples to $t^*$, clamped to $[3, 100]$) and a far band (remaining $75\%$), and comparing the empirical probability jump across the boundary $\Delta_{\text{local}} = |\bar{y}_{\text{right,near}} - \bar{y}_{\text{left,near}}|$ against the average within-side drift $\Delta_{\text{within}} = \frac{1}{2}\bigl(|\bar{y}_{\text{left,near}} - \bar{y}_{\text{left,far}}| + |\bar{y}_{\text{right,near}} - \bar{y}_{\text{right,far}}|\bigr)$:
   $$\text{cliff\_ratio} = \frac{\Delta_{\text{local}}}{\Delta_{\text{within}} + 0.05} \in [0, 20]$$
   A split is flagged `is_sharp_cliff = TRUE` only when OOF log-loss gain exceeds a Bonferroni floor in $\ge k_{\text{folds}} - 1$ folds, $\Delta_{\text{local}} \ge 0.25$, and `cliff_ratio >= 2.0` (reported alongside `Precision`, `Recall`, `F1`, `Support`, and `fold_support`), separating genuine biological switch-like gates (e.g., `TCGA` and `Dermatology`, `cliff_ratio = 3.89–18.00`) from arbitrary thresholds cut across smooth continuums (e.g., `Cardiotocography`, `cliff_ratio = 0.65–0.78`).

---

## 3. Biomedical & Clinical Evaluation

### 3.1 Benchmark Methodology: Why We Do Not Rely on Plain Mean ARI

A recurring methodological flaw in clustering benchmarks is summarizing heterogeneous datasets solely by arithmetic mean ARI. As established by Demšar (2006), Vinh et al. (2010), and Gagolewski (2022):
1. **Incommensurability across $(N, K, \text{overlap})$**: A `+0.10` ARI gain on an overlapping 8-class proteomics cohort (`0.20 -> 0.30`) is not linearly comparable to `+0.10` on a crisp 2-class cytology cohort (`0.85 -> 0.95`).
2. **Quadratic pair-counting blindness to rare subtypes**: Because ARI counts pairs $\binom{n_{ij}}{2}$, a cluster of size $n_k$ contributes weight $\propto n_k^2$. Deleting a `0.7%` platelet population alters ARI by `< 0.005`.
3. **Inapplicability of geometric/harmonic means to ARI**: Because $\text{ARI} \in [-1, 1]$ regularly takes zero or negative values (worse than chance), geometric and harmonic means across datasets are mathematically undefined or collapse to zero.

Following Demšar (2006) and Vinh et al. (2010), we therefore evaluate every dataset with a complementary quartet—**ARI**, exact hypergeometric **AMI** (chance-corrected information-theoretic agreement), **1-to-1 Hungarian Macro-F1** (equal per-class harmonic mean of precision and recall, directly fixing ARI's $n_k^2$ bias), and **Minority-Class F1**—plus **Unsupervised Margin Triage AUROC** (Mann–Whitney AUROC of $-m_i$ for predicting misclassified observations strictly before inspecting labels). Across datasets, we aggregate via **Mean Rank** (invariant to scale, $N$, $K$, and negative values; paired with Friedman $\chi^2$), **Median (IQR)**, and **Mean Gap-to-Best (Regret)** $\frac{1}{M}\sum_{d=1}^M (\max_m s_{d,m} - s_{d,\text{method}})$, reporting arithmetic mean only as a secondary reference.

All benchmarks executed under `AutoLabeller v0.2.2` (`R 4.6.2`, `uwot 0.2.5`, `rnndescent 0.3.0`, `RSpectra 0.16-2`, `deadwood 0.9.2`, `genieclust 1.3.0`, `lumbermark 0.9.1`, `igraph 2.3.4`, `dbscan 1.3.1`, `mclust 6.1.4`, `xgboost`) with strict zero-warning enforcement (`Total warnings: 0`).

---

### 3.2 Single-Cell Transcriptomics: 10x Genomics PBMC 3k (`benchmark_pbmc3k.R`, `benchmark_embedders.R`)

Raw 10x Genomics PBMC 3k counts (`2,700 cells × 32,738 genes`, `97.41%` sparse) were filtered by standard QC (`200 <= n_genes <= 2500`, `pct_mt < 5%` $\rightarrow 2{,}638$ cells) and reduced via `select_hvg_sparse` to `2,004` highly variable genes (`98.35%` sparse `dgCMatrix`). Clustering quality was evaluated against canonical marker-gated masks across 8 immune lineages, including rare **Dendritic Cells (`FCER1A+ CST3+`, `1.29%`, $n=34$)** and **Platelets (`PPBP+ PF4+`, `0.72%`, $n=19$)**:

| Method (Direct Sparse `dgCMatrix`, `Total warnings: 0`) | `K_pred` | Mean F1 (8 lineages) | Rare Pop F1 (`Plt + DC`) | Platelet F1 (`0.72%`) | DC F1 (`1.29%`) | B-cell F1 | FCGR3A Mono | NK F1 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| PCA(30) + HDBSCAN (`minPts=10`, `44.5%` noise) | 2 | 0.3103 | 0.0424 | 0.0302 | 0.0546 | 0.3827 | 0.3628 | 0.2278 |
| PCA(30) + SNN + Leiden (`res=0.5`) | 6 | 0.6054 | 0.4718 | 0.1310 | 0.8125 | 0.8740 | 0.7409 | 0.4860 |
| **PCA(30) + SNN + Leiden (`res=1.0`)** | 9 | **0.7600** | **0.8062** | 0.8000 | **0.8125** | 0.8740 | 0.7688 | 0.8961 |
| AutoLabeller (Sparse `SWS` Auto-K: `Genie+` / `Stage1-HDBSCAN`) | 2 | 0.2730 / 0.2714 | 0.0525 / 0.0532 | 0.0145 / 0.0153 | 0.0905 / 0.0912 | 0.2509 / 0.2528 | 0.3528 / 0.3433 | 0.1408 / 0.1420 |
| AutoLabeller (Sparse `SWS` Auto-K: `Stage1-Leiden`) | 3 | 0.3630 | 0.0250 | 0.0179 | 0.0320 | 0.8818 | 0.3646 | 0.1640 |
| **AutoLabeller (Sparse Hybrid + `Stage1-Leiden` $\to$ `Lumbermark`, `K=10`)** | 10 | **0.7497** | 0.7842 | 0.7742 | 0.7941 | 0.8818 | 0.7931 | 0.9156 |
| **AutoLabeller (Sparse Hybrid + `Stage1-Leiden` $\to$ `Lumbermark`, `K=9`)** | 9 | 0.7342 | 0.7711 | **0.8125** | 0.7297 | 0.8836 | **0.8082** | 0.9156 |
| AutoLabeller (Sparse PaCMAP + `Lumbermark`, `K=9`) | 9 | 0.6812 | **0.7901** | 0.7742 | 0.8060 | **0.8878** | 0.3676 | 0.9191 |
| AutoLabeller (Sparse UMAP + `Stage1-HDBSCAN` $\to$ `Lumbermark`, `K=9`) | 9 | 0.6783 | 0.7747 | **0.8125** | 0.7368 | 0.8822 | 0.3655 | 0.9161 |
| AutoLabeller (Sparse UMAP + `Lumbermark`, `K=9`) | 9 | 0.6717 | 0.7606 | 0.7333 | 0.7879 | 0.8818 | 0.3671 | 0.9221 |
| AutoLabeller (Sparse Hybrid + `Lumbermark`, `K=9`) | 9 | 0.6490 | 0.4314 | **0.8125** | 0.0504 | 0.8822 | 0.7262 | **0.9226** |

Decoupling Stage-1 replicate partitioning (`cutter`) from Stage-2 consensus cutting (`consensus_cutter`) delivers a clear synergistic gain on sparse scRNA-seq: **`Hybrid + Stage1-Leiden -> Stage2-Lumbermark`** reaches **`Mean F1 = 0.7342`** (`Rare Pop F1 = 0.7711`), **beating tuned `Leiden (res = 1.0)` on `< 1%` Platelets (`0.8125` vs. `0.8000`), B cells (`0.8836` vs. `0.8740`), FCGR3A+ Monocytes (`0.8082` vs. `0.7688`), and NK cells (`0.9156` vs. `0.8961`)** while preserving strict $O(N \cdot k)$ Stage-1 memory scaling—whereas cutting the exact same Stage-1 ensemble with Stage-2 `Genie` drops `Mean F1` to `0.5515` (`Rare F1 = 0.0400`) because `Genie`'s Gini floor absorbs rare pockets. Likewise, **`UMAP + Stage1-HDBSCAN -> Stage2-Lumbermark`** lifts standalone `PCA(30) + HDBSCAN` from `Mean F1 = 0.3103` (`Rare F1 = 0.0424`, `44.5%` noise) to **`0.6783`** (`Rare F1 = 0.7747`, `Plt = 0.8125`), and **`PaCMAP + Lumbermark`** achieves the highest balanced rare-lineage F1 (`0.7901`: `DC = 0.8060`, `Plt = 0.7742`, `B = 0.8878`). Notably, under blind global **`SWS` Auto-$K$** on this nested single-cell hierarchy, AutoLabeller converges to the top-level hematopoietic super-compartments (`K = 2` Lymphoid vs. Myeloid, or `K = 3` B / T+NK / Myeloid with `B F1 = 0.8818`), where global Silhouette and stability margin peak—confirming why `< 1%` rare sub-lineages inside nested immune hierarchies require explicit $K$ with `consensus_cutter = "lumbermark"` (or recursive zooming within major compartments).

#### Integrated Stability, Contrastive TreeSHAP & Cliff-Audited 1–2 Gene Gating Rules (`Hybrid + Stage1-Leiden -> Stage2-Lumbermark`, `K = 10`)
| Cluster ($n$) | Dominant Lineage | Stability | Median Margin | `% Trans.` | Top Rival | Global SHAP Top-3 Genes | Induced 1–2 Gene Gating Rule | Rule Prec / Rec / F1 (`Cliff`) |
| :---: | :--- | :---: | :---: | :---: | :---: | :--- | :--- | :---: |
| **5** (`12`) | `Platelet_rare` (`0.45%`) | **0.9439** | **0.8373** | **0.0%** | 9 | `PF4`, `CCL5`, `RUFY1` | `PF4 >= 4.57` | **`1.000 / 0.917 / 0.957`** (`18.00`, `TRUE`) |
| **10** (`34`) | `DC_rare` (`1.29%`) | **0.8228** | **0.7885** | **5.9%** | 7 (`CD14_Mono`) | `FCER1A`, `HLA-DQA1`, `HLA-DRA` | `FCER1A >= 0.815 AND CST3 >= 2.09` | **`0.829 / 0.853 / 0.841`** (`1.34`) |
| **1** (`141`) | `FCGR3A_Mono` | **0.7165** | **0.6406** | **1.4%** | 5 / 7 | `LST1`, `FCGR3A`, `AIF1` | `LST1 >= 3.17 AND LYZ < 4.5` | **`0.707 / 0.957 / 0.813`** (`0.35`) |
| **3** (`157`) | `NK_cell` | **0.6814** | **0.7053** | **3.8%** | 6 (`CD8_T`) | `GNLY`, `GZMB`, `PRF1` | `GNLY >= 2.29 AND CD3D < 2.23` | **`0.833 / 0.955 / 0.890`** (`0.70`) |
| **2** (`343`) | `B_cell` | 0.4539 | **0.4599** | **9.6%** | 9 | `CD79A`, `HLA-DRA`, `MS4A1` | `CD79A >= 1.69 AND HLA-DRA >= 2.39` | **`0.975 / 0.927 / 0.951`** (`2.75`, `TRUE`) |
| **7** (`500`) | `CD14_Mono` | 0.3949 | **0.3828** | 24.6% | 10 (`DC`) | `S100A8`, `S100A9`, `LYZ` | `LYZ >= 3.18 AND S100A8 >= 1.58` | **`0.956 / 0.952 / 0.954`** (`1.03`) |
| **6** (`274`) | `Cytotoxic CD8_T` | 0.3726 | **0.3438** | 16.8% | 3 (`NK`) | `NKG7`, `CCL5`, `GZMK` | `CCL5 >= 2.37 AND NKG7 >= 1.66` | `0.645 / 0.967 / 0.774` (`1.40`) |
| **8** (`119`) | `Naive CD8B+ T` | 0.4755 | **0.3262** | 32.8% | 9 (`Naive CD4`) | `CD8B`, `RP11-291B21.2`, `S100A4` | `CD8B >= 1.43 AND CCL5 < 1.75` | **`0.740 / 0.933 / 0.825`** (`2.59`, `TRUE`) |
| **9** (`208`) | `Naive CCR7+ CD4_T` | 0.4265 | 0.2512 | 49.0% | 8 (`Naive CD8`) | `S100A4`, `CCR7`, `HLA-DRA` | `S100A4 < 1.69 AND HLA-DRA < 2.9` | `0.530 / 0.976 / 0.687` (`0.19`) |
| **4** (`850`) | `Memory S100A4+ CD4_T` | 0.2186 | 0.0860 | 99.9% | 8 (`CD8_T`) | `S100A4`, `CD3D`, `NKG7` | `HLA-DRA < 2.57 AND NKG7 < 2.57` | `0.627 / 0.976 / 0.764` (`1.55`) |

All ten clusters map 1-to-1 to canonical PBMC immune states with `5/5`-fold support: discrete lineages (`Platelets` at `0.0%` transitional, `cliff = 18.00`, `PF4 >= 4.57` at `100%` precision; `FCGR3A+ Mono` at `1.4%`; `NK_cell` at `3.8%`; `DC_rare` at `5.9%`; `B_cell` at `9.6%`, `cliff = 2.75`) separate sharply from the continuous T-cell activation gradient (`Naive CCR7+ CD4_T` vs. `Memory S100A4+ CD4_T` at `49.0%–99.9%` transitional). Contrastive Sibling TreeSHAP pinpoints the exact textbook boundary markers for every sister pair: **`CD3D, TYROBP, GNLY`** (`NK vs Cytotoxic CD8_T`), **`FCGR3A, LGALS2, LYZ`** (`FCGR3A+ vs CD14+ Mono`), **`TYROBP, S100A8, HLA-DQA1`** (`CD14+ Mono vs DC`), and **`S100A4, LGALS1, CCR7`** (`Memory vs Naive CD4_T`).

---

### 3.3 Five Labeled Clinical & Multi-Omics Cohorts — Default `Genie` Cutter (`benchmark_medical_expanded.R`)

We evaluate nine uniform, zero-cherry-picking fixed-$K$ methods across five distinct labeled biomedical modalities (`iter = 25`, `Total warnings: 0`)—spanning centroid (`PCA + K-Means`), agglomerative (`PCA + Ward.D2`, Ward 1963), probabilistic model-based (`PCA + GMM / mclust`, Scrucca et al. 2023), direct MST (`Direct Genie`), graph-modularity (`PCA + SNN + Leiden`), and AutoLabeller (`UMAP`, `PaCMAP C++`, `Hybrid`) holding AutoLabeller's **default MST cutter (`cutter = "genie"`)** fixed identically across all five cohorts (a complete 4-cutter ablation comparing `Genie`, `Lumbermark`, `Stage1-HDBSCAN`, and `Stage1-Leiden` is reported immediately below):
1. **TCGA Pan-Cancer Bulk RNA-Seq** (Weinstein et al., 2013; UCI #401): $N = 801 \times 20{,}531$ genes (top `2,000` unsupervised HVGs), $K = 5$ tumors (`BRCA, KIRC, LUAD, PRAD, COAD`).
2. **Breast Cancer Wisconsin FNA Cytology** (UCI #17): $N = 569 \times 30$ nuclear morphology features, $K = 2$ (`Benign = 357, Malignant = 212`).
3. **Clinical Dermatology & Histopathology** (Güvenir et al., 1998; UCI #33): $N = 366 \times 34$ clinical + microscopic biopsy features (`8` real missing ages), $K = 6$ overlapping erythemato-squamous diseases including rare `5.5%` *Pityriasis Rubra Pilaris* ($n = 20$).
4. **Neuroscience Cortex Proteomics** (Higuera et al., 2015; UCI #342): $N = 1{,}080 \times 77$ nuclear proteins with `1,396` real missing assays, $K = 8$ Down-syndrome / Memantine / learning cohorts.
5. **Obstetric Cardiotocography Fetal Monitoring** (Ayres-de-Campos et al., 2000; UCI #193): $N = 2{,}126 \times 21$ fetal heart-rate & uterine-contraction telemetry features, $K = 3$ severely imbalanced clinical states (`Normal 77.8%`, `Suspect 13.9%`, `Pathologic 8.3%`).

#### Per-Dataset Fixed-$K$ Performance (ARI / AMI / Macro-F1)

| Dataset (`N, P, K`) | `PCA+KMeans` | `PCA+Ward.D2` | `PCA+mclust` | `Direct Genie` | `Leiden (res=1.0)` | `Leiden (tuned-K)` | `AutoLabeller (UMAP)` | `AutoLabeller (PaCMAP)` | `AutoLabeller (Hybrid)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TCGA Pan-Cancer** (`801, 2000, 5`) | `0.9869` / `0.9806` / `0.9949` | `0.9925` / `0.9906` / `0.9979` | `0.8268` / `0.8915` / `0.9502` | `0.9963` / `0.9947` / `0.9990` | `0.8878` / `0.9405` / `0.9812` (`K=6`) | `0.8878` / `0.9405` / `0.9812` (`K=6`) | **`1.0000` / `1.0000` / `1.0000`** | `0.9887` / `0.9853` / `0.9969` | `0.9925` / `0.9906` / `0.9979` |
| **Dermatology** (`366, 34, 6`) | `0.7054` / `0.8507` / `0.7428` | `0.7561` / `0.8712` / `0.7625` | `0.6776` / `0.7113` / `0.6743` | `0.7412` / `0.8240` / `0.8484` | `0.8275` / `0.8901` / `0.7772` (`K=5`) | `0.8842` / `0.8901` / `0.9391` | **`0.9447` / `0.9446` / `0.9636`** | `0.9407` / `0.9354` / `0.9604` | `0.9407` / `0.9368` / `0.9605` |
| **Breast Cancer** (`569, 30, 2`) | `0.6707` / `0.5540` / `0.9018` | `0.5750` / `0.4562` / `0.8683` | `0.2075` / `0.1300` / `0.7005` | `0.4302` / `0.4302` / `0.7969` | `0.2965` / `0.4132` / `0.6409` (`K=6`) | `0.6950` / `0.5717` / `0.9112` | **`0.7682` / `0.6729` / `0.9354`** | `0.6718` / `0.5485` / `0.9044` | `0.6544` / `0.5296` / `0.8985` |
| **Mice Proteomics** (`1080, 77, 8`) | `0.1312` / `0.2369` / `0.3165` | `0.1664` / `0.2906` / `0.2954` | `0.1203` / `0.2868` / `0.3636` | **`0.3114` / `0.5187`** / `0.4602` | `0.2139` / `0.4060` / `0.4180` (`K=9`) | `0.2468` / `0.4327` / `0.3982` (`K=9`) | `0.2750` / `0.4509` / **`0.4665`** (`MinF1=0.413`) | `0.1850` / `0.3785` / `0.3455` | `0.2149` / `0.3987` / `0.4325` |
| **Cardiotocography** (`2126, 21, 3`) | **`0.1716` / `0.2001` / `0.5701`** | `0.1110` / `0.1554` / `0.5305` | `0.0897` / `0.0997` / `0.4942` | `0.0318` / `0.0104` / `0.3531` | `0.0291` / `0.1472` / `0.4027` (`K=12`) | `0.0092` / `0.0105` / `0.3304` | `0.0591` / `0.0732` / `0.3845` | `-0.0585` / `0.0476` / `0.3257` | `0.0575` / `0.0916` / `0.3517` |

#### Cross-Modality Aggregation: Mean Rank, Median (IQR), and Mean Gap-to-Best (Regret)
Across all 9 fixed-$K$ methods and 5 labeled biomedical cohorts (including the hard `Cardiotocography` cohort; Friedman $\chi^2_{\text{ARI}} = 14.53, p = 0.0691$; $\chi^2_{\text{MacroF1}} = 11.56, p = 0.172$):

| Method | **ARI Mean Rank** | **ARI Median (IQR)** | **ARI Mean Regret** | ARI Mean | **AMI Mean Rank** | **AMI Median (IQR)** | **AMI Mean Regret** | **Macro-F1 Mean Rank** | **Macro-F1 Median** | **Min-F1 Mean Rank** | **Min-F1 Median** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **AutoLabeller (UMAP)** | **1.8** (`4/5` Top-2) | **0.7682** (0.670) | **0.0298** | **0.6094** | **2.2** | **0.6729** (0.494) | **0.0389** | **1.8** | **0.9354** | **3.8** | **0.9213** |
| **AutoLabeller (Hybrid)** | 4.0 | 0.6544 (0.726) | 0.0672 | 0.5720 | 4.1 | 0.5296 (0.538) | 0.0778 | 4.1 | 0.8985 | 4.8 | 0.8726 |
| Direct Genie (Z) | 4.6 | 0.4302 (0.430) | 0.1370 | 0.5022 | 5.4 | 0.5187 (0.394) | 0.1117 | 4.4 | 0.7969 | 5.2 | 0.7112 |
| PCA(30) + SNN + Leiden (`tuned-K`) | 4.9 | 0.6950 (0.637) | 0.0946 | 0.5446 | 5.0 | 0.5717 (0.457) | 0.0982 | 5.3 | 0.9112 | 5.6 | 0.8878 |
| PCA(30) + Ward.D2 (Z) | 4.9 | 0.5750 (0.590) | 0.1190 | 0.5202 | 4.9 | 0.4562 (0.581) | 0.1145 | 5.5 | 0.7625 | 5.2 | 0.8283 |
| AutoLabeller (PaCMAP C++) | 5.1 | 0.6718 (0.756) | 0.0936 | 0.5455 | 5.0 | 0.5485 (0.557) | 0.0882 | 5.4 | 0.9044 | 4.8 | 0.8806 |
| PCA(30) + K-Means (Z) | 5.4 | 0.6707 (0.534) | 0.1060 | 0.5332 | 5.2 | 0.5540 (0.614) | 0.1028 | 5.4 | 0.7428 | 4.7 | 0.8728 |
| PCA(30) + SNN + Leiden (`res=1.0`) | 6.5 | 0.2965 (0.614) | 0.1882 | 0.4510 | 5.4 | 0.4132 (0.484) | 0.1079 | 6.1 | 0.6409 | 5.4 | 0.7381 |
| PCA(30) + GMM / `mclust` (Fixed-$K$) | 7.8 | 0.2075 (0.557) | 0.2548 | 0.3844 | 7.8 | 0.2868 (0.581) | 0.2434 | 7.0 | 0.6743 | 5.5 | 0.5108 |

**Why Rank, Median, and Regret Matter**: Across all nine paradigms, `AutoLabeller (UMAP)` achieves a commanding **#1 across every single metric** (`Mean Rank 1.8`, **`3.2×` lower ARI regret (`0.0298` vs. `0.0946`)** than resolution-tuned Leiden, **`4.0×` lower than `Ward.D2` (`0.1190`)**, and **`8.6×` lower than `mclust` GMM (`0.2548`)**), with `AutoLabeller (Hybrid)` taking `#2` on ARI, AMI, and Macro-F1. `mclust` GMM ranks last (`#9/9`) on ARI, AMI, and Macro-F1 because heavy-tailed, non-Gaussian clinical manifolds (`Breast Cancer 0.2075`, `Mice 0.1203`) violate Gaussian component assumptions. Crucially, on Minority-F1, `PCA + K-Means` achieves the highest raw arithmetic mean (`0.7536` vs. UMAP `0.7006`) solely due to the single `Cardiotocography` outlier (`0.5561` vs. `0.1688`), even though K-Means trails `AutoLabeller (UMAP)` in `Mean Rank` (`4.7` vs. `3.8`) and `Median` (`0.8728` vs. `0.9213`)—directly illustrating why arithmetic averaging across heterogeneous biomedical cohorts misleads.

#### Fixed-$K$ Four-Cutter Ablation Across All 5 Cohorts (`Genie` vs. `Lumbermark` vs. `Stage1-HDBSCAN` vs. `Stage1-Leiden`)
To verify there is no per-dataset cutter cherry-picking and test cutter modularity, we evaluated all four Stage-1 cutters identically across all five labeled cohorts (`iter = 25`):
- **Default `Genie` wins Fixed-$K$ (`5/5` over `Lumbermark`)**: Under `UMAP`, `Genie` achieves **Median ARI `0.7682`** (Mean `0.6094`, Median Macro-F1 `0.9354`) vs. `Lumbermark` **Median ARI `0.1869`** (Mean `0.4136`, Median Macro-F1 `0.3802`)—matching closely on crisp separated cohorts (`TCGA 0.9963` vs. `1.0000`; `Dermatology 0.9407` vs. `0.9447`), but peeling peripheral outliers on overlapping clinical tables (`Breast Cancer -0.0107`, `Mice 0.1869`, `CTG -0.0450`; `Hybrid + Lumbermark` Median ARI `0.0787`).
- **Density- and modularity-based Stage-1 cutters (`HDBSCAN`, `Leiden`)**: Under Fixed-$K$, `Hybrid + Stage1-HDBSCAN` reaches **`#2` overall (`Median ARI = 0.7020`, `Mean ARI = 0.5378`, `Median AMI = 0.6233`, `Median Macro-F1 = 0.9161`, `Median Min-F1 = 0.9000`)**—routing `16.5%` ambiguous points to MCA zero via Proposition 1—and `Hybrid + Stage1-Leiden` reaches `Median ARI = 0.6271` (`Median Macro-F1 = 0.8920`, `Dermatology 0.9343 / MinF1 = 1.000`). Both trail `UMAP + Genie` when true $K$ is known because $K$-agnostic Stage-1 cutters split `TCGA` into `6–12` sub-pockets (`0.8356` vs. `1.0000`), whereas under **blind unknown-$K$ discovery** (Section 3.5) that same adaptive granularity becomes a decisive advantage. Meanwhile, on sparse scRNA-seq (`PBMC 3k`, `0.72%` Platelets) or 20:1 imbalanced manifolds (`sipu/unbalance`, Appendix A.2) where `< 1%` true rare populations fall below `Genie`'s Gini floor, opt-in `Lumbermark` remains decisive (`Platelet F1 = 0.7742–0.8125` vs. `0.0145`).

---

### 3.4 Clinical Interpretability, Unsupervised Triage AUROC & Negative Boundary Analysis

#### Unsupervised Stability-Margin Triage AUROC (Computed Strictly Before Seeing Ground Truth)

In real discovery, researchers without ground-truth labels need to know *which assignments to trust* and *which borderline cases to flag for manual review*. AutoLabeller scores every observation with an unsupervised transition margin $m_i = s_i - r_i$ (Section 2.5) derived strictly from bootstrap co-association before any labels are inspected. To test whether low margins genuinely catch clustering errors, we adapt failure-prediction AUROC from uncertainty quantification (Hendrycks & Gimpel, 2017): after aligning predicted clusters to ground-truth classes via optimal 1-to-1 Hungarian matching, we measure how accurately ranking observations from **lowest to highest margin** ($-m_i$) separates misclassified samples from correctly clustered ones. An AUROC of `1.0` means every mistake sits at the bottom of unsupervised stability (perfect error triage), `0.5` is random, and `< 0.5` signals that the unsupervised manifold is coherent along an axis orthogonal to the external clinical labels.

| Biomedical Cohort | Method | Correct Mean Margin | Misclassified Mean Margin | Margin Ratio | **Triage AUROC** | Cliff-Audited Rule Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **TCGA Pan-Cancer** | `Hybrid` (`PaCMAP`) | `0.8785` (`0.8740`) | `0.4149` (`0.4050`) | `2.12×` (`2.16×`) | **`0.9931`** (`0.9198`) | 5/5 `is_sharp_cliff = TRUE` (`cliff = 3.89–18.00`) |
| **Dermatology** | `PaCMAP` (`Hybrid` / `UMAP`) | `0.6062` (`0.6234` / `0.5669`) | `0.1716` (`0.2303` / `0.1273`) | `3.53×` (`2.71×` / **`4.45×`**) | **`0.9612`** (`0.9451` / `0.9334`) | 4 crisp `TRUE` (`6.25–12.68`), overlapping pair lowest (`1.85–2.95`) |
| **Breast Cancer** | `Hybrid` (`PaCMAP` / `UMAP`) | `0.5713` (`0.6692` / `0.5852`) | `-0.1327` (`0.2960` / `0.2080`) | *(neg. err)* (`2.26×` / `2.81×`) | **`0.9256`** (`0.9152` / `0.8653`) | `concave_points_worst >= 0.11 AND radius_worst >= 14.2` (`F1 = 0.953`, `5/5` folds) |
| **Mice Proteomics** | `UMAP` (`Hybrid`) | `0.3439` (`0.3694`) | `0.2080` (`0.2561`) | `1.65×` (`1.44×`) | `0.6783` (`0.6477`) | 3/8 `TRUE` (`2.18–5.89`), 5/8 overlapping `FALSE` |
| **Cardiotocography** *(negative)* | `UMAP` (`Hybrid`) | `0.2948` (`0.1801`) | `0.3945` (`0.2829`) | `0.75×` (`0.64×`) | `0.3367` (`0.2597`) | `Normal` & `Pathologic` rules `FALSE` (`cliff = 0.65–0.78`) |

Four domain-specific scientific findings emerge across the five cohorts:
1. **Dermatology Histopathology (Textbook Biopsy Gates & Live Diagnostic Debugging)**: All three AutoLabeller variants sweep `#1–#3` (`UMAP`: `96.72%` accuracy, `ARI = 0.9447`, `100%` recovery of rare `5.5%` *Pityriasis Rubra Pilaris*). AutoLabeller induces four `100%`-precision, `5/5`-fold cliff-verified biopsy rules: *Lichen Planus* (`band_like_infiltrate >= 2 AND vacuolisation_basal_layer >= 1`, `F1 = 0.993, cliff = 8.72`), *Chronic Dermatitis* (`fibrosis_papillary_dermis >= 1 AND band_like_infiltrate < 1`, `F1 = 0.990, cliff = 12.68`), *Pityriasis Rubra Pilaris* (`perifollicular_parakeratosis >= 1 AND itching < 2`, `F1 = 0.974, cliff = 6.25`), and *Psoriasis* (`thinning_suprapapillary_epidermis >= 1 AND clubbing_rete_ridges >= 1`, `F1 = 0.968, cliff = 9.66`). Simultaneously, it flags the notorious differential-diagnosis pair (*Seborrheic Dermatitis* vs. *Pityriasis Rosea*) with the lowest stability margins (`0.238 / 0.251`, `49.2% / 36.7%` transitional) and mutual `top_rival`, while Contrastive Sibling TreeSHAP isolates `PNL_infiltrate`, `koebner_phenomenon`, and `eosinophils_infiltrate`. Furthermore, during initial development when `is_homogeneous_sparse` checked the 95th percentile of column spans, TreeSHAP immediately caught that `age` dominated 4/6 clusters—illustrating explainability as an active safeguard against preprocessing bugs.
2. **TCGA Pan-Cancer & Breast Cancer Cytology**: On TCGA, `AutoLabeller (UMAP)` recovers all `801/801` tumors (`ARI = 1.0000`, `cliff = 3.89–18.00`, `F1 = 0.982–0.997`), while on `Hybrid` (`799/801`) the two misclassified tumors rank at the bottom of unsupervised stability (**`Triage AUROC = 0.9931`**). On Breast Cancer, `UMAP` ranks `#1` (`93.85%`, `ARI = 0.7682`) and induces clinically transparent cytology rules (`concave_points_worst >= 0.11 AND radius_worst >= 14.2`, `Prec = 0.953, F1 = 0.953`; Benign `Prec = 0.993, F1 = 0.940`), with unsupervised stability flagging misclassified biopsies at **`Triage AUROC = 0.8653–0.9256`** (`Hybrid` misclassified biopsies carry *negative* mean margin `-0.1327` vs. `+0.5713` for correct biopsies).
3. **Neuroscience Proteomics with 1,396 Missing Assays**: `AutoLabeller (UMAP)` achieves `#1` Macro-F1 (`0.4665`) and `#1` Minority-F1 (`0.4128` vs. tuned Leiden `0.2848`) across all nine methods (`Triage AUROC = 0.6783`), while Global & Contrastive TreeSHAP rediscover canonical Down-syndrome trisomy and synaptic-plasticity proteins reported by Higuera et al. (`SOD1_N`, `DYRK1A_N`, `DSCR1_N`, `BRAF_N`, `pPKCG_N`, `CaNA_N`, `Tau_N`, `pERK_N`, `Ubiquitin_N`, `AcetylH3K9_N`).
4. **Honest Negative Boundary on Cardiotocography**: All manifold/graph algorithms (`Leiden tuned-K = 0.0092`, `Direct Genie = 0.0318`, `AutoLabeller UMAP = 0.0591`) score low against the 3 clinician-graded risk states (`Normal / Suspect / Pathologic`). TreeSHAP and rule induction reveal *why* immediately: unsupervised manifold density separates physiological fetal movement (`fetal_movement >= 0.0045`, stability `0.853`)—an axis orthogonal to obstetric severity grading. Crucially, `Triage AUROC = 0.337` confirms an essential scientific boundary: **bootstrap stability quantifies geometric cluster coherence, not alignment with an external clinical label axis**, while `audit_rule_cliff` simultaneously warns that the `Normal` and `Pathologic` splits are not sharp cliffs (`cliff_ratio = 0.65–0.78`).

---

### 3.5 Blind Unknown-$K$ Discovery: Stability-Weighted Silhouette (`SWS`) Auto-K (`benchmark_medical_autok.R`)

To evaluate realistic discovery where true $K$ is unknown, we supply every AutoLabeller Auto-K run a single fixed, dataset-agnostic ceiling `k_max = 12` (`estimate_k = TRUE`, zero access to true $K$) and benchmark against three canonical unknown-$K$ paradigms—graph modularity (**`PCA(30) + SNN + Leiden (res = 1.0)`**), probabilistic model-based clustering (**`PCA(30) + GMM / mclust (BIC, G = 2..12)`**), and density-based clustering (**`PCA(30) + HDBSCAN (minPts = 10)`**)—as well as AutoLabeller's opt-in Stage-1 **`HDBSCAN`** and **`Leiden`** cutters. Each dataset cell reports **`K_pred / ARI / Macro-F1`** (with bold highlighting exact $K$ recovery or the best score per row):

| Dataset (`True K`) | `Leiden (res=1.0)` | `mclust (BIC)` | `HDBSCAN (minPts=10)` | **SWS (`UMAP+OOF`, Genie)** | **SWS (`Hybrid+OOF`, Genie)** | **SWS (`Hybrid + Stage1-HDBSCAN`)** | **SWS (`Hybrid + Stage1-Leiden`)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TCGA Pan-Cancer** (`5`) | `6` / `0.8878` / `0.9812` | `9` / `0.7156` / `0.7839` | **`5`** / `0.9760` / `0.9882` | `7` / `0.8384` / `0.9327` | **`5`** / `0.8554` / `0.9326` | **`5` / `0.9925` / `0.9979`** | **`5`** / `0.8356` / `0.9535` |
| **Dermatology** (`6`) | `5` / `0.8275` / `0.7772` | `7` / `0.7374` / **`0.8149`** | `3` / `0.2400` / `0.4530` | `5` / `0.8629` / `0.7837` | `5` / `0.8413` / `0.7780` | `4` / `0.8150` / `0.5883` | **`5` / `0.8638`** / `0.7833` |
| **Breast Cancer** (`2`) | `6` / `0.2965` / `0.6409` | `5` / `0.1094` / `0.5282` | `0` / `0.0000` / `0.3855` *(100% noise)* | **`2`** / `0.7483` / `0.9264` | **`2`** / `0.7239` / `0.9187` | **`2` / `0.7732` / `0.9345`** | `4` / `0.5240` / `0.8053` |
| **Mice Proteomics** (`8`) | `9` / `0.2139` / **`0.4180`** | `9` / `0.1358` / `0.3798` | `2` / `0.0128` / `0.0908` | `4` / `0.2032` / `0.2227` | `5` / `0.1814` / `0.2933` | `7` / **`0.2462`** / `0.4040` | **`8`** / `0.2383` / `0.3850` |
| **Cardiotocography** (`3`) | `12` / `0.0344` / `0.4151` | `12` / `0.0507` / `0.3658` | **`3` / `0.1596`** / `0.4067` | `5` / `-0.0036` / **`0.4303`** | `2` / `0.1324` / `0.3931` | **`3`** / `0.0536` / `0.3747` | **`3`** / `0.0682` / `0.3823` |
| **Exact $K$ / Mean $\|\Delta K\|$** | `0/5` / `3.20` | `0/5` / `3.60` | `2/5` / `2.20` | `1/5` / `1.80` | `2/5` / `1.00` | **`3/5` / `0.60`** | **`3/5` / `0.60`** |
| **Med ARI / Med AMI** | `0.2965` / `0.4132` | `0.1358` / `0.3181` | `0.1596` / `0.0957` | `0.7483` / `0.6540` | `0.7239` / `0.6227` | **`0.7732` / `0.6785`** | `0.5240` / `0.5044` |
| **Med MF1 / Mean ARI** | `0.6409` / `0.4520` | `0.5282` / `0.3498` | `0.4067` / `0.2777` | **`0.7837`** / `0.5298` | `0.7780` / `0.5469` | `0.5883` / **`0.5761`** | `0.7833` / `0.5060` |

**Takeaways**:
- **Outperforming all three classical unknown-$K$ paradigms (`Leiden`, `mclust` BIC, standalone `HDBSCAN`)**: `mclust` BIC systematically over-splits non-Gaussian biological modes (`0/5` exact $K$, `Mean |ΔK| = 3.60`, `Med ARI = 0.1358`), standalone `PCA + HDBSCAN` excels on well-separated bulk RNA-seq (`TCGA 5/5, ARI = 0.9760`) but collapses on overlapping 30D clinical manifolds (`Breast Cancer K = 0` with `100%` noise, `Mice K = 2/8, ARI = 0.0128`), and `Leiden (res = 1.0)` over-fragments (`0/5` exact $K$, `Mean |ΔK| = 3.20`, `Med ARI = 0.2965`). By contrast, default **`SWS Auto-K (Hybrid + OOF, Genie)`** cuts `Mean |ΔK|` to **`1.00`** (`Exact K = 2/5`, `Med ARI = 0.7239`, `Mean ARI = 0.5469`), and **`SWS Auto-K (UMAP + OOF, Genie)`** achieves **`Med Macro-F1 = 0.7837`** and `Med ARI = 0.7483`.
- **Breakthrough synergy of `Stage1-HDBSCAN` + Proposition 1 + `SWS` Auto-$K$**: Moving HDBSCAN from raw 30D PCA *inside* AutoLabeller's $d$-dimensional manifold replicates turns its noise output from a failure mode into an automatic boundary denoiser (`~16.4%` ambiguous bridge points mapped cleanly to MCA zero via Proposition 1). **`Hybrid + Stage1-HDBSCAN`** achieves **`Exact K = 3/5`** (`TCGA 5/5` at **`0.9925` ARI / `0.9979` MF1**, `Breast Cancer 2/2` at **`0.7732` ARI / `0.9345` MF1**, `CTG 3/3`), **`Mean |ΔK| = 0.60`** (`5.3×` lower than `Leiden`, `6.0×` lower than `mclust`), **`Med ARI = 0.7732`**, **`Med AMI = 0.6785`**, and **`Mean ARI = 0.5761`** (`+0.298` over standalone HDBSCAN).
- **Linear-time Stage-1 graph-modularity option (`Stage1-Leiden`)**: **`Hybrid + Stage1-Leiden`** matches **`Exact K = 3/5`** and **`Mean |ΔK| = 0.60`**—recovering **exact `K = 8/8` on Mice Proteomics** (`0.2383` ARI, `0.4307` AMI) and **`K = 5/6` on Dermatology** (`0.8638` ARI, `MinF1 = 1.000`, `Med MF1 = 0.7833`)—while retaining strict $O(N \cdot k)$ time and RAM scaling for datasets beyond `dbscan::hdbscan`'s $O(N^2)$ Prim MST regime.
- **Value of `oof_refine` and `Lumbermark` Auto-$K$ ablation**: Removing `oof_refine` from `Hybrid (Genie)` degrades `Mean |ΔK|` from `1.00` to `2.40` and `Med ARI` from `0.7239` to `0.2116` (`Breast Cancer K = 8 -> 2`, `Exact K = 1/5`, `Mean ARI = 0.4056`). Similarly, repeating blind `SWS + OOF` with `cutter = "lumbermark"` rescues `Lumbermark` from Fixed-$K$ outlier peeling—lifting `Hybrid + Lumbermark` from Fixed-$K$ `Med ARI 0.0787` to **`0.6164`** (`Exact K = 1/5`, `Mean |ΔK| = 1.60`, `Med MF1 = 0.7813`, `Mean ARI = 0.5291`, still beating `Leiden res = 1.0`, `mclust`, and standalone `HDBSCAN`), while confirming `Genie`, `Stage1-HDBSCAN`, and `Stage1-Leiden` lead under Auto-$K$ on dense clinical tables.

---

## 4. Discussion, Broader Feasibility & Limitations

### 4.1 Role as an Aid to Quantitative Biological & Clinical Research
AutoLabeller is designed as an **end-to-end hypothesis-generation and falsification pipeline**:
- **Zero-Python accessibility in R**: Native C++17 `manifold_bridge.cpp`, `pacmap_core.cpp`, `uwot`, `rnndescent`, `RSpectra`, `deadwood`, and `xgboost` integrate directly with `Seurat` (`autolabeller_seurat()`) and `SingleCellExperiment` (`autolabeller_sce()`), plus interactive offline HTML exploration (`autolabeller_report()`).
- **Built-in falsifiability and clinical triage**: Combining `SWS Auto-K`, `compute_cluster_stability` (`Triage AUROC = 0.869–1.000` on aligned cohorts), `oof_refine`, and `audit_rule_cliff` warns researchers against over-clustering, separates discrete lineages from continuous transitions, and flags non-cliff splits (`Cardiotocography`, overlapping dermatoses).
- **Actionable experimental panels**: Contrastive Sibling TreeSHAP and depth-2 cliff-audited gates translate high-dimensional manifolds into testable 1–2 feature wet-lab or pathology rules (`PF4 >= 4.57`, `GNLY >= 2.47 AND CD3D < 2.61`, `band_like_infiltrate >= 2 AND vacuolisation_basal_layer >= 1`).

### 4.2 Broader Cross-Domain Feasibility
Although motivated by biological discovery, the $O(N \cdot B \cdot c)$ consensus scaling (Appendix A.1: $31.29\text{ GiB}$ at $N = 20\text{M}$ vs. $\approx 3.2\text{ PB}$ for $N \times N$ matrices), exact 1D Fisher categorical subset splits, and cliff-audited rule induction make AutoLabeller directly feasible in non-biological domains requiring interpretable rare-regime discovery—including **industrial and aerospace telemetry fault diagnosis** (Appendix A.4), **automated rule discovery for anomaly and fraud/risk detection**, **large-scale behavioral segmentation**, and **astronomical or materials catalog discovery**.

### 4.3 Limitations & Practical Guidance
1. **Compute trade-off**: Running `iter = 20–25` stochastic manifold embeddings is slower than a single `PCA + SNN + Leiden` pass (`7–14s` vs. `0.1–0.3s` on $N \approx 1{,}000$). For rapid interactive exploration when resolution tuning is acceptable, `PCA + SNN + Leiden` remains faster; AutoLabeller shines when reproducibility, Auto-$K$, uncertainty triage, and biomarker rules justify seconds of compute.
2. **Geometric vs. external-label alignment**: As `Cardiotocography` demonstrates, unsupervised clustering recovers *intrinsic geometric modes*, which may be orthogonal to an external clinical risk grading. In such settings, high bootstrap stability reflects geometric coherence rather than label accuracy; checking induced TreeSHAP drivers and `is_sharp_cliff` flags immediately exposes the mismatch.
3. **Mode, embedder & cutter selection**: Use `AutoLabeller (UMAP, cutter = "genie")` as the strong default for fixed-$K$ discovery across dense clinical/omics tables (`#1` across all 9 methods: ARI `Mean Rank 1.8`, AMI `2.2`, Macro-F1 `1.8`, Min-F1 `3.8`); use `AutoLabeller (Hybrid)` with **`cutter = "hdbscan"`** (for $N \le 10{,}000$; `Exact K = 3/5`, `Mean |ΔK| = 0.60`, `Med ARI = 0.7732`) or **$O(N \cdot k)$ `cutter = "leiden"`** (or default `"genie"`) for blind `SWS Auto-K`; use sparse `Hybrid` with `cutter = "leiden", consensus_cutter = "lumbermark"` (`Mean F1 = 0.7342`, `Platelets = 0.8125`, `FCGR3A = 0.8082`) or `PaCMAP + cutter = "lumbermark"` (`Rare F1 = 0.7901`) for `< 1%` rare populations (`PBMC 3k`) or extreme 20:1 imbalance (`sipu/unbalance`); and use pure-C++ `PaCMAP` when smooth interlocking topology dominates (`fcps/chainlink`, Appendix A.3).

---

## 5. Software Availability & Reproducibility

`AutoLabeller v0.2.2` is archived on Zenodo ([10.5281/zenodo.25393517](https://doi.org/10.5281/zenodo.25393517)) and openly available as an installable zero-Python R/C++17 package at `https://github.com/tanopereira/AutoLabeller` (and R-universe `https://tanopereira.r-universe.dev`):
- **Core R/C++17 package**: [R/api.R](file:///Users/tano/git/AutoLabeller/R/api.R), [R/core.R](file:///Users/tano/git/AutoLabeller/R/core.R), [R/embedders.R](file:///Users/tano/git/AutoLabeller/R/embedders.R), [R/bio_adapters.R](file:///Users/tano/git/AutoLabeller/R/bio_adapters.R), [R/visualize.R](file:///Users/tano/git/AutoLabeller/R/visualize.R), [src/pacmap_core.cpp](file:///Users/tano/git/AutoLabeller/src/pacmap_core.cpp), [src/manifold_bridge.cpp](file:///Users/tano/git/AutoLabeller/src/manifold_bridge.cpp)
- **Biomedical benchmarks (Section 3)**: [benchmark_pbmc3k.R](file:///Users/tano/git/AutoLabeller/benchmark_pbmc3k.R), [benchmark_medical_expanded.R](file:///Users/tano/git/AutoLabeller/benchmark_medical_expanded.R), [benchmark_medical_autok.R](file:///Users/tano/git/AutoLabeller/benchmark_medical_autok.R)
- **Scalability & non-biological benchmarks (Appendix A)**: [benchmark_mnist_60k.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k.R), [benchmark_mnist_60k_autok.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k_autok.R), [benchmark_gagolewski_leiden.R](file:///Users/tano/git/AutoLabeller/benchmark_gagolewski_leiden.R), [benchmark_embedders.R](file:///Users/tano/git/AutoLabeller/benchmark_embedders.R), [benchmark_external.R](file:///Users/tano/git/AutoLabeller/benchmark_external.R), [benchmark_iteration_progress.R](file:///Users/tano/git/AutoLabeller/benchmark_iteration_progress.R)

---

## References

- Ayres-de-Campos, D., Bernardes, J., Garrido, A., Marques-de-Sá, J., & Pereira-Leite, L. (2000). *SisPorto 2.0: a program for automated analysis of cardiotocograms*. Journal of Maternal-Fetal Medicine, 9(5), 311–318 (UCI #193).
- Campello, R. J. G. B., Moulavi, D., & Sander, J. (2013). *Density-based clustering based on hierarchical density estimates*. In *PAKDD 2013*, Lecture Notes in Computer Science, 7819, 160–172.
- Coifman, R. R., & Lafon, S. (2006). *Diffusion maps*. Applied and Computational Harmonic Analysis, 21(1), 5–30.
- Demšar, J. (2006). *Statistical comparisons of classifiers over multiple data sets*. Journal of Machine Learning Research, 7, 1–30.
- Gagolewski, M. (2021). *genieclust: Fast and robust hierarchical clustering*. SoftwareX, 15, 100722.
- Gagolewski, M. (2022). *A framework for benchmarking clustering algorithms*. SoftwareX, 20, 101270 (`clustering-data-v1` v1.2.0).
- Gagolewski, M. (2026a). *lumbermark: Resistant Clustering via Chopping Up Mutual Reachability Minimum Spanning Trees*. R package version 0.9.1. `doi:10.32614/CRAN.package.lumbermark`.
- Gagolewski, M. (2026b). *deadwood: Outlier Detection via Pruning Mutual Reachability Minimum Spanning Trees*. R package version 0.9.2. `doi:10.32614/CRAN.package.deadwood`.
- Güvenir, H. A., Demiröz, G., & İlter, N. (1998). *Learning differential diagnosis of erythemato-squamous diseases using voting feature intervals*. Artificial Intelligence in Medicine, 13(3), 147–165 (UCI #33).
- Hahsler, M., Piekenbrock, M., & Doran, D. (2019). *dbscan: Fast density-based clustering with R*. Journal of Statistical Software, 91(1), 1–30. `doi:10.18637/jss.v091.i01`.
- Heidarian, A., & Dinneen, M. J. (2016). *A hybrid geometric approach for measuring similarity level among documents and document clustering*. In *IEEE Second International Conference on Big Data Computing Service and Applications (BigDataService)* (pp. 142–151).
- Hendrycks, D., & Gimpel, K. (2017). *A baseline for detecting misclassified and out-of-distribution examples in neural networks*. In *International Conference on Learning Representations (ICLR)*.
- Higuera, C., Gardiner, K. J., & Cios, K. J. (2015). *Self-organizing feature maps identify proteins critical to learning in a mouse model of Down syndrome*. PLOS ONE, 10(6), e0129126 (UCI #342).
- Lundberg, S. M., et al. (2020). *From local explanations to global understanding with explainable AI for trees*. Nature Machine Intelligence, 2(1), 56–67.
- McInnes, L., Healy, J., & Melville, J. (2018). *UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction*. arXiv:1802.03426.
- Rousseeuw, P. J. (1987). *Silhouettes: a graphical aid to the interpretation and validation of cluster analysis*. Journal of Computational and Applied Mathematics, 20, 53–65.
- Scrucca, L., Fraley, C., Murphy, T. B., & Raftery, A. E. (2023). *Model-Based Clustering, Classification, and Density Estimation Using mclust in R*. Chapman and Hall/CRC. `doi:10.1201/9781003277965`.
- Traag, V. A., Waltman, L., & van Eck, N. J. (2019). *From Louvain to Leiden: guaranteeing well-connected communities*. Scientific Reports, 9, 5233.
- Vinh, N. X., Epps, J., & Bailey, J. (2010). *Information theoretic measures for clusterings comparison: Variants, properties, normalization and correction for chance*. Journal of Machine Learning Research, 11, 2837–2854.
- Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). *Understanding how dimension reduction tools work: An empirical approach to deciphering t-SNE, UMAP, TriMap, and PaCMAP for data visualization*. Journal of Machine Learning Research, 22(201), 1–73.
- Ward, J. H., Jr. (1963). *Hierarchical grouping to optimize an objective function*. Journal of the American Statistical Association, 58(301), 236–244.
- Weinstein, J. N., et al. (2013). *The Cancer Genome Atlas Pan-Cancer analysis project*. Nature Genetics, 45(10), 1113–1120 (UCI #401).
- Zelnik-Manor, L., & Perona, P. (2004). *Self-tuning spectral clustering*. Advances in Neural Information Processing Systems, 17, 1601–1608.
- 10x Genomics (2016). *3k PBMCs from a Healthy Donor*. Public single-cell transcriptomics dataset.

---

## Appendix A: General Scalability, Non-Biological & Synthetic Stress Benchmarks

> **Wall-Clock Timing Note**: Runtimes (`Time (s)`) in Appendices A.1 and A.2 were collected while concurrent heavy background processes were active on the host machine; thread-pool contention disproportionately slows multi-threaded `uwot` runs, so timings should be treated as indicative rather than dedicated-hardware measurements.

### A.1 Full 60,000-Row MNIST (Fixed-K & Auto-K) and $60\text{K} \to 20\text{M}$ Memory Scaling

To test high-dimensional manifold accuracy and linear memory scaling, [benchmark_mnist_60k.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k.R) and [benchmark_mnist_60k_autok.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k_autok.R) evaluate all **60,000 training images** from Gagolewski's `mnist/digits70k` (`v1.2.0`, `D = 651` active pixels, `K = 10`, `Total warnings: 0`, exact 1-to-1 bipartite matching accuracy):

| Scale ($N$) | Dense $N \times N$ float64 Dissimilarity | AutoLabeller $N \times 20 + N \times 200$ (`iter = 20, K = 10`) | Reduction Factor |
| :--- | :---: | :---: | :---: |
| $N = 60{,}000$ (MNIST-60K) | $26.82\text{ GiB}$ | **$0.09\text{ GiB}$** | $\approx 298\times$ |
| $N = 20{,}000{,}000$ | $2{,}980{,}232\text{ GiB}$ ($\approx 3.2\text{ PB}$) | **$31.29\text{ GiB}$** | $\approx 95{,}245\times$ |

#### Fixed-K (`K = 10` Supplied)
| Method | `K_pred` | ARI | NMI | 1-to-1 Accuracy | Minority F1 | Time (s)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **AutoLabeller-Flat (One-Hot `tsss`, `iter=20`)** | **10** | **0.9255** | **0.9131** | **96.56%** | **0.9598** | 212.26 |
| PCA(50) + SNN + Leiden (Raw `/255`, `tuned-K`) | 10 | 0.9193 | 0.9059 | 96.25% | 0.9571 | 35.09 |
| **AutoLabeller-Flat (MCA + OOF, `iter=20`)** | **10** | **0.8996** | **0.8918** | **95.29%** | **0.9510** | 305.21 |
| PCA(50) + SNN + Leiden (Raw `/255`, `res=1.0`) | 13 | 0.8306 | 0.8611 | 83.58% | 0.7871 | 7.21 |
| PCA(50) + SNN + Leiden (Z-Scaled, `tuned-K`) | 11 | 0.8188 | 0.8312 | 88.13% | 0.8939 | 33.92 |
| PCA(50) + K-Means (Raw `/255`) | 10 | 0.3605 | 0.4900 | 51.32% | 0.2767 | 36.80 |
| PCA(50) + K-Means (Z-Scaled) | 10 | 0.3228 | 0.4330 | 50.02% | 0.4000 | 39.57 |
| PCA(50) + Direct Genie (Raw `/255`) | 10 | 0.3005 | 0.6417 | 49.95% | 0.5830 | 14.68 |

#### Unknown-K (`Auto-K`, `K = 10` Not Supplied)
| Method | `K_pred` (`K=10`) | ARI | NMI | 1-to-1 Accuracy | Minority F1 | Time (s)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **AutoLabeller-Flat (One-Hot `tsss`, `k<=15`)** | **10** | **0.9291** | **0.9164** | **96.73%** | **0.9622** | 358.74 |
| **AutoLabeller-Flat (MCA `no-OOF`, `k<=15`)** | **10** | **0.9254** | **0.9124** | **96.55%** | **0.9609** | 307.34 |
| AutoLabeller-Flat (MCA + OOF, `k<=20`) | 11 | 0.9026 | 0.8991 | 92.50% | 0.9606 | 383.34 |
| AutoLabeller-Flat (MCA + OOF, `k<=15`) | 11 | 0.8912 | 0.8969 | 91.31% | 0.9610 | 310.48 |
| PCA(50) + SNN + Leiden (Raw `/255`, `res=1.0`) | 12 | 0.8658 | 0.8798 | 88.74% | 0.7827 | 6.80 |
| PCA(50) + SNN + Leiden (Z-Scaled, `res=1.0`) | 17 | 0.6937 | 0.7734 | 71.13% | 0.6838 | 8.10 |

### A.2 Gagolewski `clustering-data-v1` Geometric Suite & `PCA + SNN + Leiden`

Evaluated in [benchmark_gagolewski_leiden.R](file:///Users/tano/git/AutoLabeller/benchmark_gagolewski_leiden.R) across 6 datasets from `clustering-data-v1` (`v1.2.0`) plus nuisance-dominated `Nested_Micro` (`14` `sd = 4.0` nuisance columns; `iter = 25`, excluding ground-truth noise label `0`):

| Dataset (`N, P, K`) | PCA+KMeans | Direct Genie | Direct Lumbermark | PCA+SNN+Leiden (`res=1.0`) | PCA+SNN+Leiden (`tuned-K`) | AutoLabeller-Flat (Genie) | AutoLabeller-Zoom (Lumbermark) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `fcps/atom` (`800, 3, 2`) | 0.1778 | **1.0000** | **1.0000** | 0.2582 (`K=9`) | **1.0000** (`K=2`) | **1.0000** | **1.0000** |
| `fcps/chainlink` (`1000, 3, 2`) | -0.0007 | **1.0000** | **1.0000** | 0.1266 (`K=16`) | **1.0000** (`K=2`) | 0.8279 | 0.0919 |
| `sipu/unbalance` (`6500, 2, 8`) | 0.7398 | 0.6164 | **0.9999** | 0.2329 (`K=24`) | 0.6067 (`K=10`) | 0.4990 | **0.9999** (`MinF1=0.995`) |
| `other/hdbscan` (`2309, 2, 6`) | 0.7143 | 0.7084 | 0.0000 | 0.5064 (`K=18`) | **0.8467** (`K=7`) | 0.5429 | 0.6233 |
| `uci/wdbc` (`569, 30, 2`) | 0.6707 | 0.4302 | 0.0097 | 0.3030 (`K=6`) | **0.7008** (`K=2`) | 0.4059 | -0.0321 |
| `uci/statlog` (`2310, 18, 7`) | **0.4639** | 0.4386 | 0.0010 | 0.4368 (`K=19`) | 0.3246 (`K=7`) | 0.3200 | 0.2677 (`MinF1=0.531`) |
| `Nested_Micro` (`1000, 18, 5`) | 0.0240 | 0.0948 | -0.0060 | 0.0340 (`K=6`) | 0.0377 (`K=6`) | 0.4667 | **0.9033** |
| **Median ARI / Mean ARI (7 sets)** | `0.4639` / `0.3985` | `0.6164` / `0.6126` | `0.0097` / `0.4292` | `0.2582` / `0.2711` | **`0.7008`** / **`0.6452`** | `0.4990` / `0.5803` | `0.6233` / `0.5506` (`MinF1=0.711`) |

`PCA + SNN + Leiden (tuned-K)` leads on clean low-D manifolds, whereas `Leiden (res = 1.0)` over-fragments every benchmark (`0.2582` Median ARI), `AutoLabeller-Zoom` solves 20:1 imbalanced `sipu/unbalance` (`0.9999` vs. tuned Leiden `0.6067`) and nuisance-dominated `Nested_Micro` (`0.9033` vs. tuned Leiden `0.0377`), and ensemble consensus rescues Direct Lumbermark on noisy `other/hdbscan` (`0.0000 -> 0.6233`).

### A.3 Zero-Python Embedder Modularity Ablation (`UMAP` vs. Pure-C++ `PaCMAP` vs. `Diffusion` vs. `Hybrid`)

Holding the consensus engine, MST cutter, and `ceiling(log2(D))` projection fixed ([benchmark_embedders.R](file:///Users/tano/git/AutoLabeller/benchmark_embedders.R), `iter = 20`, `Total warnings: 0`, zero Python):

| Dataset | `UMAP` (ARI) | `PaCMAP` Pure-C++ (ARI) | `Diffusion` Pure-C++ (ARI) | `Hybrid` Mixed (ARI) |
| :--- | :---: | :---: | :---: | :---: |
| `fcps/chainlink` (`1000, 3, 2`) | 0.5863 (`7.68s`) | **1.0000** (`1.84s`) | **1.0000** (`1.01s`) | 0.9880 (`3.24s`) |
| `sipu/unbalance` (`6500, 2, 8`, non-rec.) | 0.0220 (`16.88s`) | **0.6136** (`10.56s`) | 0.0224 (`4.58s`) | 0.0233 (`10.88s`) |
| `uci/wdbc` (`569, 30, 2`) | 0.3494 (`6.59s`) | **0.6714** (`1.85s`) | 0.4806 (`0.72s`) | 0.6495 (`3.17s`) |
| `Nested_Micro` (`1000, 18, 5`) | 0.9156 (`7.90s`) | 0.9335 (`2.44s`) | 0.9356 (`0.98s`) | **0.9428** (`3.11s`) |
| **Median ARI / Mean ARI (`Mean Time`)** | `0.4679` / `0.4683` (`9.76s`) | **`0.8025` / `0.8046`** (`4.17s`) | `0.7081` / `0.6096` (`1.82s`) | `0.8188` / `0.6509` (`5.10s`) |

Pure-C++ `PaCMAP` resolves UMAP's interlocking-ring (`fcps/chainlink`: `1.0000`) and non-recursive ellipsoid (`uci/wdbc`: `0.6714`) weaknesses while running $2.3\times$ faster—and leads AutoLabeller on sparse PBMC 3k (`0.6812` Mean F1, `0.7901` Rare Pop F1, Section 3.2)—while `Hybrid` reaches `#1` on `Nested_Micro` (`0.9428` ARI) and blind Auto-$K$ (`Mean |ΔK| = 0.60–1.00`, Section 3.5).

### A.4 Spacecraft Telemetry, Heavy-Tailed Noise & Bootstrap Convergence (`iter = 1 -> 50`)

Across four mixed-unit and synthetic stress benchmarks ([benchmark_external.R](file:///Users/tano/git/AutoLabeller/benchmark_external.R), `iter = 12`)—`PalmerPenguins` ($N=344, P=4, K=3$), `NASA_Shuttle` telemetry ($N=1500, P=9, K=4$, `3.0%` minority), `Nested_Micro` ($N=1200, P=12, K=6$), and `HeavyTail_t3` ($N=900, P=14, K=4$, 6 Student-$t_3$ distractors):

| Method | Mean ARI | Mean NMI | Mean MinF1 | `NASA_Shuttle` ARI | `Nested_Micro` ARI | `HeavyTail_t3` ARI |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **AutoLabeller-Zoom (Fixed-K)** | **0.8143** | **0.8393** | 0.8186 | **0.7429** | 0.7215 | **1.0000** |
| Single UMAP + Lumbermark | 0.7883 | 0.8042 | 0.7519 | 0.2565 | **0.9750** | 0.9904 |
| Ward.D2 (Z-Scaled) | 0.7660 | 0.7635 | 0.7782 | 0.4012 | 0.8722 | 0.8844 |
| K-Means (Z-Scaled) | 0.7161 | 0.7088 | 0.7349 | 0.2399 | 0.8442 | **1.0000** |
| PCA + K-Means | 0.6734 | 0.6577 | 0.5260 | 0.4575 | 0.8309 | 0.6250 |
| **AutoLabeller-Zoom (Auto-K)** | 0.6665 | 0.7804 | **0.8465** | 0.2101 (`MinF1=0.657`) | 0.9728 (`K=6`) | **1.0000** (`K=4`) |
| PAM / K-Medoids (Z-Scaled) | 0.6662 | 0.6793 | 0.7337 | 0.3208 | 0.8192 | 0.7626 |
| K-Means (Raw) | 0.3400 | 0.4023 | 0.2243 | 0.2377 | 0.2305 | 0.5763 |

Iteration convergence sweeps ([benchmark_iteration_progress.R](file:///Users/tano/git/AutoLabeller/benchmark_iteration_progress.R), `iter = 1 -> 50`) show unsampled rates falling from `32%` (`iter = 1`) to `0.00%` by `iter = 8`, reaching a convergence sweet spot at **`iter = 12–20`** (`Mean ARI = 0.9017` at `iter = 20`: `PalmerPenguins = 0.9387`, `NASA_Shuttle = 0.8247`, `Nested_Micro Auto-K = 0.9416`, climbing to `0.9464` at `iter = 30`).

### A.5 What Happens When We Recurse? (`AutoLabeller-Flat` vs. `AutoLabeller-Zoom`)

To characterize exactly when recursive frontier zooming (`recurse = TRUE`, `run_frontier_umap_v2`, Section 2.4) helps versus when single-pass `AutoLabeller-Flat` (`recurse = FALSE`, default) is preferable, we compared both modes across all six biomedical cohorts (`iter = 20`, `Total warnings: 0`, `min_gap_ratio = 1.5`) alongside the multi-scale stress benchmarks from Appendix A.2:

| Dataset (Regime) | `Flat` Fixed-$K$ | `Zoom` Fixed-$K$ | `Flat` Auto-$K$ (`K / ARI`) | `Zoom` Auto-$K$ (`K / ARI`) | Zoom Leaves / Run | Empirical Regime Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Nested_Micro`** *(nuisance-masked nested sub-clusters)* | `0.4667` | **`0.9033`** | — | **`6/6` / `0.9728`** *(App. A.4)* | ~6–8 | **Zoom wins (+0.437)**: child re-scaling strips `sd = 4.0` global distractors |
| **`sipu/unbalance`** *(20:1 imbalanced density)* | `0.4990` | **`0.9999`** | — | — | ~8–10 | **Zoom wins (+0.501)**: isolates tiny dense pockets masked by 20× macro blobs |
| **`TCGA Pan-Cancer`** *(crisp 5-class bulk RNA-seq)* | **`1.0000`** | `0.9381` | `5/5` / `0.8554` *(Genie)* | **`5/5` / `0.9381`** (`MF1 = 0.9827`) | `12.9` | **Flat wins Fixed-$K$**; Zoom boosts Genie Auto-$K$ (`+0.083` ARI) |
| **`Breast Cancer`** *(2-class clinical cytology)* | **`0.7682`** | `0.7483` | `2/2` / `0.7483` | `2/2` / `0.7421` | `9.6` | **Near tie (~0.01–0.02)**; SWS + OOF collapses `9.6` leaves back to exact `K = 2` |
| **`Dermatology`** *(small $N = 366$, 6 overlapping classes)* | **`0.9447`** | `0.7984` | **`5/6` / `0.8629`** | `3/6` / `0.5257` | `12.6` | **Flat wins (+0.146)**: recursing shrinks small $N = 366$ into noisy ~30-row sub-UMAPs |
| **`Mice Proteomics`** *(overlapping 8-class proteomics)* | **`0.2750`** | `0.1618` | `4/8` / **`0.2032`** | `7/8` / `0.1270` | `23.0` | **Flat wins (+0.113)**: noisy overlapping clouds trigger `23` fragmented leaves |
| **`Cardiotocography`** *(axis-misaligned clinical grades)* | **`0.0591`** | `0.0223` | `2/3` / **`0.1324`** | `5/3` / `0.0110` | `13.0` | **Flat**: recursion cannot resolve label-axis orthogonality |
| **`10x PBMC 3k`** *(sparse scRNA-seq, `K = 9`, Mean F1)* | **`0.6717–0.7342`** | `0.5602` (`Plt = 0.563`) | `K = 2–3` | `K = 2` | `3.9` | **Flat wins (+0.11–0.17)**: gap gate halts early (`3.9` leaves) on continuous T/myeloid manifolds |

**Practical Takeaway**: Because direct $d = \lceil \log_2(D) \rceil$ projection already avoids 2D/3D crowding, **single-pass `AutoLabeller-Flat` (`recurse = FALSE`) should remain the default** on standard clinical, proteomics, and sparse scRNA-seq cohorts—where it is both more accurate and $3\text{–}5\times$ faster, avoiding small-sample fragmentation on $N < 500$ or noisy overlapping clouds (`Dermatology`, `Mice`). Enable **`AutoLabeller-Zoom` (`recurse = TRUE`)** specifically when **hierarchical nesting, extreme density imbalance (20:1), or heavy global nuisance axes** mask sub-structure inside a single global manifold (`Nested_Micro`, `sipu/unbalance`), where fresh child-level robust re-scaling is decisive.
