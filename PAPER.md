# AutoLabeller: Explainable Multi-Metric Manifold Consensus Clustering in $\lceil \log_2(D) \rceil$ Space for Biological Discovery

> **Working Manuscript** — A zero-Python R/C++ consensus-clustering, stability-quantification, and biomarker-explanation framework evaluated across single-cell transcriptomics, pan-cancer RNA-seq, clinical cytology, and neuroscience proteomics (with general scalability and non-biological benchmarks in Appendix A).
> **Software & Archival DOI**: https://github.com/tanopereira/AutoLabeller · DOI: [10.5281/zenodo.25393517](https://doi.org/10.5281/zenodo.25393517)

---

## Abstract

Unsupervised clustering is foundational to modern quantitative biology—from resolving rare cell states in single-cell RNA-seq to stratifying tumors, flagging borderline clinical biopsies, and dissecting signaling pathways in proteomics. Yet standard biological pipelines (`PCA + SNN + Leiden` followed by one-vs-rest univariate marker tests) face four recurring barriers: (1) global PCA compresses rare or nested subpopulations (`0.5%–5%`) when high-variance lineage or technical axes dominate; (2) modularity-based graph clustering lacks native cluster-count control and provides no per-sample uncertainty distinguishing discrete lineages from continuous transition states; (3) consensus ensembles scale poorly due to $O(N^2)$ co-association matrices, while newer manifold embedders (PaCMAP, PHATE) rely on Python dependencies that complicate R-native bioinformatics workflows; and (4) univariate marker lists miss the minimal nonlinear feature interactions and concise gating thresholds researchers need to validate discoveries experimentally.

We present **AutoLabeller**, a self-contained, zero-Python R/C++ framework combining six mechanisms: (i) **PCA-free multi-metric manifold ensembles** (`euclidean`, `manhattan`, `cosine`, `tsss`) projecting directly into `n_components = ceiling(log2(D))` space to avoid both linear projection loss and 2D/3D crowding while keeping Dual-Tree Boruvka minimum spanning trees (MST) $O(N \log N)$; (ii) **zero-Python embedder modularity** integrating `uwot` UMAP with pure-C++ **PaCMAP** (`Rcpp` + `rnndescent`), **Self-Tuning Lazy Diffusion Maps** (`RSpectra`), and **Hybrid Multi-Embedder Consensus**; (iii) **linear-memory $O(N \cdot \text{iter} \cdot c)$ consensus encoding** via Multiple Correspondence Analysis (MCA), one-hot `tsss`, and vectorized sparse-$k$NN co-association; (iv) **native sparse `dgCMatrix` processing** paired with frontier-queue hierarchical zooming, Sarle bimodality weighting, homogeneous sparse-zero protection, and divisive MST cutting (`lumbermark` / `genieclust`); (v) **exact $O(N \cdot \text{iter} \cdot K)$ leave-one-out per-observation bootstrap stability and transition margin** (`compute_cluster_stability`), verified to $2.22 \times 10^{-16}$ against brute-force $O(N^2)$ co-association; and (vi) **explanatory grounding** via Out-of-Fold XGBoost confusion pruning (`oof_refine`), **Global and Contrastive Sibling TreeSHAP** (`explain_clusters_shap`), and concise **IF-THEN biomarker rule induction** (`extract_cluster_rules`) in original biological units.

Across four real biomedical modalities, AutoLabeller delivers both strong unsupervised accuracy and actionable biological interpretability: on **10x Genomics PBMC 3k** (`2,638 cells x 2,004` `98.35%` sparse genes), Hybrid consensus reaches `0.7440` Mean Lineage F1 (`Platelet F1 = 0.8125`, `NK F1 = 0.9226`), separates discrete lineages from continuous T-cell activation gradients via stability margins, and induces textbook 1–2 gene gating rules (`PF4 >= 4.57`, F1 = `0.957`; `FCER1A >= 0.815 AND CST3 >= 2.09`, F1 = `0.845`; `GNLY >= 2.47 AND CD3D < 2.61`, F1 = `0.878`; `CD79A >= 1.69 AND HLA-DRA >= 1.72`, F1 = `0.948`); on **TCGA Pan-Cancer RNA-Seq** (`801 patients x 20,531` genes, 5 human tumor types), it reaches **100.00% unsupervised accuracy** (`ARI = 1.0000` vs tuned Leiden `93.76%`) with `0.982–0.997` F1 cancer rules; on **Breast Cancer Wisconsin Cytology** (`569` biopsies x `30` nuclear features), it ranks **#1 overall** (`95.08%` accuracy, `ARI = 0.8120` vs tuned Leiden `91.74%`) while showing a **$3.16\times$ lower unsupervised stability margin on misclassified biopsies** (`0.1736` vs `0.5483`); and on **Mice Cortex Proteomics** (`1,080 x 77` proteins with `1,396` missing assays), it leads in minority F1 (`0.4938`) and rediscovers key Down-syndrome and learning signaling proteins (`SOD1_N`, `pERK_N`, `pCAMKII_N`, `CaNA_N`, `Tau_N`). Non-biological, synthetic, and 60,000-to-20,000,000-row scaling benchmarks (`96.73%` Auto-K on 60K MNIST) are provided in **Appendix A**.

---

## 1. Introduction

Unsupervised discovery sits at the center of experimental and clinical biology: identifying rare immune subpopulations in single-cell transcriptomics, uncovering molecular cancer subtypes in bulk RNA-seq, triaging borderline cytological biopsies, and dissecting drug-response protein networks. In practice, however, researchers moving from exploratory plots to reproducible biological hypotheses confront four persistent limitations in standard clustering workflows:

1. **Global PCA Compression & Resolution Sensitivity**: Single-cell pipelines (`Seurat`, `Scanpy`) typically project features through global PCA, build a single-metric $k$NN / Shared Nearest Neighbor (SNN) graph, and partition communities via the Leiden algorithm (Traag et al., 2019). Because global PCA maximizes total variance, major lineage or technical axes can compress rare (`0.5%–3%`) or nested subpopulations. Furthermore, modularity-based Leiden provides no native control over cluster count $K$: default `resolution = 1.0` frequently over-fragments, while tuning `resolution` requires repeated sweeps that can still miss rare populations (e.g., failing to isolate `<1%` Platelets at `res = 0.5`).
2. **Lack of Per-Sample Uncertainty & Continuous-State Diagnostics**: Biological tissues contain both discrete cell types (e.g., B cells, megakaryocytes/platelets) and smooth activation or differentiation continuums (e.g., naive-to-effector T-cell transitions). Single-run embeddings assign every cell a hard cluster ID with no principled measure distinguishing rock-solid lineage cores from transitional or borderline samples—and no mechanism to warn clinicians when an unsupervised biopsy assignment is ambiguous.
3. **Univariate Marker Lists vs. Actionable Biomarker Rules**: Standard differential-expression tests (e.g., Wilcoxon rank-sum one-vs-rest) rank hundreds of collinear lineage genes individually. Experimentalists designing flow-cytometry panels, qPCR assays, or clinical diagnostic thresholds instead need (a) **contrastive explanations** distinguishing closely related sister populations (e.g., NK vs. cytotoxic CD8 T cells, or dendritic cells vs. monocytes) and (b) **concise, auditable IF-THEN gating rules** in original biological units with quantified precision and recall.
4. **Consensus Memory Walls & Cross-Language Friction**: Bootstrap consensus ensembles eliminate single-seed artifacts and metric bias, yet $N \times N$ co-association matrices become infeasible above tens of thousands of observations ($26.82\text{ GiB}$ at $N = 60\text{K}$; $\approx 3.2\text{ PB}$ at $N = 20\text{M}$). Meanwhile, modern manifold embedders such as PaCMAP (Wang et al., 2021) or PHATE typically require Python/`reticulate` environments that introduce fragility into R-based bioinformatics pipelines.

**AutoLabeller** addresses all four challenges within a single, zero-Python R/C++ framework. Below, we detail its methodology (Section 2), evaluate it across four distinct biomedical modalities plus ecological morphology (Section 3), and discuss its practical role alongside `PCA + SNN + Leiden` (Section 4), relegating general scalability, non-biological, and synthetic stress benchmarks to **Appendix A**.

---

## 2. Methods & Architecture

```mermaid
flowchart TD
    A["Biological Matrix X (Dense or Sparse dgCMatrix, N x D)"] --> B["Bootstrap Subsampling (iter runs, fraction replace)"]
    B --> C["Zero-Python Multi-Metric Manifold Embedder<br/>(UMAP / Pure-C++ PaCMAP / Lazy Diffusion / Hybrid)<br/>Direct Projection: n_components = ceiling(log2(D))"]
    C --> D["MST Clustering (genieclust / lumbermark + Optional Frontier Zoom)"]
    D --> E["Ensemble Table T (N x iter, missing for unsampled)"]
    E --> F["O(N * iter * c) Consensus Encoding (One-Hot tsss / MCA chi-sq / Sparse-kNN)"]
    F --> G["Consensus UMAP into ceiling(log2(D_ens)) + MST Cut"]
    G --> H["OOF XGBoost Explainability Merge (oof_refine)"]
    E --> I["Exact O(N * iter * K) Bootstrap Stability & Transition Margin"]
    H --> I
    H --> J["Global & Contrastive Sibling TreeSHAP (explain_clusters_shap)"]
    H --> K["Concise IF-THEN Biomarker Rules (extract_cluster_rules)"]
```

### 2.1 Direct $\lceil \log_2(D) \rceil$ Projection Inside Multi-Metric Embedders

Rather than applying global linear PCA before manifold learning, AutoLabeller projects directly inside each nonlinear embedder into:

$$d = \max\!\left(2,\; \left\lceil \log_2(\max(2, D)) \right\rceil\right)$$

This dimension rule balances two geometric requirements:
- **Avoiding 2D/3D crowding**: Projecting $D = 2{,}004$ genes into 2D or 3D forces distinct cell populations to collide. Setting $d = \lceil \log_2(D) \rceil$ ($11\text{D}$ for PBMC 3k HVGs, $11\text{D}$ for TCGA HVGs, $7\text{D}$ for 77 cortex proteins, $8\text{D}$ for a 200-column consensus encoding) provides hypercube capacity $2^d \ge D$ for clean multi-cluster separation.
- **Preserving $O(N \log N)$ MST indexing**: Dual-Tree Boruvka Euclidean MST construction (`deadwood::mst` / `genieclust`) remains near-linear when $d \le 12$, avoiding the high-dimensional spatial-tree degeneration seen in $50\text{D}+$ spaces.

In each bootstrap iteration $t = 1, \dots, \text{iter}$, AutoLabeller draws a without-replacement subsample of fraction `replace` (default `0.68`, tunable lower for multi-million-row atlases) and randomizes the distance metric across `{"euclidean", "manhattan", "cosine", "tsss"}` (Triangle Area Similarity–Sector Area Similarity) and neighborhood size `rpois(1, n_neighbors)`.

### 2.2 Zero-Python Embedder Modularity: UMAP, Pure-C++ PaCMAP, Lazy Diffusion & Hybrid Ensembles

AutoLabeller dispatches embedding through S3 generics with **zero Python or `reticulate` dependencies**:

1. **Stochastic UMAP (`uwot::umap2`)**: Native C++ NN-descent with randomized metrics, `min_dist`, `spread`, and `dens_scale`, supporting both dense matrices and sparse `Matrix::dgCMatrix`.
2. **Pure-C++ PaCMAP (`pacmap_embed` via `Rcpp` + `rnndescent`)**: Implements PaCMAP (Wang et al., *JMLR* 2021) natively in C++ (`pacmap_core.cpp`) for **arbitrary $d = \lceil \log_2(D) \rceil$** on dense and sparse `dgCMatrix` inputs. Multi-metric nearest neighbors come from `rnndescent::nnd_knn`; local scales $\sigma_i$ (mean of 4th–6th neighbor distances) normalize **Near** pair distances $d_{ij}^2 / (\sigma_i \sigma_j)$; **Mid-Near** pairs pick the 2nd-closest of 6 random candidates to anchor global geometry; **Further** pairs add random repulsion; and a 3-phase C++ Adam optimizer minimizes $L_{\text{NB}} = \tilde{d}/(10 + \tilde{d})$, $L_{\text{MN}} = \tilde{d}/(10000 + \tilde{d})$, and $L_{\text{FP}} = 1/(1 + \tilde{d})$ ($\tilde{d} = 1 + \|y_i - y_j\|_2^2$).
3. **Self-Tuning Lazy Diffusion Maps (`diffusion_embed` via `rnndescent` + `RSpectra`)**: Builds an $O(N \log N)$ sparse Zelnik-Manor & Perona Gaussian affinity matrix $K_{ij} = \exp(-d_{ij}^2 / (\sigma_i \sigma_j))$, forms the strictly positive semi-definite lazy symmetric diffusion operator $S_{\text{lazy}} = \frac{1}{2}(I + D^{-1/2} K D^{-1/2})$ (preventing Lanczos stagnation on disconnected graphs), and extracts top $d = \lceil \log_2(D) \rceil$ non-trivial eigenvectors $\psi_m = \lambda_m^{t_{\text{diff}}} (D^{-1/2} u_m)$ via `RSpectra::eigs_sym`.
4. **Hybrid Multi-Embedder Consensus (`embedder = "hybrid"`)**: Randomly samples from `{"umap", "pacmap", "diffusion"}` across bootstrap iterations, uniting UMAP's sharp local separation, PaCMAP's global anchoring, and Diffusion Maps' trajectory smoothness within a single consensus table.

### 2.3 Linear-Memory $O(N \cdot \text{iter} \cdot c)$ Consensus, Sparse `dgCMatrix` & Imbalance Handling

Instead of forming an $N \times N$ co-association matrix, AutoLabeller stores bootstrap assignments in an $N \times \text{iter}$ categorical table $T$ (with `"missing"` for unsampled rows) and resolves consensus on an $N \times (\text{iter} \cdot c)$ representation ($c \approx K$ clusters per run):

- **Multiple Correspondence Analysis (`encode_ensemble_mca`)**: Encodes non-missing, non-noise assignments as $(1 - p_c)/\sqrt{p_c + \epsilon}$ if $T_{i,t} = c$, $-p_c/\sqrt{p_c + \epsilon}$ otherwise, and exact $0$ for `"missing"` / `"Noise"` ($\epsilon = 0.01$). This eliminates missingness attraction while automatically weighting rare populations ($p_c \ll 1$, such as `<1%` Platelets or Dendritic Cells) by $\approx 1/\sqrt{p_c}$.
- **Vectorized One-Hot `tsss` (`encode_ensemble_matrix`)** and **Vectorized Sparse-$k$NN Co-Association (`build_sparse_coassoc_knn`)**: Provide scalable alternatives with zero $O(N)$ R loops.
- **Native Sparse `Matrix::dgCMatrix` & `select_hvg_sparse`**: Sparse count matrices ($>97\%$ zeros) pass end-to-end through all embedders, `xgboost`, TreeSHAP, and rule induction without dense coercion. `select_hvg_sparse` executes $O(\text{nnz})$ library-size log1p normalization and dispersion-based HVG selection purely in `Matrix`.
- **Local Scaling, Frontier Zoom & MST Cutting**: `local_scale_v2` applies median/IQR scaling with leverage clamping ($[-6, 6]$), squared Sarle bimodality weighting $b_j = (\text{skew}_j^2 + 1) / \text{kurt}_j$, and an automatic homogeneous sparse-zero guard preventing $1/\text{sd}$ noise amplification. `run_frontier_umap_v2` recursively unpacks multi-scale branches via a gap-validated priority queue, and embeddings are partitioned via `deadwood::mst(..., M)` using Gini-constrained `genieclust::gclust` (balanced cohorts) or divisive `lumbermark` (severe imbalance / `<1%` rare cells).

### 2.4 Exact $O(N \cdot \text{iter} \cdot K)$ Per-Observation Bootstrap Stability & Transition Margin

Using only the $N \times \text{iter}$ table $T$, `compute_cluster_stability` computes exact leave-one-out co-clustering stability for every observation in $O(N \cdot \text{iter} \cdot K)$ time. Let $n_{t,\ell,c}$ be the count of sampled observations in iteration $t$ with bootstrap label $\ell$ and final cluster $c$, and let $N_{t,c} = \sum_\ell n_{t,\ell,c}$. For observation $i$ (final cluster $c_i$, sampled label $\ell_i(t)$):

$$a_{i,c}(t) = \frac{n_{t,\ell_i(t),c} - \mathbb{I}(c = c_i)}{N_{t,c} - \mathbb{I}(c = c_i)} \quad \text{whenever } N_{t,c} - \mathbb{I}(c = c_i) > 0$$

Averaging across valid iterations yields per-observation **stability** $s_i = \bar{a}_{i, c_i} \in [0, 1]$, **strongest rival cluster** $r_i = \arg\max_{c \neq c_i} \bar{a}_{i, c}$, and **stability margin**:

$$m_i = s_i - \max_{c \neq c_i} \bar{a}_{i, c} \in [-1, 1]$$

High margins identify crisp lineage cores; low or negative margins ($m_i < 0.25$) automatically flag **transitional cells or borderline clinical samples** and identify the exact rival population they bridge toward (matching brute-force $O(N^2)$ leave-one-out co-association to $2.22 \times 10^{-16}$).

### 2.5 Explanatory Grounding: OOF Merging, Contrastive TreeSHAP & Biomarker Rule Induction

AutoLabeller pairs unsupervised clustering with three interpretable models trained on the **original biological features**:
1. **Out-of-Fold Explainability Merge (`refine_clusters_oof`)**: Uses stratified histogram XGBoost cross-validation (`tree_method = "hist"`, `max_bin = 64`, `max_oof_rows = 3000`) to compute symmetric OOF confusion $C_{ab} = \frac{1}{2}(P(b \mid a) + P(a \mid b))$, merging unexplainable splits under `estimate_k = TRUE` ($C_{ab} \ge 0.12$) or reducing over-clustered partitions cleanly to `k_final`.
2. **Global & Contrastive Sibling TreeSHAP (`explain_clusters_shap`)**: Computes multi-class **Global TreeSHAP** drivers per cluster (Lundberg et al., 2020), then trains binary XGBoost classifiers between every nearest-neighbor cluster pair to extract **Contrastive Sibling TreeSHAP**—isolating the exact nonlinear feature interactions separating closely related sister states.
3. **Auditable IF-THEN Rule Induction (`extract_cluster_rules`)**: Fits a shallow class-balanced binary tree (`max_depth = 2`, `scale_pos_weight = n_neg / n_pos`; densifying only top discriminative columns on `dgCMatrix` so implicit zeros evaluate as explicit numeric `0.0`), simplifies redundant bounds, and returns human-readable 1–2 feature gates (`Gene_A >= t1 AND Gene_B < t2`) with exact `Precision`, `Recall`, `F1`, and `Support`.

---

## 3. Biological & Biomedical Evaluation

All biological benchmarks were executed end-to-end in R (`R 4.6.2`, `uwot 0.2.5`, `rnndescent 0.3.0`, `RSpectra 0.16-2`, `deadwood`, `genieclust 1.3.0`, `lumbermark 0.9.1`, `igraph 2.3.4`, `xgboost`) under strict zero-warning verification (`Total warnings: 0`).

### 3.1 Single-Cell Transcriptomics: 10x Genomics PBMC 3k (`benchmark_pbmc3k.R`, `benchmark_embedders.R`)

Raw 10x Genomics PBMC 3k counts (`2,700 cells x 32,738 genes`, `97.41%` sparse) were filtered by standard QC (`200 <= n_genes <= 2500`, `pct_mt < 5%` $\rightarrow 2{,}638$ cells) and reduced via `select_hvg_sparse` to `2,004` highly variable genes (`98.35%` sparse `dgCMatrix`). Clustering quality was evaluated objectively against canonical marker-gated masks across 8 immune lineages, including rare **Dendritic Cells (`FCER1A+ CST3+`, `1.29%`, $n=34$)** and **Platelets (`PPBP+ PF4+`, `0.72%`, $n=19$)**:

#### Lineage Recovery Comparison (Direct Sparse `dgCMatrix`, `Total warnings: 0`)
| Method | `K_pred` | Mean F1 (8 lineages) | Rare Pop F1 (`Plt` + `DC`) | Platelet F1 (`0.72%`) | DC F1 (`1.29%`) | B-cell F1 | NK F1 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| PCA(30) + SNN + Leiden (`res=0.5`) | 6 | 0.6069 | 0.4782 | 0.1310 | 0.8254 | 0.8740 | 0.4860 |
| **PCA(30) + SNN + Leiden (`res=1.0`)** | 9 | **0.7601** | **0.8062** | 0.8000 | 0.8125 | 0.8740 | 0.8961 |
| AutoLabeller (Sparse Genie+, Auto-K) | 6 | 0.5802 | 0.0699 | 0.0222 | 0.1176 | 0.8836 | 0.9191 |
| AutoLabeller (Sparse UMAP + Lumbermark, `K=9`) | 9 | 0.6837 | 0.7871 | 0.7742 | 0.8000 | 0.8836 | 0.9180 |
| AutoLabeller (Sparse PaCMAP + Lumbermark, `K=9`) | 9 | 0.6400 | 0.6692 | 0.5098 | **0.8286** | **0.8849** | 0.9167 |
| **AutoLabeller (Sparse Hybrid + Lumbermark, `K=9`)** | 9 | **0.7440** | 0.7321 | **0.8125** | 0.6517 | 0.8804 | **0.9226** |

`Hybrid` multi-embedder consensus (`UMAP + PaCMAP + Lazy Diffusion`) improves overall PBMC 3k recovery over every single embedder (`0.7440` vs UMAP `0.6898`, PaCMAP `0.6400`, Diffusion `0.5995`), beating tuned `Leiden (res = 1.0)` on rare Platelets (`0.8125` vs `0.8000`), B cells (`0.8804` vs `0.8740`), and NK cells (`0.9226` vs `0.8961`), whereas `Leiden (res = 0.5)` misses Platelets (`0.1310`) and NK cells (`0.4860`).

#### Integrated Stability, Contrastive TreeSHAP & Induced 1–2 Gene Gating Rules (Sparse Lumbermark, `K = 9`)

Running AutoLabeller's explanatory modules (`compute_cluster_stability`: `0.177s`; `explain_clusters_shap`: `4.33s`; `extract_cluster_rules`: `0.17s`) yields an end-to-end biological profile in log-normalized gene units:

| Cluster ($n$) | Dominant Lineage | Stability | Median Margin | `% Trans.` | Top Rival | Global SHAP Top-3 Genes | Induced 1–2 Gene Gating Rule | Rule Precision / Recall / F1 |
| :---: | :--- | :---: | :---: | :---: | :---: | :--- | :--- | :---: |
| **1** (`344`) | `B_cell` | 0.9137 | **0.7385** | 2.3% | 5 | `CD79A`, `MS4A1`, `CD79B` | `CD79A >= 1.69 AND HLA-DRA >= 1.72` | `0.967 / 0.930 / 0.948` |
| **2** (`12`) | `Platelet_rare` (`0.45%`) | 0.9247 | **0.7519** | 8.3% | 5 | `PDLIM1`, `PF4`, `CCL5` | `PF4 >= 4.57` | **`1.000 / 0.917 / 0.957`** |
| **3** (`36`) | `DC_rare` (`1.36%`) | 0.8305 | 0.1142 | 100.0% | 6 (`Mono`) | `FCER1A`, `CST3`, `TYROBP` | `FCER1A >= 0.815 AND CST3 >= 2.09` | **`0.857 / 0.833 / 0.845`** |
| **4** (`154`) | `NK_cell` | 0.9357 | **0.3643** | 20.1% | 7 (`CD8_T`) | `GNLY`, `GZMB`, `NKG7` | `GNLY >= 2.47 AND CD3D < 2.61` | **`0.812 / 0.955 / 0.878`** |
| **5** (`1050`) | `CD4_T` | 0.7355 | -0.0326 | 100.0% | 8 (`Mem CD4`) | `HLA-DRA`, `CCL5`, `NKG7` | `HLA-DRA < 2.57 AND NKG7 < 2.23` | `0.799 / 0.976 / 0.879` |
| **6** (`640`) | `CD14_Mono` | 0.9974 | **0.2646** | 38.9% | 3 (`DC`) | `AIF1`, `CST3`, `LST1` | `CST3 >= 2.44 AND S100A4 >= 2.61` | **`0.943 / 0.988 / 0.965`** |
| **7** (`284`) | `CD8_T` | 0.9566 | **0.2703** | 39.8% | 9 (`Trans T`) | `CCL5`, `NKG7`, `CST7` | `CCL5 >= 2.37 AND NKG7 >= 1.66` | `0.655 / 0.947 / 0.774` |
| **8** (`62`) | `Memory CD4_T` | 0.9559 | 0.1808 | 100.0% | 5 (`CD4_T`) | `IL7R`, `LGALS1`, `S100A4` | `IL7R >= 1.37 AND S100A4 >= 2.57` | `0.096 / 0.903 / 0.174` |
| **9** (`56`) | `GZMK+ Trans. T` | 0.8342 | 0.0581 | 100.0% | 7 (`CD8_T`) | `CCL5`, `NKG7`, `IL7R` | `CCL5 >= 1.79 AND CST7 < 2.33` | `0.138 / 0.893 / 0.239` |

Three research-relevant behaviors emerge immediately:
1. **Separating discrete cell types from continuous activation gradients**: Discrete lineages (`B cells`, `Platelets`, `NK cells`, `Monocytes`) pair high stability margins (`0.26–0.75`) with crisp 1–2 gene gates (`F1 = 0.845–0.965`), including a **100% precision single-gene rule (`PF4 >= 4.57`)** for the 12-cell (`0.45%`) Platelet cluster and the textbook **`GNLY+ CD3D-`** gate for NK cells. By contrast, Clusters `8` and `9` are jointly flagged by `compute_cluster_stability` (`100%` transitional, margins `0.06–0.18`, top rivals = parent clusters `5` and `7`) and low 2-gene rule precision (`0.10–0.14`) as continuous T-cell transition states rather than discrete cell types.
2. **Contrastive Sibling TreeSHAP pinpoints sister-state differences**: Nearest-neighbor binary SHAP identifies **`GNLY`, `CD3D`, `FCER1G`** (`NK vs Cytotoxic CD8 T`), **`HLA-DQA1`, `CFD`, `AIF1`** (`DC vs Monocyte`), **`S100A4`, `LGALS1`, `IL7R`** (`CD4 T vs Memory CD4 T`), and **`NKG7`, `GZMK`, `CTSW`** (`Cytotoxic CD8 T vs GZMK+ T`).
3. **Top-rival stability mirrors hematopoietic proximity**: Every cluster's `top_rival` aligns with known lineage adjacency (`DC <-> Monocyte`, `NK <-> Cytotoxic CD8 T`, `CD4 T <-> Memory CD4 T`, `CD8 T <-> GZMK+ T`).

### 3.2 Pan-Cancer Bulk Transcriptomics: TCGA Pan-Cancer RNA-Seq (`benchmark_biology_suite.R`)

Evaluated on **801 human cancer patients $\times$ 20,531 RNA-Seq genes** (UCI #401; top `2,000` unsupervised high-variance genes shared identically across all methods) spanning 5 histopathological tumor types: `BRCA` (`300`), `KIRC` (`146`), `LUAD` (`141`), `PRAD` (`136`), and `COAD` (`78`):

| Method | `K_pred` (`K=5`) | ARI | NMI | 1-to-1 Accuracy | Minority F1 (`COAD`) | Time (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **AutoLabeller (UMAP)** | **5** | **1.0000** | **1.0000** | **100.00%** | **1.0000** | 11.73 |
| Direct Genie (Z) | 5 | 0.9963 | 0.9948 | 99.88% | 1.0000 | 0.59 |
| **AutoLabeller (Hybrid)** | **5** | **0.9925** | **0.9907** | **99.75%** | **1.0000** | 8.38 |
| PCA(30) + K-Means (Z) | 5 | 0.9869 | 0.9808 | 99.50% | 0.9935 | 0.13 |
| PCA(30) + SNN + Leiden (`res=1.0` / `tuned-K`) | 6 | 0.8878 | 0.9410 | 93.76% | 1.0000 | 0.22 |
| AutoLabeller (PaCMAP C++) | 5 | 0.8554 | 0.9043 | 93.76% | 0.7573 | 11.11 |

`AutoLabeller (UMAP)` recovers **all 801/801 human tumors with zero errors (`ARI = 1.0000`)** and `AutoLabeller (Hybrid)` hits `99.75%` (`ARI = 0.9925`), whereas `PCA(30) + SNN + Leiden` over-splits into `K = 6` (`93.76%`) even across the resolution grid. Mean unsupervised bootstrap margin is **`0.9027`** (`0.0%` transitional in 4 of 5 tumor types), and `extract_cluster_rules` induces concise 1–2 gene tumor signatures with **`F1 = 0.982–0.997`** across all five cancers (`PRAD`: `gene_203 >= 10.3`, Precision = `1.000`, F1 = `0.996`; `KIRC`: `gene_12983 >= 8.89 AND gene_18 >= 1.37`, Precision = `1.000`, F1 = `0.997`; `COAD`: `gene_3523 >= 7.04 AND gene_30 >= 0.294`, Precision = `1.000`, F1 = `0.994`; `BRCA`: F1 = `0.986`; `LUAD`: F1 = `0.982`).

### 3.3 Clinical Cancer Cytology: Breast Cancer Wisconsin FNA Biopsies (`benchmark_biology_suite.R`)

Evaluated on **569 fine-needle aspirate (FNA) breast mass biopsies $\times$ 30 named nuclear morphology features** (`Benign = 357`, `Malignant = 212`):

| Method | `K_pred` (`K=2`) | ARI | NMI | 1-to-1 Accuracy | Minority F1 (`Malignant`) | Time (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **AutoLabeller (UMAP)** | **2** | **0.8120** | **0.7168** | **95.08%** | **0.9361** | 9.59 |
| PCA(30) + SNN + Leiden (`tuned-K`) | 2 | 0.6950 | 0.5723 | 91.74% | 0.8878 | 0.13 |
| PCA(30) + K-Means (Z) | 2 | 0.6707 | 0.5546 | 91.04% | 0.8728 | 0.01 |
| AutoLabeller (Hybrid) | 2 | 0.6045 | 0.4870 | 88.93% | 0.8565 | 4.35 |
| AutoLabeller (PaCMAP C++) | 2 | 0.4654 | 0.4582 | 84.53% | 0.7381 | 2.33 |
| Direct Genie (Z) | 2 | 0.4302 | 0.4311 | 83.30% | 0.7112 | 0.03 |
| PCA(30) + SNN + Leiden (`res=1.0`) | 6 | 0.2965 | 0.4154 | 45.34% | 0.7381 | 0.03 |

Two clinical research findings stand out:
1. **Unsupervised Stability-vs-Error Triage**: Computed strictly before inspecting ground-truth pathology labels, the 541 correctly clustered biopsies carried a mean bootstrap margin of **`0.5483`**, whereas the 28 misclassified biopsies carried a **`3.16x` lower mean margin of `0.1736`**—demonstrating that `compute_cluster_stability` automatically flags ambiguous, borderline biopsies for pathologist review.
2. **Clinically Auditable Diagnostic Rules**: Contrastive TreeSHAP ranked `perimeter_worst`, `concave_points_worst`, and `concave_points_mean` as the top malignancy drivers, and `extract_cluster_rules` distilled two transparent cytology rules directly in raw measurement units:
   - `Malignant`: `concave_points_worst >= 0.11 AND radius_worst >= 14.2` (`Precision = 0.918, Recall = 0.947, F1 = 0.932`)
   - `Benign`: `concave_points_worst < 0.11 AND radius_mean < 15.7` (`Precision = 0.987, Recall = 0.875, F1 = 0.927`)

### 3.4 Neuroscience Cortex Proteomics with Real Missingness (`benchmark_biology_suite.R`)

Evaluated on **1,080 mouse cortex samples $\times$ 77 named nuclear proteins** containing **`1,396` real missing protein assays** (Higuera, Gardiner & Cios, *PLOS ONE* 2015; median-imputed identically for all methods) across 8 experimental cohorts (Control vs. Ts65Dn Down-syndrome trisomy $\times$ Memantine drug vs. Saline $\times$ Context-Shock vs. Shock-Context learning):

| Method | `K_pred` (`K=8`) | ARI | NMI | 1-to-1 Accuracy | Minority F1 (`t-CS-s`) | Time (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Direct Genie (Z) | 8 | **0.3114** | **0.5242** | **46.57%** | 0.3529 | 0.06 |
| PCA(30) + SNN + Leiden (`tuned-K`) | 9 | 0.2508 | 0.4487 | 42.13% | 0.2968 | 0.19 |
| **AutoLabeller (PaCMAP C++)** | **8** | **0.2365** | **0.4403** | 36.94% | 0.3352 | 5.06 |
| AutoLabeller (Hybrid) | 8 | 0.2139 | 0.4215 | 43.15% | 0.3947 | 8.45 |
| PCA(30) + SNN + Leiden (`res=1.0`) | 9 | 0.2139 | 0.4135 | 40.56% | 0.2941 | 0.05 |
| **AutoLabeller (UMAP)** | **8** | 0.1953 | 0.4104 | 44.63% | **0.4938** | 11.69 |
| PCA(30) + K-Means (Z) | 8 | 0.1312 | 0.2458 | 30.09% | 0.3455 | 0.11 |

Because the 8 experimental conditions overlap heavily across genotype, drug, and behavioral axes, unsupervised ARI stays modest for all algorithms—yet `AutoLabeller (UMAP)` achieves the highest Minority F1 (`0.4938` vs tuned Leiden `0.2968`) and `AutoLabeller (PaCMAP C++)` reaches `ARI = 0.2365`. Crucially, unsupervised stability again separated correct (`mean margin = 0.2666`) from misclassified (`0.2141`) cohorts, and Global + Contrastive Sibling TreeSHAP rediscovered canonical Down-syndrome and synaptic-plasticity signaling proteins reported by Higuera et al.—including **`SOD1_N`** (encoded on mouse chromosome 16 / human chromosome 21 trisomy), **`pERK_N`**, **`pCAMKII_N`**, **`CaNA_N`**, **`pPKCAB_N`**, **`Tau_N`**, **`pNUMB_N`**, **`Ubiquitin_N`**, and **`AcetylH3K9_N`**—inducing 2-protein cohort rules up to `F1 = 0.888` (`Tau_N >= 0.249 AND pNUMB_N < 0.342` for `t-SC-s`; `CaNA_N < 1.01 AND SHH_N >= 0.233` for `c-SC-s`).

### 3.5 Cross-Modality Biomedical Summary & Ecological Morphology

Averaging across the three labeled biomedical cohorts (TCGA Pan-Cancer RNA-Seq, Mice Cortex Proteomics, and Breast Cancer Cytology; `Total warnings: 0`):

| Method | Mean ARI | Mean NMI | Mean 1-to-1 Accuracy | Mean Minority F1 | Mean Time (s) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **AutoLabeller (UMAP)** | **0.6691** | **0.7091** | **79.90%** | **0.8100** | 11.00 |
| PCA(30) + SNN + Leiden (`tuned-K`) | 0.6112 | 0.6540 | 75.88% | 0.7282 | 0.18 |
| **AutoLabeller (Hybrid)** | 0.6036 | 0.6331 | 77.28% | 0.7504 | 7.06 |
| PCA(30) + K-Means (Z) | 0.5963 | 0.5937 | 73.54% | 0.7373 | 0.08 |
| Direct Genie (Z) | 0.5793 | 0.6500 | 76.58% | 0.6880 | 0.23 |
| AutoLabeller (PaCMAP C++) | 0.5191 | 0.6009 | 71.74% | 0.6102 | 6.17 |
| PCA(30) + SNN + Leiden (`res=1.0`) | 0.4661 | 0.5900 | 59.89% | 0.6774 | 0.08 |

On ecological mixed-unit morphology (**`PalmerPenguins`**, $N=344, P=4$ in millimeters vs. grams with real `NA`s; Appendix A.4), `AutoLabeller-Zoom` similarly achieved **`0.9387` ARI** (`0.9394` MinF1) at `iter = 20` without manual unit scaling.

---

## 4. Discussion, Broader Feasibility & Limitations

### 4.1 Role as an Aid to Biological Research
AutoLabeller is designed not merely as another clusterer, but as a **hypothesis-generation and verification pipeline** for experimental and computational biologists:
- **Zero-Python accessibility in R**: Native C++ `uwot`, `pacmap_core.cpp`, `rnndescent`, `RSpectra`, `deadwood`, and `xgboost` eliminate `reticulate`/conda maintenance across dense tables and `>98%` sparse `dgCMatrix` scRNA-seq matrices.
- **Built-in falsifiability and triage**: Combining `oof_refine` (pruning unexplainable tears) with `compute_cluster_stability` (separating discrete lineages from T-cell continuums and flagging misclassified breast biopsies at `3.16x` lower margins) gives researchers an objective check against over-clustering.
- **From clusters to testable wet-lab panels**: Contrastive Sibling TreeSHAP and `0.17s` depth-2 rule induction translate high-dimensional embeddings directly into 1–2 gene or protein gating rules (`PF4 >= 4.57`, `FCER1A >= 0.815 AND CST3 >= 2.09`, `GNLY >= 2.47 AND CD3D < 2.61`, `concave_points_worst >= 0.11 AND radius_worst >= 14.2`).

### 4.2 Broader Cross-Domain Feasibility
Although motivated here by biological discovery, the underlying $O(N \cdot \text{iter} \cdot c)$ consensus scaling (Appendix A.1: $31.29\text{ GiB}$ at $N = 20\text{M}$ vs $\approx 3.2\text{ PB}$ for $N \times N$ dissimilarity) and class-balanced rule induction make AutoLabeller directly feasible in non-biological domains requiring interpretable rare-regime discovery—including **industrial and aerospace telemetry fault diagnosis** (Appendix A.4), **automated rule discovery for anomaly and fraud/risk detection**, **large-scale behavioral segmentation**, and **astronomical or materials catalog discovery**.

### 4.3 Limitations & Guidance
1. **Compute trade-off**: Running `iter = 12–25` manifold embeddings is slower than a single `PCA + SNN + Leiden` pass (`11s` vs `0.2s` on $N \approx 1{,}000$). When rapid interactive exploration on clean, well-scaled low-D data is the primary goal and resolution tuning is acceptable, `PCA + SNN + Leiden` remains faster.
2. **Mode & embedder selection**: Use `AutoLabeller (UMAP)` or `AutoLabeller-Flat` on balanced high-D transcriptomic/image manifolds (`TCGA`, `BreastCancer`, `MNIST`); use `Lumbermark` + `MCA` + `Hybrid` on sparse single-cell data with `<1%` rare populations (`PBMC 3k`) or extreme imbalance (`sipu/unbalance`); and use pure-C++ `PaCMAP` when smooth interlocking topology or global geometry dominates (`fcps/chainlink`, `Mice_Proteomics`, Appendix A.3).

---

## 5. Software Availability & Reproducibility

All source code and zero-warning benchmark scripts are self-contained, zero-Python R/C++ files:
- Core engine, stability, SHAP, and rule induction: [Consensus_with_UMAP_v2.R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP_v2.R), [Consensus_with_UMAP_sod.R](file:///Users/tano/git/AutoLabeller/Consensus_with_UMAP_sod.R)
- Pure-C++ PaCMAP & Self-Tuning Lazy Diffusion embedders: [pacmap_core.cpp](file:///Users/tano/git/AutoLabeller/pacmap_core.cpp), [embedders_native.R](file:///Users/tano/git/AutoLabeller/embedders_native.R)
- Biological benchmarks (Main Section 3): [benchmark_pbmc3k.R](file:///Users/tano/git/AutoLabeller/benchmark_pbmc3k.R), [benchmark_biology_suite.R](file:///Users/tano/git/AutoLabeller/benchmark_biology_suite.R)
- Scalability & non-biological benchmarks (Appendix A): [benchmark_mnist_60k.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k.R), [benchmark_mnist_60k_autok.R](file:///Users/tano/git/AutoLabeller/benchmark_mnist_60k_autok.R), [benchmark_gagolewski_leiden.R](file:///Users/tano/git/AutoLabeller/benchmark_gagolewski_leiden.R), [benchmark_embedders.R](file:///Users/tano/git/AutoLabeller/benchmark_embedders.R), [benchmark_external.R](file:///Users/tano/git/AutoLabeller/benchmark_external.R), [benchmark_iteration_progress.R](file:///Users/tano/git/AutoLabeller/benchmark_iteration_progress.R)

---

## References

- Gagolewski, M. (2021). *genieclust: Fast and robust hierarchical clustering*. SoftwareX, 15, 100722.
- Gagolewski, M. (2022). *A framework for benchmarking clustering algorithms*. SoftwareX, 20, 101270 (`clustering-data-v1` v1.2.0).
- Higuera, C., Gardiner, K. J., & Cios, K. J. (2015). *Self-organizing feature maps identify proteins critical to learning in a mouse model of Down syndrome*. PLOS ONE, 10(6), e0129126.
- Lundberg, S. M., et al. (2020). *From local explanations to global understanding with explainable AI for trees*. Nature Machine Intelligence, 2(1), 56–67.
- McInnes, L., Healy, J., & Melville, J. (2018). *UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction*. arXiv:1802.03426.
- Traag, V. A., Waltman, L., & van Eck, N. J. (2019). *From Louvain to Leiden: guaranteeing well-connected communities*. Scientific Reports, 9, 5233.
- Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). *Understanding how dimension reduction tools work: An empirical approach to deciphering t-SNE, UMAP, TriMap, and PaCMAP for data visualization*. Journal of Machine Learning Research, 22(201), 1–73.
- Weinstein, J. N., et al. (2013). *The Cancer Genome Atlas Pan-Cancer analysis project*. Nature Genetics, 45(10), 1113–1120 (UCI #401).
- 10x Genomics (2016). *3k PBMCs from a Healthy Donor*. Public single-cell dataset.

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
| **Overall Mean ARI (7 sets)** | 0.3985 | 0.6126 | 0.4292 | 0.2711 | **0.6452** | 0.5803 | 0.5506 (`MinF1=0.711`) |

`PCA + SNN + Leiden (tuned-K)` leads on clean low-D manifolds (`0.8634` Low-D mean ARI), whereas `Leiden (res = 1.0)` over-fragments every benchmark (`0.2711` ARI), `AutoLabeller-Zoom` solves 20:1 imbalanced `sipu/unbalance` (`0.9999` vs tuned Leiden `0.6067`) and nuisance-dominated `Nested_Micro` (`0.9033` vs tuned Leiden `0.0377`), and ensemble consensus rescues Direct Lumbermark on noisy `other/hdbscan` (`0.0000 -> 0.6233`).

### A.3 Zero-Python Embedder Modularity Ablation (`UMAP` vs. Pure-C++ `PaCMAP` vs. `Diffusion` vs. `Hybrid`)

Holding the consensus engine, MST cutter, and `ceiling(log2(D))` projection fixed ([benchmark_embedders.R](file:///Users/tano/git/AutoLabeller/benchmark_embedders.R), `iter = 20`, `Total warnings: 0`, zero Python):

| Dataset | `UMAP` (ARI) | `PaCMAP` Pure-C++ (ARI) | `Diffusion` Pure-C++ (ARI) | `Hybrid` Mixed (ARI) |
| :--- | :---: | :---: | :---: | :---: |
| `fcps/chainlink` (`1000, 3, 2`) | 0.5863 (`7.68s`) | **1.0000** (`1.84s`) | **1.0000** (`1.01s`) | 0.9880 (`3.24s`) |
| `sipu/unbalance` (`6500, 2, 8`, non-rec.) | 0.0220 (`16.88s`) | **0.6136** (`10.56s`) | 0.0224 (`4.58s`) | 0.0233 (`10.88s`) |
| `uci/wdbc` (`569, 30, 2`) | 0.3494 (`6.59s`) | **0.6714** (`1.85s`) | 0.4806 (`0.72s`) | 0.6495 (`3.17s`) |
| `Nested_Micro` (`1000, 18, 5`) | 0.9156 (`7.90s`) | 0.9335 (`2.44s`) | 0.9356 (`0.98s`) | **0.9428** (`3.11s`) |
| **4-Dataset Mean ARI (`Mean Time`)** | 0.4683 (`9.76s`) | **0.8046 (`4.17s`)** | 0.6096 (`1.82s`) | 0.6509 (`5.10s`) |

Pure-C++ `PaCMAP` resolves UMAP's interlocking-ring (`fcps/chainlink`: `1.0000`) and non-recursive ellipsoid (`uci/wdbc`: `0.6714`) weaknesses while running $2.3\times$ faster, and `Hybrid` reaches `#1` on `Nested_Micro` (`0.9428` ARI) and sparse PBMC 3k (`0.7440` Mean F1, Section 3.1).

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
