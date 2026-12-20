// CLARIS bioRxiv Preprint Manuscript (Typst 0.15)
#set document(
  title: "CLARIS: Consensus Linear-Memory Auto-K, Rule Induction, and Stability Triage on Multi-Metric ceil(log2(D)) Manifolds",
  author: "Gustavo Pereira",
)

#set page(
  paper: "a4",
  margin: (top: 2.0cm, bottom: 1.90cm, left: 1.48cm, right: 1.48cm),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(font: "Helvetica Neue", size: 7.8pt, fill: rgb("#64748B"))
      #grid(
        columns: (1fr, auto),
        align: (left, right),
        [CLARIS: Consensus Linear-Memory Auto-$K$, Rule Induction, and Stability Triage],
        [Pereira (2026) · Preprint]
      )
      #v(-4pt)
      #line(length: 100%, stroke: 0.45pt + rgb("#CBD5E1"))
    ]
  },
  footer: context [
    #line(length: 100%, stroke: 0.4pt + rgb("#E2E8F0"))
    #v(2pt)
    #set text(font: "Helvetica Neue", size: 7.8pt, fill: rgb("#64748B"))
    #grid(
      columns: (1fr, auto),
      align: (left, right),
      [`claris v0.3.0` · #link("https://github.com/tanopereira/claris")[github.com/tanopereira/claris] · DOI: #link("https://doi.org/10.5281/zenodo.25393516")[10.5281/zenodo.25393516]],
      [Page #counter(page).display("1 of 1", both: true)]
    )
  ]
)

// Global body typography: zero word hyphenation across line breaks
#set text(font: "Libertinus Serif", size: 9.8pt, fill: rgb("#0F172A"), lang: "en", hyphenate: false)
#set par(justify: true, leading: 0.58em, spacing: 0.86em)
#set list(indent: 0.6em, body-indent: 0.45em, spacing: 0.60em)
#set enum(indent: 0.6em, body-indent: 0.45em, spacing: 0.60em)

// Never break inline mathematical formulas, C++17 tokens, or hyphenated compound words across lines
#show math.equation.where(block: false): box
#show regex("C\+\+(17)?"): box
#show regex("[A-Za-z]+-[A-Za-z0-9]+(-[A-Za-z0-9]+)*"): box

// Crisp monospace code styling (relative em sizing; breakable inside tables)
#show raw: set text(font: "DejaVu Sans Mono", size: 0.84em, fill: rgb("#0F172A"))
#show raw.where(block: false): it => highlight(
  fill: rgb("#F1F5F9"),
  radius: 2pt,
  top-edge: "ascender",
  bottom-edge: "descender",
  it
)
#show raw.where(block: true): block.with(
  fill: rgb("#F8FAFC"),
  stroke: 0.6pt + rgb("#CBD5E1"),
  inset: 9pt,
  radius: 4pt,
  width: 100%,
)

// Hyperlinks
#show link: it => text(fill: rgb("#1D4ED8"), it)

// Headings (modern academic sans-serif hierarchy; sticky: true prevents bottom-of-page orphans)
#show heading: set block(sticky: true)
#show heading.where(level: 1): it => block(sticky: true, above: 16pt, below: 7pt)[
  #set text(font: "Helvetica Neue", size: 12.6pt, weight: "bold", fill: rgb("#1E3A8A"), hyphenate: false)
  #it.body
  #v(-5pt)
  #line(length: 100%, stroke: 0.5pt + rgb("#DBEAFE"))
]
#show heading.where(level: 2): it => block(sticky: true, above: 12pt, below: 5pt)[
  #set text(font: "Helvetica Neue", size: 10.5pt, weight: "bold", fill: rgb("#0F172A"), hyphenate: false)
  #it.body
]
#show heading.where(level: 3): it => block(sticky: true, above: 9pt, below: 4pt)[
  #set text(font: "Helvetica Neue", size: 9.3pt, weight: "bold", fill: rgb("#1E293B"), hyphenate: false)
  #it.body
]

// Figures (caption already carries "Figure N:")
#set figure(supplement: none, numbering: none, gap: 6pt)
#show figure: set block(above: 11pt, below: 12pt, breakable: false)

// Booktabs + subtle zebra striping for all tables (exact 7.2pt Helvetica Neue across all cells)
#show table: set par(justify: false, leading: 0.46em)
#show table: it => {
  show raw.where(block: false): r => text(font: "Helvetica Neue", size: 7.2pt, r.text)
  it
}
#set table(
  inset: (x: 3.5pt, y: 3.5pt),
  stroke: (x, y) => (
    top: if y == 0 { 1.0pt + rgb("#1E3A8A") } else if y == 1 { 0.65pt + rgb("#64748B") } else { 0pt },
    bottom: 0.35pt + rgb("#E2E8F0"),
    left: 0pt,
    right: 0pt,
  ),
  fill: (x, y) => if y == 0 {
    rgb("#EFF6FF")
  } else if calc.even(y) {
    rgb("#F8FAFC")
  } else {
    white
  },
)
#show table.cell.where(y: 0): set text(weight: "bold", fill: rgb("#1E3A8A"))

// --- Page 1 Preprint Masthead ---
#block(width: 100%, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 8.0pt, weight: "bold", fill: rgb("#1E3A8A"))
  #grid(
    columns: (1fr, auto),
    align: (left, right),
    [PREPRINT · BIOINFORMATICS & COMPUTATIONAL BIOLOGY],
    [#text(weight: "regular", fill: rgb("#475569"))[`claris v0.3.0` · DOI: #link("https://doi.org/10.5281/zenodo.25393516")[10.5281/zenodo.25393516]]]
  )
  #v(-4pt)
  #line(length: 100%, stroke: 1.2pt + rgb("#1E3A8A"))
]

#block(width: 100%, below: 9pt)[
  #set text(font: "Helvetica Neue", size: 16.5pt, weight: "bold", fill: rgb("#0F172A"))
  #set par(leading: 0.42em, justify: false)
  CLARIS: Consensus Linear-Memory Auto-$K$, Rule Induction, and Stability Triage on Multi-Metric $ceil.l log_2(D) ceil.r$ Manifolds
]

#block(width: 100%, below: 10pt)[
  #set text(font: "Helvetica Neue")
  #text(size: 11.2pt, weight: "bold", fill: rgb("#0F172A"))[Gustavo Pereira] \
  #v(-2pt)
  #text(size: 9.2pt, fill: rgb("#334155"))[Independent Researcher, Stockholm, Sweden · Correspondence: #link("mailto:tanopereira@gmail.com")[`tanopereira@gmail.com`]] \
  #v(1pt)
  #text(size: 7.7pt, fill: rgb("#475569"))[
    #box[*R/C++17 Package:* #link("https://github.com/tanopereira/claris")[github.com/tanopereira/claris]] #h(5pt) · #h(5pt)
    #box[*Interactive Demo:* #link("https://tanopereira.github.io/claris/")[tanopereira.github.io/claris]] #h(5pt) · #h(5pt)
    #box[*R-universe:* #link("https://tanopereira.r-universe.dev")[tanopereira.r-universe.dev]]
  ]
]

// --- Framed Abstract Box ---
#block(
  width: 100%,
  fill: rgb("#F8FAFC"),
  stroke: (left: 3pt + rgb("#1E3A8A"), rest: 0.6pt + rgb("#CBD5E1")),
  inset: (x: 11pt, y: 9pt),
  radius: 3pt,
  below: 12pt,
)[
  #text(font: "Helvetica Neue", size: 9.8pt, weight: "bold", fill: rgb("#1E3A8A"))[Abstract]
  #v(3pt)
  #set text(size: 8.95pt, fill: rgb("#1E293B"))
  #set par(leading: 0.52em, spacing: 0.72em)
Unsupervised clustering underpins single-cell immunology, tumor subtyping, and clinical biopsy stratification, yet prevailing workflows (`PCA + SNN + Leiden` with one-vs-rest differential expression) attenuate `< 1%` rare populations during global PCA compression, require heuristic resolution tuning without intrinsic cluster-count ($K$) selection, offer no label-free per-sample reliability metric, incur $O\(N^2\)$ co-association memory under classical consensus clustering, and emit univariate marker lists rather than auditable decision gates.

We present #strong[CLARIS] (#strong[C]onsensus #strong[L]inear-memory #strong[A]uto-$K$, #strong[R]ule #strong[I]nduction, and #strong[S]tability triage), a self-contained, zero-Python R/C++17 framework (`claris`, with native `Seurat` and `SingleCellExperiment` adapters) for dense, mixed-type, and sparse (`Matrix::dgCMatrix`) cohorts. CLARIS projects subsamples directly into $d = ceil.l log_2\(D\)ceil.r$ dimensions across randomized dissimilarity metrics via zero-Python manifold embedders (`UMAP`, pure-C++17 `PaCMAP`, `Self-Tuning Lazy Diffusion Maps`, and `Hybrid` ensembles) and decoupled Stage-1/Stage-2 cutters (`Genie`, `Lumbermark`, `HDBSCAN`, `Leiden`). We prove that $O\(N dot.op B dot.op c\)$ Multiple Correspondence Analysis (MCA) consensus encoding induces an inverse-prevalence weighted co-association kernel ($approx 1\/p_ell$ rare-subtype upweighting with exact missingness orthogonality), derive an exact $O\(N dot.op B dot.op K\)$ leave-one-out (LOO) stability margin, introduce parameter-free #strong[Stability-Weighted Silhouette (`SWS`) Auto-$K$], and ground partitions via temperature-calibrated out-of-fold XGBoost pruning, Contrastive Sibling TreeSHAP, and cliff-audited IF-THEN biomarker rules.

Evaluated across six biomedical modalities using rank- and regret-based criteria, CLARIS ranks #strong[\#1 across nine fixed-$K$ paradigms] (`ARI Mean Rank 1.8`, `Median ARI 0.7682`, $3.2 times$ lower regret than tuned Leiden), reduces blind unknown-$K$ error $5.3 times$ vs.~Leiden (`Mean |ΔK| = 0.60`), flags misclassified biopsies label-free at #strong[`0.865–0.993` Triage AUROC], and recovers `< 1%` single-cell PBMC lineages with FACS-ready 1--2 gene gates.

]

= 1. Introduction
<introduction>
Unsupervised discovery sits at the center of quantitative biology and translational medicine: resolving `< 1%` rare immune states in single-cell transcriptomics, stratifying human tumors from bulk RNA-seq, separating overlapping dermatoses from histopathology scores, triaging borderline fine-needle aspirates, and mapping signaling perturbations in proteomics. Moving from exploratory low-dimensional plots to falsifiable biological or clinical hypotheses exposes five recurring methodological gaps:

+ #strong[Global PCA Compression of Rare Subtypes]: Prevailing single-cell and omics workflows (`Seurat`, Satija et al., 2015; `Scanpy`, Wolf et al., 2018) project high-dimensional matrices through global PCA before constructing a single-metric #box[$k$NN] / Shared Nearest Neighbor (SNN) graph and maximizing modularity via Leiden (Traag et al., 2019). Because global PCA orders axes by total population variance, rare subpopulations ($pi_r lt.double 1$) whose between-group variance falls below dominant lineage or technical axes are attenuated before graph construction begins.
+ #strong[Resolution Sensitivity & Lack of Principled Auto-$K$]: Modularity maximization provides no intrinsic cluster-count estimator: default `resolution = 1.0` routinely over-fragments clinical tables (splitting a 2-class breast cytology cohort into 6 clusters and a 3-state fetal monitoring cohort into 12), whereas manual resolution tuning lacks an objective stopping criterion. Conversely, pruning clusters solely via supervised out-of-fold (`OOF`) classification tests #emph[feature separability] rather than #emph[density separation], retaining arbitrary splits across continuous clouds.
+ #strong[Absence of Sample-Level Unsupervised Reliability]: Biological cohorts interleave discrete cell types or disease entities (e.g., megakaryocytes/platelets, lichen planus) with continuous developmental or diagnostic transitions (e.g., naive-to-memory T-cell differentiation, seborrheic dermatitis vs.~pityriasis rosea). Single-pass hard partitions offer clinicians no label-free confidence metric separating high-confidence core samples from ambiguous boundary cases.
+ #strong[Consensus Memory Scaling & Runtime Portability]: Resampling-based consensus clustering (Monti et al., 2003; Fred & Jain, 2005) mitigates single-seed and single-metric variance, yet dense $N times N$ co-association matrices require $26.82 upright(" GiB")$ at $N = 60 upright("K")$ and $approx 3.2 upright(" PB")$ at $N = 20 upright("M")$. Simultaneously, modern nonlinear embedders such as PaCMAP (Wang et al., 2021) and PHATE (Moon et al., 2019) typically rely on Python/`reticulate` bridges that hinder self-contained R/Bioconductor deployment.
+ #strong[Univariate Marker Lists vs.~Auditable Decision Gates]: One-vs-rest Wilcoxon marker rankings list dozens of correlated features without interaction structure. Designing flow-cytometry panels, targeted qPCR assays, or clinical pathology checklists instead requires #strong[contrastive sibling attributions] (isolating what separates a cluster from its nearest rival) and #strong[cliff-audited IF-THEN rules] in native measurement units---which simultaneously guard against silent preprocessing artifacts.

== 1.1 Summary of Contributions
<summary-of-contributions>
#strong[CLARIS] (#strong[C]onsensus #strong[L]inear-memory #strong[A]uto-$K$, #strong[R]ule #strong[I]nduction, and #strong[S]tability triage) addresses all five gaps within a self-contained, zero-Python R/C++17 package (`claris v0.3.0`, including native `Seurat` and `SingleCellExperiment` adapters):

- #strong[Theoretical & Algorithmic Contributions]: (i) PCA-free direct $d = ceil.l log_2\(D\)ceil.r$ multi-metric manifold projection; (ii) an algebraic equivalence proof (Proposition 1) showing that $O\(N dot.op B dot.op c\)$ MCA consensus encoding induces an inverse-prevalence weighted co-association kernel with exact missingness orthogonality; (iii) an exact $O\(N dot.op B dot.op K\)$ leave-one-out bootstrap stability and rival-margin identity (Proposition 2); (iv) #strong[Stability-Weighted Silhouette (`SWS`) Auto-$K$], a parameter-free criterion coupling embedding compactness with scale-invariant LOO stability; (v) zero-Python C++17 implementations of arbitrary-$d$ PaCMAP, positive semi-definite Self-Tuning Lazy Diffusion Maps, decoupled Stage-1/Stage-2 cutters, and an inductive NN-Descent + $O\(log N\)$ LCA barrier index; and (vi) cliff-audited IF-THEN rule induction with exact 1D Fisher categorical subset partitioning (Fisher, 1958).
- #strong[Evaluation Protocol & Empirical Scope]: We adopt a rank- and regret-based cross-modality evaluation protocol (Section 3.1; Demšar, 2006; Vinh et al., 2010; Gagolewski, 2022) overcoming the statistical pitfalls of averaging ARI across heterogeneous cohorts, benchmark both #strong[Fixed-$K$] and #strong[Blind Unknown-$K$] discovery across #strong[six biomedical modalities], validate unsupervised error-triage AUROC, and characterize an explicit negative boundary (`Cardiotocography`) where intrinsic manifold density is orthogonal to clinical risk grading.



= 2. Mathematical Framework & Architecture
<mathematical-framework-architecture>

#figure(
  image("/figures/fig0_architecture.png", width: 80%),
  caption: block(width: 97%, align(left)[
    #set text(font: "Helvetica Neue", size: 8.1pt, fill: rgb("#334155"), hyphenate: false)
    #set par(leading: 0.52em, justify: true)
    #strong[Architecture Overview:] End-to-end CLARIS computational workflow. Stage 1 draws $B$ without-replacement bootstrap subsamples, projects each directly into $d = ceil.l log_2\(D\)ceil.r lt.eq 12$ dimensions across randomized geometries (`Euclidean`, `Manhattan`, `Cosine`, non-negative `TSSS`) via zero-Python manifold embedders (`UMAP`, pure-C++17 `PaCMAP`, `Lazy Diffusion Maps`, or `Hybrid`), and partitions replicates with a pluggable Stage-1 cutter (`Genie`, `Lumbermark`, `HDBSCAN`, or `Leiden`). Stage 2 maps the $N times B$ label table $T$ into a linear-memory $O\(N dot.op B dot.op c\)$ MCA consensus matrix $Z$ (Proposition 1), constructs the consensus manifold MST, selects $K^(*)$ via parameter-free Stability-Weighted Silhouette (`SWS`) + calibrated out-of-fold (`OOF`) XGBoost pruning, and outputs exact $O\(N dot.op B dot.op K\)$ leave-one-out (`LOO`) stability margins (Proposition 2), Contrastive Sibling TreeSHAP + cliff-audited IF-THEN biomarker gates, and a C++17 inductive manifold bridge.
  ])
)


=== Notation Summary
<notation-summary>

#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.15fr, 4.35fr),
    align: (left,left,),
    table.header([Symbol], [Meaning],),
    
    [$N\,D$], [Number of observations (rows) and input features (columns) in $X in bb(R)^(N times D)$],
    [$d$], [Direct manifold embedding dimension, $d = max\(2\,ceil.l log_2\(max\(2\,D\)\)ceil.r\)$],
    [$B\,rho\,k_0$], [Number of bootstrap ensemble iterations (`iter`), without-replacement subsample fraction (default $rho = 0.68$), and baseline #box[$k$NN] neighborhood size (`n_neighbors`, default $k_0 = 15$)],
    [$cal(O)_t\,c_t$ (or $c$)], [Index set of observations sampled in iteration $t in { 1\,dots.h\,B }$ and number of Stage-1 clusters produced in run $t$, indexed by $ell in { 1\,dots.h\,c_t }$ ($c_t approx K$ in Fixed-$K$, or up to $k_max$ in Auto-$K$)],
    [$K\,k_max\,hat(y)_i$], [Final number of Stage-2 consensus clusters ($K$, indexed by $k in { 1\,dots.h\,K }$), blind Auto-$K$ search ceiling ($k_max$), and observation $i$'s final consensus cluster assignment $hat(y)_i in { 1\,dots.h\,K }$],
    [$T\,Z$], [$N times B$ bootstrap label table (`"missing"` for $i in.not cal(O)_t$) and $N times\(sum_(t = 1)^B c_t\)$ MCA-encoded consensus matrix],
    [$p_(t\,ell)$], [Empirical prevalence of bootstrap cluster $ell$ within sampled subset $cal(O)_t$],
    [$s_i\,r_i\,m_i\,tilde(m)_i$], [Per-observation exact LOO stability $s_i$, strongest rival affinity $r_i$, raw margin $m_i = s_i - r_i$, and normalized margin $tilde(m)_i =\(s_i - r_i\)\/\(s_i + r_i + epsilon\)$ ($epsilon = 10^(- 8)$)],
  )
]


== 2.1 Why Direct $d = ceil.l log_2\(D\)ceil.r$ Projection Outperforms Global PCA for Rare Subtypes
<why-direct-d-lceil-log_2d-rceil-projection-outperforms-global-pca-for-rare-subtypes>
Consider a biological cohort $X in bb(R)^(N times D)$ containing major populations with covariance $Sigma_(upright("major"))$ and a rare biological subtype of prevalence $pi_r = n_r\/N lt.double 1$ shifted by $delta_r in bb(R)^D$ from the global mean. Its contribution to the global covariance matrix $Sigma = Sigma_(upright("major")) + pi_r\(1 - pi_r\)thin delta_r delta_r^top + Sigma_(upright("noise"))$ scales linearly in $pi_r$. Consequently, any global linear PCA keeping the top $m$ principal components discards the rare subtype's discriminant direction whenever:

$ pi_r\(1 - pi_r\)thin norm(delta_r)_2^2 thick < thick lambda_(m + 1)\(Sigma_(upright("major")) + Sigma_(upright("noise"))\) $

For a `0.7%` platelet population ($pi_r = 0.007$) in high-dimensional scRNA-seq, even a strong marker shift can fall below technical or major-lineage eigenvalues. By contrast, a local $k_(upright("nn"))$-nearest-neighbor (#box[$k$NN]) graph computed directly in the original (or locally scaled) feature space preserves the rare subtype as a connected local clique whenever $n_r = pi_r N gt.tilde k_(upright("nn"))$, independently of $Sigma_(upright("major"))$.

Rather than compressing into 2D/3D (which forces topological self-intersections when $K$ is moderate or large) or retaining $50 upright("D")$ (where spatial-tree MST indexing degrades toward $O\(N^2\)$), CLARIS projects directly inside each nonlinear embedder into:

$ d = max (2 \, ⌈log_2 \( max \( 2 \, D \) \)⌉) $

This logarithmic rule satisfies two geometric constraints simultaneously:

- #strong[Combinatorial separation capacity]: An ambient space of dimension $d = ceil.l log_2\(D\)ceil.r$ provides $2^d gt.eq D$ orthants (`11D` for $2\,004$ HVGs, `7D` for 77 proteins, `6D` for 34 dermatology features), preventing the 2D/3D crowding problem while remaining compact.
- #strong[Near-linear spatial-tree MST complexity]: Exact Euclidean Dual-Tree Boruvka MST construction (`deadwood::mst`, Gagolewski 2026b; `genieclust`, Gagolewski 2021) relies on spatial partitioning trees ($k$-d / cover trees) and executes in $O\(kappa\(d\)thin N log N\)$. Spatial-tree pruning remains efficient in low-to-moderate dimensions ($d lt.eq 12$, which covers all tabular and HVG-selected datasets up to $D lt.eq 2^12 = 4\,096$), avoiding the curse-of-dimensionality collapse toward $O\(N^2\)$ pairwise scanning observed in $50 upright("D")$ spaces such as `PCA(50)`.

=== Multi-Metric Tensor Ensembling & TSSS Geometry
<multi-metric-tensor-ensembling-tsss-geometry>
In each bootstrap iteration $t = 1\,dots.h\,B$, CLARIS draws a without-replacement subsample $cal(O)_t subset { 1\,dots.h\,N }$ of size $floor.l rho N floor.r$ (default $rho = 0.68$), randomizes neighborhood size $k_t tilde.op max\(5\,upright("Poisson")\(k_0\)\)$ around baseline #box[$k$NN] degree $k_0$ (`n_neighbors`, default $k_0 = 15$, adaptively capped at $min\(k_0\,upright("round")\(0.8 sqrt(\|cal(O)_t\|)\)\)$ on small subsamples), optionally subsamples features (`col_subsample`), and samples a dissimilarity metric $"dist"_t in { ell_2\,ell_1\,upright("cosine")\,upright("TSSS") }$. Here #strong[Triangle Area Similarity--Sector Area Similarity (TSSS)] combines angular and radial discrepancies:

$ upright("TS")\(x\,y\)= 1 / 2 norm(x)_2 norm(y)_2 sin\(theta_(x y) + 10^compose\)\,#h(2em) upright("SS")\(x\,y\)= pi (norm(x - y)_2 + abs(thin norm(x)_2 - norm(y)_2 thin))^2 frac(theta_(x y) + 10^compose, 360^compose) $

$ upright("TSSS")\(x\,y\)= upright("TS")\(x\,y\)dot.op upright("SS")\(x\,y\) $

where $theta_(x y) in\[0^compose\,90^compose\]$ is the angle in degrees between non-negative vectors $x\,y in bb(R)_(gt.eq 0)^D$, and the $+ 10^compose$ offset (Heidarian & Dinneen, 2016) prevents collinear vectors ($theta_(x y) = 0^compose$) with distinct magnitudes from collapsing $sin\(theta_(x y)\)$---and hence $upright("TSSS")$---to zero. Because $sin\(theta_(x y) + 10^compose\)$ vanishes at $theta_(x y) = 170^compose$ and turns negative for anti-parallel signed vectors ($theta_(x y) > 170^compose$), CLARIS automatically restricts `"tsss"` to strictly non-negative inputs (sparse scRNA-seq counts, raw log-expression matrices, pixel arrays, and one-hot consensus encodings, where $theta_(x y) + 10^compose in\[10^compose\,100^compose\]$ guarantees $sin gt.eq 0.174 > 0$) and samples from ${ ell_2\,ell_1\,upright("cosine") }$ whenever centered scaling introduces negative coordinates. Averaging clusterings induced by this metric pool acts as a variance-reducing ensemble over local geometries: cosine ignores library-size scaling, $ell_1$ resists heavy-tailed assay outliers, $ell_2$ preserves isotropic Euclidean basins, and TSSS jointly penalizes magnitude and angular drift on non-negative data.

=== Mixed-Unit Robust Scaling & Span-Heterogeneity Guard
<mixed-unit-robust-scaling-span-heterogeneity-guard>
Inside dense embeddings, CLARIS provides robust median/IQR scaling with leverage clamping ($\[- 6\,6\]$), smooth monotone log-softplus scaling (`z_soft`, which applies $upright("sign")\(x\)log\(1 +\|x\|\/s\)$ on heavy-skewed columns and bounds extreme leverage via $8 tanh\(z\/8\)$), and squared Sarle bimodality weighting $b_j =\(upright("skew")_j^2 + 1\)\/upright("kurt")_j$. For genuinely homogeneous sparse matrices (such as pixel intensities in $\[0\,255\]$ where many border pixels have $upright("IQR") = 0$), a global-scale guard prevents $1\/upright("sd")$ noise blow-up---strictly requiring #strong[all] column spans to be homogeneous:

$ frac(max_j upright("span")\(X_(dot.op\,j)\), upright("median")_j upright("span")\(X_(dot.op\,j)\)) lt.eq 10.0 $

Using $max_j$ rather than a high quantile is critical in mixed clinical tables: as demonstrated empirically on Dermatology (Section 3.4), a single continuous feature (`age` in $\[0\,75\]$) paired with 33 ordinal biopsy scores in $\[0\,3\]$ yields $max\/upright("median") = 25.0 > 10.0$ (correctly triggering per-column scaling), whereas a 95th-percentile check would miss `age` and allow it to dominate distances by $> 200 times$.

== 2.2 Zero-Python Embedder Modularity (Unified Graph-Objective Formulation)
<zero-python-embedder-modularity-unified-graph-objective-formulation>
CLARIS dispatches manifold projection through S3 generics with #strong[zero Python or `reticulate` dependencies], supporting dense matrices and native sparse `Matrix::dgCMatrix` to produce an embedding matrix $Y in bb(R)^(N times d)$ with row coordinates $y_i in bb(R)^d$:

+ #strong[Stochastic UMAP (`uwot::umap2`, McInnes et al., 2018)]: Minimizes the fuzzy simplicial-set cross-entropy: $ cal(L)_(upright("UMAP"))\(Y\)= sum_(i eq.not j) [w_(i j) log w_(i j) / q_(i j) + \( 1 - w_(i j) \) log frac(1 - w_(i j), 1 - q_(i j))] $ where $w_(i j) in\[0\,1\]$ is the symmetrized high-dimensional fuzzy #box[$k$NN] affinity (via NN-Descent; Dong et al., 2011) and $q_(i j) =\(1 + a norm(y_i - y_j)_2^(2 b)\)^(- 1)$ is the low-dimensional Cauchy-like affinity, with randomized metrics, `min_dist`, `spread`, and `dens_scale`.
+ #strong[Pure-C++ Arbitrary-$d$ PaCMAP (C++17 + `rnndescent`)]: Implements PaCMAP (Wang et al., 2021) directly in C++17 for arbitrary $d = ceil.l log_2\(D\)ceil.r$. Given multi-metric #box[$k$NN] distances $delta_(i j) = "dist"\(x_i\,x_j\)$ from `rnndescent` and local scales $sigma_i = 1 / 3 sum_(m = 4)^6 "dist"\(x_i\,x_(i\,\(m\))\)$ (mean distance to the 4th--6th nearest neighbors $x_(i\,\(m\))$ of $x_i$), it builds three index pair sets: #strong[Near] pairs $cal(N)$ (top locally scaled neighbors minimizing $hat(delta)_(i j)^2 = delta_(i j)^2\/\(sigma_i sigma_j\)$), #strong[Mid-Near] pairs $cal(M)$ (2nd-closest of 6 random candidates per slot to anchor global topology), and #strong[Further] pairs $cal(F)$ (random non-neighbor pairs supplying repulsion). A 3-phase C++ Adam optimizer minimizes: $ cal(L)_(upright("PaCMAP"))\(Y\)= w_(upright("NB")) sum_(\(i\,j\)in cal(N)) frac(tilde(d)_(i j), 10 + tilde(d)_(i j)) + w_(upright("MN")) sum_(\(i\,j\)in cal(M)) frac(tilde(d)_(i j), 10000 + tilde(d)_(i j)) + w_(upright("FP")) sum_(\(i\,j\)in cal(F)) frac(1, 1 + tilde(d)_(i j))\,#h(2em) tilde(d)_(i j) = 1 + norm(y_i - y_j)_2^2 $ where $tilde(d)_(i j)$ is the smoothed squared Euclidean distance in the $d$-dimensional embedding $Y$, and $\(w_(upright("NB"))\,w_(upright("MN"))\,w_(upright("FP"))\)$ are the phase-scheduled weights for Near, Mid-Near, and Further pairs: Phase 1 fixes $\(w_(upright("NB"))\,w_(upright("FP"))\)=\(2\,1\)$ while linearly annealing $w_(upright("MN")) : 1000 arrow.r 3$ to establish global layout, Phase 2 sets $\(3\,3\,1\)$ for mid-scale structure, and Phase 3 sets $\(1\,0\,1\)$ for sharp local separation.
+ #strong[Self-Tuning Lazy Diffusion Maps (`diffusion_embed` via `rnndescent` + `RSpectra`)]: Constructs a sparse self-tuning Gaussian affinity $K_(i j) = exp\(- delta_(i j)^2\/\(sigma_i sigma_j\)\)$ (Zelnik-Manor & Perona, 2004) with diagonal degree matrix $D_(upright("deg")) = "diag"\(deg_1\,dots.h\,deg_N\)$ where $deg_i = sum_j K_(i j)$, and forms the #strong[lazy symmetric diffusion operator]: $ S_(upright("lazy")) = 1 / 2 (I + D_(upright("deg"))^(- 1\/2) K D_(upright("deg"))^(- 1\/2)) $ #strong[Spectral Remark]: Because $D_(upright("deg"))^(- 1\/2) K D_(upright("deg"))^(- 1\/2)$ is symmetric with spectrum in $\[- 1\,1\]$, $S_(upright("lazy"))$ is strictly #strong[positive semi-definite] with eigenvalues $0 lt.eq lambda_N lt.eq dots.h lt.eq lambda_1 = 1$ and unit-norm eigenvectors $u_1\,dots.h\,u_N$. Laziness eliminates negative-eigenvalue oscillations and Lanczos stagnation on disconnected graphs; defining the degree-normalized eigenfunctions $phi.alt_m\(i\)= deg_i^(- 1\/2) u_(m\,i)$, the top $d$ non-trivial diffusion coordinates $psi_m\(i\)= lambda_m^(t_(upright("diff"))) phi.alt_m\(i\)$ ($m = 2\,dots.h\,d + 1$, diffusion time $t_(upright("diff")) gt.eq 1$, computed via `RSpectra::eigs_sym`) embed the exact multi-scale diffusion distance (Coifman & Lafon, 2006): $ cal(D)_(t_(upright("diff")))^2\(i\,j\)= sum_(m = 2)^(d + 1) lambda_m^(2 t_(upright("diff"))) (phi.alt_m \( i \) - phi.alt_m \( j \))^2 = sum_(m = 2)^(d + 1) (psi_m \( i \) - psi_m \( j \))^2 $
+ #strong[Hybrid Multi-Embedder Consensus (`embedder = "hybrid"`)]: Randomly draws from `{"umap", "pacmap", "diffusion"}` across bootstrap runs $t = 1\,dots.h\,B$, fusing UMAP's sharp local separation, PaCMAP's global anchoring, and Diffusion Maps' trajectory smoothness within a single consensus table.

== 2.3 Linear-Memory $O\(N dot.op B dot.op c\)$ Consensus & Rare-Subtype Reweighting
<linear-memory-on-cdot-b-cdot-c-consensus-rare-subtype-reweighting>
Instead of materializing an $N times N$ co-association matrix $A$, CLARIS stores bootstrap labels in an $N times B$ table $T$ (with `"missing"` for unsampled rows $i in.not cal(O)_t$) and constructs an $N times\(sum_(t = 1)^B c_t\)$ encoded matrix $Z$ ($c_t approx K$). Under #strong[Multiple Correspondence Analysis (`encode_ensemble_mca`)], for each iteration $t$ and observed cluster label $ell in { 1\,dots.h\,c_t }$ with empirical prevalence $p_(t\,ell) =\|{ i in cal(O)_t : T_(i t) = ell }\|\/\|cal(O)_t\|$, the entry $Z_(i\,\(t\,ell\))$ is:

$ Z_(i\,\(t\,ell\)) = cases(delim: "{", frac(1 - p_(t\,ell), sqrt(p_(t\,ell) + epsilon.alt))\, & i in cal(O)_t upright(" and ") T_(i t) = ell\,, frac(- p_(t\,ell), sqrt(p_(t\,ell) + epsilon.alt))\, & i in cal(O)_t upright(" and ") T_(i t) eq.not ell\,, 0\, & i in.not cal(O)_t upright(" (or Noise)")\,) #h(2em)\(epsilon.alt = 0.01\) $

#strong[Proposition 1 (Inverse-Prevalence Co-Association & Missingness Orthogonality).] #emph[For any two observations $i\,j in { 1\,dots.h\,N }$, the inner product of their MCA-encoded consensus rows equals a centered, inverse-prevalence weighted co-association kernel over their jointly sampled iterations $cal(O)_(i j) = { t : i\,j in cal(O)_t }$:]

$ chevron.l Z_(i\,dot.op)\,thin Z_(j\,dot.op) chevron.r thick = thick sum_(t in cal(O)_(i j)) [frac(bb(I)\(T_(i t) = T_(j t)\), p_(t\,T_(i t)) + epsilon.alt) - 1] + O\(epsilon.alt\) $

#emph[Proof.] In any iteration $t in.not cal(O)_(i j)$, at least one of $Z_(i\,\(t\,dot.op\))$ or $Z_(j\,\(t\,dot.op\))$ is identically zero, contributing $0$ to the inner product (exact #strong[missingness orthogonality], eliminating spurious attraction among unsampled rows). For $t in cal(O)_(i j)$, let $a = T_(i t)$ and $b = T_(j t)$. Using $sum_ell p_(t\,ell) = 1$, as $epsilon.alt arrow.r 0^(+)$: $ sum_(ell = 1)^(c_t) Z_(i\,\(t\,ell\)) Z_(j\,\(t\,ell\)) = sum_(ell = 1)^(c_t) frac(\(bb(I)\(ell = a\)- p_(t\,ell)\)\(bb(I)\(ell = b\)- p_(t\,ell)\), p_(t\,ell) + epsilon.alt) = frac(bb(I)\(a = b\), p_(t\,a)) - p_(t\,a) / p_(t\,a) - p_(t\,b) / p_(t\,b) + sum_(ell = 1)^(c_t) p_(t\,ell) + O\(epsilon.alt\)= frac(bb(I)\(a = b\), p_(t\,a)) - 1 + O\(epsilon.alt\). quad square.stroked.tiny $

Proposition 1 explains two key empirical properties: (1) storage drops from $O\(N^2\)$ to $O\(N dot.op B dot.op c\)$ (e.g., $31.29 upright(" GiB")$ vs.~$3.2 upright(" PB")$ at $N = 20 upright("M")$), and (2) co-clustering inside a rare replicate cluster ($p_ell = 0.01$, such as Platelets or Dendritic Cells) receives weight $approx 1\/p_ell approx 100 times$ higher than co-clustering inside a dominant cluster, preventing rare lineages from being drowned out during consensus embedding.

== 2.4 Pluggable Stage-1 Cutters (`Genie`, `Lumbermark`, `HDBSCAN`, `Leiden`) & C++17 LCA Barriers
<pluggable-stage-1-cutters-genie-lumbermark-hdbscan-leiden-c17-lca-barriers>
On both bootstrap embeddings and the final consensus embedding, CLARIS's default MST path constructs a mutual-reachability minimum spanning tree using $M$-th nearest-neighbor core distance $upright("core")_M\(i\)$ (default $M = 2$\; Gagolewski, 2026b):

$ d_(upright("mreach"))\(i\,j\)= max (upright("core")_M \( i \) \, upright("core")_M \( j \) \, norm(y_i - y_j)_2) $

which pushes low-density bridge noise apart before MST construction. Because CLARIS decouples #strong[Stage-1 bootstrap replicate partitioning] from #strong[Stage-2 consensus resolution] (Section 2.3 & 2.6), `claris()` supports four modular, zero-Python cutters spanning MST, density, and graph-modularity paradigms:

- #strong[Gini-Constrained Single Linkage (`cutter = "genie"`, default; `genieclust`, Gagolewski 2021)]: At each merge step, greedily merges the shortest MST edge unless the active cluster-size Gini index exceeds threshold $g in\(0\,1\]$: $ G\(s_1\,dots.h\,s_m\)= frac(sum_(a < b)\|s_a - s_b\|, \(m - 1\)sum_(a = 1)^m s_a) lt.eq g $ When violated, `Genie` merges the smallest cluster with its nearest neighbor---preventing single-linkage chaining while maintaining balanced macro partitions in near-$O\(N log N\)$ time.
- #strong[Divisive Minimum-Edge Cutting (`cutter = "lumbermark"`, opt-in; Gagolewski 2026a)]: Removes the longest MST edges subject only to a minimum cluster size floor, preserving `< 1%` minority pockets (such as Platelets in PBMC 3k or 20:1 imbalanced benchmarks) that Gini regularization would prematurely absorb.
- #strong[Stage-1 Density Clustering (`cutter = "hdbscan"`, opt-in; `dbscan`, Campello et al.~2013; Hahsler et al.~2019)]: Runs HDBSCAN on each low-dimensional ($d = ceil.l log_2\(D\)ceil.r$) bootstrap manifold embedding with randomized `minPts` around `min_pts = 8`, letting each replicate discover its intrinsic density modes without fixing $K$. Crucially, HDBSCAN's noise assignments (`0` $arrow.r$ `"Noise"`) feed directly into #strong[Proposition 1 (missingness orthogonality)]---mapping ambiguous boundary/bridge points to the zero vector in MCA rather than corrupting cluster centroids---while Stage-2 consensus (`Genie` / `SWS Auto-K`) resolves the final partition cleanly. Note that `dbscan 1.3.1` executes mutual-reachability Prim's MST in $O\(N\)$ RAM (avoiding dense `dist()` OOM) but $O\(N^2\)$ time, making it ideal for $N lt.eq 10\,000$.
- #strong[Stage-1 SNN Modularity (`cutter = "leiden"`, opt-in; `rnndescent` + `igraph`, Traag et al.~2019)]: Builds an $O\(N dot.op k_(upright("nn"))\)$ Jaccard SNN graph on each $d$-dimensional replicate embedding and runs Leiden with randomized resolution `res ~ U(0.5, 1.5)` across bootstrap iterations (eliminating single-resolution tuning), pairing linear time/memory scaling with Stage-2 consensus resolution (`consensus_cutter = "genie"` for balanced dense tables or `"lumbermark"` for `< 1%` rare sparse lineages).

#strong[Single-Pass (`CLARIS-Flat`) vs.~Recursive Frontier Zooming (`CLARIS-Zoom`)]: By default (`recurse = FALSE`, denoted #strong[`CLARIS-Flat`]), each bootstrap iteration embeds all sampled observations once and cuts directly---the mode used throughout Sections 3.2--3.5. When global manifold geometry compresses fine nested microstructure (or extreme 20:1 density imbalance and heavy nuisance features dominate global distances), enabling #strong[`recurse = TRUE`] (#strong[`CLARIS-Zoom`]) runs a breadth-first frontier queue inside each bootstrap iteration: it isolates one candidate cluster at a time, recomputes fresh local robust scaling and a dedicated $d$-dimensional manifold embedding on that subset alone, and accepts a child split only if the embedding gap ratio confirms a genuine geometric separation (evaluated in Appendices A.2, A.4, and A.5).

For out-of-sample deployment (`predict(fit, newdata)`), CLARIS's C++17 inductive manifold bridge stores a serialization-safe deterministic mixed-type NN-Descent CSR graph, UMAP local connectivity $\(rho_i\,sigma_i\)$, and a binary-lifting #strong[Lowest Common Ancestor (LCA)] table over the $2 N - 1$ Genie dendrogram nodes, answering inter-cluster minimax barrier heights $B\(u\,v\)= min_(upright("path ") P : u ⤳ v) max_(e in P) w\(e\)$ in $O\(log N\)$ time and projecting unseen queries inductively with OOD core/bridge scores.

== 2.5 Exact $O\(N dot.op B dot.op K\)$ Per-Observation Bootstrap Stability & Transition Margin
<exact-on-cdot-b-cdot-k-per-observation-bootstrap-stability-transition-margin>
Let $hat(y)_1\,dots.h\,hat(y)_N in { 1\,dots.h\,K }$ denote the #strong[Stage-2 final consensus cluster assignments], whereas $ell = T_(i t) in { 1\,dots.h\,c_t }$ denotes observation $i$'s #strong[Stage-1 bootstrap cluster label] in iteration $t$ (whose arbitrary integer ID need not align across runs or with ${ 1\,dots.h\,K }$). For each iteration $t$ and each final consensus cluster $k in { 1\,dots.h\,K }$, let $C_k^(\(t\)) = { j in cal(O)_t : hat(y)_j = k }$ denote the sampled members of final cluster $k$ in run $t$, with total count $N_(t\,k) =\|C_k^(\(t\))\|$ and Stage-1 $times$ Stage-2 contingency count $n_(t\,ell\,k) =\|{ j in C_k^(\(t\)) : T_(j t) = ell }\|$. Because $n_(t\,ell\,k)$ counts how many members of final cluster $k$ shared bootstrap bucket $ell$ during run $t$ (never equating $ell$ with $k$), it is completely invariant to label switching across bootstrap replicates.

#strong[Proposition 2 (Exact Linear-Time Leave-One-Out Co-Association Identity).] #emph[For any observation $i in cal(O)_t$ with Stage-1 bootstrap label $ell = T_(i t)$ and Stage-2 consensus assignment $hat(y)_i in { 1\,dots.h\,K }$, and any candidate final consensus cluster $k in { 1\,dots.h\,K }$ with $\|C_k^(\(t\)) without { i }\|> 0$, the exact leave-one-out average co-association between $i$ and final cluster $k$ in iteration $t$ satisfies:]

$ a_(i\,k)\(t\)thick := thick frac(1, \|C_k^(\(t\)) without { i }\|) sum_(j in C_k^(\(t\)) without { i }) bb(I)\(T_(i t) = T_(j t)\)thick equiv thick frac(n_(t\,ell\,k) - bb(I)\(k = hat(y)_i\), N_(t\,k) - bb(I)\(k = hat(y)_i\)) $

#emph[Proof.] Both $k$ and $hat(y)_i$ index the disjoint final consensus clusters ${ 1\,dots.h\,K }$. When querying observation $i$'s #strong[own] consensus cluster ($k = hat(y)_i$), $i in C_k^(\(t\))$ was counted once in the denominator $N_(t\,k)$ and---since $i$ trivially shares its own bootstrap label $ell = T_(i t)$ with itself---once in the numerator $n_(t\,ell\,k)$\; subtracting $bb(I)\(k = hat(y)_i\)= 1$ from top and bottom removes the trivial self-pair $\(i\,i\)$ exactly. Conversely, when querying any #strong[rival] consensus cluster ($k eq.not hat(y)_i$), $i in.not C_k^(\(t\))$ was never counted in $n_(t\,ell\,k)$ or $N_(t\,k)$, so $bb(I)\(k = hat(y)_i\)= 0$ leaves $n_(t\,ell\,k) / N_(t\,k)$ unchanged. Evaluating across all $i = 1\,dots.h\,N$, $t = 1\,dots.h\,B$, and $k = 1\,dots.h\,K$ requires $O\(N dot.op B dot.op K\)$ operations and $O\(B dot.op K dot.op c_max\)$ scratch space instead of $O\(N^2 dot.op B\)$. $square.stroked.tiny$

Averaging $a_(i\,k)\(t\)$ over valid iterations $cal(T)_(i\,k) = { t : i in cal(O)_t\,thin N_(t\,k) - bb(I)\(k = hat(y)_i\)> 0 }$ gives per-observation #strong[stability] $s_i = macron(a)_(i\,hat(y)_i) in\[0\,1\]$, #strong[strongest rival] $r_i^(*) = arg max_(k eq.not hat(y)_i) macron(a)_(i\,k)$ with rival affinity $r_i = macron(a)_(i\,r_i^(*))$, #strong[raw margin] $m_i = s_i - r_i in\[- 1\,1\]$, and #strong[scale-invariant normalized margin]:

$ tilde(m)_i = frac(s_i - r_i, s_i + r_i + epsilon) in\[- 1\,1\] $

Empirically, Proposition 2 matches brute-force $O\(N^2 dot.op B\)$ leave-one-out co-association to machine epsilon ($2.22 times 10^(- 16)$). Low margins ($m_i < 0.25$) automatically flag transitional cells or borderline clinical biopsies and identify the exact rival entity $r_i^(*)$ they bridge toward.

== 2.6 Parameter-Free Stability-Weighted Silhouette (`SWS`) Auto-$K$
<parameter-free-stability-weighted-silhouette-sws-auto-k>
Choosing the cluster count $K in { 2\,dots.h\,k_max }$ without ground truth faces a fundamental asymmetry:

- #strong[Pure geometric criteria on UMAP embeddings over-split]: Because consensus UMAP (`min_dist = 0`) contracts local neighborhoods tightly, raw Silhouette $overline(upright("Sil"))_(upright("emb"))\(K\)$ (Rousseeuw, 1987) frequently increases monotonically up to $k_max$.
- #strong[Pure normalized stability margin under-splits]: Merging two well-separated true modes into one macro-cluster ($K < K^(*)$) yields zero cross-cluster leakage ($r_i = 0 arrow.r.double.long tilde(m)_i = 1$), always favoring $K = 2$.
- #strong[Pure supervised OOF confusion (`refine_clusters_oof`) over-splits continuous clouds]: An XGBoost classifier can separate two arbitrary halves of a unimodal Gaussian or clinical cloud with $< 5 %$ OOF error, confusing feature separability with density separation.

To resolve all three failure modes without tunable penalty constants, CLARIS sweeps cuts $C^(\(K\))$ for $K = 2\,dots.h\,k_max$ along the already-constructed consensus MST dendrogram---subject to a user-configurable minimum cluster prevalence floor $min_k\|C_k^(\(K\))\|gt.eq max\(n_min\,floor.l alpha_min N floor.r\)$ (`min_cluster_frac` $alpha_min$, default `0.05` for macro-populations and lowerable to e.g.~`0.005–0.025` for rare `< 5%` subtype discovery; Appendix A.4)---and maximizes the #strong[Stability-Weighted Silhouette (`SWS`)]:

$ upright("SWS")\(K\)= max (0 \, overline(upright("Sil"))_(upright("emb")) \( K \)) thick dot.op thick max (0 \, overline(tilde(m))_(upright("LOO")) \( K \)) thick in thick\[0\,1\]\,#h(2em) K^(*) = arg max_(K in cal(K)_(upright("valid"))) upright("SWS")\(K\) $

Why $upright("SWS")\(K\)$ works:

+ #strong[Scale invariance to replicate resolution]: Because bootstrap replicates are cut at $k_max gt.eq K$, a true cluster $C_k$ may be sub-divided into $m$ pieces within each replicate ($s_i approx 1\/m$). Raw margin $s_i - r_i$ scales down by $1\/m$, whereas normalized margin $tilde(m)_i =\(s_i - r_i\)\/\(s_i + r_i + epsilon\)$ remains $approx 1$ whenever inter-cluster leakage $r_i approx 0$---and collapses sharply the instant $K > K^(*)$ slices inside a coherent mode where bootstrap replicates straddle the artificial cut.
+ #strong[Minimax balance]: Under-splitting ($K < K^(*)$) merges separated consensus blobs and depresses $overline(upright("Sil"))_(upright("emb"))\(K\)$, while over-splitting ($K > K^(*)$) inflates cross-cut leakage and collapses $overline(tilde(m))_(upright("LOO"))\(K\)$. Their dimensionless product peaks sharply at $K^(*)$ (illustrated empirically on bulk RNA-seq and cytology cohorts in #strong[Figure 4A]).
+ #strong[Linear-time scaling]: $overline(tilde(m))_(upright("LOO"))\(K\)$ uses Proposition 2 in $O\(N dot.op B dot.op K\)$, and $overline(upright("Sil"))_(upright("emb"))\(K\)$ computes exact pairwise silhouette for $N lt.eq 1\,500$ (or deterministic cluster-stratified $1\,500$-row silhouette for larger $N$), adding $< 0.1 upright("s")$ total with zero extra embeddings.

== 2.7 Explanatory Grounding: Calibrated OOF Pruning, Contrastive TreeSHAP & Cliff-Audited Rules
<explanatory-grounding-calibrated-oof-pruning-contrastive-treeshap-cliff-audited-rules>
CLARIS grounds every partition in original biological units via three interlocking statistical modules:

+ #strong[Replicate-Safe, Temperature-Calibrated OOF Refinement]: Uses C++17 entity-replicate detection to prevent technical-replicate leakage across CV folds, fits histogram XGBoost (`tree_method = "hist"`, Chen & Guestrin, 2016), applies Laplace-smoothed out-of-fold temperature scaling (minimizing negative log-likelihood on calibrated logits $beta^(*) z_i$\; Guo et al., 2017), and merges unexplainable splits whose symmetric confusion $C_(a b) = 1 / 2\(P\(b divides a\)+ P\(a divides b\)\)gt.eq tau$ (`merge_threshold`, default $tau = 0.12$ under `estimate_k = TRUE` and $0.22$ under `estimate_k = FALSE`).
+ #strong[Global & Contrastive Sibling TreeSHAP (`explain_clusters_shap`)]: Computes multi-class Global TreeSHAP drivers $phi.alt_j^(\(k\))\(x_i\)$ satisfying exact Shapley additivity $sum_j phi.alt_j^(\(k\))\(x_i\)= f_k\(x_i\)- bb(E)\[f_k\]$ (Lundberg et al., 2020), then trains binary classifiers between every nearest-neighbor cluster pair $\(a\,b\)$ to extract #strong[Contrastive Sibling TreeSHAP]---isolating the minimal nonlinear feature shifts distinguishing sister states (e.g., NK vs.~cytotoxic CD8 T cells, or seborrheic dermatitis vs.~pityriasis rosea).
+ #strong[Cliff-Audited IF-THEN Biomarker Rule Induction (`extract_cluster_rules`)]: Fits a class-balanced depth-2 binary tree (`scale_pos_weight = n_neg / n_pos`) on original features---incorporating #strong[exact 1D Fisher optimal categorical subset splits] (sorting nominal categories by empirical cluster rate and scanning exact contiguous subsets; Fisher, 1958) and densifying only top discriminative columns on `dgCMatrix`. Every primary numeric threshold $t^(*)$ is then audited out-of-fold (`audit_rule_cliff`) across 5 stratified folds by partitioning each side ($x < t^(*)$ and $x gt.eq t^(*)$) into a near band (closest $25 %$ of samples to $t^(*)$, clamped to $\[3\,100\]$) and a far band (remaining $75 %$), and comparing the empirical probability jump across the boundary against the average within-side drift: $ Delta_(upright("local")) =\|macron(y)_(upright("right,near")) - macron(y)_(upright("left,near"))\|\,#h(2em) Delta_(upright("within")) = 1 / 2 (abs(macron(y)_(upright("left,near")) - macron(y)_(upright("left,far"))) + abs(macron(y)_(upright("right,near")) - macron(y)_(upright("right,far")))) $ $ upright("cliff_ratio") = frac(Delta_(upright("local")), Delta_(upright("within")) + 0.05) in\[0\,20\] $ A split is flagged `is_sharp_cliff = TRUE` only when OOF log-loss gain exceeds a Bonferroni floor in $gt.eq k_(upright("folds")) - 1$ folds, $Delta_(upright("local")) gt.eq 0.25$, and `cliff_ratio >= 2.0` (reported alongside `Precision`, `Recall`, `F1`, `Support`, and `fold_support`), separating genuine biological switch-like gates (e.g., `TCGA` and `Dermatology`, `cliff_ratio = 3.89–18.00`) from arbitrary thresholds cut across smooth continuums (e.g., `Cardiotocography`, `cliff_ratio = 0.65–0.78`).



= 3. Biomedical & Clinical Evaluation
<biomedical-clinical-evaluation>
== 3.1 Benchmark Methodology: Why We Do Not Rely on Plain Mean ARI
<benchmark-methodology-why-we-do-not-rely-on-plain-mean-ari>
A recurring methodological flaw in clustering benchmarks is summarizing heterogeneous datasets solely by arithmetic mean Adjusted Rand Index (ARI; Hubert & Arabie, 1985). As established by Demšar (2006), Vinh et al.~(2010), and Gagolewski (2022):

+ #strong[Incommensurability across $\(N\,K\,upright("overlap")\)$]: A `+0.10` ARI gain on an overlapping 8-class proteomics cohort ($0.20 arrow.r 0.30$) is not linearly comparable to `+0.10` on a crisp 2-class cytology cohort ($0.85 arrow.r 0.95$).
+ #strong[Quadratic pair-counting blindness to rare subtypes]: Because ARI counts pairs $binom(n_(i j), 2)$, a cluster of size $n_k$ contributes weight $prop n_k^2$. Deleting a `0.7%` platelet population alters ARI by `< 0.005`.
+ #strong[Inapplicability of geometric/harmonic means to ARI]: Because $upright("ARI") in\[- 1\,1\]$ regularly takes zero or negative values (worse than chance), geometric and harmonic means across datasets are mathematically undefined or collapse to zero.

Following Demšar (2006) and Vinh et al.~(2010), we therefore evaluate every dataset with a complementary quartet---#strong[ARI], exact hypergeometric #strong[AMI] (chance-corrected information-theoretic agreement), #strong[1-to-1 Hungarian Macro-F1] (equal per-class harmonic mean of precision and recall under optimal bipartite assignment; Kuhn, 1955, directly correcting ARI's $n_k^2$ bias), and #strong[Minority-Class F1]---plus #strong[Unsupervised Margin Triage AUROC] (Section 3.4). Across datasets, we aggregate via #strong[Mean Rank] (invariant to scale, $N$, $K$, and negative values; paired with Friedman $chi^2$), #strong[Median (IQR)], and #strong[Mean Gap-to-Best (Regret)] $1 / M sum_(d = 1)^M\(max_m s_(d\,m) - s_(d\,upright("method"))\)$, reporting arithmetic mean only as a secondary reference.

All benchmarks executed under `claris v0.3.0` (`R 4.6.2`, `uwot 0.2.5`, `rnndescent 0.3.0`, `RSpectra 0.16-2`, `deadwood 0.9.2`, `genieclust 1.3.0`, `lumbermark 0.9.1`, `igraph 2.3.4`, `dbscan 1.3.1`, `mclust 6.1.4`, `xgboost`) with strict zero-warning enforcement (`Total warnings: 0`).



== 3.2 Single-Cell Transcriptomics: 10x Genomics PBMC 3k
<single-cell-transcriptomics-10x-genomics-pbmc-3k>
Raw 10x Genomics PBMC 3k counts (`2,700 cells × 32,738 genes`, `97.41%` sparse; 10x Genomics, 2016) were filtered by standard QC (`200 <= n_genes <= 2500`, `pct_mt < 5%` $arrow.r 2\,638$ cells) and reduced via variance-stabilized log-Fano `select_hvg_sparse` to `2,004` highly variable genes (`98.35%` sparse `dgCMatrix`). Clustering quality was evaluated against canonical marker-gated masks across 8 immune lineages, including rare #strong[Dendritic Cells (`FCER1A+ CST3+`, `1.29%`, $n = 34$)] and #strong[Platelets (`PPBP+ PF4+`, `0.72%`, $n = 19$)]:


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (2.55fr, 0.60fr, 0.92fr, 0.98fr, 0.92fr, 0.86fr, 0.78fr, 0.86fr, 0.74fr),
    align: (left,center,center,center,center,center,center,center,center,),
    table.header([Method (Direct Sparse `dgCMatrix`, `Total warnings: 0`)], [`K_pred`], [Mean F1 (8 lineages)], [Rare Pop F1 (`Plt + DC`)], [Platelet F1 (`0.72%`)], [DC F1 (`1.29%`)], [B-cell F1], [FCGR3A Mono], [NK F1],),
    
    [PCA(30) + HDBSCAN (`minPts=10`, `44.5%` noise)], [2], [0.3103], [0.0424], [0.0302], [0.0546], [0.3827], [0.3628], [0.2278],
    [PCA(30) + SNN + Leiden (`res=0.5`)], [6], [0.6054], [0.4718], [0.1310], [0.8125], [0.8740], [0.7409], [0.4860],
    [#strong[PCA(30) + SNN + Leiden (`res=1.0`)]], [9], [#strong[0.7600]], [#strong[0.8062]], [0.8000], [#strong[0.8125]], [0.8740], [0.7688], [0.8961],
    [CLARIS (Sparse `SWS` Auto-K: `Genie+` / `Stage1-HDBSCAN`)], [2], [0.2730 / 0.2714], [0.0525 / 0.0532], [0.0145 / 0.0153], [0.0905 / 0.0912], [0.2509 / 0.2528], [0.3528 / 0.3433], [0.1408 / 0.1420],
    [CLARIS (Sparse `SWS` Auto-K: `Stage1-Leiden`)], [3], [0.3630], [0.0250], [0.0179], [0.0320], [0.8818], [0.3646], [0.1640],
    [#strong[CLARIS (Sparse Hybrid + `Stage1-Leiden` $arrow.r$ `Lumbermark`, `K=10`)]], [10], [#strong[0.7497]], [0.7842], [0.7742], [0.7941], [0.8818], [0.7931], [0.9156],
    [#strong[CLARIS (Sparse Hybrid + `Stage1-Leiden` $arrow.r$ `Lumbermark`, `K=9`)]], [9], [0.7342], [0.7711], [#strong[0.8125]], [0.7297], [0.8836], [#strong[0.8082]], [0.9156],
    [CLARIS (Sparse PaCMAP + `Lumbermark`, `K=9`)], [9], [0.6812], [#strong[0.7901]], [0.7742], [0.8060], [#strong[0.8878]], [0.3676], [0.9191],
    [CLARIS (Sparse UMAP + `Stage1-HDBSCAN` $arrow.r$ `Lumbermark`, `K=9`)], [9], [0.6783], [0.7747], [#strong[0.8125]], [0.7368], [0.8822], [0.3655], [0.9161],
    [CLARIS (Sparse UMAP + `Lumbermark`, `K=9`)], [9], [0.6717], [0.7606], [0.7333], [0.7879], [0.8818], [0.3671], [0.9221],
    [CLARIS (Sparse Hybrid + `Lumbermark`, `K=9`)], [9], [0.6490], [0.4314], [#strong[0.8125]], [0.0504], [0.8822], [0.7262], [#strong[0.9226]],
  )
]


Decoupling Stage-1 replicate partitioning (`cutter`) from Stage-2 consensus cutting (`consensus_cutter`) delivers a clear synergistic gain on sparse scRNA-seq: #strong[`Hybrid + Stage1-Leiden` $arrow.r$ `Stage2-Lumbermark`] reaches #strong[`Mean F1 = 0.7342` at `K = 9`] (`Rare Pop F1 = 0.7711`) and #strong[`0.7497` at `K = 10`] (`Rare Pop F1 = 0.7842`), #strong[beating tuned `Leiden (res = 1.0)` on `< 1%` Platelets (`0.8125` vs.~`0.8000`), B cells (`0.8836` vs.~`0.8740`), FCGR3A+ Monocytes (`0.8082` vs.~`0.7688`), and NK cells (`0.9156` vs.~`0.8961`)] while preserving strict $O\(N dot.op k_(upright("nn"))\)$ Stage-1 memory scaling---whereas cutting the exact same Stage-1 ensemble with Stage-2 `Genie` drops `Mean F1` to `0.5515` (`Rare F1 = 0.0400`) because `Genie`'s Gini floor absorbs rare pockets. Likewise, #strong[`UMAP + Stage1-HDBSCAN` $arrow.r$ `Stage2-Lumbermark`] lifts standalone `PCA(30) + HDBSCAN` from `Mean F1 = 0.3103` (`Rare F1 = 0.0424`, `44.5%` noise) to #strong[`0.6783`] (`Rare F1 = 0.7747`, `Plt = 0.8125`), and #strong[`PaCMAP + Lumbermark`] achieves the highest balanced rare-lineage F1 (`0.7901`: `DC = 0.8060`, `Plt = 0.7742`, `B = 0.8878`). Notably, under blind global #strong[`SWS` Auto-$K$] at the default macro floor (`min_cluster_frac = 0.05`, $floor.l 0.05 N floor.r$), CLARIS converges to the top-level hematopoietic super-compartments (`K = 2` Lymphoid vs.~Myeloid, or `K = 3` B / T+NK / Myeloid with `B F1 = 0.8818`), where global Silhouette and stability margin peak---confirming why `< 1%` sub-lineages inside nested immune hierarchies benefit from explicit $K$ (or a rare-population `min_cluster_frac`) with `consensus_cutter = "lumbermark"`.

=== Integrated Stability, Contrastive TreeSHAP & Cliff-Audited 1--2 Gene Gating Rules (`Hybrid + Stage1-Leiden` $arrow.r$ `Stage2-Lumbermark`, `K = 10`)
<integrated-stability-contrastive-treeshap-cliff-audited-12-gene-gating-rules-hybrid-stage1-leiden-to-stage2-lumbermark-k-10>

#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (0.74fr, 1.32fr, 0.70fr, 0.74fr, 0.66fr, 0.94fr, 1.50fr, 1.92fr, 1.34fr),
    align: (center,left,center,center,center,center,left,left,center,),
    table.header([Cluster ($n$)], [Dominant Lineage], [Stability], [Median Margin], [`% Trans.`], [Top Rival], [Global SHAP Top-3 Genes], [Induced 1--2 Gene Gating Rule], [Rule Prec / Rec / F1 (Root `Cliff`)],),
    
    [#strong[5] (`12`)], [`Platelet_rare` (`0.45%`)], [#strong[0.9439]], [#strong[0.8373]], [#strong[0.0%]], [9], [`PF4`, `CCL5`, `RUFY1`], [`PF4 >= 4.57`], [#strong[`1.000 / 0.917 / 0.957`] (`18.00`, `TRUE`)],
    [#strong[10] (`34`)], [`DC_rare` (`1.29%`)], [#strong[0.8228]], [#strong[0.7885]], [#strong[5.9%]], [7 (`CD14_Mono`)], [`FCER1A`, `HLA-DQA1`, `HLA-DRA`], [`FCER1A >= 0.815 AND CST3 >= 2.09`], [#strong[`0.829 / 0.853 / 0.841`] (`1.34`)],
    [#strong[1] (`141`)], [`FCGR3A_Mono`], [#strong[0.7165]], [#strong[0.6406]], [#strong[1.4%]], [5], [`LST1`, `FCGR3A`, `AIF1`], [`LST1 >= 3.17 AND LYZ < 4.5`], [#strong[`0.707 / 0.957 / 0.813`] (`0.35`)],
    [#strong[3] (`157`)], [`NK_cell`], [#strong[0.6814]], [#strong[0.7053]], [#strong[3.8%]], [6 (`CD8_T`)], [`GNLY`, `GZMB`, `PRF1`], [`GNLY >= 2.29 AND CD3D < 2.23`], [#strong[`0.833 / 0.955 / 0.890`] (`0.70`)],
    [#strong[2] (`343`)], [`B_cell`], [0.4539], [#strong[0.4599]], [#strong[9.6%]], [9], [`CD79A`, `HLA-DRA`, `MS4A1`], [`CD79A >= 1.69 AND HLA-DRA >= 2.39`], [#strong[`0.975 / 0.927 / 0.951`] (`2.75`, `TRUE`)],
    [#strong[7] (`500`)], [`CD14_Mono`], [0.3949], [#strong[0.3828]], [24.6%], [10 (`DC`)], [`S100A8`, `S100A9`, `LYZ`], [`LYZ >= 3.18 AND S100A8 >= 1.58`], [#strong[`0.956 / 0.952 / 0.954`] (`1.03`)],
    [#strong[6] (`274`)], [`Cytotoxic CD8_T`], [0.3726], [#strong[0.3438]], [16.8%], [3 (`NK`)], [`NKG7`, `CCL5`, `GZMK`], [`CCL5 >= 2.37 AND NKG7 >= 1.66`], [`0.645 / 0.967 / 0.774` (`1.40`)],
    [#strong[8] (`119`)], [`Naive CD8B+ T`], [0.4755], [#strong[0.3262]], [32.8%], [9 (`Naive CD4`)], [`CD8B`, `RP11-291B21.2`, `S100A4`], [`CD8B >= 1.43 AND CCL5 < 1.75`], [#strong[`0.740 / 0.933 / 0.825`] (`2.59`, `TRUE`)],
    [#strong[9] (`208`)], [`Naive CCR7+ CD4_T`], [0.4265], [0.2512], [49.0%], [8 (`Naive CD8`)], [`S100A4`, `CCR7`, `HLA-DRA`], [`S100A4 < 1.69 AND HLA-DRA < 2.9`], [`0.530 / 0.976 / 0.687` (`0.19`)],
    [#strong[4] (`850`)], [`Memory S100A4+ CD4_T`], [0.2186], [0.0860], [99.9%], [8 (`CD8_T`)], [`S100A4`, `CD3D`, `NKG7`], [`HLA-DRA < 2.57 AND NKG7 < 2.57`], [`0.627 / 0.976 / 0.764` (`1.55`)],
  )
]


All ten clusters map 1-to-1 to canonical PBMC immune states with `5/5`-fold support (#strong[Figure 1]): discrete lineages (`Platelets` at `0.0%` transitional, `cliff = 18.00`, `PF4 >= 4.57` at `100%` precision; `FCGR3A+ Mono` at `1.4%`\; `NK_cell` at `3.8%`\; `DC_rare` at `5.9%`\; `B_cell` at `9.6%`, `cliff = 2.75`) separate sharply from the continuous T-cell activation gradient (`Naive CCR7+ CD4_T` vs.~`Memory S100A4+ CD4_T` at `49.0%–99.9%` transitional). Notice also why root `cliff_ratio` distinguishes single-gene switches (`PF4 >= 4.57`, `cliff = 18.00`) from conjunctive two-gene gates (`GNLY >= 2.29 AND CD3D < 2.23`, `F1 = 0.890`, root `cliff = 0.70`, #strong[Figure 1D]): `GNLY` is co-expressed across NK and cytotoxic `CD8_T` cells and therefore requires the negative second clause (`CD3D < 2.23`) to isolate NK cells. Contrastive Sibling TreeSHAP pinpoints the canonical lineage discriminators for every sister pair: #strong[`CD3D, TYROBP, GNLY`] (`NK vs Cytotoxic CD8_T`), #strong[`FCGR3A, LGALS2, LYZ`] (`FCGR3A+ vs CD14+ Mono`), #strong[`TYROBP, S100A8, HLA-DQA1`] (`CD14+ Mono vs DC`), and #strong[`S100A4, LGALS1, CCR7`] (`Memory vs Naive CD4_T`).

=== Worked Example: Anatomy of a `CLARIS` Run & Its Consensus Embedding
<worked-example-anatomy-of-a-claris-run-its-consensus-embedding>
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
fit$rules$rules                    # Induced IF-THEN gates, OOF precision/recall/F1, cliff_ratio
```

Unlike a standard single-pass UMAP plot of raw features, `fit$consensus$emb` embeds the #strong[inverse-prevalence MCA consensus matrix $Z$] in $ceil.l log_2\(D_(upright("ens"))\)ceil.r = 8 upright("D")$ space (Proposition 1). Projecting that consensus manifold to 2D (#strong[Figure 1A--B]) reveals both the discovered partition and its topological uncertainty structure: well-isolated islands (`C5 Platelets`, `C10 Dendritic`, `C1 FCGR3A+ Mono`, `C2 B Cells`, `C3 NK Cells`) exhibit near-unity LOO stability margins ($m_i > 0.65$) with zero or sparse rival bridges, whereas differentiating T-cell subpopulations (`C4 Memory CD4`, `C9 Naive CD4`, `C8 Naive CD8B+`) form a connected low-margin continuum ($m_i < 0.25$) linked by explicit `top_rival` transitions (#strong[Figure 1C]).


#figure(
  image("/figures/fig1_pbmc3k_run.png", width: 98%),
  caption: block(width: 97%, align(left)[
    #set text(font: "Helvetica Neue", size: 8.1pt, fill: rgb("#334155"), hyphenate: false)
    #set par(leading: 0.52em, justify: true)
    #strong[Figure 1:] Single-cell transcriptomics discovery walkthrough on 10x Genomics PBMC 3k (N = 2,638 cells, K = 10). (A) 2D UMAP view of the 8D MCA consensus embedding showing all ten discovered immune states and dashed top-rival lineage bridges. (B) Sample-level unsupervised leave-one-out (LOO) stability margin m\_i = s\_i - r\_i across the same embedding, separating high-confidence discrete immune islands from the low-margin T-cell activation bridge (m\_i \< 0.25). (C) Per-cluster median and IQR LOO margin paired with transitional cell percentage. (D) Contrastive two-gene clinical gate (GNLY \>= 2.29 AND CD3D \< 2.23, F1 = 0.890) isolating NK cells from GNLY+ Cytotoxic CD8 T rivals in native log-expression units.
  ])
)




== 3.3 Five Labeled Clinical & Multi-Omics Cohorts --- Default `Genie` Cutter
<five-labeled-clinical-multi-omics-cohorts-default-genie-cutter>
We evaluate nine fixed-$K$ methods under an identical, hyperparameter-frozen protocol across five distinct labeled biomedical modalities (`iter = 25`, `Total warnings: 0`)---spanning centroid (`PCA + K-Means`), agglomerative (`PCA + Ward.D2`, Ward, 1963), probabilistic model-based (`PCA + GMM / mclust`, Scrucca et al., 2023), direct MST (`Direct Genie`), graph-modularity (`PCA + SNN + Leiden`), and CLARIS (`UMAP`, `PaCMAP C++`, `Hybrid`) holding CLARIS's #strong[default MST cutter (`cutter = "genie"`)] fixed across all five cohorts (followed by a complete four-cutter ablation):

+ #strong[TCGA Pan-Cancer Bulk RNA-Seq] (Weinstein et al., 2013; UCI \#401): $N = 801 times 20\,531$ genes (top `2,000` unsupervised HVGs), $K = 5$ tumors (`BRCA, KIRC, LUAD, PRAD, COAD`).
+ #strong[Breast Cancer Wisconsin FNA Cytology] (Street et al., 1993; UCI \#17): $N = 569 times 30$ nuclear morphology features, $K = 2$ (`Benign = 357, Malignant = 212`).
+ #strong[Clinical Dermatology & Histopathology] (Güvenir et al., 1998; UCI \#33): $N = 366 times 34$ clinical + microscopic biopsy features (`8` real missing ages), $K = 6$ overlapping erythemato-squamous diseases including rare `5.5%` #emph[Pityriasis Rubra Pilaris] ($n = 20$).
+ #strong[Neuroscience Cortex Proteomics] (Higuera et al., 2015; UCI \#342): $N = 1\,080 times 77$ nuclear proteins with `1,396` real missing assays, $K = 8$ Down-syndrome / Memantine / learning cohorts.
+ #strong[Obstetric Cardiotocography Fetal Monitoring] (Ayres-de-Campos et al., 2000; UCI \#193): $N = 2\,126 times 21$ fetal heart-rate & uterine-contraction telemetry features, $K = 3$ severely imbalanced clinical states (`Normal 77.8%`, `Suspect 13.9%`, `Pathologic 8.3%`).

=== Per-Dataset Fixed-$K$ Performance (ARI / AMI / Macro-F1)
<per-dataset-fixed-k-performance-ari-ami-macro-f1>

#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.55fr, 0.98fr, 0.98fr, 0.98fr, 0.98fr, 1.06fr, 1.06fr, 1.06fr, 1.00fr, 1.00fr),
    align: (left,center,center,center,center,center,center,center,center,center,),
    table.header([Dataset (`N, D, K`)], [`PCA + KMeans`], [`PCA + Ward.D2`], [`PCA + mclust`], [`Direct Genie`], [`Leiden (res=1.0)`], [`Leiden (tuned-K)`], [`CLARIS (UMAP)`], [`CLARIS (PaCMAP)`], [`CLARIS (Hybrid)`],),
    
    [#strong[TCGA Pan-Cancer] (`801, 2000, 5`)], [`0.9869` / `0.9806` / `0.9949`], [`0.9925` / `0.9906` / `0.9979`], [`0.8268` / `0.8915` / `0.9502`], [`0.9963` / `0.9947` / `0.9990`], [`0.8878` / `0.9405` / `0.9812` (`K=6`)], [`0.8878` / `0.9405` / `0.9812` (`K=6`)], [#strong[`1.0000` / `1.0000` / `1.0000`]], [`0.9887` / `0.9853` / `0.9969`], [`0.9925` / `0.9906` / `0.9979`],
    [#strong[Dermatology] (`366, 34, 6`)], [`0.7054` / `0.8507` / `0.7428`], [`0.7561` / `0.8712` / `0.7625`], [`0.6776` / `0.7113` / `0.6743`], [`0.7412` / `0.8240` / `0.8484`], [`0.8275` / `0.8901` / `0.7772` (`K=5`)], [`0.8842` / `0.8901` / `0.9391`], [#strong[`0.9447` / `0.9446` / `0.9636`]], [`0.9407` / `0.9354` / `0.9604`], [`0.9407` / `0.9368` / `0.9605`],
    [#strong[Breast Cancer] (`569, 30, 2`)], [`0.6707` / `0.5540` / `0.9018`], [`0.5750` / `0.4562` / `0.8683`], [`0.2075` / `0.1300` / `0.7005`], [`0.4302` / `0.4302` / `0.7969`], [`0.2965` / `0.4132` / `0.6409` (`K=6`)], [`0.6950` / `0.5717` / `0.9112`], [#strong[`0.7682` / `0.6729` / `0.9354`]], [`0.6718` / `0.5485` / `0.9044`], [`0.6544` / `0.5296` / `0.8985`],
    [#strong[Mice Proteomics] (`1080, 77, 8`)], [`0.1312` / `0.2369` / `0.3165`], [`0.1664` / `0.2906` / `0.2954`], [`0.1203` / `0.2868` / `0.3636`], [#strong[`0.3114` / `0.5187`] / `0.4602`], [`0.2139` / `0.4060` / `0.4180` (`K=9`)], [`0.2468` / `0.4327` / `0.3982` (`K=9`)], [`0.2750` / `0.4509` / #strong[`0.4665`] (`MinF1=0.413`)], [`0.1850` / `0.3785` / `0.3455`], [`0.2149` / `0.3987` / `0.4325`],
    [#strong[Cardiotocography] (`2126, 21, 3`)], [#strong[`0.1716` / `0.2001` / `0.5701`]], [`0.1110` / `0.1554` / `0.5305`], [`0.0897` / `0.0997` / `0.4942`], [`0.0318` / `0.0104` / `0.3531`], [`0.0291` / `0.1472` / `0.4027` (`K=12`)], [`0.0092` / `0.0105` / `0.3304`], [`0.0591` / `0.0732` / `0.3845`], [`-0.0585` / `0.0476` / `0.3257`], [`0.0575` / `0.0916` / `0.3517`],
  )
]


=== Cross-Modality Aggregation: Mean Rank, Median (IQR), and Mean Gap-to-Best (Regret)
<cross-modality-aggregation-mean-rank-median-iqr-and-mean-gap-to-best-regret>
Across all 9 fixed-$K$ methods and 5 labeled biomedical cohorts (including the hard `Cardiotocography` cohort; Friedman $chi_(upright("ARI"))^2 = 14.53\,p = 0.0691$\; $chi_(upright("MacroF1"))^2 = 11.56\,p = 0.172$):


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.85fr, 1.02fr, 1.06fr, 0.86fr, 0.78fr, 0.84fr, 1.06fr, 0.86fr, 0.90fr, 0.84fr, 0.86fr, 0.84fr),
    align: (left,center,center,center,center,center,center,center,center,center,center,center,),
    table.header([Method], [#strong[ARI Mean Rank]], [#strong[ARI Median (IQR)]], [#strong[ARI Mean Regret]], [ARI Mean], [#strong[AMI Mean Rank]], [#strong[AMI Median (IQR)]], [#strong[AMI Mean Regret]], [#strong[Macro-F1 Mean Rank]], [#strong[Macro-F1 Median]], [#strong[Min-F1 Mean Rank]], [#strong[Min-F1 Median]],),
    
    [#strong[CLARIS (UMAP)]], [#strong[1.8] (`4/5` Top-2)], [#strong[0.7682] (0.670)], [#strong[0.0298]], [#strong[0.6094]], [#strong[2.2]], [#strong[0.6729] (0.494)], [#strong[0.0389]], [#strong[1.8]], [#strong[0.9354]], [#strong[3.8]], [#strong[0.9213]],
    [#strong[CLARIS (Hybrid)]], [4.0], [0.6544 (0.726)], [0.0672], [0.5720], [4.1], [0.5296 (0.538)], [0.0778], [4.1], [0.8985], [4.8], [0.8726],
    [Direct Genie (Z)], [4.6], [0.4302 (0.430)], [0.1370], [0.5022], [5.4], [0.5187 (0.394)], [0.1117], [4.4], [0.7969], [5.2], [0.7112],
    [PCA(30) + SNN + Leiden (`tuned-K`)], [4.9], [0.6950 (0.637)], [0.0946], [0.5446], [5.0], [0.5717 (0.457)], [0.0982], [5.3], [0.9112], [5.6], [0.8878],
    [PCA(30) + Ward.D2 (Z)], [4.9], [0.5750 (0.590)], [0.1190], [0.5202], [4.9], [0.4562 (0.581)], [0.1145], [5.5], [0.7625], [5.2], [0.8283],
    [CLARIS (PaCMAP C++)], [5.1], [0.6718 (0.756)], [0.0936], [0.5455], [5.0], [0.5485 (0.557)], [0.0882], [5.4], [0.9044], [4.8], [0.8806],
    [PCA(30) + K-Means (Z)], [5.4], [0.6707 (0.534)], [0.1060], [0.5332], [5.2], [0.5540 (0.614)], [0.1028], [5.4], [0.7428], [4.7], [0.8728],
    [PCA(30) + SNN + Leiden (`res=1.0`)], [6.5], [0.2965 (0.614)], [0.1882], [0.4510], [5.4], [0.4132 (0.484)], [0.1079], [6.1], [0.6409], [5.4], [0.7381],
    [PCA(30) + GMM / `mclust` (Fixed-$K$)], [7.8], [0.2075 (0.557)], [0.2548], [0.3844], [7.8], [0.2868 (0.581)], [0.2434], [7.0], [0.6743], [5.5], [0.5108],
  )
]


#strong[Why Rank, Median, and Regret Matter] (#strong[Figure 2]): Across all nine paradigms, `CLARIS (UMAP)` ranks #strong[\#1 across all four evaluation criteria] (`Mean Rank 1.8`, #strong[`3.2×` lower ARI regret (`0.0298` vs.~`0.0946`)] than resolution-tuned Leiden, #strong[`4.0×` lower than `Ward.D2` (`0.1190`)], and #strong[`8.6×` lower than `mclust` GMM (`0.2548`)]), with `CLARIS (Hybrid)` taking `#2` on ARI, AMI, and Macro-F1. `mclust` GMM ranks last (`#9/9`) on ARI, AMI, and Macro-F1 because heavy-tailed, non-Gaussian clinical manifolds (`Breast Cancer 0.2075`, `Mice 0.1203`) violate Gaussian component assumptions. Crucially, on Minority-F1, `PCA + K-Means` achieves the highest raw arithmetic mean (`0.7536` vs.~UMAP `0.7006`) solely due to the single `Cardiotocography` outlier (`0.5561` vs.~`0.1688`), even though K-Means trails `CLARIS (UMAP)` in `Mean Rank` (`4.7` vs.~`3.8`) and `Median` (`0.8728` vs.~`0.9213`)---directly illustrating why arithmetic averaging across heterogeneous biomedical cohorts misleads.


#figure(
  image("/figures/fig2_fixedk_benchmark.png", width: 98%),
  caption: block(width: 97%, align(left)[
    #set text(font: "Helvetica Neue", size: 8.1pt, fill: rgb("#334155"), hyphenate: false)
    #set par(leading: 0.52em, justify: true)
    #strong[Figure 2:] Cross-modality Fixed-K benchmark across nine clustering paradigms and five clinical/multi-omics cohorts. (A) Multi-criterion Mean Rank leaderboard across ARI, 1-to-1 Hungarian Macro-F1, and AMI annotated with cross-cohort Median ARI and Mean Regret. (B) Per-cohort ARI and (Macro-F1) performance matrix showing CLARIS's top ranking across cancer transcriptomics, dermatology histopathology, breast cytology, and cortex proteomics, alongside the orthogonal Cardiotocography fetal-monitoring boundary.
  ])
)


=== Fixed-$K$ Four-Cutter Ablation Across All 5 Cohorts (`Genie` vs.~`Lumbermark` vs.~`Stage1-HDBSCAN` vs.~`Stage1-Leiden`)
<fixed-k-four-cutter-ablation-across-all-5-cohorts-genie-vs.-lumbermark-vs.-stage1-hdbscan-vs.-stage1-leiden>
To verify there is no per-dataset cutter cherry-picking and test cutter modularity, we evaluated all four Stage-1 cutters identically across all five labeled cohorts (`iter = 25`):

- #strong[Default `Genie` wins Fixed-$K$ (`5/5` over `Lumbermark`)]: Under `UMAP`, `Genie` achieves #strong[Median ARI `0.7682`] (Mean `0.6094`, Median Macro-F1 `0.9354`) vs.~`Lumbermark` #strong[Median ARI `0.1869`] (Mean `0.4136`, Median Macro-F1 `0.3802`)---matching closely on crisp separated cohorts (`TCGA 0.9963` vs.~`1.0000`\; `Dermatology 0.9407` vs.~`0.9447`), but peeling peripheral outliers on overlapping clinical tables (`Breast Cancer -0.0107`, `Mice 0.1869`, `CTG -0.0450`\; `Hybrid + Lumbermark` Median ARI `0.0787`).
- #strong[Density- and modularity-based Stage-1 cutters (`HDBSCAN`, `Leiden`)]: Under Fixed-$K$, `Hybrid + Stage1-HDBSCAN` reaches #strong[`#2` overall (`Median ARI = 0.7020`, `Mean ARI = 0.5378`, `Median AMI = 0.6233`, `Median Macro-F1 = 0.9161`, `Median Min-F1 = 0.9000`)]---routing `16.5%` ambiguous points to MCA zero via Proposition 1---and `Hybrid + Stage1-Leiden` reaches `Median ARI = 0.6271` (`Median Macro-F1 = 0.8920`, `Dermatology 0.9343 / MinF1 = 1.000`). Both trail `UMAP + Genie` when true $K$ is known because $K$-agnostic Stage-1 cutters split `TCGA` into `6–12` sub-pockets (`0.8356` vs.~`1.0000`), whereas under #strong[blind unknown-$K$ discovery] (Section 3.5) that same adaptive granularity becomes a decisive advantage. Meanwhile, on sparse scRNA-seq (`PBMC 3k`, `0.72%` Platelets) or 20:1 imbalanced manifolds (`sipu/unbalance`, Appendix A.2) where `< 1%` true rare populations fall below `Genie`'s Gini floor, opt-in `Lumbermark` remains decisive (`Platelet F1 = 0.7742–0.8125` vs.~`0.0145`).



== 3.4 Clinical Interpretability, Unsupervised Triage AUROC & Negative Boundary Analysis
<clinical-interpretability-unsupervised-triage-auroc-negative-boundary-analysis>
=== Unsupervised Stability-Margin Triage AUROC (Computed Strictly Before Seeing Ground Truth)
<unsupervised-stability-margin-triage-auroc-computed-strictly-before-seeing-ground-truth>
In real discovery, researchers without ground-truth labels need to know #emph[which assignments to trust] and #emph[which borderline cases to flag for manual review]. CLARIS scores every observation with an unsupervised transition margin $m_i = s_i - r_i$ (Section 2.5) derived strictly from bootstrap co-association before any labels are inspected. To test whether low margins genuinely catch clustering errors, we adapt failure-prediction AUROC from uncertainty quantification (Hendrycks & Gimpel, 2017): after aligning predicted clusters to ground-truth classes via optimal 1-to-1 Hungarian matching, we measure how accurately ranking observations from #strong[lowest to highest margin] ($- m_i$) separates misclassified samples from correctly clustered ones. An AUROC of `1.0` means every mistake sits at the bottom of unsupervised stability (perfect error triage), `0.5` is random, and `< 0.5` signals that the unsupervised manifold is coherent along an axis orthogonal to the external clinical labels.


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.22fr, 1.36fr, 1.02fr, 1.05fr, 1.05fr, 0.95fr, 2.30fr),
    align: (left,left,center,center,center,center,left,),
    table.header([Biomedical Cohort], [Method], [Correct Mean Margin], [Misclassified Mean Margin], [Margin Ratio], [#strong[Triage AUROC]], [Cliff-Audited Rule Verdict],),
    
    [#strong[TCGA Pan-Cancer]], [`Hybrid` (`PaCMAP`)], [`0.8785` (`0.8740`)], [`0.4149` (`0.4050`)], [`2.12×` (`2.16×`)], [#strong[`0.9931`] (`0.9198`)], [5/5 `is_sharp_cliff = TRUE` (`cliff = 3.89–18.00`)],
    [#strong[Dermatology]], [`PaCMAP` (`Hybrid` / `UMAP`)], [`0.6062` (`0.6234` / `0.5669`)], [`0.1716` (`0.2303` / `0.1273`)], [`3.53×` (`2.71×` / #strong[`4.45×`])], [#strong[`0.9612`] (`0.9451` / `0.9334`)], [4 crisp `TRUE` (`6.25–12.68`), overlapping pair lowest (`1.85–2.95`)],
    [#strong[Breast Cancer]], [`Hybrid` (`PaCMAP` / `UMAP`)], [`0.5713` (`0.6692` / `0.5852`)], [`-0.1327` (`0.2960` / `0.2080`)], [#emph[\(neg. err)] (`2.26×` / `2.81×`)], [#strong[`0.9256`] (`0.9152` / `0.8653`)], [`concave_points_worst >= 0.11 AND radius_worst >= 14.2` (`F1 = 0.953`, `5/5` folds)],
    [#strong[Mice Proteomics]], [`UMAP` (`Hybrid`)], [`0.3439` (`0.3694`)], [`0.2080` (`0.2561`)], [`1.65×` (`1.44×`)], [`0.6783` (`0.6477`)], [3/8 `TRUE` (`2.18–5.89`), 5/8 overlapping `FALSE`],
    [#strong[Cardiotocography] #emph[\(negative)]], [`UMAP` (`Hybrid`)], [`0.2948` (`0.1801`)], [`0.3945` (`0.2829`)], [`0.75×` (`0.64×`)], [`0.3367` (`0.2597`)], [`Normal` & `Pathologic` rules `FALSE` (`cliff = 0.65–0.78`)],
  )
]


Four domain-specific scientific findings emerge across the five cohorts:

+ #strong[Dermatology Histopathology (Diagnostic Biopsy Gates & Automated Preprocessing Verification)]: All three CLARIS variants sweep `#1–#3` (`UMAP`: `96.72%` accuracy, `ARI = 0.9447`, `100%` recovery of rare `5.5%` #emph[Pityriasis Rubra Pilaris]). CLARIS induces four `100%`-precision, `5/5`-fold cliff-verified biopsy rules: #emph[Lichen Planus] (`band_like_infiltrate >= 2 AND vacuolisation_basal_layer >= 1`, `F1 = 0.993, cliff = 8.72`), #emph[Chronic Dermatitis] (`fibrosis_papillary_dermis >= 1 AND band_like_infiltrate < 1`, `F1 = 0.990, cliff = 12.68`), #emph[Pityriasis Rubra Pilaris] (`perifollicular_parakeratosis >= 1 AND itching < 2`, `F1 = 0.974, cliff = 6.25`), and #emph[Psoriasis] (`thinning_suprapapillary_epidermis >= 1 AND clubbing_rete_ridges >= 1`, `F1 = 0.968, cliff = 9.66`). Simultaneously, it flags the clinically recognized differential-diagnosis pair (#emph[Seborrheic Dermatitis] vs.~#emph[Pityriasis Rosea]) with the lowest stability margins (`0.238 / 0.251`, `49.2% / 36.7%` transitional) and mutual `top_rival`, while Contrastive Sibling TreeSHAP isolates `PNL_infiltrate`, `koebner_phenomenon`, and `eosinophils_infiltrate`. Furthermore, during initial development when the homogeneous-span guard checked the 95th percentile rather than the maximum of column spans (Section 2.1), TreeSHAP immediately revealed that `age` dominated 4/6 clusters---demonstrating explainability as an active safeguard against preprocessing defects.
+ #strong[TCGA Pan-Cancer & Breast Cancer Cytology]: On TCGA, `CLARIS (UMAP)` recovers all `801/801` tumors (`ARI = 1.0000`, `cliff = 3.89–18.00`, `F1 = 0.982–0.997`), while on `Hybrid` (`799/801`) the two misclassified tumors rank at the bottom of unsupervised stability (#strong[`Triage AUROC = 0.9931`]). On Breast Cancer, `UMAP` ranks `#1` (`93.85%`, `ARI = 0.7682`) and induces clinically transparent cytology rules (`concave_points_worst >= 0.11 AND radius_worst >= 14.2`, `Prec = 0.953, F1 = 0.953`\; Benign `Prec = 0.993, F1 = 0.940`), with unsupervised stability flagging misclassified biopsies at #strong[`Triage AUROC = 0.8653–0.9256`] (`Hybrid` misclassified biopsies carry #emph[negative] mean margin `-0.1327` vs.~`+0.5713` for correct biopsies).
+ #strong[Neuroscience Proteomics with 1,396 Missing Assays]: `CLARIS (UMAP)` achieves `#1` Macro-F1 (`0.4665`) and `#1` Minority-F1 (`0.4128` vs.~tuned Leiden `0.2848`) across all nine methods (`Triage AUROC = 0.6783`), while Global & Contrastive TreeSHAP rediscover canonical Down-syndrome trisomy and synaptic-plasticity proteins reported by Higuera et al.~(`SOD1_N`, `DYRK1A_N`, `DSCR1_N`, `BRAF_N`, `pPKCG_N`, `CaNA_N`, `Tau_N`, `pERK_N`, `Ubiquitin_N`, `AcetylH3K9_N`).
+ #strong[Honest Negative Boundary on Cardiotocography]: All manifold/graph algorithms (`Leiden tuned-K = 0.0092`, `Direct Genie = 0.0318`, `CLARIS UMAP = 0.0591`) score low against the 3 clinician-graded risk states (`Normal / Suspect / Pathologic`). TreeSHAP and rule induction reveal #emph[why] immediately: unsupervised manifold density separates physiological fetal movement (`fetal_movement >= 0.0045`, stability `0.853`)---an axis orthogonal to obstetric severity grading. Crucially, `Triage AUROC = 0.337` (#strong[Figure 3C]) confirms an essential scientific boundary: #strong[bootstrap stability quantifies geometric cluster coherence, not alignment with an external clinical label axis], while `audit_rule_cliff` (#strong[Figure 3D]) simultaneously warns that the `Normal` and `Pathologic` splits are not sharp cliffs (`cliff_ratio = 0.65–0.78`).


#figure(
  image("/figures/fig3_clinical_triage.png", width: 98%),
  caption: block(width: 97%, align(left)[
    #set text(font: "Helvetica Neue", size: 8.1pt, fill: rgb("#334155"), hyphenate: false)
    #set par(leading: 0.52em, justify: true)
    #strong[Figure 3:] Clinical biopsy consensus manifold, unsupervised error triage, and cliff-audited diagnostic switches. (A) Clinical Dermatology consensus embedding (N = 366, K = 6): four cliff-verified dermatoses form isolated pure islands, while all misclassified biopsies (black-rimmed triangles) sit along the Seborrheic Dermatitis \<-\> Pityriasis Rosea differential-diagnosis bridge. (B) Sample-level LOO stability margins flag those borderline biopsies strictly before inspecting ground truth. (C) Patient-level unsupervised LOO margin distributions for correctly clustered vs.~misclassified observations across aligned clinical cohorts vs.~the orthogonal Cardiotocography cohort. (D) Empirical cluster-rate jump across stratified boundary bands straddling threshold t\*, contrasting sharp diagnostic switches (is\_sharp\_cliff = TRUE) against smooth non-cliff continuums.
  ])
)




== 3.5 Blind Unknown-$K$ Discovery: Stability-Weighted Silhouette (`SWS`) Auto-$K$
<blind-unknown-k-discovery-stability-weighted-silhouette-sws-auto-k>
To evaluate realistic discovery where true $K$ is unknown, we supply every CLARIS Auto-$K$ run a single fixed, dataset-agnostic ceiling `k_max = 12` (`iter = 20`, `estimate_k = TRUE`, zero access to true $K$) and benchmark against three canonical unknown-$K$ paradigms---graph modularity (#strong[`PCA(30) + SNN + Leiden (res = 1.0)`], re-run under the Auto-$K$ benchmark RNG stream, yielding identical $K$ on all five cohorts and a `0.005` stochastic Leiden shift on `Cardiotocography`), probabilistic model-based clustering (#strong[`PCA(30) + GMM / mclust (BIC, G = 2..12)`]), and density-based clustering (#strong[`PCA(30) + HDBSCAN (minPts = 10)`])---as well as CLARIS's opt-in Stage-1 #strong[`HDBSCAN`] and #strong[`Leiden`] cutters. Each dataset cell reports #strong[`K_pred / ARI / Macro-F1`] (with bold highlighting exact $K$ recovery or the best score per row):


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.42fr, 1.04fr, 1.04fr, 1.14fr, 1.10fr, 1.10fr, 1.16fr, 1.10fr),
    align: (left,center,center,center,center,center,center,center,),
    table.header([Dataset (`True K`)], [`Leiden (res=1.0)`], [`mclust (BIC)`], [`HDBSCAN (minPts=10)`], [#strong[SWS (`UMAP+OOF`, Genie)]], [#strong[SWS (`Hybrid+OOF`, Genie)]], [#strong[SWS (`Hybrid + Stage1-HDBSCAN`)]], [#strong[SWS (`Hybrid + Stage1-Leiden`)]],),
    
    [#strong[TCGA Pan-Cancer] (`5`)], [`6` / `0.8878` / `0.9812`], [`9` / `0.7156` / `0.7839`], [#strong[`5`] / `0.9760` / `0.9882`], [`7` / `0.8384` / `0.9327`], [#strong[`5`] / `0.8554` / `0.9326`], [#strong[`5` / `0.9925` / `0.9979`]], [#strong[`5`] / `0.8356` / `0.9535`],
    [#strong[Dermatology] (`6`)], [`5` / `0.8275` / `0.7772`], [`7` / `0.7374` / #strong[`0.8149`]], [`3` / `0.2400` / `0.4530`], [`5` / `0.8629` / `0.7837`], [`5` / `0.8413` / `0.7780`], [`4` / `0.8150` / `0.5883`], [#strong[`5` / `0.8638`] / `0.7833`],
    [#strong[Breast Cancer] (`2`)], [`6` / `0.2965` / `0.6409`], [`5` / `0.1094` / `0.5282`], [`0` / `0.0000` / `0.3855` #emph[\(100% noise)]], [#strong[`2`] / `0.7483` / `0.9264`], [#strong[`2`] / `0.7239` / `0.9187`], [#strong[`2` / `0.7732` / `0.9345`]], [`4` / `0.5240` / `0.8053`],
    [#strong[Mice Proteomics] (`8`)], [`9` / `0.2139` / #strong[`0.4180`]], [`9` / `0.1358` / `0.3798`], [`2` / `0.0128` / `0.0908`], [`4` / `0.2032` / `0.2227`], [`5` / `0.1814` / `0.2933`], [`7` / #strong[`0.2462`] / `0.4040`], [#strong[`8`] / `0.2383` / `0.3850`],
    [#strong[Cardiotocography] (`3`)], [`12` / `0.0344` / `0.4151`], [`12` / `0.0507` / `0.3658`], [#strong[`3` / `0.1596`] / `0.4067`], [`5` / `-0.0036` / #strong[`0.4303`]], [`2` / `0.1324` / `0.3931`], [#strong[`3`] / `0.0536` / `0.3747`], [#strong[`3`] / `0.0682` / `0.3823`],
    [#strong[Exact $K$ / Mean $\|Delta K\|$]], [`0/5` / `3.20`], [`0/5` / `3.60`], [`2/5` / `2.20`], [`1/5` / `1.80`], [`2/5` / `1.00`], [#strong[`3/5` / `0.60`]], [#strong[`3/5` / `0.60`]],
    [#strong[Med ARI / Med AMI]], [`0.2965` / `0.4132`], [`0.1358` / `0.3181`], [`0.1596` / `0.0957`], [`0.7483` / `0.6540`], [`0.7239` / `0.6227`], [#strong[`0.7732` / `0.6785`]], [`0.5240` / `0.5044`],
    [#strong[Med MF1 / Mean ARI]], [`0.6409` / `0.4520`], [`0.5282` / `0.3498`], [`0.4067` / `0.2777`], [#strong[`0.7837`] / `0.5298`], [`0.7780` / `0.5469`], [`0.5883` / #strong[`0.5761`]], [`0.7833` / `0.5060`],
  )
]


#strong[Takeaways]:

- #strong[Outperforming all three classical unknown-$K$ paradigms (`Leiden`, `mclust` BIC, standalone `HDBSCAN`)]: `mclust` BIC systematically over-splits non-Gaussian biological modes (`0/5` exact $K$, `Mean |ΔK| = 3.60`, `Med ARI = 0.1358`), standalone `PCA + HDBSCAN` excels on well-separated bulk RNA-seq (`TCGA 5/5, ARI = 0.9760`) but collapses on overlapping 30D clinical manifolds (`Breast Cancer K = 0` with `100%` noise, `Mice K = 2/8, ARI = 0.0128`), and `Leiden (res = 1.0)` over-fragments (`0/5` exact $K$, `Mean |ΔK| = 3.20`, `Med ARI = 0.2965`). By contrast, default #strong[`SWS Auto-K (Hybrid + OOF, Genie)`] cuts `Mean |ΔK|` to #strong[`1.00`] (`Exact K = 2/5`, `Med ARI = 0.7239`, `Mean ARI = 0.5469`), and #strong[`SWS Auto-K (UMAP + OOF, Genie)`] achieves #strong[`Med Macro-F1 = 0.7837`] and `Med ARI = 0.7483`.
- #strong[Boundary-denoising synergy of `Stage1-HDBSCAN` + Proposition 1 + `SWS` Auto-$K$]: Moving HDBSCAN from raw 30D PCA #emph[inside] CLARIS's $d$-dimensional manifold replicates converts its noise assignments from a failure mode into an automatic boundary denoiser (`~16.4%` ambiguous bridge points mapped to MCA zero via Proposition 1). #strong[`Hybrid + Stage1-HDBSCAN`] achieves #strong[`Exact K = 3/5`] (`TCGA 5/5` at #strong[`0.9925` ARI / `0.9979` MF1], `Breast Cancer 2/2` at #strong[`0.7732` ARI / `0.9345` MF1], `CTG 3/3`), #strong[`Mean |ΔK| = 0.60`] (`5.3×` lower than `Leiden`, `6.0×` lower than `mclust`), #strong[`Med ARI = 0.7732`], #strong[`Med AMI = 0.6785`], and #strong[`Mean ARI = 0.5761`] (`+0.298` over standalone HDBSCAN).
- #strong[Linear-time Stage-1 graph-modularity option (`Stage1-Leiden`)]: #strong[`Hybrid + Stage1-Leiden`] matches #strong[`Exact K = 3/5`] and #strong[`Mean |ΔK| = 0.60`]---recovering #strong[exact `K = 8/8` on Mice Proteomics] (`0.2383` ARI, `0.4307` AMI) and #strong[`K = 5/6` on Dermatology] (`0.8638` ARI, `MinF1 = 1.000`, `Med MF1 = 0.7833`)---while retaining strict $O\(N dot.op k_(upright("nn"))\)$ time and RAM scaling for datasets beyond `dbscan::hdbscan`'s $O\(N^2\)$ Prim MST regime.
- #strong[Value of `oof_refine` and `Lumbermark` Auto-$K$ ablation]: Removing `oof_refine` from `Hybrid (Genie)` degrades `Mean |ΔK|` from `1.00` to `2.40` and `Med ARI` from `0.7239` to `0.2116` (`Breast Cancer` $K : 8 arrow.r 2$, `Exact K = 1/5`, `Mean ARI = 0.4056`). Similarly, repeating blind `SWS + OOF` with `cutter = "lumbermark"` rescues `Lumbermark` from Fixed-$K$ outlier peeling---lifting `Hybrid + Lumbermark` from Fixed-$K$ `Med ARI 0.0787` to #strong[`0.6164`] (`Exact K = 1/5`, `Mean |ΔK| = 1.60`, `Med MF1 = 0.7813`, `Mean ARI = 0.5291`, still beating `Leiden res = 1.0`, `mclust`, and standalone `HDBSCAN`\; #strong[Figure 4B]), while confirming `Genie`, `Stage1-HDBSCAN`, and `Stage1-Leiden` lead under Auto-$K$ on dense clinical tables.


#figure(
  image("/figures/fig4_sws_autok.png", width: 98%),
  caption: block(width: 97%, align(left)[
    #set text(font: "Helvetica Neue", size: 8.1pt, fill: rgb("#334155"), hyphenate: false)
    #set par(leading: 0.52em, justify: true)
    #strong[Figure 4:] Parameter-free Stability-Weighted Silhouette (SWS) Auto-K decomposition and blind biomedical discovery frontier. (A) Empirical SWS(K) curves (k\_max = 12) on TCGA Pan-Cancer (K\* = 5) and Breast Cancer FNA Cytology (K\* = 2), showing how normalized LOO margin collapses as soon as K \> K\* slices inside a coherent mode so SWS(K) peaks cleanly at K\* without penalty hyperparameters. (B) Cross-modality cluster-count error (Mean |Delta K|) vs.~Median ARI across five biomedical cohorts, showing CLARIS's SWS Auto-K methods dominating the top-left Pareto-optimal discovery zone over untuned Leiden, mclust BIC, and standalone HDBSCAN.
  ])
)




= 4. Discussion, Broader Feasibility & Limitations
<discussion-broader-feasibility-limitations>
== 4.1 Role as an Aid to Quantitative Biological & Clinical Research
<role-as-an-aid-to-quantitative-biological-clinical-research>
CLARIS is designed as an #strong[end-to-end hypothesis-generation and falsification pipeline]:

- #strong[Zero-Python accessibility in R]: Native C++17 PaCMAP and inductive manifold indexing alongside `uwot`, `rnndescent`, `RSpectra`, `deadwood`, and `xgboost` integrate directly with `Seurat` (`claris_seurat()`) and `SingleCellExperiment` (`claris_sce()`), plus interactive offline HTML exploration (`claris_report()`).
- #strong[Built-in falsifiability and clinical triage]: Combining `SWS Auto-K`, `compute_cluster_stability` (`Triage AUROC = 0.865–0.993` on aligned cohorts), `oof_refine`, and `audit_rule_cliff` warns researchers against over-clustering, separates discrete lineages from continuous transitions, and flags non-cliff splits (`Cardiotocography`, overlapping dermatoses).
- #strong[Actionable experimental panels]: Contrastive Sibling TreeSHAP and depth-2 cliff-audited gates translate high-dimensional manifolds into testable 1--2 feature wet-lab or pathology rules (`PF4 >= 4.57`, `GNLY >= 2.29 AND CD3D < 2.23`, `band_like_infiltrate >= 2 AND vacuolisation_basal_layer >= 1`).

== 4.2 Broader Cross-Domain Feasibility
<broader-cross-domain-feasibility>
Although motivated by biological discovery, the $O\(N dot.op B dot.op c\)$ consensus scaling (Appendix A.1: $31.29 upright(" GiB")$ at $N = 20 upright("M")$ vs.~$approx 3.2 upright(" PB")$ for $N times N$ matrices), exact 1D Fisher categorical subset splits, and cliff-audited rule induction make CLARIS directly feasible in non-biological domains requiring interpretable rare-regime discovery---including #strong[industrial and aerospace telemetry fault diagnosis] (Appendix A.4), #strong[automated rule discovery for anomaly and fraud/risk detection], #strong[large-scale behavioral segmentation], and #strong[astronomical or materials catalog discovery].

== 4.3 Limitations & Practical Guidance
<limitations-practical-guidance>
+ #strong[Compute trade-off & large-scale tractability]: Running `iter = 20–25` stochastic manifold embeddings is slower than a single `PCA + SNN + Leiden` pass (`7–14s` vs.~`0.1–0.3s` on $N approx 1\,000$). For rapid interactive exploration when resolution tuning is acceptable, `PCA + SNN + Leiden` remains faster; CLARIS shines when reproducibility, Auto-$K$, uncertainty triage, and biomarker rules justify seconds of compute. Crucially, unlike classical $O\(N^2\)$ consensus or pairwise-dissimilarity pipelines that confine researchers to studying a few hundred or a few thousand observations at a time, CLARIS's $O\(N dot.op B dot.op c\)$ linear-memory consensus encoding---paired with $O\(N log N\)$ Dual-Tree MSTs (or $O\(N dot.op k_(upright("nn"))\)$ Stage-1 Leiden) and inductive `predict()` projection---makes it practical to analyze large cohorts of tens of thousands to multi-million rows directly (`60,000`-row MNIST in `0.09 GiB` consensus RAM; `31.29 GiB` at $N = 20 upright("M")$, Appendix A.1).
+ #strong[Geometric vs.~external-label alignment]: As `Cardiotocography` demonstrates, unsupervised clustering recovers #emph[intrinsic geometric modes], which may be orthogonal to an external clinical risk grading. In such settings, high bootstrap stability reflects geometric coherence rather than label accuracy; checking induced TreeSHAP drivers and `is_sharp_cliff` flags immediately exposes the mismatch.
+ #strong[Mode, embedder & cutter selection]: Use `CLARIS-Flat` (`recurse = FALSE`, `UMAP`, `cutter = "genie"`) as the strong default for fixed-$K$ discovery across dense clinical/omics tables (`#1` across all 9 methods: ARI `Mean Rank 1.8`, AMI `2.2`, Macro-F1 `1.8`, Min-F1 `3.8`); use `CLARIS (Hybrid)` with #strong[`cutter = "hdbscan"`] (for $N lt.eq 10\,000$\; `Exact K = 3/5`, `Mean |ΔK| = 0.60`, `Med ARI = 0.7732`) or #strong[$O\(N dot.op k_(upright("nn"))\)$ `cutter = "leiden"`] (or default `"genie"`) for blind `SWS Auto-K`\; use sparse `Hybrid` with `cutter = "leiden", consensus_cutter = "lumbermark"` (`Mean F1 = 0.7342–0.7497`, `Platelets = 0.77–0.81`, `FCGR3A = 0.79–0.81`) or `PaCMAP + cutter = "lumbermark"` (`Rare F1 = 0.7901`) for `< 1%` rare populations (`PBMC 3k`); enable #strong[`CLARIS-Zoom` (`recurse = TRUE`)] when hierarchical nesting, extreme 20:1 density imbalance (`sipu/unbalance`), or heavy global nuisance variance (`Nested_Micro`) masks fine sub-structure (Appendix A.5); and use pure-C++ `PaCMAP` when smooth interlocking topology dominates (`fcps/chainlink`, Appendix A.3).



= 5. Software & Data Availability
<software-data-availability>
`claris v0.3.0` is archived on Zenodo (#link("https://doi.org/10.5281/zenodo.25393516")[10.5281/zenodo.25393516]) and openly available as an installable zero-Python R/C++17 package at https:/\/github.com/tanopereira/claris (and via R-universe at https:/\/tanopereira.r-universe.dev), together with deterministic scripts reproducing every biomedical cohort evaluation (Section 3) and scalability/geometric benchmark (Appendix A). All benchmark datasets evaluated in this work are publicly accessible from 10x Genomics, the UCI Machine Learning Repository, `palmerpenguins`, `mlbench`, and the `clustering-data-v1` benchmark archive (Gagolewski, 2022).



= References <references>
#block[
  #set text(size: 8.6pt)
  #set list(marker: none, body-indent: 0pt, spacing: 0.58em)
  #show list.item: it => par(hanging-indent: 1.4em, leading: 0.50em)[#it.body]
- 10x Genomics (2016). #emph[3k PBMCs from a Healthy Donor]. Public single-cell transcriptomics dataset.
- Ayres-de-Campos, D., Bernardes, J., Garrido, A., Marques-de-Sá, J., & Pereira-Leite, L. (2000). #emph[SisPorto 2.0: a program for automated analysis of cardiotocograms]. Journal of Maternal-Fetal Medicine, 9(5), 311--318 (UCI \#193).
- Campello, R. J. G. B., Moulavi, D., & Sander, J. (2013). #emph[Density-based clustering based on hierarchical density estimates]. In #emph[PAKDD 2013], Lecture Notes in Computer Science, 7819, 160--172.
- Chen, T., & Guestrin, C. (2016). #emph[XGBoost: A scalable tree boosting system]. In #emph[Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining] (pp.~785--794).
- Coifman, R. R., & Lafon, S. (2006). #emph[Diffusion maps]. Applied and Computational Harmonic Analysis, 21(1), 5--30.
- Demšar, J. (2006). #emph[Statistical comparisons of classifiers over multiple data sets]. Journal of Machine Learning Research, 7, 1--30.
- Dong, W., Moses, C., & Li, K. (2011). #emph[Efficient k-nearest neighbor graph construction for generic similarity measures]. In #emph[Proceedings of the 20th International Conference on World Wide Web (WWW)] (pp.~577--586).
- Fisher, W. D. (1958). #emph[On grouping for maximum homogeneity]. Journal of the American Statistical Association, 53(284), 789--798.
- Fred, A. L. N., & Jain, A. K. (2005). #emph[Combining multiple clusterings using evidence accumulation]. IEEE Transactions on Pattern Analysis and Machine Intelligence, 27(6), 835--850.
- Gagolewski, M. (2021). #emph[genieclust: Fast and robust hierarchical clustering]. SoftwareX, 15, 100722.
- Gagolewski, M. (2022). #emph[A framework for benchmarking clustering algorithms]. SoftwareX, 20, 101270 (`clustering-data-v1` v1.2.0).
- Gagolewski, M. (2026a). #emph[lumbermark: Resistant Clustering via Chopping Up Mutual Reachability Minimum Spanning Trees]. R package version 0.9.1. `doi:10.32614/CRAN.package.lumbermark`.
- Gagolewski, M. (2026b). #emph[deadwood: Outlier Detection via Pruning Mutual Reachability Minimum Spanning Trees]. R package version 0.9.2. `doi:10.32614/CRAN.package.deadwood`.
- Guo, C., Pleiss, G., Sun, Y., & Weinberger, K. Q. (2017). #emph[On calibration of modern neural networks]. In #emph[Proceedings of the 34th International Conference on Machine Learning (ICML)], PMLR 70, 1321--1330.
- Güvenir, H. A., Demiröz, G., & İlter, N. (1998). #emph[Learning differential diagnosis of erythemato-squamous diseases using voting feature intervals]. Artificial Intelligence in Medicine, 13(3), 147--165 (UCI \#33).
- Hahsler, M., Piekenbrock, M., & Doran, D. (2019). #emph[dbscan: Fast density-based clustering with R]. Journal of Statistical Software, 91(1), 1--30. `doi:10.18637/jss.v091.i01`.
- Heidarian, A., & Dinneen, M. J. (2016). #emph[A hybrid geometric approach for measuring similarity level among documents and document clustering]. In #emph[IEEE Second International Conference on Big Data Computing Service and Applications (BigDataService)] (pp.~142--151).
- Hendrycks, D., & Gimpel, K. (2017). #emph[A baseline for detecting misclassified and out-of-distribution examples in neural networks]. In #emph[International Conference on Learning Representations (ICLR)].
- Higuera, C., Gardiner, K. J., & Cios, K. J. (2015). #emph[Self-organizing feature maps identify proteins critical to learning in a mouse model of Down syndrome]. PLOS ONE, 10(6), e0129126 (UCI \#342).
- Horst, A. M., Hill, A. P., & Gorman, K. B. (2020). #emph[palmerpenguins: Palmer Archipelago (Antarctica) penguin data]. R package. `doi:10.5281/zenodo.3960218`.
- Hubert, L., & Arabie, P. (1985). #emph[Comparing partitions]. Journal of Classification, 2(1), 193--218.
- Kuhn, H. W. (1955). #emph[The Hungarian method for the assignment problem]. Naval Research Logistics Quarterly, 2(1--2), 83--97.
- Lundberg, S. M., et al.~(2020). #emph[From local explanations to global understanding with explainable AI for trees]. Nature Machine Intelligence, 2(1), 56--67.
- McInnes, L., Healy, J., & Melville, J. (2018). #emph[UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction]. arXiv:1802.03426.
- Monti, S., Tamayo, P., Mesirov, J., & Golub, T. (2003). #emph[Consensus clustering: A resampling-based method for class discovery and visualization of gene expression microarray data]. Machine Learning, 52(1--2), 91--118.
- Moon, K. R., et al.~(2019). #emph[Visualizing structure and transitions in high-dimensional biological data]. Nature Biotechnology, 37(12), 1482--1492.
- Rousseeuw, P. J. (1987). #emph[Silhouettes: a graphical aid to the interpretation and validation of cluster analysis]. Journal of Computational and Applied Mathematics, 20, 53--65.
- Satija, R., Farrell, J. A., Gennert, D., Schier, A. F., & Regev, A. (2015). #emph[Spatial reconstruction of single-cell gene expression data]. Nature Biotechnology, 33(5), 495--502.
- Scrucca, L., Fraley, C., Murphy, T. B., & Raftery, A. E. (2023). #emph[Model-Based Clustering, Classification, and Density Estimation Using mclust in R]. Chapman and Hall/CRC. `doi:10.1201/9781003277965`.
- Street, W. N., Wolberg, W. H., & Mangasarian, O. L. (1993). #emph[Nuclear feature extraction for breast tumor diagnosis]. IS&T/SPIE Electronic Imaging, 1905, 861--870 (UCI \#17).
- Traag, V. A., Waltman, L., & van Eck, N. J. (2019). #emph[From Louvain to Leiden: guaranteeing well-connected communities]. Scientific Reports, 9, 5233.
- Vinh, N. X., Epps, J., & Bailey, J. (2010). #emph[Information theoretic measures for clusterings comparison: Variants, properties, normalization and correction for chance]. Journal of Machine Learning Research, 11, 2837--2854.
- Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). #emph[Understanding how dimension reduction tools work: An empirical approach to deciphering t-SNE, UMAP, TriMap, and PaCMAP for data visualization]. Journal of Machine Learning Research, 22(201), 1--73.
- Ward, J. H., Jr.~(1963). #emph[Hierarchical grouping to optimize an objective function]. Journal of the American Statistical Association, 58(301), 236--244.
- Weinstein, J. N., et al.~(2013). #emph[The Cancer Genome Atlas Pan-Cancer analysis project]. Nature Genetics, 45(10), 1113--1120 (UCI \#401).
- Wolf, F. A., Angerer, P., & Theis, F. J. (2018). #emph[SCANPY: large-scale single-cell gene expression data analysis]. Genome Biology, 19, 15.
- Zelnik-Manor, L., & Perona, P. (2004). #emph[Self-tuning spectral clustering]. Advances in Neural Information Processing Systems, 17, 1601--1608.




]
#pagebreak(weak: true)
= Appendix A: General Scalability, Non-Biological & Synthetic Stress Benchmarks
<appendix-a-general-scalability-non-biological-synthetic-stress-benchmarks>
#block(fill: rgb("#F8FAFC"), stroke: (left: 2.5pt + rgb("#2563EB"), rest: 0.5pt + rgb("#E2E8F0")), inset: 9pt, radius: 3pt, width: 100%)[
  #set text(size: 8.8pt, fill: rgb("#334155"))

#strong[Wall-Clock Timing Note
]: Runtimes (`Time (s)*`) across Appendices A.1--A.4 were collected under `claris v0.3.0` while concurrent heavy background processes were active on the host machine; thread-pool contention disproportionately slows multi-threaded manifold runs, so timings should be treated as indicative rather than dedicated-hardware measurements.
]

== A.1 Full 60,000-Row MNIST (Fixed-$K$ & `SWS` Auto-$K$) and $60 upright("K") arrow.r 20 upright("M")$ Memory Scaling
<a.1-full-60000-row-mnist-fixed-k-sws-auto-k-and-60textk-to-20textm-memory-scaling>
To test high-dimensional manifold accuracy and linear memory scaling, we evaluate all #strong[60,000 training images] from Gagolewski's `mnist/digits70k` (`v1.2.0`, `D = 651` active pixels, `K = 10`, `Total warnings: 0`, exact 1-to-1 bipartite matching accuracy):


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.25fr, 1.55fr, 1.85fr, 0.90fr),
    align: (left,center,center,center,),
    table.header([Scale (N)], [Dense N × N float64 Dissimilarity], [CLARIS N × 20 + N × 200 (`iter = 20, K = 10`)], [Reduction Factor],),
    
    [N = 60,000 (MNIST-60K)], [26.82 GiB], [#strong[0.09 GiB]], [≈ 298×],
    [N = 20,000,000], [2,980,232 GiB (≈ 3.2 PB)], [#strong[31.29 GiB]], [≈ 95,245×],
  )
]


=== Fixed-$K$ (`K = 10` Supplied)
<fixed-k-k-10-supplied>

#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (2.35fr, 0.78fr, 0.85fr, 0.85fr, 1.02fr, 0.92fr, 0.82fr),
    align: (left,center,center,center,center,center,center,),
    table.header([Method], [`K_pred`], [ARI], [NMI], [1-to-1 Accuracy], [Minority F1], [Time (s)\*],),
    
    [#strong[CLARIS-Flat (One-Hot `tsss`, `iter=20`)]], [#strong[10]], [#strong[0.9243]], [#strong[0.9121]], [#strong[96.50%]], [0.9613], [180.33],
    [PCA(50) + SNN + Leiden (Raw `/255`, `tuned-K`)], [10], [0.9187], [0.9055], [96.22%], [0.9571], [35.06],
    [PCA(50) + SNN + Leiden (Raw `/255`, `res=1.0`)], [12], [0.8503], [0.8713], [86.07%], [0.9566], [7.01],
    [#strong[CLARIS-Flat (MCA + OOF, `iter=20`)]], [#strong[10]], [0.8498], [0.8632], [92.74%], [#strong[0.9620]], [190.59],
    [PCA(50) + SNN + Leiden (Z-Scaled, `tuned-K`)], [11], [0.8212], [0.8314], [89.12%], [0.8936], [34.36],
    [CLARIS-Flat (MCA, `no-OOF`, `iter=20`)], [10], [0.7926], [0.8503], [83.96%], [#strong[0.9623]], [180.24],
    [PCA(50) + K-Means (Raw `/255`)], [10], [0.3605], [0.4900], [51.32%], [0.2767], [36.04],
    [PCA(50) + K-Means (Z-Scaled)], [10], [0.3228], [0.4330], [50.02%], [0.4000], [39.41],
    [PCA(50) + Direct Genie (Raw `/255`)], [10], [0.3005], [0.6417], [49.95%], [0.5830], [14.28],
  )
]


=== Unknown-$K$ (`SWS` Auto-$K$, `K = 10` Not Supplied)
<unknown-k-sws-auto-k-k-10-not-supplied>

#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (2.35fr, 0.78fr, 0.85fr, 0.85fr, 1.02fr, 0.92fr, 0.82fr),
    align: (left,center,center,center,center,center,center,),
    table.header([Method], [`K_pred` (`K=10`)], [ARI], [NMI], [1-to-1 Accuracy], [Minority F1], [Time (s)\*],),
    
    [#strong[CLARIS-Flat (MCA `no-OOF`, `k<=15`)]], [#strong[10]], [#strong[0.9248]], [#strong[0.9123]], [#strong[96.53%]], [#strong[0.9611]], [322.42],
    [#strong[CLARIS-Flat (MCA + OOF, `k<=15`)]], [#strong[10]], [#strong[0.9247]], [#strong[0.9122]], [#strong[96.52%]], [#strong[0.9611]], [324.77],
    [#strong[CLARIS-Flat (One-Hot `tsss`, `k<=15`)]], [#strong[10]], [#strong[0.9246]], [#strong[0.9122]], [#strong[96.52%]], [0.9605], [322.35],
    [#strong[CLARIS-Flat (MCA + OOF, `k<=20`)]], [#strong[10]], [#strong[0.9244]], [#strong[0.9120]], [#strong[96.50%]], [#strong[0.9611]], [391.00],
    [PCA(50) + SNN + Leiden (Raw `/255`, `res=1.0`)], [13], [0.8552], [0.8722], [87.42%], [0.7884], [6.93],
    [PCA(50) + SNN + Leiden (Z-Scaled, `res=1.0`)], [18], [0.6558], [0.7570], [66.68%], [0.6834], [8.21],
  )
]


Under Fixed-$K$, One-Hot `tsss` leads on strictly balanced 10-digit classes (`96.50%` accuracy, `0.9243` ARI vs.~tuned Leiden `0.9187`), whereas MCA's $1\/p_ell$ rare-cluster upweighting (Proposition 1) achieves the highest Minority-F1 (`0.9620–0.9623`). Under blind #strong[`SWS` Auto-$K$], #strong[every CLARIS configuration recovers exact `K = 10/10` at `96.50%–96.53%` unsupervised accuracy (`0.9244–0.9248` ARI)]---invariant across consensus encoding (`MCA` vs.~One-Hot `tsss`), OOF refinement (`no-OOF` vs.~`+ OOF`), and upper ceiling (`k_max = 15` vs.~`k_max = 20`).

== A.2 Gagolewski `clustering-data-v1` Geometric Suite & `PCA + SNN + Leiden`
<a.2-gagolewski-clustering-data-v1-geometric-suite-pca-snn-leiden>
Evaluated across six datasets from `clustering-data-v1` (`v1.2.0`\; Gagolewski, 2022) plus nuisance-dominated `Nested_Micro` (`14` `sd = 4.0` nuisance columns; `iter = 25`, `Total warnings: 0`, excluding ground-truth noise label `0`):


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.65fr, 0.88fr, 0.92fr, 0.95fr, 1.08fr, 1.08fr, 1.02fr, 1.15fr),
    align: (left,center,center,center,center,center,center,center,),
    table.header([Dataset (`N, D, K`)], [PCA + KMeans], [Direct Genie], [Direct Lumbermark], [PCA + SNN + Leiden (`res=1.0`)], [PCA + SNN + Leiden (`tuned-K`)], [CLARIS-Flat (Genie)], [CLARIS-Zoom (Lumbermark)],),
    
    [`fcps/atom` (`800, 3, 2`)], [0.1778], [#strong[1.0000]], [#strong[1.0000]], [0.2582 (`K=9`)], [#strong[1.0000] (`K=2`)], [#strong[1.0000]], [#strong[1.0000]],
    [`fcps/chainlink` (`1000, 3, 2`)], [-0.0007], [#strong[1.0000]], [#strong[1.0000]], [0.1266 (`K=16`)], [#strong[1.0000] (`K=2`)], [0.3740], [#strong[1.0000]],
    [`sipu/unbalance` (`6500, 2, 8`)], [0.7398], [0.6164], [#strong[0.9999]], [0.2329 (`K=24`)], [0.6067 (`K=10`)], [0.5697], [0.8741],
    [`other/hdbscan` (`2309, 2, 6`)], [0.7143], [0.7084], [0.0000], [0.5064 (`K=18`)], [#strong[0.8467] (`K=7`)], [0.4207], [0.7258],
    [`uci/wdbc` (`569, 30, 2`)], [0.6707], [0.4302], [0.0097], [0.3030 (`K=6`)], [0.7008 (`K=2`)], [#strong[0.8184] (`MinF1=0.938`)], [0.0973],
    [`uci/statlog` (`2310, 18, 7`)], [#strong[0.4639]], [0.4386], [0.0010], [0.4368 (`K=19`)], [0.3246 (`K=7`)], [0.2937 (`MinF1=0.596`)], [0.2098],
    [`Nested_Micro` (`1000, 18, 5`)], [0.0240], [0.0948], [-0.0060], [0.0340 (`K=6`)], [0.0377 (`K=6`)], [#strong[0.6522]], [0.5599],
    [#strong[Median ARI / Mean ARI (7 sets)]], [`0.4639` / `0.3985`], [`0.6164` / `0.6126`], [`0.0097` / `0.4292`], [`0.2582` / `0.2711`], [`0.7008` / #strong[`0.6452`]], [`0.5697` / `0.5898`], [#strong[`0.7258`] / `0.6381` (`NMI=0.722`)],
  )
]


Across all seven benchmarks, `CLARIS-Zoom (Lumbermark)` ranks #strong[`#1` in Median ARI (`0.7258`) and `#1` in Mean NMI (`0.7215` vs.~tuned Leiden `0.7023`)]---achieving `1.0000` on both `fcps/atom` and `fcps/chainlink`, lifting `sipu/unbalance` to `0.8741` (vs.~tuned Leiden `0.6067`), and rescuing `Direct Lumbermark` on noisy `other/hdbscan` ($0.0000 arrow.r 0.7258$). Meanwhile, `CLARIS-Flat (Genie)` sweeps #strong[`#1` across the high-dimensional tabular subset] (`uci/wdbc = 0.8184`, `Nested_Micro = 0.6522`, subset Median ARI `0.6522` vs.~tuned Leiden `0.3246`), whereas untuned `Leiden (res = 1.0)` over-fragments every benchmark (`0.2582` Median ARI).

== A.3 Zero-Python Embedder Modularity Ablation (`UMAP` vs.~Pure-C++ `PaCMAP` vs.~`Diffusion` vs.~`Hybrid`)
<a.3-zero-python-embedder-modularity-ablation-umap-vs.-pure-c-pacmap-vs.-diffusion-vs.-hybrid>
Holding the consensus engine, MST cutter, and $d = ceil.l log_2\(D\)ceil.r$ projection fixed (`iter = 20`, `Total warnings: 0`, zero Python):


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.75fr, 1.10fr, 1.15fr, 1.15fr, 1.10fr),
    align: (left,center,center,center,center,),
    table.header([Dataset (`N, D, K`)], [`UMAP` (ARI)], [`PaCMAP` Pure-C++ (ARI)], [`Diffusion` Pure-C++ (ARI)], [`Hybrid` Mixed (ARI)],),
    
    [`fcps/chainlink` (`1000, 3, 2`)], [0.1895 (`8.69s`)], [#strong[1.0000] (`12.21s`)], [0.7601 (`1.14s`)], [#strong[1.0000] (`7.11s`)],
    [`sipu/unbalance` (`6500, 2, 8`, non-rec.)], [0.0208 (`18.31s`)], [#strong[0.4915] (`82.01s`)], [0.0155 (`4.33s`)], [0.1166 (`34.28s`)],
    [`uci/wdbc` (`569, 30, 2`)], [#strong[0.7606] (`7.61s`)], [0.6718 (`12.82s`)], [-0.0130 (`0.92s`)], [-0.0214 (`6.33s`)],
    [`Nested_Micro` (`1000, 18, 5`)], [0.8767 (`9.22s`)], [#strong[0.9229] (`18.34s`)], [0.8913 (`1.08s`)], [0.6754 (`11.42s`)],
    [#strong[Median ARI / Mean ARI (`Mean Time*`)]], [`0.4751` / `0.4619` (`10.96s`)], [#strong[`0.7974` / `0.7716`] (`31.35s`)], [`0.3878` / `0.4135` (`1.87s`)], [`0.3960` / `0.4426` (`14.79s`)],
  )
]


Pure-C++ `PaCMAP` resolves single-pass UMAP's interlocking-ring (`fcps/chainlink`: `1.0000` vs.~`0.1895`) and non-recursive density-imbalance (`sipu/unbalance`: `0.4915` vs.~`0.0208`) bottlenecks---and leads single-cutter CLARIS Rare-Lineage F1 on sparse PBMC 3k (`0.7901`, Section 3.2)---while `UMAP` leads on high-dimensional cytology (`uci/wdbc`: `0.7606`, matching Section 3.3's `0.7682`) and `Hybrid` anchors blind `SWS` Auto-$K$ (`Mean |ΔK| = 0.60–1.00`, Section 3.5).

== A.4 Mixed-Unit, Spacecraft Telemetry & Heavy-Tailed Stress Suite
<a.4-mixed-unit-spacecraft-telemetry-heavy-tailed-stress-suite>
We evaluate four datasets spanning real physical units, imbalanced spacecraft telemetry, nested sub-regimes, and heavy-tailed Student-$t_3$ distractors (`iter = 12`, `Total warnings: 0`): `PalmerPenguins` ($N = 344\,D = 4\,K = 3$, smallest class `20.1%`\; Horst et al., 2020), `NASA_Shuttle` ($N = 1500\,D = 9\,K = 4$, smallest class `3.0%`), `Nested_Micro` ($N = 1200\,D = 12\,K = 6$, smallest classes `3.3%` and `5.0%`), and `HeavyTail_t3` ($N = 900\,D = 14\,K = 4$, 6 Student-$t_3$ noise columns, smallest class `3.9%`).

=== Fixed-$K$ Comparison (True $K$ Supplied to All Eight Methods)
<fixed-k-comparison-true-k-supplied-to-all-eight-methods>

#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.60fr, 0.88fr, 0.85fr, 0.88fr, 1.05fr, 0.98fr, 0.98fr, 0.98fr),
    align: (left,center,center,center,center,center,center,center,),
    table.header([Method (Fixed-$K$)], [ARI Mean Rank], [Median ARI], [Mean Regret], [`PalmerPenguins` ($K = 3$)], [`NASA_Shuttle` ($K = 4$)], [`Nested_Micro` ($K = 6$)], [`HeavyTail_t3` ($K = 4$)],),
    
    [#strong[CLARIS-Flat]], [#strong[2.50]], [0.8917], [#strong[0.0892]], [#strong[0.9429]], [0.5655], [0.8716], [0.9117],
    [Single UMAP + Lumbermark], [3.00], [#strong[0.9531]], [0.1257], [0.9313], [0.2565], [#strong[0.9750]], [0.9828],
    [#strong[CLARIS-Zoom]], [3.38], [0.7644], [0.0993], [0.7982], [#strong[0.7305]], [0.7224], [#strong[1.0000]],
    [Ward.D2 (Z-Scaled)], [3.50], [0.8783], [0.1461], [0.9062], [0.4012], [0.8722], [0.8844],
    [K-Means (Z-Scaled)], [4.50], [0.8122], [0.1960], [0.7803], [0.2399], [0.8442], [#strong[1.0000]],
    [PCA + K-Means], [5.12], [0.7026], [0.2387], [0.7803], [0.4575], [0.8309], [0.6250],
    [PAM / K-Medoids (Z-Scaled)], [6.00], [0.7625], [0.2459], [0.7624], [0.3208], [0.8192], [0.7626],
    [K-Means (Raw)], [8.00], [0.2767], [0.5720], [0.3157], [0.2377], [0.2305], [0.5763],
  )
]


When true $K$ is known, `CLARIS-Flat` leads in both ARI Mean Rank (`2.50`) and Mean Regret (`0.0892`), while `CLARIS-Zoom` ranks second in Mean Regret (`0.0993`) by leading on imbalanced `NASA_Shuttle` (`0.7305`) and `HeavyTail_t3` (`1.0000`). `Single UMAP + Lumbermark` scores highest on the two synthetic datasets (`0.9750`, `0.9828`), giving it the top Median ARI (`0.9531`), but its single-pass failure on `NASA_Shuttle` (`0.2565`) results in `41%` higher Mean Regret than `CLARIS-Flat`.

=== A.4.1 Unknown-$K$ (`SWS` Auto-$K$): Effect of `min_cluster_frac` Across All Four Datasets
<a.4.1-unknown-k-sws-auto-k-effect-of-min_cluster_frac-across-all-four-datasets>
Next, we hide true $K$ (`k_max = K_true + 3`, `cutter = "lumbermark"`, `iter = 12`) and vary only `min_cluster_frac`---the minimum cluster size as a fraction of $N$ (`0.05` = `5%` default vs.~`0.02` = `2%`). Each dataset cell reports `ARI (predicted K)`:


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.08fr, 1.05fr, 0.82fr, 1.25fr, 1.18fr, 1.18fr, 1.18fr),
    align: (left,center,center,center,center,center,center,),
    table.header([Auto-$K$ Mode], [`min_cluster_frac`], [Median ARI], [`PalmerPenguins` (True $K = 3$, `20%` min.)], [`NASA_Shuttle` (True $K = 4$, `3.0%` min.)], [`Nested_Micro` (True $K = 6$, `3.3%` min.)], [`HeavyTail_t3` (True $K = 4$, `3.9%` min.)],),
    
    [`CLARIS-Flat`], [`0.05` #emph[\(default)]], [0.4777], [#strong[0.7941] (`K=4`)], [#strong[0.3831] (`K=3`)], [0.5722 (`K=3`)], [0.2922 (`K=2`)],
    [`CLARIS-Flat`], [`0.02`], [#strong[0.8971]], [#strong[0.7941] (`K=4`)], [0.1598 (`K=2`)], [#strong[1.0000 (`K=6`)]], [#strong[1.0000 (`K=4`)]],
    [`CLARIS-Zoom`], [`0.05` #emph[\(default)]], [0.2867], [0.6456 (`K=2`)], [0.0688 (`K=5`)], [0.3297 (`K=3`)], [0.2436 (`K=2`)],
    [`CLARIS-Zoom`], [`0.02`], [0.5769], [0.6456 (`K=2`)], [0.3439 (`K=5`)], [0.5082 (`K=3`)], [0.7287 (#strong[`K=4`])],
  )
]


The effect matches the prevalence of the smallest true class in each dataset:

- On `PalmerPenguins` (smallest species `20.1% > 5%`), changing `min_cluster_frac` from `0.05` to `0.02` has zero effect (`0.7941` and `0.6456` ARI).
- On `Nested_Micro` (`3.3%` smallest class) and `HeavyTail_t3` (`3.9%` smallest class), the default `5%` floor rejects any cut containing `< 5%` clusters, forcing both methods to stop at `K = 2–3`. Lowering `min_cluster_frac` to `0.02` (`2%`) allows `SWS` to evaluate those candidate cuts, recovering exact `K = 6` (`1.0000` ARI) on `Nested_Micro` and exact `K = 4` (`1.0000` ARI) on `HeavyTail_t3` under `CLARIS-Flat` (lifting Median ARI across the four datasets from `0.4777` to `0.8971`).

#pagebreak(weak: true)
=== A.4.2 Bootstrap Ensemble Convergence ($B = 1 arrow.r 50$ Replicates)
<a.4.2-bootstrap-ensemble-convergence-b-1-to-50-replicates>
Finally, sweeping bootstrap replicate count $B$ from `1` to `50` on default `CLARIS-Flat` ($rho = 0.68$ subsample fraction per run) shows how quickly unsampled rows vanish and partitions stabilize relative to a $B = 50$ reference run:


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (0.95fr, 1.05fr, 1.05fr, 0.98fr, 1.18fr, 0.95fr, 1.05fr),
    align: (center,center,center,center,center,center,center,),
    table.header([Bootstrap Replicates ($B$)], [Median Unsampled Rows], [`PalmerPenguins` ARI], [`NASA_Shuttle` ARI], [`Nested_Micro` (Auto-$K$) ARI], [Median ARI (3 sets)], [Median ARI vs.~$B = 50$],),
    
    [`1`], [32.00%], [0.4601], [-0.0709], [0.1073 (`K=2`)], [0.1073], [0.0861],
    [`8`], [0.07%], [0.9280], [0.1575], [0.6184 (`K=3`)], [0.6184], [0.5411],
    [`12`], [#strong[0.00%]], [0.9205], [0.4412], [0.6206 (`K=3`)], [0.6206], [0.8742],
    [`20`], [#strong[0.00%]], [#strong[0.9354]], [0.3119], [0.6061 (`K=3`)], [0.6061], [0.5296],
    [`50`], [#strong[0.00%]], [0.9313], [0.3763], [#strong[0.9050 (`K=6`)]], [#strong[0.9050]], [#strong[1.0000]],
  )
]


Every observation is sampled at least once by $B = 12$ (`0.00%` unsampled across all three datasets), with `PalmerPenguins` already converged by $B = 8 upright("–") 12$ (`0.9205–0.9280` ARI) and `Nested_Micro` Auto-$K$ resolving all six nested populations (`0.9050` ARI) at $B = 50$.

== A.5 What Happens When We Recurse? (`CLARIS-Flat` vs.~`CLARIS-Zoom`)
<a.5-what-happens-when-we-recurse-claris-flat-vs.-claris-zoom>
To characterize when recursive frontier zooming (`recurse = TRUE`, Section 2.4) helps versus when single-pass `CLARIS-Flat` (`recurse = FALSE`, default) is preferable, we compared both modes across all six biomedical cohorts (`iter = 20`, `Total warnings: 0`, `min_gap_ratio = 1.5`) alongside the imbalanced and telemetry benchmarks from Appendices A.2 and A.4:


#block(breakable: false, width: 100%, above: 8pt, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 7.2pt, hyphenate: false)
  #table(
    columns: (1.55fr, 0.82fr, 0.82fr, 1.02fr, 1.05fr, 0.78fr, 2.35fr),
    align: (left,center,center,center,center,center,left,),
    table.header([Dataset (Regime)], [`Flat` Fixed-$K$], [`Zoom` Fixed-$K$], [`Flat` Auto-$K$ (`K / ARI`)], [`Zoom` Auto-$K$ (`K / ARI`)], [Zoom Leaves / Run], [Empirical Regime Verdict],),
    
    [#strong[`sipu/unbalance`] #emph[\(20:1 imbalanced density, App. A.2)]], [`0.5697`], [#strong[`0.8741`]], [---], [---], [\~8--10], [#strong[Zoom wins (+0.304)]: isolates tiny dense pockets masked by 20× macro blobs],
    [#strong[`NASA_Shuttle`] #emph[\(imbalanced spacecraft telemetry, App. A.4)]], [`0.5655`], [#strong[`0.7305`]], [`3/4` / #strong[`0.3831`]], [`5/4` / `0.3439` #emph[\(frac=0.02)]], [\~7--9], [#strong[Zoom wins Fixed-$K$ (+0.165)]: child re-scaling separates multi-scale telemetry modes],
    [#strong[`TCGA Pan-Cancer`] #emph[\(crisp 5-class bulk RNA-seq)]], [#strong[`1.0000`]], [`0.9381`], [`5/5` / `0.8554` #emph[\(Genie)]], [#strong[`5/5` / `0.9381`] (`MF1 = 0.9827`)], [`12.9`], [#strong[Flat wins Fixed-$K$]\; Zoom boosts Genie Auto-$K$ (`+0.083` ARI)],
    [#strong[`Breast Cancer`] #emph[\(2-class clinical cytology)]], [#strong[`0.7682`]], [`0.7483`], [`2/2` / `0.7483`], [`2/2` / `0.7421`], [`9.6`], [#strong[Near tie (\~0.01--0.02)]\; SWS + OOF collapses `9.6` leaves back to exact `K = 2`],
    [#strong[`Dermatology`] #emph[\(small $N = 366$, 6 overlapping classes)]], [#strong[`0.9447`]], [`0.7984`], [#strong[`5/6` / `0.8629`]], [`3/6` / `0.5257`], [`12.6`], [#strong[Flat wins (+0.146)]: recursing shrinks small $N = 366$ into noisy \~30-row sub-UMAPs],
    [#strong[`Mice Proteomics`] #emph[\(overlapping 8-class proteomics)]], [#strong[`0.2750`]], [`0.1618`], [`4/8` / #strong[`0.2032`]], [`7/8` / `0.1270`], [`23.0`], [#strong[Flat wins (+0.113)]: noisy overlapping clouds trigger `23` fragmented leaves],
    [#strong[`Cardiotocography`] #emph[\(axis-misaligned clinical grades)]], [#strong[`0.0591`]], [`0.0223`], [`2/3` / #strong[`0.1324`]], [`5/3` / `0.0110`], [`13.0`], [#strong[Flat]: recursion cannot resolve label-axis orthogonality],
    [#strong[`10x PBMC 3k`] #emph[\(sparse scRNA-seq, `K = 9`, Mean F1)]], [#strong[`0.6717–0.7342`]], [`0.5602` (`Plt = 0.563`)], [`K = 2–3`], [`K = 2`], [`3.9`], [#strong[Flat wins (+0.11--0.17)]: gap gate halts early (`3.9` leaves) on continuous T/myeloid manifolds],
  )
]


#strong[Practical Takeaway]: Because direct $d = ceil.l log_2\(D\)ceil.r$ projection already avoids 2D/3D crowding, #strong[single-pass `CLARIS-Flat` (`recurse = FALSE`) should remain the default] on standard clinical, proteomics, and sparse scRNA-seq cohorts---where it is both more accurate and $3 upright("–") 5 times$ faster, avoiding small-sample fragmentation on $N < 500$ or noisy overlapping clouds (`Dermatology`, `Mice`). Enable #strong[`CLARIS-Zoom` (`recurse = TRUE`)] specifically when #strong[extreme density imbalance (20:1) or multi-scale nested regimes] mask sub-structure inside a single global manifold (`sipu/unbalance`, `NASA_Shuttle`, `HeavyTail_t3`), where fresh child-level robust re-scaling is decisive.

