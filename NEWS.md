# claris 0.4.1

## Performance & Multithreading
* **Eliminated $O(N^2)$ `stats::cutree()` Bottleneck (`cpp_fast_cutree()`):** Replaced all `stats::cutree()` calls with an exact $O(N \alpha(N))$ C++17 Disjoint-Set Union dendrogram cut over `hc$merge` returning identical `1..k` labels (~9,855x faster at 136k rows: `19.71 s` to `0.0020 s`).
* **Eliminated $O(N^2)$ Base-R Weighted Subsampling (`get_samples_v2()`):** Switched uniform-weight bootstrap subsampling to $O(N)$ `sample.int()` (`0.0070 s` at 200k rows vs. ~15 s per replicate under base R `sample(..., prob = ...)`) and non-uniform weights to exact $O(N \log N)$ Efraimidis-Spirakis sampling without replacement.
* **Portable C++17 `std::thread` Parallelism (`src/claris_threads.h`):** Parallelized `pacmap_optimize_cpp()` (with compact `float32` working buffers and persistent worker team, capped at 128 MB), `select_pacmap_pairs_cpp()`, `cpp_deterministic_knn()`, `cpp_fuzzy_mreach_genie()`, `cpp_query_manifold_inductive()`, and `cpp_detect_entity_clusters()` with zero OpenMP dependency (`pacmap_embed()` 35x faster at 34k rows; `build_manifold_index()` and `predict()` >5x faster and bitwise-exact across thread counts).
* **Explicit Thread Control (`n_threads`):** Exposed `n_threads = NULL` on `claris()`, `predict.claris_fit()`, `build_manifold_index()`, and `predict_clusters_inductive()` (defaulting to all logical cores, capped at 2 under `R CMD check`).

# claris 0.4.0

## New Features
* **Stage-2 Recursive SWS Auto-K (`recursive_sws = TRUE`):** Added opt-in hierarchical Stage-2 `SWS` Auto-K (`select_k_sws_recursive_v2()`, exposed in `claris()` and `resolve_consensus()` via `recursive_sws`, `recursive_sws_threshold = 0.55`, and `recursive_sws_max_depth = 3L`). Accepts the depth-0 root `SWS` split and recursively zooms inside child clusters whose internal `SWS(K) >= recursive_sws_threshold` directly on the consensus embedding and bootstrap table (zero extra Stage-1 embeddings), resolving multi-scale hierarchies and nested rare subpopulations while logging every node decision in `fit$consensus$recursion_log`.
* **Scale-Invariant Within-Cell Rank Rule Induction (`rule_scale = "within_cell_rank"`):** Added `rule_scale = c("raw", "within_cell_rank")` to `extract_cluster_rules()` and `claris()`. Transforms only the feature matrix passed to rule induction into sparse-preserving within-observation `[0, 1]` percentile ranks without altering clustering or stability, yielding IF-THEN rules that are invariant to arbitrary monotone per-cell scaling (e.g., `CP1K` vs. `CP10K` vs. `CP100K`) for cross-pipeline transfer.
* **Sample-Size-Aware Auto-K Floor (`min_cluster_frac = "auto"`):** Default `min_cluster_frac = "auto"` (or `NULL`) applies `max(0.01, min(0.05, 30 / N))` (`5%` on small tables `N <= 600`, tapering smoothly to `1%` for `N >= 3000`) while still accepting explicit numeric overrides in `[0, 0.5)`.
* **Stage-1 Leiden Resolution Control (`leiden_resolution`):** Exposed `leiden_resolution = 1.0` directly in `claris()` and fixed `cut_embedding_leiden()` so randomized Stage-1 replicates scale cleanly in `[0.5 * leiden_resolution, 1.5 * leiden_resolution]` rather than ignoring `leiden_resolution`.

# claris 0.3.1

## Breaking / Behavioral Alignment
* `claris()` now exposes a `recurse = FALSE` parameter (`CLARIS-Flat` default, opt-in `CLARIS-Zoom` via `recurse = TRUE`) and forwards it consistently to `clustering_spec_v2()`, `lumbermark_spec_v2()`, and `embedder_spec_v2()`. Both `clustering_spec_v2()` and `lumbermark_spec_v2()` now also default to `recurse = FALSE`.
* `diffusion_embed()` now preserves eigenvalue power weighting (`lambda_m^t_diff`) ratios across diffusion modes (replacing per-column SD standardization with global RMS scaling) and samples `t_diff ~ Uniform(1, 2)` during randomized iterations.

## Bug Fixes & API Improvements
* `explain_clusters_shap()`, `build_manifold_index()`, `compute_cluster_stability()`, and `extract_cluster_rules()` now accept `"claris_fit"` (and `"autolabeller_fit"`) objects directly, unwrapping `fit$consensus` automatically.
* `claris()` now preserves and restores the caller's global `.Random.seed` via `on.exit()` when `seed` is non-`NULL`.
* Clarified `merge_threshold` behavior and documentation: under `estimate_k = FALSE` with `merge_threshold = NULL`, OOF refinement stops cleanly at the requested `k` without forced pruning below `k`; supplying a numeric `merge_threshold` opts into OOF pruning below `k`.
* Fixed PaCMAP local scale `sigma_i` indexing in `src/pacmap_core.cpp` to average the exact 4th--6th nearest neighbors (skipping self at column 0).
* Aligned randomized UMAP neighbor lower clamp in `fit_clusters.v2_spec()` to `max(5L, rpois(1L, nn))`.
* Added `S4Vectors` namespace check in `claris_sce()` and updated `.default_threads()` to handle `_R_CHECK_LIMIT_CORES_ = "warn"`.
* `claris_report()` fixes: eliminated double `"C"` prefixes (`CC1`) on non-numeric biological cluster labels, added interactive sample hover tooltips (`#tip`), fixed even-K median rule F1 calculation, dynamically recomputed Dossier `% Transitional` when moving the transition-cutoff slider, widened barrier matrix headers, added `white-space: nowrap` to SHAP label truncation, and hardened JSON (`<\/`) and HTML escaping.
* Removed internal development names from comments and UI labels (`OOF Cliff Audit`), updated `plot.claris_fit()` documentation, updated maintainer email, added `inst/CITATION` referencing Zenodo Concept DOI `10.5281/zenodo.25393516`, and updated `benchmark_pbmc3k.R` and `benchmark_biology_suite.R` to use `library(claris)`.

# claris 0.3.0

* Initial public R/C++17 release of CLARIS on GitHub, R-universe, and Zenodo (`10.5281/zenodo.25393516`), featuring `claris()`, native sparse `Matrix::dgCMatrix` support, SWS Auto-K (`min_cluster_frac`), multi-embedder consensus (`umap`, `pacmap`, `diffusion`, `hybrid`), Stage-1 `hdbscan`/`leiden` cutters, C++17 inductive manifold index & OOD detection, Global & Contrastive Sibling TreeSHAP, cliff-audited IF-THEN rule induction, and `claris_report()`.
