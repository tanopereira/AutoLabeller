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
