#' Fit CLARIS: Consensus Linear-Memory Auto-K, Rule Induction, and Stability Triage
#'
#' High-level, one-call interface to CLARIS for dense tabular data, mixed
#' numeric/nominal data.frames, and sparse single-cell matrices (`Matrix::dgCMatrix`).
#' Runs multi-metric stochastic consensus clustering in `ceiling(log2(D))` space,
#' parameter-free Stability-Weighted Silhouette (`SWS`) Auto-K selection,
#' exact `O(N * iter * K)` leave-one-out bootstrap stability auditing, optional
#' Global + Contrastive Sibling TreeSHAP, cliff-audited depth-2 IF-THEN biomarker
#' rule induction, and builds a `saveRDS`-safe C++17 inductive manifold index for
#' fast out-of-sample projection and out-of-distribution (OOD) detection.
#' (`autolabeller()` is retained as a backward-compatible alias.)
#'
#' @param X Input numeric matrix, mixed data.frame, or sparse `Matrix::dgCMatrix`
#'   (observations in rows, features in columns).
#' @param k Target number of clusters (default `5L`), or blind search ceiling
#'   `k_max` when `estimate_k = TRUE`.
#' @param embedder Embedding engine: `"umap"` (default), `"pacmap"`, `"diffusion"`,
#'   or `"hybrid"` (stochastic multi-embedder consensus).
#' @param cutter Stage-1 replicate cluster cutter: `"genie"` (default),
#'   `"lumbermark"` (recommended for rare `< 2%` biological subpopulations),
#'   `"hdbscan"` (density cutter routing noise to zero under MCA missingness
#'   orthogonality; strong for blind `estimate_k = TRUE` discovery on `N <= 10000`;
#'   requires `dbscan`), or `"leiden"` (`O(N * k)` SNN modularity cutter;
#'   requires `igraph`).
#' @param consensus_cutter Stage-2 consensus MST cutter: `"auto"` (default:
#'   matches `"lumbermark"` when `cutter == "lumbermark"`, else `"genie"`),
#'   `"genie"`, or `"lumbermark"` (recommended with Stage-1 `"leiden"` or
#'   `"hdbscan"` on sparse scRNA-seq to preserve `< 1%` rare subpopulations).
#' @param iter Number of stochastic ensemble iterations (default `25L`).
#' @param n_neighbors Neighborhood size for embeddings and consensus graph (default `15L`).
#' @param estimate_k Logical; estimate cluster count automatically via `SWS`
#'   Auto-K + optional OOF explainability merging (default `FALSE`).
#' @param recurse Logical; enable frontier-queue recursive UMAP zooming
#'   (`CLARIS-Zoom`) instead of single-pass flat manifold consensus
#'   (`CLARIS-Flat`, default `FALSE`).
#' @param min_cluster_frac Minimum valid cluster size as a fraction of `N` during
#'   `SWS` Auto-K selection: `"auto"` (default, or `NULL`) uses the sample-size-aware
#'   floor `max(0.01, min(0.05, 30 / N))` (`5%` on small cohorts `N <= 600`,
#'   tapering smoothly to `1%` on large cohorts `N >= 3000` so rare pockets are
#'   discovered automatically without peeling noise splinters on small tables);
#'   or supply an explicit numeric fraction in `[0, 0.5)` (e.g., `0.005` or `0.05`).
#' @param merge_threshold Optional symmetric out-of-fold (`OOF`) confusion
#'   threshold `tau` in `(0, 1)` for `oof_refine` merging. Default `NULL` uses
#'   `0.12` when `estimate_k = TRUE` and disables forced merging below `k` when
#'   `estimate_k = FALSE` (supplying a numeric value, e.g. `0.22`, opts into
#'   OOF pruning below `k` under fixed-K).
#' @param leiden_resolution Positive base modularity resolution for Stage-1
#'   `cutter = "leiden"` (default `1.0`). Stochastic replicates sample
#'   uniformly in `[0.5 * leiden_resolution, 1.5 * leiden_resolution]`; increase
#'   (e.g. `1.5`) to resolve finer rare subpopulations in large single-cell
#'   cohorts.
#' @param recursive_sws Logical; when `estimate_k = TRUE`, recursively apply
#'   Stage-2 `SWS` Auto-K inside high-`SWS` child clusters on the consensus
#'   embedding to resolve multi-scale hierarchies and nested rare pockets
#'   without extra Stage-1 embeddings (default `FALSE`). Inspect
#'   `fit$consensus$recursion_log` for the per-node split/stop audit.
#' @param recursive_sws_threshold Minimum child `SWS` score in `(0, 1)`
#'   required to accept a recursive Stage-2 split at depth `>= 1` (default `0.55`).
#' @param recursive_sws_max_depth Maximum Stage-2 `SWS` recursion depth (default `3L`).
#' @param local_scale Local scaling mode inside embeddings: `"robust_bimodal"`
#'   (default), `"z_soft"`, `"z_soft_bimodal"`, `"robust"`, or `"none"`.
#' @param oof_refine Logical; run out-of-fold XGBoost explainability refinement
#'   with replicate-safe folds and Laplace-smoothed temperature calibration
#'   (default `TRUE`).
#' @param compute_stability Logical; compute exact LOO bootstrap stability,
#'   margin, transitional flags, and `top_rival` (default `TRUE`).
#' @param compute_rules Logical; induce cliff-audited depth-2 IF-THEN rules in
#'   original feature units (default `TRUE`).
#' @param compute_shap Logical; compute Global + Contrastive Sibling TreeSHAP
#'   drivers (default `FALSE` for speed; can also be called later via
#'   `explain_clusters_shap(fit)`).
#' @param build_index Logical; build the C++17 inductive manifold index & LCA
#'   barrier table for `predict(fit, newdata)` (default `TRUE`).
#' @param rule_max_depth Maximum conjunctive depth for induced rules (default `2L`).
#' @param rule_scale Feature scale used during IF-THEN rule induction: `"raw"`
#'   (default, native feature units) or `"within_cell_rank"` (within-observation
#'   `[0, 1]` percentile ranks, invariant to any monotone per-cell scaling for
#'   cross-pipeline rule transfer without affecting clustering).
#' @param transition_threshold Bootstrap margin cutoff flagging transitional
#'   observations (default `0.25`).
#' @param n_threads Optional positive integer thread count for Stage-1 embeddings,
#'   Stage-2 consensus, XGBoost, and C++17 manifold indexing (`NULL` uses all
#'   available CPU cores, capped at 2 under `R CMD check`).
#' @param seed Optional deterministic integer seed (default `42L`).
#' @param verbose Logical; print progress details (default `FALSE`).
#' @return An object of class `c("claris_fit", "autolabeller_fit")` containing
#'   `clusters`, `consensus`, `ensemble`, `stability`, `rules`, `shap`,
#'   `manifold_index`, `params`, and `call`.
#' @export
#' @examples
#' set.seed(42)
#' X <- rbind(
#'   matrix(rnorm(120, 0, 0.35), 40, 3),
#'   matrix(rnorm(120, 4, 0.35), 40, 3)
#' )
#' colnames(X) <- c("GeneA", "GeneB", "GeneC")
#' fit <- claris(X, k = 2L, embedder = "pacmap", iter = 6L,
#'               oof_refine = FALSE, compute_shap = FALSE)
#' print(fit)
claris <- function(
  X,
  k = 5L,
  embedder = c("umap", "pacmap", "diffusion", "hybrid"),
  cutter = c("genie", "lumbermark", "hdbscan", "leiden"),
  consensus_cutter = c("auto", "genie", "lumbermark"),
  iter = 25L,
  n_neighbors = 15L,
  estimate_k = FALSE,
  recurse = FALSE,
  min_cluster_frac = "auto",
  merge_threshold = NULL,
  leiden_resolution = 1.0,
  recursive_sws = FALSE,
  recursive_sws_threshold = 0.55,
  recursive_sws_max_depth = 3L,
  local_scale = c("robust_bimodal", "z_soft", "z_soft_bimodal", "robust", "none"),
  oof_refine = TRUE,
  compute_stability = TRUE,
  compute_rules = TRUE,
  compute_shap = FALSE,
  build_index = TRUE,
  rule_max_depth = 2L,
  rule_scale = c("raw", "within_cell_rank"),
  transition_threshold = 0.25,
  n_threads = NULL,
  seed = 42L,
  verbose = FALSE
) {
  embedder <- match.arg(embedder)
  cutter <- match.arg(cutter)
  consensus_cutter <- match.arg(consensus_cutter)
  local_scale <- match.arg(local_scale)
  rule_scale <- match.arg(rule_scale)
  if (!is.null(n_threads)) {
    th_req <- .default_threads(n_threads)
    old_th_opt <- options(claris.n_threads = th_req)
    on.exit(options(old_th_opt), add = TRUE)
  }
  eff_min_frac <- resolve_min_cluster_frac(min_cluster_frac, nrow(X))
  if (!is.null(merge_threshold) &&
      (!is.numeric(merge_threshold) || length(merge_threshold) != 1L ||
       !is.finite(merge_threshold) || merge_threshold <= 0.0 || merge_threshold >= 1.0)) {
    stop("'merge_threshold' must be NULL or a finite number in (0, 1).")
  }
  if (!is.numeric(leiden_resolution) || length(leiden_resolution) != 1L ||
      !is.finite(leiden_resolution) || leiden_resolution <= 0.0) {
    stop("'leiden_resolution' must be a finite positive number.")
  }
  if (!is.numeric(recursive_sws_threshold) || length(recursive_sws_threshold) != 1L ||
      !is.finite(recursive_sws_threshold) || recursive_sws_threshold <= 0.0 || recursive_sws_threshold >= 1.0) {
    stop("'recursive_sws_threshold' must be a finite number in (0, 1).")
  }
  recursive_sws_max_depth <- as.integer(recursive_sws_max_depth)
  if (!is.finite(recursive_sws_max_depth) || recursive_sws_max_depth < 1L) {
    stop("'recursive_sws_max_depth' must be an integer >= 1.")
  }
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }

  lumb_factor <- min(0.015, max(1e-4, eff_min_frac))
  spec <- if (embedder == "umap" && cutter %in% c("genie", "lumbermark") && consensus_cutter == "auto") {
    if (cutter == "lumbermark") {
      lumbermark_spec_v2(
        k = as.integer(k),
        min_cluster_factor = lumb_factor,
        n_neighbors = as.integer(n_neighbors),
        recurse = isTRUE(recurse),
        estimate_k = isTRUE(estimate_k),
        min_cluster_frac = eff_min_frac,
        local_scale = local_scale,
        verbose = isTRUE(verbose)
      )
    } else {
      clustering_spec_v2(
        k = as.integer(k),
        n_neighbors = as.integer(n_neighbors),
        recurse = isTRUE(recurse),
        estimate_k = isTRUE(estimate_k),
        min_cluster_frac = eff_min_frac,
        local_scale = local_scale,
        verbose = isTRUE(verbose)
      )
    }
  } else {
    embedder_spec_v2(
      k = as.integer(k),
      embedder = embedder,
      cutter = cutter,
      consensus_cutter = consensus_cutter,
      min_cluster_factor = lumb_factor,
      leiden_resolution = as.numeric(leiden_resolution),
      n_neighbors = as.integer(n_neighbors),
      recurse = isTRUE(recurse),
      estimate_k = isTRUE(estimate_k),
      min_cluster_frac = eff_min_frac,
      local_scale = local_scale,
      verbose = isTRUE(verbose)
    )
  }

  ens <- build_cluster_ensemble_v2(
    df = X,
    spec = spec,
    iter = as.integer(iter),
    show_progress = isTRUE(verbose)
  )

  cons <- resolve_consensus(
    ensemble = ens,
    k_final = as.integer(k),
    n_neighbors = as.integer(n_neighbors),
    estimate_k = isTRUE(estimate_k),
    method = "mca_umap",
    oof_refine = isTRUE(oof_refine),
    min_cluster_frac = eff_min_frac,
    merge_threshold = merge_threshold,
    recursive_sws = isTRUE(recursive_sws),
    recursive_sws_threshold = as.numeric(recursive_sws_threshold),
    recursive_sws_max_depth = recursive_sws_max_depth,
    verbose = isTRUE(verbose)
  )

  stab <- if (isTRUE(compute_stability)) {
    compute_cluster_stability(cons, transition_threshold = transition_threshold)
  } else {
    NULL
  }

  rules <- if (isTRUE(compute_rules)) {
    extract_cluster_rules(cons, max_depth = as.integer(rule_max_depth), rule_scale = rule_scale)
  } else {
    NULL
  }

  shap <- if (isTRUE(compute_shap)) {
    explain_clusters_shap(cons)
  } else {
    NULL
  }

  mf_idx <- if (isTRUE(build_index)) {
    build_manifold_index(
      cons,
      k = min(16L, max(4L, as.integer(n_neighbors))),
      scale_mode = "z_soft",
      seed = if (is.null(seed)) 42L else as.integer(seed),
      stability = stab
    )
  } else {
    NULL
  }

  structure(
    list(
      clusters = cons$clusters$cluster,
      consensus = cons,
      ensemble = ens,
      stability = stab,
      rules = rules,
      shap = shap,
      manifold_index = mf_idx,
      params = list(
        k = as.integer(k),
        embedder = embedder,
        cutter = cutter,
        consensus_cutter = consensus_cutter,
        iter = as.integer(iter),
        estimate_k = isTRUE(estimate_k),
        recurse = isTRUE(recurse),
        min_cluster_frac = eff_min_frac,
        merge_threshold = merge_threshold,
        leiden_resolution = as.numeric(leiden_resolution),
        recursive_sws = isTRUE(recursive_sws),
        recursive_sws_threshold = as.numeric(recursive_sws_threshold),
        recursive_sws_max_depth = recursive_sws_max_depth,
        rule_scale = rule_scale
      ),
      call = match.call()
    ),
    class = c("claris_fit", "autolabeller_fit")
  )
}

#' @rdname claris
#' @export
autolabeller <- claris

#' @export
print.claris_fit <- function(x, ...) {
  cl <- x$clusters
  n <- length(cl)
  k_found <- length(unique(cl[!is.na(cl)]))
  cat(sprintf(
    "CLARIS Fit | N = %d | K = %d | embedder = %s | cutter = %s | iter = %d\n",
    n, k_found, x$params$embedder, x$params$cutter, x$params$iter
  ))
  if (!is.null(x$stability)) {
    cat(sprintf(
      "  Mean stability = %.3f | Median margin = %.3f | Transitional = %.1f%%\n",
      mean(x$stability$obs$stability, na.rm = TRUE),
      stats::median(x$stability$obs$margin, na.rm = TRUE),
      100 * mean(x$stability$obs$is_transitional, na.rm = TRUE)
    ))
  }
  if (!is.null(x$rules)) {
    n_sharp <- sum(x$rules$rules$is_sharp_cliff %in% TRUE)
    cat(sprintf(
      "  Induced rules = %d (median F1 = %.3f, sharp cliffs = %d/%d)\n",
      nrow(x$rules$rules),
      stats::median(x$rules$rules$f1, na.rm = TRUE),
      n_sharp, nrow(x$rules$rules)
    ))
  }
  if (!is.null(x$manifold_index)) {
    cat("  Inductive C++ manifold index: ready (use predict(fit, newdata) for projection + OOD)\n")
  }
  invisible(x)
}

#' @export
print.autolabeller_fit <- print.claris_fit

#' @export
summary.claris_fit <- function(object, ...) {
  print(object)
  if (!is.null(object$stability)) {
    cat("\n")
    print(object$stability)
  }
  if (!is.null(object$rules)) {
    cat("\n")
    print(object$rules)
  }
  if (!is.null(object$shap)) {
    cat("\n")
    print(object$shap)
  }
  invisible(object)
}

#' @export
summary.autolabeller_fit <- summary.claris_fit

#' Project Unseen Observations Inductively with OOD Detection
#'
#' @param object A `"claris_fit"` (or `"autolabeller_fit"`) object.
#' @param newdata New observations matching the training schema.
#' @param k_probe Number of manifold neighbors to probe (default `10L`).
#' @param bridge_ood_threshold Bridge-score threshold for flagging out-of-distribution
#'   observations (default `1.25`).
#' @param n_threads Optional positive integer thread count for C++17 inductive
#'   projection (`NULL` = automatic).
#' @param ... Unused.
#' @return Tibble with `obs_id`, `predicted_cluster`, `neighbor_agreement`,
#'   `log_core_dist`, `bridge_score`, `nearest_train_id`, `nearest_dist`, and `is_ood`.
#' @export
predict.claris_fit <- function(
  object,
  newdata,
  k_probe = 10L,
  bridge_ood_threshold = 1.25,
  n_threads = NULL,
  ...
) {
  if (is.null(object$manifold_index)) {
    object$manifold_index <- build_manifold_index(object$consensus, n_threads = n_threads)
  }
  predict_clusters_inductive(
    index = object$manifold_index,
    newdata = newdata,
    k_probe = as.integer(k_probe),
    bridge_ood_threshold = bridge_ood_threshold,
    n_threads = n_threads
  )
}

#' @rdname predict.claris_fit
#' @export
predict.autolabeller_fit <- predict.claris_fit
