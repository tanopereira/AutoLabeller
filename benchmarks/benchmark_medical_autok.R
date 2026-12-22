#!/usr/bin/env Rscript
# Unknown-K (Auto-K) Biomedical Discovery Benchmark
# Tests CLARIS with ZERO knowledge of true K (fixed dataset-agnostic ceiling k_max = 12)
# against default unknown-K PCA(30)+SNN+Leiden (res = 1.0).

suppressPackageStartupMessages({
  library(claris)
  library(Matrix)
  library(data.table)
  library(readxl)
  library(rnndescent)
  library(RSpectra)
  library(igraph)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(xgboost)
  library(mclust)
  library(dbscan)
})

# Reuse loaders and exact metrics from benchmark_medical_expanded.R
# (load helpers cleanly without triggering CLI execution)
.script_dir <- tryCatch({
  args_full <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args_full, value = TRUE)
  if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1L]))) else "."
}, error = function(e) ".")
.expanded_candidates <- c(
  file.path(.script_dir, "benchmark_medical_expanded.R"),
  file.path("benchmarks", "benchmark_medical_expanded.R"),
  "benchmark_medical_expanded.R"
)
.expanded_path <- .expanded_candidates[file.exists(.expanded_candidates)][1L]
if (is.na(.expanded_path)) {
  stop("Cannot locate 'benchmark_medical_expanded.R' relative to script or working directory.")
}
source(.expanded_path, local = TRUE)

run_autok_dataset <- function(ds, k_max = 12L, iter = 20L, nn = 15L) {
  X <- ds$X
  y <- ds$y
  name <- ds$name
  scale_mode <- ds$scale_mode
  k_true <- length(unique(y))

  cat(sprintf("\n=== AUTO-K: %s | N=%d, P=%d, True K=%d (blind ceiling k_max=%d) ===\n",
              name, nrow(X), ncol(X), k_true, k_max))

  X_z <- scale(X)
  bad_cols <- which(apply(X_z, 2L, function(v) any(!is.finite(v))))
  if (length(bad_cols) > 0L) X_z[, bad_cols] <- 0.0

  methods <- list(
    "PCA(30) + SNN + Leiden (res=1.0)" = function() {
      run_pca_snn_leiden(X_z, k_target = k_max, knn_k = 20L, res_grid = NULL)
    },
    "PCA(30) + GMM / mclust (BIC, G=2..12)" = function() {
      Z <- compute_pca_proj(X_z, 30L)
      as.integer(mclust::Mclust(Z, G = 2:k_max, verbose = FALSE)$classification)
    },
    "PCA(30) + HDBSCAN (minPts=10)" = function() {
      Z <- compute_pca_proj(X_z, 30L)
      as.integer(dbscan::hdbscan(Z, minPts = 10L)$cluster)
    },
    "CLARIS Auto-K (UMAP + OOF)" = function() {
      sp <- embedder_spec_v2(k = k_max, embedder = "umap", cutter = "genie", n_neighbors = nn,
                             estimate_k = TRUE, randomize = TRUE, local_scale = scale_mode,
                             col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_max, n_neighbors = nn, method = "mca_umap",
                               estimate_k = TRUE, oof_refine = TRUE)
      res$clusters$cluster
    },
    "CLARIS Auto-K (Hybrid + OOF)" = function() {
      sp <- embedder_spec_v2(k = k_max, embedder = "hybrid", cutter = "genie", n_neighbors = nn,
                             estimate_k = TRUE, randomize = TRUE, local_scale = scale_mode,
                             col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_max, n_neighbors = nn, method = "mca_umap",
                               estimate_k = TRUE, oof_refine = TRUE)
      res$clusters$cluster
    },
    "CLARIS Auto-K (Hybrid + Stage1-HDBSCAN)" = function() {
      sp <- embedder_spec_v2(k = k_max, embedder = "hybrid", cutter = "hdbscan", n_neighbors = nn,
                             estimate_k = TRUE, randomize = TRUE, local_scale = scale_mode,
                             col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_max, n_neighbors = nn, method = "mca_umap",
                               estimate_k = TRUE, oof_refine = TRUE)
      res$clusters$cluster
    },
    "CLARIS Auto-K (Hybrid + Stage1-Leiden)" = function() {
      sp <- embedder_spec_v2(k = k_max, embedder = "hybrid", cutter = "leiden", n_neighbors = nn,
                             estimate_k = TRUE, randomize = TRUE, local_scale = scale_mode,
                             col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_max, n_neighbors = nn, method = "mca_umap",
                               estimate_k = TRUE, oof_refine = TRUE)
      res$clusters$cluster
    },
    "CLARIS Auto-K (Hybrid, no-OOF)" = function() {
      sp <- embedder_spec_v2(k = k_max, embedder = "hybrid", cutter = "genie", n_neighbors = nn,
                             estimate_k = TRUE, randomize = TRUE, local_scale = scale_mode,
                             col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_max, n_neighbors = nn, method = "mca_umap",
                               estimate_k = TRUE, oof_refine = FALSE)
      res$clusters$cluster
    }
  )

  rows <- list()
  for (m_name in names(methods)) {
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    yp <- methods[[m_name]]()
    dt <- proc.time()[["elapsed"]] - t0

    kp <- if (identical(m_name, "PCA(30) + HDBSCAN (minPts=10)")) length(unique(yp[yp > 0L])) else length(unique(yp))
    ari <- compute_ari(y, yp)
    ami <- compute_ami(y, yp)
    am <- compute_match_and_f1(y, yp)
    rows[[length(rows) + 1L]] <- data.frame(
      Dataset = name, Method = m_name, K_true = k_true, K_pred = kp,
      K_err = abs(kp - k_true),
      ARI = round(ari, 4L), AMI = round(ami, 4L),
      MacroF1 = round(am$macro_f1, 4L), MinF1 = round(am$min_f1, 4L),
      Acc_pct = round(am$acc, 2L), Time_s = round(dt, 2L),
      stringsAsFactors = FALSE
    )
    cat(sprintf("  %-36s | K=%2d/%2d (|dK|=%d) | ARI=%6.4f | AMI=%6.4f | MacroF1=%6.4f | %5.2fs\n",
                m_name, kp, k_true, abs(kp - k_true), ari, ami, am$macro_f1, dt))
    flush.console()
  }
  do.call(rbind, rows)
}

summarize_autok_results <- function(all_df) {
  cat("\n================ AUTO-K BIOMEDICAL DISCOVERY SUMMARY ================\n")
  print(all_df, right = FALSE, row.names = FALSE)

  methods <- unique(all_df$Method)
  datasets <- unique(all_df$Dataset)
  M <- length(datasets)
  agg <- do.call(rbind, lapply(methods, function(m) {
    d <- all_df[all_df$Method == m, , drop = FALSE]
    data.frame(
      Method = m,
      Exact_K = sum(d$K_err == 0L),
      Mean_abs_dK = round(mean(d$K_err), 2L),
      Median_ARI = round(stats::median(d$ARI), 4L),
      Median_AMI = round(stats::median(d$AMI), 4L),
      Median_MacroF1 = round(stats::median(d$MacroF1), 4L),
      Mean_ARI = round(mean(d$ARI), 4L),
      Mean_AMI = round(mean(d$AMI), 4L),
      stringsAsFactors = FALSE
    )
  }))
  # Compute ARI Mean Rank
  mat_ari <- matrix(NA_real_, M, length(methods), dimnames = list(datasets, methods))
  for (ds_n in datasets) {
    sub <- all_df[all_df$Dataset == ds_n, , drop = FALSE]
    for (m in methods) mat_ari[ds_n, m] <- sub$ARI[sub$Method == m]
  }
  rk_ari <- t(apply(mat_ari, 1L, function(r) rank(-r, ties.method = "average")))
  agg$ARI_Mean_Rank <- round(colMeans(rk_ari)[agg$Method], 2L)
  agg <- agg[order(agg$ARI_Mean_Rank, agg$Mean_abs_dK), , drop = FALSE]
  rownames(agg) <- NULL
  cat(sprintf("\n--- Auto-K Aggregated Ranking (%d Biomedical Cohorts, Blind k_max=12) ---\n", M))
  print(agg, right = FALSE, row.names = FALSE)
  invisible(agg)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default = NULL) {
    idx <- match(flag, args)
    if (is.na(idx)) return(default)
    if (idx >= length(args) || startsWith(args[idx + 1L], "--")) {
      stop("Missing value for argument: ", flag)
    }
    args[idx + 1L]
  }
  cache_dir <- get_arg("--cache-dir", ".")
  ds_key <- get_arg("--dataset", NULL)
  do_agg <- "--aggregate" %in% args

  dataset_loaders <- list(
    tcga = function() load_tcga_pancan(n_top_genes = 2000L),
    mice = function() load_mice_proteomics(),
    wdbc = function() load_wdbc_clinical(),
    dermatology = function() load_dermatology(),
    ctg = function() load_ctg_obstetric()
  )

  warnings_seen <- character(0)
  withCallingHandlers({
    if (!is.null(ds_key)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      loader <- dataset_loaders[[tolower(ds_key)]]
      if (is.null(loader)) {
        stop("Unknown --dataset: ", ds_key, " (use tcga, mice, wdbc, dermatology, ctg)")
      }
      ds <- loader()
      df <- run_autok_dataset(ds, k_max = 12L, iter = 20L, nn = 15L)
      saveRDS(df, file.path(cache_dir, sprintf("autok_%s.rds", tolower(ds_key))))
    }
    if (do_agg) {
      files <- sort(list.files(cache_dir, pattern = "^autok_.*\\.rds$", full.names = TRUE))
      if (length(files) == 0L) stop("No cached autok_*.rds files found in ", cache_dir)
      all_df <- do.call(rbind, lapply(files, readRDS))
      summarize_autok_results(all_df)
    }
    if (is.null(ds_key) && !do_agg) {
      all_df <- do.call(rbind, lapply(dataset_loaders, function(loader) {
        run_autok_dataset(loader(), k_max = 12L, iter = 20L, nn = 15L)
      }))
      summarize_autok_results(all_df)
    }
  }, warning = function(w) {
    warnings_seen <<- c(warnings_seen, conditionMessage(w))
    cat("WARNING CAPTURED:", conditionMessage(w), "\n")
    invokeRestart("muffleWarning")
  })
  cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
  if (length(warnings_seen) > 0L) stop("Failed zero-warning check.")
}
