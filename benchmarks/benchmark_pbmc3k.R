#!/usr/bin/env Rscript
# Single-Cell Biological Validation: 10x Genomics PBMC 3k (2,700 cells x 32,738 sparse genes)
# Demonstrates native dgCMatrix support, rare cell-type recovery (Platelets ~0.5%, DCs ~1.2%),
# O(N * iter * K) bootstrap stability / transitional cell uncertainty, Global & Contrastive
# Sibling TreeSHAP marker discovery, and auditable IF-THEN gating rule induction.
# Enforces strict zero-warning execution.

suppressPackageStartupMessages({
  library(Matrix)
  library(rnndescent)
  library(igraph)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(lumbermark)
  library(xgboost)
  library(claris)
})

# -----------------------------------------------------------------------------
# 1. Load 10x Genomics PBMC 3k Sparse Matrix (Zero-Warning Safe)
# -----------------------------------------------------------------------------

load_pbmc3k_counts <- function() {
  url_tar <- "https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
  tf <- tempfile(fileext = ".tar.gz")
  exdir <- tempfile(pattern = "pbmc3k_")
  dir.create(exdir, recursive = TRUE)
  on.exit(unlink(tf), add = TRUE)
  on.exit(unlink(exdir, recursive = TRUE), add = TRUE)

  utils::download.file(url_tar, destfile = tf, mode = "wb", quiet = TRUE)
  utils::untar(tf, exdir = exdir)

  base_dir <- file.path(exdir, "filtered_gene_bc_matrices", "hg19")
  M <- Matrix::readMM(file.path(base_dir, "matrix.mtx"))

  con_g <- file(file.path(base_dir, "genes.tsv"), open = "rt")
  on.exit(close(con_g), add = TRUE)
  gene_lines <- readLines(con_g, warn = FALSE)
  gene_sym <- vapply(strsplit(gene_lines, "\t", fixed = TRUE), function(z) z[2L], character(1L))

  con_b <- file(file.path(base_dir, "barcodes.tsv"), open = "rt")
  on.exit(close(con_b), add = TRUE)
  barcodes <- readLines(con_b, warn = FALSE)

  X_cells_genes <- methods::as(Matrix::t(M), "CsparseMatrix")
  rownames(X_cells_genes) <- barcodes
  colnames(X_cells_genes) <- make.unique(gene_sym)
  X_cells_genes
}

best_cluster_f1 <- function(mask_true, y_pred) {
  n_pos <- sum(mask_true)
  if (n_pos == 0L) return(NA_real_)
  best_f1 <- 0.0
  for (cl in unique(y_pred)) {
    is_c <- (y_pred == cl)
    tp <- sum(mask_true & is_c)
    if (tp > 0L) {
      f1 <- (2.0 * tp) / (n_pos + sum(is_c))
      if (f1 > best_f1) best_f1 <- f1
    }
  }
  best_f1
}

run_pca_snn_leiden_sparse <- function(X_sp, res = 0.5, n_pcs = 30L, knn_k = 20L) {
  # Standard Seurat-style Z-scaled HVG PCA -> 20-NN Jaccard SNN -> Leiden
  X_d <- as.matrix(X_sp)
  sds <- apply(X_d, 2L, stats::sd)
  keep <- which(is.finite(sds) & sds > 1e-8)
  X_z <- scale(X_d[, keep, drop = FALSE])
  X_z[X_z > 10] <- 10
  X_z[X_z < -10] <- -10
  sv <- irlba::irlba(X_z, nv = as.integer(n_pcs))
  Z <- sweep(sv$u, 2L, sv$d, "*")

  N <- nrow(Z)
  n_thr <- parallel::detectCores()
  if (is.na(n_thr) || n_thr < 1L) n_thr <- 1L
  nn <- rnndescent::nnd_knn(Z, k = as.integer(knn_k + 1L), n_threads = as.integer(n_thr), verbose = FALSE)
  i_idx <- c(seq_len(N), rep(seq_len(N), times = ncol(nn$idx)))
  j_idx <- c(seq_len(N), as.vector(nn$idx))
  B <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1.0, dims = c(N, N))
  B@x[] <- 1.0
  S <- Matrix::tcrossprod(B)
  tril_S <- Matrix::summary(Matrix::tril(S, k = -1L))
  kp <- which(tril_S$x >= 2.0)
  sh <- tril_S$x[kp]
  w <- sh / (2.0 * (knn_k + 1.0) - sh)

  g <- igraph::make_empty_graph(n = N, directed = FALSE)
  el <- as.vector(rbind(tril_S$i[kp], tril_S$j[kp]))
  g <- igraph::add_edges(g, el, weight = w)

  as.integer(igraph::cluster_leiden(
    g,
    objective_function = "modularity",
    weights = igraph::E(g)$weight,
    resolution = res,
    n_iterations = 5L
  )$membership)
}

# -----------------------------------------------------------------------------
# 2. Guarded Execution & Biological Evaluation
# -----------------------------------------------------------------------------

if (sys.nframe() == 0L) {
  warnings_seen <- character(0)
  withCallingHandlers({
    cat("Downloading and loading 10x Genomics PBMC 3k sparse counts...\n")
    t0 <- proc.time()[["elapsed"]]
    counts <- load_pbmc3k_counts()
    cat(sprintf(
      "Raw PBMC 3k: %d cells x %d genes | nnz=%d (%.2f%% sparse) in %.2fs\n",
      nrow(counts), ncol(counts), length(counts@x),
      100.0 * (1.0 - length(counts@x) / (as.numeric(nrow(counts)) * ncol(counts))),
      proc.time()[["elapsed"]] - t0
    ))

    # Standard Seurat/Scanpy PBMC 3k QC
    n_genes <- Matrix::rowSums(counts > 0)
    mt_cols <- grep("^MT-", colnames(counts))
    pct_mt <- 100.0 * Matrix::rowSums(counts[, mt_cols, drop = FALSE]) / pmax(1.0, Matrix::rowSums(counts))
    keep_cells <- (n_genes >= 200L) & (n_genes <= 2500L) & (pct_mt < 5.0)
    counts_qc <- counts[keep_cells, , drop = FALSE]

    canonical_genes <- c(
      "CD3D", "IL7R", "CCR7", "S100A4", "CD8A", "MS4A1", "CD79A",
      "CD14", "LYZ", "S100A9", "FCGR3A", "MS4A7", "GNLY", "NKG7",
      "FCER1A", "CST3", "PPBP", "PF4"
    )
    X_hvg <- select_hvg_sparse(counts_qc, n_top = 2000L, scale_factor = 10000, keep_features = canonical_genes)
    cat(sprintf(
      "Post-QC HVG sparse matrix: %d cells x %d genes (class=%s, %.2f%% sparse)\n",
      nrow(X_hvg), ncol(X_hvg), class(X_hvg)[1L],
      100.0 * (1.0 - length(X_hvg@x) / (as.numeric(nrow(X_hvg)) * ncol(X_hvg)))
    ))

    # Objective canonical marker-gated lineage masks
    g_vec <- function(sym) as.numeric(X_hvg[, sym])
    lineage_masks <- list(
      B_cell       = (g_vec("MS4A1") > 1.0) & (g_vec("CD79A") > 1.0),
      CD14_Mono    = (g_vec("CD14") > 1.0) & (g_vec("LYZ") > 2.5) & (g_vec("FCGR3A") < 1.0),
      FCGR3A_Mono  = (g_vec("FCGR3A") > 1.5) & (g_vec("MS4A7") > 1.0),
      NK_cell      = (g_vec("GNLY") > 2.0) & (g_vec("NKG7") > 2.0) & (g_vec("CD3D") == 0),
      CD8_T        = (g_vec("CD3D") > 1.0) & (g_vec("CD8A") > 1.0),
      CD4_T        = (g_vec("CD3D") > 1.0) & (g_vec("IL7R") > 1.0) & (g_vec("CD8A") == 0),
      DC_rare      = (g_vec("FCER1A") > 1.0) & (g_vec("CST3") > 2.0),
      Platelet_rare = (g_vec("PPBP") > 1.5) & (g_vec("PF4") > 1.0)
    )
    cat("\nCanonical Marker-Gated Population Counts:\n")
    for (nm in names(lineage_masks)) {
      cnt <- sum(lineage_masks[[nm]])
      cat(sprintf("  %-14s: %4d cells (%5.2f%%)\n", nm, cnt, 100.0 * cnt / nrow(X_hvg)))
    }

    # Run 4 clustering pipelines on sparse X_hvg
    cat("\n=== Running 4 Single-Cell Clustering Pipelines on Sparse PBMC 3k ===\n")
    eval_rows <- list()
    record_method <- function(name, y_pred, dt) {
      f1s <- vapply(lineage_masks, best_cluster_f1, numeric(1L), y_pred = y_pred)
      mean_all <- mean(f1s)
      mean_rare <- mean(f1s[c("DC_rare", "Platelet_rare")])
      row <- data.frame(
        Method = name,
        K_pred = length(unique(y_pred)),
        Mean_F1 = round(mean_all, 4L),
        Rare_F1 = round(mean_rare, 4L),
        Platelet_F1 = round(f1s[["Platelet_rare"]], 4L),
        DC_F1 = round(f1s[["DC_rare"]], 4L),
        B_F1 = round(f1s[["B_cell"]], 4L),
        FCGR3A_F1 = round(f1s[["FCGR3A_Mono"]], 4L),
        NK_F1 = round(f1s[["NK_cell"]], 4L),
        Time_s = round(dt, 2L),
        stringsAsFactors = FALSE
      )
      cat(sprintf(
        "  %-42s | K=%2d | MeanF1=%.4f | RareF1=%.4f (Plt=%.3f, DC=%.3f) | %.2fs\n",
        name, row$K_pred, row$Mean_F1, row$Rare_F1, row$Platelet_F1, row$DC_F1, dt
      ))
      flush.console()
      row
    }

    # 1. PCA(30) + SNN + Leiden (res=0.5)
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    y_l05 <- run_pca_snn_leiden_sparse(X_hvg, res = 0.5, n_pcs = 30L, knn_k = 20L)
    eval_rows[[length(eval_rows) + 1L]] <- record_method("PCA(30) + SNN + Leiden (res=0.5)", y_l05, proc.time()[["elapsed"]] - t0)

    # 2. PCA(30) + SNN + Leiden (res=1.0)
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    y_l10 <- run_pca_snn_leiden_sparse(X_hvg, res = 1.0, n_pcs = 30L, knn_k = 20L)
    eval_rows[[length(eval_rows) + 1L]] <- record_method("PCA(30) + SNN + Leiden (res=1.0)", y_l10, proc.time()[["elapsed"]] - t0)

    # 3. CLARIS V2 (Sparse Genie+, Auto-K k<=12, OOF)
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    sp_g <- clustering_spec_v2(
      k = 12L, gini = 0.3, n_neighbors = 15L,
      randomize = TRUE, recurse = FALSE, estimate_k = TRUE, mst_M = 2L
    )
    ens_g <- build_cluster_ensemble_v2(X_hvg, sp_g, iter = 25L, show_progress = FALSE)
    res_g <- resolve_consensus(
      ens_g, k_final = 12L, n_neighbors = 15L,
      estimate_k = TRUE, method = "mca_umap", oof_refine = TRUE
    )
    eval_rows[[length(eval_rows) + 1L]] <- record_method("CLARIS V2 (Sparse Genie+, Auto-K)", res_g$clusters$cluster, proc.time()[["elapsed"]] - t0)

    # 4. CLARIS V2 (Sparse Lumbermark, K=9, OOF)
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    sp_l <- lumbermark_spec_v2(
      k = 9L, min_cluster_size = 5L, min_cluster_factor = 0.003,
      n_neighbors = 15L, randomize = TRUE, recurse = FALSE, estimate_k = FALSE, mst_M = 2L
    )
    ens_l <- build_cluster_ensemble_v2(X_hvg, sp_l, iter = 25L, show_progress = FALSE)
    res_l <- resolve_consensus(
      ens_l, k_final = 9L, n_neighbors = 15L,
      estimate_k = FALSE, method = "mca_umap", oof_refine = TRUE
    )
    eval_rows[[length(eval_rows) + 1L]] <- record_method("CLARIS V2 (Sparse Lumbermark, K=9)", res_l$clusters$cluster, proc.time()[["elapsed"]] - t0)

    cat("\n================ PBMC 3K LINEAGE RECOVERY TABLE ================\n")
    print(do.call(rbind, eval_rows), right = FALSE, row.names = FALSE)

    # 3. Explanatory Deep-Dive on CLARIS V2 (Sparse Lumbermark, K=9)
    cat("\n=== Explanatory Analysis: CLARIS V2 (Sparse Lumbermark, K=9) ===\n")
    y_best <- res_l$clusters$cluster
    lvls <- sort(unique(y_best))

    # Map each cluster to its dominant canonical lineage
    dom_map <- character(length(lvls))
    names(dom_map) <- as.character(lvls)
    for (cl in lvls) {
      is_c <- (y_best == cl)
      scores <- vapply(lineage_masks, function(m) {
        tp <- sum(m & is_c)
        if (tp == 0L) 0.0 else (2.0 * tp) / (sum(m) + sum(is_c))
      }, numeric(1L))
      best_nm <- names(scores)[which.max(scores)]
      dom_map[as.character(cl)] <- sprintf("%s (F1=%.2f)", best_nm, max(scores))
    }

    # 3a. Bootstrap Stability & Transition Uncertainty
    t_st <- proc.time()[["elapsed"]]
    stab <- compute_cluster_stability(res_l)
    dt_st <- proc.time()[["elapsed"]] - t_st
    stab_df <- as.data.frame(stab$cluster_summary)
    stab_df$dominant_lineage <- dom_map[as.character(stab_df$cluster)]
    stab_df$mean_stability <- round(stab_df$mean_stability, 4L)
    stab_df$median_margin <- round(stab_df$median_margin, 4L)
    stab_df$pct_transitional <- round(stab_df$pct_transitional, 1L)
    cat(sprintf("\n--- Per-Cluster Bootstrap Stability (computed in %.3fs) ---\n", dt_st))
    print(stab_df, right = FALSE, row.names = FALSE)

    # 3b. Global & Contrastive Sibling TreeSHAP
    t_sh <- proc.time()[["elapsed"]]
    shap_exp <- explain_clusters_shap(res_l, top_n = 4L)
    dt_sh <- proc.time()[["elapsed"]] - t_sh
    cat(sprintf("\n--- Global & Contrastive Sibling TreeSHAP (computed in %.2fs) ---\n", dt_sh))
    print(shap_exp, top_k = 3L)

    # 3c. Auditable IF-THEN Marker Gating Rules
    t_rl <- proc.time()[["elapsed"]]
    rules_obj <- extract_cluster_rules(res_l, max_depth = 2L, min_support = 5L)
    dt_rl <- proc.time()[["elapsed"]] - t_rl
    rules_df <- as.data.frame(rules_obj$rules)
    rules_df$dominant_lineage <- dom_map[as.character(rules_df$cluster)]
    rules_df$precision <- round(rules_df$precision, 3L)
    rules_df$recall <- round(rules_df$recall, 3L)
    rules_df$f1 <- round(rules_df$f1, 3L)
    cat(sprintf("\n--- Induced 1-2 Gene Gating Rules (computed in %.2fs) ---\n", dt_rl))
    print(rules_df, right = FALSE, row.names = FALSE)

  }, warning = function(w) {
    msg <- conditionMessage(w)
    warnings_seen <<- c(warnings_seen, msg)
    cat(sprintf("WARNING CAPTURED: %s\n", msg))
    invokeRestart("muffleWarning")
  })

  cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
  if (length(warnings_seen) > 0L) {
    stop("benchmark_pbmc3k.R failed strict zero-warning check.")
  }
}
