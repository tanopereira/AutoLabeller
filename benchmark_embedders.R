#!/usr/bin/env Rscript
# Benchmark: Zero-Python Embedder Modularity Inside AutoLabeller
# Compares UMAP (uwot), Pure-C++ PaCMAP (Rcpp + rnndescent), Self-Tuning Diffusion Maps (RSpectra),
# and Hybrid Multi-Embedder Consensus (UMAP + PaCMAP + Diffusion) across 4 tabular/geometric sets
# plus 10x Genomics PBMC 3k sparse dgCMatrix (strict zero-warning enforcement).

suppressPackageStartupMessages({
  library(Matrix)
  library(rnndescent)
  library(RSpectra)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(lumbermark)
  library(xgboost)
})

source("Consensus_with_UMAP_v2.R")
source("embedders_native.R")

warnings_seen <- character(0)

# -----------------------------------------------------------------------------
# 1. Safe Loaders & Metrics
# -----------------------------------------------------------------------------

read_gz_lines <- function(url_str) {
  tf <- tempfile(fileext = ".gz")
  on.exit(unlink(tf), add = TRUE)
  utils::download.file(url_str, destfile = tf, mode = "wb", quiet = TRUE)
  con <- gzfile(tf, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines[!grepl("^\\s*#", lines) & nzchar(trimws(lines))]
}

load_gagolewski <- function(suite, name) {
  base_url <- sprintf("https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/%s/%s", suite, name)
  x_lines <- read_gz_lines(paste0(base_url, ".data.gz"))
  sep_char <- if (grepl(",", x_lines[1L], fixed = TRUE)) "," else ""
  df <- utils::read.table(text = x_lines, header = FALSE, sep = sep_char, stringsAsFactors = FALSE)
  colnames(df) <- paste0("V", seq_len(ncol(df)))
  keep <- vapply(df, function(col) {
    v <- if (is.numeric(col)) col else as.numeric(as.character(col))
    s <- stats::sd(v, na.rm = TRUE)
    !is.na(s) && s > 1e-12
  }, logical(1L))
  y <- as.integer(trimws(read_gz_lines(paste0(base_url, ".labels0.gz"))))
  list(X = df[, keep, drop = FALSE], y_true = y)
}

make_nested_micro <- function(seed = 2026L) {
  set.seed(seed)
  macro1 <- cbind(rnorm(600L, 0, 1), rnorm(600L, 0, 1), matrix(rnorm(600L * 16L, 0, 1), 600L, 16L))
  macro2 <- cbind(rnorm(250L, 12, 1), rnorm(250L, 0, 1), matrix(rnorm(250L * 16L, 0, 1), 250L, 16L))
  m1 <- cbind(rnorm(50L, -10, 0.4), rnorm(50L, 0, 0.4), rnorm(50L, 0, 0.25), rnorm(50L, 0, 0.25), matrix(rnorm(50L * 14L, 0, 1), 50L, 14L))
  m2 <- cbind(rnorm(50L, -10, 0.4), rnorm(50L, 0, 0.4), rnorm(50L, 0.85, 0.25), rnorm(50L, 0, 0.25), matrix(rnorm(50L * 14L, 0, 1), 50L, 14L))
  m3 <- cbind(rnorm(50L, -10, 0.4), rnorm(50L, 0, 0.4), rnorm(50L, 0.425, 0.25), rnorm(50L, 0.85, 0.25), matrix(rnorm(50L * 14L, 0, 1), 50L, 14L))
  X <- rbind(macro1, macro2, m1, m2, m3)
  X[, 5:18] <- X[, 5:18] * 4.0
  df <- as.data.frame(X)
  colnames(df) <- paste0("F", seq_len(ncol(df)))
  y <- c(rep(1L, 600L), rep(2L, 250L), rep(3L, 50L), rep(4L, 50L), rep(5L, 50L))
  list(X = df, y_true = y)
}

load_pbmc3k_hvg <- function() {
  url_tar <- "https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
  tf <- tempfile(fileext = ".tar.gz")
  exdir <- tempfile(pattern = "pbmc3k_emb_")
  dir.create(exdir, recursive = TRUE)
  on.exit(unlink(tf), add = TRUE)
  on.exit(unlink(exdir, recursive = TRUE), add = TRUE)
  utils::download.file(url_tar, destfile = tf, mode = "wb", quiet = TRUE)
  utils::untar(tf, exdir = exdir)
  base_dir <- file.path(exdir, "filtered_gene_bc_matrices", "hg19")
  M <- Matrix::readMM(file.path(base_dir, "matrix.mtx"))
  con_g <- file(file.path(base_dir, "genes.tsv"), open = "rt")
  on.exit(close(con_g), add = TRUE)
  gene_sym <- vapply(strsplit(readLines(con_g, warn = FALSE), "\t", fixed = TRUE), `[`, character(1L), 2L)
  X_cg <- methods::as(Matrix::t(M), "CsparseMatrix")
  colnames(X_cg) <- make.unique(gene_sym)

  n_genes <- Matrix::rowSums(X_cg > 0)
  mt_cols <- grep("^MT-", colnames(X_cg))
  pct_mt <- 100.0 * Matrix::rowSums(X_cg[, mt_cols, drop = FALSE]) / pmax(1.0, Matrix::rowSums(X_cg))
  X_qc <- X_cg[(n_genes >= 200L) & (n_genes <= 2500L) & (pct_mt < 5.0), , drop = FALSE]
  canon <- c("CD3D", "IL7R", "CCR7", "S100A4", "CD8A", "MS4A1", "CD79A", "CD14", "LYZ", "S100A9", "FCGR3A", "MS4A7", "GNLY", "NKG7", "FCER1A", "CST3", "PPBP", "PF4")
  select_hvg_sparse(X_qc, n_top = 2000L, scale_factor = 10000, keep_features = canon)
}

compute_ari <- function(y_true, y_pred) {
  tab <- table(y_true, y_pred)
  n <- sum(tab)
  c2 <- function(v) sum(as.numeric(v) * (as.numeric(v) - 1.0) / 2.0)
  sij <- c2(tab); si <- c2(rowSums(tab)); sj <- c2(colSums(tab))
  tot <- as.numeric(n) * (as.numeric(n) - 1.0) / 2.0
  ex <- (si * sj) / tot
  den <- 0.5 * (si + sj) - ex
  if (abs(den) < 1e-12) 0.0 else (sij - ex) / den
}

compute_nmi <- function(y_true, y_pred) {
  tab <- table(y_true, y_pred)
  n <- sum(tab)
  pij <- tab / n; pi <- rowSums(pij); pj <- colSums(pij)
  nz <- which(pij > 0, arr.ind = TRUE)
  mi <- sum(pij[nz] * log(pij[nz] / (pi[nz[, 1L]] * pj[nz[, 2L]])))
  hi <- -sum(pi[pi > 0] * log(pi[pi > 0])); hj <- -sum(pj[pj > 0] * log(pj[pj > 0]))
  den <- 0.5 * (hi + hj)
  if (den < 1e-12) 0.0 else max(0.0, min(1.0, mi / den))
}

best_cluster_f1 <- function(mask_true, y_pred) {
  n_pos <- sum(mask_true)
  if (n_pos == 0L) return(0.0)
  best <- 0.0
  for (cl in unique(y_pred)) {
    is_c <- (y_pred == cl)
    tp <- sum(mask_true & is_c)
    if (tp > 0L) {
      f1 <- (2.0 * tp) / (n_pos + sum(is_c))
      if (f1 > best) best <- f1
    }
  }
  best
}

# -----------------------------------------------------------------------------
# 2. Guarded Unit Checks + 5-Dataset Embedder Comparison
# -----------------------------------------------------------------------------

withCallingHandlers({
  cat("=== Unit Check: Direct PaCMAP & Diffusion Maps in ceiling(log2(D)) Space ===\n")
  set.seed(42L)
  iris_m <- as.matrix(iris[, 1:4])
  e_pm <- pacmap_embed(iris_m, n_components = 3L, n_neighbors = 10L, seed = 42L)
  e_df <- diffusion_embed(iris_m, n_components = 3L, n_neighbors = 15L)
  stopifnot(nrow(e_pm) == 150L, ncol(e_pm) == 3L, all(is.finite(e_pm)))
  stopifnot(nrow(e_df) == 150L, ncol(e_df) == 3L, all(is.finite(e_df)))
  cat("PASS: Pure-C++ PaCMAP and RSpectra Diffusion Maps verified (0 Python)\n\n")

  embedders <- c("umap", "pacmap", "diffusion", "hybrid")

  # Part A: 4 Tabular / Geometric Datasets
  ds_specs <- list(
    list(name = "fcps/chainlink", loader = function() load_gagolewski("fcps", "chainlink"), cutter = "genie", scale = "none"),
    list(name = "sipu/unbalance", loader = function() load_gagolewski("sipu", "unbalance"), cutter = "lumbermark", scale = "none"),
    list(name = "uci/wdbc",       loader = function() load_gagolewski("uci", "wdbc"),       cutter = "genie", scale = "robust"),
    list(name = "Nested_Micro",   loader = function() make_nested_micro(2026L),             cutter = "lumbermark", scale = "robust_bimodal")
  )

  tab_rows <- list()
  for (sp in ds_specs) {
    ds <- sp$loader()
    df <- ds$X
    y_true <- ds$y_true
    mask <- which(y_true > 0L)
    k_t <- length(unique(y_true[mask]))
    cat(sprintf("=== Dataset: %s (N=%d, P=%d, K=%d | cutter=%s, scale=%s) ===\n",
                sp$name, nrow(df), ncol(df), k_t, sp$cutter, sp$scale))

    for (emb_name in embedders) {
      set.seed(2026L)
      t0 <- proc.time()[["elapsed"]]
      es <- embedder_spec_v2(
        k = k_t, embedder = emb_name, cutter = sp$cutter,
        n_neighbors = 15L, randomize = TRUE, local_scale = sp$scale,
        col_subsample = if (ncol(df) >= 10L) 0.85 else 1.0, mst_M = 2L
      )
      ens <- build_cluster_ensemble_v2(df, es, iter = 20L, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_t, n_neighbors = 15L, method = "mca_umap", oof_refine = FALSE)
      dt <- proc.time()[["elapsed"]] - t0

      yp <- res$clusters$cluster
      ari <- compute_ari(y_true[mask], yp[mask])
      nmi <- compute_nmi(y_true[mask], yp[mask])
      tab_rows[[length(tab_rows) + 1L]] <- data.frame(
        Dataset = sp$name, Embedder = emb_name, ARI = round(ari, 4L),
        NMI = round(nmi, 4L), Time_s = round(dt, 2L), stringsAsFactors = FALSE
      )
      cat(sprintf("  %-10s | ARI=%6.4f | NMI=%6.4f | %5.2fs\n", emb_name, ari, nmi, dt))
      flush.console()
    }
  }

  tab_df <- do.call(rbind, tab_rows)
  cat("\n================ 4-DATASET MEAN EMBEDDER SUMMARY ================\n")
  agg <- do.call(rbind, lapply(embedders, function(e) {
    d <- tab_df[tab_df$Embedder == e, , drop = FALSE]
    data.frame(
      Embedder = e,
      Mean_ARI = round(mean(d$ARI), 4L),
      Mean_NMI = round(mean(d$NMI), 4L),
      Mean_Time_s = round(mean(d$Time_s), 2L),
      stringsAsFactors = FALSE
    )
  }))
  agg <- agg[order(-agg$Mean_ARI), , drop = FALSE]
  print(agg, right = FALSE, row.names = FALSE)

  # Part B: 10x Genomics PBMC 3k Sparse dgCMatrix
  cat("\n=== Dataset: 10x Genomics PBMC 3k Sparse dgCMatrix (K=9, Lumbermark) ===\n")
  X_hvg <- load_pbmc3k_hvg()
  g_vec <- function(sym) as.numeric(X_hvg[, sym])
  lineage_masks <- list(
    B_cell        = (g_vec("MS4A1") > 1.0) & (g_vec("CD79A") > 1.0),
    CD14_Mono     = (g_vec("CD14") > 1.0) & (g_vec("LYZ") > 2.5) & (g_vec("FCGR3A") < 1.0),
    FCGR3A_Mono   = (g_vec("FCGR3A") > 1.5) & (g_vec("MS4A7") > 1.0),
    NK_cell       = (g_vec("GNLY") > 2.0) & (g_vec("NKG7") > 2.0) & (g_vec("CD3D") == 0),
    CD8_T         = (g_vec("CD3D") > 1.0) & (g_vec("CD8A") > 1.0),
    CD4_T         = (g_vec("CD3D") > 1.0) & (g_vec("IL7R") > 1.0) & (g_vec("CD8A") == 0),
    DC_rare       = (g_vec("FCER1A") > 1.0) & (g_vec("CST3") > 2.0),
    Platelet_rare = (g_vec("PPBP") > 1.5) & (g_vec("PF4") > 1.0)
  )

  pbmc_rows <- list()
  for (emb_name in embedders) {
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    es <- embedder_spec_v2(
      k = 9L, embedder = emb_name, cutter = "lumbermark",
      min_cluster_size = 5L, min_cluster_factor = 0.003,
      n_neighbors = 15L, randomize = TRUE, col_subsample = 0.85, mst_M = 2L
    )
    ens <- build_cluster_ensemble_v2(X_hvg, es, iter = 20L, show_progress = FALSE)
    res <- resolve_consensus(ens, k_final = 9L, n_neighbors = 15L, method = "mca_umap", oof_refine = TRUE)
    dt <- proc.time()[["elapsed"]] - t0

    yp <- res$clusters$cluster
    f1s <- vapply(lineage_masks, best_cluster_f1, numeric(1L), y_pred = yp)
    pbmc_rows[[length(pbmc_rows) + 1L]] <- data.frame(
      Embedder = emb_name,
      Mean_F1 = round(mean(f1s), 4L),
      Rare_F1 = round(mean(f1s[c("DC_rare", "Platelet_rare")]), 4L),
      Platelet_F1 = round(f1s[["Platelet_rare"]], 4L),
      DC_F1 = round(f1s[["DC_rare"]], 4L),
      B_F1 = round(f1s[["B_cell"]], 4L),
      NK_F1 = round(f1s[["NK_cell"]], 4L),
      Time_s = round(dt, 2L),
      stringsAsFactors = FALSE
    )
    cat(sprintf(
      "  %-10s | MeanF1=%.4f | RareF1=%.4f (Plt=%.3f, DC=%.3f, B=%.3f, NK=%.3f) | %5.2fs\n",
      emb_name, mean(f1s), mean(f1s[c("DC_rare", "Platelet_rare")]),
      f1s[["Platelet_rare"]], f1s[["DC_rare"]], f1s[["B_cell"]], f1s[["NK_cell"]], dt
    ))
    flush.console()
  }

  cat("\n================ PBMC 3K EMBEDDER LEADERBOARD ================\n")
  print(do.call(rbind, pbmc_rows), right = FALSE, row.names = FALSE)

}, warning = function(w) {
  msg <- conditionMessage(w)
  warnings_seen <<- c(warnings_seen, msg)
  cat(sprintf("WARNING CAPTURED: %s\n", msg))
  invokeRestart("muffleWarning")
})

cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
if (length(warnings_seen) > 0L) {
  stop("benchmark_embedders.R failed strict zero-warning check.")
}
