#!/usr/bin/env Rscript
# Benchmark: Auto-K (Unknown K) Recovery on Full 60,000-Row MNIST (60,000 x 651, K_true = 10)
# Compares AutoLabeller V2 Auto-K (oof_refine = TRUE/FALSE, k_max = 15 & 20)
# against V1 Auto-K and untuned PCA(50) + SNN + Leiden (res = 1.0).
# Enforces strict zero-warning execution.

suppressPackageStartupMessages({
  library(Matrix)
  library(rnndescent)
  library(igraph)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(xgboost)
})

source("Consensus_with_UMAP_sod.R")
source("Consensus_with_UMAP_v2.R")

warnings_seen <- character(0)

read_gz_vec <- function(url_str, what_type) {
  tf <- tempfile(fileext = ".gz")
  on.exit(unlink(tf), add = TRUE)
  utils::download.file(url_str, destfile = tf, mode = "wb", quiet = TRUE)
  con <- gzfile(tf, open = "rt")
  on.exit(close(con), add = TRUE)
  scan(con, what = what_type, quiet = TRUE)
}

compute_ari <- function(y_true, y_pred) {
  tab <- table(y_true, y_pred)
  n <- sum(tab)
  choose2 <- function(v) sum(as.numeric(v) * (as.numeric(v) - 1.0) / 2.0)
  sum_ij <- choose2(tab)
  sum_i <- choose2(rowSums(tab))
  sum_j <- choose2(colSums(tab))
  tot <- as.numeric(n) * (as.numeric(n) - 1.0) / 2.0
  expected <- (sum_i * sum_j) / tot
  denom <- 0.5 * (sum_i + sum_j) - expected
  if (abs(denom) < 1e-12) return(0.0)
  (sum_ij - expected) / denom
}

compute_nmi <- function(y_true, y_pred) {
  tab <- table(y_true, y_pred)
  n <- sum(tab)
  p_ij <- tab / n
  p_i <- rowSums(p_ij)
  p_j <- colSums(p_ij)
  nz <- which(p_ij > 0, arr.ind = TRUE)
  mi <- sum(p_ij[nz] * log(p_ij[nz] / (p_i[nz[, 1L]] * p_j[nz[, 2L]])))
  h_i <- -sum(p_i[p_i > 0] * log(p_i[p_i > 0]))
  h_j <- -sum(p_j[p_j > 0] * log(p_j[p_j > 0]))
  denom <- 0.5 * (h_i + h_j)
  if (denom < 1e-12) return(0.0)
  max(0.0, min(1.0, mi / denom))
}

compute_accuracy_1to1 <- function(y_true, y_pred) {
  tab <- unclass(table(y_true, y_pred))
  R <- nrow(tab)
  C <- ncol(tab)
  stopifnot(R <= 12L)
  n_states <- bitwShiftL(1L, R)
  dp <- rep(-Inf, n_states)
  dp[1L] <- 0.0
  all_masks <- 0:(n_states - 1L)

  for (j in seq_len(C)) {
    next_dp <- dp
    for (r in seq_len(R)) {
      bit_r <- bitwShiftL(1L, r - 1L)
      valid <- all_masks[bitwAnd(all_masks, bit_r) == 0L]
      cand <- dp[valid + 1L] + tab[r, j]
      dest <- valid + bit_r + 1L
      improve <- cand > next_dp[dest]
      if (any(improve)) {
        next_dp[dest[improve]] <- cand[improve]
      }
    }
    dp <- next_dp
  }
  100.0 * max(dp) / length(y_true)
}

compute_minority_f1 <- function(y_true, y_pred) {
  sizes <- table(y_true)
  min_cls <- names(sizes)[which.min(sizes)]
  is_min <- (y_true == min_cls)
  n_min <- sum(is_min)
  best_f1 <- 0.0
  for (p in unique(y_pred)) {
    is_p <- (y_pred == p)
    tp <- sum(is_min & is_p)
    if (tp > 0L) {
      f1 <- (2.0 * tp) / (n_min + sum(is_p))
      if (f1 > best_f1) best_f1 <- f1
    }
  }
  best_f1
}

evaluate_mnist <- function(y_true, y_pred) {
  stopifnot(length(y_pred) == length(y_true), !anyNA(y_pred))
  yt <- as.character(y_true)
  yp <- as.character(y_pred)
  list(
    K_pred = length(unique(yp)),
    ARI = compute_ari(yt, yp),
    NMI = compute_nmi(yt, yp),
    Acc = compute_accuracy_1to1(yt, yp),
    MinF1 = compute_minority_f1(yt, yp)
  )
}

compute_pca50 <- function(X_mat, scale_cols = FALSE) {
  if (isTRUE(scale_cols)) {
    X_work <- scale(X_mat)
  } else {
    X_work <- X_mat / 255.0
    X_work <- sweep(X_work, 2L, colMeans(X_work), "-")
  }
  sv <- irlba::irlba(X_work, nv = 50L)
  sweep(sv$u, 2L, sv$d, "*")
}

run_snn_leiden_default <- function(Z, knn_k = 20L) {
  N <- nrow(Z)
  nn <- rnndescent::nnd_knn(Z, k = as.integer(knn_k + 1L), n_threads = .default_threads, verbose = FALSE)
  i_idx <- c(seq_len(N), rep(seq_len(N), times = ncol(nn$idx)))
  j_idx <- c(seq_len(N), as.vector(nn$idx))
  B <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1.0, dims = c(N, N))
  B@x[] <- 1.0
  S <- Matrix::tcrossprod(B)
  tril_S <- Matrix::summary(Matrix::tril(S, k = -1L))

  keep <- which(tril_S$x >= 2.0)
  sh <- tril_S$x[keep]
  w <- sh / (2.0 * (knn_k + 1.0) - sh)

  g <- igraph::make_empty_graph(n = N, directed = FALSE)
  el <- as.vector(rbind(tril_S$i[keep], tril_S$j[keep]))
  g <- igraph::add_edges(g, el, weight = w)

  as.integer(igraph::cluster_leiden(
    g,
    objective_function = "modularity",
    weights = igraph::E(g)$weight,
    resolution = 1.0,
    n_iterations = 5L
  )$membership)
}

withCallingHandlers({
  cat("Loading Gagolewski mnist/digits70k (canonical 60,000 train rows) for Auto-K evaluation...\n")
  t_load <- proc.time()[["elapsed"]]
  X70 <- matrix(
    read_gz_vec("https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/mnist/digits70k.data.gz", double()),
    ncol = 784L,
    byrow = TRUE
  )
  y70 <- read_gz_vec("https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/mnist/digits70k.labels0.gz", integer())

  X60_raw <- X70[seq_len(60000L), , drop = FALSE]
  y60 <- y70[seq_len(60000L)]
  rm(X70, y70); gc(FALSE)

  keep_cols <- colSums(X60_raw != 0) >= 10L
  X60 <- X60_raw[, keep_cols, drop = FALSE]
  rm(X60_raw); gc(FALSE)

  cat(sprintf("Loaded MNIST-60K: N=%d, active P=%d (K_true=10) in %.2fs\n\n",
              nrow(X60), ncol(X60), proc.time()[["elapsed"]] - t_load))

  results <- list()
  record_row <- function(m_name, y_pred, elapsed_s) {
    ev <- evaluate_mnist(y60, y_pred)
    row <- data.frame(
      Method = m_name,
      K_pred = ev$K_pred,
      ARI = round(ev$ARI, 4L),
      NMI = round(ev$NMI, 4L),
      Accuracy_pct = round(ev$Acc, 2L),
      Minority_F1 = round(ev$MinF1, 4L),
      Time_s = round(elapsed_s, 2L),
      stringsAsFactors = FALSE
    )
    results[[length(results) + 1L]] <<- row
    cat(sprintf(
      "  %-42s | K=%2d/10 | ARI=%6.4f | NMI=%6.4f | Acc=%5.2f%% | MinF1=%6.4f | %6.2fs\n",
      m_name, ev$K_pred, ev$ARI, ev$NMI, ev$Acc, ev$MinF1, elapsed_s
    ))
    flush.console()
  }

  # 1. PCA(50) + SNN + Leiden (Z-Scaled, res=1.0)
  set.seed(2026L)
  t0 <- proc.time()[["elapsed"]]
  Z_z50 <- compute_pca50(X60, scale_cols = TRUE)
  y_lz <- run_snn_leiden_default(Z_z50, knn_k = 20L)
  record_row("PCA(50) + SNN + Leiden (Z, res=1.0)", y_lz, proc.time()[["elapsed"]] - t0)
  rm(Z_z50); gc(FALSE)

  # 2. PCA(50) + SNN + Leiden (Raw /255, res=1.0)
  set.seed(2026L)
  t0 <- proc.time()[["elapsed"]]
  Z_raw50 <- compute_pca50(X60, scale_cols = FALSE)
  y_lr <- run_snn_leiden_default(Z_raw50, knn_k = 20L)
  record_row("PCA(50) + SNN + Leiden (Raw, res=1.0)", y_lr, proc.time()[["elapsed"]] - t0)
  rm(Z_raw50); gc(FALSE)

  # 3. AutoLabeller V1 (60K, Auto-K k<=15)
  set.seed(2026L)
  t0 <- proc.time()[["elapsed"]]
  sp1 <- clustering_spec(
    k = 15L, gini = 0.3, n_neighbors = 15L,
    randomize = TRUE, recurse = FALSE, estimate_k = TRUE
  )
  ens1 <- build_cluster_ensemble(X60, sp1, iter = 20L, show_progress = FALSE)
  y_v1 <- as.integer(resolve_consensus(ens1, k_final = 15L, n_neighbors = 15L, estimate_k = TRUE)$clusters$cluster)
  record_row("AutoLabeller V1 (60K, Auto-K k<=15)", y_v1, proc.time()[["elapsed"]] - t0)
  rm(ens1); gc(FALSE)

  # 4 & 5. AutoLabeller V2 (60K, Auto-K k<=15): no-OOF vs OOF
  set.seed(2026L)
  t0 <- proc.time()[["elapsed"]]
  sp2_15 <- clustering_spec_v2(
    k = 15L, gini = 0.3, n_neighbors = 15L,
    randomize = TRUE, recurse = FALSE, estimate_k = TRUE, mst_M = 2L
  )
  ens2_15 <- build_cluster_ensemble_v2(X60, sp2_15, iter = 20L, show_progress = FALSE)
  t_ens2_15 <- proc.time()[["elapsed"]] - t0

  set.seed(2026L)
  t0 <- proc.time()[["elapsed"]]
  y_v2_15_no <- as.integer(resolve_consensus(
    ens2_15, k_final = 15L, n_neighbors = 15L,
    estimate_k = TRUE, method = "mca_umap", oof_refine = FALSE
  )$clusters$cluster)
  record_row("AutoLabeller V2 (60K, Auto-K k<=15, no-OOF)", y_v2_15_no, t_ens2_15 + (proc.time()[["elapsed"]] - t0))

  set.seed(2026L)
  t0 <- proc.time()[["elapsed"]]
  y_v2_15_oof <- as.integer(resolve_consensus(
    ens2_15, k_final = 15L, n_neighbors = 15L,
    estimate_k = TRUE, method = "mca_umap", oof_refine = TRUE
  )$clusters$cluster)
  record_row("AutoLabeller V2 (60K, Auto-K k<=15, OOF)", y_v2_15_oof, t_ens2_15 + (proc.time()[["elapsed"]] - t0))
  rm(ens2_15); gc(FALSE)

  # 6. AutoLabeller V2 (60K, Auto-K k<=20, OOF)
  set.seed(2026L)
  t0 <- proc.time()[["elapsed"]]
  sp2_20 <- clustering_spec_v2(
    k = 20L, gini = 0.3, n_neighbors = 15L,
    randomize = TRUE, recurse = FALSE, estimate_k = TRUE, mst_M = 2L
  )
  ens2_20 <- build_cluster_ensemble_v2(X60, sp2_20, iter = 20L, show_progress = FALSE)
  y_v2_20_oof <- as.integer(resolve_consensus(
    ens2_20, k_final = 20L, n_neighbors = 15L,
    estimate_k = TRUE, method = "mca_umap", oof_refine = TRUE
  )$clusters$cluster)
  record_row("AutoLabeller V2 (60K, Auto-K k<=20, OOF)", y_v2_20_oof, proc.time()[["elapsed"]] - t0)

  board <- do.call(rbind, results)
  board <- board[order(-board$ARI, -board$Accuracy_pct), , drop = FALSE]
  rownames(board) <- NULL
  cat("\n================ MNIST 60,000-ROW AUTO-K LEADERBOARD ================\n")
  print(board, right = FALSE, row.names = FALSE)
}, warning = function(w) {
  msg <- conditionMessage(w)
  warnings_seen <<- c(warnings_seen, msg)
  cat(sprintf("WARNING CAPTURED: %s\n", msg))
  invokeRestart("muffleWarning")
})

cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
if (length(warnings_seen) > 0L) {
  stop("benchmark_mnist_60k_autok.R failed strict zero-warning check.")
}
