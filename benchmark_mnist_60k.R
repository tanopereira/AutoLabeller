#!/usr/bin/env Rscript
# Benchmark: Full 60,000-Row MNIST (60,000 x 784, K = 10)
# Head-to-head comparison of AutoLabeller (V1 & V2) vs. PCA+KMeans, PCA+Genie, and PCA+SNN+Leiden
# Enforces strict zero-warning execution (no suppressWarnings, clean gzfile closing).

suppressPackageStartupMessages({
  library(Matrix)
  library(rnndescent)
  library(igraph)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(lumbermark)
})

source("Consensus_with_UMAP_sod.R")
source("Consensus_with_UMAP_v2.R")

warnings_seen <- character(0)

# -----------------------------------------------------------------------------
# 1. Evaluation Metrics & Safe Gzip Loader
# -----------------------------------------------------------------------------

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

# Exact 1-to-1 max-weight bipartite matching over R <= 10 true classes vs C clusters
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

# -----------------------------------------------------------------------------
# 2. Fast PCA & SNN+Leiden Helpers for 60K Rows
# -----------------------------------------------------------------------------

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

build_snn_graph <- function(Z, knn_k = 20L) {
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
  igraph::add_edges(g, el, weight = w)
}

run_leiden_on_graph <- function(g, k_target = 10L, res_grid = NULL) {
  run_at <- function(r) {
    as.integer(igraph::cluster_leiden(
      g,
      objective_function = "modularity",
      weights = igraph::E(g)$weight,
      resolution = r,
      n_iterations = 5L
    )$membership)
  }

  if (is.null(res_grid)) {
    return(run_at(1.0))
  }

  best_memb <- NULL
  best_diff <- Inf
  best_dist1 <- Inf
  for (r in res_grid) {
    memb <- run_at(r)
    k_got <- length(unique(memb))
    d_k <- abs(k_got - k_target)
    d_1 <- abs(r - 1.0)
    if (d_k < best_diff || (d_k == best_diff && d_1 < best_dist1)) {
      best_diff <- d_k
      best_dist1 <- d_1
      best_memb <- memb
    }
  }
  best_memb
}

# -----------------------------------------------------------------------------
# 3. Main Guarded Benchmark Execution
# -----------------------------------------------------------------------------

withCallingHandlers({
  cat("Loading Gagolewski mnist/digits70k (taking canonical 60,000 train rows)...\n")
  t_load <- proc.time()[["elapsed"]]
  X70 <- matrix(
    read_gz_vec("https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/mnist/digits70k.data.gz", double()),
    ncol = 784L,
    byrow = TRUE
  )
  y70 <- read_gz_vec("https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/mnist/digits70k.labels0.gz", integer())

  X60_raw <- X70[seq_len(60000L), , drop = FALSE]
  y60 <- y70[seq_len(60000L)]
  rm(X70, y70)
  gc(FALSE)

  keep_cols <- colSums(X60_raw != 0) >= 10L
  X60 <- X60_raw[, keep_cols, drop = FALSE]
  rm(X60_raw)
  gc(FALSE)

  N <- nrow(X60)
  P <- ncol(X60)
  n_comp_feat <- max(2L, as.integer(ceiling(log2(max(2L, P)))))
  cat(sprintf(
    "Loaded MNIST-60K: N=%d, active P=%d (of 784), K=10, log2(P)->%dD in %.2fs\n",
    N, P, n_comp_feat, proc.time()[["elapsed"]] - t_load
  ))

  # Memory scaling calculation: 60K vs 20M
  for (n_scale in c(60000, 20000000)) {
    dissim_gb <- (as.numeric(n_scale)^2 * 8) / (1024^3)
    ens_tbl_gb <- (as.numeric(n_scale) * 20 * 4) / (1024^3)   # integer/factor 20 cols
    mca_gb <- (as.numeric(n_scale) * 200 * 8) / (1024^3)      # 20 iters x 10 clusters float64
    cat(sprintf(
      "  [Scaling N=%8.0f] Dense N x N Dissimilarity = %10.2f GB | AutoLabeller (N*20 + N*200) = %6.2f GB\n",
      n_scale, dissim_gb, ens_tbl_gb + mca_gb
    ))
  }

  # Precompute PCA projections cleanly
  t0 <- proc.time()[["elapsed"]]
  Z_z50 <- compute_pca50(X60, scale_cols = TRUE)
  t_pca_z <- proc.time()[["elapsed"]] - t0

  t0 <- proc.time()[["elapsed"]]
  Z_raw50 <- compute_pca50(X60, scale_cols = FALSE)
  t_pca_raw <- proc.time()[["elapsed"]] - t0

  cat(sprintf("Precomputed PCA(50): Z-scaled=%.2fs | Raw/255=%.2fs\n", t_pca_z, t_pca_raw))

  t0 <- proc.time()[["elapsed"]]
  g_snn_raw <- build_snn_graph(Z_raw50, knn_k = 20L)
  t_snn_raw <- proc.time()[["elapsed"]] - t0
  cat(sprintf("Built Raw/255 20-NN SNN graph (rnndescent + tcrossprod): %.2fs\n\n", t_snn_raw))

  res_grid <- c(0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0)

  methods <- list(
    "PCA(50) + K-Means (Z-Scaled)" = list(
      pca_s = t_pca_z,
      fn = function() stats::kmeans(Z_z50, centers = 10L, nstart = 20L, iter.max = 200L, algorithm = "Lloyd")$cluster
    ),
    "PCA(50) + K-Means (Raw /255)" = list(
      pca_s = t_pca_raw,
      fn = function() stats::kmeans(Z_raw50, centers = 10L, nstart = 20L, iter.max = 200L, algorithm = "Lloyd")$cluster
    ),
    "PCA(50) + Direct Genie (Raw /255)" = list(
      pca_s = t_pca_raw,
      fn = function() stats::cutree(genieclust::gclust(Z_raw50, gini_threshold = 0.3), k = 10L)
    ),
    "PCA(50) + SNN + Leiden (Z, tuned-K)" = list(
      pca_s = t_pca_z,
      fn = function() {
        g_z <- build_snn_graph(Z_z50, knn_k = 20L)
        run_leiden_on_graph(g_z, k_target = 10L, res_grid = res_grid)
      }
    ),
    "PCA(50) + SNN + Leiden (Raw, res=1.0)" = list(
      pca_s = t_pca_raw + t_snn_raw,
      fn = function() run_leiden_on_graph(g_snn_raw, k_target = 10L, res_grid = NULL)
    ),
    "PCA(50) + SNN + Leiden (Raw, tuned-K)" = list(
      pca_s = t_pca_raw + t_snn_raw,
      fn = function() run_leiden_on_graph(g_snn_raw, k_target = 10L, res_grid = res_grid)
    ),
    "AutoLabeller V1 (60K, iter=20)" = list(
      pca_s = 0.0,
      fn = function() {
        sp1 <- clustering_spec(
          k = 10L,
          gini = 0.3,
          n_neighbors = 15L,
          randomize = TRUE,
          recurse = FALSE,
          estimate_k = FALSE
        )
        ens1 <- build_cluster_ensemble(X60, sp1, iter = 20L, show_progress = FALSE)
        as.integer(resolve_consensus(ens1, k_final = 10L, n_neighbors = 15L)$clusters$cluster)
      }
    ),
    "AutoLabeller V2 (60K, iter=20, Genie+)" = list(
      pca_s = 0.0,
      fn = function() {
        sp2 <- clustering_spec_v2(
          k = 10L,
          gini = 0.3,
          n_neighbors = 15L,
          randomize = TRUE,
          recurse = FALSE,
          estimate_k = FALSE,
          mst_M = 2L
        )
        ens2 <- build_cluster_ensemble_v2(X60, sp2, iter = 20L, show_progress = FALSE)
        as.integer(resolve_consensus(
          ens2,
          k_final = 10L,
          n_neighbors = 15L,
          estimate_k = FALSE,
          method = "mca_umap",
          oof_refine = TRUE
        )$clusters$cluster)
      }
    )
  )

  rows <- vector("list", length(methods))
  for (i in seq_along(methods)) {
    m_name <- names(methods)[[i]]
    set.seed(2026L)
    t_start <- proc.time()[["elapsed"]]
    y_pred <- methods[[i]]$fn()
    dt <- (proc.time()[["elapsed"]] - t_start) + methods[[i]]$pca_s
    ev <- evaluate_mnist(y60, y_pred)
    rows[[i]] <- data.frame(
      Method = m_name,
      K_pred = ev$K_pred,
      ARI = round(ev$ARI, 4L),
      NMI = round(ev$NMI, 4L),
      Accuracy_pct = round(ev$Acc, 2L),
      Minority_F1 = round(ev$MinF1, 4L),
      Time_s = round(dt, 2L),
      stringsAsFactors = FALSE
    )
    cat(sprintf(
      "  %-38s | K=%2d | ARI=%6.4f | NMI=%6.4f | Acc=%5.2f%% | MinF1=%6.4f | %6.2fs\n",
      m_name, ev$K_pred, ev$ARI, ev$NMI, ev$Acc, ev$MinF1, dt
    ))
    flush.console()
  }

  board <- do.call(rbind, rows)
  board <- board[order(-board$ARI, -board$Accuracy_pct), , drop = FALSE]
  rownames(board) <- NULL
  cat("\n================ MNIST 60,000-ROW LEADERBOARD ================\n")
  print(board, right = FALSE, row.names = FALSE)
}, warning = function(w) {
  msg <- conditionMessage(w)
  warnings_seen <<- c(warnings_seen, msg)
  cat(sprintf("WARNING CAPTURED: %s\n", msg))
  invokeRestart("muffleWarning")
})

cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
if (length(warnings_seen) > 0L) {
  stop("benchmark_mnist_60k.R failed strict zero-warning check.")
}
