#!/usr/bin/env Rscript
# Benchmark: Auto-K (Unknown K) Recovery on Full 60,000-Row MNIST (60,000 x 651, K_true = 10) on CLARIS (claris)
# Compares CLARIS-Flat SWS Auto-K (One-Hot tsss, MCA no-OOF, MCA + OOF at k_max = 15 & 20)
# against untuned PCA(50) + SNN + Leiden (res = 1.0).
# Supports modular cached execution (--step <baselines|ens15_a|ens15_b|resolve15_onehot|resolve15_mca|ens20_a|ens20_b|resolve20_mca|aggregate> --cache-dir <dir>).
# Enforces strict zero-warning execution (Total warnings: 0).

suppressPackageStartupMessages({
  library(claris)
  library(Matrix)
  library(rnndescent)
  library(igraph)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(xgboost)
})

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
      if (any(improve)) next_dp[dest[improve]] <- cand[improve]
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
  nth <- claris:::.default_threads()
  nn <- rnndescent::nnd_knn(Z, k = as.integer(knn_k + 1L), n_threads = nth, verbose = FALSE)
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

load_or_prep_mnist60k <- function(cache_dir = NULL) {
  if (!is.null(cache_dir)) {
    f <- file.path(cache_dir, "mnist60k_data.rds")
    if (file.exists(f)) return(readRDS(f))
  }
  X70 <- matrix(
    read_gz_vec("https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/mnist/digits70k.data.gz", double()),
    ncol = 784L, byrow = TRUE
  )
  y70 <- read_gz_vec("https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/mnist/digits70k.labels0.gz", integer())
  X60_raw <- X70[seq_len(60000L), , drop = FALSE]
  y60 <- y70[seq_len(60000L)]
  rm(X70, y70); gc(FALSE)
  keep_cols <- colSums(X60_raw != 0) >= 10L
  X60 <- X60_raw[, keep_cols, drop = FALSE]
  rm(X60_raw); gc(FALSE)
  obj <- list(X60 = X60, y60 = y60)
  if (!is.null(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(obj, file.path(cache_dir, "mnist60k_data.rds"))
  }
  obj
}

make_row <- function(m_name, y60, y_pred, dt) {
  ev <- evaluate_mnist(y60, y_pred)
  cat(sprintf(
    "  %-44s | K=%2d/10 | ARI=%6.4f | NMI=%6.4f | Acc=%5.2f%% | MinF1=%6.4f | %6.2fs\n",
    m_name, ev$K_pred, ev$ARI, ev$NMI, ev$Acc, ev$MinF1, dt
  ))
  flush.console()
  data.frame(
    Method = m_name,
    K_pred = ev$K_pred,
    ARI = round(ev$ARI, 4L),
    NMI = round(ev$NMI, 4L),
    Accuracy_pct = round(ev$Acc, 2L),
    Minority_F1 = round(ev$MinF1, 4L),
    Time_s = round(dt, 2L),
    stringsAsFactors = FALSE
  )
}

if (sys.nframe() == 0L) {
  warnings_seen <- character(0)
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default = NULL) {
    idx <- match(flag, args)
    if (is.na(idx)) return(default)
    if (idx >= length(args) || startsWith(args[idx + 1L], "--")) {
      stop("Missing value for argument: ", flag)
    }
    args[idx + 1L]
  }
  read_cached <- function(paths) {
    missing <- paths[!file.exists(paths)]
    if (length(missing) > 0L) {
      stop("Missing cached benchmark file(s): ", paste(missing, collapse = ", "))
    }
    lapply(paths, readRDS)
  }
  step <- get_arg("--step", NULL)
  cache_dir <- get_arg("--cache-dir", ".")

  withCallingHandlers({
    if (!is.null(step)) {
      valid_steps <- c(
        "baselines", "ens15_a", "ens15_b", "resolve15_onehot", "resolve15_mca",
        "ens20_a", "ens20_b", "resolve20_mca", "aggregate"
      )
      if (!step %in% valid_steps) {
        stop("Unknown --step: ", step, " (valid: ", paste(valid_steps, collapse = ", "), ")")
      }
      if (step == "aggregate") {
        parts <- read_cached(file.path(
          cache_dir,
          c("autok_baselines.rds", "autok_15_onehot.rds", "autok_15_mca.rds", "autok_20_mca.rds")
        ))
        board <- do.call(rbind, parts)
        board <- board[order(-board$ARI, -board$Accuracy_pct), , drop = FALSE]
        rownames(board) <- NULL
        cat("\n================ MNIST 60,000-ROW AUTO-K LEADERBOARD ================\n")
        print(board, right = FALSE, row.names = FALSE)
      } else {
        dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
        dat <- load_or_prep_mnist60k(cache_dir)
        X60 <- dat$X60; y60 <- dat$y60
        sp15 <- clustering_spec_v2(k = 15L, gini = 0.3, n_neighbors = 15L, randomize = TRUE, recurse = FALSE, estimate_k = TRUE, mst_M = 2L)
        sp20 <- clustering_spec_v2(k = 20L, gini = 0.3, n_neighbors = 15L, randomize = TRUE, recurse = FALSE, estimate_k = TRUE, mst_M = 2L)

        if (step == "baselines") {
          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          Z_z50 <- compute_pca50(X60, scale_cols = TRUE)
          y_lz <- run_snn_leiden_default(Z_z50, knn_k = 20L)
          r1 <- make_row("PCA(50) + SNN + Leiden (Z-Scaled, res=1.0)", y60, y_lz, proc.time()[["elapsed"]] - t0)
          rm(Z_z50); gc(FALSE)

          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          Z_raw50 <- compute_pca50(X60, scale_cols = FALSE)
          y_lr <- run_snn_leiden_default(Z_raw50, knn_k = 20L)
          r2 <- make_row("PCA(50) + SNN + Leiden (Raw /255, res=1.0)", y60, y_lr, proc.time()[["elapsed"]] - t0)
          saveRDS(rbind(r1, r2), file.path(cache_dir, "autok_baselines.rds"))
        } else if (step == "ens15_a") {
          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          e <- build_cluster_ensemble_v2(X60, sp15, iter = 10L, show_progress = FALSE)
          dt <- proc.time()[["elapsed"]] - t0
          cat(sprintf("Built ens15_a in %.2fs\n", dt))
          saveRDS(list(ens = e, dt = dt), file.path(cache_dir, "autok_ens15_a.rds"))
        } else if (step == "ens15_b") {
          set.seed(2036L)
          t0 <- proc.time()[["elapsed"]]
          e <- build_cluster_ensemble_v2(X60, sp15, iter = 10L, show_progress = FALSE)
          dt <- proc.time()[["elapsed"]] - t0
          cat(sprintf("Built ens15_b in %.2fs\n", dt))
          saveRDS(list(ens = e, dt = dt), file.path(cache_dir, "autok_ens15_b.rds"))
        } else if (step == "resolve15_onehot") {
          ens_parts <- read_cached(file.path(cache_dir, c("autok_ens15_a.rds", "autok_ens15_b.rds")))
          ra <- ens_parts[[1L]]
          rb <- ens_parts[[2L]]
          ens <- ra$ens
          em <- cbind(ra$ens$ensemble_matrix, rb$ens$ensemble_matrix)
          colnames(em) <- paste0("run_", seq_len(ncol(em)))
          ens$ensemble_matrix <- em
          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          yp <- as.integer(resolve_consensus(ens, k_final = 15L, n_neighbors = 15L, estimate_k = TRUE, method = "onehot", oof_refine = FALSE)$clusters$cluster)
          r1 <- make_row("CLARIS-Flat (One-Hot tsss, k<=15)", y60, yp, ra$dt + rb$dt + (proc.time()[["elapsed"]] - t0))
          saveRDS(r1, file.path(cache_dir, "autok_15_onehot.rds"))
        } else if (step == "resolve15_mca") {
          ens_parts <- read_cached(file.path(cache_dir, c("autok_ens15_a.rds", "autok_ens15_b.rds")))
          ra <- ens_parts[[1L]]
          rb <- ens_parts[[2L]]
          ens <- ra$ens
          em <- cbind(ra$ens$ensemble_matrix, rb$ens$ensemble_matrix)
          colnames(em) <- paste0("run_", seq_len(ncol(em)))
          ens$ensemble_matrix <- em
          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          yp_no <- as.integer(resolve_consensus(ens, k_final = 15L, n_neighbors = 15L, estimate_k = TRUE, method = "mca_umap", oof_refine = FALSE)$clusters$cluster)
          r1 <- make_row("CLARIS-Flat (MCA no-OOF, k<=15)", y60, yp_no, ra$dt + rb$dt + (proc.time()[["elapsed"]] - t0))

          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          yp_oof <- as.integer(resolve_consensus(ens, k_final = 15L, n_neighbors = 15L, estimate_k = TRUE, method = "mca_umap", oof_refine = TRUE)$clusters$cluster)
          r2 <- make_row("CLARIS-Flat (MCA + OOF, k<=15)", y60, yp_oof, ra$dt + rb$dt + (proc.time()[["elapsed"]] - t0))
          saveRDS(rbind(r1, r2), file.path(cache_dir, "autok_15_mca.rds"))
        } else if (step == "ens20_a") {
          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          e <- build_cluster_ensemble_v2(X60, sp20, iter = 10L, show_progress = FALSE)
          dt <- proc.time()[["elapsed"]] - t0
          cat(sprintf("Built ens20_a in %.2fs\n", dt))
          saveRDS(list(ens = e, dt = dt), file.path(cache_dir, "autok_ens20_a.rds"))
        } else if (step == "ens20_b") {
          set.seed(2036L)
          t0 <- proc.time()[["elapsed"]]
          e <- build_cluster_ensemble_v2(X60, sp20, iter = 10L, show_progress = FALSE)
          dt <- proc.time()[["elapsed"]] - t0
          cat(sprintf("Built ens20_b in %.2fs\n", dt))
          saveRDS(list(ens = e, dt = dt), file.path(cache_dir, "autok_ens20_b.rds"))
        } else if (step == "resolve20_mca") {
          ens_parts <- read_cached(file.path(cache_dir, c("autok_ens20_a.rds", "autok_ens20_b.rds")))
          ra <- ens_parts[[1L]]
          rb <- ens_parts[[2L]]
          ens <- ra$ens
          em <- cbind(ra$ens$ensemble_matrix, rb$ens$ensemble_matrix)
          colnames(em) <- paste0("run_", seq_len(ncol(em)))
          ens$ensemble_matrix <- em
          set.seed(2026L)
          t0 <- proc.time()[["elapsed"]]
          yp_oof <- as.integer(resolve_consensus(ens, k_final = 20L, n_neighbors = 15L, estimate_k = TRUE, method = "mca_umap", oof_refine = TRUE)$clusters$cluster)
          r <- make_row("CLARIS-Flat (MCA + OOF, k<=20)", y60, yp_oof, ra$dt + rb$dt + (proc.time()[["elapsed"]] - t0))
          saveRDS(r, file.path(cache_dir, "autok_20_mca.rds"))
        }
      }
    } else {
      dat <- load_or_prep_mnist60k(NULL)
      X60 <- dat$X60; y60 <- dat$y60
      sp15 <- clustering_spec_v2(k = 15L, gini = 0.3, n_neighbors = 15L, randomize = TRUE, recurse = FALSE, estimate_k = TRUE, mst_M = 2L)
      set.seed(2026L)
      t0 <- proc.time()[["elapsed"]]
      ens15 <- build_cluster_ensemble_v2(X60, sp15, iter = 20L, show_progress = FALSE)
      yp <- as.integer(resolve_consensus(ens15, k_final = 15L, n_neighbors = 15L, estimate_k = TRUE, method = "mca_umap", oof_refine = TRUE)$clusters$cluster)
      make_row("CLARIS-Flat (MCA + OOF, k<=15)", y60, yp, proc.time()[["elapsed"]] - t0)
    }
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
}
