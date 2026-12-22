#!/usr/bin/env Rscript
# Benchmark: CLARIS (claris) (Flat & Zoom) vs. Classical & Graph Clustering (PCA+SNN+Leiden)
# Evaluated across Marek Gagolewski's clustering-data-v1 suite (v1.2.0) + Nested_Micro.
# Supports per-dataset cached execution (--dataset <key> --cache-dir <dir>) and --aggregate.
# Enforces strict zero-warning execution (Total warnings: 0).

suppressPackageStartupMessages({
  library(claris)
  library(Matrix)
  library(FNN)
  library(igraph)
  library(cluster)
  library(genieclust)
  library(lumbermark)
})

# -----------------------------------------------------------------------------
# 1. Evaluation Metrics (Gagolewski noise convention: ignore y_true == 0)
# -----------------------------------------------------------------------------

compute_ari <- function(y_true, y_pred) {
  tab <- table(y_true, y_pred)
  n <- sum(tab)
  if (n < 2L) return(NA_real_)
  choose2 <- function(x) sum(as.numeric(x) * (as.numeric(x) - 1.0) / 2.0)
  sum_ij <- choose2(tab)
  sum_i <- choose2(rowSums(tab))
  sum_j <- choose2(colSums(tab))
  tot <- as.numeric(n) * (as.numeric(n) - 1.0) / 2.0
  expected <- (sum_i * sum_j) / tot
  max_idx <- 0.5 * (sum_i + sum_j)
  denom <- max_idx - expected
  if (abs(denom) < 1e-12) return(0.0)
  (sum_ij - expected) / denom
}

compute_nmi <- function(y_true, y_pred) {
  tab <- table(y_true, y_pred)
  n <- sum(tab)
  if (n == 0L) return(NA_real_)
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

evaluate_clustering <- function(y_true, y_pred) {
  stopifnot(length(y_pred) == length(y_true), !anyNA(y_pred))
  mask <- which(y_true > 0L)
  yt <- as.character(y_true[mask])
  yp <- as.character(y_pred[mask])
  list(
    K_pred = length(unique(y_pred)),
    ARI = compute_ari(yt, yp),
    NMI = compute_nmi(yt, yp),
    Minority_F1 = compute_minority_f1(yt, yp)
  )
}

# -----------------------------------------------------------------------------
# 2. Data Loaders & Preprocessing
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
  base_url <- sprintf(
    "https://raw.githubusercontent.com/gagolews/clustering-data-v1/v1.2.0/%s/%s",
    suite, name
  )
  x_lines <- read_gz_lines(paste0(base_url, ".data.gz"))
  sep_char <- if (grepl(",", x_lines[1L], fixed = TRUE)) "," else ""
  df <- utils::read.table(text = x_lines, header = FALSE, sep = sep_char, stringsAsFactors = FALSE)
  colnames(df) <- paste0("V", seq_len(ncol(df)))

  keep_cols <- vapply(df, function(col) {
    v <- if (is.numeric(col)) col else as.numeric(as.character(col))
    s <- stats::sd(v, na.rm = TRUE)
    !is.na(s) && s > 1e-12
  }, logical(1L))
  df <- df[, keep_cols, drop = FALSE]

  y_lines <- read_gz_lines(paste0(base_url, ".labels0.gz"))
  y <- as.integer(trimws(y_lines))
  stopifnot(nrow(df) == length(y))
  list(X = df, y_true = y)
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

safe_zscale <- function(df) {
  mat <- as.matrix(df)
  storage.mode(mat) <- "double"
  sds <- apply(mat, 2L, stats::sd, na.rm = TRUE)
  keep <- which(!is.na(sds) & sds > 1e-12)
  scale(mat[, keep, drop = FALSE])
}

compute_pca_projection <- function(X_scaled, max_pcs = 30L) {
  p <- ncol(X_scaled)
  n <- nrow(X_scaled)
  n_pcs <- min(max_pcs, p, n - 1L)
  pr <- stats::prcomp(X_scaled, center = FALSE, scale. = FALSE, rank. = n_pcs)
  if (p <= 10L) return(pr$x)
  vars <- pr$sdev^2
  tot_var <- sum(apply(X_scaled, 2L, stats::var))
  cumvar <- cumsum(vars) / max(tot_var, 1e-12)
  hit <- which(cumvar >= 0.90)[1L]
  k_keep <- if (is.na(hit)) n_pcs else max(min(10L, n_pcs), hit)
  pr$x[, seq_len(k_keep), drop = FALSE]
}

# -----------------------------------------------------------------------------
# 3. Baselines & CLARIS (claris) (Flat vs. Zoom)
# -----------------------------------------------------------------------------

run_pca_snn_leiden <- function(X_scaled, k_target, knn_k = 20L, res_grid = NULL) {
  Z <- compute_pca_projection(X_scaled, max_pcs = 30L)
  N <- nrow(Z)
  k_eff <- min(as.integer(knn_k), N - 1L)
  nn_idx <- FNN::get.knn(Z, k = k_eff)$nn.index

  i_idx <- c(seq_len(N), rep(seq_len(N), times = k_eff))
  j_idx <- c(seq_len(N), as.vector(nn_idx))
  B <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1.0, dims = c(N, N))
  S <- Matrix::tcrossprod(B)
  tril_S <- Matrix::summary(Matrix::tril(S, k = -1L))

  min_shared <- 2.0
  keep <- which(tril_S$x >= min_shared)
  if (length(keep) < N) keep <- which(tril_S$x >= 1.0)

  g <- igraph::make_empty_graph(n = N, directed = FALSE)
  if (length(keep) > 0L) {
    sh <- tril_S$x[keep]
    w <- sh / (2.0 * (k_eff + 1.0) - sh)
    el <- as.vector(rbind(tril_S$i[keep], tril_S$j[keep]))
    g <- igraph::add_edges(g, el, weight = w)
  }

  run_at_res <- function(r) {
    cl <- igraph::cluster_leiden(
      g,
      objective_function = "modularity",
      weights = igraph::E(g)$weight,
      resolution = r,
      n_iterations = 5L
    )
    as.integer(cl$membership)
  }

  if (is.null(res_grid)) return(run_at_res(1.0))

  best_memb <- NULL
  best_diff <- Inf
  best_dist1 <- Inf
  for (r in res_grid) {
    memb <- run_at_res(r)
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

run_benchmark_dataset <- function(name, group, scale_flat, ds) {
  df <- ds$X
  y_true <- ds$y_true
  k_target <- length(unique(y_true[y_true > 0L]))
  n_noise <- sum(y_true == 0L)
  cat(sprintf(
    "\n=== Dataset: %s [%s] | N=%d, D=%d, K_target=%d, noise0=%d ===\n",
    name, group, nrow(df), ncol(df), k_target, n_noise
  ))

  X_scaled <- safe_zscale(df)
  col_sub <- if (ncol(df) >= 10L) 0.85 else 1.0
  res_grid <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.5, 8.0)

  methods <- list(
    "PCA + K-Means (Z-Scaled)" = function() {
      Z <- compute_pca_projection(X_scaled, max_pcs = 30L)
      stats::kmeans(Z, centers = k_target, nstart = 25L, iter.max = 100L)$cluster
    },
    "Direct Genie (Z-Scaled)" = function() {
      stats::cutree(genieclust::gclust(X_scaled, gini_threshold = 0.3), k = k_target)
    },
    "Direct Lumbermark (Z-Scaled)" = function() {
      claris:::cut_mst_lumbermark(X_scaled, n = nrow(X_scaled), k = k_target, min_cluster_size = 3L, min_cluster_factor = 0.015)
    },
    "PCA + SNN + Leiden (res=1.0)" = function() {
      run_pca_snn_leiden(X_scaled, k_target = k_target, knn_k = 20L, res_grid = NULL)
    },
    "PCA + SNN + Leiden (tuned-K)" = function() {
      run_pca_snn_leiden(X_scaled, k_target = k_target, knn_k = 20L, res_grid = res_grid)
    },
    "CLARIS-Flat (Genie)" = function() {
      sp_flat <- embedder_spec_v2(
        k = k_target,
        embedder = "umap",
        cutter = "genie",
        n_neighbors = 15L,
        randomize = TRUE,
        local_scale = scale_flat,
        col_subsample = col_sub,
        mst_M = 2L
      )
      ens_flat <- build_cluster_ensemble_v2(df, sp_flat, iter = 25L, show_progress = FALSE)
      as.integer(resolve_consensus(
        ens_flat,
        k_final = k_target,
        n_neighbors = 15L,
        estimate_k = FALSE,
        method = "mca_umap",
        oof_refine = FALSE
      )$clusters$cluster)
    },
    "CLARIS-Zoom (Lumbermark)" = function() {
      sp_zoom <- lumbermark_spec_v2(
        k = k_target,
        min_cluster_size = 3L,
        min_cluster_factor = 0.015,
        n_neighbors = 20L,
        randomize = TRUE,
        recurse = TRUE,
        estimate_k = FALSE,
        threshold = 0.02,
        local_scale = "robust_bimodal",
        col_subsample = col_sub,
        min_gap_ratio = 1.8,
        mst_M = 2L
      )
      ens_zoom <- build_cluster_ensemble_v2(df, sp_zoom, iter = 25L, show_progress = FALSE)
      as.integer(resolve_consensus(
        ens_zoom,
        k_final = k_target,
        n_neighbors = 20L,
        estimate_k = FALSE,
        method = "mca_umap",
        oof_refine = TRUE
      )$clusters$cluster)
    }
  )

  rows <- vector("list", length(methods))
  for (idx in seq_along(methods)) {
    m_name <- names(methods)[[idx]]
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    y_pred <- methods[[idx]]()
    dt <- proc.time()[["elapsed"]] - t0
    ev <- evaluate_clustering(y_true, y_pred)
    rows[[idx]] <- data.frame(
      Dataset = name,
      Group = group,
      Method = m_name,
      K_true = k_target,
      K_pred = ev$K_pred,
      ARI = round(ev$ARI, 4L),
      NMI = round(ev$NMI, 4L),
      Minority_F1 = round(ev$Minority_F1, 4L),
      Time_s = round(dt, 2L),
      stringsAsFactors = FALSE
    )
    cat(sprintf(
      "  %-30s | K=%2d/%2d | ARI=%6.4f | NMI=%6.4f | MinF1=%6.4f | %5.2fs\n",
      m_name, ev$K_pred, k_target, ev$ARI, ev$NMI, ev$Minority_F1, dt
    ))
    flush.console()
  }
  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# 4. Dataset Registry & CLI Entrypoint
# -----------------------------------------------------------------------------

specs <- list(
  atom      = list(name = "fcps/atom",      group = "Low-D Geometric",   scale_flat = "none",           loader = function() load_gagolewski("fcps", "atom")),
  chainlink = list(name = "fcps/chainlink", group = "Low-D Geometric",   scale_flat = "none",           loader = function() load_gagolewski("fcps", "chainlink")),
  unbalance = list(name = "sipu/unbalance", group = "Low-D Geometric",   scale_flat = "none",           loader = function() load_gagolewski("sipu", "unbalance")),
  hdbscan   = list(name = "other/hdbscan",  group = "Low-D Geometric",   scale_flat = "none",           loader = function() load_gagolewski("other", "hdbscan")),
  wdbc      = list(name = "uci/wdbc",       group = "High-D/Multi-Scale", scale_flat = "robust",        loader = function() load_gagolewski("uci", "wdbc")),
  statlog   = list(name = "uci/statlog",    group = "High-D/Multi-Scale", scale_flat = "robust",        loader = function() load_gagolewski("uci", "statlog")),
  nested    = list(name = "Nested_Micro",   group = "High-D/Multi-Scale", scale_flat = "robust_bimodal", loader = function() make_nested_micro(2026L))
)

print_leaderboard <- function(sub_df, title, method_order) {
  agg <- do.call(rbind, lapply(method_order, function(m) {
    d <- sub_df[sub_df$Method == m, , drop = FALSE]
    data.frame(
      Method = m,
      Median_ARI = round(stats::median(d$ARI), 4L),
      Mean_ARI = round(mean(d$ARI), 4L),
      Mean_NMI = round(mean(d$NMI), 4L),
      Mean_MinF1 = round(mean(d$Minority_F1), 4L),
      Mean_Time_s = round(mean(d$Time_s), 2L),
      stringsAsFactors = FALSE
    )
  }))
  agg <- agg[order(-agg$Median_ARI, -agg$Mean_ARI), , drop = FALSE]
  rownames(agg) <- NULL
  cat(sprintf("\n================ %s ================\n", title))
  print(agg, right = FALSE, row.names = FALSE)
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
  ds_key <- get_arg("--dataset", NULL)
  cache_dir <- get_arg("--cache-dir", ".")
  do_agg <- "--aggregate" %in% args

  withCallingHandlers({
    if (!is.null(ds_key)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      sp <- specs[[tolower(ds_key)]]
      if (is.null(sp)) stop("Unknown --dataset: ", ds_key)
      ds <- sp$loader()
      res_df <- run_benchmark_dataset(sp$name, sp$group, sp$scale_flat, ds)
      saveRDS(res_df, file.path(cache_dir, sprintf("a2_%s.rds", tolower(ds_key))))
    } else if (do_agg) {
      ordered_keys <- names(specs)
      files <- file.path(cache_dir, sprintf("a2_%s.rds", ordered_keys))
      missing <- files[!file.exists(files)]
      if (length(missing) > 0L) {
        stop("Missing cached benchmark file(s): ", paste(missing, collapse = ", "))
      }
      all_results <- do.call(rbind, lapply(files, readRDS))
      cat("\n================ PER-DATASET RESULTS ================\n")
      print(all_results, right = FALSE, row.names = FALSE)
      m_ord <- unique(all_results$Method)
      print_leaderboard(all_results, "OVERALL LEADERBOARD (ALL 7 DATASETS)", m_ord)
      print_leaderboard(all_results[all_results$Group == "Low-D Geometric", ], "SUBSET A: LOW-D GEOMETRIC / DENSITY (4 GAGOLEWSKI SETS)", m_ord)
      print_leaderboard(all_results[all_results$Group == "High-D/Multi-Scale", ], "SUBSET B: HIGH-D / MULTI-SCALE TABULAR (UCI + NESTED_MICRO)", m_ord)
    } else {
      all_results <- do.call(rbind, lapply(specs, function(sp) {
        ds <- sp$loader()
        run_benchmark_dataset(sp$name, sp$group, sp$scale_flat, ds)
      }))
      m_ord <- unique(all_results$Method)
      print_leaderboard(all_results, "OVERALL LEADERBOARD (ALL 7 DATASETS)", m_ord)
      print_leaderboard(all_results[all_results$Group == "Low-D Geometric", ], "SUBSET A: LOW-D GEOMETRIC / DENSITY (4 GAGOLEWSKI SETS)", m_ord)
      print_leaderboard(all_results[all_results$Group == "High-D/Multi-Scale", ], "SUBSET B: HIGH-D / MULTI-SCALE TABULAR (UCI + NESTED_MICRO)", m_ord)
    }
  }, warning = function(w) {
    msg <- conditionMessage(w)
    warnings_seen <<- c(warnings_seen, msg)
    cat(sprintf("WARNING CAPTURED: %s\n", msg))
    invokeRestart("muffleWarning")
  })

  cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
  if (length(warnings_seen) > 0L) {
    stop("benchmark_gagolewski_leiden.R failed strict zero-warning check.")
  }
}
