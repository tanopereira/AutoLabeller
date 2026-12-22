#!/usr/bin/env Rscript
# Section 3.2: Experimentally Independent FACS-Sorted scRNA-seq Benchmarks
# (Zheng et al., 2017; Duo et al., 2018 F1000Research)
#   1) Zheng_Rare_CD34 : 3,025 cells (1,000 B + 1,000 CD14 + 1,000 NK + 25 [0.83%] CD34+ HSPCs, K = 4)
#   2) Zhengmix8eq     : 4,000 cells (500 x 8 FACS-sorted PBMC populations, K = 8)
# Ground truth = physical FACS/bead sorting (zero marker-gating circularity, purely unsupervised 2,000 HVGs).
#
# Usage:
#   Rscript benchmarks/benchmark_zheng_facs.R [--data-dir <dir>] [--out-dir <dir>] [--iter 20]

suppressPackageStartupMessages({
  library(Matrix)
  library(rnndescent)
  library(igraph)
  library(irlba)
  library(dbscan)
  library(claris)
})

ZHENG_URLS <- c(
  b_cells        = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/b_cells/b_cells_filtered_gene_bc_matrices.tar.gz",
  cd14_monocytes = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/cd14_monocytes/cd14_monocytes_filtered_gene_bc_matrices.tar.gz",
  cd56_nk        = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/cd56_nk/cd56_nk_filtered_gene_bc_matrices.tar.gz",
  cd34           = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/cd34/cd34_filtered_gene_bc_matrices.tar.gz",
  cd4_t_helper   = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/cd4_t_helper/cd4_t_helper_filtered_gene_bc_matrices.tar.gz",
  cytotoxic_t    = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/cytotoxic_t/cytotoxic_t_filtered_gene_bc_matrices.tar.gz",
  memory_t       = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/memory_t/memory_t_filtered_gene_bc_matrices.tar.gz",
  naive_t        = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/naive_t/naive_t_filtered_gene_bc_matrices.tar.gz",
  regulatory_t   = "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/regulatory_t/regulatory_t_filtered_gene_bc_matrices.tar.gz"
)

ensure_zheng_tar <- function(name, data_dir) {
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  tar_path <- file.path(data_dir, paste0(name, ".tar.gz"))
  if (!file.exists(tar_path)) {
    url <- unname(ZHENG_URLS[name])
    cat(sprintf("Downloading 10x FACS archive '%s'...\n", name))
    utils::download.file(url, destfile = tar_path, mode = "wb", quiet = TRUE)
  }
  tar_path
}

load_10x_tar <- function(name, n_sample, data_dir, seed = 2026L) {
  tar_path <- ensure_zheng_tar(name, data_dir)
  exdir <- tempfile(pattern = paste0("z_", name, "_"))
  dir.create(exdir, recursive = TRUE)
  on.exit(unlink(exdir, recursive = TRUE), add = TRUE)
  utils::untar(tar_path, exdir = exdir)
  mtx_file <- list.files(exdir, pattern = "matrix\\.mtx$", recursive = TRUE, full.names = TRUE)[1L]
  base_dir <- dirname(mtx_file)
  M <- Matrix::readMM(mtx_file)
  genes <- readLines(file.path(base_dir, "genes.tsv"), warn = FALSE)
  gene_sym <- vapply(strsplit(genes, "\t", fixed = TRUE), function(z) z[2L], character(1L))
  gene_id  <- vapply(strsplit(genes, "\t", fixed = TRUE), function(z) z[1L], character(1L))
  bcs <- readLines(file.path(base_dir, "barcodes.tsv"), warn = FALSE)

  X <- methods::as(Matrix::t(M), "CsparseMatrix")
  rownames(X) <- paste0(name, "_", bcs)
  colnames(X) <- make.unique(gene_sym)

  ng <- Matrix::rowSums(X > 0)
  mt <- grep("^MT-", colnames(X))
  pct_mt <- if (length(mt) > 0L) 100 * Matrix::rowSums(X[, mt, drop = FALSE]) / pmax(1, Matrix::rowSums(X)) else 0
  keep <- which(ng >= 200L & pct_mt < 5.0)
  set.seed(seed)
  sel <- sort(sample(keep, min(as.integer(n_sample), length(keep))))
  list(X = X[sel, , drop = FALSE], gene_id = gene_id)
}

calc_ari <- function(y_true, y_pred) {
  tab <- table(y_true, y_pred)
  sum_comb_c <- sum(choose(tab, 2))
  sum_comb_r <- sum(choose(rowSums(tab), 2))
  sum_comb_k <- sum(choose(colSums(tab), 2))
  n <- sum(tab)
  expected <- (sum_comb_r * sum_comb_k) / choose(n, 2)
  max_idx <- 0.5 * (sum_comb_r + sum_comb_k)
  if (abs(max_idx - expected) < 1e-12) return(0.0)
  (sum_comb_c - expected) / (max_idx - expected)
}

calc_ami <- function(y_true, y_pred) {
  n <- length(y_true)
  tab <- as.matrix(table(y_true, y_pred))
  a <- rowSums(tab); b <- colSums(tab)
  H_u <- -sum((a[a > 0] / n) * log(a[a > 0] / n))
  H_v <- -sum((b[b > 0] / n) * log(b[b > 0] / n))
  mi <- 0; emi <- 0
  for (i in seq_len(nrow(tab))) {
    for (j in seq_len(ncol(tab))) {
      if (tab[i, j] > 0) mi <- mi + (tab[i, j] / n) * log((tab[i, j] * n) / (a[i] * b[j]))
      lo <- max(1L, a[i] + b[j] - n)
      hi <- min(a[i], b[j])
      if (lo <= hi) {
        nij <- lo:hi
        log_p <- lchoose(a[i], nij) + lchoose(n - a[i], b[j] - nij) - lchoose(n, b[j])
        emi <- emi + sum(exp(log_p) * (nij / n) * log((nij * n) / (a[i] * b[j])))
      }
    }
  }
  denom <- 0.5 * (H_u + H_v) - emi
  if (abs(denom) < 1e-12) return(0.0)
  (mi - emi) / denom
}

eval_matching <- function(y_true, y_pred, rare_class = NULL) {
  y_t <- as.character(y_true)
  y_p <- as.character(y_pred)
  classes <- sort(unique(y_t))
  preds <- sort(unique(y_p))

  per_class_f1 <- vapply(classes, function(cl) {
    m_t <- (y_t == cl); n_t <- sum(m_t); best <- 0.0
    for (p in preds) {
      m_p <- (y_p == p); tp <- sum(m_t & m_p)
      if (tp > 0L) best <- max(best, 2 * tp / (n_t + sum(m_p)))
    }
    best
  }, numeric(1L))

  pred_to_class <- vapply(preds, function(p) {
    tb <- table(y_t[y_p == p])
    names(tb)[which.max(tb)]
  }, character(1L))
  is_err <- (unname(pred_to_class[y_p]) != y_t)

  list(
    ari = calc_ari(y_t, y_p),
    ami = calc_ami(y_t, y_p),
    macro_f1 = mean(per_class_f1),
    min_f1 = min(per_class_f1),
    rare_f1 = if (!is.null(rare_class)) unname(per_class_f1[rare_class]) else NA_real_,
    acc = mean(!is_err),
    is_err = is_err,
    per_class_f1 = per_class_f1
  )
}

calc_auroc <- function(scores_higher_for_err, is_err) {
  ok <- is.finite(scores_higher_for_err) & !is.na(is_err)
  s <- scores_higher_for_err[ok]; y <- as.logical(is_err[ok])
  n1 <- sum(y); n0 <- sum(!y)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  rk <- rank(s, ties.method = "average")
  (sum(rk[y]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}

run_pca30 <- function(X_sp, n_pcs = 30L) {
  X_d <- as.matrix(X_sp)
  sds <- apply(X_d, 2L, stats::sd)
  keep <- which(is.finite(sds) & sds > 1e-8)
  X_z <- scale(X_d[, keep, drop = FALSE])
  X_z[X_z > 10] <- 10; X_z[X_z < -10] <- -10
  set.seed(2026L)
  sv <- irlba::irlba(X_z, nv = as.integer(n_pcs))
  sweep(sv$u, 2L, sv$d, "*")
}

build_snn_graph <- function(Z, knn_k = 20L) {
  N <- nrow(Z)
  n_thr <- max(1L, parallel::detectCores() - 1L)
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
  igraph::add_edges(g, as.vector(rbind(tril_S$i[kp], tril_S$j[kp])), weight = w)
}

run_leiden_res <- function(g, res) {
  set.seed(2026L)
  as.integer(igraph::cluster_leiden(
    g, objective_function = "modularity",
    weights = igraph::E(g)$weight, resolution = res, n_iterations = 5L
  )$membership)
}

tune_leiden_k <- function(g, k_target) {
  grid <- c(0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0)
  best_cl <- NULL; best_diff <- Inf; best_res <- NA_real_
  for (r in grid) {
    cl <- run_leiden_res(g, r)
    diff <- abs(length(unique(cl)) - k_target)
    if (diff < best_diff) {
      best_diff <- diff; best_cl <- cl; best_res <- r
    }
    if (diff == 0L) break
  }
  list(cl = best_cl, res = best_res)
}

run_zheng_suite <- function(suite_name, pops_counts, data_dir, out_dir, rare_class = NULL, iter = 20L) {
  cat(sprintf("\n================ %s ================\n", suite_name))
  loaded <- lapply(names(pops_counts), function(nm) {
    load_10x_tar(nm, pops_counts[[nm]], data_dir = data_dir, seed = 2026L)
  })
  names(loaded) <- names(pops_counts)
  X_raw <- do.call(rbind, lapply(loaded, `[[`, "X"))
  y_true <- unlist(mapply(function(nm, obj) rep(nm, nrow(obj$X)), names(loaded), loaded, SIMPLIFY = FALSE), use.names = FALSE)
  k_true <- length(unique(y_true))
  cat(sprintf("Loaded %s: N=%d cells x %d genes | K=%d\n", suite_name, nrow(X_raw), ncol(X_raw), k_true))
  print(table(y_true))

  X_hvg <- select_hvg_sparse(X_raw, n_top = 2000L, scale_factor = 10000)
  Z_pca <- run_pca30(X_hvg, 30L)
  g_snn <- build_snn_graph(Z_pca, 20L)

  rows <- list()
  add_row <- function(method, cl, t_sec, auroc = NA_real_) {
    ev <- eval_matching(y_true, cl, rare_class = rare_class)
    rows[[length(rows) + 1L]] <<- data.frame(
      Dataset = suite_name, Method = method, K_pred = length(unique(cl)),
      ARI = round(ev$ari, 4), AMI = round(ev$ami, 4),
      MacroF1 = round(ev$macro_f1, 4), MinF1 = round(ev$min_f1, 4),
      RareF1 = if (is.null(rare_class)) NA_real_ else round(ev$rare_f1, 4),
      Acc = round(ev$acc, 4), TriageAUROC = round(auroc, 4),
      Sec = round(t_sec, 1), stringsAsFactors = FALSE
    )
    cat(sprintf("  %-46s K=%2d | ARI=%.4f AMI=%.4f MF1=%.4f RareF1=%s AUROC=%s (%.1fs)\n",
                method, length(unique(cl)), ev$ari, ev$ami, ev$macro_f1,
                if (is.null(rare_class)) "  --  " else sprintf("%.4f", ev$rare_f1),
                if (is.na(auroc)) "  --  " else sprintf("%.4f", auroc), t_sec))
  }

  t0 <- proc.time()[["elapsed"]]
  set.seed(2026L); cl_km <- stats::kmeans(Z_pca, centers = k_true, nstart = 10L, iter.max = 50L)$cluster
  add_row("PCA(30) + K-Means", cl_km, proc.time()[["elapsed"]] - t0)

  t0 <- proc.time()[["elapsed"]]
  cl_hdb <- dbscan::hdbscan(Z_pca, minPts = 10L)$cluster
  add_row("PCA(30) + HDBSCAN (minPts=10)", cl_hdb, proc.time()[["elapsed"]] - t0)

  t0 <- proc.time()[["elapsed"]]
  add_row("PCA(30) + SNN + Leiden (res=0.5)", run_leiden_res(g_snn, 0.5), proc.time()[["elapsed"]] - t0)

  t0 <- proc.time()[["elapsed"]]
  add_row("PCA(30) + SNN + Leiden (res=1.0)", run_leiden_res(g_snn, 1.0), proc.time()[["elapsed"]] - t0)

  t0 <- proc.time()[["elapsed"]]
  lt <- tune_leiden_k(g_snn, k_true)
  add_row(sprintf("PCA(30) + SNN + Leiden (tuned res=%.2f)", lt$res), lt$cl, proc.time()[["elapsed"]] - t0)

  claris_configs <- list(
    list(name = "CLARIS (UMAP + Stage1-Leiden -> Lumbermark)",   emb = "umap",   cut = "leiden",     ccut = "lumbermark"),
    list(name = "CLARIS (PaCMAP + Lumbermark)",                  emb = "pacmap", cut = "lumbermark", ccut = "lumbermark"),
    list(name = "CLARIS (Hybrid + Stage1-Leiden -> Lumbermark)", emb = "hybrid", cut = "leiden",     ccut = "lumbermark")
  )

  fits <- list()
  for (cfg in claris_configs) {
    t0 <- proc.time()[["elapsed"]]
    fit <- claris(
      X_hvg, k = as.integer(k_true),
      embedder = cfg$emb, cutter = cfg$cut, consensus_cutter = cfg$ccut,
      iter = as.integer(iter), n_neighbors = 15L,
      oof_refine = FALSE, compute_stability = TRUE,
      compute_rules = (cfg$emb == "hybrid"), compute_shap = FALSE,
      build_index = FALSE, seed = 2026L
    )
    dt <- proc.time()[["elapsed"]] - t0
    ev <- eval_matching(y_true, fit$clusters, rare_class = rare_class)
    auroc <- calc_auroc(-fit$stability$obs$margin, ev$is_err)
    add_row(cfg$name, fit$clusters, dt, auroc = auroc)
    fits[[cfg$emb]] <- list(fit = fit, ev = ev, auroc = auroc)
  }

  if (!is.null(fits$hybrid$fit$rules)) {
    cat("\nInduced IF-THEN Rules (Hybrid + Stage1-Leiden -> Lumbermark):\n")
    print(fits$hybrid$fit$rules$rules[, c("cluster", "rule", "precision", "recall", "f1", "fold_support", "cliff_ratio")], row.names = FALSE)
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  res_df <- do.call(rbind, rows)
  saveRDS(list(summary = res_df, fits = fits, y_true = y_true),
          file.path(out_dir, paste0(suite_name, "_results.rds")))
  utils::write.csv(res_df, file.path(out_dir, paste0(suite_name, "_results.csv")), row.names = FALSE)
  res_df
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default) {
    idx <- match(flag, args)
    if (!is.na(idx) && idx < length(args)) args[idx + 1L] else default
  }
  data_dir <- get_arg("--data-dir", file.path(tempdir(), "claris_zheng_data"))
  out_dir  <- get_arg("--out-dir",  file.path(tempdir(), "claris_zheng_out"))
  iter_n   <- as.integer(get_arg("--iter", "20"))

  run_zheng_suite(
    "Zheng_Rare_CD34",
    list(b_cells = 1000L, cd14_monocytes = 1000L, cd56_nk = 1000L, cd34 = 25L),
    data_dir = data_dir, out_dir = out_dir, rare_class = "cd34", iter = iter_n
  )
  run_zheng_suite(
    "Zhengmix8eq",
    list(b_cells = 500L, cd14_monocytes = 500L, cd56_nk = 500L, cd4_t_helper = 500L,
         cytotoxic_t = 500L, memory_t = 500L, naive_t = 500L, regulatory_t = 500L),
    data_dir = data_dir, out_dir = out_dir, rare_class = NULL, iter = iter_n
  )
  cat(sprintf("\nDONE: Zheng FACS results written to %s\n", out_dir))
}
