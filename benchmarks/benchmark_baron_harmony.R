#!/usr/bin/env Rscript
# Section 3.2: Multi-Donor Batch-Effect Single-Cell Benchmark
# Baron et al. (2016) Human Pancreas (GSE84133): 4 human donors, N = 8,569 cells x 20,125 genes, K = 14 cell types.
# Compares raw unintegrated HVG clustering vs. zero-Python Harmony + CLARIS composition,
# evaluating cell-type ARI/AMI/Macro-F1, Rare-type F1 (<1% lineages), Donor Batch-ARI,
# label-free LOO Error-Triage AUROC, and native-gene IF-THEN biomarker rules.
#
# Usage:
#   Rscript benchmarks/benchmark_baron_harmony.R [--data-dir <dir>] [--out-dir <dir>] [--iter 15]

suppressPackageStartupMessages({
  library(Matrix)
  library(rnndescent)
  library(igraph)
  library(irlba)
  library(harmony)
  library(claris)
})

ensure_baron_files <- function(data_dir) {
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  files <- sort(list.files(data_dir, pattern = "human.*\\.csv\\.gz$", full.names = TRUE))
  if (length(files) < 4L) {
    tar_path <- file.path(data_dir, "GSE84133_RAW.tar")
    if (!file.exists(tar_path)) {
      cat("Downloading Baron et al. (2016) GSE84133_RAW.tar from NCBI GEO...\n")
      utils::download.file(
        "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE84133&format=file",
        destfile = tar_path, mode = "wb", quiet = TRUE
      )
    }
    utils::untar(tar_path, exdir = data_dir)
    files <- sort(list.files(data_dir, pattern = "human.*\\.csv\\.gz$", full.names = TRUE))
  }
  stopifnot(length(files) >= 4L)
  files
}

calc_ari <- function(y_t, y_p) {
  tab <- table(y_t, y_p)
  sc <- sum(choose(tab, 2)); sr <- sum(choose(rowSums(tab), 2)); sk <- sum(choose(colSums(tab), 2))
  n <- sum(tab); ex <- (sr * sk) / choose(n, 2); mx <- 0.5 * (sr + sk)
  if (abs(mx - ex) < 1e-12) 0 else (sc - ex) / (mx - ex)
}

calc_ami <- function(y_t, y_p) {
  n <- length(y_t); tab <- as.matrix(table(y_t, y_p))
  a <- rowSums(tab); b <- colSums(tab)
  H_u <- -sum((a[a > 0] / n) * log(a[a > 0] / n))
  H_v <- -sum((b[b > 0] / n) * log(b[b > 0] / n))
  mi <- 0; emi <- 0
  for (i in seq_len(nrow(tab))) {
    for (j in seq_len(ncol(tab))) {
      if (tab[i, j] > 0) mi <- mi + (tab[i, j] / n) * log((tab[i, j] * n) / (a[i] * b[j]))
      lo <- max(1L, a[i] + b[j] - n); hi <- min(a[i], b[j])
      if (lo <= hi) {
        nij <- lo:hi
        lp <- lchoose(a[i], nij) + lchoose(n - a[i], b[j] - nij) - lchoose(n, b[j])
        emi <- emi + sum(exp(lp) * (nij / n) * log((nij * n) / (a[i] * b[j])))
      }
    }
  }
  denom <- 0.5 * (H_u + H_v) - emi
  if (abs(denom) < 1e-12) 0 else (mi - emi) / denom
}

calc_auroc <- function(scores, is_err) {
  ok <- is.finite(scores) & !is.na(is_err)
  s <- scores[ok]; y <- as.logical(is_err[ok])
  n1 <- sum(y); n0 <- sum(!y)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  rk <- rank(s, ties.method = "average")
  (sum(rk[y]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
}

build_snn <- function(Z, knn_k = 20L) {
  N <- nrow(Z); n_thr <- max(1L, parallel::detectCores() - 1L)
  nn <- rnndescent::nnd_knn(Z, k = as.integer(knn_k + 1L), n_threads = as.integer(n_thr), verbose = FALSE)
  i_idx <- c(seq_len(N), rep(seq_len(N), times = ncol(nn$idx)))
  j_idx <- c(seq_len(N), as.vector(nn$idx))
  B <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1.0, dims = c(N, N))
  B@x[] <- 1.0; S <- Matrix::tcrossprod(B)
  tr <- Matrix::summary(Matrix::tril(S, k = -1L))
  kp <- which(tr$x >= 2.0); sh <- tr$x[kp]
  w <- sh / (2.0 * (knn_k + 1.0) - sh)
  g <- igraph::make_empty_graph(n = N, directed = FALSE)
  igraph::add_edges(g, as.vector(rbind(tr$i[kp], tr$j[kp])), weight = w)
}

run_leiden <- function(g, res) {
  set.seed(2026L)
  as.integer(igraph::cluster_leiden(
    g, objective_function = "modularity",
    weights = igraph::E(g)$weight, resolution = res, n_iterations = 5L
  )$membership)
}

tune_leiden <- function(g, k_target) {
  grid <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9, 1.0, 1.2, 1.5, 2.0)
  best_cl <- NULL; best_d <- Inf; best_r <- NA_real_
  for (r in grid) {
    cl <- run_leiden(g, r); d <- abs(length(unique(cl)) - k_target)
    if (d < best_d) { best_d <- d; best_cl <- cl; best_r <- r }
    if (d == 0L) break
  }
  list(cl = best_cl, res = best_r)
}

run_baron_benchmark <- function(data_dir, out_dir, iter = 15L) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cache_prep <- file.path(out_dir, "baron_4donors_prep.rds")

  if (file.exists(cache_prep)) {
    prep <- readRDS(cache_prep)
  } else {
    files <- ensure_baron_files(data_dir)
    use_dt <- requireNamespace("data.table", quietly = TRUE)
    mats <- list(); labels <- character(0); donors <- character(0)
    for (f in files) {
      dn <- sub(".*_(human[0-9]+)_.*", "\\1", basename(f))
      cat(sprintf("  Reading %s...\n", dn))
      df <- if (use_dt) {
        as.data.frame(data.table::fread(f, showProgress = FALSE))
      } else {
        utils::read.csv(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
      }
      cell_ids <- as.character(df[[1L]])
      ct <- as.character(df[[3L]])
      M <- as.matrix(df[, -(1:3), drop = FALSE])
      storage.mode(M) <- "double"
      sp <- methods::as(Matrix::Matrix(M, sparse = TRUE), "CsparseMatrix")
      rownames(sp) <- paste0(dn, "_", cell_ids)
      mats[[dn]] <- sp
      labels <- c(labels, ct)
      donors <- c(donors, rep(dn, nrow(sp)))
    }
    X_raw <- do.call(rbind, mats)
    X_hvg <- select_hvg_sparse(X_raw, n_top = 2000L, scale_factor = 10000)

    X_d <- as.matrix(X_hvg)
    sds <- apply(X_d, 2L, stats::sd)
    keep <- which(is.finite(sds) & sds > 1e-8)
    X_z <- scale(X_d[, keep, drop = FALSE])
    X_z[X_z > 10] <- 10; X_z[X_z < -10] <- -10
    set.seed(2026L)
    sv <- irlba::irlba(X_z, nv = 30L)
    Z_pca <- sweep(sv$u, 2L, sv$d, "*")
    rownames(Z_pca) <- rownames(X_hvg); colnames(Z_pca) <- paste0("PC", seq_len(30L))

    t_h <- proc.time()[["elapsed"]]
    set.seed(2026L)
    Z_harm <- harmony::RunHarmony(Z_pca, meta_data = data.frame(donor = donors), vars_use = "donor", verbose = FALSE)
    dt_harm <- proc.time()[["elapsed"]] - t_h
    rownames(Z_harm) <- rownames(X_hvg); colnames(Z_harm) <- paste0("H", seq_len(ncol(Z_harm)))
    cat(sprintf("Harmony integration complete in %.2fs (%d x %d)\n", dt_harm, nrow(Z_harm), ncol(Z_harm)))

    prep <- list(X_hvg = X_hvg, Z_pca = Z_pca, Z_harm = Z_harm, y_true = labels, donor = donors, dt_harm = dt_harm)
    saveRDS(prep, cache_prep)
  }

  X_hvg <- prep$X_hvg; Z_pca <- prep$Z_pca; Z_harm <- prep$Z_harm
  y_true <- prep$y_true; donor <- prep$donor
  k_true <- length(unique(y_true))
  ct_tab <- sort(table(y_true), decreasing = TRUE)
  rare_types <- names(ct_tab)[ct_tab < 0.01 * length(y_true)]

  eval_pancreas <- function(cl) {
    y_t <- as.character(y_true); y_p <- as.character(cl)
    classes <- sort(unique(y_t)); preds <- sort(unique(y_p))
    f1s <- vapply(classes, function(c1) {
      m_t <- (y_t == c1); n_t <- sum(m_t); best <- 0
      for (p in preds) {
        m_p <- (y_p == p); tp <- sum(m_t & m_p)
        if (tp > 0L) best <- max(best, 2 * tp / (n_t + sum(m_p)))
      }
      best
    }, numeric(1L))
    p2c <- vapply(preds, function(p) { tb <- table(y_t[y_p == p]); names(tb)[which.max(tb)] }, character(1L))
    is_err <- (unname(p2c[y_p]) != y_t)
    list(ari = calc_ari(y_t, y_p), ami = calc_ami(y_t, y_p),
         macro_f1 = mean(f1s), rare_f1 = mean(f1s[rare_types]),
         batch_ari = calc_ari(donor, y_p), acc = mean(!is_err), is_err = is_err, f1s = f1s)
  }

  rows <- list()
  rec <- function(regime, method, cl, dt, auroc = NA_real_) {
    ev <- eval_pancreas(cl)
    rows[[length(rows) + 1L]] <<- data.frame(
      Regime = regime, Method = method, K_pred = length(unique(cl)),
      ARI = round(ev$ari, 4), AMI = round(ev$ami, 4),
      MacroF1 = round(ev$macro_f1, 4), RareF1 = round(ev$rare_f1, 4),
      BatchARI = round(ev$batch_ari, 4), Acc = round(ev$acc, 4),
      TriageAUROC = round(auroc, 4), Sec = round(dt, 1), stringsAsFactors = FALSE
    )
    cat(sprintf("  [%-12s] %-38s K=%2d | ARI=%.4f AMI=%.4f MF1=%.4f RareF1=%.4f BatchARI=%.4f AUROC=%s (%.1fs)\n",
                regime, method, length(unique(cl)), ev$ari, ev$ami, ev$macro_f1, ev$rare_f1, ev$batch_ari,
                if (is.na(auroc)) "  --  " else sprintf("%.4f", auroc), dt))
  }

  g_raw <- build_snn(Z_pca, 20L)
  t0 <- proc.time()[["elapsed"]]; rec("Unintegrated", "PCA(30) + SNN + Leiden (res=1.0)", run_leiden(g_raw, 1.0), proc.time()[["elapsed"]] - t0)
  t0 <- proc.time()[["elapsed"]]; lt <- tune_leiden(g_raw, k_true); rec("Unintegrated", sprintf("PCA(30) + SNN + Leiden (tuned %.1f)", lt$res), lt$cl, proc.time()[["elapsed"]] - t0)

  t0 <- proc.time()[["elapsed"]]
  fit_raw <- claris(X_hvg, k = k_true, embedder = "hybrid", cutter = "leiden", consensus_cutter = "lumbermark",
                    iter = as.integer(iter), n_neighbors = 15L, oof_refine = FALSE, compute_stability = TRUE,
                    compute_rules = FALSE, compute_shap = FALSE, build_index = FALSE, seed = 2026L)
  dt <- proc.time()[["elapsed"]] - t0
  ev_raw <- eval_pancreas(fit_raw$clusters)
  rec("Unintegrated", "CLARIS (Hybrid+Leiden->Lumbermark)", fit_raw$clusters, dt, calc_auroc(-fit_raw$stability$obs$margin, ev_raw$is_err))

  g_harm <- build_snn(Z_harm, 20L)
  t0 <- proc.time()[["elapsed"]]; set.seed(2026L); cl_km <- stats::kmeans(Z_harm, centers = k_true, nstart = 10L, iter.max = 50L)$cluster
  rec("Harmony", "Harmony(30) + K-Means", cl_km, proc.time()[["elapsed"]] - t0)
  t0 <- proc.time()[["elapsed"]]; rec("Harmony", "Harmony(30) + SNN + Leiden (res=0.5)", run_leiden(g_harm, 0.5), proc.time()[["elapsed"]] - t0)
  t0 <- proc.time()[["elapsed"]]; rec("Harmony", "Harmony(30) + SNN + Leiden (res=1.0)", run_leiden(g_harm, 1.0), proc.time()[["elapsed"]] - t0)
  t0 <- proc.time()[["elapsed"]]; lt_h <- tune_leiden(g_harm, k_true); rec("Harmony", sprintf("Harmony(30) + SNN + Leiden (tuned %.1f)", lt_h$res), lt_h$cl, proc.time()[["elapsed"]] - t0)

  fits_h <- list()
  for (cfg in list(
    list(nm = "Harmony + CLARIS (UMAP+Leiden->Lumb)",   emb = "umap",   cut = "leiden", ccut = "lumbermark"),
    list(nm = "Harmony + CLARIS (PaCMAP+Leiden->Lumb)", emb = "pacmap", cut = "leiden", ccut = "lumbermark"),
    list(nm = "Harmony + CLARIS (Hybrid+Leiden->Lumb)", emb = "hybrid", cut = "leiden", ccut = "lumbermark")
  )) {
    t0 <- proc.time()[["elapsed"]]
    fit <- claris(Z_harm, k = k_true, embedder = cfg$emb, cutter = cfg$cut, consensus_cutter = cfg$ccut,
                  local_scale = "none", iter = as.integer(iter), n_neighbors = 15L, oof_refine = FALSE,
                  compute_stability = TRUE, compute_rules = FALSE, compute_shap = FALSE,
                  build_index = FALSE, seed = 2026L)
    dt <- proc.time()[["elapsed"]] - t0
    ev <- eval_pancreas(fit$clusters)
    auroc <- calc_auroc(-fit$stability$obs$margin, ev$is_err)
    rec("Harmony", cfg$nm, fit$clusters, dt, auroc)
    fits_h[[cfg$emb]] <- list(fit = fit, ev = ev, auroc = auroc)
  }

  cons_genes <- fits_h$hybrid$fit$consensus
  cons_genes$raw_df <- X_hvg
  rules_genes <- extract_cluster_rules(cons_genes, max_depth = 2L)
  cl_vec <- as.character(fits_h$hybrid$fit$clusters)
  dom_ct <- vapply(rules_genes$rules$cluster, function(c1) {
    tb <- table(y_true[cl_vec == c1])
    sprintf("%s (%d/%d)", names(tb)[which.max(tb)], max(tb), sum(tb))
  }, character(1L))
  rule_tbl <- cbind(Dominant_Type = dom_ct, rules_genes$rules[, c("cluster", "rule", "precision", "recall", "f1", "fold_support", "cliff_ratio")])
  print(rule_tbl, row.names = FALSE)

  res_df <- do.call(rbind, rows)
  saveRDS(list(summary = res_df, fit_raw = fit_raw, fits_h = fits_h, rules_genes = rule_tbl),
          file.path(out_dir, "baron_pancreas_batch_results.rds"))
  utils::write.csv(res_df, file.path(out_dir, "baron_pancreas_batch_results.csv"), row.names = FALSE)
  res_df
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default) {
    idx <- match(flag, args)
    if (!is.na(idx) && idx < length(args)) args[idx + 1L] else default
  }
  data_dir <- get_arg("--data-dir", file.path(tempdir(), "claris_baron_data"))
  out_dir  <- get_arg("--out-dir",  file.path(tempdir(), "claris_baron_out"))
  iter_n   <- as.integer(get_arg("--iter", "15"))

  run_baron_benchmark(data_dir = data_dir, out_dir = out_dir, iter = iter_n)
  cat(sprintf("\nDONE: Baron multi-donor batch results written to %s\n", out_dir))
}
