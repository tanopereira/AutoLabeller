#!/usr/bin/env Rscript
# Multi-Modality Biomedical & Biological Research Benchmark Suite
# Evaluates CLARIS (UMAP, Pure-C++ PaCMAP, Hybrid) vs. PCA+KMeans, Genie, and PCA+SNN+Leiden across:
#   1. TCGA Pan-Cancer RNA-Seq (801 patients x 20,531 genes -> top 2,000 HVGs, 5 human tumor types)
#   2. UCI Mice Cortex Proteomics (1,080 samples x 77 named proteins, 1,396 real NAs, 8 genotype/drug/learning classes)
#   3. UCI Breast Cancer Wisconsin Cytology (569 FNA biopsies x 30 named nuclear features, Malignant vs Benign)
# Includes Stability-vs-Misclassification validation, Global/Sibling TreeSHAP, and IF-THEN biomarker rules.
# Enforces strict zero-warning execution.

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(readxl)
  library(rnndescent)
  library(RSpectra)
  library(igraph)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(lumbermark)
  library(xgboost)
  library(claris)
})

# -----------------------------------------------------------------------------
# 1. Evaluation Metrics
# -----------------------------------------------------------------------------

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

compute_accuracy_and_match <- function(y_true, y_pred) {
  tab <- unclass(table(y_true, y_pred))
  R <- nrow(tab)
  C <- ncol(tab)
  stopifnot(R <= 12L)
  n_states <- bitwShiftL(1L, R)
  dp <- rep(-Inf, n_states)
  dp[1L] <- 0.0
  back_col <- integer(n_states)
  back_row <- integer(n_states)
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
        back_col[dest[improve]] <- j
        back_row[dest[improve]] <- r
      }
    }
    dp <- next_dp
  }
  best_mask <- which.max(dp) - 1L
  acc <- 100.0 * dp[best_mask + 1L] / length(y_true)

  # Reconstruct 1-to-1 cluster -> true_class mapping for error-vs-stability audit
  col_to_row <- rep(NA_character_, C)
  names(col_to_row) <- colnames(tab)
  m <- best_mask
  while (m > 0L) {
    r <- back_row[m + 1L]
    j <- back_col[m + 1L]
    col_to_row[j] <- rownames(tab)[r]
    m <- bitwAnd(m, bitwNot(bitwShiftL(1L, r - 1L)))
  }
  mapped_pred <- col_to_row[as.character(y_pred)]
  is_correct <- !is.na(mapped_pred) & (mapped_pred == as.character(y_true))
  list(acc = acc, is_correct = is_correct, map = col_to_row)
}

compute_minority_f1 <- function(y_true, y_pred) {
  sizes <- table(y_true)
  min_cls <- names(sizes)[which.min(sizes)]
  is_min <- (y_true == min_cls)
  n_min <- sum(is_min)
  best <- 0.0
  for (p in unique(y_pred)) {
    is_p <- (y_pred == p)
    tp <- sum(is_min & is_p)
    if (tp > 0L) {
      f1 <- (2.0 * tp) / (n_min + sum(is_p))
      if (f1 > best) best <- f1
    }
  }
  best
}

# -----------------------------------------------------------------------------
# 2. Biomedical Dataset Loaders (Zero-Warning Safe)
# -----------------------------------------------------------------------------

load_tcga_pancan <- function(n_top_genes = 2000L) {
  url_tar <- "https://archive.ics.uci.edu/ml/machine-learning-databases/00401/TCGA-PANCAN-HiSeq-801x20531.tar.gz"
  tf <- tempfile(fileext = ".tar.gz")
  exdir <- tempfile("tcga_")
  dir.create(exdir, recursive = TRUE)
  on.exit(unlink(tf), add = TRUE)
  on.exit(unlink(exdir, recursive = TRUE), add = TRUE)

  utils::download.file(url_tar, destfile = tf, mode = "wb", quiet = TRUE)
  utils::untar(tf, exdir = exdir)
  sub_dir <- file.path(exdir, "TCGA-PANCAN-HiSeq-801x20531")

  dt_x <- data.table::fread(file.path(sub_dir, "data.csv"), header = TRUE, data.table = FALSE, showProgress = FALSE)
  dt_y <- data.table::fread(file.path(sub_dir, "labels.csv"), header = TRUE, data.table = FALSE, showProgress = FALSE)

  X_all <- as.matrix(dt_x[, -1L, drop = FALSE])
  storage.mode(X_all) <- "double"
  y <- as.character(dt_y[[ncol(dt_y)]])
  stopifnot(length(y) == nrow(X_all), length(unique(y)) >= 2L)

  # Unsupervised top high-variance gene selection (same 2,000 genes for all methods)
  vars <- apply(X_all, 2L, stats::var)
  keep <- order(vars, decreasing = TRUE)[seq_len(min(as.integer(n_top_genes), ncol(X_all)))]
  X_sub <- X_all[, sort(keep), drop = FALSE]
  list(X = X_sub, y = y, total_p = ncol(X_all), n_na = 0L)
}

load_mice_proteomics <- function() {
  url_zip <- "https://archive.ics.uci.edu/static/public/342/mice+protein+expression.zip"
  tf <- tempfile(fileext = ".zip")
  exdir <- tempfile("mice_")
  dir.create(exdir, recursive = TRUE)
  on.exit(unlink(tf), add = TRUE)
  on.exit(unlink(exdir, recursive = TRUE), add = TRUE)

  utils::download.file(url_zip, destfile = tf, mode = "wb", quiet = TRUE)
  utils::unzip(tf, exdir = exdir)
  df <- as.data.frame(readxl::read_excel(file.path(exdir, "Data_Cortex_Nuclear.xls")))

  prot_cols <- setdiff(colnames(df), c("MouseID", "Genotype", "Treatment", "Behavior", "class"))
  X <- as.matrix(df[, prot_cols, drop = FALSE])
  storage.mode(X) <- "double"
  n_na <- sum(!is.finite(X))
  # Impute real missing protein measurements with column medians cleanly for all methods
  for (j in seq_len(ncol(X))) {
    bad <- !is.finite(X[, j])
    if (any(bad)) {
      X[bad, j] <- stats::median(X[!bad, j])
    }
  }
  y <- as.character(df$class)
  list(X = X, y = y, total_p = ncol(X), n_na = n_na)
}

load_wdbc_clinical <- function() {
  url_wdbc <- "https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wdbc.data"
  tf <- tempfile(fileext = ".csv")
  on.exit(unlink(tf), add = TRUE)
  utils::download.file(url_wdbc, destfile = tf, mode = "wb", quiet = TRUE)
  df <- data.table::fread(tf, header = FALSE, data.table = FALSE, showProgress = FALSE)

  base_feats <- c(
    "radius", "texture", "perimeter", "area", "smoothness",
    "compactness", "concavity", "concave_points", "symmetry", "fractal_dim"
  )
  feat_names <- c(paste0(base_feats, "_mean"), paste0(base_feats, "_se"), paste0(base_feats, "_worst"))
  X <- as.matrix(df[, 3:32, drop = FALSE])
  storage.mode(X) <- "double"
  colnames(X) <- feat_names
  y <- ifelse(df[, 2L] == "M", "Malignant", "Benign")
  list(X = X, y = y, total_p = ncol(X), n_na = 0L)
}

# -----------------------------------------------------------------------------
# 3. Baselines & Full Dataset Runner
# -----------------------------------------------------------------------------

compute_pca_proj <- function(X_scaled, max_pcs = 30L) {
  n_pcs <- min(as.integer(max_pcs), ncol(X_scaled) - 1L, nrow(X_scaled) - 2L)
  if (ncol(X_scaled) <= 30L) {
    pr <- stats::prcomp(X_scaled, center = FALSE, scale. = FALSE)
    return(pr$x)
  }
  sv <- irlba::irlba(X_scaled, nv = n_pcs)
  sweep(sv$u, 2L, sv$d, "*")
}

run_pca_snn_leiden <- function(X_scaled, k_target, knn_k = 20L, res_grid = NULL) {
  Z <- compute_pca_proj(X_scaled, max_pcs = 30L)
  N <- nrow(Z)
  k_eff <- min(as.integer(knn_k), N - 2L)
  n_thr <- parallel::detectCores()
  if (is.na(n_thr) || n_thr < 1L) n_thr <- 1L
  nn <- rnndescent::nnd_knn(Z, k = as.integer(k_eff + 1L), n_threads = as.integer(n_thr), verbose = FALSE)
  i_idx <- c(seq_len(N), rep(seq_len(N), times = ncol(nn$idx)))
  j_idx <- c(seq_len(N), as.vector(nn$idx))
  B <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1.0, dims = c(N, N))
  B@x[] <- 1.0
  S <- Matrix::tcrossprod(B)
  tril_S <- Matrix::summary(Matrix::tril(S, k = -1L))
  kp <- which(tril_S$x >= 2.0)
  if (length(kp) < N) kp <- which(tril_S$x >= 1.0)
  sh <- tril_S$x[kp]
  w <- sh / (2.0 * (k_eff + 1.0) - sh)

  g <- igraph::make_empty_graph(n = N, directed = FALSE)
  el <- as.vector(rbind(tril_S$i[kp], tril_S$j[kp]))
  g <- igraph::add_edges(g, el, weight = w)

  run_at <- function(r) {
    as.integer(igraph::cluster_leiden(
      g, objective_function = "modularity", weights = igraph::E(g)$weight,
      resolution = r, n_iterations = 5L
    )$membership)
  }
  if (is.null(res_grid)) return(run_at(1.0))

  best_m <- NULL; best_dk <- Inf; best_d1 <- Inf
  for (r in res_grid) {
    m <- run_at(r)
    dk <- abs(length(unique(m)) - k_target)
    d1 <- abs(r - 1.0)
    if (dk < best_dk || (dk == best_dk && d1 < best_d1)) {
      best_dk <- dk; best_d1 <- d1; best_m <- m
    }
  }
  best_m
}

run_bio_dataset <- function(name, ds, scale_mode = "robust", cutter = "genie", iter = 25L, nn = 15L) {
  X <- ds$X
  y <- ds$y
  k_t <- length(unique(y))
  cat(sprintf(
    "\n======================================================================\nDATASET: %s | N=%d, P=%d (raw P=%d, imputed NAs=%d), K=%d\n======================================================================\n",
    name, nrow(X), ncol(X), ds$total_p, ds$n_na, k_t
  ))
  cat("Class distribution:", paste(sprintf("%s=%d", names(table(y)), as.integer(table(y))), collapse = ", "), "\n\n")

  X_z <- scale(X)
  res_grid <- c(0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0)

  methods <- list(
    "PCA(30) + K-Means (Z)" = function() {
      Z <- compute_pca_proj(X_z, 30L)
      list(y = stats::kmeans(Z, centers = k_t, nstart = 25L, iter.max = 200L, algorithm = "Lloyd")$cluster, obj = NULL)
    },
    "Direct Genie (Z)" = function() {
      list(y = as.integer(stats::cutree(genieclust::gclust(X_z, gini_threshold = 0.3), k = k_t)), obj = NULL)
    },
    "PCA(30) + SNN + Leiden (res=1.0)" = function() {
      list(y = run_pca_snn_leiden(X_z, k_target = k_t, knn_k = 20L, res_grid = NULL), obj = NULL)
    },
    "PCA(30) + SNN + Leiden (tuned-K)" = function() {
      list(y = run_pca_snn_leiden(X_z, k_target = k_t, knn_k = 20L, res_grid = res_grid), obj = NULL)
    },
    "CLARIS (UMAP)" = function() {
      sp <- embedder_spec_v2(k = k_t, embedder = "umap", cutter = cutter, n_neighbors = nn, randomize = TRUE, local_scale = scale_mode, col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_t, n_neighbors = nn, method = "mca_umap", oof_refine = FALSE)
      list(y = res$clusters$cluster, obj = res)
    },
    "CLARIS (PaCMAP C++)" = function() {
      sp <- embedder_spec_v2(k = k_t, embedder = "pacmap", cutter = cutter, n_neighbors = nn, randomize = TRUE, local_scale = scale_mode, col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_t, n_neighbors = nn, method = "mca_umap", oof_refine = FALSE)
      list(y = res$clusters$cluster, obj = res)
    },
    "CLARIS (Hybrid)" = function() {
      sp <- embedder_spec_v2(k = k_t, embedder = "hybrid", cutter = cutter, n_neighbors = nn, randomize = TRUE, local_scale = scale_mode, col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_t, n_neighbors = nn, method = "mca_umap", oof_refine = FALSE)
      list(y = res$clusters$cluster, obj = res)
    }
  )

  rows <- list()
  best_al_ari <- -Inf
  best_al_name <- NULL
  best_al_res <- NULL
  best_al_match <- NULL

  for (m_name in names(methods)) {
    set.seed(2026L)
    t0 <- proc.time()[["elapsed"]]
    out <- methods[[m_name]]()
    dt <- proc.time()[["elapsed"]] - t0

    yp <- out$y
    ari <- compute_ari(y, yp)
    nmi <- compute_nmi(y, yp)
    am <- compute_accuracy_and_match(y, yp)
    mf1 <- compute_minority_f1(y, yp)

    rows[[length(rows) + 1L]] <- data.frame(
      Dataset = name, Method = m_name, K_pred = length(unique(yp)),
      ARI = round(ari, 4L), NMI = round(nmi, 4L),
      Acc_pct = round(am$acc, 2L), MinF1 = round(mf1, 4L),
      Time_s = round(dt, 2L), stringsAsFactors = FALSE
    )
    cat(sprintf(
      "  %-34s | K=%2d/%2d | ARI=%6.4f | NMI=%6.4f | Acc=%5.2f%% | MinF1=%6.4f | %5.2fs\n",
      m_name, length(unique(yp)), k_t, ari, nmi, am$acc, mf1, dt
    ))
    flush.console()

    if (!is.null(out$obj) && ari > best_al_ari) {
      best_al_ari <- ari
      best_al_name <- m_name
      best_al_res <- out$obj
      best_al_match <- am
    }
  }

  # Explanatory Deep-Dive on Best CLARIS Solution
  cat(sprintf("\n--- Explanatory Research Analysis: %s on %s ---\n", best_al_name, name))
  stab <- compute_cluster_stability(best_al_res)
  corr_mask <- best_al_match$is_correct
  m_corr <- mean(stab$obs$margin[corr_mask], na.rm = TRUE)
  m_err <- if (any(!corr_mask)) mean(stab$obs$margin[!corr_mask], na.rm = TRUE) else NA_real_
  cat(sprintf(
    "Stability-vs-Error Validation (Unsupervised Margin): Correct (n=%d) mean margin = %.4f | Misclassified (n=%d) mean margin = %.4f\n",
    sum(corr_mask), m_corr, sum(!corr_mask), m_err
  ))

  # Map cluster -> matched true biological label
  stab_df <- as.data.frame(stab$cluster_summary)
  stab_df$matched_class <- best_al_match$map[as.character(stab_df$cluster)]
  stab_df$mean_stability <- round(stab_df$mean_stability, 4L)
  stab_df$median_margin <- round(stab_df$median_margin, 4L)
  stab_df$pct_transitional <- round(stab_df$pct_transitional, 1L)
  print(stab_df, right = FALSE, row.names = FALSE)

  shap_exp <- explain_clusters_shap(best_al_res, top_n = 3L)
  cat("\nTop Global & Contrastive Sibling TreeSHAP Biomarkers:\n")
  print(shap_exp, top_k = 3L)

  rules_obj <- extract_cluster_rules(best_al_res, max_depth = 2L, min_support = 5L)
  rdf <- as.data.frame(rules_obj$rules)
  rdf$matched_class <- best_al_match$map[as.character(rdf$cluster)]
  rdf$precision <- round(rdf$precision, 3L)
  rdf$recall <- round(rdf$recall, 3L)
  rdf$f1 <- round(rdf$f1, 3L)
  cat("\nInduced Auditable IF-THEN Biomarker Rules:\n")
  print(rdf, right = FALSE, row.names = FALSE)

  do.call(rbind, rows)
}

# -----------------------------------------------------------------------------
# 4. Run 3-Modality Biomedical Benchmark Suite
# -----------------------------------------------------------------------------

if (sys.nframe() == 0L) {
  warnings_seen <- character(0)
  withCallingHandlers({
    cat("Loading TCGA Pan-Cancer RNA-Seq (UCI #401)...\n")
    ds_tcga <- load_tcga_pancan(n_top_genes = 2000L)
    r_tcga <- run_bio_dataset("TCGA_PanCancer_RNASeq", ds_tcga, scale_mode = "none", cutter = "genie", iter = 25L, nn = 15L)

    cat("\nLoading UCI Mice Cortex Proteomics...\n")
    ds_mice <- load_mice_proteomics()
    r_mice <- run_bio_dataset("Mice_Cortex_Proteomics", ds_mice, scale_mode = "robust", cutter = "genie", iter = 25L, nn = 15L)

    cat("\nLoading UCI Breast Cancer Wisconsin Cytology...\n")
    ds_wdbc <- load_wdbc_clinical()
    r_wdbc <- run_bio_dataset("BreastCancer_Cytology", ds_wdbc, scale_mode = "robust", cutter = "genie", iter = 25L, nn = 15L)

    all_bio <- rbind(r_tcga, r_mice, r_wdbc)
    m_order <- unique(all_bio$Method)
    agg <- do.call(rbind, lapply(m_order, function(m) {
      d <- all_bio[all_bio$Method == m, , drop = FALSE]
      data.frame(
        Method = m,
        Mean_ARI = round(mean(d$ARI), 4L),
        Mean_NMI = round(mean(d$NMI), 4L),
        Mean_Acc_pct = round(mean(d$Acc_pct), 2L),
        Mean_MinF1 = round(mean(d$MinF1), 4L),
        Mean_Time_s = round(mean(d$Time_s), 2L),
        stringsAsFactors = FALSE
      )
    }))
    agg <- agg[order(-agg$Mean_ARI, -agg$Mean_Acc_pct), , drop = FALSE]
    rownames(agg) <- NULL
    cat("\n================ 3-MODALITY BIOMEDICAL LEADERBOARD ================\n")
    print(agg, right = FALSE, row.names = FALSE)
  }, warning = function(w) {
    msg <- conditionMessage(w)
    warnings_seen <<- c(warnings_seen, msg)
    cat(sprintf("WARNING CAPTURED: %s\n", msg))
    invokeRestart("muffleWarning")
  })

  cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
  if (length(warnings_seen) > 0L) {
    stop("benchmark_biology_suite.R failed strict zero-warning check.")
  }
}
