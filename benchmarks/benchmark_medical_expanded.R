#!/usr/bin/env Rscript
# Expanded 5-Modality Biomedical Benchmark Suite for CLARIS
# Modular CLI runner: executes one dataset per fast invocation and caches results,
# then aggregates with peer-reviewed rank/Friedman/median/regret statistics.
#
# Datasets:
#   1. tcga        : TCGA Pan-Cancer RNA-Seq (801 x 2,000 HVGs, K=5)
#   2. wdbc        : Breast Cancer Wisconsin FNA Cytology (569 x 30, K=2)
#   3. mice        : Mice Cortex Proteomics with 1,396 real NAs (1,080 x 77, K=8)
#   4. dermatology : Clinical Dermatology / Erythemato-Squamous Histopathology (366 x 34, 8 NAs, K=6)
#   5. ctg         : Obstetric Cardiotocography Fetal Monitoring (2,126 x 21, K=3: Normal/Suspect/Pathologic)
#
# Usage:
#   Rscript benchmarks/benchmark_medical_expanded.R                                      # run all 5 cohorts
#   Rscript benchmarks/benchmark_medical_expanded.R --dataset dermatology --cache-dir <dir>
#   Rscript benchmarks/benchmark_medical_expanded.R --aggregate --cache-dir <dir>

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
  library(lumbermark)
  library(xgboost)
  library(mclust)
})

# -----------------------------------------------------------------------------
# 1. Peer-Reviewed Clustering & Unsupervised Triage Metrics (Zero Extra Deps)
# -----------------------------------------------------------------------------

compute_ari <- function(y_true, y_pred) {
  tab <- unclass(table(y_true, y_pred))
  n <- sum(tab)
  c2 <- function(v) sum(as.numeric(v) * (as.numeric(v) - 1.0) / 2.0)
  sij <- c2(tab); si <- c2(rowSums(tab)); sj <- c2(colSums(tab))
  tot <- as.numeric(n) * (as.numeric(n) - 1.0) / 2.0
  ex <- (si * sj) / tot
  den <- 0.5 * (si + sj) - ex
  if (abs(den) < 1e-12) 0.0 else (sij - ex) / den
}

compute_nmi <- function(y_true, y_pred) {
  tab <- unclass(table(y_true, y_pred))
  n <- sum(tab)
  pij <- tab / n; pi <- rowSums(pij); pj <- colSums(pij)
  nz <- which(pij > 0, arr.ind = TRUE)
  mi <- sum(pij[nz] * log(pij[nz] / (pi[nz[, 1L]] * pj[nz[, 2L]])))
  hi <- -sum(pi[pi > 0] * log(pi[pi > 0]))
  hj <- -sum(pj[pj > 0] * log(pj[pj > 0]))
  den <- 0.5 * (hi + hj)
  if (den < 1e-12) 0.0 else max(0.0, min(1.0, mi / den))
}

# Exact Adjusted Mutual Information (Vinh, Epps & Bailey, JMLR 2010, arithmetic mean)
compute_ami <- function(y_true, y_pred) {
  tab <- unclass(table(y_true, y_pred))
  N <- sum(tab)
  a <- as.numeric(rowSums(tab))
  b <- as.numeric(colSums(tab))
  if (length(a) <= 1L && length(b) <= 1L) return(1.0)
  if (length(a) <= 1L || length(b) <= 1L) return(0.0)

  pij <- tab / N
  pi <- a / N
  pj <- b / N
  nz <- which(tab > 0, arr.ind = TRUE)
  mi <- sum(pij[nz] * log((N * tab[nz]) / (a[nz[, 1L]] * b[nz[, 2L]])))
  hi <- -sum(pi[pi > 0] * log(pi[pi > 0]))
  hj <- -sum(pj[pj > 0] * log(pj[pj > 0]))

  emi <- 0.0
  for (i in seq_along(a)) {
    ai <- a[i]
    for (j in seq_along(b)) {
      bj <- b[j]
      lo <- max(1.0, ai + bj - N)
      hi_k <- min(ai, bj)
      if (lo <= hi_k) {
        ks <- seq(lo, hi_k)
        log_p <- lchoose(ai, ks) + lchoose(N - ai, bj - ks) - lchoose(N, bj)
        emi <- emi + sum((ks / N) * log((N * ks) / (ai * bj)) * exp(log_p))
      }
    }
  }
  den <- 0.5 * (hi + hj) - emi
  if (abs(den) < 1e-12) 0.0 else (mi - emi) / den
}

compute_match_and_f1 <- function(y_true, y_pred) {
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

  col_to_row <- rep(NA_character_, C)
  names(col_to_row) <- colnames(tab)
  row_to_col <- rep(NA_integer_, R)
  m <- best_mask
  while (m > 0L) {
    r <- back_row[m + 1L]
    j <- back_col[m + 1L]
    col_to_row[j] <- rownames(tab)[r]
    row_to_col[r] <- j
    m <- bitwAnd(m, bitwNot(bitwShiftL(1L, r - 1L)))
  }

  # 1-to-1 matched Macro-F1 (harmonic mean of precision & recall per true class)
  row_sums <- rowSums(tab)
  col_sums <- colSums(tab)
  per_class_f1 <- numeric(R)
  names(per_class_f1) <- rownames(tab)
  for (r in seq_len(R)) {
    j <- row_to_col[r]
    if (!is.na(j) && tab[r, j] > 0L) {
      per_class_f1[r] <- (2.0 * tab[r, j]) / (row_sums[r] + col_sums[j])
    } else {
      per_class_f1[r] <- 0.0
    }
  }
  macro_f1 <- mean(per_class_f1)

  # Minority-class best F1 (same definition as PAPER.md)
  min_r <- which.min(row_sums)
  min_f1 <- 0.0
  for (j in seq_len(C)) {
    tp <- tab[min_r, j]
    if (tp > 0L) {
      f1_j <- (2.0 * tp) / (row_sums[min_r] + col_sums[j])
      if (f1_j > min_f1) min_f1 <- f1_j
    }
  }

  mapped_pred <- col_to_row[as.character(y_pred)]
  is_correct <- !is.na(mapped_pred) & (mapped_pred == as.character(y_true))
  list(
    acc = acc, macro_f1 = macro_f1, min_f1 = min_f1,
    per_class_f1 = per_class_f1, is_correct = is_correct, map = col_to_row
  )
}

compute_auroc <- function(scores, is_pos) {
  ok <- is.finite(scores) & !is.na(is_pos)
  s <- scores[ok]
  y <- as.logical(is_pos[ok])
  n1 <- sum(y)
  n0 <- sum(!y)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  rk <- rank(s, ties.method = "average")
  (sum(rk[y]) - n1 * (n1 + 1.0) / 2.0) / (as.numeric(n1) * as.numeric(n0))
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
  vars <- apply(X_all, 2L, stats::var)
  keep <- order(vars, decreasing = TRUE)[seq_len(min(as.integer(n_top_genes), ncol(X_all)))]
  X_sub <- X_all[, sort(keep), drop = FALSE]
  list(name = "TCGA_PanCancer_RNASeq", X = X_sub, y = y, total_p = ncol(X_all), n_na = 0L, scale_mode = "none")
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
  df <- suppressMessages(as.data.frame(readxl::read_excel(file.path(exdir, "Data_Cortex_Nuclear.xls"))))

  prot_cols <- setdiff(colnames(df), c("MouseID", "Genotype", "Treatment", "Behavior", "class"))
  X <- as.matrix(df[, prot_cols, drop = FALSE])
  storage.mode(X) <- "double"
  n_na <- sum(!is.finite(X))
  for (j in seq_len(ncol(X))) {
    bad <- !is.finite(X[, j])
    if (any(bad)) X[bad, j] <- stats::median(X[!bad, j])
  }
  list(name = "Mice_Cortex_Proteomics", X = X, y = as.character(df$class), total_p = ncol(X), n_na = n_na, scale_mode = "robust")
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
  list(name = "BreastCancer_Cytology", X = X, y = y, total_p = ncol(X), n_na = 0L, scale_mode = "robust")
}

load_dermatology <- function() {
  url_derm <- "https://archive.ics.uci.edu/ml/machine-learning-databases/dermatology/dermatology.data"
  tf <- tempfile(fileext = ".data")
  on.exit(unlink(tf), add = TRUE)
  utils::download.file(url_derm, destfile = tf, mode = "wb", quiet = TRUE)
  df <- utils::read.csv(tf, header = FALSE, na.strings = "?")

  feat_names <- c(
    "erythema", "scaling", "definite_borders", "itching", "koebner_phenomenon",
    "polygonal_papules", "follicular_papules", "oral_mucosal_involvement",
    "knee_elbow_involvement", "scalp_involvement", "family_history",
    "melanin_incontinence", "eosinophils_infiltrate", "PNL_infiltrate",
    "fibrosis_papillary_dermis", "exocytosis", "acanthosis", "hyperkeratosis",
    "parakeratosis", "clubbing_rete_ridges", "elongation_rete_ridges",
    "thinning_suprapapillary_epidermis", "spongiform_pustule", "munro_microabcess",
    "focal_hypergranulosis", "disappearance_granular_layer",
    "vacuolisation_basal_layer", "spongiosis", "saw_tooth_retes",
    "follicular_horn_plug", "perifollicular_parakeratosis",
    "inflammatory_mononuclear_infiltrate", "band_like_infiltrate", "age"
  )
  X <- as.matrix(df[, 1:34, drop = FALSE])
  storage.mode(X) <- "double"
  colnames(X) <- feat_names
  n_na <- sum(!is.finite(X))
  for (j in seq_len(ncol(X))) {
    bad <- !is.finite(X[, j])
    if (any(bad)) X[bad, j] <- stats::median(X[!bad, j])
  }
  class_map <- c(
    "1" = "Psoriasis", "2" = "Seboreic_Dermatitis", "3" = "Lichen_Planus",
    "4" = "Pityriasis_Rosea", "5" = "Chronic_Dermatitis", "6" = "Pityriasis_Rubra_Pilaris"
  )
  y <- unname(class_map[as.character(df[[35L]])])
  list(name = "Dermatology_Histopathology", X = X, y = y, total_p = ncol(X), n_na = n_na, scale_mode = "robust")
}

load_ctg_obstetric <- function() {
  url_ctg <- "https://archive.ics.uci.edu/ml/machine-learning-databases/00193/CTG.xls"
  tf <- tempfile(fileext = ".xls")
  on.exit(unlink(tf), add = TRUE)
  utils::download.file(url_ctg, destfile = tf, mode = "wb", quiet = TRUE)
  df <- suppressMessages(as.data.frame(readxl::read_excel(tf, sheet = "Data", skip = 1L)))
  df <- df[!is.na(df$NSP) & df$NSP %in% c(1, 2, 3), , drop = FALSE]

  # Canonical 21 CTG fetal-heart-rate & uterine-contraction telemetry features (cols 11..31)
  X <- as.matrix(df[, 11:31, drop = FALSE])
  storage.mode(X) <- "double"
  colnames(X) <- c(
    "FHR_baseline", "accelerations", "fetal_movement", "uterine_contractions",
    "light_decelerations", "severe_decelerations", "prolonged_decelerations",
    "ASTV", "MSTV", "ALTV", "MLTV",
    "hist_width", "hist_min", "hist_max", "hist_peaks", "hist_zeros",
    "hist_mode", "hist_mean", "hist_median", "hist_variance", "hist_tendency"
  )
  n_na <- sum(!is.finite(X))
  for (j in seq_len(ncol(X))) {
    bad <- !is.finite(X[, j])
    if (any(bad)) X[bad, j] <- stats::median(X[!bad, j])
  }
  nsp_map <- c("1" = "Normal", "2" = "Suspect", "3" = "Pathologic")
  y <- unname(nsp_map[as.character(as.integer(df$NSP))])
  list(name = "Cardiotocography_Fetal", X = X, y = y, total_p = ncol(X), n_na = n_na, scale_mode = "robust")
}

# -----------------------------------------------------------------------------
# 3. Baselines & Single-Dataset Runner
# -----------------------------------------------------------------------------

compute_pca_proj <- function(X_scaled, max_pcs = 30L) {
  n_pcs <- min(as.integer(max_pcs), ncol(X_scaled) - 1L, nrow(X_scaled) - 2L)
  if (ncol(X_scaled) <= 60L) {
    pr <- stats::prcomp(X_scaled, center = FALSE, scale. = FALSE, rank. = n_pcs)
    return(pr$x)
  }
  sv <- irlba::irlba(X_scaled, nv = n_pcs)
  sweep(sv$u, 2L, sv$d, "*")
}

run_pca_snn_leiden <- function(X_scaled, k_target, knn_k = 20L, res_grid = NULL) {
  Z <- compute_pca_proj(X_scaled, max_pcs = 30L)
  N <- nrow(Z)
  k_eff <- min(as.integer(knn_k), N - 2L)
  nn <- rnndescent::nnd_knn(Z, k = as.integer(k_eff + 1L), n_threads = 4L, verbose = FALSE)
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

run_single_dataset <- function(ds, iter = 25L, nn = 15L) {
  X <- ds$X
  y <- ds$y
  name <- ds$name
  scale_mode <- ds$scale_mode
  k_t <- length(unique(y))

  cat(sprintf(
    "\n======================================================================\nDATASET: %s | N=%d, P=%d (raw P=%d, imputed NAs=%d), K=%d\n======================================================================\n",
    name, nrow(X), ncol(X), ds$total_p, ds$n_na, k_t
  ))
  cat("Class distribution:", paste(sprintf("%s=%d", names(table(y)), as.integer(table(y))), collapse = ", "), "\n\n")

  X_z <- scale(X)
  # Guard zero-variance columns cleanly if any
  bad_cols <- which(apply(X_z, 2L, function(v) any(!is.finite(v))))
  if (length(bad_cols) > 0L) X_z[, bad_cols] <- 0.0

  res_grid <- c(0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0)

  methods <- list(
    "PCA(30) + K-Means (Z)" = function() {
      Z <- compute_pca_proj(X_z, 30L)
      list(y = stats::kmeans(Z, centers = k_t, nstart = 25L, iter.max = 200L, algorithm = "Lloyd")$cluster, obj = NULL)
    },
    "PCA(30) + Ward.D2 (Z)" = function() {
      Z <- compute_pca_proj(X_z, 30L)
      list(y = as.integer(stats::cutree(stats::hclust(stats::dist(Z), method = "ward.D2"), k = k_t)), obj = NULL)
    },
    "PCA(30) + GMM / mclust (Fixed-K)" = function() {
      Z <- compute_pca_proj(X_z, 30L)
      fit <- mclust::Mclust(Z, G = k_t, verbose = FALSE)
      list(y = as.integer(fit$classification), obj = NULL)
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
      sp <- embedder_spec_v2(k = k_t, embedder = "umap", cutter = "genie", n_neighbors = nn, randomize = TRUE, local_scale = scale_mode, col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_t, n_neighbors = nn, method = "mca_umap", oof_refine = FALSE)
      list(y = res$clusters$cluster, obj = res)
    },
    "CLARIS (PaCMAP C++)" = function() {
      sp <- embedder_spec_v2(k = k_t, embedder = "pacmap", cutter = "genie", n_neighbors = nn, randomize = TRUE, local_scale = scale_mode, col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_t, n_neighbors = nn, method = "mca_umap", oof_refine = FALSE)
      list(y = res$clusters$cluster, obj = res)
    },
    "CLARIS (Hybrid)" = function() {
      sp <- embedder_spec_v2(k = k_t, embedder = "hybrid", cutter = "genie", n_neighbors = nn, randomize = TRUE, local_scale = scale_mode, col_subsample = 0.85, mst_M = 2L)
      ens <- build_cluster_ensemble_v2(X, sp, iter = iter, show_progress = FALSE)
      res <- resolve_consensus(ens, k_final = k_t, n_neighbors = nn, method = "mca_umap", oof_refine = FALSE)
      list(y = res$clusters$cluster, obj = res)
    }
  )

  rows <- list()
  triage_rows <- list()
  best_al_macro <- -Inf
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
    ami <- compute_ami(y, yp)
    nmi <- compute_nmi(y, yp)
    am <- compute_match_and_f1(y, yp)

    triage_auroc <- NA_real_
    m_corr <- NA_real_
    m_err <- NA_real_
    if (!is.null(out$obj)) {
      stab_m <- compute_cluster_stability(out$obj)
      corr_mask <- am$is_correct
      m_corr <- mean(stab_m$obs$margin[corr_mask], na.rm = TRUE)
      m_err <- if (any(!corr_mask)) mean(stab_m$obs$margin[!corr_mask], na.rm = TRUE) else NA_real_
      triage_auroc <- compute_auroc(-stab_m$obs$margin, !corr_mask)
      triage_rows[[length(triage_rows) + 1L]] <- data.frame(
        Dataset = name, Method = m_name,
        N_correct = sum(corr_mask), N_err = sum(!corr_mask),
        Margin_Correct = round(m_corr, 4L), Margin_Error = round(m_err, 4L),
        Margin_Ratio = if (is.finite(m_err) && abs(m_err) > 1e-6) round(m_corr / m_err, 2L) else NA_real_,
        Triage_AUROC = round(triage_auroc, 4L),
        stringsAsFactors = FALSE
      )
    }

    rows[[length(rows) + 1L]] <- data.frame(
      Dataset = name, Method = m_name, K_pred = length(unique(yp)),
      ARI = round(ari, 4L), AMI = round(ami, 4L), NMI = round(nmi, 4L),
      MacroF1 = round(am$macro_f1, 4L), Acc_pct = round(am$acc, 2L),
      MinF1 = round(am$min_f1, 4L), Triage_AUROC = round(triage_auroc, 4L),
      Time_s = round(dt, 2L), stringsAsFactors = FALSE
    )
    cat(sprintf(
      "  %-34s | K=%2d/%2d | ARI=%6.4f | AMI=%6.4f | MacroF1=%6.4f | MinF1=%6.4f | Acc=%5.2f%% | %5.2fs\n",
      m_name, length(unique(yp)), k_t, ari, ami, am$macro_f1, am$min_f1, am$acc, dt
    ))
    flush.console()

    if (!is.null(out$obj) && am$macro_f1 > best_al_macro) {
      best_al_macro <- am$macro_f1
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
  auroc_best <- compute_auroc(-stab$obs$margin, !corr_mask)
  cat(sprintf(
    "Stability-vs-Error Triage: Correct (n=%d) margin=%.4f | Misclassified (n=%d) margin=%.4f | Triage AUROC=%.4f\n",
    sum(corr_mask), m_corr, sum(!corr_mask), m_err, auroc_best
  ))

  # Per-true-class stability margin (crucial for CTG Normal vs Suspect vs Pathologic!)
  cls_margin <- tapply(stab$obs$margin, y, mean, na.rm = TRUE)
  cls_trans <- tapply(stab$obs$margin < 0.25, y, function(v) 100.0 * mean(v, na.rm = TRUE))
  cat("Unsupervised Margin by True Clinical Class:\n")
  for (cn in names(cls_margin)) {
    cat(sprintf("  %-26s : mean_margin = %+.4f | pct_transitional (<0.25) = %5.1f%%\n",
                cn, cls_margin[[cn]], cls_trans[[cn]]))
  }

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
  if ("cliff_ratio" %in% colnames(rdf)) rdf$cliff_ratio <- round(rdf$cliff_ratio, 3L)
  cat("\nInduced Auditable IF-THEN Biomarker Rules:\n")
  print(rdf, right = FALSE, row.names = FALSE)

  list(
    metrics = do.call(rbind, rows),
    triage = do.call(rbind, triage_rows),
    best_method = best_al_name,
    class_margin = cls_margin,
    class_trans = cls_trans,
    rules = rdf
  )
}

# -----------------------------------------------------------------------------
# 4. Cross-Dataset Rank, Median, Gap-to-Best & Friedman Aggregator
# -----------------------------------------------------------------------------

summarize_medical_results <- function(res_list) {
  all_df <- do.call(rbind, lapply(res_list, `[[`, "metrics"))
  triage_df <- do.call(rbind, lapply(res_list, `[[`, "triage"))
  datasets <- unique(all_df$Dataset)
  methods <- unique(all_df$Method)
  M <- length(datasets)
  cat(sprintf("\n================ CROSS-MODALITY BENCHMARK SUMMARY (%d BIOMEDICAL COHORTS) ================\n", M))
  cat("Datasets:", paste(datasets, collapse = ", "), "\n\n")

  summarize_metric <- function(col_name) {
    mat <- matrix(NA_real_, nrow = M, ncol = length(methods), dimnames = list(datasets, methods))
    for (d in datasets) {
      sub <- all_df[all_df$Dataset == d, , drop = FALSE]
      for (m in methods) {
        v <- sub[[col_name]][sub$Method == m]
        if (length(v) == 1L) mat[d, m] <- v
      }
    }
    # Rank per dataset (1 = best; ties averaged)
    rank_mat <- t(apply(mat, 1L, function(row) rank(-row, ties.method = "average")))
    # Gap-to-best (regret) per dataset
    gap_mat <- sweep(mat, 1L, apply(mat, 1L, max), function(x, mx) mx - x)

    fr <- tryCatch(stats::friedman.test(mat), error = function(e) NULL)
    df_out <- data.frame(
      Method = methods,
      Mean_Rank = round(colMeans(rank_mat), 2L),
      Median = round(apply(mat, 2L, stats::median), 4L),
      IQR = round(apply(mat, 2L, stats::IQR), 4L),
      Mean_Regret = round(colMeans(gap_mat), 4L),
      Mean = round(colMeans(mat), 4L),
      Top2_Wins = as.integer(colSums(rank_mat <= 2.0)),
      stringsAsFactors = FALSE
    )
    df_out <- df_out[order(df_out$Mean_Rank, df_out$Mean_Regret), , drop = FALSE]
    rownames(df_out) <- NULL
    cat(sprintf("--- Metric: %s (Friedman chi2 = %s, p = %s) ---\n",
                col_name,
                if (!is.null(fr)) sprintf("%.2f", unname(fr$statistic)) else "NA",
                if (!is.null(fr)) sprintf("%.4g", fr$p.value) else "NA"))
    print(df_out, right = FALSE, row.names = FALSE)
    cat("\n")
    list(table = df_out, matrix = mat, ranks = rank_mat, friedman = fr)
  }

  s_ari <- summarize_metric("ARI")
  s_ami <- summarize_metric("AMI")
  s_mf1 <- summarize_metric("MacroF1")
  s_min <- summarize_metric("MinF1")

  cat("--- Per-Dataset ARI Matrix ---\n")
  print(round(s_ari$matrix, 4L))
  cat("\n--- Per-Dataset AMI Matrix ---\n")
  print(round(s_ami$matrix, 4L))
  cat("\n--- Per-Dataset MacroF1 Matrix ---\n")
  print(round(s_mf1$matrix, 4L))
  cat("\n--- Per-Dataset Minority F1 Matrix ---\n")
  print(round(s_min$matrix, 4L))

  cat("\n--- Unsupervised Stability-Margin Triage AUROC (Predicting Misclassified Samples) ---\n")
  print(triage_df, right = FALSE, row.names = FALSE)

  invisible(list(all = all_df, triage = triage_df, ari = s_ari, ami = s_ami, macro_f1 = s_mf1, min_f1 = s_min))
}

aggregate_results <- function(cache_dir) {
  files <- sort(list.files(cache_dir, pattern = "^bio_bench_.*\\.rds$", full.names = TRUE))
  if (length(files) == 0L) stop("No cached bio_bench_*.rds files found in ", cache_dir)
  res_list <- lapply(files, readRDS)
  summarize_medical_results(res_list)
}

# -----------------------------------------------------------------------------
# 5. CLI Entrypoint
# -----------------------------------------------------------------------------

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

  withCallingHandlers({
    if (!is.null(ds_key)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      loader <- dataset_loaders[[tolower(ds_key)]]
      if (is.null(loader)) {
        stop("Unknown --dataset: ", ds_key, " (use tcga, mice, wdbc, dermatology, ctg)")
      }
      ds <- loader()
      out <- run_single_dataset(ds, iter = 25L, nn = 15L)
      out_rds <- file.path(cache_dir, sprintf("bio_bench_%s.rds", tolower(ds_key)))
      saveRDS(out, out_rds)
      cat(sprintf("\nSaved cached results to %s\n", out_rds))
    }
    if (do_agg) {
      aggregate_results(cache_dir)
    }
    if (is.null(ds_key) && !do_agg) {
      res_list <- lapply(dataset_loaders, function(loader) {
        run_single_dataset(loader(), iter = 25L, nn = 15L)
      })
      summarize_medical_results(res_list)
    }
  }, warning = function(w) {
    msg <- conditionMessage(w)
    warnings_seen <<- c(warnings_seen, msg)
    cat(sprintf("WARNING CAPTURED: %s\n", msg))
    invokeRestart("muffleWarning")
  })

  cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
  if (length(warnings_seen) > 0L) {
    stop("benchmark_medical_expanded.R failed strict zero-warning check.")
  }
}
