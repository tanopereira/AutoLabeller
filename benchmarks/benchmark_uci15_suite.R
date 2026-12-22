#!/usr/bin/env Rscript
# Section 3.6: Expanded M = 15 Pre-Registered Biomedical Benchmark Suite
# Evaluates 10 additional public UCI biomedical cohorts (UCI #39, #45, #102, #110, #174,
# #192, #212, #451, #571, #759) alongside the 5 core clinical/omics cohorts from
# benchmarks/benchmark_medical_expanded.R and benchmarks/benchmark_medical_autok.R
# under identical frozen Fixed-K (iter = 25) and Blind Auto-K (k_max = 12, iter = 20) protocols,
# with Friedman omnibus tests, Nemenyi CD, and Holm-adjusted paired Wilcoxon post-hoc tests.
#
# Usage:
#   Rscript benchmarks/benchmark_uci15_suite.R [--data-dir <dir>] [--out-dir <dir>] [--orig5-rds <path>]

suppressPackageStartupMessages({
  library(claris)
  library(readxl)
  library(mclust)
  library(dbscan)
  library(igraph)
  library(rnndescent)
  library(genieclust)
  library(deadwood)
  library(xgboost)
})

ensure_uci10_data <- function(uci_dir) {
  dir.create(uci_dir, recursive = TRUE, showWarnings = FALSE)
  fetch <- function(url, dest) {
    if (!file.exists(dest)) {
      dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
      utils::download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
    }
  }
  fetch_zip <- function(url, zip_name, ex_sub) {
    ex_dir <- file.path(uci_dir, ex_sub)
    if (!dir.exists(ex_dir) || length(list.files(ex_dir)) == 0L) {
      zp <- file.path(uci_dir, zip_name)
      fetch(url, zp)
      dir.create(ex_dir, recursive = TRUE, showWarnings = FALSE)
      utils::unzip(zp, exdir = ex_dir)
    }
  }

  fetch("https://archive.ics.uci.edu/ml/machine-learning-databases/00571/hcvdat0.csv", file.path(uci_dir, "hcv.csv"))
  fetch("https://archive.ics.uci.edu/ml/machine-learning-databases/parkinsons/parkinsons.data", file.path(uci_dir, "parkinsons.data"))
  fetch("https://archive.ics.uci.edu/ml/machine-learning-databases/thyroid-disease/new-thyroid.data", file.path(uci_dir, "new_thyroid.data"))
  fetch("https://archive.ics.uci.edu/ml/machine-learning-databases/ecoli/ecoli.data", file.path(uci_dir, "ecoli.data"))
  fetch("https://archive.ics.uci.edu/ml/machine-learning-databases/yeast/yeast.data", file.path(uci_dir, "yeast.data"))
  fetch("https://archive.ics.uci.edu/ml/machine-learning-databases/heart-disease/processed.cleveland.data", file.path(uci_dir, "heart_cleveland.data"))
  fetch("https://archive.ics.uci.edu/ml/machine-learning-databases/00451/dataR2.csv", file.path(uci_dir, "coimbra.csv"))
  fetch_zip("https://archive.ics.uci.edu/static/public/192/breast+tissue.zip", "breast_tissue.zip", "breast_tissue")
  fetch_zip("https://archive.ics.uci.edu/static/public/212/vertebral+column.zip", "vertebral.zip", "vertebral")
  fetch_zip("https://archive.ics.uci.edu/static/public/759/glioma+grading+clinical+and+mutation+features+dataset.zip", "glioma.zip", "glioma")
}

prep_dense_uci <- function(X_df, y_vec, name, scale_mode = "robust_bimodal") {
  X_mat <- as.data.frame(lapply(X_df, function(col) {
    if (is.numeric(col)) return(as.numeric(col))
    suppressWarnings(num <- as.numeric(as.character(col)))
    if (sum(!is.na(num)) > 0.5 * length(col)) return(num)
    as.numeric(as.factor(as.character(col)))
  }))
  keep <- vapply(X_mat, function(col) {
    v <- col[is.finite(col)]
    length(v) > 2L && stats::sd(v) > 1e-12
  }, logical(1L))
  X_mat <- as.matrix(X_mat[, keep, drop = FALSE])
  storage.mode(X_mat) <- "double"
  for (j in seq_len(ncol(X_mat))) {
    na_idx <- which(!is.finite(X_mat[, j]))
    if (length(na_idx) > 0L) X_mat[na_idx, j] <- stats::median(X_mat[-na_idx, j])
  }
  list(X = X_mat, y = as.character(y_vec), name = name, scale_mode = scale_mode)
}

get_uci10_loaders <- function(uci_dir) {
  list(
    hcv = function() {
      df <- utils::read.csv(file.path(uci_dir, "hcv.csv"), stringsAsFactors = FALSE)
      prep_dense_uci(df[, setdiff(names(df), c("X", "Category")), drop = FALSE], df$Category, "HCV_Clinical_Panel")
    },
    parkinsons = function() {
      df <- utils::read.csv(file.path(uci_dir, "parkinsons.data"), stringsAsFactors = FALSE)
      prep_dense_uci(df[, setdiff(names(df), c("name", "status")), drop = FALSE], ifelse(df$status == 1, "Parkinsons", "Healthy"), "Parkinsons_Vocal")
    },
    thyroid = function() {
      df <- utils::read.csv(file.path(uci_dir, "new_thyroid.data"), header = FALSE)
      X <- df[, -1L, drop = FALSE]
      colnames(X) <- c("T3_resin", "Thyroxin", "Triiodothyronine", "TSH", "Max_TSH_diff")
      prep_dense_uci(X, c("Normal", "Hyper", "Hypo")[df$V1], "Thyroid_Endocrine")
    },
    ecoli = function() {
      df <- utils::read.table(file.path(uci_dir, "ecoli.data"), stringsAsFactors = FALSE)
      X <- df[, 2:8, drop = FALSE]; colnames(X) <- c("mcg", "gvh", "lip", "chg", "aac", "alm1", "alm2")
      prep_dense_uci(X, df$V9, "Ecoli_Proteins")
    },
    yeast = function() {
      df <- utils::read.table(file.path(uci_dir, "yeast.data"), stringsAsFactors = FALSE)
      X <- df[, 2:9, drop = FALSE]; colnames(X) <- c("mcg", "gvh", "alm", "mit", "erl", "pox", "vac", "nuc")
      prep_dense_uci(X, df$V10, "Yeast_Proteins")
    },
    breast_tissue = function() {
      xls <- list.files(file.path(uci_dir, "breast_tissue"), pattern = "\\.xls$", recursive = TRUE, full.names = TRUE)[1L]
      bt <- as.data.frame(readxl::read_excel(xls, sheet = "Data"))
      prep_dense_uci(bt[, -(1:2), drop = FALSE], bt$Class, "BreastTissue_EIS")
    },
    vertebral = function() {
      dat <- list.files(file.path(uci_dir, "vertebral"), pattern = "column_3C\\.dat$", recursive = TRUE, full.names = TRUE)[1L]
      df <- utils::read.table(dat, stringsAsFactors = FALSE)
      X <- df[, 1:6, drop = FALSE]; colnames(X) <- c("pelvic_inc", "pelvic_tilt", "lumbar_lord", "sacral_slope", "pelvic_rad", "spondyl_grade")
      prep_dense_uci(X, df$V7, "Vertebral_Ortho")
    },
    heart = function() {
      df <- utils::read.csv(file.path(uci_dir, "heart_cleveland.data"), header = FALSE, na.strings = "?")
      X <- df[, 1:13, drop = FALSE]
      colnames(X) <- c("age", "sex", "cp", "trestbps", "chol", "fbs", "restecg", "thalach", "exang", "oldpeak", "slope", "ca", "thal")
      prep_dense_uci(X, ifelse(df$V14 == 0, "NoDisease", "HeartDisease"), "Heart_Cleveland")
    },
    coimbra = function() {
      df <- utils::read.csv(file.path(uci_dir, "coimbra.csv"), stringsAsFactors = FALSE)
      prep_dense_uci(df[, setdiff(names(df), "Classification"), drop = FALSE], ifelse(df$Classification == 1, "Healthy", "BreastCancer"), "BreastCancer_Coimbra")
    },
    glioma = function() {
      csv <- list.files(file.path(uci_dir, "glioma"), pattern = "TCGA_InfoWithGrade\\.csv$", recursive = TRUE, full.names = TRUE)[1L]
      df <- utils::read.csv(csv, stringsAsFactors = FALSE)
      prep_dense_uci(df[, setdiff(names(df), "Grade"), drop = FALSE], ifelse(df$Grade == 0, "LGG", "GBM"), "TCGA_Glioma_Grading")
    }
  )
}

run_uci15_benchmark <- function(data_dir, out_dir, orig5_rds = NULL, bench_dir = "benchmarks") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ensure_uci10_data(data_dir)

  env_fk <- new.env(parent = globalenv())
  env_ak <- new.env(parent = globalenv())
  source(file.path(bench_dir, "benchmark_medical_expanded.R"), local = env_fk)
  source(file.path(bench_dir, "benchmark_medical_autok.R"), local = env_ak)

  uci10_loaders <- get_uci10_loaders(data_dir)
  fixedk_list <- list(); autok_list <- list()

  for (key in names(uci10_loaders)) {
    ds <- uci10_loaders[[key]]()
    fk_file <- file.path(out_dir, sprintf("fixedk_%s.rds", key))
    ak_file <- file.path(out_dir, sprintf("autok_%s.rds", key))
    if (file.exists(fk_file)) {
      fixedk_list[[key]] <- readRDS(fk_file)
    } else {
      set.seed(2026L)
      fixedk_list[[key]] <- env_fk$run_single_dataset(ds, iter = 25L, nn = 15L)
      saveRDS(fixedk_list[[key]], fk_file)
    }
    if (file.exists(ak_file)) {
      autok_list[[key]] <- readRDS(ak_file)
    } else {
      set.seed(2026L)
      autok_list[[key]] <- env_ak$run_autok_dataset(ds, k_max = 12L, iter = 20L, nn = 15L)
      saveRDS(autok_list[[key]], ak_file)
    }
  }

  # Load or compute the 5 core biomedical cohorts
  if (!is.null(orig5_rds) && file.exists(orig5_rds)) {
    s12 <- readRDS(orig5_rds)
    orig5_fk <- s12$table33_df
    orig5_ak <- s12$s2_all
  } else {
    orig5_fk_list <- list(); orig5_ak_list <- list()
    for (key in c("tcga", "wdbc", "mice", "dermatology", "ctg")) {
      ds <- env_fk$load_medical_dataset(key)
      fk_file <- file.path(out_dir, sprintf("fixedk_%s.rds", key))
      ak_file <- file.path(out_dir, sprintf("autok_%s.rds", key))
      if (!file.exists(fk_file)) { set.seed(2026L); saveRDS(env_fk$run_single_dataset(ds, iter = 25L, nn = 15L), fk_file) }
      if (!file.exists(ak_file)) { set.seed(2026L); saveRDS(env_ak$run_autok_dataset(ds, k_max = 12L, iter = 20L, nn = 15L), ak_file) }
      orig5_fk_list[[key]] <- readRDS(fk_file)$metrics
      orig5_ak_list[[key]] <- readRDS(ak_file)
    }
    orig5_fk <- do.call(rbind, orig5_fk_list)
    orig5_ak <- do.call(rbind, orig5_ak_list)
  }

  norm_fk <- function(df) {
    df$Method <- gsub("CLARIS \\(PaCMAP C\\+\\+\\)", "CLARIS (PaCMAP)", df$Method)
    df$Method <- gsub("^PCA\\(30\\) \\+ ", "PCA + ", df$Method)
    df$Method <- gsub(" \\(Z\\)$", "", df$Method)
    df$Method <- gsub(" \\(Fixed-K\\)$", "", df$Method)
    df$Method <- gsub("^Leiden \\(res=1\\.0\\)$", "PCA + SNN + Leiden (res=1.0)", df$Method)
    df$Method <- gsub("^Leiden \\(tuned-K\\)$", "PCA + SNN + Leiden (tuned-K)", df$Method)
    df[, c("Dataset", "Method", "K_pred", "ARI", "AMI", "MacroF1", "MinF1")]
  }

  new10_fk <- do.call(rbind, lapply(fixedk_list, `[[`, "metrics"))
  all15_fk <- rbind(norm_fk(orig5_fk), norm_fk(new10_fk))
  all15_fk <- all15_fk[!duplicated(paste(all15_fk$Dataset, all15_fk$Method)), ]
  methods9 <- unique(norm_fk(new10_fk)$Method)
  all15_fk <- all15_fk[all15_fk$Method %in% methods9, , drop = FALSE]
  datasets15 <- unique(all15_fk$Dataset)

  compute_m15_stats <- function(df, metric_col) {
    M <- length(datasets15); K_m <- length(methods9)
    mat <- matrix(NA_real_, M, K_m, dimnames = list(datasets15, methods9))
    for (d in datasets15) {
      sub <- df[df$Dataset == d, , drop = FALSE]
      for (m in methods9) {
        v <- sub[[metric_col]][sub$Method == m]
        if (length(v) == 1L) mat[d, m] <- v
      }
    }
    ranks <- t(apply(mat, 1L, function(r) rank(-r, ties.method = "average")))
    regret <- sweep(-mat, 1L, apply(mat, 1L, max), "+")
    ft <- stats::friedman.test(mat)
    q_05 <- stats::qtukey(0.95, nmeans = K_m, df = Inf) / sqrt(2)
    cd_05 <- q_05 * sqrt(K_m * (K_m + 1) / (6 * M))
    summ <- data.frame(
      Method = methods9, Mean_Rank = round(colMeans(ranks), 2),
      Median = round(apply(mat, 2L, stats::median), 4),
      Mean_Regret = round(colMeans(regret), 4),
      Arith_Mean = round(colMeans(mat), 4),
      Wins = colSums(ranks <= 1.5), stringsAsFactors = FALSE
    )
    summ <- summ[order(summ$Mean_Rank, summ$Mean_Regret), ]
    rownames(summ) <- NULL
    cat(sprintf("\n--- %s (M = %d | Friedman chi2 = %.2f, df = %d, p = %.4g | Nemenyi CD_0.05 = %.2f) ---\n",
                metric_col, M, unname(ft$statistic), unname(ft$parameter), ft$p.value, cd_05))
    print(summ, row.names = FALSE)
    list(mat = mat, ranks = ranks, friedman = ft, cd_05 = cd_05, summary = summ)
  }

  st_ari <- compute_m15_stats(all15_fk, "ARI")
  st_ami <- compute_m15_stats(all15_fk, "AMI")
  st_mf1 <- compute_m15_stats(all15_fk, "MacroF1")

  map_ak <- function(df) {
    df$Method <- gsub("^CLARIS Auto-K \\(UMAP \\+ OOF\\)$", "CLARIS Auto-K (UMAP+OOF)", df$Method)
    df$Method <- gsub("^CLARIS Auto-K \\(Hybrid \\+ OOF\\)$", "CLARIS Auto-K (Hybrid+OOF)", df$Method)
    df$Method <- gsub("^CLARIS Auto-K \\(Hybrid, no-OOF\\)$", "CLARIS Auto-K (Hybrid, no-OOF)", df$Method)
    df[, c("Dataset", "Method", "K_true", "K_pred", "K_err", "ARI", "AMI", "MacroF1")]
  }
  new10_ak <- do.call(rbind, autok_list)
  all15_ak <- rbind(map_ak(orig5_ak), map_ak(new10_ak))
  ak_methods <- intersect(unique(map_ak(orig5_ak)$Method), unique(map_ak(new10_ak)$Method))
  all15_ak <- all15_ak[all15_ak$Method %in% ak_methods, , drop = FALSE]
  all15_ak <- all15_ak[!duplicated(paste(all15_ak$Dataset, all15_ak$Method)), ]

  ak_agg <- env_ak$summarize_autok_results(all15_ak)
  ak_ds <- unique(all15_ak$Dataset)
  mat_dk <- matrix(NA_real_, length(ak_ds), length(ak_methods), dimnames = list(ak_ds, ak_methods))
  mat_ak_ari <- mat_dk
  for (d in ak_ds) {
    sub <- all15_ak[all15_ak$Dataset == d, ]
    for (m in ak_methods) {
      mat_dk[d, m] <- sub$K_err[sub$Method == m]
      mat_ak_ari[d, m] <- sub$ARI[sub$Method == m]
    }
  }
  ft_dk <- stats::friedman.test(mat_dk)
  ft_ak_ari <- stats::friedman.test(mat_ak_ari)
  cat(sprintf("\nAuto-K Friedman |Delta K|: chi2 = %.2f, df = %d, p = %.4g\n", unname(ft_dk$statistic), unname(ft_dk$parameter), ft_dk$p.value))
  cat(sprintf("Auto-K Friedman ARI      : chi2 = %.2f, df = %d, p = %.4g\n", unname(ft_ak_ari$statistic), unname(ft_ak_ari$parameter), ft_ak_ari$p.value))

  new10_triage <- do.call(rbind, lapply(fixedk_list, `[[`, "triage"))
  out_obj <- list(
    all15_fk = all15_fk, st_ari = st_ari, st_ami = st_ami, st_mf1 = st_mf1,
    new10_triage = new10_triage, all15_ak = all15_ak, ak_agg = ak_agg,
    ft_dk = ft_dk, ft_ak_ari = ft_ak_ari
  )
  saveRDS(out_obj, file.path(out_dir, "m15_master_summary.rds"))
  out_obj
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default) {
    idx <- match(flag, args)
    if (!is.na(idx) && idx < length(args)) args[idx + 1L] else default
  }
  data_dir  <- get_arg("--data-dir",  file.path(tempdir(), "claris_uci10_data"))
  out_dir   <- get_arg("--out-dir",   file.path(tempdir(), "claris_uci15_out"))
  orig5_rds <- get_arg("--orig5-rds", NULL)

  # Resolve benchmarks/ directory relative to current working directory
  bench_dir <- if (dir.exists("benchmarks")) "benchmarks" else "."
  run_uci15_benchmark(data_dir = data_dir, out_dir = out_dir, orig5_rds = orig5_rds, bench_dir = bench_dir)
  cat(sprintf("\nDONE: M = 15 biomedical suite summary saved to %s\n", out_dir))
}
