#!/usr/bin/env Rscript
# Benchmark: Zero-Python Embedder Modularity Inside CLARIS (claris)
# Compares UMAP (uwot), Pure-C++ PaCMAP (Rcpp + rnndescent), Self-Tuning Diffusion Maps (RSpectra),
# and Hybrid Multi-Embedder Consensus (UMAP + PaCMAP + Diffusion) across 4 tabular/geometric sets
# plus optional 10x Genomics PBMC 3k sparse dgCMatrix (strict zero-warning enforcement).

suppressPackageStartupMessages({
  library(claris)
  library(Matrix)
  library(rnndescent)
  library(RSpectra)
  library(irlba)
  library(genieclust)
  library(deadwood)
  library(lumbermark)
  library(xgboost)
})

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

embedders <- c("umap", "pacmap", "diffusion", "hybrid")

ds_specs <- list(
  chainlink = list(name = "fcps/chainlink", loader = function() load_gagolewski("fcps", "chainlink"), cutter = "genie",      scale = "none"),
  unbalance = list(name = "sipu/unbalance", loader = function() load_gagolewski("sipu", "unbalance"), cutter = "lumbermark", scale = "none"),
  wdbc      = list(name = "uci/wdbc",       loader = function() load_gagolewski("uci", "wdbc"),       cutter = "genie",      scale = "robust"),
  nested    = list(name = "Nested_Micro",   loader = function() make_nested_micro(2026L),             cutter = "lumbermark", scale = "robust_bimodal")
)

run_one_embedder_ds <- function(sp) {
  ds <- sp$loader()
  df <- ds$X
  y_true <- ds$y_true
  mask <- which(y_true > 0L)
  k_t <- length(unique(y_true[mask]))
  cat(sprintf("=== Dataset: %s (N=%d, D=%d, K=%d | cutter=%s, scale=%s) ===\n",
              sp$name, nrow(df), ncol(df), k_t, sp$cutter, sp$scale))
  rows <- list()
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
    rows[[length(rows) + 1L]] <- data.frame(
      Dataset = sp$name, Embedder = emb_name, ARI = round(ari, 4L),
      NMI = round(nmi, 4L), Time_s = round(dt, 2L), stringsAsFactors = FALSE
    )
    cat(sprintf("  %-10s | ARI=%6.4f | NMI=%6.4f | %5.2fs\n", emb_name, ari, nmi, dt))
    flush.console()
  }
  do.call(rbind, rows)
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
      sp <- ds_specs[[tolower(ds_key)]]
      if (is.null(sp)) stop("Unknown --dataset: ", ds_key)
      out <- run_one_embedder_ds(sp)
      saveRDS(out, file.path(cache_dir, sprintf("a3_%s.rds", tolower(ds_key))))
    } else if (do_agg) {
      files <- file.path(cache_dir, sprintf("a3_%s.rds", names(ds_specs)))
      missing <- files[!file.exists(files)]
      if (length(missing) > 0L) {
        stop("Missing cached benchmark file(s): ", paste(missing, collapse = ", "))
      }
      tab_df <- do.call(rbind, lapply(files, readRDS))
      cat("\n================ PER-DATASET EMBEDDER RESULTS ================\n")
      print(tab_df, right = FALSE, row.names = FALSE)
      cat("\n================ 4-DATASET EMBEDDER SUMMARY ================\n")
      agg <- do.call(rbind, lapply(embedders, function(e) {
        d <- tab_df[tab_df$Embedder == e, , drop = FALSE]
        data.frame(
          Embedder = e,
          Median_ARI = round(stats::median(d$ARI), 4L),
          Mean_ARI = round(mean(d$ARI), 4L),
          Mean_NMI = round(mean(d$NMI), 4L),
          Mean_Time_s = round(mean(d$Time_s), 2L),
          stringsAsFactors = FALSE
        )
      }))
      agg <- agg[order(-agg$Median_ARI, -agg$Mean_ARI), , drop = FALSE]
      print(agg, right = FALSE, row.names = FALSE)
    } else {
      set.seed(42L)
      iris_m <- as.matrix(iris[, 1:4])
      e_pm <- pacmap_embed(iris_m, n_components = 3L, n_neighbors = 10L, seed = 42L)
      e_df <- diffusion_embed(iris_m, n_components = 3L, n_neighbors = 15L)
      stopifnot(nrow(e_pm) == 150L, ncol(e_pm) == 3L, all(is.finite(e_pm)))
      stopifnot(nrow(e_df) == 150L, ncol(e_df) == 3L, all(is.finite(e_df)))
      tab_df <- do.call(rbind, lapply(ds_specs, run_one_embedder_ds))
      agg <- do.call(rbind, lapply(embedders, function(e) {
        d <- tab_df[tab_df$Embedder == e, , drop = FALSE]
        data.frame(
          Embedder = e,
          Median_ARI = round(stats::median(d$ARI), 4L),
          Mean_ARI = round(mean(d$ARI), 4L),
          Mean_NMI = round(mean(d$NMI), 4L),
          Mean_Time_s = round(mean(d$Time_s), 2L),
          stringsAsFactors = FALSE
        )
      }))
      print(agg, right = FALSE, row.names = FALSE)
    }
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
}
