#!/usr/bin/env Rscript
# External & Controlled Multi-Dataset Benchmark for CLARIS (claris)
# Compares classical clustering, single-pass UMAP, CLARIS-Flat, and CLARIS-Zoom
# across real-world datasets (palmerpenguins, NASA Statlog Shuttle) and stress benchmarks.
# Enforces strict zero-warning execution (Total warnings: 0).

suppressPackageStartupMessages({
  library(claris)
  library(cluster)
  library(palmerpenguins)
  library(mlbench)
})

# --- Evaluation Metrics ---

calc_ari <- function(x, y) {
  tab <- table(x, y)
  n <- sum(tab)
  sc <- function(v) sum(as.numeric(v) * (as.numeric(v) - 1.0) / 2.0)
  a <- sc(tab)
  b <- sc(rowSums(tab))
  cv <- sc(colSums(tab))
  tot <- as.numeric(n) * (as.numeric(n) - 1.0) / 2.0
  ex <- (b * cv) / tot
  mx <- 0.5 * (b + cv)
  if (mx == ex) 1.0 else (a - ex) / (mx - ex)
}

calc_nmi <- function(x, y) {
  tab <- table(x, y)
  n <- sum(tab)
  p_xy <- tab / n
  p_x <- rowSums(tab) / n
  p_y <- colSums(tab) / n
  nz <- p_xy > 0
  mi <- sum(p_xy[nz] * log(p_xy[nz] / (outer(p_x, p_y)[nz])))
  hx <- -sum(p_x[p_x > 0] * log(p_x[p_x > 0]))
  hy <- -sum(p_y[p_y > 0] * log(p_y[p_y > 0]))
  if ((hx + hy) == 0) 1.0 else (2.0 * mi) / (hx + hy)
}

calc_minority_f1 <- function(pred, truth, minority_labels) {
  tab <- table(pred, truth)
  f1s <- vapply(minority_labels, function(lbl) {
    if (!lbl %in% colnames(tab)) return(0.0)
    col_cnt <- sum(tab[, lbl])
    row_cnts <- rowSums(tab)
    tp <- tab[, lbl]
    f1_vec <- ifelse((tp + col_cnt + row_cnts) > 0, (2.0 * tp) / (col_cnt + row_cnts), 0.0)
    max(f1_vec)
  }, numeric(1L))
  mean(f1s)
}

median_impute <- function(df) {
  mat <- as.matrix(df)
  storage.mode(mat) <- "double"
  for (j in seq_len(ncol(mat))) {
    bad <- !is.finite(mat[, j])
    if (any(bad)) mat[bad, j] <- stats::median(mat[!bad, j])
  }
  mat
}

make_datasets_a4 <- function() {
  # 1. PalmerPenguins
  peng_df <- as.data.frame(palmerpenguins::penguins[, c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")])
  y_peng <- as.character(palmerpenguins::penguins$species)

  # 2. NASA_Shuttle
  sh_env <- new.env(parent = emptyenv())
  utils::data("Shuttle", package = "mlbench", envir = sh_env)
  shuttle_df <- sh_env$Shuttle
  set.seed(2026L)
  idx_sh <- c(
    sample(which(shuttle_df$Class == "Rad.Flow"), 1100L),
    sample(which(shuttle_df$Class == "High"), 240L),
    sample(which(shuttle_df$Class == "Bypass"), 115L),
    sample(which(shuttle_df$Class == "Fpv.Open"), 45L)
  )
  X_sh <- as.matrix(shuttle_df[idx_sh, 1:9])
  storage.mode(X_sh) <- "double"
  y_sh <- as.character(shuttle_df$Class[idx_sh])

  # 3. Nested_Micro (N=1200, D=12, K=6)
  set.seed(2026L)
  n_a1 <- 270L; n_a2 <- 270L; n_a3 <- 60L; n_b1 <- 280L; n_b2 <- 280L; n_b3 <- 40L
  N1 <- n_a1 + n_a2 + n_a3 + n_b1 + n_b2 + n_b3
  true_y1 <- c(rep("A1", n_a1), rep("A2", n_a2), rep("A3_rare", n_a3), rep("B1", n_b1), rep("B2", n_b2), rep("B3_tiny", n_b3))
  X1 <- matrix(rnorm(N1 * 12L, sd = 3.0), nrow = N1, ncol = 12L)
  colnames(X1) <- c("Macro1", "Macro2", paste0("MicroA", 1:3), paste0("MicroB", 1:3), paste0("Noise", 1:4))
  idx_A <- 1:(n_a1 + n_a2 + n_a3); idx_B <- (length(idx_A) + 1L):N1
  X1[idx_A, 1:2] <- cbind(rnorm(length(idx_A), 80, 10), rnorm(length(idx_A), 80, 10))
  X1[idx_B, 1:2] <- cbind(rnorm(length(idx_B), -80, 10), rnorm(length(idx_B), -80, 10))
  X1[, 3:8] <- rnorm(N1 * 6L, sd = 0.45)
  X1[1:n_a1, 3:5] <- cbind(rnorm(n_a1, 2.2, 0.45), rnorm(n_a1, 0, 0.45), rnorm(n_a1, 0, 0.45))
  X1[(n_a1 + 1L):(n_a1 + n_a2), 3:5] <- cbind(rnorm(n_a2, -2.2, 0.45), rnorm(n_a2, 1.5, 0.45), rnorm(n_a2, 0, 0.45))
  X1[(n_a1 + n_a2 + 1L):length(idx_A), 3:5] <- cbind(rnorm(n_a3, 0, 0.35), rnorm(n_a3, -2.4, 0.35), rnorm(n_a3, 2.4, 0.35))
  t1 <- runif(n_b1, 0, pi); t2 <- runif(n_b2, 0, pi)
  X1[(length(idx_A) + 1L):(length(idx_A) + n_b1), 6:8] <- cbind(2.5 * cos(t1) + rnorm(n_b1, 0, 0.25), 2.5 * sin(t1) + rnorm(n_b1, 0, 0.25), rnorm(n_b1, 0, 0.35))
  X1[(length(idx_A) + n_b1 + 1L):(length(idx_A) + n_b1 + n_b2), 6:8] <- cbind(2.5 - 2.5 * cos(t2) + rnorm(n_b2, 0, 0.25), 0.8 - 2.5 * sin(t2) + rnorm(n_b2, 0, 0.25), rnorm(n_b2, 0, 0.35))
  X1[(length(idx_A) + n_b1 + n_b2 + 1L):N1, 6:8] <- cbind(rnorm(n_b3, 0, 0.3), rnorm(n_b3, 0, 0.3), rnorm(n_b3, 3.2, 0.35))

  # 4. HeavyTail_t3 (N=900, D=14, K=4)
  set.seed(777L)
  N2 <- 900L
  true_y2 <- c(rep("G1", 350L), rep("G2", 350L), rep("G3", 165L), rep("G4_rare", 35L))
  X2_sig <- rbind(
    cbind(rnorm(350L, 20, 1.5), rnorm(350L, 0, 1.0), rnorm(350L, 0, 0.8), rnorm(350L, 0, 0.8), matrix(rnorm(350L * 4L, 0, 0.5), 350L, 4L)),
    cbind(rnorm(350L, -20, 1.5), rnorm(350L, 5, 1.0), rnorm(350L, 0, 0.8), rnorm(350L, 0, 0.8), matrix(rnorm(350L * 4L, 0, 0.5), 350L, 4L)),
    cbind(rnorm(165L, -20, 1.5), rnorm(165L, -5, 1.0), rnorm(165L, 3, 0.7), rnorm(165L, 0, 0.7), matrix(rnorm(165L * 4L, 0, 0.5), 165L, 4L)),
    cbind(rnorm(35L,  20, 1.0), rnorm(35L, 0, 0.8), rnorm(35L, 4.5, 0.5), rnorm(35L, -4.5, 0.5), matrix(rnorm(35L * 4L, 0, 0.4), 35L, 4L))
  )
  X2 <- cbind(X2_sig, matrix(stats::rt(N2 * 6L, df = 3) * 4.0, nrow = N2, ncol = 6L))
  colnames(X2) <- c(paste0("Sig", 1:8), paste0("HeavyNoise", 1:6))

  list(
    penguins  = list(name = "PalmerPenguins", df = peng_df, y = y_peng,  k = 3L, min_lbl = "Chinstrap",             nn = 15L, iter = 12L, scale_flat = "robust"),
    shuttle   = list(name = "NASA_Shuttle",   df = X_sh,    y = y_sh,    k = 4L, min_lbl = "Fpv.Open",              nn = 18L, iter = 12L, scale_flat = "robust"),
    nested    = list(name = "Nested_Micro",   df = X1,      y = true_y1, k = 6L, min_lbl = c("A3_rare", "B3_tiny"), nn = 20L, iter = 12L, scale_flat = "robust_bimodal"),
    heavytail = list(name = "HeavyTail_t3",   df = X2,      y = true_y2, k = 4L, min_lbl = "G4_rare",               nn = 18L, iter = 12L, scale_flat = "robust_bimodal")
  )
}

run_dataset_benchmark <- function(spec_ds) {
  name <- spec_ds$name
  df_raw <- spec_ds$df
  y_true <- spec_ds$y
  k_true <- spec_ds$k
  minority_labels <- spec_ds$min_lbl
  n_neighbors <- spec_ds$nn
  iter <- spec_ds$iter

  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("DATASET: %s (N=%d, D=%d, K=%d, Minority=%s)\n",
              name, nrow(df_raw), ncol(df_raw), k_true, paste(minority_labels, collapse = ",")))
  cat(sprintf("====================================================================\n"))

  X_imp <- median_impute(df_raw)
  X_scaled <- scale(X_imp)
  col_sub <- if (ncol(df_raw) >= 10L) 0.85 else 1.0
  rows <- list()

  record <- function(method, clus, tm) {
    row <- data.frame(
      Dataset = name,
      Method = method,
      K_Found = length(unique(clus)),
      ARI = round(calc_ari(clus, y_true), 4L),
      NMI = round(calc_nmi(clus, y_true), 4L),
      Minority_F1 = round(calc_minority_f1(clus, y_true, minority_labels), 4L),
      Time_s = round(as.numeric(tm["elapsed"]), 2L),
      stringsAsFactors = FALSE
    )
    cat(sprintf("%-30s | K=%2d | ARI=%6.4f | NMI=%6.4f | MinF1=%6.4f | %5.2fs\n",
                row$Method, row$K_Found, row$ARI, row$NMI, row$Minority_F1, row$Time_s))
    flush.console()
    row
  }

  set.seed(42L)
  tm <- system.time({
    cl_km_raw <- stats::kmeans(X_imp, centers = k_true, nstart = 20L)$cluster
  })
  rows[[length(rows) + 1L]] <- record("K-Means (Raw)", cl_km_raw, tm)

  set.seed(42L)
  tm <- system.time({
    cl_km_sc <- stats::kmeans(X_scaled, centers = k_true, nstart = 20L)$cluster
  })
  rows[[length(rows) + 1L]] <- record("K-Means (Z-Scaled)", cl_km_sc, tm)

  set.seed(42L)
  tm <- system.time({
    n_pc <- min(4L, ncol(X_scaled))
    pcs <- stats::prcomp(X_scaled, center = FALSE, scale. = FALSE)$x[, seq_len(n_pc), drop = FALSE]
    cl_pca <- stats::kmeans(pcs, centers = k_true, nstart = 20L)$cluster
  })
  rows[[length(rows) + 1L]] <- record("PCA + K-Means", cl_pca, tm)

  tm <- system.time({
    hc <- stats::hclust(stats::dist(X_scaled), method = "ward.D2")
    cl_ward <- stats::cutree(hc, k = k_true)
  })
  rows[[length(rows) + 1L]] <- record("Ward.D2 (Z-Scaled)", cl_ward, tm)

  tm <- system.time({
    cl_pam <- cluster::pam(X_scaled, k = k_true)$clustering
  })
  rows[[length(rows) + 1L]] <- record("PAM / K-Medoids (Z-Scaled)", cl_pam, tm)

  set.seed(42L)
  tm <- system.time({
    n_comp1 <- max(2L, as.integer(ceiling(log2(max(2L, ncol(X_scaled))))))
    emb1 <- uwot::umap2(
      X_scaled,
      n_neighbors = min(n_neighbors, nrow(X_scaled) - 1L),
      min_dist = 0.1,
      spread = 1.0,
      n_components = n_comp1,
      batch = TRUE,
      n_epochs = 400L,
      n_threads = 2L,
      n_sgd_threads = 2L,
      verbose = FALSE
    )
    cl_umap1 <- claris:::cut_mst_lumbermark(emb1, nrow(X_scaled), k = k_true, min_cluster_size = 3L, min_cluster_factor = 0.015)
  })
  rows[[length(rows) + 1L]] <- record("Single UMAP + Lumbermark", cl_umap1, tm)

  # CLARIS-Flat (Fixed-K, Genie)
  set.seed(42L)
  tm <- system.time({
    sp_flat <- embedder_spec_v2(
      k = k_true, embedder = "umap", cutter = "genie",
      n_neighbors = n_neighbors, randomize = TRUE,
      local_scale = spec_ds$scale_flat, col_subsample = col_sub, mst_M = 2L
    )
    ens_flat <- build_cluster_ensemble_v2(X_imp, sp_flat, iter = iter, show_progress = FALSE)
    res_flat <- resolve_consensus(ens_flat, k_final = k_true, estimate_k = FALSE, n_neighbors = n_neighbors, method = "mca_umap", oof_refine = TRUE)
  })
  rows[[length(rows) + 1L]] <- record("CLARIS-Flat (Fixed-K)", res_flat$clusters$cluster, tm)

  # CLARIS-Zoom (Fixed-K, Lumbermark + OOF)
  set.seed(42L)
  tm <- system.time({
    sp_zoom <- lumbermark_spec_v2(
      k = k_true, min_cluster_size = 3L, min_cluster_factor = 0.015,
      randomize = TRUE, recurse = TRUE, estimate_k = FALSE,
      threshold = 0.02, n_neighbors = n_neighbors, col_subsample = col_sub
    )
    ens_zoom <- build_cluster_ensemble_v2(X_imp, sp_zoom, iter = iter, show_progress = FALSE)
    res_zoom <- resolve_consensus(ens_zoom, k_final = k_true, estimate_k = FALSE, n_neighbors = n_neighbors, method = "mca_umap", oof_refine = TRUE)
  })
  rows[[length(rows) + 1L]] <- record("CLARIS-Zoom (Fixed-K)", res_zoom$clusters$cluster, tm)

  # CLARIS-Zoom (Auto-K, SWS + OOF)
  set.seed(42L)
  tm <- system.time({
    k_upper <- k_true + 3L
    sp_auto <- lumbermark_spec_v2(
      k = k_upper, min_cluster_size = 3L, min_cluster_factor = 0.015,
      randomize = TRUE, recurse = TRUE, estimate_k = TRUE,
      threshold = 0.02, n_neighbors = n_neighbors, col_subsample = col_sub
    )
    ens_auto <- build_cluster_ensemble_v2(X_imp, sp_auto, iter = iter, show_progress = FALSE)
    res_auto <- resolve_consensus(ens_auto, k_final = k_upper, estimate_k = TRUE, n_neighbors = n_neighbors, method = "mca_umap", oof_refine = TRUE)
  })
  rows[[length(rows) + 1L]] <- record("CLARIS-Zoom (Auto-K)", res_auto$clusters$cluster, tm)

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
    all_specs <- make_datasets_a4()
    if (!is.null(ds_key)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      sp <- all_specs[[tolower(ds_key)]]
      if (is.null(sp)) stop("Unknown --dataset: ", ds_key)
      out <- run_dataset_benchmark(sp)
      saveRDS(out, file.path(cache_dir, sprintf("a4_%s.rds", tolower(ds_key))))
    } else if (do_agg) {
      files <- file.path(cache_dir, sprintf("a4_%s.rds", names(all_specs)))
      missing <- files[!file.exists(files)]
      if (length(missing) > 0L) {
        stop("Missing cached benchmark file(s): ", paste(missing, collapse = ", "))
      }
      all_df <- do.call(rbind, lapply(files, readRDS))
      cat("\n================ PER-DATASET RESULTS ================\n")
      print(all_df, right = FALSE, row.names = FALSE)
      methods <- unique(all_df$Method)
      summary_df <- do.call(rbind, lapply(methods, function(m) {
        d <- all_df[all_df$Method == m, , drop = FALSE]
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
      summary_df <- summary_df[order(-summary_df$Mean_ARI), , drop = FALSE]
      cat("\n================ SUMMARY ACROSS ALL 4 DATASETS ================\n")
      print(summary_df, right = FALSE, row.names = FALSE)
    } else {
      all_df <- do.call(rbind, lapply(all_specs, run_dataset_benchmark))
      methods <- unique(all_df$Method)
      summary_df <- do.call(rbind, lapply(methods, function(m) {
        d <- all_df[all_df$Method == m, , drop = FALSE]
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
      summary_df <- summary_df[order(-summary_df$Mean_ARI), , drop = FALSE]
      print(summary_df, right = FALSE, row.names = FALSE)
    }
  }, warning = function(w) {
    msg <- conditionMessage(w)
    warnings_seen <<- c(warnings_seen, msg)
    cat(sprintf("WARNING CAPTURED: %s\n", msg))
    invokeRestart("muffleWarning")
  })

  cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
  if (length(warnings_seen) > 0L) {
    stop("benchmark_external.R failed strict zero-warning check.")
  }
}
