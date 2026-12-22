#!/usr/bin/env Rscript
# Iteration-by-Iteration Convergence Benchmark for CLARIS (claris) (iter = 1 -> 50)
# Enforces strict zero-warning execution (Total warnings: 0).

suppressPackageStartupMessages({
  library(claris)
  library(palmerpenguins)
  library(mlbench)
})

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

checkpoints <- c(1L, 3L, 5L, 8L, 12L, 20L, 30L, 50L)

evaluate_progression <- function(name, df_raw, y_true, spec, k_final, estimate_k, n_neighbors, minority_labels) {
  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("CONVERGENCE RUN (iter=50): %s (N=%d, D=%d)\n", name, nrow(df_raw), ncol(df_raw)))
  cat(sprintf("====================================================================\n"))

  set.seed(42L)
  tm_ens <- system.time({
    ens_full <- build_cluster_ensemble_v2(df_raw, spec, iter = 50L, show_progress = FALSE)
  })
  cat(sprintf("50-iteration ensemble built in %.2fs\n", tm_ens["elapsed"]))

  clus_by_cp <- vector("list", length(checkpoints))
  rows <- vector("list", length(checkpoints))

  for (idx in seq_along(checkpoints)) {
    b <- checkpoints[idx]
    sub_ens <- ens_full
    sub_X <- ens_full$ensemble_matrix[, seq_len(b), drop = FALSE]
    sub_ens$ensemble_matrix <- sub_X

    set.seed(100L + b)
    res_b <- resolve_consensus(
      sub_ens,
      k_final = k_final,
      estimate_k = estimate_k,
      n_neighbors = n_neighbors,
      method = "mca_umap",
      oof_refine = TRUE
    )
    clus_b <- res_b$clusters$cluster
    clus_by_cp[[idx]] <- clus_b

    never_pct <- round(100.0 * mean(rowSums(sub_X != "missing") == 0L), 2L)
    rows[[idx]] <- data.frame(
      Dataset = name,
      Iter = b,
      Never_Sampled_Pct = never_pct,
      K_Found = length(unique(clus_b)),
      ARI = round(calc_ari(clus_b, y_true), 4L),
      NMI = round(calc_nmi(clus_b, y_true), 4L),
      Minority_F1 = round(calc_minority_f1(clus_b, y_true, minority_labels), 4L),
      Stability_vs_50 = NA_real_,
      stringsAsFactors = FALSE
    )
  }

  clus_50 <- clus_by_cp[[length(checkpoints)]]
  for (idx in seq_along(checkpoints)) {
    rows[[idx]]$Stability_vs_50 <- round(calc_ari(clus_by_cp[[idx]], clus_50), 4L)
  }

  out_df <- do.call(rbind, rows)
  print(out_df[, c("Iter", "Never_Sampled_Pct", "K_Found", "ARI", "NMI", "Minority_F1", "Stability_vs_50")], row.names = FALSE)
  out_df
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
    peng_mat <- as.matrix(palmerpenguins::penguins[, c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")])
    storage.mode(peng_mat) <- "double"
    for (j in seq_len(ncol(peng_mat))) {
      b <- !is.finite(peng_mat[, j])
      if (any(b)) peng_mat[b, j] <- stats::median(peng_mat[!b, j])
    }
    peng_df <- as.data.frame(peng_mat)
    y_peng <- as.character(palmerpenguins::penguins$species)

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

    specs_prog <- list(
      penguins = function() {
        sp <- embedder_spec_v2(k = 3L, embedder = "umap", cutter = "genie", randomize = TRUE, local_scale = "robust", n_neighbors = 15L, col_subsample = 1.0, mst_M = 2L)
        evaluate_progression("PalmerPenguins", peng_df, y_peng, sp, k_final = 3L, estimate_k = FALSE, n_neighbors = 15L, minority_labels = "Chinstrap")
      },
      shuttle = function() {
        sp <- embedder_spec_v2(k = 4L, embedder = "umap", cutter = "genie", randomize = TRUE, local_scale = "robust", n_neighbors = 18L, col_subsample = 1.0, mst_M = 2L)
        evaluate_progression("NASA_Shuttle", X_sh, y_sh, sp, k_final = 4L, estimate_k = FALSE, n_neighbors = 18L, minority_labels = "Fpv.Open")
      },
      nested = function() {
        sp <- embedder_spec_v2(k = 9L, embedder = "hybrid", cutter = "genie", estimate_k = TRUE, randomize = TRUE, local_scale = "robust_bimodal", n_neighbors = 20L, col_subsample = 0.85, mst_M = 2L)
        evaluate_progression("Nested_Micro_AutoK", X1, true_y1, sp, k_final = 9L, estimate_k = TRUE, n_neighbors = 20L, minority_labels = c("A3_rare", "B3_tiny"))
      }
    )

    if (!is.null(ds_key)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      fn <- specs_prog[[tolower(ds_key)]]
      if (is.null(fn)) stop("Unknown --dataset: ", ds_key)
      out <- fn()
      saveRDS(out, file.path(cache_dir, sprintf("prog_%s.rds", tolower(ds_key))))
    } else if (do_agg) {
      files <- file.path(cache_dir, sprintf("prog_%s.rds", names(specs_prog)))
      missing <- files[!file.exists(files)]
      if (length(missing) > 0L) {
        stop("Missing cached benchmark file(s): ", paste(missing, collapse = ", "))
      }
      all_prog <- do.call(rbind, lapply(files, readRDS))
      cat("\n================ SUMMARY ACROSS ITERATIONS (MEAN ARI / STABILITY) ================\n")
      sum_prog <- stats::aggregate(cbind(Never_Sampled_Pct, ARI, NMI, Minority_F1, Stability_vs_50) ~ Iter, data = all_prog, FUN = function(x) round(mean(x), 4L))
      print(sum_prog, row.names = FALSE)
      cat("\n================ PER-DATASET AT ITER=20 & ITER=30 ================\n")
      print(all_prog[all_prog$Iter %in% c(12L, 20L, 30L, 50L), ], row.names = FALSE)
    } else {
      all_prog <- do.call(rbind, lapply(specs_prog, function(fn) fn()))
      sum_prog <- stats::aggregate(cbind(Never_Sampled_Pct, ARI, NMI, Minority_F1, Stability_vs_50) ~ Iter, data = all_prog, FUN = function(x) round(mean(x), 4L))
      print(sum_prog, row.names = FALSE)
    }
  }, warning = function(w) {
    msg <- conditionMessage(w)
    warnings_seen <<- c(warnings_seen, msg)
    cat(sprintf("WARNING CAPTURED: %s\n", msg))
    invokeRestart("muffleWarning")
  })

  cat(sprintf("\nTotal warnings: %d\n", length(warnings_seen)))
  if (length(warnings_seen) > 0L) {
    stop("benchmark_iteration_progress.R failed strict zero-warning check.")
  }
}
