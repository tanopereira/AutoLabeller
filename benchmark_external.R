# External & Controlled Multi-Dataset Benchmark for AutoLabeller
# Compares classical clustering, single-pass UMAP, AutoLabeller V1, and AutoLabeller V2
# across real-world datasets (palmerpenguins, NASA Statlog Shuttle) and stress benchmarks.

source("Consensus_with_UMAP_sod.R")
source("Consensus_with_UMAP_v2.R")

suppressPackageStartupMessages({
  library(cluster)
  library(palmerpenguins)
  library(mlbench)
})

# --- Evaluation Metrics ---

calc_ari <- function(x, y) {
  tab <- table(x, y)
  n <- sum(tab)
  sc <- function(v) sum(v * (v - 1) / 2)
  a <- sc(tab)
  b <- sc(rowSums(tab))
  cv <- sc(colSums(tab))
  tot <- n * (n - 1) / 2
  ex <- (b * cv) / tot
  mx <- 0.5 * (b + cv)
  if (mx == ex) 1 else (a - ex) / (mx - ex)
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
  if ((hx + hy) == 0) 1 else (2 * mi) / (hx + hy)
}

calc_minority_f1 <- function(pred, truth, minority_labels) {
  tab <- table(pred, truth)
  f1s <- vapply(minority_labels, function(lbl) {
    if (!lbl %in% colnames(tab)) return(0)
    col_cnt <- sum(tab[, lbl])
    row_cnts <- rowSums(tab)
    tp <- tab[, lbl]
    f1_vec <- ifelse((tp + col_cnt + row_cnts) > 0, (2 * tp) / (col_cnt + row_cnts), 0)
    max(f1_vec)
  }, numeric(1))
  mean(f1s)
}

median_impute <- function(df) {
  mat <- as.matrix(df)
  storage.mode(mat) <- "double"
  for (j in seq_len(ncol(mat))) {
    bad <- !is.finite(mat[, j])
    if (any(bad)) {
      mat[bad, j] <- stats::median(mat[!bad, j])
    }
  }
  mat
}

results_list <- list()

run_dataset_benchmark <- function(name, df_raw, y_true, k_true, minority_labels, n_neighbors = 18L, iter = 12L) {
  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("DATASET: %s (N=%d, P=%d, K=%d, Minority=%s)\n",
              name, nrow(df_raw), ncol(df_raw), k_true, paste(minority_labels, collapse = ",")))
  cat(sprintf("====================================================================\n"))

  X_imp <- median_impute(df_raw)
  X_scaled <- scale(X_imp)

  record <- function(method, clus, tm) {
    row <- data.frame(
      Dataset = name,
      Method = method,
      K_Found = length(unique(clus)),
      ARI = round(calc_ari(clus, y_true), 4),
      NMI = round(calc_nmi(clus, y_true), 4),
      Minority_F1 = round(calc_minority_f1(clus, y_true, minority_labels), 4),
      Time_s = round(as.numeric(tm["elapsed"]), 2),
      stringsAsFactors = FALSE
    )
    results_list[[length(results_list) + 1L]] <<- row
    cat(sprintf("%-30s | K=%2d | ARI=%6.4f | NMI=%6.4f | MinF1=%6.4f | %5.2fs\n",
                row$Method, row$K_Found, row$ARI, row$NMI, row$Minority_F1, row$Time_s))
  }

  # 1. K-Means (Raw)
  set.seed(42)
  tm <- system.time({ cl_km_raw <- stats::kmeans(X_imp, centers = k_true, nstart = 20)$cluster })
  record("K-Means (Raw)", cl_km_raw, tm)

  # 2. K-Means (Z-Scaled)
  set.seed(42)
  tm <- system.time({ cl_km_sc <- stats::kmeans(X_scaled, centers = k_true, nstart = 20)$cluster })
  record("K-Means (Z-Scaled)", cl_km_sc, tm)

  # 3. PCA + K-Means
  set.seed(42)
  tm <- system.time({
    n_pc <- min(4L, ncol(X_scaled))
    pcs <- stats::prcomp(X_scaled, center = FALSE, scale. = FALSE)$x[, seq_len(n_pc), drop = FALSE]
    cl_pca <- stats::kmeans(pcs, centers = k_true, nstart = 20)$cluster
  })
  record("PCA + K-Means", cl_pca, tm)

  # 4. Ward.D2 (Z-Scaled)
  tm <- system.time({
    hc <- stats::hclust(stats::dist(X_scaled), method = "ward.D2")
    cl_ward <- stats::cutree(hc, k = k_true)
  })
  record("Ward.D2 (Z-Scaled)", cl_ward, tm)

  # 5. PAM / K-Medoids (Z-Scaled)
  tm <- system.time({ cl_pam <- cluster::pam(X_scaled, k = k_true)$clustering })
  record("PAM / K-Medoids (Z-Scaled)", cl_pam, tm)

  # 6. Single Global UMAP + Lumbermark (No Recursion, No Ensemble)
  set.seed(42)
  tm <- system.time({
    emb1 <- uwot::umap2(
      X_scaled,
      n_neighbors = min(n_neighbors, nrow(X_scaled) - 1L),
      min_dist = 0.1,
      spread = 1.0,
      n_components = max(2L, min(4L, ncol(X_scaled))),
      batch = TRUE,
      n_epochs = 400L,
      n_threads = min(.default_threads, 4L),
      n_sgd_threads = min(.default_threads, 4L),
      verbose = FALSE
    )
    cl_umap1 <- cut_mst_lumbermark(emb1, nrow(X_scaled), k = k_true, min_cluster_size = 3L, min_cluster_factor = 0.015)
  })
  record("Single UMAP + Lumbermark", cl_umap1, tm)

  # 7. AutoLabeller V1 (Recursive Genie)
  set.seed(42)
  tm <- system.time({
    sp_v1 <- clustering_spec(
      k = k_true, gini = 0.3, randomize = TRUE, recurse = TRUE,
      threshold = 0.025, n_neighbors = n_neighbors
    )
    ens_v1 <- suppressWarnings(build_cluster_ensemble(df_raw, sp_v1, iter = iter, show_progress = FALSE))
    res_v1 <- resolve_consensus(ens_v1, k_final = k_true, n_neighbors = n_neighbors)
  })
  record("AutoLabeller V1 (Recursive)", res_v1$clusters$cluster, tm)

  # 8. AutoLabeller V2 (Fixed-K Lumbermark + OOF)
  set.seed(42)
  tm <- system.time({
    sp_v2_fix <- lumbermark_spec_v2(
      k = k_true, min_cluster_size = 3L, min_cluster_factor = 0.015,
      randomize = TRUE, recurse = TRUE, estimate_k = FALSE,
      threshold = 0.02, n_neighbors = n_neighbors
    )
    ens_v2_fix <- suppressWarnings(build_cluster_ensemble_v2(df_raw, sp_v2_fix, iter = iter, show_progress = FALSE))
    res_v2_fix <- resolve_consensus(
      ens_v2_fix, k_final = k_true, estimate_k = FALSE,
      n_neighbors = n_neighbors, method = "sparse_knn", oof_refine = TRUE
    )
  })
  record("AutoLabeller V2 (Fixed-K)", res_v2_fix$clusters$cluster, tm)

  # 9. AutoLabeller V2 (Auto-K Lumbermark + OOF)
  set.seed(42)
  tm <- system.time({
    k_upper <- k_true + 3L
    sp_v2_auto <- lumbermark_spec_v2(
      k = k_upper, min_cluster_size = 3L, min_cluster_factor = 0.015,
      randomize = TRUE, recurse = TRUE, estimate_k = TRUE,
      threshold = 0.02, n_neighbors = n_neighbors
    )
    ens_v2_auto <- suppressWarnings(build_cluster_ensemble_v2(df_raw, sp_v2_auto, iter = iter, show_progress = FALSE))
    res_v2_auto <- resolve_consensus(
      ens_v2_auto, k_final = k_upper, estimate_k = TRUE,
      n_neighbors = n_neighbors, method = "sparse_knn", oof_refine = TRUE
    )
  })
  record("AutoLabeller V2 (Auto-K)", res_v2_auto$clusters$cluster, tm)
}

# --- Dataset 1: Real-World Palmer Penguins (mixed units mm vs grams + real NAs) ---
peng_df <- as.data.frame(palmerpenguins::penguins[, c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")])
y_peng <- as.character(palmerpenguins::penguins$species)
run_dataset_benchmark("PalmerPenguins", peng_df, y_peng, k_true = 3L, minority_labels = "Chinstrap", n_neighbors = 15L, iter = 12L)

# --- Dataset 2: Real-World NASA Statlog Shuttle (highly imbalanced telemetry) ---
data(Shuttle, package = "mlbench")
set.seed(2026)
idx_sh <- c(
  sample(which(Shuttle$Class == "Rad.Flow"), 1100),
  sample(which(Shuttle$Class == "High"), 240),
  sample(which(Shuttle$Class == "Bypass"), 115),
  sample(which(Shuttle$Class == "Fpv.Open"), 45)
)
X_sh <- as.matrix(Shuttle[idx_sh, 1:9])
storage.mode(X_sh) <- "double"
y_sh <- as.character(Shuttle$Class[idx_sh])
run_dataset_benchmark("NASA_Shuttle", X_sh, y_sh, k_true = 4L, minority_labels = "Fpv.Open", n_neighbors = 18L, iter = 12L)

# --- Dataset 3: Multi-Scale Nested Microstructure + Two-Moons ---
set.seed(2026)
n_a1 <- 270; n_a2 <- 270; n_a3 <- 60; n_b1 <- 280; n_b2 <- 280; n_b3 <- 40
N1 <- n_a1 + n_a2 + n_a3 + n_b1 + n_b2 + n_b3
true_y1 <- c(rep("A1", n_a1), rep("A2", n_a2), rep("A3_rare", n_a3), rep("B1", n_b1), rep("B2", n_b2), rep("B3_tiny", n_b3))
X1 <- matrix(rnorm(N1 * 12, sd = 3.0), nrow = N1, ncol = 12)
colnames(X1) <- c("Macro1", "Macro2", paste0("MicroA", 1:3), paste0("MicroB", 1:3), paste0("Noise", 1:4))
idx_A <- 1:(n_a1 + n_a2 + n_a3); idx_B <- (length(idx_A) + 1):N1
X1[idx_A, 1:2] <- cbind(rnorm(length(idx_A), 80, 10), rnorm(length(idx_A), 80, 10))
X1[idx_B, 1:2] <- cbind(rnorm(length(idx_B), -80, 10), rnorm(length(idx_B), -80, 10))
X1[, 3:8] <- rnorm(N1 * 6, sd = 0.45)
X1[1:n_a1, 3:5] <- cbind(rnorm(n_a1, 2.2, 0.45), rnorm(n_a1, 0, 0.45), rnorm(n_a1, 0, 0.45))
X1[(n_a1 + 1):(n_a1 + n_a2), 3:5] <- cbind(rnorm(n_a2, -2.2, 0.45), rnorm(n_a2, 1.5, 0.45), rnorm(n_a2, 0, 0.45))
X1[(n_a1 + n_a2 + 1):length(idx_A), 3:5] <- cbind(rnorm(n_a3, 0, 0.35), rnorm(n_a3, -2.4, 0.35), rnorm(n_a3, 2.4, 0.35))
t1 <- runif(n_b1, 0, pi); t2 <- runif(n_b2, 0, pi)
X1[(length(idx_A) + 1):(length(idx_A) + n_b1), 6:8] <- cbind(2.5 * cos(t1) + rnorm(n_b1, 0, 0.25), 2.5 * sin(t1) + rnorm(n_b1, 0, 0.25), rnorm(n_b1, 0, 0.35))
X1[(length(idx_A) + n_b1 + 1):(length(idx_A) + n_b1 + n_b2), 6:8] <- cbind(2.5 - 2.5 * cos(t2) + rnorm(n_b2, 0, 0.25), 0.8 - 2.5 * sin(t2) + rnorm(n_b2, 0, 0.25), rnorm(n_b2, 0, 0.35))
X1[(length(idx_A) + n_b1 + n_b2 + 1):N1, 6:8] <- cbind(rnorm(n_b3, 0, 0.3), rnorm(n_b3, 0, 0.3), rnorm(n_b3, 3.2, 0.35))
run_dataset_benchmark("Nested_Micro", X1, true_y1, k_true = 6L, minority_labels = c("A3_rare", "B3_tiny"), n_neighbors = 20L, iter = 12L)

# --- Dataset 4: Heavy-Tailed t_3 Distractor Noise + 3.9% Rare Segment ---
set.seed(777)
N2 <- 900L
true_y2 <- c(rep("G1", 350), rep("G2", 350), rep("G3", 165), rep("G4_rare", 35))
X2_sig <- rbind(
  cbind(rnorm(350, 20, 1.5), rnorm(350, 0, 1.0), rnorm(350, 0, 0.8), rnorm(350, 0, 0.8), matrix(rnorm(350 * 4, 0, 0.5), 350, 4)),
  cbind(rnorm(350, -20, 1.5), rnorm(350, 5, 1.0), rnorm(350, 0, 0.8), rnorm(350, 0, 0.8), matrix(rnorm(350 * 4, 0, 0.5), 350, 4)),
  cbind(rnorm(165, -20, 1.5), rnorm(165, -5, 1.0), rnorm(165, 3, 0.7), rnorm(165, 0, 0.7), matrix(rnorm(165 * 4, 0, 0.5), 165, 4)),
  cbind(rnorm(35,  20, 1.0), rnorm(35, 0, 0.8), rnorm(35, 4.5, 0.5), rnorm(35, -4.5, 0.5), matrix(rnorm(35 * 4, 0, 0.4), 35, 4))
)
X2 <- cbind(X2_sig, matrix(stats::rt(N2 * 6, df = 3) * 4.0, nrow = N2, ncol = 6))
colnames(X2) <- c(paste0("Sig", 1:8), paste0("HeavyNoise", 1:6))
run_dataset_benchmark("HeavyTail_t3", X2, true_y2, k_true = 4L, minority_labels = "G4_rare", n_neighbors = 18L, iter = 12L)

# --- Overall Summary Across All 4 Benchmarks ---
all_df <- do.call(rbind, results_list)
cat("\n====================================================================\n")
cat("MEAN SCORES ACROSS ALL 4 DATASETS\n")
cat("====================================================================\n")
summary_df <- all_df %>%
  dplyr::group_by(Method) %>%
  dplyr::summarise(
    Mean_ARI = round(mean(ARI), 4),
    Mean_NMI = round(mean(NMI), 4),
    Mean_MinF1 = round(mean(Minority_F1), 4),
    Mean_Time_s = round(mean(Time_s), 2),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(Mean_ARI))
print(as.data.frame(summary_df), row.names = FALSE)
