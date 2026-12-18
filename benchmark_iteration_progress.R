# Iteration-by-Iteration Convergence Benchmark for AutoLabeller V2 (iter = 1 -> 50)
source("Consensus_with_UMAP_v2.R")

suppressPackageStartupMessages({
  library(palmerpenguins)
  library(mlbench)
})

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

checkpoints <- c(1L, 3L, 5L, 8L, 12L, 20L, 30L, 50L)

evaluate_progression <- function(name, df_raw, y_true, spec, k_final, estimate_k, n_neighbors, minority_labels) {
  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("CONVERGENCE RUN (iter=50): %s (N=%d, P=%d)\n", name, nrow(df_raw), ncol(df_raw)))
  cat(sprintf("====================================================================\n"))

  set.seed(42)
  tm_ens <- system.time({
    ens_full <- suppressWarnings(build_cluster_ensemble_v2(df_raw, spec, iter = 50L, show_progress = TRUE))
  })
  cat(sprintf("50-iteration ensemble built in %.2fs\n", tm_ens["elapsed"]))

  clus_by_cp <- vector("list", length(checkpoints))
  rows <- vector("list", length(checkpoints))

  for (idx in seq_along(checkpoints)) {
    b <- checkpoints[idx]
    sub_ens <- ens_full
    sub_X <- ens_full$ensemble_matrix[, seq_len(b), drop = FALSE]
    sub_ens$ensemble_matrix <- sub_X

    set.seed(100 + b)
    res_b <- resolve_consensus(
      sub_ens,
      k_final = k_final,
      estimate_k = estimate_k,
      n_neighbors = n_neighbors,
      method = "sparse_knn",
      oof_refine = TRUE
    )
    clus_b <- res_b$clusters$cluster
    clus_by_cp[[idx]] <- clus_b

    never_pct <- round(100 * mean(rowSums(sub_X != "missing") == 0L), 2)
    rows[[idx]] <- data.frame(
      Dataset = name,
      Iter = b,
      Never_Sampled_Pct = never_pct,
      K_Found = length(unique(clus_b)),
      ARI = round(calc_ari(clus_b, y_true), 4),
      NMI = round(calc_nmi(clus_b, y_true), 4),
      Minority_F1 = round(calc_minority_f1(clus_b, y_true, minority_labels), 4),
      Stability_vs_50 = NA_real_,
      stringsAsFactors = FALSE
    )
  }

  clus_50 <- clus_by_cp[[length(checkpoints)]]
  for (idx in seq_along(checkpoints)) {
    rows[[idx]]$Stability_vs_50 <- round(calc_ari(clus_by_cp[[idx]], clus_50), 4)
  }

  out_df <- do.call(rbind, rows)
  print(out_df[, c("Iter", "Never_Sampled_Pct", "K_Found", "ARI", "NMI", "Minority_F1", "Stability_vs_50")], row.names = FALSE)
  out_df
}

# --- 1. PalmerPenguins ---
peng_df <- as.data.frame(palmerpenguins::penguins[, c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")])
y_peng <- as.character(palmerpenguins::penguins$species)
sp_peng <- lumbermark_spec_v2(k = 3, randomize = TRUE, recurse = TRUE, threshold = 0.03, n_neighbors = 15L)
df1 <- evaluate_progression("PalmerPenguins", peng_df, y_peng, sp_peng, k_final = 3L, estimate_k = FALSE, n_neighbors = 15L, minority_labels = "Chinstrap")

# --- 2. NASA_Shuttle ---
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
sp_sh <- lumbermark_spec_v2(k = 4, randomize = TRUE, recurse = TRUE, threshold = 0.02, n_neighbors = 18L)
df2 <- evaluate_progression("NASA_Shuttle", X_sh, y_sh, sp_sh, k_final = 4L, estimate_k = FALSE, n_neighbors = 18L, minority_labels = "Fpv.Open")

# --- 3. Nested_Micro (Auto-K) ---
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

sp_nest <- lumbermark_spec_v2(k = 9, estimate_k = TRUE, randomize = TRUE, recurse = TRUE, threshold = 0.02, n_neighbors = 20L)
df3 <- evaluate_progression("Nested_Micro_AutoK", X1, true_y1, sp_nest, k_final = 9L, estimate_k = TRUE, n_neighbors = 20L, minority_labels = c("A3_rare", "B3_tiny"))

cat("\n====================================================================\n")
cat("SUMMARY ACROSS ITERATIONS (MEAN ARI / STABILITY)\n")
cat("====================================================================\n")
all_prog <- rbind(df1, df2, df3)
sum_prog <- aggregate(cbind(Never_Sampled_Pct, ARI, NMI, Minority_F1, Stability_vs_50) ~ Iter, data = all_prog, FUN = function(x) round(mean(x), 4))
print(sum_prog, row.names = FALSE)
