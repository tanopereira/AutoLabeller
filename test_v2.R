# Automated Verification Suite for Consensus_with_UMAP_v2.R
warnings_seen <- character(0)

withCallingHandlers({
  cat("=== 1. Session Coexistence (V1 SOD + V2) ===\n")
  source("Consensus_with_UMAP_sod.R")
  source("Consensus_with_UMAP_v2.R")

  set.seed(42)
  iris_sub <- as.matrix(iris[c(1:30, 51:80, 101:130), 1:4])

  sp_v1 <- clustering_spec(k = 3, n_neighbors = 10, recurse = FALSE)
  ens_v1 <- build_cluster_ensemble(iris_sub, sp_v1, iter = 3, show_progress = FALSE)
  res_v1 <- resolve_consensus(ens_v1, k_final = 3, n_neighbors = 10)
  stopifnot(inherits(ens_v1, "cluster_ensemble"), !inherits(ens_v1, "cluster_ensemble_v2"))
  stopifnot(inherits(res_v1, "consensus_result"), nrow(res_v1$clusters) == nrow(iris_sub))
  cat("PASS: V1 & V2 coexist cleanly in the same R session\n")

  cat("\n=== 2. MCA (chi-square) Encoding Invariants ===\n")
  X_mca <- matrix("missing", nrow = 100L, ncol = 3L, dimnames = list(NULL, c("V1", "V2", "V3")))
  X_mca[1:75, 1] <- "C_big"
  X_mca[76:80, 1] <- "C_rare"
  X_mca[81:85, 1] <- "Noise"
  # 86:100 remain "missing" in V1
  X_mca[1:50, 2] <- "C_1"; X_mca[51:100, 2] <- "C_2"
  X_mca[1:60, 3] <- "C_1"; X_mca[61:100, 3] <- "C_2"

  H <- encode_ensemble_mca(X_mca, reg = 0.01)
  v1_cols <- grep("^V1_mca_", colnames(H))
  stopifnot(length(v1_cols) == 2L)
  # Unsampled "missing" and "Noise" rows must be exact 0
  stopifnot(all(H[81:100, v1_cols] == 0))
  # Observed non-noise mean in V1 must be 0 (< 1e-12)
  obs_v1 <- 1:80
  stopifnot(max(abs(colMeans(H[obs_v1, v1_cols, drop = FALSE]))) < 1e-12)
  # Rare-cluster positive weight must strictly exceed large-cluster positive weight
  big_pos <- H[1L, "V1_mca_C_big"]
  rare_pos <- H[76L, "V1_mca_C_rare"]
  stopifnot(rare_pos > big_pos * 2.0)
  cat(sprintf("PASS: MCA invariants verified (big_pos=%.3f, rare_pos=%.3f, missing=0)\n", big_pos, rare_pos))

  cat("\n=== 3. Sarle Bimodality Local Feature Weighting ===\n")
  set.seed(7)
  mat_bimod <- cbind(
    Bimodal = c(rnorm(60, -3, 0.4), rnorm(60, 3, 0.4)),
    Noise1 = rnorm(120, 0, 5),
    Noise2 = rnorm(120, 0, 10),
    Noise3 = rnorm(120, 0, 20)
  )
  Z_w <- local_scale_v2(mat_bimod, mode = "robust_bimodal", col_frac = 1.0)
  vars_w <- apply(Z_w, 2, stats::var)
  stopifnot(vars_w["Bimodal"] > max(vars_w[c("Noise1", "Noise2", "Noise3")]) * 2.0)
  cat(sprintf("PASS: Bimodal column var=%.2f >> max noise var=%.2f\n",
              vars_w["Bimodal"], max(vars_w[c("Noise1", "Noise2", "Noise3")])))

  cat("\n=== 4. Frontier Recursion Non-Breaking Traversal ===\n")
  set.seed(11)
  # Largest cluster (90 pts): single homogeneous Gaussian at x1 = +40
  # Smaller cluster (60 pts): 2 separated modes at x1 = -40, x2 = +/-10
  df_front <- rbind(
    cbind(rnorm(90, 40, 2), rnorm(90, 0, 2), rnorm(90, 0, 2)),
    cbind(rnorm(30, -40, 2), rnorm(30, 10, 0.4), rnorm(30, 0, 0.4)),
    cbind(rnorm(30, -40, 2), rnorm(30, -10, 0.4), rnorm(30, 0, 0.4))
  )
  sp_front <- lumbermark_spec_v2(
    k = 3, threshold = 0.05, max_splits = 4L, n_neighbors = 12,
    randomize = FALSE, recurse = TRUE, min_gap_ratio = 1.8
  )
  labs_front <- run_frontier_umap_v2(df_front, sp_front)
  # Pure 90-pt Gaussian should remain mostly one cluster while the 60-pt branch splits into two!
  tab_f <- table(labs_front, c(rep("Pure90", 90), rep("SubA30", 30), rep("SubB30", 30)))
  stopifnot(length(unique(labs_front[91:150])) >= 2L)
  stopifnot(max(tab_f[, "Pure90"]) >= 85L)
  cat("PASS: Frontier queue skipped pure 90-pt leaf and unpacked 60-pt sibling modes\n")

  cat("\n=== 5. Consensus Methods & V2 Specs ===\n")
  set.seed(42)
  sp_g2 <- clustering_spec_v2(k = 3, n_neighbors = 10, recurse = TRUE, max_splits = 4L, threshold = 0.05)
  ens_g2 <- build_cluster_ensemble_v2(iris_sub, sp_g2, iter = 4, show_progress = FALSE)
  for (m in c("sparse_knn", "mca_umap", "onehot")) {
    r <- resolve_consensus(ens_g2, k_final = 3, n_neighbors = 10, method = m, oof_refine = TRUE)
    stopifnot(inherits(r, "consensus_result_v2"), nrow(r$clusters) == nrow(iris_sub))
  }

  sp_l2 <- lumbermark_spec_v2(k = 3, n_neighbors = 10, recurse = FALSE)
  ens_l2 <- build_cluster_ensemble(iris_sub, sp_l2, iter = 4, show_progress = FALSE)
  stopifnot(inherits(ens_l2, "cluster_ensemble_v2"))
  r_l2 <- resolve_consensus(ens_l2, k_final = 3, n_neighbors = 10, method = "sparse_knn", oof_refine = TRUE)
  stopifnot(inherits(r_l2, "consensus_result_v2"), nrow(r_l2$clusters) == nrow(iris_sub))
  cat("PASS: sparse_knn, mca_umap, onehot, clustering_spec_v2, and lumbermark_spec_v2 verified\n")

  cat("\n=== 6. Out-of-Fold XGBoost Explainability Merge ===\n")
  set.seed(99)
  gauss_mat <- matrix(rnorm(120 * 4), nrow = 120, ncol = 4)
  colnames(gauss_mat) <- paste0("F", 1:4)
  fake_cl <- sample(1:3, 120, replace = TRUE)
  refined <- refine_clusters_oof(fake_cl, gauss_mat, target_k = NULL, merge_threshold = 0.15)
  stopifnot(length(unique(refined$clusters)) < 3L)
  cat(sprintf("PASS: Unexplainable spurious splits merged (3 -> %d clusters)\n", length(unique(refined$clusters))))

  cat("\n=== 7. Global & Contrastive Sibling TreeSHAP ===\n")
  set.seed(123)
  df_shap <- rbind(
    cbind(Macro1 = rnorm(40, 20, 1), MicroA = rnorm(40, -5, 0.4), Noise1 = rnorm(40), Noise2 = rnorm(40)),
    cbind(Macro1 = rnorm(40, 20, 1), MicroA = rnorm(40,  5, 0.4), Noise1 = rnorm(40), Noise2 = rnorm(40)),
    cbind(Macro1 = rnorm(40, -20, 1), MicroA = rnorm(40, 0, 0.4), Noise1 = rnorm(40), Noise2 = rnorm(40))
  )
  cl_shap <- c(rep(1L, 40), rep(2L, 40), rep(3L, 40))
  exp_obj <- explain_clusters_shap(cl_shap, raw_df = df_shap, top_n = 3L)
  stopifnot(inherits(exp_obj, "cluster_shap_explanation"))
  sib_12 <- exp_obj$sibling_drivers[exp_obj$sibling_drivers$pair == "1 vs 2" & exp_obj$sibling_drivers$rank == 1L, ]
  stopifnot(nrow(sib_12) == 1L, sib_12$feature == "MicroA")
  glob_3 <- exp_obj$global_drivers[exp_obj$global_drivers$cluster == "3" & exp_obj$global_drivers$rank == 1L, ]
  stopifnot(nrow(glob_3) == 1L, glob_3$feature == "Macro1")
  cat("PASS: Global SHAP identified Macro1 and Contrastive Sibling SHAP identified MicroA\n")

  cat("\n=== 8. Native Sparse Matrix (dgCMatrix) Pipeline & select_hvg_sparse ===\n")
  set.seed(2026)
  counts_dense <- matrix(0, nrow = 120L, ncol = 40L)
  colnames(counts_dense) <- paste0("Gene", seq_len(40L))
  # 3 distinct expression programs + sparse background noise
  counts_dense[1:40, 1:5] <- matrix(stats::rpois(40 * 5, 18), 40, 5)
  counts_dense[41:80, 6:10] <- matrix(stats::rpois(40 * 5, 18), 40, 5)
  counts_dense[81:120, 11:15] <- matrix(stats::rpois(40 * 5, 18), 40, 5)
  bg_idx <- sample(length(counts_dense), 200L)
  counts_dense[bg_idx] <- counts_dense[bg_idx] + stats::rpois(200L, 1)
  counts_sp <- methods::as(counts_dense, "CsparseMatrix")

  X_hvg <- select_hvg_sparse(counts_sp, n_top = 20L, keep_features = c("Gene1", "Gene6", "Gene11"))
  stopifnot(inherits(X_hvg, "sparseMatrix"), nrow(X_hvg) == 120L, ncol(X_hvg) >= 20L)

  sp_sparse <- clustering_spec_v2(k = 3L, n_neighbors = 12L, recurse = FALSE, randomize = TRUE, mst_M = 2L)
  ens_sp <- build_cluster_ensemble_v2(X_hvg, sp_sparse, iter = 6L, show_progress = FALSE)
  stopifnot(inherits(ens_sp$raw_df, "sparseMatrix"))
  res_sp <- resolve_consensus(ens_sp, k_final = 3L, n_neighbors = 12L, method = "mca_umap", oof_refine = TRUE)
  stopifnot(nrow(res_sp$clusters) == 120L, length(unique(res_sp$clusters$cluster)) == 3L)
  shap_sp <- explain_clusters_shap(res_sp, top_n = 3L)
  stopifnot(inherits(shap_sp, "cluster_shap_explanation"), nrow(shap_sp$global_drivers) > 0L)
  cat("PASS: Native dgCMatrix end-to-end (select_hvg_sparse -> ensemble -> consensus -> TreeSHAP)\n")

  cat("\n=== 9. Exact O(N * iter * K) Bootstrap Stability & Transition Uncertainty ===\n")
  set.seed(55)
  N_st <- 60L
  iter_st <- 10L
  X_st <- matrix("missing", nrow = N_st, ncol = iter_st)
  cl_st <- c(rep(1L, 30L), rep(2L, 30L))
  for (t in seq_len(iter_st)) {
    samp <- sample(seq_len(N_st), 45L)
    labs_t <- ifelse(cl_st[samp] == 1L, "A", "B")
    # Make rows 28..32 noisy transitional boundary points flipping 50% of the time
    bnd <- which(samp %in% 28:32)
    if (length(bnd) > 0L) {
      labs_t[bnd] <- sample(c("A", "B"), length(bnd), replace = TRUE)
    }
    X_st[samp, t] <- labs_t
  }
  fake_cons <- structure(list(clusters = data.frame(cluster = cl_st), cluster_table = X_st), class = "consensus_result")
  stab <- compute_cluster_stability(fake_cons)
  stopifnot(inherits(stab, "cluster_stability"))

  # Verify exact numerical agreement against brute-force O(N^2) leave-one-out calculation
  bf_stab <- numeric(N_st)
  for (i in seq_len(N_st)) {
    ci <- cl_st[i]
    vals <- numeric(0)
    for (t in seq_len(iter_st)) {
      if (X_st[i, t] == "missing") next
      peers <- which(cl_st == ci & seq_len(N_st) != i & X_st[, t] != "missing")
      if (length(peers) == 0L) next
      vals <- c(vals, mean(X_st[peers, t] == X_st[i, t]))
    }
    bf_stab[i] <- mean(vals)
  }
  max_err <- max(abs(stab$obs$stability - bf_stab))
  stopifnot(max_err < 1e-12)
  core_margin <- mean(stab$obs$margin[c(1:25, 35:60)])
  bnd_margin <- mean(stab$obs$margin[28:32])
  stopifnot(core_margin > 0.85, bnd_margin < core_margin - 0.30)
  cat(sprintf("PASS: Stability exactness verified (max_err=%.2e, core_margin=%.3f >> bnd_margin=%.3f)\n",
              max_err, core_margin, bnd_margin))

  cat("\n=== 10. Auditable IF-THEN Rule Induction (Dense & Sparse) ===\n")
  rules_dense <- extract_cluster_rules(cl_shap, raw_df = df_shap, max_depth = 2L, min_support = 5L)
  stopifnot(inherits(rules_dense, "cluster_rules"), nrow(rules_dense$rules) == 3L)
  stopifnot(min(rules_dense$rules$f1) > 0.90)
  rules_sp <- extract_cluster_rules(res_sp, max_depth = 2L, min_support = 5L)
  stopifnot(inherits(rules_sp, "cluster_rules"), nrow(rules_sp$rules) == 3L, min(rules_sp$rules$f1) > 0.90)
  cat(sprintf("PASS: Rule induction verified (dense min F1=%.3f, sparse min F1=%.3f)\n",
              min(rules_dense$rules$f1), min(rules_sp$rules$f1)))

  cat("\n=== 11. Skew-Aware z_soft Scaling & Mixed-Type ManifoldSpace ===\n")
  set.seed(111)
  x_skew <- exp(rnorm(200, 0, 1.8))
  sc_z <- scale_z_soft_col(x_skew)
  stopifnot(isTRUE(sc_z$spec$use_log))
  stopifnot(all(abs(sc_z$z) < 8.0))
  # Verify strict monotonicity (preserving exact rank order on finite values)
  ord_raw <- order(x_skew)
  stopifnot(all(diff(sc_z$z[ord_raw]) >= -1e-12))
  df_mix <- data.frame(
    num1 = c(rnorm(60, 0, 0.3), rnorm(60, 3, 0.3)),
    num2 = c(rnorm(60, 0, 0.5), c(rep(NA_real_, 30), rnorm(30, 0, 0.5))),
    cat1 = factor(c(rep(c("A", "B"), each = 30), rep(c("C", "D"), each = 30)))
  )
  sp_mix <- extract_mixed_manifold_space(df_mix, scale_mode = "z_soft", add_missing_indicators = TRUE)
  stopifnot("num2_is_na" %in% colnames(sp_mix$X), !is.null(sp_mix$nom_slots), ncol(sp_mix$nom_slots) == 1L)
  cat(sprintf("PASS: z_soft monotonic (use_log=%s, max|z|=%.2f) & mixed space (%d cont/miss + %d nom)\n",
              sc_z$spec$use_log, max(abs(sc_z$z)), ncol(sp_mix$X), ncol(sp_mix$nom_slots)))

  cat("\n=== 12. Bitwise-Deterministic C++ NN-Descent, Mutual-Reachability Genie & LCA Barriers ===\n")
  stopifnot(ensure_manifold_bridge())
  set.seed(122)
  X_det <- rbind(matrix(rnorm(240, 0, 0.35), 80, 3), matrix(rnorm(240, 4.5, 0.35), 80, 3))
  nn1 <- cpp_deterministic_knn(X_det, k = 12L, seed = 77L, build_search_graph = FALSE)
  nn2 <- cpp_deterministic_knn(X_det, k = 12L, seed = 77L, build_search_graph = FALSE)
  stopifnot(identical(nn1$idx, nn2$idx), max(abs(nn1$dist - nn2$dist)) == 0.0)
  gm <- cpp_fuzzy_mreach_genie(X_det, k = 12L, gini_threshold = 0.45, k_clusters = 2L, seed = 77L)
  acc_gm <- max(mean(gm$labels == rep(1:2, each = 80)), mean(gm$labels == rep(2:1, each = 80)))
  stopifnot(acc_gm == 1.0)
  b_in <- cpp_lca_barrier_pairs(gm$merge_left, gm$merge_right, gm$merge_weight, nrow(X_det), c(1L, 2L), c(3L, 4L))
  b_out <- cpp_lca_barrier_pairs(gm$merge_left, gm$merge_right, gm$merge_weight, nrow(X_det), c(1L, 2L), c(81L, 82L))
  stopifnot(mean(b_out) > 3.0 * mean(b_in))
  cat(sprintf("PASS: Bitwise deterministic kNN (err=0.0), Genie acc=%.3f, LCA barrier ratio=%.2fx\n",
              acc_gm, mean(b_out) / mean(b_in)))

  cat("\n=== 13. Inductive Out-of-Sample Projection, OOD Detection & saveRDS Persistence ===\n")
  idx_mf <- build_manifold_index(rep(c("C1", "C2"), each = 80), raw_df = X_det, k = 12L, seed = 77L)
  tmp_rds <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp_rds), add = TRUE)
  saveRDS(idx_mf, tmp_rds)
  idx_reloaded <- readRDS(tmp_rds)
  X_probe <- rbind(
    matrix(rnorm(30, 0, 0.3), 10, 3),     # In-dist C1
    matrix(rnorm(30, 4.5, 0.3), 10, 3),   # In-dist C2
    matrix(rnorm(30, 15.0, 0.3), 10, 3)   # Unseen novel OOD cluster!
  )
  pred_ind <- predict_clusters_inductive(idx_reloaded, X_probe, k_probe = 8L)
  in_acc <- mean(pred_ind$predicted_cluster[1:20] == rep(c("C1", "C2"), each = 10))
  ood_rate_in <- mean(pred_ind$is_ood[1:20])
  ood_rate_out <- mean(pred_ind$is_ood[21:30])
  stopifnot(in_acc == 1.0, ood_rate_in <= 0.1, ood_rate_out == 1.0)
  stopifnot(idx_reloaded$cluster_barriers["C1", "C2"] > 2.0)
  cat(sprintf("PASS: Inductive projection (in-dist acc=%.3f, OOD recall=%.3f, RDS round-trip OK, barrier=%.2f)\n",
              in_acc, ood_rate_out, idx_reloaded$cluster_barriers["C1", "C2"]))

  cat("\n=== 14. Entity-Cluster Replicate Detection & TS-Refinement OOF Calibration ===\n")
  set.seed(144)
  # Create 40 unique entities each replicated 3 times (120 rows) across 2 classes
  ents <- rbind(matrix(rnorm(120, 0, 1.0), 20, 6), matrix(rnorm(120, 3.0, 1.0), 20, 6))
  ent_y <- rep(1:2, each = 20)
  X_rep <- ents[rep(seq_len(40), each = 3L), , drop = FALSE] + matrix(rnorm(120 * 6, 0, 0.005), 120, 6)
  y_rep <- rep(ent_y, each = 3L)
  det_rep <- cpp_detect_entity_clusters(X_rep, y_rep, k_cv = 5L, seed = 42L)
  stopifnot(isTRUE(det_rep$clustered), det_rep$clustered_rows >= 100L)
  # Verify every replicate trio stays strictly in the same CV fold
  trio_same <- all(vapply(seq_len(40), function(e) {
    length(unique(det_rep$fold_of[((e - 1L) * 3L + 1L):(e * 3L)])) == 1L
  }, logical(1L)))
  stopifnot(trio_same)
  # Verify TS-Refinement rescues severely overconfident multiclass logits
  N_ts <- 300L
  y0_ts <- rep(0:2, each = 100L)
  raw_logits <- matrix(rnorm(N_ts * 3L, 0, 2.0), N_ts, 3L)
  for (i in seq_len(N_ts)) raw_logits[i, y0_ts[i] + 1L] <- raw_logits[i, y0_ts[i] + 1L] + 4.5
  # Artificially inflate temperature (overconfident by 4x)
  over_logits <- raw_logits * 4.0
  E_ov <- exp(sweep(over_logits, 1L, apply(over_logits, 1L, max), "-"))
  P_ov <- sweep(E_ov, 1L, rowSums(E_ov), "/")
  ts_res <- fit_temp_scale_oof(P_ov, y0_ts, laplace_alpha = 1.0, t_min = 1.0)
  stopifnot(isTRUE(ts_res$accepted), ts_res$temp_scale < 0.6, ts_res$logloss_cal < ts_res$logloss_raw)
  cat(sprintf("PASS: Replicate grouping (clustered=%d/120, 100%% trios intact) & TempScale (beta=%.3f, LL %.3f->%.3f)\n",
              det_rep$clustered_rows, ts_res$temp_scale, ts_res$logloss_raw, ts_res$logloss_cal))

  cat("\n=== 15. GLT Cliff Audit (Step Switch vs Smooth Gradient) & Fisher Categorical Rules ===\n")
  set.seed(155)
  x_step <- c(rnorm(120, 0, 0.4), rnorm(120, 4.0, 0.4))
  y_step <- c(rep(0L, 120L), rep(1L, 120L))
  aud_step <- audit_rule_cliff(x_step, y_step, threshold = 2.0, k_folds = 5L)
  # Smooth linear ramp where probability rises gradually with x (no cliff at x = 0.5)
  x_grad <- seq(0, 1, length.out = 240L)
  y_grad <- stats::rbinom(240L, 1L, prob = 0.05 + 0.90 * x_grad)
  aud_grad <- audit_rule_cliff(x_grad, y_grad, threshold = 0.5, k_folds = 5L)
  stopifnot(isTRUE(aud_step$is_sharp_cliff), aud_step$cliff_ratio > 5.0)
  stopifnot(!isTRUE(aud_grad$is_sharp_cliff), aud_step$cliff_ratio > 3.0 * aud_grad$cliff_ratio)
  # Fisher exact 1D categorical subset split on mixed data.frame
  df_cat_rule <- data.frame(
    noise_num = rnorm(120),
    subtype_code = factor(c(rep("Alpha", 30), rep("Beta", 30), rep("Gamma", 30), rep("Delta", 30)))
  )
  cl_cat_rule <- c(rep("Group1", 60), rep("Group2", 60))
  rules_cat <- extract_cluster_rules(cl_cat_rule, raw_df = df_cat_rule, max_depth = 2L, min_support = 5L)
  stopifnot(all(rules_cat$rules$f1 == 1.0), all(grepl("subtype_code IN", rules_cat$rules$rule)))
  cat(sprintf("PASS: Cliff audit (step=%.2f [sharp=TRUE] vs grad=%.2f [sharp=FALSE]) & Fisher cat rules (F1=1.000)\n",
              aud_step$cliff_ratio, aud_grad$cliff_ratio))

}, warning = function(w) {
  warnings_seen <<- c(warnings_seen, conditionMessage(w))
  invokeRestart("muffleWarning")
})

if (length(warnings_seen) > 0L) {
  cat("WARNINGS DETECTED:\n")
  print(warnings_seen)
  stop("test_v2.R failed due to unexpected warnings.")
}

cat("\nALL V2 TESTS PASSED (0 warnings)\n")
