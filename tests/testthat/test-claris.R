test_that("high-level claris() and backward-compatible autolabeller() run end-to-end", {
  set.seed(42)
  X <- rbind(
    matrix(rnorm(180, 0, 0.35), 60, 3),
    matrix(rnorm(180, 4.5, 0.35), 60, 3)
  )
  colnames(X) <- c("GeneA", "GeneB", "GeneC")

  fit <- claris(
    X,
    k = 2L,
    embedder = "pacmap",
    cutter = "genie",
    iter = 8L,
    oof_refine = FALSE,
    compute_stability = TRUE,
    compute_rules = TRUE,
    compute_shap = FALSE,
    build_index = TRUE,
    seed = 42L
  )

  expect_s3_class(fit, "claris_fit")
  expect_s3_class(fit, "autolabeller_fit")
  expect_equal(length(fit$clusters), 120L)
  expect_equal(length(unique(fit$clusters)), 2L)
  acc <- max(
    mean(as.integer(as.factor(fit$clusters)) == rep(1:2, each = 60)),
    mean(as.integer(as.factor(fit$clusters)) == rep(2:1, each = 60))
  )
  expect_gt(acc, 0.98)

  # Backward-compatible alias check
  fit_alias <- autolabeller(X, k = 2L, embedder = "pacmap", iter = 6L,
                            oof_refine = FALSE, compute_rules = FALSE,
                            build_index = FALSE, seed = 42L)
  expect_s3_class(fit_alias, "claris_fit")
  expect_s3_class(fit_alias, "autolabeller_fit")

  # Stability & cliff-audited rules
  expect_s3_class(fit$stability, "cluster_stability")
  expect_gt(mean(fit$stability$obs$margin), 0.7)
  expect_s3_class(fit$rules, "cluster_rules")
  expect_gt(min(fit$rules$rules$f1), 0.95)
  expect_true(all(fit$rules$rules$is_sharp_cliff))

  # Inductive out-of-sample projection + OOD detection + saveRDS round-trip
  tmp_rds <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp_rds), add = TRUE)
  saveRDS(fit, tmp_rds)
  fit_reloaded <- readRDS(tmp_rds)

  X_new <- rbind(
    matrix(rnorm(18, 0, 0.3), 6, 3),
    matrix(rnorm(18, 4.5, 0.3), 6, 3),
    matrix(rnorm(18, 16.0, 0.3), 6, 3)
  )
  colnames(X_new) <- colnames(X)
  pred <- predict(fit_reloaded, X_new, k_probe = 8L)
  expect_equal(nrow(pred), 18L)
  expect_equal(mean(pred$is_ood[13:18]), 1.0)
  expect_lte(mean(pred$is_ood[1:12]), 0.2)

  # General visualizers: plot(fit, ...) and standalone interactive HTML report
  p_emb <- plot(fit_reloaded, type = "embedding", color_by = "margin")
  p_stab <- plot(fit_reloaded, type = "stability")
  p_rules <- plot(fit_reloaded, type = "rules")
  p_bar <- plot(fit_reloaded, type = "barriers")
  expect_true(inherits(p_emb, "ggplot") || inherits(p_emb, "claris_fit"))
  expect_true(inherits(p_stab, "ggplot") || inherits(p_stab, "claris_fit"))
  expect_true(inherits(p_rules, "ggplot") || inherits(p_rules, "claris_fit"))
  expect_true(inherits(p_bar, "ggplot") || inherits(p_bar, "claris_fit"))

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)
  expect_no_warning(
    rep_path <- claris_report(fit_reloaded, file = tmp_html, title = "Unit Test Report", open = FALSE)
  )
  expect_true(file.exists(rep_path))
  html_txt <- paste(readLines(rep_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("Unit Test Report", html_txt, fixed = TRUE))
  expect_true(grepl("CLARIS", html_txt, fixed = TRUE))
  expect_true(grepl("GeneA|GeneB|GeneC", html_txt))
})

test_that("bitwise-deterministic C++ kNN, GenieMST, and LCA barrier heights work", {
  set.seed(122)
  X <- rbind(matrix(rnorm(240, 0, 0.35), 80, 3), matrix(rnorm(240, 4.5, 0.35), 80, 3))
  nn1 <- cpp_deterministic_knn(X, k = 12L, seed = 77L, build_search_graph = FALSE)
  nn2 <- cpp_deterministic_knn(X, k = 12L, seed = 77L, build_search_graph = FALSE)
  expect_identical(nn1$idx, nn2$idx)
  expect_equal(max(abs(nn1$dist - nn2$dist)), 0.0)

  gm <- cpp_fuzzy_mreach_genie(X, k = 12L, gini_threshold = 0.45, k_clusters = 2L, seed = 77L)
  b_in <- cpp_lca_barrier_pairs(gm$merge_left, gm$merge_right, gm$merge_weight, nrow(X), c(1L, 2L), c(3L, 4L))
  b_out <- cpp_lca_barrier_pairs(gm$merge_left, gm$merge_right, gm$merge_weight, nrow(X), c(1L, 2L), c(81L, 82L))
  expect_gt(mean(b_out), 3.0 * mean(b_in))
})

test_that("native sparse dgCMatrix select_hvg_sparse + clustering + rules works end-to-end", {
  set.seed(88)
  n_sp <- 120L
  p_sp <- 150L
  M <- Matrix::rsparsematrix(n_sp, p_sp, density = 0.06, rand.x = function(m) stats::rpois(m, 2) + 1)
  M[1:40, 1:5] <- M[1:40, 1:5] + 25
  M[41:80, 6:10] <- M[41:80, 6:10] + 25
  M[81:120, 11:15] <- M[81:120, 11:15] + 25
  colnames(M) <- paste0("Gene_", seq_len(p_sp))

  X_hvg <- select_hvg_sparse(M, n_top = 40L)
  expect_true(inherits(X_hvg, "dgCMatrix"))
  expect_equal(ncol(X_hvg), 40L)

  fit_sp <- claris(
    X_hvg,
    k = 3L,
    embedder = "umap",
    cutter = "genie",
    iter = 10L,
    oof_refine = TRUE,
    compute_stability = TRUE,
    compute_rules = TRUE,
    compute_shap = FALSE,
    seed = 88L
  )
  expect_equal(length(unique(fit_sp$clusters)), 3L)
  expect_gt(min(fit_sp$rules$rules$f1), 0.90)
})

test_that("z_soft scaling, replicate grouping, TempScale, cliff audit, and Fisher cat rules work", {
  set.seed(155)
  x_skew <- exp(rnorm(200, 0, 1.8))
  sc <- scale_z_soft_col(x_skew)
  expect_true(sc$spec$use_log)
  expect_true(all(abs(sc$z) < 8.0))
  expect_true(all(diff(sc$z[order(x_skew)]) >= -1e-12))

  x_step <- c(rnorm(120, 0, 0.4), rnorm(120, 4.0, 0.4))
  y_step <- c(rep(0L, 120L), rep(1L, 120L))
  aud_step <- audit_rule_cliff(x_step, y_step, threshold = 2.0, k_folds = 5L)
  x_grad <- seq(0, 1, length.out = 240L)
  y_grad <- stats::rbinom(240L, 1L, prob = 0.05 + 0.90 * x_grad)
  aud_grad <- audit_rule_cliff(x_grad, y_grad, threshold = 0.5, k_folds = 5L)
  expect_true(aud_step$is_sharp_cliff)
  expect_false(aud_grad$is_sharp_cliff)

  df_cat <- data.frame(
    noise = rnorm(120),
    subtype = factor(c(rep("Alpha", 30), rep("Beta", 30), rep("Gamma", 30), rep("Delta", 30)))
  )
  rules_cat <- extract_cluster_rules(c(rep("G1", 60), rep("G2", 60)), raw_df = df_cat)
  expect_equal(min(rules_cat$rules$f1), 1.0)
  expect_true(all(grepl("subtype IN", rules_cat$rules$rule)))

  ents <- rbind(matrix(rnorm(120, 0, 1.0), 20, 6), matrix(rnorm(120, 3.0, 1.0), 20, 6))
  X_rep <- ents[rep(seq_len(40), each = 3L), , drop = FALSE] + matrix(rnorm(120 * 6, 0, 0.005), 120, 6)
  y_rep <- rep(rep(1:2, each = 20), each = 3L)
  det <- cpp_detect_entity_clusters(X_rep, y_rep, k_cv = 5L, seed = 42L)
  expect_true(det$clustered)
  expect_gte(det$clustered_rows, 100L)
})

test_that("SWS Auto-K recovers exact K and mixed-span guard scales wide columns", {
  set.seed(2026)
  X3 <- rbind(
    matrix(rnorm(50 * 4, mean = -4.0, sd = 0.45), 50, 4),
    matrix(rnorm(50 * 4, mean =  0.0, sd = 0.45), 50, 4),
    matrix(rnorm(50 * 4, mean =  4.0, sd = 0.45), 50, 4)
  )
  colnames(X3) <- paste0("F", 1:4)
  fit_ak <- claris(
    X3,
    k = 8L,
    embedder = "pacmap",
    iter = 10L,
    estimate_k = TRUE,
    oof_refine = TRUE,
    compute_stability = TRUE,
    compute_rules = FALSE,
    compute_shap = FALSE,
    build_index = FALSE,
    seed = 2026L
  )
  expect_equal(length(unique(fit_ak$clusters)), 3L)
  expect_true(is.data.frame(fit_ak$consensus$k_selection))
  expect_equal(fit_ak$consensus$k_selection$k[fit_ak$consensus$k_selection$selected], 3L)

  X_mix <- cbind(
    matrix(sample(c(0, 0, 0, 1, 2, 3), 200 * 24, replace = TRUE), 200, 24),
    age = runif(200, 0, 75)
  )
  Z_mix <- claris:::local_scale_v2(X_mix, mode = "robust", col_frac = 1.0)
  expect_lte(max(abs(Z_mix[, ncol(Z_mix)])), 6.0)
})

test_that("Opt-in Stage-1 HDBSCAN and Leiden cutters work cleanly in Fixed-K and Auto-K", {
  set.seed(2026)
  X3 <- rbind(
    matrix(rnorm(45 * 4, mean = -4.0, sd = 0.45), 45, 4),
    matrix(rnorm(45 * 4, mean =  0.0, sd = 0.45), 45, 4),
    matrix(rnorm(45 * 4, mean =  4.0, sd = 0.45), 45, 4)
  )
  colnames(X3) <- paste0("M", 1:4)

  if (requireNamespace("dbscan", quietly = TRUE)) {
    fit_hdb <- claris(
      X3,
      k = 6L,
      embedder = "hybrid",
      cutter = "hdbscan",
      iter = 8L,
      estimate_k = TRUE,
      oof_refine = TRUE,
      compute_stability = TRUE,
      compute_rules = FALSE,
      compute_shap = FALSE,
      build_index = FALSE,
      seed = 2026L
    )
    expect_true(length(unique(fit_hdb$clusters)) >= 2L && length(unique(fit_hdb$clusters)) <= 4L)
    expect_equal(length(fit_hdb$clusters), nrow(X3))
    expect_true(is.data.frame(fit_hdb$consensus$k_selection))
    expect_true(is.data.frame(fit_hdb$stability$obs))
  }

  if (requireNamespace("igraph", quietly = TRUE)) {
    fit_lei <- claris(
      X3,
      k = 3L,
      embedder = "umap",
      cutter = "leiden",
      consensus_cutter = "lumbermark",
      iter = 8L,
      estimate_k = FALSE,
      oof_refine = FALSE,
      compute_stability = TRUE,
      compute_rules = FALSE,
      compute_shap = FALSE,
      build_index = FALSE,
      seed = 2026L
    )
    expect_equal(length(unique(fit_lei$clusters)), 3L)
    expect_equal(length(fit_lei$clusters), nrow(X3))
    expect_true(inherits(fit_lei$ensemble$spec, "lumbermark_spec_v2"))
  }
})

test_that("min_cluster_frac controls SWS Auto-K rare-population resolution", {
  # 1. Deterministic SWS contract test (3 macro blobs of n=60 + 1 rare blob of n=8, 4.26% < 5%)
  #    Immune to cross-OS OpenMP/BLAS thread differences in multi-threaded embedders.
  set.seed(2026)
  emb_det <- rbind(
    cbind(rnorm(60,  0, 0.15), rnorm(60,  0, 0.15)),
    cbind(rnorm(60, 10, 0.15), rnorm(60,  0, 0.15)),
    cbind(rnorm(60,  0, 0.15), rnorm(60, 10, 0.15)),
    cbind(rnorm( 8, 12, 0.10), rnorm( 8, 12, 0.10))
  )
  true_cl <- c(rep(1L, 60), rep(2L, 60), rep(3L, 60), rep(4L, 8))
  ct_det <- matrix(rep(as.character(true_cl), 6L), nrow = length(true_cl), ncol = 6L)

  sp_lumb <- lumbermark_spec_v2(
    k = 6L, min_cluster_size = 3L, min_cluster_factor = 0.015, estimate_k = TRUE
  )

  # Default min_cluster_frac = 0.05 (floor = 9 > 8) excludes the 8-row rare pocket
  res_macro <- claris:::select_k_sws_v2(sp_lumb, emb_det, ct_det, k_max = 6L, min_cluster_frac = 0.05)
  expect_true(all(table(res_macro$clusters) >= 9L))
  expect_lte(res_macro$k_selected, 3L)

  # Lowering min_cluster_frac = 0.02 (floor = 3 <= 8) admits and selects the rare 4th pocket (K = 4)
  res_rare <- claris:::select_k_sws_v2(sp_lumb, emb_det, ct_det, k_max = 6L, min_cluster_frac = 0.02)
  expect_equal(res_rare$k_selected, 4L)
  expect_true(any(table(res_rare$clusters) == 8L))

  # Fallback when no candidate k >= 2 satisfies min_cluster_frac still respects the floor (no k_hi leak)
  res_fb <- claris:::select_k_sws_v2(sp_lumb, emb_det, ct_det, k_max = 6L, min_cluster_frac = 0.25)
  expect_true(all(table(res_fb$clusters) >= floor(0.25 * nrow(emb_det))))

  # 2. End-to-end claris() parameter forwarding & validation
  X_api <- rbind(
    matrix(rnorm(30 * 3, 0, 0.3), 30, 3),
    matrix(rnorm(30 * 3, 6, 0.3), 30, 3)
  )
  colnames(X_api) <- c("A", "B", "C")
  fit_api <- claris(
    X_api,
    k = 4L,
    embedder = "pacmap",
    cutter = "lumbermark",
    n_neighbors = 8L,
    iter = 4L,
    estimate_k = TRUE,
    min_cluster_frac = 0.02,
    merge_threshold = 0.15,
    oof_refine = FALSE,
    compute_stability = FALSE,
    compute_rules = FALSE,
    compute_shap = FALSE,
    build_index = FALSE,
    seed = 42L
  )
  expect_equal(fit_api$params$min_cluster_frac, 0.02)
  expect_equal(fit_api$params$merge_threshold, 0.15)
  expect_true(is.data.frame(fit_api$consensus$k_selection))
  expect_error(claris(X_api, k = 4L, min_cluster_frac = 0.6), "min_cluster_frac")
  expect_error(claris(X_api, k = 4L, min_cluster_frac = "bogus"), "min_cluster_frac")

  # 3. Sample-size-aware "auto" / NULL scaling: 5% for N <= 600 tapering to 1% for N >= 3000
  expect_equal(claris:::resolve_min_cluster_frac("auto", 200L), 0.05)
  expect_equal(claris:::resolve_min_cluster_frac(NULL, 600L), 0.05)
  expect_equal(claris:::resolve_min_cluster_frac("auto", 1000L), 0.03)
  expect_equal(claris:::resolve_min_cluster_frac("auto", 3000L), 0.01)
  expect_equal(claris:::resolve_min_cluster_frac("auto", 50000L), 0.01)
  expect_equal(claris:::resolve_min_cluster_frac(0.005, 50000L), 0.005)
  fit_auto <- claris(
    X_api, k = 4L, embedder = "pacmap", iter = 4L, estimate_k = TRUE,
    oof_refine = FALSE, compute_stability = FALSE, compute_rules = FALSE,
    compute_shap = FALSE, build_index = FALSE, seed = 42L
  )
  expect_equal(fit_auto$params$min_cluster_frac, 0.05)
})

test_that("claris() defaults to Flat (recurse = FALSE), supports recurse = TRUE, and preserves .Random.seed", {
  set.seed(101)
  X <- rbind(
    matrix(rnorm(40 * 3, 0, 0.35), 40, 3),
    matrix(rnorm(40 * 3, 5, 0.35), 40, 3)
  )
  colnames(X) <- c("F1", "F2", "F3")

  # Preserve caller's .Random.seed when seed is non-NULL
  set.seed(777)
  expected_draws <- rnorm(5)
  set.seed(777)
  fit_flat <- claris(
    X,
    k = 2L,
    embedder = "umap",
    cutter = "genie",
    iter = 4L,
    oof_refine = FALSE,
    compute_stability = TRUE,
    compute_rules = FALSE,
    compute_shap = FALSE,
    build_index = FALSE,
    seed = 42L
  )
  actual_draws <- rnorm(5)
  expect_identical(actual_draws, expected_draws)

  expect_false(fit_flat$params$recurse)
  expect_false(fit_flat$ensemble$spec$recurse)
  expect_equal(length(unique(fit_flat$clusters)), 2L)

  # Opt-in CLARIS-Zoom via recurse = TRUE
  fit_zoom <- claris(
    X,
    k = 2L,
    embedder = "umap",
    cutter = "genie",
    iter = 4L,
    recurse = TRUE,
    oof_refine = FALSE,
    compute_stability = FALSE,
    compute_rules = FALSE,
    compute_shap = FALSE,
    build_index = FALSE,
    seed = 42L
  )
  expect_true(fit_zoom$params$recurse)
  expect_true(fit_zoom$ensemble$spec$recurse)
  expect_equal(length(fit_zoom$clusters), nrow(X))
})

test_that("diffusion_embed() preserves eigenvalue power weighting ratios across t_diff", {
  set.seed(2026)
  X <- rbind(
    matrix(rnorm(35 * 4, 0, 0.4), 35, 4),
    matrix(rnorm(35 * 4, 4, 0.4), 35, 4),
    matrix(rnorm(35 * 4, -4, 0.4), 35, 4)
  )
  psi1 <- diffusion_embed(
    X, n_components = 4L, n_neighbors = 12L,
    t_diff = 1.0, seed = 42L, graph_backend = "deterministic_cpp"
  )
  psi3 <- diffusion_embed(
    X, n_components = 4L, n_neighbors = 12L,
    t_diff = 3.0, seed = 42L, graph_backend = "deterministic_cpp"
  )
  expect_equal(dim(psi1), c(nrow(X), 4L))
  expect_equal(dim(psi3), c(nrow(X), 4L))
  r1 <- stats::sd(psi1[, 4L]) / stats::sd(psi1[, 1L])
  r3 <- stats::sd(psi3[, 4L]) / stats::sd(psi3[, 1L])
  # Higher diffusion time attenuates faster-decaying modes strictly more than leading mode
  expect_lt(r3, r1 * 0.95)
})

test_that("post-hoc helpers unwrap claris_fit and claris_report() avoids double-C, GLT, and adds hover tooltip", {
  set.seed(303)
  X <- rbind(
    matrix(rnorm(40 * 3, 0, 0.3), 40, 3),
    matrix(rnorm(40 * 3, 4.5, 0.3), 40, 3)
  )
  colnames(X) <- c("MarkerA", "MarkerB", "MarkerC")

  fit <- claris(
    X,
    k = 2L,
    embedder = "pacmap",
    iter = 6L,
    oof_refine = FALSE,
    compute_stability = TRUE,
    compute_rules = TRUE,
    compute_shap = FALSE,
    build_index = TRUE,
    seed = 42L
  )

  # Direct claris_fit unwrapping in all 4 post-hoc helpers
  shap_fit <- explain_clusters_shap(fit, top_n = 2L)
  expect_s3_class(shap_fit, "cluster_shap_explanation")
  stab_fit <- compute_cluster_stability(fit)
  expect_s3_class(stab_fit, "cluster_stability")
  rules_fit <- extract_cluster_rules(fit, max_depth = 2L)
  expect_s3_class(rules_fit, "cluster_rules")
  idx_fit <- build_manifold_index(fit, k = 8L)
  expect_s3_class(idx_fit, "claris_manifold_index")

  # Relabel clusters with biological C-prefixed names to verify no CC1 / no GLT / tooltip / escaping
  fit$shap <- shap_fit
  cl_map <- c("1" = "C1 (SubtypeA)", "2" = "C2 (SubtypeB)")
  fit$clusters <- unname(cl_map[as.character(fit$clusters)])
  fit$stability$obs$cluster <- unname(cl_map[as.character(fit$stability$obs$cluster)])
  fit$stability$obs$rival_cluster <- unname(cl_map[as.character(fit$stability$obs$rival_cluster)])
  fit$stability$cluster_summary$cluster <- unname(cl_map[as.character(fit$stability$cluster_summary$cluster)])
  fit$stability$cluster_summary$top_rival <- unname(cl_map[as.character(fit$stability$cluster_summary$top_rival)])
  fit$rules$rules$cluster <- unname(cl_map[as.character(fit$rules$rules$cluster)])
  rownames(fit$manifold_index$cluster_barriers) <- unname(cl_map[rownames(fit$manifold_index$cluster_barriers)])
  colnames(fit$manifold_index$cluster_barriers) <- unname(cl_map[colnames(fit$manifold_index$cluster_barriers)])

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)
  rep_path <- claris_report(fit, file = tmp_html, title = "Bio Report </script> <Test>", open = FALSE)
  html_txt <- paste(readLines(rep_path, warn = FALSE), collapse = "\n")

  expect_false(grepl("CC1", html_txt, fixed = TRUE))
  expect_false(grepl("GLT", html_txt, fixed = TRUE))
  expect_true(grepl("OOF Cliff Audit", html_txt, fixed = TRUE))
  expect_true(grepl("mousemove", html_txt, fixed = TRUE))
  expect_true(grepl("mouseleave", html_txt, fixed = TRUE))
  expect_true(grepl("fmtCl(", html_txt, fixed = TRUE))
  # Numeric-ID detection regex must be emitted as a real JS digit class (/^\d+$/), not a literal backslash
  expect_true(grepl("/^\\d+$/", html_txt, fixed = TRUE))
  expect_false(grepl("/^\\\\d+$/", html_txt, fixed = TRUE))
  expect_true(grepl("<\\/script>", html_txt, fixed = TRUE))
  expect_true(grepl("&lt;/script&gt;", html_txt, fixed = TRUE))
})

test_that("select_hvg_sparse() preserves cell barcodes (rownames) and gene names (colnames)", {
  set.seed(505)
  M <- Matrix::rsparsematrix(40, 60, density = 0.25, rand.x = function(n) rpois(n, 3) + 1)
  rownames(M) <- paste0("BARCODE_", seq_len(40))
  colnames(M) <- paste0("GENE_", seq_len(60))

  X_sub <- select_hvg_sparse(M, n_top = 30L)
  expect_identical(rownames(X_sub), rownames(M))
  expect_equal(ncol(X_sub), 30L)
  expect_true(all(colnames(X_sub) %in% colnames(M)))

  # Even when n_top >= ncol(M), counts are still log1p-normalized and rownames preserved
  X_all <- select_hvg_sparse(M, n_top = 2000L)
  expect_identical(rownames(X_all), rownames(M))
  expect_true(max(X_all@x) < max(M@x) + 10)
})

test_that("claris_seurat() works end-to-end on real SeuratObject v5 (counts, data, DimReduc, split layers)", {
  skip_if_not_installed("SeuratObject")
  set.seed(606)
  n_cells <- 90L
  n_genes <- 80L
  M_cxg <- Matrix::rsparsematrix(n_cells, n_genes, density = 0.15, rand.x = function(n) rpois(n, 2) + 1)
  M_cxg[1:45, 1:6] <- M_cxg[1:45, 1:6] + 20
  M_cxg[46:90, 7:12] <- M_cxg[46:90, 7:12] + 20
  rownames(M_cxg) <- paste0("Cell-", seq_len(n_cells))
  colnames(M_cxg) <- paste0("Gene-", seq_len(n_genes))

  # Seurat expects genes x cells
  counts_gxc <- methods::as(Matrix::t(M_cxg), "CsparseMatrix")
  obj <- SeuratObject::CreateSeuratObject(counts = counts_gxc, assay = "RNA")

  # 1. Raw counts with n_genes (80) <= n_hvg (2000) must still normalize and align barcodes cleanly
  obj_out <- claris_seurat(
    obj,
    layer = "counts",
    n_hvg = 2000L,
    k = 2L,
    embedder = "umap",
    iter = 8L,
    oof_refine = FALSE,
    compute_rules = TRUE,
    compute_shap = FALSE,
    build_index = FALSE,
    seed = 42L
  )

  md <- obj_out@meta.data
  expect_identical(rownames(md), colnames(obj))
  expect_true(all(c(
    "claris_cluster", "claris_stability", "claris_margin",
    "claris_transitional", "claris_top_rival"
  ) %in% colnames(md)))
  expect_false(anyNA(md$claris_cluster))
  sampled_mask <- obj_out@misc$claris$stability$obs$n_sampled > 0L
  expect_true(all(sampled_mask))
  expect_false(anyNA(md$claris_margin[sampled_mask]))
  expect_equal(length(unique(md$claris_cluster)), 2L)

  # DimReduc attached with matching cell barcodes
  expect_true("claris" %in% SeuratObject::Reductions(obj_out))
  emb <- SeuratObject::Embeddings(obj_out, reduction = "claris")
  expect_equal(nrow(emb), n_cells)
  expect_identical(rownames(emb), colnames(obj))

  # Full fit stored in @misc$claris$fit and defaults match Leiden -> Lumbermark
  expect_s3_class(obj_out@misc$claris$fit, "claris_fit")
  expect_equal(obj_out@misc$claris$params$cutter, "leiden")
  expect_equal(obj_out@misc$claris$params$consensus_cutter, "lumbermark")
  # Verify normalization actually ran on raw counts (stored raw_df is log1p-scaled, not raw counts > 15)
  expect_lt(max(obj_out@misc$claris$fit$consensus$raw_df@x), 10)

  # 2. Pre-normalized "data" layer works too
  data_gxc <- counts_gxc
  data_gxc@x <- log1p(data_gxc@x)
  SeuratObject::LayerData(obj, assay = "RNA", layer = "data") <- data_gxc
  obj_data <- claris_seurat(
    obj,
    layer = "data",
    k = 2L,
    embedder = "umap",
    iter = 8L,
    oof_refine = FALSE,
    compute_rules = FALSE,
    compute_shap = FALSE,
    build_index = FALSE,
    seed = 42L
  )
  expect_false(anyNA(obj_data@meta.data$claris_cluster))

  # 3. Unjoined Seurat v5 split layers emit clear JoinLayers() hint
  obj1 <- SeuratObject::CreateSeuratObject(counts = counts_gxc[, 1:45])
  obj2 <- SeuratObject::CreateSeuratObject(counts = counts_gxc[, 46:90])
  obj_split <- merge(obj1, obj2)
  expect_error(
    claris_seurat(obj_split, layer = "counts", k = 2L, iter = 4L),
    "JoinLayers"
  )
})

test_that("claris_sce() works end-to-end when SingleCellExperiment is installed", {
  skip_if_not_installed("SingleCellExperiment")
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("S4Vectors")

  set.seed(707)
  n_cells <- 90L
  n_genes <- 80L
  M_cxg <- Matrix::rsparsematrix(n_cells, n_genes, density = 0.15, rand.x = function(n) rpois(n, 2) + 1)
  M_cxg[1:45, 1:6] <- M_cxg[1:45, 1:6] + 20
  M_cxg[46:90, 7:12] <- M_cxg[46:90, 7:12] + 20
  rownames(M_cxg) <- paste0("Cell-", seq_len(n_cells))
  colnames(M_cxg) <- paste0("Gene-", seq_len(n_genes))

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = methods::as(Matrix::t(M_cxg), "CsparseMatrix"))
  )
  sce_out <- claris_sce(
    sce,
    assay_name = "counts",
    k = 2L,
    embedder = "umap",
    iter = 8L,
    oof_refine = FALSE,
    compute_rules = FALSE,
    compute_shap = FALSE,
    build_index = FALSE,
    seed = 42L
  )
  cd <- SummarizedExperiment::colData(sce_out)
  expect_false(anyNA(cd$claris_cluster))
  expect_true("CLARIS" %in% SingleCellExperiment::reducedDimNames(sce_out))
  expect_s3_class(S4Vectors::metadata(sce_out)$claris$fit, "claris_fit")
})

test_that("leiden_resolution is validated and respected during randomized Stage-1 Leiden cutting", {
  skip_if_not_installed("igraph")
  set.seed(808)
  X <- rbind(
    matrix(rnorm(50 * 4, 0, 0.4), 50, 4),
    matrix(rnorm(50 * 4, 5, 0.4), 50, 4),
    matrix(rnorm(50 * 4, -5, 0.4), 50, 4)
  )
  colnames(X) <- paste0("F", 1:4)

  expect_error(claris(X, k = 3L, cutter = "leiden", leiden_resolution = 0), "leiden_resolution")
  expect_error(claris(X, k = 3L, cutter = "leiden", leiden_resolution = -1), "leiden_resolution")
  expect_error(embedder_spec_v2(k = 3L, cutter = "leiden", leiden_resolution = NA_real_), "leiden_resolution")

  fit_lo <- claris(
    X, k = 3L, embedder = "pacmap", cutter = "leiden", leiden_resolution = 0.25,
    iter = 6L, oof_refine = FALSE, compute_stability = FALSE,
    compute_rules = FALSE, compute_shap = FALSE, build_index = FALSE, seed = 42L
  )
  fit_hi <- claris(
    X, k = 3L, embedder = "pacmap", cutter = "leiden", leiden_resolution = 3.0,
    iter = 6L, oof_refine = FALSE, compute_stability = FALSE,
    compute_rules = FALSE, compute_shap = FALSE, build_index = FALSE, seed = 42L
  )

  expect_identical(fit_lo$params$leiden_resolution, 0.25)
  expect_identical(fit_lo$ensemble$spec$leiden_resolution, 0.25)
  expect_identical(fit_hi$params$leiden_resolution, 3.0)

  # Higher leiden_resolution must produce strictly more Stage-1 clusters across replicates
  ct_lo <- fit_lo$consensus$cluster_table
  ct_hi <- fit_hi$consensus$cluster_table
  mean_k_lo <- mean(vapply(seq_len(ncol(ct_lo)), function(j) {
    v <- ct_lo[, j]
    length(unique(v[!is.na(v) & v > 0L]))
  }, integer(1L)))
  mean_k_hi <- mean(vapply(seq_len(ncol(ct_hi)), function(j) {
    v <- ct_hi[, j]
    length(unique(v[!is.na(v) & v > 0L]))
  }, integer(1L)))
  expect_gt(mean_k_hi, mean_k_lo)
})

test_that("Stage-2 recursive_sws resolves multi-scale nested clusters and logs node decisions", {
  set.seed(909)
  # Construct a deterministic multi-scale 2D consensus embedding:
  #   - Macro cluster A (n=50) far away at (40, 0)
  #   - Macro region B (n=100) at x ~ 0 containing two nested sub-clusters
  #     B1 (n=50) at (0, -1.5) and B2 (n=50) at (0, +1.5) with sd = 0.4
  # Because dist(A, B) = 40 >> dist(B1, B2) = 3, within-B distance (~1.6) is tiny
  # relative to 40 so flat SWS strongly prefers K=2 (A vs B), whereas Stage-2
  # recursive SWS removes A and zooms into B, where dist(B1, B2) = 3 >> sd = 0.4
  # yields high child SWS and recovers exact K=3!
  emb_ms <- rbind(
    cbind(rnorm(50, 40, 0.4), rnorm(50, 0, 0.4)),
    cbind(rnorm(50, 0, 0.4),  rnorm(50, -1.5, 0.4)),
    cbind(rnorm(50, 0, 0.4),  rnorm(50, 1.5, 0.4))
  )
  # Bootstrap cluster table cleanly separates A, B1, and B2 across replicates
  ct_ms <- replicate(15L, c(rep(1L, 50L), rep(2L, 50L), rep(3L, 50L)))
  sp_ms <- clustering_spec_v2(k = 6L, estimate_k = TRUE, min_cluster_frac = 0.05)

  res_flat <- claris:::select_k_sws_v2(sp_ms, emb_ms, ct_ms, k_max = 6L, min_cluster_frac = 0.05)
  res_rec  <- claris:::select_k_sws_recursive_v2(
    sp_ms, emb_ms, ct_ms, k_max = 6L, min_cluster_frac = 0.05,
    sws_threshold = 0.55, max_depth = 3L
  )

  expect_equal(res_flat$k_selected, 2L)
  expect_equal(res_rec$k_selected, 3L)
  expect_true(is.data.frame(res_rec$recursion_log))
  expect_true(all(c("node", "depth", "n_obs", "action", "silhouette", "norm_margin", "sws") %in%
                    colnames(res_rec$recursion_log)))
  expect_true(any(res_rec$recursion_log$depth >= 1L & res_rec$recursion_log$action == "split"))

  # Parameter validation & end-to-end claris() wiring
  colnames(emb_ms) <- c("Dim1", "Dim2")
  expect_error(
    claris(emb_ms, k = 6L, estimate_k = TRUE, recursive_sws = TRUE, recursive_sws_threshold = 1.2),
    "recursive_sws_threshold"
  )
  expect_error(
    claris(emb_ms, k = 6L, estimate_k = TRUE, recursive_sws = TRUE, recursive_sws_max_depth = 0L),
    "recursive_sws_max_depth"
  )
  fit_rec <- claris(
    emb_ms, k = 6L, embedder = "pacmap", iter = 6L, estimate_k = TRUE,
    recursive_sws = TRUE, recursive_sws_threshold = 0.55, recursive_sws_max_depth = 2L,
    oof_refine = FALSE, compute_stability = FALSE, compute_rules = FALSE,
    compute_shap = FALSE, build_index = FALSE, seed = 42L
  )
  expect_true(fit_rec$params$recursive_sws)
  expect_identical(fit_rec$params$recursive_sws_threshold, 0.55)
  expect_identical(fit_rec$params$recursive_sws_max_depth, 2L)
  expect_true(is.data.frame(fit_rec$consensus$recursion_log))
})

test_that("rule_scale = 'within_cell_rank' is monotone-scale-invariant and leaves clustering unchanged", {
  set.seed(1010)
  n_cells <- 90L
  n_genes <- 40L
  M <- Matrix::rsparsematrix(n_cells, n_genes, density = 0.25, rand.x = function(n) rpois(n, 3) + 1)
  M[1:45, 1:4] <- M[1:45, 1:4] + 25
  M[46:90, 5:8] <- M[46:90, 5:8] + 25
  M <- methods::as(M, "CsparseMatrix")
  rownames(M) <- paste0("C", seq_len(n_cells))
  colnames(M) <- paste0("G", seq_len(n_genes))

  # Exact invariance across 100x positive monotone scaling on sparse dgCMatrix
  lib <- Matrix::rowSums(M)
  M_1k   <- Matrix::Diagonal(x = 1000 / lib) %*% M;   M_1k@x   <- log1p(M_1k@x)
  M_100k <- Matrix::Diagonal(x = 100000 / lib) %*% M; M_100k@x <- log1p(M_100k@x)
  rownames(M_1k) <- rownames(M_100k) <- rownames(M)
  colnames(M_1k) <- colnames(M_100k) <- colnames(M)

  R_1k   <- claris:::transform_within_cell_rank(M_1k)
  R_100k <- claris:::transform_within_cell_rank(M_100k)
  expect_true(inherits(R_1k, "CsparseMatrix"))
  expect_equal(length(R_1k@x), length(M_1k@x))
  expect_equal(max(abs(R_1k - R_100k)), 0.0, tolerance = 1e-12)
  expect_true(all(R_1k@x > 0 & R_1k@x <= 1.0))

  # Clustering is untouched; only rules use rank thresholds in [0, 1]
  fit_raw <- claris(
    M_1k, k = 2L, embedder = "pacmap", iter = 6L, oof_refine = FALSE,
    compute_stability = FALSE, compute_rules = TRUE, rule_scale = "raw",
    compute_shap = FALSE, build_index = FALSE, seed = 42L
  )
  fit_rk <- claris(
    M_1k, k = 2L, embedder = "pacmap", iter = 6L, oof_refine = FALSE,
    compute_stability = FALSE, compute_rules = TRUE, rule_scale = "within_cell_rank",
    compute_shap = FALSE, build_index = FALSE, seed = 42L
  )
  expect_identical(fit_raw$clusters, fit_rk$clusters)
  expect_identical(fit_raw$rules$rule_scale, "raw")
  expect_identical(fit_rk$rules$rule_scale, "within_cell_rank")
  expect_identical(fit_rk$params$rule_scale, "within_cell_rank")

  # Post-hoc extraction on claris_fit matches direct within_cell_rank induction
  post_rk <- extract_cluster_rules(fit_raw, rule_scale = "within_cell_rank")
  expect_identical(post_rk$rule_scale, "within_cell_rank")
  expect_equal(nrow(post_rk$rules), 2L)
})

test_that("C++17 std::thread parallelism is deterministic and respects n_threads", {
  set.seed(202604)
  X <- rbind(
    matrix(rnorm(320 * 6, 0, 0.5), 320, 6),
    matrix(rnorm(320 * 6, 4.0, 0.5), 320, 6)
  )
  colnames(X) <- paste0("F", seq_len(6))
  labs <- c(rep("C_1", 320), rep("C_2", 320))

  # PaCMAP pair selection + optimization under 1 vs 2 threads
  e1 <- pacmap_embed(X, n_components = 3L, n_neighbors = 10L, n_iters = c(20L, 20L, 40L),
                     n_threads = 1L, seed = 42L, graph_backend = "deterministic_cpp")
  e2 <- pacmap_embed(X, n_components = 3L, n_neighbors = 10L, n_iters = c(20L, 20L, 40L),
                     n_threads = 2L, seed = 42L, graph_backend = "deterministic_cpp")
  expect_equal(dim(e1), c(nrow(X), 3L))
  expect_equal(dim(e2), c(nrow(X), 3L))
  expect_true(all(is.finite(e2)))
  expect_lt(max(abs(e1 - e2)), 1e-3)

  # Manifold index + inductive predict are bitwise-identical across thread counts
  idx1 <- build_manifold_index(labs, raw_df = X, k = 12L, seed = 42L, n_threads = 1L)
  idx2 <- build_manifold_index(labs, raw_df = X, k = 12L, seed = 42L, n_threads = 2L)
  expect_identical(idx1$core_dist_ref, idx2$core_dist_ref)
  expect_identical(idx1$adj_ids, idx2$adj_ids)

  p1 <- predict_clusters_inductive(idx2, X[1:120, , drop = FALSE], n_threads = 1L)
  p2 <- predict_clusters_inductive(idx2, X[1:120, , drop = FALSE], n_threads = 2L)
  expect_identical(p1, p2)

  # Top-level claris() validates n_threads and restores option cleanly
  expect_error(claris(X[1:60, ], k = 2L, n_threads = 0L), "n_threads")
  old_opt <- getOption("claris.n_threads", NULL)
  fit_t <- claris(
    X[1:120, ], k = 2L, embedder = "pacmap", iter = 4L, n_threads = 2L,
    oof_refine = FALSE, compute_stability = FALSE, compute_rules = FALSE,
    compute_shap = FALSE, build_index = TRUE, seed = 42L
  )
  expect_identical(getOption("claris.n_threads", NULL), old_opt)
  expect_equal(length(unique(fit_t$clusters)), 2L)
  pr_t <- predict(fit_t, X[1:80, ], n_threads = 2L)
  expect_equal(nrow(pr_t), 80L)

  # Exact label-for-label equivalence of O(N) cpp_fast_cutree() vs stats::cutree()
  tr_ex <- deadwood::mst(X[1:120, 1:3], distance = "l2", M = 3L)
  hc_ex <- genieclust::gclust(tr_ex, gini = 0.3)
  for (kk in c(1L, 2L, 3L, 5L, 10L, 120L)) {
    expect_identical(
      cpp_fast_cutree(hc_ex$merge, kk),
      as.integer(stats::cutree(hc_ex, k = kk))
    )
  }

  # Fast O(N) uniform and O(N log N) weighted sampling without replacement
  s_uni <- claris:::get_samples_v2(X, replace = 0.5)
  expect_equal(length(s_uni), as.integer(floor(nrow(X) * 0.5)))
  expect_equal(length(unique(s_uni)), length(s_uni))
  w_skew <- c(rep(100, 100), rep(0.01, nrow(X) - 100))
  s_w <- claris:::get_samples_v2(X, weight = w_skew, replace = 0.2)
  expect_equal(length(unique(s_w)), length(s_w))
  expect_gt(sum(s_w <= 100L), 75L)
})

test_that("inductive projection exposes vote_margin, vote_entropy, projected_margin/stability, and LOO exclude_self", {
  set.seed(202605)
  n_per <- 45L
  X_tr <- rbind(
    matrix(rnorm(n_per * 4L, -3.5, 0.35), n_per, 4L),
    matrix(rnorm(n_per * 4L,  3.5, 0.35), n_per, 4L)
  )
  colnames(X_tr) <- paste0("F", 1:4)

  fit <- claris(
    X_tr, k = 2L, embedder = "pacmap", iter = 8L, n_threads = 2L,
    oof_refine = FALSE, compute_stability = TRUE, compute_rules = FALSE,
    compute_shap = FALSE, build_index = TRUE, seed = 42L
  )

  expect_false(is.null(fit$manifold_index$margin_ref))
  expect_false(is.null(fit$manifold_index$stability_ref))
  expect_equal(length(fit$manifold_index$margin_ref), nrow(X_tr))
  expect_equal(length(fit$manifold_index$stability_ref), nrow(X_tr))

  # Core points vs midpoint boundary + far OOD point
  X_probe <- rbind(
    matrix(c(-3.5, -3.5, -3.5, -3.5), nrow = 1L),
    matrix(c( 3.5,  3.5,  3.5,  3.5), nrow = 1L),
    matrix(c( 0.0,  0.0,  0.0,  0.0), nrow = 1L),
    matrix(c(25.0, 25.0, 25.0, 25.0), nrow = 1L)
  )
  colnames(X_probe) <- colnames(X_tr)

  pr1 <- predict_clusters_inductive(fit$manifold_index, X_probe, k_probe = 10L, n_threads = 1L)
  pr2 <- predict_clusters_inductive(fit$manifold_index, X_probe, k_probe = 10L, n_threads = 2L)
  expect_identical(pr1, pr2)
  expect_true(all(c("vote_margin", "vote_entropy", "projected_margin", "projected_stability") %in% names(pr1)))
  expect_true(all(is.finite(pr1$vote_margin) & pr1$vote_margin >= 0 & pr1$vote_margin <= 1))
  expect_true(all(is.finite(pr1$vote_entropy) & pr1$vote_entropy >= 0 & pr1$vote_entropy <= 1))
  expect_true(all(is.finite(pr1$projected_margin) & pr1$projected_margin >= -1 & pr1$projected_margin <= 1))
  expect_true(all(is.finite(pr1$projected_stability) & pr1$projected_stability >= 0 & pr1$projected_stability <= 1))

  # Core points have higher vote_margin and lower bridge_score than boundary/OOD
  expect_gt(pr1$vote_margin[1L], pr1$vote_margin[3L])
  expect_lt(pr1$vote_entropy[1L], pr1$vote_entropy[3L])
  expect_lt(pr1$bridge_score[1L], pr1$bridge_score[4L])

  # LOO exclude_self = TRUE skips self index on training rows
  pr_self <- predict_clusters_inductive(fit$manifold_index, X_tr, k_probe = 10L, exclude_self = FALSE)
  pr_loo  <- predict_clusters_inductive(fit$manifold_index, X_tr, k_probe = 10L, exclude_self = TRUE)
  expect_true(all(pr_self$nearest_train_id == seq_len(nrow(X_tr))))
  expect_equal(max(pr_self$nearest_dist), 0, tolerance = 1e-12)
  expect_true(all(pr_loo$nearest_train_id != seq_len(nrow(X_tr))))
  expect_true(all(pr_loo$nearest_dist > 0))
  expect_true(all(pr_loo$bridge_score > 0))
  expect_true(all(is.finite(pr_loo$projected_margin)))

  # Backward-compatible when stability was not computed (margin_ref = NULL)
  idx_nostab <- build_manifold_index(fit$clusters, raw_df = X_tr, k = 10L, seed = 42L)
  expect_null(idx_nostab$margin_ref)
  expect_null(idx_nostab$stability_ref)
  pr_nostab <- predict_clusters_inductive(idx_nostab, X_probe, k_probe = 10L)
  expect_true(all(is.na(pr_nostab$projected_margin)))
  expect_true(all(is.na(pr_nostab$projected_stability)))
  expect_true(all(is.finite(pr_nostab$vote_margin)))
  expect_true(all(is.finite(pr_nostab$vote_entropy)))
})
