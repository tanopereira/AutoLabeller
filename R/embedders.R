# Zero-Python Native C++ Alternative Embedders for CLARIS
# (pacmap_core.cpp is compiled directly into the claris shared library.)

# Fast truncated SVD coordinate representation for pair distance / PCA init (dense or sparse)
compute_compact_coords <- function(X, max_dim = 50L) {
  N <- nrow(X)
  P <- ncol(X)
  is_sp <- inherits(X, "sparseMatrix")

  if (!is_sp && P <= max_dim) {
    M <- as.matrix(X)
    storage.mode(M) <- "double"
    return(M)
  }

  nv <- max(2L, min(as.integer(max_dim), N - 2L, P - 1L))
  if (is_sp) {
    cm <- as.numeric(Matrix::colMeans(X))
    if (nv < 0.4 * min(N, P)) {
      sv <- irlba::irlba(X, nv = nv, center = cm)
      return(sweep(sv$u, 2L, sv$d, "*"))
    }
    M_d <- sweep(as.matrix(X), 2L, cm, "-")
    sv <- svd(M_d, nu = nv, nv = 0L)
    return(sweep(sv$u[, seq_len(nv), drop = FALSE], 2L, sv$d[seq_len(nv)], "*"))
  }

  M <- as.matrix(X)
  storage.mode(M) <- "double"
  cm <- colMeans(M)
  if (nv < 0.4 * min(N, P)) {
    sv <- irlba::irlba(M, nv = nv, center = cm)
    return(sweep(sv$u, 2L, sv$d, "*"))
  }
  M_c <- sweep(M, 2L, cm, "-")
  sv <- svd(M_c, nu = nv, nv = 0L)
  sweep(sv$u[, seq_len(nv), drop = FALSE], 2L, sv$d[seq_len(nv)], "*")
}

#' Zero-Python Native C++ PaCMAP Embedding (Dense or Sparse dgCMatrix)
#'
#' Computes Near, Mid-Near, and Further pairs via rnndescent or C++ deterministic kNN
#' and runs 3-phase Adam optimization in pure C++ (`pacmap_core.cpp`).
#' @param X Numeric matrix or sparse `dgCMatrix`
#' @param n_components Target embedding dimension (default `ceiling(log2(ncol(X)))`)
#' @param n_neighbors Number of near neighbors per point (default 10)
#' @param MN_ratio Ratio of mid-near pairs to near pairs (default 0.5)
#' @param FP_ratio Ratio of further pairs to near pairs (default 2.0)
#' @param metric Distance metric (`"euclidean"`, `"cosine"`, `"manhattan"`)
#' @param n_iters Integer vector of length 3 giving iterations for phases 1, 2, 3
#' @param lr Adam learning rate (default 1.0)
#' @param n_threads Number of threads (NULL = automatic)
#' @param seed Optional deterministic integer seed
#' @param graph_backend Neighbor search backend: `"rnndescent"` or `"deterministic_cpp"`
#' @return Numeric matrix (`N x n_components`)
#' @export
pacmap_embed <- function(
  X,
  n_components = NULL,
  n_neighbors = 10L,
  MN_ratio = 0.5,
  FP_ratio = 2.0,
  metric = "euclidean",
  n_iters = c(100L, 100L, 250L),
  lr = 1.0,
  n_threads = NULL,
  seed = NULL,
  graph_backend = c("rnndescent", "deterministic_cpp")
) {
  graph_backend <- match.arg(graph_backend)
  N <- nrow(X)
  P <- ncol(X)
  n_comp <- if (is.null(n_components)) {
    max(2L, as.integer(ceiling(log2(max(2L, P)))))
  } else {
    max(2L, as.integer(n_components))
  }
  th <- if (is.null(n_threads)) {
    if (N < 500L) min(.default_threads(), 4L) else .default_threads()
  } else {
    .default_threads(n_threads)
  }

  n_nb <- max(2L, min(as.integer(n_neighbors), N - 2L))
  n_mn <- max(1L, as.integer(round(n_nb * MN_ratio)))
  n_fp <- max(2L, as.integer(round(n_nb * FP_ratio)))
  k_search <- min(N - 1L, max(n_nb + 15L, 30L))
  seed_use <- if (is.null(seed)) sample.int(1e7L, 1L) else as.integer(seed)

  use_det <- (graph_backend == "deterministic_cpp") &&
    !inherits(X, "sparseMatrix") &&
    identical(metric, "euclidean") &&
    exists("ensure_manifold_bridge", mode = "function") &&
    isTRUE(ensure_manifold_bridge())

  if (use_det) {
    Xm <- as.matrix(X)
    storage.mode(Xm) <- "double"
    nn_raw <- cpp_deterministic_knn(
      Xm,
      k = as.integer(k_search),
      seed = seed_use,
      build_search_graph = FALSE,
      n_threads = th
    )
    nn <- list(
      idx = cbind(seq_len(N), nn_raw$idx),
      dist = cbind(rep(0, N), nn_raw$dist)
    )
  } else {
    # rnndescent natively supports dense matrices and dgCMatrix across euclidean/manhattan/cosine/tsss
    nn <- rnndescent::nnd_knn(
      X,
      k = as.integer(k_search + 1L),
      metric = metric,
      n_threads = th,
      verbose = FALSE
    )
  }

  # Compact coordinates for fast C++ mid-near pair distances & PCA init
  coords <- compute_compact_coords(X, max_dim = max(50L, n_comp + 2L))

  pairs <- select_pacmap_pairs_cpp(
    X_coords = coords,
    knn_idx = nn$idx,
    knn_dist = nn$dist,
    n_nb = n_nb,
    n_mn = n_mn,
    n_fp = n_fp,
    seed = seed_use,
    n_threads = th
  )

  # PCA-style initialization scaled to 1e-4 (padded with tiny jitter if ncol(coords) < n_comp)
  Y_init <- matrix(stats::rnorm(N * n_comp, mean = 0, sd = 1e-4), nrow = N, ncol = n_comp)
  c_copy <- min(n_comp, ncol(coords))
  for (j in seq_len(c_copy)) {
    v <- coords[, j]
    s <- stats::sd(v)
    if (is.finite(s) && s > 1e-12) {
      Y_init[, j] <- ((v - mean(v)) / s) * 1e-4
    }
  }

  pacmap_optimize_cpp(
    Y_init = Y_init,
    pair_nb = pairs$pair_nb,
    pair_mn = pairs$pair_mn,
    pair_fp = pairs$pair_fp,
    n_p1 = as.integer(n_iters[1L]),
    n_p2 = as.integer(n_iters[2L]),
    n_p3 = as.integer(n_iters[3L]),
    lr = lr,
    n_threads = th
  )
}

#' Zero-Python Self-Tuning Diffusion Map Embedding (Dense or Sparse dgCMatrix)
#'
#' Builds an O(N log N) self-tuning Gaussian affinity graph (Zelnik-Manor & Perona)
#' via rnndescent or deterministic C++ kNN and extracts top `ceiling(log2(D))`
#' lazy symmetric diffusion eigenvectors via `RSpectra::eigs_sym`.
#' @param X Numeric matrix or sparse `dgCMatrix`
#' @param n_components Target embedding dimension (default `ceiling(log2(ncol(X)))`)
#' @param n_neighbors Number of affinity graph neighbors (default 20)
#' @param metric Distance metric (`"euclidean"`, `"cosine"`, `"manhattan"`)
#' @param t_diff Diffusion time exponent (default 1.0)
#' @param n_threads Number of threads (NULL = automatic)
#' @param seed Deterministic seed when `graph_backend = "deterministic_cpp"`
#' @param graph_backend Neighbor search backend: `"rnndescent"` or `"deterministic_cpp"`
#' @return Numeric matrix (`N x n_components`)
#' @export
diffusion_embed <- function(
  X,
  n_components = NULL,
  n_neighbors = 20L,
  metric = "euclidean",
  t_diff = 1.0,
  n_threads = NULL,
  seed = 42L,
  graph_backend = c("rnndescent", "deterministic_cpp")
) {
  graph_backend <- match.arg(graph_backend)
  N <- nrow(X)
  P <- ncol(X)
  n_comp <- if (is.null(n_components)) {
    max(2L, as.integer(ceiling(log2(max(2L, P)))))
  } else {
    max(2L, as.integer(n_components))
  }
  n_comp <- min(n_comp, max(2L, N - 3L))
  th <- if (is.null(n_threads)) {
    if (N < 500L) min(.default_threads(), 4L) else .default_threads()
  } else {
    .default_threads(n_threads)
  }

  k_eff <- max(5L, min(as.integer(n_neighbors), N - 2L))
  use_det <- (graph_backend == "deterministic_cpp") &&
    !inherits(X, "sparseMatrix") &&
    identical(metric, "euclidean") &&
    exists("ensure_manifold_bridge", mode = "function") &&
    isTRUE(ensure_manifold_bridge())

  if (use_det) {
    Xm <- as.matrix(X)
    storage.mode(Xm) <- "double"
    nn_raw <- cpp_deterministic_knn(
      Xm,
      k = as.integer(k_eff),
      seed = as.integer(seed),
      build_search_graph = FALSE,
      n_threads = th
    )
    nn <- list(
      idx = cbind(seq_len(N), nn_raw$idx),
      dist = cbind(rep(0, N), nn_raw$dist)
    )
  } else {
    nn <- rnndescent::nnd_knn(
      X,
      k = as.integer(k_eff + 1L),
      metric = metric,
      n_threads = th,
      verbose = FALSE
    )
  }

  # Self-tuning local bandwidth sigma_i = distance to k_sigma-th neighbor
  k_sig <- min(ncol(nn$dist), max(2L, as.integer(ceiling(k_eff * 0.35)) + 1L))
  sigma <- pmax(1e-8, nn$dist[, k_sig])

  i_idx <- rep(seq_len(N), times = k_eff)
  j_idx <- as.vector(nn$idx[, 2L:(k_eff + 1L), drop = FALSE])
  d_vec <- as.vector(nn$dist[, 2L:(k_eff + 1L), drop = FALSE])
  valid <- (j_idx >= 1L) & (j_idx <= N) & (j_idx != i_idx) & is.finite(d_vec)

  i_v <- i_idx[valid]
  j_v <- j_idx[valid]
  w_v <- exp(-(d_vec[valid]^2) / pmax(1e-12, sigma[i_v] * sigma[j_v]))
  w_v[!is.finite(w_v)] <- 0.0
  w_v <- pmax(1e-6, w_v)

  K_sp <- Matrix::sparseMatrix(i = i_v, j = j_v, x = w_v, dims = c(N, N))
  K_sym <- 0.5 * (K_sp + Matrix::t(K_sp))
  Matrix::diag(K_sym) <- 1.0

  deg <- as.numeric(Matrix::rowSums(K_sym))
  inv_sqrt_d <- 1.0 / sqrt(pmax(1e-12, deg))
  D_inv_half <- Matrix::Diagonal(x = inv_sqrt_d)
  S_norm <- D_inv_half %*% K_sym %*% D_inv_half
  # Lazy symmetric diffusion operator (I + S_norm)/2 is strictly PSD and breaks ARPACK stagnation
  S_lazy <- 0.5 * (Matrix::Diagonal(N) + 0.5 * (S_norm + Matrix::t(S_norm)))
  S_lazy <- methods::as(S_lazy, "CsparseMatrix")

  k_eig <- min(N - 2L, n_comp + 1L)
  eig <- RSpectra::eigs_sym(
    S_lazy,
    k = k_eig,
    which = "LM",
    opts = list(ncv = min(N, max(35L, 6L * k_eig)), maxitr = 5000L, tol = 1e-5)
  )

  # Drop trivial stationary eigenvector (largest eigenvalue ~ 1)
  vals <- pmax(0.0, Re(eig$values[-1L]))
  vecs <- Re(eig$vectors[, -1L, drop = FALSE])
  psi <- sweep(vecs, 1L, inv_sqrt_d, "*")
  psi <- sweep(psi, 2L, vals^t_diff, "*")

  # Preserve lambda_m^{t_diff} weighting ratios exactly; apply a single global
  # RMS scalar normalization for downstream numerical stability
  rms <- sqrt(mean(psi^2))
  if (is.finite(rms) && rms > 1e-12) {
    psi <- psi / rms
  }
  psi
}

cut_embedding_hdbscan <- function(emb, min_pts = 8L, randomize = FALSE) {
  if (!requireNamespace("dbscan", quietly = TRUE)) {
    stop("Package 'dbscan' is required for cutter = 'hdbscan'. Install via install.packages('dbscan').")
  }
  n <- nrow(emb)
  mp_base <- max(4L, min(as.integer(min_pts), as.integer(floor(n / 10L))))
  mp <- if (isTRUE(randomize)) {
    lo <- max(4L, mp_base - 3L)
    hi <- min(20L, mp_base + 4L)
    if (hi < lo) lo else max(4L, min(n - 2L, sample(seq.int(lo, hi), 1L)))
  } else {
    mp_base
  }
  cl <- as.integer(dbscan::hdbscan(emb, minPts = mp)$cluster)
  if (length(unique(cl[cl > 0L])) < 2L && mp > 4L) {
    cl <- as.integer(dbscan::hdbscan(emb, minPts = max(4L, mp %/% 2L))$cluster)
  }
  cl
}

cut_embedding_leiden <- function(emb, k_nn = 15L, resolution = 1.0, randomize = FALSE, n_threads = 4L) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package 'igraph' is required for cutter = 'leiden'. Install via install.packages('igraph').")
  }
  n <- nrow(emb)
  k_eff <- max(5L, min(as.integer(k_nn), n - 2L))
  nn <- rnndescent::nnd_knn(emb, k = as.integer(k_eff + 1L), n_threads = as.integer(n_threads), verbose = FALSE)
  i_idx <- c(seq_len(n), rep(seq_len(n), times = ncol(nn$idx)))
  j_idx <- c(seq_len(n), as.vector(nn$idx))
  B <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1.0, dims = c(n, n))
  B@x[] <- 1.0
  S <- Matrix::tcrossprod(B)
  tril_S <- Matrix::summary(Matrix::tril(S, k = -1L))
  kp <- which(tril_S$x >= 2.0)
  if (length(kp) < n) kp <- which(tril_S$x >= 1.0)
  sh <- tril_S$x[kp]
  w <- sh / (2.0 * (k_eff + 1.0) - sh)

  g <- igraph::make_empty_graph(n = n, directed = FALSE)
  el <- as.vector(rbind(tril_S$i[kp], tril_S$j[kp]))
  g <- igraph::add_edges(g, el, weight = w)
  base_res <- as.numeric(resolution)
  if (length(base_res) != 1L || !is.finite(base_res) || base_res <= 0.0) {
    stop("'resolution' must be a finite positive number.")
  }
  res_val <- if (isTRUE(randomize)) {
    stats::runif(1L, 0.5 * base_res, 1.5 * base_res)
  } else {
    base_res
  }
  as.integer(igraph::cluster_leiden(
    g,
    objective_function = "modularity",
    weights = igraph::E(g)$weight,
    resolution = res_val,
    n_iterations = 5L
  )$membership)
}

#' Create a Multi-Embedder CLARIS Spec (UMAP, PaCMAP, Diffusion, or Hybrid)
#' @param k Target number of clusters (default 10)
#' @param embedder Embedding engine: `"pacmap"`, `"diffusion"`, `"hybrid"`, or `"umap"`
#' @param cutter Stage-1 replicate cutter: `"genie"` (default), `"lumbermark"`,
#'   `"hdbscan"` (density cutter routing noise to zero under MCA missingness
#'   orthogonality; requires `dbscan`), or `"leiden"` (`O(N * k)` SNN
#'   modularity cutter; requires `igraph`).
#' @param consensus_cutter Stage-2 consensus MST cutter: `"auto"` (default: uses
#'   `"lumbermark"` when `cutter == "lumbermark"`, else `"genie"`), `"genie"`,
#'   or `"lumbermark"` (recommended with Stage-1 `"leiden"` or `"hdbscan"` on
#'   sparse scRNA-seq to preserve `< 1%` rare subpopulations).
#' @param gini Genie Gini threshold (default 0.3)
#' @param min_cluster_size Minimum cluster size for lumbermark (default 3)
#' @param min_cluster_factor Minimum cluster factor for lumbermark (default 0.015)
#' @param min_pts Base `minPts` for `cutter = "hdbscan"` (default 8)
#' @param leiden_resolution Base modularity resolution for `cutter = "leiden"` (default 1.0)
#' @param n_neighbors Neighborhood size for embedders (default 15)
#' @param metric Distance metric (default `"euclidean"`)
#' @param randomize Logical; randomize embedder/metric/k per iteration
#' @param recurse Logical; enable frontier-queue recursive UMAP zooming (default `FALSE`)
#' @param estimate_k Logical; estimate K automatically
#' @param min_cluster_frac Minimum cluster fraction of N allowed during SWS
#'   Auto-K selection: `"auto"` (default: `max(0.01, min(0.05, 30 / N))`, i.e.,
#'   `5%` for `N <= 600` tapering smoothly to `1%` for `N >= 3000`), or a
#'   numeric value in `[0, 0.5)`.
#' @param local_scale Local scaling mode (default `"robust_bimodal"`)
#' @param col_subsample Column subsampling fraction (default 0.85)
#' @param mst_M Mutual-reachability order M for MST (default 2)
#' @param verbose Logical; print progress details
#' @return Object of class `c("embedder_spec_v2", ..., "v2_spec")`
#' @export
embedder_spec_v2 <- function(
  k = 10L,
  embedder = c("pacmap", "diffusion", "hybrid", "umap"),
  cutter = c("genie", "lumbermark", "hdbscan", "leiden"),
  consensus_cutter = c("auto", "genie", "lumbermark"),
  gini = 0.3,
  min_cluster_size = 3L,
  min_cluster_factor = 0.015,
  min_pts = 8L,
  leiden_resolution = 1.0,
  n_neighbors = 15L,
  metric = "euclidean",
  randomize = TRUE,
  recurse = FALSE,
  estimate_k = FALSE,
  min_cluster_frac = "auto",
  local_scale = "robust_bimodal",
  col_subsample = 0.85,
  mst_M = 2L,
  verbose = FALSE
) {
  mcf_arg <- validate_min_cluster_frac_arg(min_cluster_frac)
  if (!is.numeric(leiden_resolution) || length(leiden_resolution) != 1L ||
      !is.finite(leiden_resolution) || leiden_resolution <= 0.0) {
    stop("'leiden_resolution' must be a finite positive number.")
  }
  embedder <- match.arg(embedder)
  cutter <- match.arg(cutter)
  consensus_cutter <- match.arg(consensus_cutter)
  if (cutter == "hdbscan" && !requireNamespace("dbscan", quietly = TRUE)) {
    stop("Package 'dbscan' is required for cutter = 'hdbscan'. Install via install.packages('dbscan').")
  }
  if (cutter == "leiden" && !requireNamespace("igraph", quietly = TRUE)) {
    stop("Package 'igraph' is required for cutter = 'leiden'. Install via install.packages('igraph').")
  }
  eff_cons_cutter <- if (consensus_cutter == "auto") {
    if (cutter == "lumbermark") "lumbermark" else "genie"
  } else {
    consensus_cutter
  }
  base_cls <- if (eff_cons_cutter == "lumbermark") "lumbermark_spec_v2" else "clustering_spec_v2"

  structure(
    list(
      k = as.integer(k),
      embedder = embedder,
      cutter = cutter,
      consensus_cutter = eff_cons_cutter,
      gini = gini,
      min_cluster_size = as.integer(min_cluster_size),
      min_cluster_factor = min_cluster_factor,
      min_pts = as.integer(min_pts),
      leiden_resolution = as.numeric(leiden_resolution),
      n_neighbors = as.integer(n_neighbors),
      metric = metric,
      randomize = randomize,
      recurse = isTRUE(recurse),
      estimate_k = estimate_k,
      min_cluster_frac = mcf_arg,
      threshold = 0.025,
      max_splits = max(2L, as.integer(k) + 2L),
      adaptive_neighbors = TRUE,
      local_scale = local_scale,
      col_subsample = col_subsample,
      mst_M = mst_M,
      min_gap_ratio = 1.8,
      verbose = verbose
    ),
    class = c("embedder_spec_v2", base_cls, "v2_spec")
  )
}

#' @export
fit_clusters.embedder_spec_v2 <- function(spec, df, ...) {
  if (isTRUE(spec$recurse)) {
    return(format_cluster_labels_v2(run_frontier_umap_v2(df, spec)))
  }
  col_f <- if (isTRUE(spec$randomize)) spec$col_subsample else 1.0
  dfs <- local_scale_v2(df, mode = spec$local_scale, col_frac = col_f)
  n <- nrow(dfs)
  p <- ncol(dfs)

  nn <- if (isTRUE(spec$adaptive_neighbors)) {
    max(5L, min(spec$n_neighbors, as.integer(round(0.8 * sqrt(n)))))
  } else {
    spec$n_neighbors
  }
  if (isTRUE(spec$randomize)) {
    nn <- max(5L, stats::rpois(1L, nn))
  }
  nn <- max(2L, min(nn, n - 2L))

  is_nonneg <- if (inherits(dfs, "sparseMatrix")) {
    length(dfs@x) == 0L || all(dfs@x >= 0)
  } else {
    all(dfs >= 0, na.rm = TRUE)
  }
  met_pool <- if (is_nonneg) c("euclidean", "manhattan", "cosine", "tsss") else c("euclidean", "manhattan", "cosine")
  met <- if (isTRUE(spec$randomize)) {
    sample(met_pool, 1L)
  } else if (identical(spec$metric, "tsss") && !is_nonneg) {
    "cosine"
  } else {
    spec$metric
  }

  emb_choice <- if (spec$embedder == "hybrid") {
    sample(c("umap", "pacmap", "diffusion"), 1L)
  } else {
    spec$embedder
  }

  n_comp <- max(2L, as.integer(ceiling(log2(max(2L, p)))))
  th <- if (n < 500L) min(.default_threads(), 4L) else .default_threads()

  emb <- if (emb_choice == "pacmap") {
    pacmap_embed(
      dfs,
      n_components = n_comp,
      n_neighbors = min(nn, 15L),
      metric = met,
      n_threads = th
    )
  } else if (emb_choice == "diffusion") {
    diffusion_embed(
      dfs,
      n_components = n_comp,
      n_neighbors = nn,
      metric = met,
      t_diff = if (isTRUE(spec$randomize)) stats::runif(1L, 1.0, 2.0) else 1.0,
      n_threads = th
    )
  } else {
    uwot::umap2(
      dfs,
      n_neighbors = nn,
      metric = met,
      n_threads = th,
      n_sgd_threads = th,
      scale = "none",
      min_dist = if (isTRUE(spec$randomize)) stats::runif(1L, 0, 0.1) else 0.05,
      init_sdev = 1e-4,
      init = "random",
      spread = 0.5,
      approx_pow = FALSE,
      batch = TRUE,
      n_components = n_comp,
      nn_method = "nndescent",
      fast_sgd = FALSE,
      n_epochs = 400L,
      verbose = isTRUE(spec$verbose)
    )
  }

  clus <- if (identical(spec$cutter, "hdbscan")) {
    cut_embedding_hdbscan(
      emb,
      min_pts = if (!is.null(spec$min_pts)) spec$min_pts else 8L,
      randomize = isTRUE(spec$randomize)
    )
  } else if (identical(spec$cutter, "leiden")) {
    cut_embedding_leiden(
      emb,
      k_nn = min(nn, 15L),
      resolution = if (!is.null(spec$leiden_resolution)) spec$leiden_resolution else 1.0,
      randomize = isTRUE(spec$randomize),
      n_threads = th
    )
  } else {
    cluster_embedding(
      spec,
      emb,
      k = spec$k,
      estimate_k = isTRUE(spec$estimate_k),
      randomize = isTRUE(spec$randomize)
    )
  }
  format_cluster_labels_v2(clus)
}

# S3 method fit_clusters.embedder_spec_v2 is registered via roxygen2 @export in NAMESPACE.
