#' Run CLARIS Directly on a Seurat Object
#'
#' Extracts sparse gene expression from a `Seurat` object (zero Python required),
#' optionally performs variance-stabilizing HVG selection via `select_hvg_sparse`,
#' fits `claris()`, writes cluster labels, bootstrap stability, margin,
#' transitional flags, and `top_rival` into `object@meta.data`, and stores full
#' explanations (rules, TreeSHAP, inductive manifold index) in `object@misc`.
#' (`autolabeller_seurat()` is retained as a backward-compatible alias.)
#'
#' @param object A `Seurat` object (`SeuratObject` package required).
#' @param assay Assay name (default `NULL`, uses `SeuratObject::DefaultAssay(object)`).
#' @param layer Layer/slot to extract: `"counts"` (auto-normalized via
#'   `select_hvg_sparse`) or `"data"` (already log-normalized). Default `"counts"`.
#' @param n_hvg Number of highly variable genes when `layer = "counts"` (default `2000L`).
#' @param keep_features Optional character vector of canonical marker genes to
#'   always retain alongside top HVGs.
#' @param k Target number of clusters (default `9L`).
#' @param embedder Embedding engine: `"hybrid"` (default for single-cell), `"umap"`,
#'   `"pacmap"`, or `"diffusion"`.
#' @param cutter Stage-1 cutter: `"lumbermark"` (default), `"genie"`, `"leiden"`, or `"hdbscan"`.
#' @param iter Number of stochastic consensus iterations (default `25L`).
#' @param prefix Column prefix added to `meta.data` (default `"claris_"`).
#' @param ... Additional arguments forwarded to `claris()`.
#' @return The input `Seurat` object annotated with CLARIS metadata and
#'   `object@misc$claris`.
#' @export
claris_seurat <- function(
  object,
  assay = NULL,
  layer = c("counts", "data"),
  n_hvg = 2000L,
  keep_features = NULL,
  k = 9L,
  embedder = c("hybrid", "umap", "pacmap", "diffusion"),
  cutter = c("lumbermark", "genie", "leiden", "hdbscan"),
  iter = 25L,
  prefix = "claris_",
  ...
) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("Package 'SeuratObject' is required for claris_seurat().")
  }
  layer <- match.arg(layer)
  embedder <- match.arg(embedder)
  cutter <- match.arg(cutter)

  if (is.null(assay)) {
    assay <- SeuratObject::DefaultAssay(object)
  }

  mat_gxc <- tryCatch(
    SeuratObject::LayerData(object, assay = assay, layer = layer),
    error = function(e) SeuratObject::GetAssayData(object, assay = assay, slot = layer)
  )
  mat_cxg <- Matrix::t(methods::as(mat_gxc, "CsparseMatrix"))

  X_in <- if (layer == "counts" && ncol(mat_cxg) > n_hvg) {
    select_hvg_sparse(mat_cxg, n_top = as.integer(n_hvg), keep_features = keep_features)
  } else {
    mat_cxg
  }

  fit <- claris(
    X = X_in,
    k = as.integer(k),
    embedder = embedder,
    cutter = cutter,
    iter = as.integer(iter),
    ...
  )

  meta_add <- data.frame(
    cluster = as.factor(fit$clusters),
    row.names = rownames(X_in)
  )
  colnames(meta_add) <- paste0(prefix, "cluster")

  if (!is.null(fit$stability)) {
    meta_add[[paste0(prefix, "stability")]] <- fit$stability$obs$stability
    meta_add[[paste0(prefix, "margin")]] <- fit$stability$obs$margin
    meta_add[[paste0(prefix, "transitional")]] <- fit$stability$obs$is_transitional
    meta_add[[paste0(prefix, "top_rival")]] <- fit$stability$obs$rival_cluster
  }

  object <- SeuratObject::AddMetaData(object, metadata = meta_add)
  object@misc[[sub("_$", "", prefix)]] <- list(
    stability = fit$stability,
    rules = fit$rules,
    shap = fit$shap,
    manifold_index = fit$manifold_index,
    params = fit$params
  )
  object
}

#' @rdname claris_seurat
#' @export
autolabeller_seurat <- function(
  object,
  assay = NULL,
  layer = c("counts", "data"),
  n_hvg = 2000L,
  keep_features = NULL,
  k = 9L,
  embedder = c("hybrid", "umap", "pacmap", "diffusion"),
  cutter = c("lumbermark", "genie", "leiden", "hdbscan"),
  iter = 25L,
  prefix = "autolabeller_",
  ...
) {
  claris_seurat(
    object = object,
    assay = assay,
    layer = layer,
    n_hvg = n_hvg,
    keep_features = keep_features,
    k = k,
    embedder = embedder,
    cutter = cutter,
    iter = iter,
    prefix = prefix,
    ...
  )
}

#' Run CLARIS Directly on a Bioconductor SingleCellExperiment Object
#'
#' Extracts sparse expression from a `SingleCellExperiment` object, runs
#' `claris()`, writes cluster labels and per-cell bootstrap stability
#' diagnostics into `colData(sce)`, and stores induced biomarker rules, TreeSHAP,
#' and the inductive manifold index in `S4Vectors::metadata(sce)$claris`.
#' (`autolabeller_sce()` is retained as a backward-compatible alias.)
#'
#' @param sce A `SingleCellExperiment` object.
#' @param assay_name Assay name in `sce`: `"counts"` (auto-normalized via
#'   `select_hvg_sparse`) or `"logcounts"` (already log-normalized).
#' @param n_hvg Number of highly variable genes when `assay_name = "counts"` (default `2000L`).
#' @param keep_features Optional character vector of canonical marker genes to retain.
#' @param k Target number of clusters (default `9L`).
#' @param embedder Embedding engine: `"hybrid"`, `"umap"`, `"pacmap"`, or `"diffusion"`.
#' @param cutter Stage-1 cutter: `"lumbermark"` (default), `"genie"`, `"leiden"`, or `"hdbscan"`.
#' @param iter Number of stochastic consensus iterations (default `25L`).
#' @param prefix Column prefix added to `colData(sce)` (default `"claris_"`).
#' @param ... Additional arguments forwarded to `claris()`.
#' @return The input `SingleCellExperiment` annotated with CLARIS outputs.
#' @export
claris_sce <- function(
  sce,
  assay_name = c("counts", "logcounts"),
  n_hvg = 2000L,
  keep_features = NULL,
  k = 9L,
  embedder = c("hybrid", "umap", "pacmap", "diffusion"),
  cutter = c("lumbermark", "genie", "leiden", "hdbscan"),
  iter = 25L,
  prefix = "claris_",
  ...
) {
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE) ||
      !requireNamespace("SummarizedExperiment", quietly = TRUE) ||
      !requireNamespace("S4Vectors", quietly = TRUE)) {
    stop("Packages 'SingleCellExperiment', 'SummarizedExperiment', and 'S4Vectors' are required for claris_sce().")
  }
  assay_name <- match.arg(assay_name)
  embedder <- match.arg(embedder)
  cutter <- match.arg(cutter)

  mat_gxc <- SummarizedExperiment::assay(sce, assay_name)
  mat_cxg <- Matrix::t(methods::as(mat_gxc, "CsparseMatrix"))

  X_in <- if (assay_name == "counts" && ncol(mat_cxg) > n_hvg) {
    select_hvg_sparse(mat_cxg, n_top = as.integer(n_hvg), keep_features = keep_features)
  } else {
    mat_cxg
  }

  fit <- claris(
    X = X_in,
    k = as.integer(k),
    embedder = embedder,
    cutter = cutter,
    iter = as.integer(iter),
    ...
  )

  cd <- SummarizedExperiment::colData(sce)
  cd[[paste0(prefix, "cluster")]] <- as.factor(fit$clusters)
  if (!is.null(fit$stability)) {
    cd[[paste0(prefix, "stability")]] <- fit$stability$obs$stability
    cd[[paste0(prefix, "margin")]] <- fit$stability$obs$margin
    cd[[paste0(prefix, "transitional")]] <- fit$stability$obs$is_transitional
    cd[[paste0(prefix, "top_rival")]] <- fit$stability$obs$rival_cluster
  }
  SummarizedExperiment::colData(sce) <- cd

  md <- S4Vectors::metadata(sce)
  md[[sub("_$", "", prefix)]] <- list(
    stability = fit$stability,
    rules = fit$rules,
    shap = fit$shap,
    manifold_index = fit$manifold_index,
    params = fit$params
  )
  S4Vectors::metadata(sce) <- md
  sce
}

#' @rdname claris_sce
#' @export
autolabeller_sce <- function(
  sce,
  assay_name = c("counts", "logcounts"),
  n_hvg = 2000L,
  keep_features = NULL,
  k = 9L,
  embedder = c("hybrid", "umap", "pacmap", "diffusion"),
  cutter = c("lumbermark", "genie", "leiden", "hdbscan"),
  iter = 25L,
  prefix = "autolabeller_",
  ...
) {
  claris_sce(
    sce = sce,
    assay_name = assay_name,
    n_hvg = n_hvg,
    keep_features = keep_features,
    k = k,
    embedder = embedder,
    cutter = cutter,
    iter = iter,
    prefix = prefix,
    ...
  )
}
