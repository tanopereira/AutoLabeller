#' Run CLARIS Directly on a Seurat Object
#'
#' Extracts sparse gene expression from a `Seurat` object (zero Python required),
#' normalizes and selects highly variable genes via `select_hvg_sparse()` when
#' `layer = "counts"`, fits `claris()`, writes cluster labels, bootstrap
#' stability, margin, transitional flags, and `top_rival` into
#' `object@meta.data`, attaches the consensus manifold embedding as a Seurat
#' `DimReduc` (`object[["claris"]]`), and stores the full `claris_fit` object
#' and explanations (rules, TreeSHAP, inductive manifold index) in
#' `object@misc$claris`.
#' (`autolabeller_seurat()` is retained as a backward-compatible alias.)
#'
#' @param object A `Seurat` object (`SeuratObject` package required).
#' @param assay Assay name (default `NULL`, uses `SeuratObject::DefaultAssay(object)`).
#' @param layer Layer/slot to extract: `"counts"` (auto-normalized via
#'   `select_hvg_sparse()`) or `"data"` (already log-normalized). Default `"counts"`.
#' @param n_hvg Maximum number of highly variable genes retained when
#'   `layer = "counts"` (default `2000L`).
#' @param keep_features Optional character vector of canonical marker genes to
#'   always retain alongside top HVGs.
#' @param k Target number of clusters (default `9L`).
#' @param embedder Embedding engine: `"hybrid"` (default for single-cell), `"umap"`,
#'   `"pacmap"`, or `"diffusion"`.
#' @param cutter Stage-1 cutter: `"leiden"` (default for single-cell),
#'   `"lumbermark"`, `"genie"`, or `"hdbscan"`.
#' @param consensus_cutter Stage-2 consensus MST cutter: `"lumbermark"` (default,
#'   preserving `< 1%` rare cell populations), `"genie"`, or `"auto"`.
#' @param iter Number of stochastic consensus iterations (default `25L`).
#' @param prefix Column prefix added to `meta.data` (default `"claris_"`).
#' @param ... Additional arguments forwarded to `claris()`.
#' @return The input `Seurat` object annotated with CLARIS metadata, a
#'   `DimReduc` named `sub("_$", "", prefix)` (default `"claris"`), and
#'   `object@misc$claris` (including `$fit`, `$stability`, `$rules`, `$shap`,
#'   `$manifold_index`, and `$params`).
#' @export
claris_seurat <- function(
  object,
  assay = NULL,
  layer = c("counts", "data"),
  n_hvg = 2000L,
  keep_features = NULL,
  k = 9L,
  embedder = c("hybrid", "umap", "pacmap", "diffusion"),
  cutter = c("leiden", "lumbermark", "genie", "hdbscan"),
  consensus_cutter = c("lumbermark", "genie", "auto"),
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
  consensus_cutter <- match.arg(consensus_cutter)

  if (is.null(assay)) {
    assay <- SeuratObject::DefaultAssay(object)
  }

  assay_obj <- object[[assay]]
  mat_gxc <- if (inherits(assay_obj, "Assay5")) {
    avail_layers <- SeuratObject::Layers(assay_obj)
    if (!layer %in% avail_layers) {
      split_hits <- grep(paste0("^", layer, "\\."), avail_layers, value = TRUE)
      if (length(split_hits) > 0L) {
        stop(
          "Layer '", layer, "' in assay '", assay, "' is split across multiple layers (",
          paste(split_hits, collapse = ", "),
          "); run SeuratObject::JoinLayers(object) before claris_seurat()."
        )
      }
      stop(
        "Layer '", layer, "' not found in assay '", assay,
        "' (available: ", paste(avail_layers, collapse = ", "), ")."
      )
    }
    SeuratObject::LayerData(object, assay = assay, layer = layer)
  } else {
    tryCatch(
      SeuratObject::LayerData(object, assay = assay, layer = layer),
      error = function(e) SeuratObject::GetAssayData(object, assay = assay, slot = layer)
    )
  }

  mat_cxg <- Matrix::t(methods::as(mat_gxc, "CsparseMatrix"))
  if (is.null(rownames(mat_cxg)) && !is.null(colnames(object))) {
    rownames(mat_cxg) <- colnames(object)
  }

  X_in <- if (layer == "counts") {
    select_hvg_sparse(mat_cxg, n_top = as.integer(n_hvg), keep_features = keep_features)
  } else {
    mat_cxg
  }

  fit <- claris(
    X = X_in,
    k = as.integer(k),
    embedder = embedder,
    cutter = cutter,
    consensus_cutter = consensus_cutter,
    iter = as.integer(iter),
    ...
  )

  cell_ids <- rownames(X_in)
  if (is.null(cell_ids)) {
    cell_ids <- colnames(object)
  }

  meta_add <- data.frame(
    cluster = as.factor(fit$clusters),
    row.names = cell_ids,
    stringsAsFactors = FALSE
  )
  colnames(meta_add) <- paste0(prefix, "cluster")

  if (!is.null(fit$stability)) {
    meta_add[[paste0(prefix, "stability")]] <- fit$stability$obs$stability
    meta_add[[paste0(prefix, "margin")]] <- fit$stability$obs$margin
    meta_add[[paste0(prefix, "transitional")]] <- fit$stability$obs$is_transitional
    meta_add[[paste0(prefix, "top_rival")]] <- fit$stability$obs$rival_cluster
  }

  object <- SeuratObject::AddMetaData(object, metadata = meta_add)

  slot_name <- sub("_$", "", prefix)
  if (!nzchar(slot_name)) slot_name <- "claris"

  if (!is.null(fit$consensus$emb)) {
    emb <- as.matrix(fit$consensus$emb)
    storage.mode(emb) <- "double"
    key <- paste0(toupper(gsub("[^A-Za-z0-9]", "", slot_name)), "_")
    rownames(emb) <- cell_ids
    colnames(emb) <- paste0(key, seq_len(ncol(emb)))
    object[[slot_name]] <- SeuratObject::CreateDimReducObject(
      embeddings = emb,
      key = key,
      assay = assay
    )
  }

  object@misc[[slot_name]] <- list(
    fit = fit,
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
  cutter = c("leiden", "lumbermark", "genie", "hdbscan"),
  consensus_cutter = c("lumbermark", "genie", "auto"),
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
    consensus_cutter = consensus_cutter,
    iter = iter,
    prefix = prefix,
    ...
  )
}

#' Run CLARIS Directly on a Bioconductor SingleCellExperiment Object
#'
#' Extracts sparse expression from a `SingleCellExperiment` object, normalizes
#' and selects highly variable genes via `select_hvg_sparse()` when
#' `assay_name = "counts"`, runs `claris()`, writes cluster labels and per-cell
#' bootstrap stability diagnostics into `colData(sce)`, attaches the consensus
#' manifold embedding to `SingleCellExperiment::reducedDim(sce, "CLARIS")`, and
#' stores the full `claris_fit` object, induced biomarker rules, TreeSHAP, and
#' inductive manifold index in `S4Vectors::metadata(sce)$claris`.
#' (`autolabeller_sce()` is retained as a backward-compatible alias.)
#'
#' @param sce A `SingleCellExperiment` object.
#' @param assay_name Assay name in `sce`: `"counts"` (auto-normalized via
#'   `select_hvg_sparse()`) or `"logcounts"` (already log-normalized).
#' @param n_hvg Maximum number of highly variable genes retained when
#'   `assay_name = "counts"` (default `2000L`).
#' @param keep_features Optional character vector of canonical marker genes to retain.
#' @param k Target number of clusters (default `9L`).
#' @param embedder Embedding engine: `"hybrid"`, `"umap"`, `"pacmap"`, or `"diffusion"`.
#' @param cutter Stage-1 cutter: `"leiden"` (default for single-cell),
#'   `"lumbermark"`, `"genie"`, or `"hdbscan"`.
#' @param consensus_cutter Stage-2 consensus MST cutter: `"lumbermark"` (default,
#'   preserving `< 1%` rare cell populations), `"genie"`, or `"auto"`.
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
  cutter = c("leiden", "lumbermark", "genie", "hdbscan"),
  consensus_cutter = c("lumbermark", "genie", "auto"),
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
  consensus_cutter <- match.arg(consensus_cutter)

  mat_gxc <- SummarizedExperiment::assay(sce, assay_name)
  mat_cxg <- Matrix::t(methods::as(mat_gxc, "CsparseMatrix"))
  if (is.null(rownames(mat_cxg)) && !is.null(colnames(sce))) {
    rownames(mat_cxg) <- colnames(sce)
  }

  X_in <- if (assay_name == "counts") {
    select_hvg_sparse(mat_cxg, n_top = as.integer(n_hvg), keep_features = keep_features)
  } else {
    mat_cxg
  }

  fit <- claris(
    X = X_in,
    k = as.integer(k),
    embedder = embedder,
    cutter = cutter,
    consensus_cutter = consensus_cutter,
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

  slot_name <- sub("_$", "", prefix)
  if (!nzchar(slot_name)) slot_name <- "claris"

  if (!is.null(fit$consensus$emb)) {
    emb <- as.matrix(fit$consensus$emb)
    storage.mode(emb) <- "double"
    if (!is.null(colnames(sce))) rownames(emb) <- colnames(sce)
    SingleCellExperiment::reducedDim(sce, toupper(slot_name)) <- emb
  }

  md <- S4Vectors::metadata(sce)
  md[[slot_name]] <- list(
    fit = fit,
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
  cutter = c("leiden", "lumbermark", "genie", "hdbscan"),
  consensus_cutter = c("lumbermark", "genie", "auto"),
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
    consensus_cutter = consensus_cutter,
    iter = iter,
    prefix = prefix,
    ...
  )
}
