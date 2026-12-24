# CLARIS Core: High-Resolution Microstructure & Scalable Consensus Clustering

#' @import magrittr
#' @importFrom dplyr as_tibble tibble arrange desc group_by count across all_of
#' @importFrom uwot umap umap2
#' @importFrom genieclust gclust
#' @importFrom deadwood mst
#' @importFrom lumbermark lumbermark
#' @importFrom FNN get.knn knn.dist knnx.dist
#' @importFrom irlba irlba
#' @importFrom xgboost xgb.DMatrix xgb.cv xgb.train
#' @importFrom parallel detectCores
#' @importFrom stats median IQR sd quantile rpois rnorm runif cutree dist predict
NULL

`%>%` <- magrittr::`%>%`

# --- Module Constants ---

.default_threads <- function(n_threads = NULL) {
  if (!is.null(n_threads)) {
    th <- suppressWarnings(as.integer(n_threads)[1L])
    if (!is.finite(th) || th < 1L) {
      stop("'n_threads' must be NULL or a positive integer.")
    }
    return(th)
  }
  opt <- getOption("claris.n_threads", NULL)
  if (!is.null(opt)) {
    th <- suppressWarnings(as.integer(opt)[1L])
    if (is.finite(th) && th >= 1L) {
      return(th)
    }
  }
  chk <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (nzchar(chk) && tolower(chk) != "false") {
    return(2L)
  }
  cores <- parallel::detectCores()
  if (is.na(cores) || cores < 1L) 1L else as.integer(cores)
}

DEFAULT_SUBSAMPLE_FRAC <- 0.68
DEFAULT_MIN_CLUSTER_FRAC <- 0.05
MIN_AUTO_CLUSTER_FRAC <- 0.01
AUTO_CLUSTER_TARGET_N <- 30.0
MISSING_ENCODING_WEIGHT <- 0.5

validate_min_cluster_frac_arg <- function(min_cluster_frac) {
  if (is.null(min_cluster_frac) ||
      (is.character(min_cluster_frac) && length(min_cluster_frac) == 1L &&
       identical(tolower(min_cluster_frac), "auto"))) {
    return("auto")
  }
  if (!is.numeric(min_cluster_frac) || length(min_cluster_frac) != 1L ||
      !is.finite(min_cluster_frac) || min_cluster_frac < 0.0 || min_cluster_frac >= 0.5) {
    stop("'min_cluster_frac' must be \"auto\", NULL, or a finite number in [0, 0.5).")
  }
  as.numeric(min_cluster_frac)
}

resolve_min_cluster_frac <- function(min_cluster_frac, n) {
  v <- validate_min_cluster_frac_arg(min_cluster_frac)
  if (identical(v, "auto")) {
    n_eff <- max(1.0, as.numeric(n))
    return(max(MIN_AUTO_CLUSTER_FRAC, min(DEFAULT_MIN_CLUSTER_FRAC, AUTO_CLUSTER_TARGET_N / n_eff)))
  }
  v
}
PER_ITER_UMAP_EPOCHS <- 1000L
CONSENSUS_UMAP_EPOCHS <- 500L
CONSENSUS_SPREAD <- 0.3

#' Verify compiled C++17 manifold bridge availability
#' @param cpp_path Ignored in installed package mode (compiled into package shared library)
#' @return Logical TRUE
#' @export
ensure_manifold_bridge <- function(cpp_path = NULL) {
  TRUE
}

# --- Duty 1: Input Sanitization, Encoders & Local Scaling ---

#' Validate and sanitize input data for clustering
#' @param df Matrix or data.frame with at least 3 rows and 1 column
#' @return Sanitized matrix or data.frame
#' @noRd
sanitize_input_data <- function(df) {
  if (is.null(df) || length(dim(df)) != 2L || nrow(df) < 3L || ncol(df) < 1L) {
    stop("Input 'df' must be a 2D matrix or data.frame with at least 3 rows and 1 column.")
  }

  if (inherits(df, "sparseMatrix")) {
    sp <- methods::as(df, "CsparseMatrix")
    if (is.null(colnames(sp))) {
      colnames(sp) <- paste0("V", seq_len(ncol(sp)))
    }
    if (length(sp@x) > 0L) {
      bad <- !is.finite(sp@x)
      if (any(bad)) {
        warning("Input sparse matrix contains non-finite values (NA/NaN/Inf); replacing with 0.")
        sp@x[bad] <- 0
      }
    }
    return(sp)
  }

  if (is.matrix(df) && is.numeric(df)) {
    if (all(is.finite(df))) {
      return(df)
    }
    warning("Input data contains non-finite values (NA/NaN/Inf); imputing column medians.")
    if (is.integer(df)) {
      storage.mode(df) <- "double"
    }
    for (j in seq_len(ncol(df))) {
      col_j <- df[, j]
      bad <- !is.finite(col_j)
      if (any(bad)) {
        good <- col_j[!bad]
        df[bad, j] <- if (length(good) > 0L) stats::median(good) else 0
      }
    }
    return(df)
  }

  if (!is.data.frame(df)) {
    df <- as.data.frame(df, stringsAsFactors = TRUE)
  }

  warned <- FALSE
  for (j in seq_len(ncol(df))) {
    col_j <- df[[j]]
    if (is.numeric(col_j)) {
      bad <- !is.finite(col_j)
      if (any(bad)) {
        if (!warned) {
          warning("Input data contains non-finite values (NA/NaN/Inf); imputing column medians.")
          warned <- TRUE
        }
        good <- col_j[!bad]
        col_j[bad] <- if (length(good) > 0L) stats::median(good) else 0
        df[[j]] <- col_j
      }
    } else if (is.character(col_j)) {
      df[[j]] <- as.factor(col_j)
    }
  }

  df
}

#' Vectorized column-scoped one-hot encoder for categorical matrices
#' @noRd
encode_ensemble_matrix <- function(
  X,
  missing_val = NULL,
  exclude_levels = character(0),
  drop_constant = TRUE
) {
  X <- as.matrix(X)
  storage.mode(X) <- "character"
  n <- nrow(X)
  p <- ncol(X)
  if (is.null(colnames(X))) {
    colnames(X) <- paste0("V", seq_len(p))
  }
  cn <- colnames(X)

  levels_list <- vector("list", p)
  n_cols_per <- integer(p)

  for (j in seq_len(p)) {
    col_j <- X[, j]
    u <- sort(unique(col_j[!is.na(col_j)]))
    if (drop_constant && length(u) < 2L) {
      next
    }
    if (length(exclude_levels) > 0L) {
      u <- setdiff(u, exclude_levels)
    }
    if (length(u) > 0L) {
      levels_list[[j]] <- u
      n_cols_per[j] <- length(u)
    }
  }

  total_cols <- sum(n_cols_per)
  if (total_cols == 0L) {
    if (length(exclude_levels) == 0L) {
      return(matrix(
        1,
        nrow = n,
        ncol = 1L,
        dimnames = list(NULL, paste0(cn[1L], "_lev_x_const"))
      ))
    }
    return(matrix(0, nrow = n, ncol = 0L))
  }

  out <- matrix(0, nrow = n, ncol = total_cols)
  out_names <- character(total_cols)
  offset <- 0L
  row_idx <- seq_len(n)

  for (j in seq_len(p)) {
    u <- levels_list[[j]]
    if (is.null(u)) {
      next
    }
    k <- length(u)
    col_j <- X[, j]
    m_idx <- match(col_j, u)
    valid <- !is.na(m_idx)
    if (all(valid)) {
      out[(offset + m_idx - 1L) * n + row_idx] <- 1
    } else if (any(valid)) {
      out[(offset + m_idx[valid] - 1L) * n + row_idx[valid]] <- 1
    }

    out_names[(offset + 1L):(offset + k)] <- paste0(cn[j], "_lev_x_", u)
    if (!is.null(missing_val)) {
      miss_pos <- which(grepl("missing", u, fixed = TRUE))
      if (length(miss_pos) > 0L) {
        out[, offset + miss_pos] <- missing_val
      }
    }
    offset <- offset + k
  }

  colnames(out) <- out_names
  out
}

#' Convert a matrix, sparseMatrix, or mixed data.frame into a clean numeric (or sparse) matrix
#' @noRd
to_numeric_matrix <- function(df) {
  if (inherits(df, "sparseMatrix")) {
    sp <- methods::as(df, "CsparseMatrix")
    if (is.null(colnames(sp))) {
      colnames(sp) <- paste0("V", seq_len(ncol(sp)))
    }
    return(sp)
  }

  if (is.matrix(df) && is.numeric(df)) {
    mat <- df
    if (is.null(colnames(mat))) {
      colnames(mat) <- paste0("V", seq_len(ncol(mat)))
    }
    return(mat)
  }

  df_work <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df_work)
  p <- ncol(df_work)
  cn <- colnames(df_work)
  if (is.null(cn)) {
    cn <- paste0("V", seq_len(p))
  }

  blocks <- vector("list", p)
  block_idx <- 0L
  for (j in seq_len(p)) {
    col_j <- df_work[[j]]
    if (is.numeric(col_j) || is.logical(col_j)) {
      block_idx <- block_idx + 1L
      mat_j <- matrix(as.double(col_j), nrow = n, ncol = 1L)
      colnames(mat_j) <- cn[j]
      blocks[[block_idx]] <- mat_j
    } else {
      mat_j <- matrix(as.character(col_j), nrow = n, ncol = 1L, dimnames = list(NULL, cn[j]))
      u <- sort(unique(mat_j[!is.na(mat_j[, 1L]), 1L]))
      if (length(u) >= 2L) {
        block_idx <- block_idx + 1L
        blocks[[block_idx]] <- encode_ensemble_matrix(mat_j, missing_val = NULL, drop_constant = TRUE)
      }
    }
  }

  if (block_idx == 0L) {
    return(matrix(0, nrow = n, ncol = 1L, dimnames = list(NULL, ".const")))
  }
  do.call(cbind, blocks[seq_len(block_idx)])
}

#' Multiple Correspondence Analysis (chi-square) encoder for ensemble tables
#'
#' Unsampled ("missing") and "Noise" entries are encoded as 0 across all columns
#' of an iteration, eliminating missingness attraction while weighting rare
#' micro-clusters by ~1/sqrt(p_c) and preserving O(N * iter * c) scaling.
#' @param X Character matrix or data.frame of ensemble labels
#' @param reg Small denominator stabilizer added to p_c inside sqrt(p_c + reg)
#' @return Numeric MCA matrix
#' @export
encode_ensemble_mca <- function(X, reg = 0.01) {
  X <- as.matrix(X)
  storage.mode(X) <- "character"
  n <- nrow(X)
  p <- ncol(X)
  if (is.null(colnames(X))) {
    colnames(X) <- paste0("V", seq_len(p))
  }
  cn <- colnames(X)

  blocks <- vector("list", p)
  nb <- 0L
  for (j in seq_len(p)) {
    col_j <- X[, j]
    obs <- !is.na(col_j) & col_j != "missing" & col_j != "Noise"
    n_obs <- sum(obs)
    if (n_obs < 2L) {
      next
    }
    u <- sort(unique(col_j[obs]))
    if (length(u) < 2L) {
      next
    }

    mat_j <- matrix(0, nrow = n, ncol = length(u))
    for (k_i in seq_along(u)) {
      in_c <- obs & (col_j == u[k_i])
      p_c <- sum(in_c) / n_obs
      w_den <- sqrt(p_c + reg)
      mat_j[obs, k_i] <- -p_c / w_den
      mat_j[in_c, k_i] <- (1.0 - p_c) / w_den
    }
    colnames(mat_j) <- paste0(cn[j], "_mca_", u)
    nb <- nb + 1L
    blocks[[nb]] <- mat_j
  }

  if (nb == 0L) {
    return(matrix(0, nrow = n, ncol = 1L, dimnames = list(NULL, paste0(cn[1L], "_mca_empty"))))
  }
  do.call(cbind, blocks[seq_len(nb)])
}

#' Smooth 3-step skew-aware z_soft column standardization
#'
#' Three-step skew-aware column scaling:
#' (1) heavy-tail detection (sd / IQR_s > 3.5 -> robust scale + median center),
#' (2) signed-log warp for skewed continuous columns (|skew| > 1.5, n_unique > 16),
#' (3) algebraic soft-clip z1 / sqrt(1 + (z1 / bound)^2) preserving strict monotonicity.
#' @param x Numeric vector
#' @param bound Soft-clip asymptote (default 8.0)
#' @param spec Optional fitted column parameters for test-time projection
#' @return List with scaled vector `z` and reusable `spec`
#' @export
scale_z_soft_col <- function(x, bound = 8.0, spec = NULL) {
  x_num <- as.numeric(x)
  fin <- is.finite(x_num)

  if (is.null(spec)) {
    good <- x_num[fin]
    if (length(good) < 2L) {
      return(list(
        z = rep(0, length(x_num)),
        spec = list(center = 0, scale = 1, use_log = FALSE, mu_w = 0, sd_w = 1, bound = bound)
      ))
    }
    mu <- mean(good)
    sd_val <- stats::sd(good)
    if (!is.finite(sd_val) || sd_val <= 1e-8) {
      return(list(
        z = rep(0, length(x_num)),
        spec = list(center = mu, scale = 1, use_log = FALSE, mu_w = 0, sd_w = 1, bound = bound)
      ))
    }
    qs <- stats::quantile(good, probs = c(0.25, 0.50, 0.75), names = FALSE)
    iqr_s <- (qs[3L] - qs[1L]) / 1.34898
    med <- qs[2L]

    center <- mu
    scale_v <- sd_val
    if (is.finite(iqr_s) && iqr_s > 1e-8 && (sd_val / iqr_s) > 3.5) {
      scale_v <- max(iqr_s, 0.15 * sd_val)
      if (abs(mu - med) > 1.5 * iqr_s) {
        center <- med
      }
    }

    z0_good <- (good - center) / scale_v
    n_u <- length(unique(good))
    z0_sd <- stats::sd(z0_good)
    skew1 <- if (is.finite(z0_sd) && z0_sd > 1e-8) {
      mean(((z0_good - mean(z0_good)) / z0_sd)^3)
    } else {
      0
    }
    use_log <- (n_u > 16L) && is.finite(skew1) && (abs(skew1) > 1.5)
    mu_w <- 0
    sd_w <- 1
    if (use_log) {
      w_good <- sign(z0_good) * log1p(abs(z0_good))
      mu_w <- mean(w_good)
      sd_w <- stats::sd(w_good)
      if (!is.finite(sd_w) || sd_w <= 1e-8) {
        use_log <- FALSE
        mu_w <- 0
        sd_w <- 1
      }
    }
    spec <- list(center = center, scale = scale_v, use_log = use_log, mu_w = mu_w, sd_w = sd_w, bound = bound)
  }

  z_out <- numeric(length(x_num))
  if (any(fin)) {
    z0 <- (x_num[fin] - spec$center) / max(1e-8, spec$scale)
    z1 <- if (isTRUE(spec$use_log)) {
      (sign(z0) * log1p(abs(z0)) - spec$mu_w) / max(1e-8, spec$sd_w)
    } else {
      z0
    }
    b <- spec$bound
    z_out[fin] <- z1 / sqrt(1.0 + (z1 / b)^2)
  }
  list(z = z_out, spec = spec)
}

#' Extract a reusable mixed-type ManifoldSpace (z_soft continuous + miss_ind + nominal Hamming)
#'
#' Encodes continuous columns with smooth skew-aware z_soft scaling, appends explicit
#' binary missingness indicators for informative NA columns, and encodes factor/character
#' columns into reliability-weighted nominal slots for C++ ManifoldSpace distances.
#' @param df Input data.frame, matrix, or sparseMatrix
#' @param scale_mode "z_soft" or "robust"
#' @param add_missing_indicators Logical; add explicit NA indicator columns when NA rate is in `[0.01, 0.95]`
#' @param max_sparse_dim SVD rank when projecting wide/sparse matrices (default 50)
#' @param ref_spec Optional fitted schema returned by a prior call (for inductive test-time encoding)
#' @return List with `X`, `nom_slots`, `nom_rho`, `nu_nom`, and `spec`
#' @export
extract_mixed_manifold_space <- function(
  df,
  scale_mode = c("z_soft", "robust"),
  add_missing_indicators = TRUE,
  max_sparse_dim = 50L,
  ref_spec = NULL
) {
  scale_mode <- match.arg(scale_mode)

  # Sparse or very wide numeric matrix -> compact SVD projection
  if (inherits(df, "sparseMatrix") || (is.matrix(df) && is.numeric(df) && ncol(df) > 256L)) {
    mat <- if (inherits(df, "sparseMatrix")) methods::as(df, "CsparseMatrix") else df
    if (is.null(ref_spec)) {
      n <- nrow(mat)
      p <- ncol(mat)
      k_svd <- min(as.integer(max_sparse_dim), n - 1L, p)
      if (inherits(mat, "sparseMatrix")) {
        mu <- as.numeric(Matrix::colMeans(mat))
        if (k_svd < 0.4 * min(n, p)) {
          sv <- irlba::irlba(mat, nv = k_svd, nu = k_svd, center = mu)
          coords <- sweep(sv$u, 2L, sv$d, "*")
          v_rot <- sv$v
        } else {
          dm <- as.matrix(mat)
          dm <- sweep(dm, 2L, mu, "-")
          sv <- svd(dm, nu = k_svd, nv = k_svd)
          coords <- sweep(sv$u, 2L, sv$d[seq_len(k_svd)], "*")
          v_rot <- sv$v
        }
      } else {
        mu <- colMeans(mat, na.rm = TRUE)
        mu[!is.finite(mu)] <- 0
        dm <- sweep(mat, 2L, mu, "-")
        dm[!is.finite(dm)] <- 0
        if (k_svd < 0.4 * min(n, p)) {
          sv <- irlba::irlba(dm, nv = k_svd, nu = k_svd)
          coords <- sweep(sv$u, 2L, sv$d, "*")
          v_rot <- sv$v
        } else {
          sv <- svd(dm, nu = k_svd, nv = k_svd)
          coords <- sweep(sv$u, 2L, sv$d[seq_len(k_svd)], "*")
          v_rot <- sv$v
        }
      }
      colnames(coords) <- paste0("PC", seq_len(ncol(coords)))
      spec <- list(kind = "svd", col_names = colnames(mat), center = mu, rotation = v_rot)
      return(list(X = coords, nom_slots = NULL, nom_rho = NULL, nu_nom = NULL, spec = spec))
    } else {
      if (!is.null(ref_spec$col_names) && !is.null(colnames(mat))) {
        idx_m <- match(ref_spec$col_names, colnames(mat))
        if (anyNA(idx_m)) stop("Missing required columns in newdata for inductive manifold projection.")
        mat <- mat[, idx_m, drop = FALSE]
      }
      if (inherits(mat, "sparseMatrix")) {
        proj <- as.matrix(mat %*% ref_spec$rotation)
        shift <- as.numeric(crossprod(ref_spec$center, ref_spec$rotation))
        coords <- sweep(proj, 2L, shift, "-")
      } else {
        dm <- sweep(mat, 2L, ref_spec$center, "-")
        dm[!is.finite(dm)] <- 0
        coords <- dm %*% ref_spec$rotation
      }
      colnames(coords) <- paste0("PC", seq_len(ncol(coords)))
      return(list(X = coords, nom_slots = NULL, nom_rho = NULL, nu_nom = NULL, spec = ref_spec))
    }
  }

  df_work <- if (is.data.frame(df)) df else as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df_work)
  if (is.null(colnames(df_work))) colnames(df_work) <- paste0("V", seq_len(ncol(df_work)))

  if (is.null(ref_spec)) {
    cont_cols <- list()
    cont_specs <- list()
    cont_names <- character(0)
    miss_cols <- list()
    miss_names <- character(0)
    nom_slots_list <- list()
    nom_rho_list <- list()
    nom_specs <- list()
    nom_names <- character(0)

    for (nm in colnames(df_work)) {
      v <- df_work[[nm]]
      if (is.numeric(v) || is.logical(v)) {
        v_num <- as.numeric(v)
        na_mask <- !is.finite(v_num)
        na_rate <- mean(na_mask)
        if (isTRUE(add_missing_indicators) && na_rate >= 0.01 && na_rate <= 0.95) {
          miss_cols[[length(miss_cols) + 1L]] <- as.numeric(na_mask)
          miss_names <- c(miss_names, nm)
        }
        if (scale_mode == "z_soft") {
          sc <- scale_z_soft_col(v_num)
          cont_cols[[length(cont_cols) + 1L]] <- sc$z
          cont_specs[[nm]] <- sc$spec
        } else {
          good <- v_num[!na_mask]
          med <- if (length(good) > 0L) stats::median(good) else 0
          iqr_v <- if (length(good) > 1L) stats::IQR(good) / 1.34898 else 1
          sd_v <- if (length(good) > 1L) stats::sd(good) else 1
          s_use <- if (is.finite(iqr_v) && iqr_v > 1e-8) iqr_v else if (is.finite(sd_v) && sd_v > 1e-8) sd_v else 1
          z_v <- ifelse(na_mask, 0, pmax(-6, pmin(6, (v_num - med) / s_use)))
          cont_cols[[length(cont_cols) + 1L]] <- z_v
          cont_specs[[nm]] <- list(center = med, scale = s_use, use_log = FALSE, mu_w = 0, sd_w = 1, bound = 6.0, hard = TRUE)
        }
        cont_names <- c(cont_names, nm)
      } else {
        ch <- as.character(v)
        na_mask <- is.na(ch) | !nzchar(ch)
        good <- ch[!na_mask]
        lvls <- sort(unique(good))
        if (length(lvls) >= 2L) {
          tab <- tabulate(match(good, lvls), nbins = length(lvls))
          rho_tbl <- sqrt(tab / (tab + 5.0))
          slot_idx <- match(ch, lvls)
          slots <- ifelse(is.na(slot_idx), -1L, slot_idx - 1L)
          rhos <- ifelse(is.na(slot_idx), 0.0, rho_tbl[slot_idx])
          nom_slots_list[[length(nom_slots_list) + 1L]] <- as.integer(slots)
          nom_rho_list[[length(nom_rho_list) + 1L]] <- as.numeric(rhos)
          nom_specs[[nm]] <- list(levels = lvls, rho_tbl = rho_tbl)
          nom_names <- c(nom_names, nm)
        }
      }
    }

    X_blocks <- list()
    if (length(cont_cols) > 0L) {
      M_cont <- do.call(cbind, cont_cols)
      colnames(M_cont) <- cont_names
      X_blocks[[length(X_blocks) + 1L]] <- M_cont
    }
    if (length(miss_cols) > 0L) {
      M_miss <- do.call(cbind, miss_cols)
      colnames(M_miss) <- paste0(miss_names, "_is_na")
      X_blocks[[length(X_blocks) + 1L]] <- M_miss
    }
    X_out <- if (length(X_blocks) > 0L) do.call(cbind, X_blocks) else matrix(0, nrow = n, ncol = 1L)
    storage.mode(X_out) <- "double"

    nom_slots <- if (length(nom_slots_list) > 0L) {
      m <- do.call(cbind, nom_slots_list); storage.mode(m) <- "integer"; colnames(m) <- nom_names; m
    } else NULL
    nom_rho <- if (length(nom_rho_list) > 0L) {
      m <- do.call(cbind, nom_rho_list); storage.mode(m) <- "double"; colnames(m) <- nom_names; m
    } else NULL
    nu_nom <- if (length(nom_names) > 0L) rep(2.0, length(nom_names)) else NULL

    spec <- list(
      kind = "mixed",
      scale_mode = scale_mode,
      cont_names = cont_names,
      cont_specs = cont_specs,
      miss_names = miss_names,
      nom_names = nom_names,
      nom_specs = nom_specs,
      nu_nom = nu_nom
    )
    return(list(X = X_out, nom_slots = nom_slots, nom_rho = nom_rho, nu_nom = nu_nom, spec = spec))
  }

  # Inductive projection using ref_spec
  X_blocks <- list()
  if (length(ref_spec$cont_names) > 0L) {
    c_list <- lapply(ref_spec$cont_names, function(nm) {
      v <- if (nm %in% colnames(df_work)) as.numeric(df_work[[nm]]) else rep(NA_real_, n)
      sp <- ref_spec$cont_specs[[nm]]
      if (isTRUE(sp$hard)) {
        na_m <- !is.finite(v)
        ifelse(na_m, 0, pmax(-6, pmin(6, (v - sp$center) / max(1e-8, sp$scale))))
      } else {
        scale_z_soft_col(v, spec = sp)$z
      }
    })
    M_cont <- do.call(cbind, c_list)
    colnames(M_cont) <- ref_spec$cont_names
    X_blocks[[length(X_blocks) + 1L]] <- M_cont
  }
  if (length(ref_spec$miss_names) > 0L) {
    m_list <- lapply(ref_spec$miss_names, function(nm) {
      v <- if (nm %in% colnames(df_work)) as.numeric(df_work[[nm]]) else rep(NA_real_, n)
      as.numeric(!is.finite(v))
    })
    M_miss <- do.call(cbind, m_list)
    colnames(M_miss) <- paste0(ref_spec$miss_names, "_is_na")
    X_blocks[[length(X_blocks) + 1L]] <- M_miss
  }
  X_out <- if (length(X_blocks) > 0L) do.call(cbind, X_blocks) else matrix(0, nrow = n, ncol = 1L)
  storage.mode(X_out) <- "double"

  nom_slots <- NULL
  nom_rho <- NULL
  if (length(ref_spec$nom_names) > 0L) {
    ns_list <- vector("list", length(ref_spec$nom_names))
    nr_list <- vector("list", length(ref_spec$nom_names))
    for (k in seq_along(ref_spec$nom_names)) {
      nm <- ref_spec$nom_names[k]
      ns <- ref_spec$nom_specs[[nm]]
      ch <- if (nm %in% colnames(df_work)) as.character(df_work[[nm]]) else rep(NA_character_, n)
      idx_m <- match(ch, ns$levels)
      ns_list[[k]] <- as.integer(ifelse(is.na(idx_m), -1L, idx_m - 1L))
      nr_list[[k]] <- as.numeric(ifelse(is.na(idx_m), 0.0, ns$rho_tbl[idx_m]))
    }
    nom_slots <- do.call(cbind, ns_list); storage.mode(nom_slots) <- "integer"; colnames(nom_slots) <- ref_spec$nom_names
    nom_rho <- do.call(cbind, nr_list); storage.mode(nom_rho) <- "double"; colnames(nom_rho) <- ref_spec$nom_names
  }

  list(X = X_out, nom_slots = nom_slots, nom_rho = nom_rho, nu_nom = ref_spec$nu_nom, spec = ref_spec)
}

#' Local robust feature scaling and Sarle bimodality weighting for zoom-level UMAP
#'
#' Re-centers and robust-scales inside each child subset so macro variance from
#' parent splits cancels out, and upweights multimodal/skewed local axes over
#' symmetric or heavy-tailed noise via Sarle's bimodality coefficient.
#' @param df_sub Subset matrix or data.frame
#' @param mode Scaling mode: "robust_bimodal", "z_soft", "z_soft_bimodal", "robust", or "none"
#' @param col_frac Fraction of columns to retain (random subspace diversity)
#' @return Scaled numeric matrix
#' @export
local_scale_v2 <- function(
  df_sub,
  mode = c("robust_bimodal", "z_soft", "z_soft_bimodal", "robust", "none"),
  col_frac = 1.0
) {
  mode <- match.arg(mode)
  mat <- to_numeric_matrix(df_sub)
  n <- nrow(mat)
  p <- ncol(mat)

  if (col_frac < 1.0 && p >= 5L) {
    cols <- sort(sample(p, max(3L, as.integer(ceiling(p * col_frac)))))
    mat <- mat[, cols, drop = FALSE]
  }

  if (inherits(mat, "sparseMatrix")) {
    nz_cols <- which(Matrix::colSums(mat != 0) > 0L)
    if (length(nz_cols) > 0L && length(nz_cols) < ncol(mat)) {
      mat <- mat[, nz_cols, drop = FALSE]
    }
    return(mat)
  }

  if (mode == "none") {
    return(mat)
  }

  mat_stat <- if (n > 10000L) mat[as.integer(seq(1L, n, length.out = 10000L)), , drop = FALSE] else mat
  med <- apply(mat_stat, 2L, stats::median, na.rm = TRUE)
  iqr <- apply(mat_stat, 2L, stats::IQR, na.rm = TRUE)
  sds <- apply(mat_stat, 2L, stats::sd, na.rm = TRUE)
  keep <- is.finite(sds) & (sds > 1e-8)
  if (!any(keep)) {
    keep <- rep(TRUE, ncol(mat))
  }

  mat_k <- mat[, keep, drop = FALSE]
  stat_k <- mat_stat[, keep, drop = FALSE]
  med_k <- ifelse(is.finite(med[keep]), med[keep], 0)
  iqr_k <- iqr[keep]
  sds_k <- sds[keep]

  zero_iqr_frac <- mean(!is.finite(iqr_k) | iqr_k <= 1e-8)
  col_span <- apply(stat_k, 2L, max, na.rm = TRUE) - apply(stat_k, 2L, min, na.rm = TRUE)
  pos_span <- col_span[is.finite(col_span) & col_span > 1e-8]
  is_homogeneous_sparse <- (ncol(mat_k) >= 20L) &&
    (zero_iqr_frac >= 0.35) &&
    (length(pos_span) > 0L) &&
    ((max(pos_span) / stats::median(pos_span)) <= 10.0)

  if (is_homogeneous_sparse) {
    pos_iqr <- iqr_k[is.finite(iqr_k) & iqr_k > 1e-8]
    global_sc <- if (length(pos_iqr) > 0L) {
      stats::median(pos_iqr) / 1.349
    } else {
      stats::median(sds_k[is.finite(sds_k) & sds_k > 1e-8])
    }
    if (!is.finite(global_sc) || global_sc <= 1e-8) {
      global_sc <- 1.0
    }
    Z <- sweep(mat_k, 2L, med_k, "-") / global_sc
    Z[!is.finite(Z)] <- 0
    return(Z)
  }

  if (mode %in% c("z_soft", "z_soft_bimodal")) {
    Z <- matrix(0, nrow = nrow(mat_k), ncol = ncol(mat_k))
    colnames(Z) <- colnames(mat_k)
    for (j in seq_len(ncol(mat_k))) {
      Z[, j] <- scale_z_soft_col(mat_k[, j], bound = 8.0)$z
    }
  } else {
    sc_k <- ifelse(
      is.finite(iqr_k) & iqr_k > 1e-8,
      iqr_k / 1.349,
      ifelse(is.finite(sds_k) & sds_k > 1e-8, sds_k, 1.0)
    )
    Z <- sweep(sweep(mat_k, 2L, med_k, "-"), 2L, sc_k, "/")
    Z[!is.finite(Z)] <- 0
    Z[Z > 6] <- 6
    Z[Z < -6] <- -6
  }

  if (mode %in% c("robust_bimodal", "z_soft_bimodal") && n >= 12L && ncol(Z) >= 2L) {
    Z_stat <- if (nrow(Z) > 10000L) Z[as.integer(seq(1L, nrow(Z), length.out = 10000L)), , drop = FALSE] else Z
    z_mean <- colMeans(Z_stat)
    Zc <- sweep(Z_stat, 2L, z_mean, "-")
    z_sd <- sqrt(colMeans(Zc^2))
    z_sd[!is.finite(z_sd) | z_sd < 1e-8] <- 1.0
    Zs <- sweep(Zc, 2L, z_sd, "/")
    # Clamp extreme outliers before moment estimation
    Zs[Zs > 6] <- 6
    Zs[Zs < -6] <- -6

    skew2 <- colMeans(Zs^3)^2
    kurt <- pmax(1.2, colMeans(Zs^4))
    bc <- (skew2 + 1.0) / kurt
    w <- pmax(0.15, bc)^2
    w_mean <- mean(w)
    if (is.finite(w_mean) && w_mean > 0) {
      w <- w / w_mean
      Z <- sweep(Z, 2L, w, "*")
    }
  }

  Z
}

# --- Duty 2: Mutual-Reachability MST, V2 Specs & S3 Methods ---

#' Build a Euclidean or Mutual-Reachability MST using deadwood::mst
#' @noRd
build_mreach_mst <- function(emb, mst_M = NULL) {
  mat <- as.matrix(emb)
  n <- nrow(mat)
  m_val <- if (is.null(mst_M)) {
    min(5L, max(2L, as.integer(round(log2(max(4L, n))))))
  } else {
    max(1L, min(as.integer(mst_M), n - 1L))
  }
  deadwood::mst(mat, distance = "l2", M = m_val)
}

fast_cutree_v2 <- function(hc, k) {
  if (!is.null(hc$merge) && is.matrix(hc$merge)) {
    return(cpp_fast_cutree(hc$merge, as.integer(k)))
  }
  as.integer(stats::cutree(hc, k = as.integer(k)))
}

min_cluster_count_v2 <- function(clus) {
  pos <- clus[clus > 0L]
  counts <- if (length(pos) > 0L) tabulate(pos) else integer(0)
  counts <- counts[counts > 0L]
  n_zero <- sum(clus == 0L)
  if (n_zero > 0L) {
    counts <- c(counts, n_zero)
  }
  if (length(counts) == 0L) 0L else min(counts)
}

#' Safely cut an MST with lumbermark, falling back on infeasible constraints
#' @noRd
cut_mst_lumbermark <- function(tree_or_emb, n, k, min_cluster_size = 3L, min_cluster_factor = 0.015) {
  k_curr <- max(1L, min(as.integer(k), n - 1L))
  if (k_curr <= 1L) {
    return(rep(1L, n))
  }
  min_sz <- max(1L, min(as.integer(min_cluster_size), as.integer(floor(n / (k_curr + 1L)))))

  res <- tryCatch(
    as.vector(lumbermark::lumbermark(
      tree_or_emb,
      k = k_curr,
      min_cluster_size = min_sz,
      min_cluster_factor = min_cluster_factor
    )),
    error = function(e) NULL
  )
  if (!is.null(res) && length(res) == n) {
    return(as.integer(res))
  }

  res_relaxed <- tryCatch(
    as.vector(lumbermark::lumbermark(
      tree_or_emb,
      k = k_curr,
      min_cluster_size = 1L,
      min_cluster_factor = 0.005
    )),
    error = function(e) NULL
  )
  if (!is.null(res_relaxed) && length(res_relaxed) == n) {
    return(as.integer(res_relaxed))
  }

  tree_use <- if (inherits(tree_or_emb, "mst")) {
    tree_or_emb
  } else {
    build_mreach_mst(tree_or_emb, mst_M = 2L)
  }
  fast_cutree_v2(genieclust::gclust(tree_use, gini = 0.3), k = k_curr)
}

#' Create a V2 Genie+ clustering specification (Mutual-Reachability MST + Frontier UMAP)
#' @param k Target number of clusters (default 10)
#' @param gini Genie Gini threshold in (0, 1] (default 0.3)
#' @param n_neighbors Neighborhood size for UMAP (default 20)
#' @param metric Distance metric for UMAP (default "euclidean")
#' @param randomize Logical; randomize per-iteration metric/k/gini for ensemble diversity
#' @param recurse Logical; enable frontier-queue recursive UMAP zooming (default FALSE)
#' @param estimate_k Logical; estimate cluster count automatically
#' @param threshold Minimum fraction of total N required to attempt a recursive split
#' @param max_splits Maximum recursive zoom splits per iteration
#' @param adaptive_neighbors Logical; shrink neighborhood size inside recursive zoom children
#' @param local_scale Local scaling mode ("robust_bimodal", "z_soft", "z_soft_bimodal", "robust", "none")
#' @param col_subsample Column subsampling fraction per iteration (default 0.85)
#' @param mst_M Mutual-reachability order M for deadwood::mst (NULL = adaptive)
#' @param min_gap_ratio Minimum cross-boundary gap ratio to accept recursive split
#' @param min_cluster_size Minimum allowed child cluster size
#' @param min_cluster_frac Minimum cluster fraction of N allowed during Auto-K
#'   selection: `"auto"` (default: `max(0.01, min(0.05, 30 / N))`, i.e., `5%`
#'   for `N <= 600` tapering smoothly to `1%` for `N >= 3000`), or a numeric
#'   value in `[0, 0.5)`.
#' @param verbose Logical; print progress details
#' @return Object of class `c("clustering_spec_v2", "v2_spec")`
#' @export
clustering_spec_v2 <- function(
  k = 10,
  gini = 0.3,
  n_neighbors = 20,
  metric = "euclidean",
  randomize = TRUE,
  recurse = FALSE,
  estimate_k = FALSE,
  threshold = 0.025,
  max_splits = NULL,
  adaptive_neighbors = TRUE,
  local_scale = "robust_bimodal",
  col_subsample = 0.85,
  mst_M = NULL,
  min_gap_ratio = 1.8,
  min_cluster_size = 3L,
  min_cluster_frac = "auto",
  verbose = FALSE
) {
  mcf_arg <- validate_min_cluster_frac_arg(min_cluster_frac)
  resolved_max_splits <- if (is.null(max_splits)) {
    max(2L, as.integer(k) + 2L)
  } else {
    max(1L, as.integer(max_splits))
  }

  structure(
    list(
      k = k,
      gini = gini,
      n_neighbors = n_neighbors,
      metric = metric,
      randomize = randomize,
      recurse = recurse,
      estimate_k = estimate_k,
      threshold = threshold,
      max_splits = resolved_max_splits,
      adaptive_neighbors = adaptive_neighbors,
      local_scale = local_scale,
      col_subsample = col_subsample,
      mst_M = mst_M,
      min_gap_ratio = min_gap_ratio,
      min_cluster_size = as.integer(min_cluster_size),
      min_cluster_frac = mcf_arg,
      verbose = verbose
    ),
    class = c("clustering_spec_v2", "v2_spec")
  )
}

#' Create a V2 Lumbermark clustering specification (Divisive Mutual-Reachability MST)
#' @param k Target number of clusters (default 10)
#' @param min_cluster_size Minimum cluster size for lumbermark (default 3)
#' @param min_cluster_factor Minimum cluster size factor for lumbermark (default 0.015)
#' @param n_neighbors Neighborhood size for UMAP (default 20)
#' @param metric Distance metric for UMAP (default "euclidean")
#' @param randomize Logical; randomize per-iteration metric/k for ensemble diversity
#' @param recurse Logical; enable frontier-queue recursive UMAP zooming (default FALSE)
#' @param estimate_k Logical; estimate cluster count automatically
#' @param threshold Minimum fraction of total N required to attempt a recursive split
#' @param max_splits Maximum recursive zoom splits per iteration
#' @param adaptive_neighbors Logical; shrink neighborhood size inside recursive zoom children
#' @param local_scale Local scaling mode ("robust_bimodal", "z_soft", "z_soft_bimodal", "robust", "none")
#' @param col_subsample Column subsampling fraction per iteration (default 0.85)
#' @param mst_M Mutual-reachability order M for deadwood::mst (NULL = adaptive)
#' @param min_gap_ratio Minimum cross-boundary gap ratio to accept recursive split
#' @param min_cluster_frac Minimum cluster fraction of N allowed during Auto-K
#'   selection: `"auto"` (default: `max(0.01, min(0.05, 30 / N))`, i.e., `5%`
#'   for `N <= 600` tapering smoothly to `1%` for `N >= 3000`), or a numeric
#'   value in `[0, 0.5)`.
#' @param verbose Logical; print progress details
#' @return Object of class `c("lumbermark_spec_v2", "v2_spec")`
#' @export
lumbermark_spec_v2 <- function(
  k = 10,
  min_cluster_size = 3L,
  min_cluster_factor = 0.015,
  n_neighbors = 20,
  metric = "euclidean",
  randomize = TRUE,
  recurse = FALSE,
  estimate_k = FALSE,
  threshold = 0.025,
  max_splits = NULL,
  adaptive_neighbors = TRUE,
  local_scale = "robust_bimodal",
  col_subsample = 0.85,
  mst_M = NULL,
  min_gap_ratio = 1.8,
  min_cluster_frac = "auto",
  verbose = FALSE
) {
  if (min_cluster_factor <= 0) {
    stop("lumbermark_spec_v2 requires min_cluster_factor > 0")
  }
  mcf_arg <- validate_min_cluster_frac_arg(min_cluster_frac)
  resolved_max_splits <- if (is.null(max_splits)) {
    max(2L, as.integer(k) + 2L)
  } else {
    max(1L, as.integer(max_splits))
  }

  structure(
    list(
      k = k,
      min_cluster_size = as.integer(min_cluster_size),
      min_cluster_factor = min_cluster_factor,
      n_neighbors = n_neighbors,
      metric = metric,
      randomize = randomize,
      recurse = recurse,
      estimate_k = estimate_k,
      threshold = threshold,
      max_splits = resolved_max_splits,
      adaptive_neighbors = adaptive_neighbors,
      local_scale = local_scale,
      col_subsample = col_subsample,
      mst_M = mst_M,
      min_gap_ratio = min_gap_ratio,
      min_cluster_frac = mcf_arg,
      verbose = verbose
    ),
    class = c("lumbermark_spec_v2", "v2_spec")
  )
}

format_cluster_labels_v2 <- function(labels) {
  if (is.data.frame(labels)) {
    labels <- labels$cluster
  }
  if (is.factor(labels)) {
    labels <- as.character(labels)
  }
  if (is.character(labels)) {
    labels[is.na(labels) | labels == "0"] <- "Noise"
    return(labels)
  }
  out <- paste0("C_", labels)
  out[is.na(labels) | labels == 0] <- "Noise"
  out
}

#' Cluster a low-dimensional embedding
#' @param spec Clustering specification object
#' @param emb Numeric embedding matrix
#' @param k Target number of clusters
#' @param estimate_k Logical; estimate k automatically
#' @param randomize Logical; randomize cut parameters for ensemble diversity
#' @param ... Additional arguments passed to methods
#' @return Integer cluster assignment vector
#' @export
cluster_embedding <- function(spec, emb, k = spec$k, estimate_k = spec$estimate_k, randomize = FALSE, ...) {
  UseMethod("cluster_embedding")
}

#' Sub-cluster a child embedding during recursive zooming
#' @param spec Clustering specification object
#' @param emb Numeric child embedding matrix
#' @param ... Additional arguments passed to methods
#' @return Integer cluster assignment vector
#' @export
subcluster_embedding <- function(spec, emb, ...) {
  UseMethod("subcluster_embedding")
}

#' Fit a single clustering iteration on a data subset
#' @param spec Clustering specification object
#' @param df Matrix, sparseMatrix, or data.frame
#' @param ... Additional arguments passed to methods
#' @return Character vector of cluster labels
#' @export
fit_clusters <- function(spec, df, ...) {
  UseMethod("fit_clusters")
}

#' Resolve a cluster ensemble into final consensus clusters
#' @param ensemble Cluster ensemble object returned by build_cluster_ensemble
#' @param ... Additional arguments passed to methods
#' @return Object of class "consensus_result"
#' @export
resolve_consensus <- function(ensemble, ...) {
  UseMethod("resolve_consensus")
}

#' @export
cluster_embedding.clustering_spec_v2 <- function(
  spec,
  emb,
  k = spec$k,
  estimate_k = spec$estimate_k,
  randomize = FALSE,
  ...
) {
  n <- nrow(emb)
  if (n < 3L) {
    return(rep(1L, n))
  }
  g <- if (isTRUE(randomize)) {
    max(0.01, min(stats::rnorm(1L, spec$gini, 0.2), 0.99))
  } else {
    spec$gini
  }
  tr <- build_mreach_mst(emb, spec$mst_M)
  tmp <- genieclust::gclust(tr, gini = g)
  k_curr <- max(1L, min(as.integer(k), n))
  clus <- fast_cutree_v2(tmp, k = k_curr)
  clus[is.na(clus)] <- 0L

  if (isTRUE(estimate_k) && k_curr > 1L) {
    eff_frac <- resolve_min_cluster_frac(spec$min_cluster_frac, n)
    min_cnt <- max(spec$min_cluster_size, eff_frac * n)
    while (k_curr > 1L && min_cluster_count_v2(clus) <= min_cnt) {
      k_curr <- k_curr - 1L
      clus <- fast_cutree_v2(tmp, k = k_curr)
      clus[is.na(clus)] <- 0L
    }
  }
  clus
}

#' @export
cluster_embedding.lumbermark_spec_v2 <- function(
  spec,
  emb,
  k = spec$k,
  estimate_k = spec$estimate_k,
  randomize = FALSE,
  ...
) {
  n <- nrow(emb)
  if (n < 3L) {
    return(rep(1L, n))
  }
  tr <- build_mreach_mst(emb, spec$mst_M)
  cut_mst_lumbermark(
    tr,
    n = n,
    k = k,
    min_cluster_size = spec$min_cluster_size,
    min_cluster_factor = spec$min_cluster_factor
  )
}

#' @export
subcluster_embedding.clustering_spec_v2 <- function(spec, emb, n_total = NULL, ...) {
  n <- nrow(emb)
  if (n < 4L) {
    return(rep(1L, n))
  }
  tr <- build_mreach_mst(emb, spec$mst_M)
  tmp <- genieclust::gclust(tr, gini = spec$gini)
  k_try <- min(3L, n - 1L)
  clus <- fast_cutree_v2(tmp, k = k_try)
  min_cnt <- max(spec$min_cluster_size, 0.04 * n)
  while (k_try > 1L && min_cluster_count_v2(clus) <= min_cnt) {
    k_try <- k_try - 1L
    clus <- fast_cutree_v2(tmp, k = k_try)
  }
  clus
}

#' @export
subcluster_embedding.lumbermark_spec_v2 <- function(spec, emb, n_total = NULL, ...) {
  n <- nrow(emb)
  if (n < 4L) {
    return(rep(1L, n))
  }
  tr <- build_mreach_mst(emb, spec$mst_M)
  min_sz <- max(
    spec$min_cluster_size,
    if (!is.null(n_total)) as.integer(floor(spec$threshold * n_total * 0.5)) else 2L
  )
  cut_mst_lumbermark(
    tr,
    n = n,
    k = 2L,
    min_cluster_size = min_sz,
    min_cluster_factor = spec$min_cluster_factor
  )
}

# --- Duty 3: Frontier-Queue Recursive UMAP & Gap Validation ---

#' Check whether a split separates distinct modes in embedding space
#' @noRd
check_split_gap <- function(emb, cl, min_gap_ratio = 1.8) {
  valid_labels <- sort(unique(cl[!is.na(cl) & cl != 0]))
  if (length(valid_labels) < 2L) {
    return(FALSE)
  }

  tab <- sort(table(cl[cl != 0]), decreasing = TRUE)
  top_two <- as.integer(names(tab)[1:2])
  c1 <- emb[cl == top_two[1L], , drop = FALSE]
  c2 <- emb[cl == top_two[2L], , drop = FALSE]
  if (min(nrow(c1), nrow(c2)) < 2L) {
    return(FALSE)
  }

  k_core <- max(1L, min(3L, nrow(c1) - 1L, nrow(c2) - 1L))
  d12 <- FNN::knnx.dist(c1, c2, k = k_core)[, k_core]
  d21 <- FNN::knnx.dist(c2, c1, k = k_core)[, k_core]
  # Bridge-resistant minimum k_core cross-boundary distance vs pooled internal median
  d_cross <- min(c(d12, d21))
  d_in <- stats::median(c(FNN::knn.dist(c1, k = k_core)[, k_core], FNN::knn.dist(c2, k = k_core)[, k_core]))

  (d_cross / max(1e-6, d_in)) >= min_gap_ratio
}

#' Run non-breaking frontier-queue recursive UMAP clustering
#' @param df Numeric matrix, sparseMatrix, or data.frame
#' @param spec A `v2_spec` clustering specification
#' @return Character vector of hierarchical cluster path labels
#' @export
run_frontier_umap_v2 <- function(df, spec) {
  n <- nrow(df)
  labels <- rep("1", n)
  terminal <- character(0)
  splits_done <- 0L
  th_local <- min(.default_threads(), 4L)

  while (splits_done < spec$max_splits) {
    tab <- table(labels)
    cands <- setdiff(names(tab)[(tab / n) > spec$threshold], terminal)
    if (length(cands) == 0L) {
      break
    }

    target <- cands[which.max(tab[cands])]
    idx <- which(labels == target)
    n_sub <- length(idx)
    min_req <- max(8L, 2L * spec$min_cluster_size)
    if (n_sub < min_req) {
      terminal <- c(terminal, target)
      next
    }

    col_f <- if (isTRUE(spec$randomize) && splits_done > 0L) spec$col_subsample else 1.0
    dfs <- local_scale_v2(df[idx, , drop = FALSE], mode = spec$local_scale, col_frac = col_f)

    nn <- if (isTRUE(spec$adaptive_neighbors)) {
      max(5L, min(spec$n_neighbors, as.integer(round(1.1 * sqrt(n_sub)))))
    } else {
      spec$n_neighbors
    }
    if (isTRUE(spec$randomize)) {
      nn <- max(5L, stats::rpois(1L, nn))
    }
    nn <- max(2L, min(nn, n_sub - 1L))

    met <- if (isTRUE(spec$randomize)) {
      sample(c("euclidean", "manhattan", "cosine"), 1L)
    } else {
      spec$metric
    }
    md <- if (isTRUE(spec$randomize)) stats::runif(1L, 0.15, 0.30) else 0.25
    n_comp <- max(2L, as.integer(ceiling(log2(max(2L, ncol(dfs))))))

    emb <- tryCatch(
      uwot::umap2(
        dfs,
        n_neighbors = nn,
        metric = met,
        min_dist = md,
        spread = 1.0,
        n_components = n_comp,
        n_threads = th_local,
        n_sgd_threads = th_local,
        scale = "none",
        init = "spectral",
        batch = TRUE,
        n_epochs = 300L,
        nn_method = "nndescent",
        fast_sgd = FALSE,
        verbose = isTRUE(spec$verbose)
      ),
      error = function(e) {
        uwot::umap2(
          dfs,
          n_neighbors = nn,
          metric = met,
          min_dist = md,
          spread = 1.0,
          n_components = n_comp,
          n_threads = th_local,
          n_sgd_threads = th_local,
          scale = "none",
          init = "random",
          init_sdev = 1e-4,
          batch = TRUE,
          n_epochs = 300L,
          nn_method = "nndescent",
          fast_sgd = FALSE,
          verbose = isTRUE(spec$verbose)
        )
      }
    )

    sub_cl <- subcluster_embedding(spec, emb, n_total = n)
    if (length(unique(sub_cl[sub_cl != 0])) > 1L &&
        check_split_gap(emb, sub_cl, min_gap_ratio = spec$min_gap_ratio)) {
      labels[idx] <- paste0(target, "_", sub_cl)
      splits_done <- splits_done + 1L
    } else {
      terminal <- c(terminal, target)
    }
  }

  labels
}

#' @export
fit_clusters.v2_spec <- function(spec, df, ...) {
  if (isTRUE(spec$recurse)) {
    return(format_cluster_labels_v2(run_frontier_umap_v2(df, spec)))
  }

  col_f <- if (isTRUE(spec$randomize)) spec$col_subsample else 1.0
  dfs <- local_scale_v2(df, mode = spec$local_scale, col_frac = col_f)
  n <- nrow(dfs)
  nn <- if (isTRUE(spec$adaptive_neighbors)) {
    max(5L, min(spec$n_neighbors, as.integer(round(0.8 * sqrt(n)))))
  } else {
    spec$n_neighbors
  }
  if (isTRUE(spec$randomize)) {
    nn <- max(5L, stats::rpois(1L, nn))
  }
  nn <- max(2L, min(nn, n - 1L))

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
  th <- if (n < 500L) min(.default_threads(), 4L) else .default_threads()
  n_comp <- max(2L, as.integer(ceiling(log2(max(2L, ncol(dfs))))))

  emb <- uwot::umap2(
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

  clus <- cluster_embedding(
    spec,
    emb,
    k = spec$k,
    estimate_k = isTRUE(spec$estimate_k),
    randomize = isTRUE(spec$randomize)
  )
  format_cluster_labels_v2(clus)
}

# --- Duty 4: Bootstrap Ensemble Engine ---

get_samples_v2 <- function(df, weight = rep(1, nrow(df)), replace = DEFAULT_SUBSAMPLE_FRAC) {
  if (isTRUE(replace)) {
    replace <- DEFAULT_SUBSAMPLE_FRAC
  }
  n <- nrow(df)
  if (length(weight) != n || any(!is.finite(weight)) || any(weight < 0) || sum(weight) <= 0) {
    stop("Sampling 'weight' must be finite, non-negative, match nrow(df), and sum > 0.")
  }
  size <- max(1L, min(n, as.integer(floor(n * replace))))
  w_rng <- range(weight)
  if ((w_rng[2L] - w_rng[1L]) <= 1e-12 * max(1.0, w_rng[2L])) {
    # Uniform weights: O(N) Fisher-Yates (avoids base R's O(N^2) prob-weighted sample())
    return(sample.int(n, size = size, replace = FALSE))
  }
  # Non-uniform weights: exact O(N log N) Efraimidis-Spirakis weighted sampling without replacement
  pos <- which(weight > 0)
  if (length(pos) <= size) {
    return(pos)
  }
  u <- pmax(stats::runif(length(pos)), .Machine$double.eps)
  keys <- -log(u) / weight[pos]
  pos[order(keys)[seq_len(size)]]
}

#' Build a bootstrapped cluster ensemble (V2) preserving raw_df for OOF refinement & SHAP
#' @param df Input matrix, sparseMatrix, or data.frame
#' @param spec Clustering or embedder specification object
#' @param iter Number of bootstrap ensemble iterations (default 30)
#' @param weight Optional non-negative observation sampling weights
#' @param replace Subsample fraction per iteration (default 0.68)
#' @param show_progress Logical; display a progress bar when `progress` is installed
#' @return Object of class `c("cluster_ensemble_v2", "cluster_ensemble")`
#' @export
build_cluster_ensemble_v2 <- function(
  df,
  spec,
  iter = 30,
  weight = rep(1, nrow(df)),
  replace = DEFAULT_SUBSAMPLE_FRAC,
  show_progress = TRUE
) {
  df <- sanitize_input_data(df)
  n <- nrow(df)

  big_m <- matrix(
    "missing",
    nrow = n,
    ncol = iter,
    dimnames = list(NULL, paste0("V", seq_len(iter)))
  )

  pb <- NULL
  if (isTRUE(show_progress) && requireNamespace("progress", quietly = TRUE)) {
    pb <- progress::progress_bar$new(
      format = "[:bar] :current/:total (:percent) total: :elapsed eta: :eta ",
      total = iter,
      clear = FALSE,
      width = 68
    )
    pb$tick(0)
  }

  failed_iters <- 0L
  for (i in seq_len(iter)) {
    tryCatch({
      smp <- get_samples_v2(df, weight = weight, replace = replace)
      df_smp <- df[smp, , drop = FALSE]
      labs <- fit_clusters(spec, df_smp)
      big_m[smp, i] <- format_cluster_labels_v2(labs)
      TRUE
    }, error = function(e) {
      failed_iters <<- failed_iters + 1L
      warning(sprintf("Ensemble iteration %d/%d failed and was skipped: %s", i, iter, conditionMessage(e)))
      FALSE
    })
    if (!is.null(pb)) {
      pb$tick()
    }
  }

  if (failed_iters == iter) {
    stop("All ensemble iterations failed; cannot build cluster ensemble.")
  }

  structure(
    list(
      ensemble_matrix = big_m,
      spec = spec,
      raw_df = df
    ),
    class = c("cluster_ensemble_v2", "cluster_ensemble")
  )
}

#' Build a multi-iteration stochastic consensus clustering ensemble
#' @param df Input numeric matrix, sparse dgCMatrix, or data.frame
#' @param spec Clustering or embedder specification object
#' @param ... Additional arguments passed to build_cluster_ensemble_v2
#' @return Object of class "cluster_ensemble_v2"
#' @export
build_cluster_ensemble <- function(df, spec, ...) {
  build_cluster_ensemble_v2(df, spec, ...)
}

# --- Duty 5: Sparse-kNN Co-Association & Out-of-Fold XGBoost Explainability Merge ---

#' Build an O(N log N) sparse-kNN exact co-association neighbor graph
#'
#' Uses SVD on L2-normalized MCA features to find k_cand candidate neighbors per point,
#' then evaluates exact missing-aware co-clustering distance along those edges only.
#' @param X Character matrix of ensemble cluster labels (`N x iter`)
#' @param H_mca Numeric MCA-encoded matrix returned by `encode_ensemble_mca(X)`
#' @param nn_target Target number of nearest neighbors per observation (default 20)
#' @param k_cand Optional candidate pool size (default adaptive `>= 3 * nn_target`)
#' @return List with 1-based `idx` and `dist` matrices suitable for `uwot::umap(nn_method = ...)`
#' @export
build_sparse_coassoc_knn <- function(X, H_mca, nn_target = 20L, k_cand = NULL) {
  N <- nrow(X)
  rn <- sqrt(rowSums(H_mca^2))
  rn[rn == 0] <- 1.0
  H_norm <- H_mca / rn

  nv <- max(2L, min(15L, ncol(H_norm) - 1L, N - 2L))
  min_dim <- min(nrow(H_norm), ncol(H_norm))
  if (min_dim <= 2L) {
    coords <- H_norm
  } else if (nv < 0.4 * min_dim) {
    sv <- irlba::irlba(H_norm, nv = nv)
    coords <- sweep(sv$u[, seq_len(nv), drop = FALSE], 2L, sv$d[seq_len(nv)], "*")
  } else {
    sv <- svd(H_norm, nu = nv, nv = 0L)
    coords <- sweep(sv$u[, seq_len(nv), drop = FALSE], 2L, sv$d[seq_len(nv)], "*")
  }

  nn_target <- max(2L, min(as.integer(nn_target), N - 1L))
  k_cand <- if (is.null(k_cand)) {
    min(N - 1L, max(30L, 2L * nn_target))
  } else {
    min(N - 1L, max(nn_target, as.integer(k_cand)))
  }

  knn <- FNN::get.knn(coords, k = k_cand)
  idx_out <- matrix(0L, nrow = N, ncol = nn_target + 1L)
  dist_out <- matrix(0.0, nrow = N, ncol = nn_target + 1L)

  valid_mat <- (X != "missing")
  clean_mat <- valid_mat & (X != "Noise")
  u_levels <- unique(as.vector(X))
  X_int <- matrix(match(X, u_levels), nrow = N, ncol = ncol(X))

  d_mat <- matrix(1.0, nrow = N, ncol = k_cand)
  for (m in seq_len(k_cand)) {
    u_vec <- knn$nn.index[, m]
    both <- rowSums(valid_mat & valid_mat[u_vec, , drop = FALSE])
    same <- rowSums(clean_mat & clean_mat[u_vec, , drop = FALSE] & (X_int == X_int[u_vec, , drop = FALSE]))
    pos <- both > 0L
    d_mat[pos, m] <- 1.0 - (same[pos] / both[pos])
  }

  idx_out[, 1L] <- seq_len(N)
  dist_out[, 1L] <- 0.0
  d_work <- d_mat
  row_seq <- seq_len(N)
  for (r in seq_len(nn_target)) {
    best_col <- max.col(-d_work, ties.method = "first")
    lin_idx <- (best_col - 1L) * N + row_seq
    idx_out[, r + 1L] <- knn$nn.index[lin_idx]
    dist_out[, r + 1L] <- d_mat[lin_idx]
    d_work[lin_idx] <- Inf
  }

  list(idx = idx_out, dist = dist_out)
}

#' Laplace-smoothed 1D Temperature Scaling (TS-Refinement) for multiclass OOF probabilities
#'
#' Optimizes inverse temperature beta = 1/T in `[0.1, 10.0]` minimizing Laplace-smoothed
#' cross-entropy (preventing beta -> Inf on near-separable clusters), and accepts beta*
#' only when unsmoothed OOF LogLoss improves with paired-t > t_min.
#' @param P_oof N x K matrix of out-of-fold predicted probabilities
#' @param y0 0-based integer true class labels in 0..(K-1)
#' @param laplace_alpha Laplace smoothing strength (default 1.0)
#' @param t_min Minimum paired-t statistic to accept temperature scaling (default 1.0)
#' @return List with `temp_scale` (beta), `accepted`, `paired_t`, `logloss_raw`, `logloss_cal`, `P_cal`
#' @export
fit_temp_scale_oof <- function(P_oof, y0, laplace_alpha = 1.0, t_min = 1.0) {
  P <- as.matrix(P_oof)
  N <- nrow(P)
  K <- ncol(P)
  eps <- 1e-12
  P_clip <- matrix(pmax(eps, pmin(1.0 - eps, as.numeric(P))), nrow = N, ncol = K)
  logits <- log(P_clip)
  logits <- sweep(logits, 1L, rowMeans(logits), "-")

  y_idx <- as.integer(y0) + 1L
  row_seq <- seq_len(N)

  eval_softmax_nll <- function(beta, smooth = FALSE) {
    Z <- logits * beta
    Z_max <- apply(Z, 1L, max)
    E <- exp(sweep(Z, 1L, Z_max, "-"))
    lse <- Z_max + log(rowSums(E))
    nll_true <- lse - Z[cbind(row_seq, y_idx)]
    if (!smooth || laplace_alpha <= 0) {
      return(nll_true)
    }
    w_smooth <- laplace_alpha / (N + laplace_alpha * K)
    # Softened target: (1 - K*w) on true class + w uniformly across all classes
    mean_z <- rowMeans(Z)
    (1.0 - K * w_smooth) * nll_true + K * w_smooth * (lse - mean_z)
  }

  raw_nll <- eval_softmax_nll(1.0, smooth = FALSE)
  ll_raw <- mean(raw_nll)

  if (N < 10L || K < 2L) {
    return(list(
      temp_scale = 1.0, accepted = FALSE, paired_t = 0.0,
      logloss_raw = ll_raw, logloss_cal = ll_raw, P_cal = P_clip
    ))
  }

  opt <- stats::optimize(
    f = function(b) mean(eval_softmax_nll(b, smooth = TRUE)),
    interval = c(0.1, 10.0),
    tol = 1e-4
  )
  beta_star <- opt$minimum
  cal_nll <- eval_softmax_nll(beta_star, smooth = FALSE)
  ll_cal <- mean(cal_nll)

  diff_nll <- raw_nll - cal_nll
  sd_diff <- stats::sd(diff_nll)
  t_stat <- if (is.finite(sd_diff) && sd_diff > 1e-12) {
    mean(diff_nll) / (sd_diff / sqrt(N))
  } else {
    0.0
  }

  accepted <- is.finite(ll_cal) && (ll_cal < ll_raw) && (t_stat >= t_min)
  beta_use <- if (accepted) beta_star else 1.0
  Z_use <- logits * beta_use
  Z_max <- apply(Z_use, 1L, max)
  E_use <- exp(sweep(Z_use, 1L, Z_max, "-"))
  P_cal <- sweep(E_use, 1L, rowSums(E_use), "/")

  list(
    temp_scale = beta_use,
    accepted = accepted,
    paired_t = t_stat,
    logloss_raw = ll_raw,
    logloss_cal = if (accepted) ll_cal else ll_raw,
    P_cal = P_cal
  )
}

#' Merge clusters that XGBoost cannot reliably separate on original features
#'
#' Enhanced with optional entity-cluster replicate fold grouping (preventing OOF leakage
#' across near-duplicate biopsies/clones) and Laplace-smoothed TS-Refinement temperature calibration.
#' @param clusters Initial cluster label vector
#' @param raw_df Original numeric matrix, sparseMatrix, or data.frame
#' @param target_k Optional target cluster count (NULL for automatic pruning)
#' @param merge_threshold Symmetric OOF confusion cutoff triggering cluster merges (default 0.12)
#' @param prune_unexplainable Logical; continue merging pairs exceeding `merge_threshold`
#' @param nfold Number of CV folds for OOF XGBoost scoring (default 5)
#' @param max_oof_rows Maximum stratified rows used inside OOF XGBoost CV (default 3000)
#' @param group_replicates Logical; use C++ entity-cluster detection to group near-duplicates in CV
#' @param calibrate_oof Logical; apply Laplace-smoothed `TempScale` to OOF probabilities
#' @return List with `clusters`, `oof_confusion`, `oof_calibration`, and `replicate_info`
#' @export
refine_clusters_oof <- function(
  clusters,
  raw_df,
  target_k = NULL,
  merge_threshold = 0.12,
  prune_unexplainable = TRUE,
  nfold = 5L,
  max_oof_rows = 3000L,
  group_replicates = TRUE,
  calibrate_oof = TRUE
) {
  cl <- as.integer(as.factor(clusters))
  mat <- to_numeric_matrix(raw_df)
  if (inherits(mat, "sparseMatrix")) {
    if (length(mat@x) > 0L && any(!is.finite(mat@x))) {
      mat@x[!is.finite(mat@x)] <- 0
    }
  } else {
    mat[!is.finite(mat)] <- NA_real_
  }

  if (length(cl) != nrow(mat)) {
    stop("Row count mismatch between 'clusters' and 'raw_df'.")
  }

  sym_conf <- NULL
  oof_cal <- NULL
  rep_info <- list(clustered = FALSE, clustered_rows = 0L, n_groups = nrow(mat))

  repeat {
    lvls <- sort(unique(cl[!is.na(cl) & cl != 0L]))
    K <- length(lvls)
    if (K <= 2L) {
      break
    }

    if (!is.null(target_k) && K <= target_k && (!isTRUE(prune_unexplainable) || is.null(merge_threshold))) {
      break
    }

    # Ensure every class has >= 2 members for stratified CV; otherwise merge tiny sliver
    tab <- tabulate(match(cl, lvls))
    if (min(tab) < 2L || nrow(mat) < 6L) {
      if (!is.null(target_k) && K <= target_k) {
        break
      }
      tiny_idx <- which.min(tab)
      cents <- vapply(lvls, function(l) {
        sub_m <- mat[cl == l, , drop = FALSE]
        if (inherits(sub_m, "sparseMatrix")) as.numeric(Matrix::colMeans(sub_m)) else colMeans(sub_m, na.rm = TRUE)
      }, numeric(ncol(mat)))
      if (is.null(dim(cents))) cents <- matrix(cents, nrow = 1L)
      dists <- colSums((cents - cents[, tiny_idx])^2, na.rm = TRUE)
      dists[tiny_idx] <- Inf
      partner <- which.min(dists)
      cl[cl == lvls[tiny_idx]] <- lvls[partner]
      cl <- as.integer(as.factor(cl))
      next
    }

    y0 <- match(cl, lvls) - 1L
    if (nrow(mat) > max_oof_rows) {
      per_cls <- max(25L, as.integer(floor(max_oof_rows / K)))
      sub_idx <- unlist(lapply(seq_len(K), function(a) {
        ra <- which(y0 == (a - 1L))
        if (length(ra) <= per_cls) ra else ra[as.integer(seq(1L, length(ra), length.out = per_cls))]
      }), use.names = FALSE)
      mat_oof <- mat[sub_idx, , drop = FALSE]
      y0_oof <- y0[sub_idx]
    } else {
      mat_oof <- mat
      y0_oof <- y0
    }

    tab_oof <- tabulate(y0_oof + 1L, nbins = K)
    nfold_req <- if (K >= 8L || ncol(mat_oof) > 64L) min(as.integer(nfold), 3L) else as.integer(nfold)
    folds_use <- max(2L, min(nfold_req, nrow(mat_oof), min(tab_oof)))
    colsample_use <- if (ncol(mat_oof) > 100L) 0.35 else 0.8
    dtr <- xgboost::xgb.DMatrix(mat_oof, label = y0_oof, missing = NA)

    # Optional replicate-safe entity-cluster folds (prevents near-duplicate leakage in OOF CV)
    custom_folds <- NULL
    if (isTRUE(group_replicates) && !inherits(mat_oof, "sparseMatrix") &&
        nrow(mat_oof) >= 30L && ncol(mat_oof) >= 2L && ncol(mat_oof) <= 256L &&
        ensure_manifold_bridge()) {
      det <- cpp_detect_entity_clusters(
        mat_oof,
        as.integer(y0_oof + 1L),
        k_cv = as.integer(folds_use),
        seed = 42L,
        n_threads = .default_threads()
      )
      rep_info <- list(
        clustered = isTRUE(det$clustered),
        clustered_rows = as.integer(det$clustered_rows),
        n_groups = as.integer(det$n_groups)
      )
      if (isTRUE(det$clustered)) {
        f_list <- split(seq_len(nrow(mat_oof)), det$fold_of)
        # Ensure every fold leaves all K classes present in its training complement
        valid_f <- length(f_list) == folds_use && all(vapply(f_list, function(v_idx) {
          length(unique(y0_oof[-v_idx])) == K
        }, logical(1L)))
        if (valid_f) {
          custom_folds <- unname(f_list)
        }
      }
    }

    cv_args <- list(
      params = list(
        objective = "multi:softprob",
        num_class = K,
        eta = 0.3,
        max_depth = 4L,
        tree_method = "hist",
        max_bin = 64L,
        subsample = 0.8,
        colsample_bytree = colsample_use,
        eval_metric = "mlogloss",
        nthread = min(.default_threads(), 4L)
      ),
      data = dtr,
      nrounds = 35L,
      early_stopping_rounds = 5L,
      prediction = TRUE,
      verbose = FALSE
    )
    if (!is.null(custom_folds)) {
      cv_args$folds <- custom_folds
    } else {
      cv_args$nfold <- folds_use
    }
    cv <- do.call(xgboost::xgb.cv, cv_args)

    P_oof_raw <- if (!is.null(cv$pred)) cv$pred else cv$cv_predict$pred
    if (isTRUE(calibrate_oof)) {
      oof_cal <- fit_temp_scale_oof(P_oof_raw, y0_oof, laplace_alpha = 1.0, t_min = 1.0)
      P_oof <- oof_cal$P_cal
    } else {
      P_oof <- P_oof_raw
    }

    conf <- matrix(0, nrow = K, ncol = K)
    for (a in seq_len(K)) {
      rows_a <- which(y0_oof == (a - 1L))
      conf[a, ] <- colMeans(P_oof[rows_a, , drop = FALSE])
    }
    sym_conf <- 0.5 * (conf + t(conf))
    diag(sym_conf) <- -1

    best_pair <- which(sym_conf == max(sym_conf), arr.ind = TRUE)[1L, ]
    max_c <- sym_conf[best_pair[1L], best_pair[2L]]

    force_merge <- !is.null(target_k) && K > target_k
    thresh_merge <- isTRUE(prune_unexplainable) && !is.null(merge_threshold) && (max_c >= merge_threshold)

    if (!force_merge && !thresh_merge) {
      break
    }

    c_keep <- lvls[min(best_pair)]
    c_drop <- lvls[max(best_pair)]
    cl[cl == c_drop] <- c_keep
    cl <- as.integer(as.factor(cl))
  }

  list(
    clusters = cl,
    oof_confusion = sym_conf,
    oof_calibration = oof_cal,
    replicate_info = rep_info
  )
}

# Scalable consensus-embedding Silhouette (exact for N <= max_n; deterministic stratified subsample for N > max_n)
compute_emb_silhouette_v2 <- function(emb, cl, max_n = 1500L) {
  n <- nrow(emb)
  u <- unique(cl)
  if (length(u) < 2L || length(u) >= n) {
    return(0.0)
  }
  if (n > max_n) {
    ord <- order(cl, seq_len(n))
    take <- ord[as.integer(round(seq(1, n, length.out = max_n)))]
    emb <- emb[take, , drop = FALSE]
    cl <- cl[take]
    n <- nrow(emb)
    u <- unique(cl)
    if (length(u) < 2L) {
      return(0.0)
    }
  }
  D <- as.matrix(stats::dist(emb))
  s <- numeric(n)
  for (c_id in u) {
    idx <- which(cl == c_id)
    ni <- length(idx)
    a_v <- if (ni > 1L) rowSums(D[idx, idx, drop = FALSE]) / (ni - 1.0) else rep(0.0, ni)
    b_v <- rep(Inf, ni)
    for (c2 in u) {
      if (c2 == c_id) next
      idx2 <- which(cl == c2)
      d2 <- rowMeans(D[idx, idx2, drop = FALSE])
      b_v <- pmin(b_v, d2)
    }
    den <- pmax(a_v, b_v)
    s[idx] <- ifelse(den > 1e-12, (b_v - a_v) / den, 0.0)
  }
  mean(s)
}

# Parameter-free Stability-Weighted Silhouette (SWS) Auto-K selection along the consensus MST dendrogram:
#   SWS(K) = max(0, mean Silhouette_emb(K)) * max(0, mean normalized LOO bootstrap margin(K))
select_k_sws_v2 <- function(spec, final_emb, cluster_table, k_max, min_cluster_frac = NULL) {
  n <- nrow(final_emb)
  k_hi <- min(as.integer(k_max), n - 2L)
  if (n < 6L || k_hi < 2L) {
    cl_fb <- cluster_embedding(spec, final_emb, k = max(1L, k_hi), estimate_k = TRUE, randomize = FALSE)
    return(list(clusters = cl_fb, k_selected = length(unique(cl_fb)), k_selection = NULL))
  }

  raw_frac <- if (!is.null(min_cluster_frac)) {
    min_cluster_frac
  } else if (!is.null(spec$min_cluster_frac)) {
    spec$min_cluster_frac
  } else {
    "auto"
  }
  eff_frac <- resolve_min_cluster_frac(raw_frac, n)

  min_sz_spec <- if (!is.null(spec$min_cluster_size)) as.integer(spec$min_cluster_size) else 5L
  min_cnt <- max(min_sz_spec, as.integer(floor(eff_frac * n)))
  tr <- build_mreach_mst(final_emb, if (!is.null(spec$mst_M)) spec$mst_M else 2L)
  is_lumb <- inherits(spec, "lumbermark_spec_v2") ||
    identical(spec$consensus_cutter, "lumbermark") ||
    (is.null(spec$consensus_cutter) && identical(spec$cutter, "lumbermark"))
  hc <- if (!is_lumb) {
    genieclust::gclust(tr, gini = if (!is.null(spec$gini)) spec$gini else 0.3)
  } else {
    NULL
  }

  best_k <- NA_integer_
  best_sws <- -Inf
  best_cl <- NULL
  rows <- vector("list", k_hi - 1L)

  for (idx_k in seq_len(k_hi - 1L)) {
    k <- idx_k + 1L
    cl <- if (!is_lumb) {
      fast_cutree_v2(hc, k = k)
    } else {
      cut_mst_lumbermark(
        tr,
        n = n,
        k = k,
        min_cluster_size = min_sz_spec,
        min_cluster_factor = min(
          if (!is.null(spec$min_cluster_factor)) spec$min_cluster_factor else 0.0,
          eff_frac
        )
      )
    }
    cl[is.na(cl)] <- 0L
    mc <- min_cluster_count_v2(cl)
    valid <- (length(unique(cl[cl > 0L])) >= 2L) && (mc >= min_cnt)
    sil <- NA_real_
    nm <- NA_real_
    sws <- NA_real_
    if (isTRUE(valid)) {
      st <- compute_cluster_stability(cl, cluster_table = cluster_table)
      s_v <- st$obs$stability
      r_v <- pmax(0.0, st$obs$stability - st$obs$margin)
      nm_v <- (s_v - r_v) / pmax(1e-8, s_v + r_v)
      nm <- mean(nm_v, na.rm = TRUE)
      sil <- compute_emb_silhouette_v2(final_emb, cl)
      sws <- max(0.0, sil) * max(0.0, nm)
      if (is.finite(sws) && sws > best_sws) {
        best_sws <- sws
        best_k <- k
        best_cl <- cl
      }
    }
    rows[[idx_k]] <- data.frame(
      k = k,
      silhouette = sil,
      norm_margin = nm,
      sws = sws,
      min_cluster_n = mc,
      valid = valid,
      stringsAsFactors = FALSE
    )
  }

  if (is.null(best_cl)) {
    if (is_lumb) {
      # No lumbermark cut satisfied min_cnt (e.g. a tiny pocket peeled off at k = 2).
      # Delegate to Gini-constrained MST (Genie) scored by SWS to recover macro modes cleanly.
      spec_fb <- spec
      class(spec_fb) <- c("clustering_spec_v2", "v2_spec")
      spec_fb$consensus_cutter <- "genie"
      spec_fb$cutter <- "genie"
      return(select_k_sws_v2(
        spec_fb,
        final_emb,
        cluster_table,
        k_max = k_max,
        min_cluster_frac = eff_frac
      ))
    } else {
      best_cl <- cluster_embedding(spec, final_emb, k = k_hi, estimate_k = TRUE, randomize = FALSE)
      best_k <- length(unique(best_cl))
    }
  }
  k_sel_df <- do.call(rbind, rows)
  k_sel_df$selected <- (k_sel_df$k == best_k)
  list(clusters = best_cl, k_selected = best_k, k_selection = k_sel_df)
}

# Stage-2 Recursive SWS Auto-K on the already-built consensus embedding & bootstrap table:
# Always accepts the root split (depth = 0), then recursively zooms into child clusters
# whose internal SWS(K) >= sws_threshold, logging every split/stop decision for inspection.
select_k_sws_recursive_v2 <- function(
  spec,
  final_emb,
  cluster_table,
  k_max,
  min_cluster_frac = NULL,
  sws_threshold = 0.55,
  max_depth = 3L
) {
  if (!is.numeric(sws_threshold) || length(sws_threshold) != 1L ||
      !is.finite(sws_threshold) || sws_threshold <= 0.0 || sws_threshold >= 1.0) {
    stop("'recursive_sws_threshold' must be a finite number in (0, 1).")
  }
  max_depth <- as.integer(max_depth)
  if (!is.finite(max_depth) || max_depth < 1L) {
    stop("'recursive_sws_max_depth' must be an integer >= 1.")
  }

  N <- nrow(final_emb)
  min_sz_spec <- if (!is.null(spec$min_cluster_size)) as.integer(spec$min_cluster_size) else 5L
  min_node_n <- max(20L, 4L * min_sz_spec)
  raw_root_frac <- if (!is.null(min_cluster_frac)) {
    min_cluster_frac
  } else if (!is.null(spec$min_cluster_frac)) {
    spec$min_cluster_frac
  } else {
    "auto"
  }
  eff_root_frac <- resolve_min_cluster_frac(raw_root_frac, N)

  labels <- rep("C", N)
  queue <- list(list(idx = seq_len(N), name = "C", parent = NA_character_, depth = 0L))
  log_rows <- list()
  root_k_sel <- NULL

  add_log <- function(node, action, k_sel = 1L, sil = NA_real_, nm = NA_real_,
                      sws = NA_real_, child_sizes = "") {
    log_rows[[length(log_rows) + 1L]] <<- data.frame(
      node = node$name,
      parent = node$parent,
      depth = as.integer(node$depth),
      n_obs = length(node$idx),
      action = action,
      k_selected = as.integer(k_sel),
      silhouette = as.numeric(sil),
      norm_margin = as.numeric(nm),
      sws = as.numeric(sws),
      child_sizes = as.character(child_sizes),
      stringsAsFactors = FALSE
    )
  }

  while (length(queue) > 0L) {
    node <- queue[[1L]]
    queue <- queue[-1L]
    idx <- node$idx
    n_sub <- length(idx)

    if (node$depth >= max_depth) {
      labels[idx] <- node$name
      add_log(node, "stop_depth")
      next
    }
    if (node$depth > 0L && n_sub < min_node_n) {
      labels[idx] <- node$name
      add_log(node, "stop_size")
      next
    }

    sub_emb <- final_emb[idx, , drop = FALSE]
    sub_ct <- cluster_table[idx, , drop = FALSE]
    if (node$depth == 0L) {
      eff_mcf <- eff_root_frac
      k_hi <- min(as.integer(k_max), max(2L, as.integer(floor(n_sub / 6L))))
    } else {
      eff_mcf <- min(0.20, max(min(eff_root_frac, 0.02), min_sz_spec / n_sub))
      k_hi <- min(as.integer(k_max), max(2L, as.integer(floor(n_sub / 10L))))
    }

    res <- tryCatch(
      select_k_sws_v2(spec, sub_emb, sub_ct, k_max = k_hi, min_cluster_frac = eff_mcf),
      error = function(e) NULL
    )
    if (node$depth == 0L && !is.null(res)) {
      root_k_sel <- res$k_selection
    }
    if (is.null(res) || is.null(res$k_selection)) {
      labels[idx] <- node$name
      add_log(node, "stop_invalid")
      next
    }

    ks <- res$k_selection
    best_row <- ks[ks$selected, , drop = FALSE]
    best_sil <- if (nrow(best_row) == 1L && is.finite(best_row$silhouette)) best_row$silhouette else NA_real_
    best_nm <- if (nrow(best_row) == 1L && is.finite(best_row$norm_margin)) best_row$norm_margin else NA_real_
    best_sws <- if (nrow(best_row) == 1L && is.finite(best_row$sws)) best_row$sws else 0.0

    # Always accept depth-0 root split; gate depth >= 1 child splits by sws_threshold
    if (res$k_selected < 2L || (node$depth > 0L && best_sws < sws_threshold)) {
      labels[idx] <- node$name
      add_log(node, "stop_sws", k_sel = res$k_selected, sil = best_sil, nm = best_nm, sws = best_sws)
      next
    }

    cl_sub <- as.character(res$clusters)
    u_cl <- sort(unique(cl_sub))
    sz_str <- paste(as.integer(table(cl_sub)[u_cl]), collapse = ",")
    add_log(node, "split", k_sel = length(u_cl), sil = best_sil, nm = best_nm, sws = best_sws, child_sizes = sz_str)

    for (u in u_cl) {
      queue[[length(queue) + 1L]] <- list(
        idx = idx[cl_sub == u],
        name = paste0(node$name, ".", u),
        parent = node$name,
        depth = node$depth + 1L
      )
    }
  }

  final_cl <- as.integer(factor(labels))
  rec_log <- do.call(rbind, log_rows)
  list(
    clusters = final_cl,
    k_selected = length(unique(final_cl)),
    k_selection = root_k_sel,
    recursion_log = rec_log
  )
}

#' Resolve a V2 cluster ensemble to final consensus clusters
#' @param ensemble Object of class `"cluster_ensemble_v2"`
#' @param k_final Target final number of clusters (or blind upper bound `k_max` when `estimate_k = TRUE`)
#' @param n_neighbors Consensus graph neighborhood size (default 20)
#' @param estimate_k Logical; estimate K automatically via Stability-Weighted Silhouette (`SWS`) Auto-K + optional OOF pruning
#' @param method Consensus graph method: `"sparse_knn"` (default), `"mca_umap"`, or `"onehot"`
#' @param oof_refine Logical; run out-of-fold XGBoost explainability refinement
#' @param overcluster_factor Initial over-clustering multiplier prior to OOF merging (default 1.35)
#' @param min_cluster_frac Optional minimum cluster fraction of N allowed during
#'   SWS Auto-K selection: `NULL` inherits `ensemble$spec$min_cluster_frac`
#'   (default `"auto"`, i.e. `max(0.01, min(0.05, 30 / N))`), or pass `"auto"`
#'   or a numeric value in `[0, 0.5)`.
#' @param merge_threshold Optional symmetric OOF confusion merge threshold in `(0, 1)`.
#'   Default `NULL` uses `0.12` when `estimate_k = TRUE` and disables forced pruning
#'   below `k_final` when `estimate_k = FALSE` (passing a numeric value opts into OOF
#'   pruning below `k_final` under fixed-K).
#' @param recursive_sws Logical; when `estimate_k = TRUE`, recursively apply Stage-2
#'   `SWS` Auto-K inside high-`SWS` child clusters on the consensus embedding to
#'   resolve multi-scale and nested rare subpopulations without extra Stage-1
#'   embeddings (default `FALSE`).
#' @param recursive_sws_threshold Minimum child `SWS` score in `(0, 1)` required to
#'   accept a recursive Stage-2 split at depth `>= 1` (default `0.55`).
#' @param recursive_sws_max_depth Maximum Stage-2 `SWS` recursion depth (default `3L`).
#' @param raw_df Original input data for OOF refinement and downstream explanations
#' @param n_threads Number of threads for consensus UMAP
#' @param verbose Logical; print progress details
#' @param ... Additional arguments forwarded to `cluster_embedding()`
#' @return Object of class `c("consensus_result_v2", "consensus_result")`
#' @export
resolve_consensus.cluster_ensemble_v2 <- function(
  ensemble,
  k_final = ensemble$spec$k,
  n_neighbors = 20,
  estimate_k = ensemble$spec$estimate_k,
  method = c("sparse_knn", "mca_umap", "onehot"),
  oof_refine = TRUE,
  overcluster_factor = 1.35,
  min_cluster_frac = NULL,
  merge_threshold = NULL,
  recursive_sws = FALSE,
  recursive_sws_threshold = 0.55,
  recursive_sws_max_depth = 3L,
  raw_df = ensemble$raw_df,
  n_threads = .default_threads(),
  verbose = FALSE,
  ...
) {
  method <- match.arg(method)
  X <- as.matrix(ensemble$ensemble_matrix)
  N <- nrow(X)
  if (N < 3L) {
    stop("Ensemble matrix must have at least 3 rows to resolve consensus.")
  }

  nn_raw <- if (n_neighbors == 0) ceiling(N * 0.01) else n_neighbors
  nn <- max(2L, min(as.integer(nn_raw), N - 1L))

  if (method == "sparse_knn") {
    H_mca <- encode_ensemble_mca(X)
    knn_graph <- build_sparse_coassoc_knn(X, H_mca, nn_target = nn)
    n_comp <- max(2L, as.integer(ceiling(log2(max(2L, ncol(H_mca))))))
    final_emb <- uwot::umap(
      X = NULL,
      nn_method = knn_graph,
      n_components = n_comp,
      min_dist = 0,
      spread = CONSENSUS_SPREAD,
      approx_pow = FALSE,
      batch = TRUE,
      n_epochs = CONSENSUS_UMAP_EPOCHS,
      fast_sgd = FALSE,
      n_threads = n_threads,
      n_sgd_threads = n_threads,
      verbose = verbose
    )
  } else if (method == "mca_umap") {
    H_mca <- encode_ensemble_mca(X)
    n_comp <- max(2L, as.integer(ceiling(log2(max(2L, ncol(H_mca))))))
    final_emb <- uwot::umap(
      H_mca,
      metric = "cosine",
      n_neighbors = nn,
      n_components = n_comp,
      scale = "none",
      min_dist = 0,
      init_sdev = 1e-4,
      init = "random",
      spread = CONSENSUS_SPREAD,
      approx_pow = FALSE,
      batch = TRUE,
      n_epochs = CONSENSUS_UMAP_EPOCHS,
      nn_method = "nndescent",
      fast_sgd = FALSE,
      n_threads = n_threads,
      n_sgd_threads = n_threads,
      verbose = verbose
    )
  } else {
    treated_mat <- encode_ensemble_matrix(X, missing_val = MISSING_ENCODING_WEIGHT)
    n_comp <- max(2L, as.integer(ceiling(log2(max(2L, ncol(treated_mat))))))
    final_emb <- uwot::umap(
      treated_mat,
      metric = "tsss",
      n_neighbors = nn,
      n_components = n_comp,
      scale = "none",
      min_dist = 0,
      init_sdev = 1e-4,
      init = "random",
      spread = CONSENSUS_SPREAD,
      approx_pow = FALSE,
      batch = TRUE,
      n_epochs = CONSENSUS_UMAP_EPOCHS,
      nn_method = "nndescent",
      fast_sgd = FALSE,
      n_threads = n_threads,
      n_sgd_threads = n_threads,
      verbose = verbose
    )
  }

  oof_conf <- NULL
  oof_cal <- NULL
  rep_info <- NULL
  k_sel_df <- NULL
  rec_log_df <- NULL
  if (isTRUE(estimate_k)) {
    sws_res <- if (isTRUE(recursive_sws)) {
      select_k_sws_recursive_v2(
        ensemble$spec,
        final_emb,
        X,
        k_max = as.integer(k_final),
        min_cluster_frac = min_cluster_frac,
        sws_threshold = recursive_sws_threshold,
        max_depth = as.integer(recursive_sws_max_depth)
      )
    } else {
      select_k_sws_v2(
        ensemble$spec,
        final_emb,
        X,
        k_max = as.integer(k_final),
        min_cluster_frac = min_cluster_frac
      )
    }
    clus_init <- sws_res$clusters
    k_sel_df <- sws_res$k_selection
    rec_log_df <- sws_res$recursion_log
    if (isTRUE(oof_refine) && !is.null(raw_df) && length(unique(clus_init)) >= 2L) {
      eff_thresh <- if (!is.null(merge_threshold)) merge_threshold else 0.12
      refined <- refine_clusters_oof(
        clus_init,
        raw_df = raw_df,
        target_k = NULL,
        merge_threshold = eff_thresh,
        prune_unexplainable = TRUE
      )
      clus_vec <- refined$clusters
      oof_conf <- refined$oof_confusion
      oof_cal <- refined$oof_calibration
      rep_info <- refined$replicate_info
    } else {
      clus_vec <- clus_init
    }
  } else if (isTRUE(oof_refine) && !is.null(raw_df)) {
    k_init <- min(N - 2L, max(as.integer(k_final), as.integer(ceiling(k_final * overcluster_factor))))
    clus_init <- cluster_embedding(
      ensemble$spec,
      final_emb,
      k = k_init,
      estimate_k = FALSE,
      randomize = FALSE,
      ...
    )
    refined <- refine_clusters_oof(
      clus_init,
      raw_df = raw_df,
      target_k = as.integer(k_final),
      merge_threshold = merge_threshold,
      prune_unexplainable = !is.null(merge_threshold)
    )
    clus_vec <- refined$clusters
    oof_conf <- refined$oof_confusion
    oof_cal <- refined$oof_calibration
    rep_info <- refined$replicate_info
  } else {
    clus_vec <- cluster_embedding(
      ensemble$spec,
      final_emb,
      k = k_final,
      estimate_k = FALSE,
      randomize = FALSE,
      ...
    )
  }

  structure(
    list(
      emb = final_emb,
      clusters = data.frame(cluster = clus_vec),
      cluster_table = X,
      raw_df = raw_df,
      oof_confusion = oof_conf,
      oof_calibration = oof_cal,
      replicate_info = rep_info,
      k_selection = k_sel_df,
      recursion_log = rec_log_df
    ),
    class = c("consensus_result_v2", "consensus_result")
  )
}

#' Build a saveRDS-safe C++ Inductive Manifold Index & Inter-Cluster LCA Barrier Table
#'
#' Constructs a bitwise-deterministic mixed-type NN-Descent CSR graph, UMAP fuzzy +
#' mutual-reachability core distances, and O(log N) Genie-MST Binary-Lifting LCA barriers
#' over the consensus partition—enabling fast inductive out-of-sample projection + OOD detection.
#' @param consensus Result from `claris()` or `resolve_consensus()` (or cluster label vector when `raw_df` supplied)
#' @param raw_df Original raw data.frame, numeric matrix, or sparse dgCMatrix
#' @param k Number of manifold neighbors (default 16)
#' @param gini_threshold Genie-MST Gini threshold for LCA barrier tree (default 0.45)
#' @param scale_mode "z_soft" or "robust"
#' @param seed Deterministic integer seed (default 42)
#' @param n_threads Number of threads for C++17 NN-Descent and fuzzy manifold indexing (`NULL` = automatic)
#' @return Object of class `c("claris_manifold_index", "autolabeller_manifold_index")` (100% saveRDS-safe)
#' @export
build_manifold_index <- function(
  consensus,
  raw_df = NULL,
  k = 16L,
  gini_threshold = 0.45,
  scale_mode = c("z_soft", "robust"),
  seed = 42L,
  n_threads = NULL,
  stability = NULL
) {
  scale_mode <- match.arg(scale_mode)
  if (!ensure_manifold_bridge()) {
    stop("C++ manifold_bridge.cpp is required for build_manifold_index().")
  }
  if (inherits(consensus, c("claris_fit", "autolabeller_fit"))) {
    if (is.null(stability) && !is.null(consensus$stability)) {
      stability <- consensus$stability
    }
    consensus <- consensus$consensus
  }
  if (is.null(raw_df) && is.list(consensus)) {
    raw_df <- consensus$raw_df
  }
  if (is.null(raw_df)) {
    stop("'raw_df' must be supplied (or stored inside consensus$raw_df).")
  }
  clusters <- if (inherits(consensus, "consensus_result")) {
    consensus$clusters$cluster
  } else if (is.data.frame(consensus)) {
    consensus$cluster
  } else {
    consensus
  }
  cl_fac <- as.factor(clusters)
  cl_lvls <- levels(cl_fac)
  cl_int <- as.integer(cl_fac)
  K <- length(cl_lvls)

  sp <- extract_mixed_manifold_space(raw_df, scale_mode = scale_mode, add_missing_indicators = TRUE)
  n <- nrow(sp$X)
  k_use <- max(4L, min(as.integer(k), n - 1L))

  gm <- cpp_fuzzy_mreach_genie(
    X = sp$X,
    nom_slots = sp$nom_slots,
    nom_rho = sp$nom_rho,
    nu_nom = sp$nu_nom,
    k = k_use,
    gini_threshold = gini_threshold,
    k_clusters = max(2L, K),
    seed = as.integer(seed),
    n_threads = .default_threads(n_threads)
  )

  # Compute exact inter-cluster normalized LCA barrier heights between cluster medoids
  medoids <- integer(K)
  for (c_idx in seq_len(K)) {
    rows_c <- which(cl_int == c_idx)
    if (length(rows_c) == 1L) {
      medoids[c_idx] <- rows_c[1L]
    } else {
      # Medoid = minimum local core_dist observation inside cluster (densest prototype)
      medoids[c_idx] <- rows_c[which.min(gm$core_dist[rows_c])]
    }
  }
  barrier_mat <- matrix(0, nrow = K, ncol = K, dimnames = list(cl_lvls, cl_lvls))
  if (K >= 2L) {
    pu <- integer(0)
    pv <- integer(0)
    ca_vec <- integer(0)
    cb_vec <- integer(0)
    for (a in seq_len(K - 1L)) {
      for (b in (a + 1L):K) {
        pu <- c(pu, medoids[a])
        pv <- c(pv, medoids[b])
        ca_vec <- c(ca_vec, a)
        cb_vec <- c(cb_vec, b)
      }
    }
    bh <- cpp_lca_barrier_pairs(gm$merge_left, gm$merge_right, gm$merge_weight, n, pu, pv)
    bh_norm <- bh / max(1e-6, gm$median_mst_edge)
    for (m in seq_along(bh_norm)) {
      barrier_mat[ca_vec[m], cb_vec[m]] <- bh_norm[m]
      barrier_mat[cb_vec[m], ca_vec[m]] <- bh_norm[m]
    }
  }

  # Training reference OOD distribution (log_core_dist) for calibrated OOD thresholding
  train_log_core <- log1p(gm$core_dist / max(1e-5, gm$median_core))

  margin_ref <- NULL
  stability_ref <- NULL
  if (!is.null(stability) && is.list(stability) && !is.null(stability$obs)) {
    if ("margin" %in% names(stability$obs) && length(stability$obs$margin) == n) {
      margin_ref <- as.numeric(stability$obs$margin)
    }
    if ("stability" %in% names(stability$obs) && length(stability$obs$stability) == n) {
      stability_ref <- as.numeric(stability$obs$stability)
    }
  }

  structure(
    list(
      X_ref = sp$X,
      nom_slots_ref = sp$nom_slots,
      nom_rho_ref = sp$nom_rho,
      nu_nom = sp$nu_nom,
      space_spec = sp$spec,
      labels_ref = cl_int,
      cluster_levels = cl_lvls,
      adj_offsets = gm$adj_offsets,
      adj_ids = gm$adj_ids,
      entry_seeds = gm$entry_seeds,
      core_dist_ref = gm$core_dist,
      median_core = gm$median_core,
      median_mst_edge = gm$median_mst_edge,
      merge_left = gm$merge_left,
      merge_right = gm$merge_right,
      merge_weight = gm$merge_weight,
      cluster_barriers = barrier_mat,
      cluster_medoids = stats::setNames(medoids, cl_lvls),
      train_log_core_q95 = as.numeric(stats::quantile(train_log_core, 0.95, names = FALSE)),
      margin_ref = margin_ref,
      stability_ref = stability_ref
    ),
    class = c("claris_manifold_index", "autolabeller_manifold_index")
  )
}

#' Inductive Out-of-Sample Cluster Projection & OOD Detection
#'
#' Projects unseen observations onto a fitted CLARIS manifold index in milliseconds
#' without refitting embeddings or XGBoost, returning predicted cluster, local neighbor
#' agreement, vote margin/entropy, projected bootstrap margin/stability, OOD density/bridge
#' scores, and an `is_ood` alert flag.
#' @param index A "claris_manifold_index" (or "consensus_result" with raw_df)
#' @param newdata New observations (same schema as training raw_df)
#' @param k_probe Number of manifold neighbors to probe (default 10)
#' @param bridge_ood_threshold Threshold on bridge_score for OOD flagging (default 1.25)
#' @param n_threads Number of threads for C++17 inductive projection (`NULL` = automatic)
#' @param exclude_self Logical; skip self index on leave-one-out training queries (default FALSE)
#' @return Tibble with predicted_cluster, neighbor_agreement, vote_margin, vote_entropy,
#'   projected_margin, projected_stability, log_core_dist, bridge_score, nearest_train_id,
#'   nearest_dist, is_ood
#' @export
predict_clusters_inductive <- function(
  index,
  newdata,
  k_probe = 10L,
  bridge_ood_threshold = 1.25,
  n_threads = NULL,
  exclude_self = FALSE
) {
  if (!ensure_manifold_bridge()) {
    stop("C++ manifold_bridge.cpp is required for predict_clusters_inductive().")
  }
  th <- .default_threads(n_threads)
  if (!inherits(index, c("claris_manifold_index", "autolabeller_manifold_index"))) {
    index <- build_manifold_index(index, n_threads = th)
  }

  sp_new <- extract_mixed_manifold_space(newdata, ref_spec = index$space_spec)
  q <- cpp_query_manifold_inductive(
    X_ref = index$X_ref,
    nom_slots_ref = index$nom_slots_ref,
    nom_rho_ref = index$nom_rho_ref,
    nu_nom = index$nu_nom,
    adj_offsets = index$adj_offsets,
    adj_ids = index$adj_ids,
    entry_seeds = index$entry_seeds,
    core_dist_ref = index$core_dist_ref,
    median_core = index$median_core,
    labels_ref = index$labels_ref,
    X_new = sp_new$X,
    nom_slots_new = sp_new$nom_slots,
    nom_rho_new = sp_new$nom_rho,
    k_probe = as.integer(k_probe),
    n_threads = th,
    margin_ref = index$margin_ref,
    stability_ref = index$stability_ref,
    exclude_self = isTRUE(exclude_self)
  )

  pred_lbl <- index$cluster_levels[pmax(1L, pmin(length(index$cluster_levels), q$predicted_cluster))]
  is_ood <- (q$bridge_score >= bridge_ood_threshold) | (q$log_core_dist > index$train_log_core_q95 * 1.5)

  dplyr::tibble(
    obs_id = seq_len(nrow(sp_new$X)),
    predicted_cluster = pred_lbl,
    neighbor_agreement = q$neighbor_agreement,
    vote_margin = q$vote_margin,
    vote_entropy = q$vote_entropy,
    projected_margin = q$projected_margin,
    projected_stability = q$projected_stability,
    log_core_dist = q$log_core_dist,
    bridge_score = q$bridge_score,
    nearest_train_id = q$nearest_id,
    nearest_dist = q$nearest_dist,
    is_ood = is_ood
  )
}

# --- Duty 6: Plotting, Hardened XGBoost Model & Contrastive Sibling TreeSHAP ---

#' Plot pairwise coordinates of a consensus clustering embedding
#' @param consensus Consensus result object
#' @param ncol Number of leading embedding dimensions to plot (default 2)
#' @return A GGally ggmatrix plot object
#' @export
plot_consensus <- function(consensus, ncol = 2) {
  if (!requireNamespace("GGally", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Packages 'GGally' and 'ggplot2' are required for plot_consensus().")
  }
  emb_df <- as.data.frame(as.matrix(consensus$emb))
  n_plot <- max(1L, min(as.integer(ncol), ncol(emb_df)))
  GGally::ggpairs(
    emb_df,
    columns = seq_len(n_plot),
    mapping = ggplot2::aes(colour = as.factor(consensus$clusters$cluster))
  )
}

extract_best_xgb_iteration_v2 <- function(cv_res, default = 10L) {
  best <- cv_res$best_iteration
  if (!is.null(best) && length(best) > 0L && is.finite(best[1L])) {
    return(as.integer(best[1L]))
  }
  if (!is.null(cv_res$early_stop$best_iteration) && length(cv_res$early_stop$best_iteration) > 0L) {
    return(as.integer(cv_res$early_stop$best_iteration[1L]))
  }
  eval_log <- cv_res$evaluation_log
  if (!is.null(eval_log) && nrow(eval_log) > 0L) {
    test_cols <- grep("^test_.*_mean$", colnames(eval_log), value = TRUE)
    if (length(test_cols) == 0L) {
      test_cols <- grep("^test_", colnames(eval_log), value = TRUE)
    }
    if (length(test_cols) > 0L) {
      best_row <- which.min(eval_log[[test_cols[1L]]])
      if (length(best_row) > 0L) {
        return(as.integer(eval_log$iter[best_row[1L]]))
      }
    }
  }
  as.integer(default)
}

#' Train hardened XGBoost multiclass classifier on cluster assignments
#' @param cl Consensus result object or cluster vector
#' @param newres Feature matrix, sparseMatrix, or data.frame
#' @return Trained `xgb.Booster` with `cluster_levels` attribute
#' @export
get_big_model_v2 <- function(cl, newres) {
  clusters <- if (inherits(cl, "consensus_result")) {
    cl$clusters$cluster
  } else if (is.data.frame(cl)) {
    cl$cluster
  } else {
    cl
  }

  mat <- to_numeric_matrix(newres)
  is_sp <- inherits(mat, "sparseMatrix")
  if (!is_sp) {
    storage.mode(mat) <- "double"
  }

  if (length(clusters) != nrow(mat)) {
    stop("Row count mismatch between cluster assignments and 'newres'.")
  }

  keep <- !is.na(clusters) & clusters != 0 & clusters != "0" & clusters != "Noise"
  if (sum(keep) < 2L) {
    stop("At least 2 non-noise observations are required to train XGBoost model.")
  }

  label_factor <- as.factor(clusters[keep])
  if (nlevels(label_factor) < 2L) {
    stop("At least 2 distinct non-noise clusters are required to train XGBoost classifier.")
  }

  filtered_mat <- mat[keep, , drop = FALSE]
  if (is_sp) {
    if (length(filtered_mat@x) > 0L && any(!is.finite(filtered_mat@x))) {
      filtered_mat@x[!is.finite(filtered_mat@x)] <- 0
    }
  } else {
    filtered_mat[!is.finite(filtered_mat)] <- NA_real_
  }

  param <- list(
    objective = "multi:softprob",
    eta = 0.35,
    max_delta_step = 1,
    max_depth = 6L,
    tree_method = "hist",
    subsample = 0.68,
    colsample_bytree = 0.68,
    num_class = nlevels(label_factor),
    eval_metric = "mlogloss",
    nthread = min(.default_threads(), 4L)
  )

  xgb_train_data <- xgboost::xgb.DMatrix(
    filtered_mat,
    label = as.integer(label_factor) - 1L,
    missing = NA
  )

  nfold <- min(5L, nrow(filtered_mat))
  xgboost.cv <- xgboost::xgb.cv(
    params = param,
    data = xgb_train_data,
    nfold = nfold,
    nrounds = 500L,
    early_stopping_rounds = 5L,
    verbose = FALSE
  )

  best_iteration <- extract_best_xgb_iteration_v2(xgboost.cv, default = 10L)
  xgb.model <- xgboost::xgb.train(
    params = param,
    data = xgb_train_data,
    nrounds = best_iteration,
    verbose = FALSE
  )

  attr(xgb.model, "cluster_levels") <- levels(label_factor)
  xgb.model
}

#' Alias for get_big_model_v2
#' @param cl Consensus result or cluster vector
#' @param newres Feature matrix, sparseMatrix, or data.frame
#' @return Trained xgboost Booster object
#' @export
get_big_model <- function(cl, newres) {
  get_big_model_v2(cl, newres)
}

#' Explain clusters with Global Multi-Class TreeSHAP & Contrastive Sibling TreeSHAP
#'
#' Global SHAP identifies macro features defining each cluster overall; Contrastive
#' Sibling SHAP trains lightweight binary XGBoost models between nearest-neighbor
#' cluster pairs to uncover the exact local micro-features separating sibling sub-clusters.
#' @param consensus Result from `claris()` or `resolve_consensus()` (or cluster vector when `raw_df` provided)
#' @param raw_df Original feature matrix or data.frame
#' @param top_n Number of top SHAP features to return per cluster / sibling pair
#' @return Object of class "cluster_shap_explanation"
#' @export
explain_clusters_shap <- function(consensus, raw_df = NULL, top_n = 5L) {
  if (inherits(consensus, c("claris_fit", "autolabeller_fit"))) {
    consensus <- consensus$consensus
  }
  if (is.null(raw_df) && is.list(consensus)) {
    raw_df <- consensus$raw_df
  }
  if (is.null(raw_df)) {
    stop("'raw_df' must be provided (or stored inside consensus$raw_df).")
  }

  clusters <- if (inherits(consensus, "consensus_result")) {
    consensus$clusters$cluster
  } else if (is.data.frame(consensus)) {
    consensus$cluster
  } else {
    consensus
  }

  mat <- to_numeric_matrix(raw_df)
  is_sp <- inherits(mat, "sparseMatrix")
  if (!is_sp) {
    storage.mode(mat) <- "double"
  }
  keep <- !is.na(clusters) & clusters != 0 & clusters != "0" & clusters != "Noise"
  mat_keep <- mat[keep, , drop = FALSE]
  if (is_sp) {
    if (length(mat_keep@x) > 0L && any(!is.finite(mat_keep@x))) {
      mat_keep@x[!is.finite(mat_keep@x)] <- 0
    }
  } else {
    mat_keep[!is.finite(mat_keep)] <- NA_real_
  }
  feat_names <- colnames(mat_keep)
  P <- ncol(mat_keep)

  xgb.model <- get_big_model_v2(clusters, mat)
  lvls <- attr(xgb.model, "cluster_levels")
  K <- length(lvls)
  cl_keep <- factor(clusters[keep], levels = lvls)

  # 1. Global Multi-Class TreeSHAP
  dmat_keep <- xgboost::xgb.DMatrix(mat_keep, missing = NA)
  shap_raw <- stats::predict(xgb.model, dmat_keep, predcontrib = TRUE)
  global_rows <- vector("list", K)

  for (c_idx in seq_len(K)) {
    rows_c <- which(as.integer(cl_keep) == c_idx)
    if (length(dim(shap_raw)) == 3L) {
      shap_c <- matrix(shap_raw[rows_c, c_idx, seq_len(P)], nrow = length(rows_c), ncol = P)
    } else {
      shap_c <- matrix(shap_raw[rows_c, seq_len(P)], nrow = length(rows_c), ncol = P)
    }
    mean_abs <- colMeans(abs(shap_c))
    mean_signed <- colMeans(shap_c)
    ord <- order(mean_abs, decreasing = TRUE)[seq_len(min(top_n, P))]
    global_rows[[c_idx]] <- dplyr::tibble(
      cluster = lvls[c_idx],
      rank = seq_along(ord),
      feature = feat_names[ord],
      mean_abs_shap = mean_abs[ord],
      mean_shap = mean_signed[ord]
    )
  }
  global_drivers <- do.call(rbind, global_rows)

  # 2. Contrastive Sibling TreeSHAP between nearest-neighbor cluster pairs
  mat_cent_src <- if (is_sp) mat_keep else local_scale_v2(mat_keep, mode = "robust", col_frac = 1.0)
  cents <- matrix(0, nrow = K, ncol = ncol(mat_cent_src))
  for (c_idx in seq_len(K)) {
    rows_c <- which(as.integer(cl_keep) == c_idx)
    cents[c_idx, ] <- if (is_sp) {
      as.numeric(Matrix::colMeans(mat_cent_src[rows_c, , drop = FALSE]))
    } else {
      colMeans(mat_cent_src[rows_c, , drop = FALSE], na.rm = TRUE)
    }
  }
  cent_dist <- as.matrix(stats::dist(cents))
  diag(cent_dist) <- Inf

  seen_pairs <- character(0)
  sib_rows <- list()
  for (c_idx in seq_len(K)) {
    s_idx <- which.min(cent_dist[c_idx, ])
    pair_key <- paste(min(c_idx, s_idx), max(c_idx, s_idx), sep = "_")
    if (pair_key %in% seen_pairs) {
      next
    }
    seen_pairs <- c(seen_pairs, pair_key)

    a_idx <- min(c_idx, s_idx)
    b_idx <- max(c_idx, s_idx)
    in_a <- which(as.integer(cl_keep) == a_idx)
    in_b <- which(as.integer(cl_keep) == b_idx)
    pair_rows <- c(in_a, in_b)
    y_pair <- c(rep(1L, length(in_a)), rep(0L, length(in_b)))
    mat_pair <- mat_keep[pair_rows, , drop = FALSE]

    dpair <- xgboost::xgb.DMatrix(mat_pair, label = y_pair, missing = NA)
    bst_pair <- xgboost::xgb.train(
      params = list(
        objective = "binary:logistic",
        max_depth = 3L,
        eta = 0.3,
        tree_method = "hist",
        subsample = 0.8,
        colsample_bytree = if (P > 100L) 0.5 else 0.8,
        eval_metric = "logloss",
        nthread = min(.default_threads(), 4L)
      ),
      data = dpair,
      nrounds = 25L,
      verbose = FALSE
    )

    pair_shap <- stats::predict(bst_pair, dpair, predcontrib = TRUE)[, seq_len(P), drop = FALSE]
    mean_abs <- colMeans(abs(pair_shap))
    mean_a <- colMeans(pair_shap[seq_along(in_a), , drop = FALSE])
    mean_b <- colMeans(pair_shap[(length(in_a) + 1L):nrow(pair_shap), , drop = FALSE])
    ord <- order(mean_abs, decreasing = TRUE)[seq_len(min(top_n, P))]

    sib_rows[[length(sib_rows) + 1L]] <- dplyr::tibble(
      pair = paste0(lvls[a_idx], " vs ", lvls[b_idx]),
      rank = seq_along(ord),
      feature = feat_names[ord],
      mean_abs_shap = mean_abs[ord],
      direction_diff = mean_a[ord] - mean_b[ord]
    )
  }
  sibling_drivers <- do.call(rbind, sib_rows)

  structure(
    list(
      global_drivers = global_drivers,
      sibling_drivers = sibling_drivers,
      model = xgb.model
    ),
    class = "cluster_shap_explanation"
  )
}

#' @export
print.cluster_shap_explanation <- function(x, top_k = 3L, ...) {
  cat("=== Global Cluster TreeSHAP Drivers (Top", top_k, "per Cluster) ===\n")
  g_sub <- x$global_drivers[x$global_drivers$rank <= top_k, , drop = FALSE]
  print(as.data.frame(g_sub), row.names = FALSE)
  cat("\n=== Contrastive Sibling TreeSHAP Drivers (Nearest-Neighbor Pairs) ===\n")
  s_sub <- x$sibling_drivers[x$sibling_drivers$rank <= top_k, , drop = FALSE]
  print(as.data.frame(s_sub), row.names = FALSE)
  invisible(x)
}

# --- Duty 7: Sparse HVG Selection, Bootstrap Stability & Auditable Rule Induction ---

#' Log-normalize a sparse count matrix (cells x genes) and select highly variable features
#'
#' Operates directly on nonzero slots of a Matrix::dgCMatrix without densifying.
#' @param counts Sparse Matrix (observations x features) of non-negative counts
#' @param n_top Number of highly variable features to retain
#' @param scale_factor Optional target library-size normalization factor. When
#'   `NULL` (default), uses `10000` (CP10K) for genome-scale matrices
#'   (`ncol(counts) >= 1000`) and the median positive library size for smaller
#'   targeted panels.
#' @param keep_features Optional character vector of feature names to retain if expressed
#' @return Normalized sparse dgCMatrix (observations x selected features)
#' @export
select_hvg_sparse <- function(counts, n_top = 2000L, scale_factor = NULL, keep_features = NULL) {
  sp <- methods::as(counts, "CsparseMatrix")
  if (is.null(colnames(sp))) {
    colnames(sp) <- paste0("V", seq_len(ncol(sp)))
  }

  lib_sz <- Matrix::rowSums(sp)
  eff_sf <- if (!is.null(scale_factor)) {
    as.numeric(scale_factor)
  } else if (ncol(sp) >= 1000L) {
    10000.0
  } else {
    pos_lib <- lib_sz[lib_sz > 0]
    if (length(pos_lib) > 0L) stats::median(pos_lib) else 100.0
  }
  inv_lib <- ifelse(lib_sz > 0, eff_sf / lib_sz, 0)
  X_lin <- Matrix::Diagonal(x = inv_lib) %*% sp
  X_lin <- methods::as(X_lin, "CsparseMatrix")
  if (!is.null(rownames(sp))) rownames(X_lin) <- rownames(sp)
  if (!is.null(colnames(sp))) colnames(X_lin) <- colnames(sp)
  X_lin@x <- pmax(0, X_lin@x)

  nz_counts <- Matrix::colSums(X_lin > 0)
  expr_idx <- which(nz_counts >= 3L)
  if (length(expr_idx) == 0L) {
    expr_idx <- seq_len(ncol(X_lin))
  }
  X_log <- X_lin[, expr_idx, drop = FALSE]
  X_log@x <- log1p(X_log@x)

  # Variance-stabilized log-Fano dispersion (Var_log / Mean_log):
  # suppresses ubiquitous high-mean housekeeping/ribosomal genes (q -> 1)
  # while preserving sharp lineage-specific and rare-subtype markers.
  mu_log <- as.numeric(Matrix::colMeans(X_log))
  X_sq <- X_log
  X_sq@x <- X_sq@x^2
  v_log <- pmax(0, as.numeric(Matrix::colMeans(X_sq)) - mu_log^2)
  disp <- v_log / pmax(mu_log, 1e-6)

  k_take <- min(as.integer(n_top), ncol(X_log))
  sel <- order(disp, decreasing = TRUE)[seq_len(k_take)]

  if (!is.null(keep_features) && length(keep_features) > 0L) {
    force_idx <- match(keep_features, colnames(X_log))
    force_idx <- force_idx[!is.na(force_idx)]
    sel <- sort(unique(c(sel, force_idx)))
  } else {
    sel <- sort(sel)
  }

  X_log[, sel, drop = FALSE]
}

#' Compute exact O(N * iter * K) leave-one-out per-observation bootstrap stability
#'
#' Quantifies how consistently each observation co-clusters with its own final cluster
#' across bootstrap iterations versus its strongest rival cluster, flagging transitional
#' or boundary observations without constructing an O(N^2) matrix.
#' @param consensus Result returned by `claris()` or `resolve_consensus()` (V1 or V2)
#' @param cluster_table Optional N x iter character matrix override
#' @param transition_threshold Stability margin below which an observation is flagged transitional
#' @return Object of class "cluster_stability"
#' @export
compute_cluster_stability <- function(consensus, cluster_table = NULL, transition_threshold = 0.25) {
  if (inherits(consensus, c("claris_fit", "autolabeller_fit"))) {
    consensus <- consensus$consensus
  }
  X <- if (!is.null(cluster_table)) as.matrix(cluster_table) else as.matrix(consensus$cluster_table)
  storage.mode(X) <- "character"
  clusters <- if (inherits(consensus, "consensus_result")) {
    consensus$clusters$cluster
  } else if (is.data.frame(consensus)) {
    consensus$cluster
  } else {
    consensus
  }

  N <- nrow(X)
  n_iter <- ncol(X)
  if (length(clusters) != N) {
    stop("Length of cluster assignments must match nrow(cluster_table).")
  }

  cl_chr <- as.character(clusters)
  valid_cl <- !is.na(cl_chr) & cl_chr != "0" & cl_chr != "Noise"
  lvls <- sort(unique(cl_chr[valid_cl]))
  K <- length(lvls)
  if (K < 1L) {
    stop("At least 1 non-noise cluster is required to compute stability.")
  }

  c_idx <- match(cl_chr, lvls)
  sum_aff <- matrix(0.0, nrow = N, ncol = K)
  cnt_aff <- matrix(0L, nrow = N, ncol = K)
  n_sampled <- integer(N)

  for (t in seq_len(n_iter)) {
    col_t <- X[, t]
    sampled_t <- which(!is.na(col_t) & col_t != "missing")
    if (length(sampled_t) == 0L) {
      next
    }
    n_sampled[sampled_t] <- n_sampled[sampled_t] + 1L

    # Count total sampled members per final cluster in iteration t
    valid_samp <- sampled_t[!is.na(c_idx[sampled_t])]
    if (length(valid_samp) == 0L) {
      next
    }
    N_tc <- tabulate(c_idx[valid_samp], nbins = K)

    # Map clean (non-Noise) labels in iteration t to compact integer IDs 1..L
    clean_mask <- col_t[sampled_t] != "Noise"
    clean_rows <- sampled_t[clean_mask]
    noise_rows <- sampled_t[!clean_mask]

    if (length(noise_rows) > 0L) {
      for (c in seq_len(K)) {
        den_n <- N_tc[c] - as.integer(!is.na(c_idx[noise_rows]) & c_idx[noise_rows] == c)
        pos_n <- den_n > 0L
        if (any(pos_n)) {
          cnt_aff[noise_rows[pos_n], c] <- cnt_aff[noise_rows[pos_n], c] + 1L
        }
      }
    }

    if (length(clean_rows) == 0L) {
      next
    }
    u_labs <- unique(col_t[clean_rows])
    L <- length(u_labs)
    l_id <- match(col_t[clean_rows], u_labs)

    # Build L x K contingency matrix for clean sampled rows with valid final cluster
    has_c <- !is.na(c_idx[clean_rows])
    tab_t <- matrix(0L, nrow = L, ncol = K)
    if (any(has_c)) {
      lin_k <- (c_idx[clean_rows[has_c]] - 1L) * L + l_id[has_c]
      tab_t[] <- tabulate(lin_k, nbins = L * K)
    }

    own_c <- c_idx[clean_rows]
    for (c in seq_len(K)) {
      is_own <- !is.na(own_c) & (own_c == c)
      den <- N_tc[c] - as.integer(is_own)
      pos <- den > 0L
      if (any(pos)) {
        idx_pos <- clean_rows[pos]
        num <- tab_t[l_id[pos], c] - as.integer(is_own[pos])
        sum_aff[idx_pos, c] <- sum_aff[idx_pos, c] + (num / den[pos])
        cnt_aff[idx_pos, c] <- cnt_aff[idx_pos, c] + 1L
      }
    }
  }

  aff <- ifelse(cnt_aff > 0L, sum_aff / pmax(1L, cnt_aff), NA_real_)
  stability <- rep(NA_real_, N)
  rival_cluster <- rep(NA_character_, N)
  rival_affinity <- rep(0.0, N)

  for (i in seq_len(N)) {
    ci <- c_idx[i]
    if (is.na(ci)) {
      next
    }
    stability[i] <- aff[i, ci]
    if (K > 1L) {
      r_vals <- aff[i, ]
      r_vals[ci] <- -Inf
      r_vals[!is.finite(r_vals)] <- -Inf
      best_r <- which.max(r_vals)
      if (length(best_r) == 1L && is.finite(r_vals[best_r])) {
        rival_cluster[i] <- lvls[best_r]
        rival_affinity[i] <- r_vals[best_r]
      }
    }
  }

  margin <- stability - rival_affinity
  is_trans <- !is.na(margin) & (margin < transition_threshold)

  obs_tbl <- dplyr::tibble(
    obs_id = seq_len(N),
    cluster = cl_chr,
    n_sampled = n_sampled,
    stability = stability,
    rival_cluster = rival_cluster,
    rival_affinity = rival_affinity,
    margin = margin,
    is_transitional = is_trans
  )

  sum_rows <- vector("list", K)
  for (c in seq_len(K)) {
    sub_o <- obs_tbl[obs_tbl$cluster == lvls[c], , drop = FALSE]
    r_tab <- table(sub_o$rival_cluster[!is.na(sub_o$rival_cluster)])
    top_r <- if (length(r_tab) > 0L) names(r_tab)[which.max(r_tab)] else NA_character_
    sum_rows[[c]] <- dplyr::tibble(
      cluster = lvls[c],
      n = nrow(sub_o),
      mean_stability = mean(sub_o$stability, na.rm = TRUE),
      median_margin = stats::median(sub_o$margin, na.rm = TRUE),
      pct_transitional = 100.0 * mean(sub_o$is_transitional, na.rm = TRUE),
      top_rival = top_r
    )
  }
  cluster_summary <- do.call(rbind, sum_rows)

  structure(
    list(
      obs = obs_tbl,
      cluster_summary = cluster_summary,
      affinity_matrix = aff,
      cluster_levels = lvls
    ),
    class = "cluster_stability"
  )
}

#' @export
print.cluster_stability <- function(x, ...) {
  cat("=== Per-Cluster Bootstrap Stability Summary ===\n")
  df_p <- as.data.frame(x$cluster_summary)
  df_p$mean_stability <- round(df_p$mean_stability, 4L)
  df_p$median_margin <- round(df_p$median_margin, 4L)
  df_p$pct_transitional <- round(df_p$pct_transitional, 1L)
  print(df_p, row.names = FALSE)
  invisible(x)
}

#' Audit whether a numeric rule split is a sharp local discontinuity ("cliff") vs. a smooth gradient
#'
#' Performs a Bonferroni-adjusted OOF fold-support and local adjacent-boundary jump test:
#' (1) Checks K-fold stratified OOF log-loss gain consistency (`fold_support`).
#' (2) Compares the immediate positive-rate jump across the threshold against the
#'     within-side smooth drift (`cliff_ratio`). True binary switches yield high
#'     cliff_ratio (>= 2.0) and strong fold support; smooth gradient cuts yield low cliff_ratio.
#' @param x_col Numeric feature vector
#' @param y_bin Binary 0/1 cluster indicator vector
#' @param threshold Numeric split threshold
#' @param k_folds Number of stratified folds for OOF support check (default 5)
#' @param n_features Number of candidate features for Bonferroni log-loss floor (default 1)
#' @return List with `is_sharp_cliff`, `cliff_ratio`, `local_jump`, `within_drift`, `folds_pos`, `fold_support`, `oof_gain`
#' @export
audit_rule_cliff <- function(x_col, y_bin, threshold, k_folds = 5L, n_features = 1L) {
  x <- as.numeric(x_col)
  y <- as.integer(y_bin)
  fin <- is.finite(x) & !is.na(y)
  x <- x[fin]
  y <- y[fin]
  n <- length(x)
  n_pos <- sum(y == 1L)
  n_neg <- n - n_pos

  if (n < 10L || n_pos < 2L || n_neg < 2L || !is.finite(threshold)) {
    return(list(
      is_sharp_cliff = FALSE, cliff_ratio = 0.0, local_jump = 0.0,
      within_drift = 0.0, folds_pos = 0L, fold_support = "0/0", oof_gain = 0.0
    ))
  }

  # 1. Stratified K-fold OOF binary log-loss gain
  kf <- max(2L, min(as.integer(k_folds), n_pos, n_neg))
  fold_id <- integer(n)
  pos_idx <- which(y == 1L)
  neg_idx <- which(y == 0L)
  fold_id[pos_idx] <- rep(seq_len(kf), length.out = length(pos_idx))
  fold_id[neg_idx] <- rep(seq_len(kf), length.out = length(neg_idx))

  eps <- 1e-6
  fold_gains <- numeric(kf)
  for (f in seq_len(kf)) {
    tr <- fold_id != f
    va <- !tr
    y_tr <- y[tr]
    y_va <- y[va]
    p0 <- (sum(y_tr) + 0.5) / (length(y_tr) + 1.0)
    is_r_tr <- x[tr] >= threshold
    is_r_va <- x[va] >= threshold
    n_l <- sum(!is_r_tr)
    n_r <- sum(is_r_tr)
    p_l <- if (n_l > 0L) (sum(y_tr[!is_r_tr]) + 0.5) / (n_l + 1.0) else p0
    p_r <- if (n_r > 0L) (sum(y_tr[is_r_tr]) + 0.5) / (n_r + 1.0) else p0
    p_hat <- ifelse(is_r_va, p_r, p_l)
    p_hat <- pmax(eps, pmin(1.0 - eps, p_hat))
    p0_c <- max(eps, min(1.0 - eps, p0))
    ll_null <- -mean(y_va * log(p0_c) + (1L - y_va) * log(1.0 - p0_c))
    ll_split <- -mean(y_va * log(p_hat) + (1L - y_va) * log(1.0 - p_hat))
    fold_gains[f] <- ll_null - ll_split
  }

  bonf_floor <- max(1e-4, 0.25 * log(max(2.0, as.numeric(n_features))) / max(20.0, as.numeric(n)))
  folds_pos <- sum(fold_gains > bonf_floor)
  oof_gain <- mean(fold_gains)

  # 2. Local adjacent-boundary jump vs within-side smooth drift
  l_idx <- which(x < threshold)
  r_idx <- which(x >= threshold)
  if (length(l_idx) < 2L || length(r_idx) < 2L) {
    return(list(
      is_sharp_cliff = FALSE, cliff_ratio = 0.0, local_jump = 0.0,
      within_drift = 0.0, folds_pos = as.integer(folds_pos),
      fold_support = sprintf("%d/%d", folds_pos, kf), oof_gain = oof_gain
    ))
  }

  # Sort each side by distance from threshold
  l_ord <- l_idx[order(threshold - x[l_idx])]
  r_ord <- r_idx[order(x[r_idx] - threshold)]

  # Local band = closest 25% of each side (min 3, max 100); far band = remaining 75%
  k_l <- min(length(l_ord), max(3L, min(100L, as.integer(ceiling(0.25 * length(l_ord))))))
  k_r <- min(length(r_ord), max(3L, min(100L, as.integer(ceiling(0.25 * length(r_ord))))))

  # If left side is dominated by a heavy point mass (e.g., exact 0 in sparse RNA-seq), include whole mass
  l_near_y <- y[l_ord[seq_len(k_l)]]
  r_near_y <- y[r_ord[seq_len(k_r)]]
  local_jump <- abs(mean(r_near_y) - mean(l_near_y))

  drift_l <- if (length(l_ord) > k_l) {
    abs(mean(l_near_y) - mean(y[l_ord[(k_l + 1L):length(l_ord)]]))
  } else {
    0.0
  }
  drift_r <- if (length(r_ord) > k_r) {
    abs(mean(r_near_y) - mean(y[r_ord[(k_r + 1L):length(r_ord)]]))
  } else {
    0.0
  }
  within_drift <- 0.5 * (drift_l + drift_r)
  cliff_ratio <- local_jump / (within_drift + 0.05)

  is_sharp <- (folds_pos >= max(2L, kf - 1L)) &&
    (oof_gain > bonf_floor) &&
    (local_jump >= 0.25) &&
    (cliff_ratio >= 2.0)

  list(
    is_sharp_cliff = is_sharp,
    cliff_ratio = cliff_ratio,
    local_jump = local_jump,
    within_drift = within_drift,
    folds_pos = as.integer(folds_pos),
    fold_support = sprintf("%d/%d", folds_pos, kf),
    oof_gain = oof_gain
  )
}

#' Exact 1D Fisher Target-Ordered Categorical Subset Split for Nominal Columns (<= 64 levels)
#'
#' Sorts nominal levels by empirical cluster rate and scans all O(L) prefix/suffix subsets
#' to find the optimal auditable categorical rule `col IN {lev_a, lev_b}` maximizing F1.
#' @param cat_vec Factor or character vector
#' @param col_name Feature column name
#' @param y_bin Binary 0/1 cluster indicator
#' @param min_support Minimum matched observations (default 5)
#' @return Best rule list (or NULL if degenerate)
#' @export
find_best_fisher_cat_rule <- function(cat_vec, col_name, y_bin, min_support = 5L) {
  ch <- as.character(cat_vec)
  valid <- !is.na(ch) & nzchar(ch)
  if (sum(valid) < min_support) return(NULL)
  lvls <- sort(unique(ch[valid]))
  L <- length(lvls)
  if (L < 2L || L > 64L) return(NULL)

  idx <- match(ch, lvls)
  n_tot <- tabulate(idx[valid], nbins = L)
  n_pos_l <- tabulate(idx[valid & y_bin == 1L], nbins = L)
  rates <- (n_pos_l + 0.25) / (n_tot + 0.5)
  ord <- order(rates, decreasing = TRUE)

  n_pos_all <- sum(y_bin == 1L)
  best <- NULL
  best_f1 <- -1.0

  cum_tp <- 0L
  cum_sup <- 0L
  for (m in seq_len(L - 1L)) {
    k_i <- ord[m]
    cum_tp <- cum_tp + n_pos_l[k_i]
    cum_sup <- cum_sup + n_tot[k_i]
    if (cum_sup < min_support) next
    prec <- cum_tp / cum_sup
    rec <- if (n_pos_all > 0L) cum_tp / n_pos_all else 0.0
    f1 <- if ((prec + rec) > 0) (2.0 * prec * rec) / (prec + rec) else 0.0
    if (f1 > best_f1) {
      best_f1 <- f1
      sel_lvls <- lvls[ord[seq_len(m)]]
      rule_s <- if (length(sel_lvls) == 1L) {
        sprintf("%s == '%s'", col_name, sel_lvls[1L])
      } else if (length(sel_lvls) <= 4L) {
        sprintf("%s IN {%s}", col_name, paste(sel_lvls, collapse = ", "))
      } else {
        sprintf("%s IN {%s, +%d more}", col_name, paste(sel_lvls[1:3], collapse = ", "), length(sel_lvls) - 3L)
      }
      best <- list(
        rule = rule_s,
        precision = prec,
        recall = rec,
        f1 = f1,
        support = cum_sup,
        primary_feat = col_name,
        primary_split = NA_real_,
        is_categorical = TRUE
      )
    }
  }
  best
}

# Helper to parse 1-tree XGBoost paths and evaluate conjunctive rules on dense or sparse mat
parse_single_tree_rules <- function(bst, mat, y_bin, min_support = 5L) {
  dt <- as.data.frame(xgboost::xgb.model.dt.tree(model = bst))
  if (nrow(dt) <= 1L) {
    return(list(
      rule = "(unsplit)", precision = mean(y_bin), recall = 1.0,
      f1 = 2 * mean(y_bin) / (1 + mean(y_bin)), support = length(y_bin),
      primary_feat = NA_character_, primary_split = NA_real_, is_categorical = FALSE
    ))
  }

  # Recursive DFS collecting root-to-leaf conditions
  paths <- list()
  walk_tree <- function(node_id, conds) {
    row_i <- which(dt$ID == node_id)[1L]
    if (is.na(row_i)) return(invisible(NULL))
    feat <- as.character(dt$Feature[row_i])
    if (feat == "Leaf") {
      paths[[length(paths) + 1L]] <<- list(conds = conds, quality = as.numeric(dt$Quality[row_i]))
      return(invisible(NULL))
    }
    sp <- as.numeric(dt$Split[row_i])
    yes_id <- as.character(dt$Yes[row_i])
    no_id <- as.character(dt$No[row_i])
    miss_id <- as.character(dt$Missing[row_i])

    c_yes <- c(conds, list(list(feat = feat, op = "<", split = sp, miss = identical(miss_id, yes_id))))
    c_no <- c(conds, list(list(feat = feat, op = ">=", split = sp, miss = identical(miss_id, no_id))))
    walk_tree(yes_id, c_yes)
    walk_tree(no_id, c_no)
  }
  walk_tree(as.character(dt$ID[1L]), list())

  n_pos <- sum(y_bin == 1L)
  best <- NULL
  best_score <- -1.0
  fallback <- NULL
  fallback_score <- -1.0

  for (p_obj in paths) {
    conds <- p_obj$conds
    if (length(conds) == 0L) next
    mask <- rep(TRUE, nrow(mat))
    for (cd in conds) {
      col_v <- as.numeric(mat[, cd$feat])
      na_v <- is.na(col_v)
      ok <- if (cd$op == "<") {
        (!na_v & col_v < cd$split) | (na_v & cd$miss)
      } else {
        (!na_v & col_v >= cd$split) | (na_v & cd$miss)
      }
      mask <- mask & ok
    }
    sup <- sum(mask)
    tp <- sum(mask & (y_bin == 1L))
    prec <- if (sup > 0L) tp / sup else 0.0
    rec <- if (n_pos > 0L) tp / n_pos else 0.0
    f1 <- if ((prec + rec) > 0) (2.0 * prec * rec) / (prec + rec) else 0.0

    # Simplify redundant bounds per feature for readability
    feats_u <- unique(vapply(conds, `[[`, character(1L), "feat"))
    parts <- character(0)
    for (fu in feats_u) {
      sub_c <- Filter(function(z) z$feat == fu, conds)
      lt_vals <- vapply(Filter(function(z) z$op == "<", sub_c), `[[`, numeric(1L), "split")
      ge_vals <- vapply(Filter(function(z) z$op == ">=", sub_c), `[[`, numeric(1L), "split")
      if (length(ge_vals) > 0L) {
        parts <- c(parts, sprintf("%s >= %.3g", fu, max(ge_vals)))
      }
      if (length(lt_vals) > 0L) {
        parts <- c(parts, sprintf("%s < %.3g", fu, min(lt_vals)))
      }
    }
    rule_str <- paste(parts, collapse = " AND ")
    cand <- list(
      rule = rule_str,
      precision = prec,
      recall = rec,
      f1 = f1,
      support = sup,
      primary_feat = conds[[1L]]$feat,
      primary_split = conds[[1L]]$split,
      is_categorical = FALSE
    )

    if (f1 > fallback_score) {
      fallback_score <- f1
      fallback <- cand
    }
    if (sup >= min_support && f1 > best_score) {
      best_score <- f1
      best <- cand
    }
  }

  if (!is.null(best)) best else fallback
}

# Monotone-scale-invariant within-cell percentile rank transform in [0, 1].
# Preserves sparsity on dgCMatrix (exact zeros stay 0; positive entries mapped to
# within-cell percentile rank among all panel features).
transform_within_cell_rank <- function(mat) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  if (n_rows == 0L || n_cols == 0L) return(mat)

  if (inherits(mat, "sparseMatrix")) {
    rmat <- methods::as(mat, "RsparseMatrix")
    p <- rmat@p
    x <- as.numeric(rmat@x)
    for (i in seq_len(n_rows)) {
      start <- p[i] + 1L
      end <- p[i + 1L]
      if (start <= end) {
        idx <- start:end
        v <- x[idx]
        pos <- which(v > 0)
        if (length(pos) == length(v)) {
          n_zero <- n_cols - length(v)
          x[idx] <- (rank(v, ties.method = "average") + n_zero) / n_cols
        } else {
          # Handle rare sparse matrices with negative entries faithfully
          full_v <- numeric(n_cols)
          full_v[rmat@j[idx] + 1L] <- v
          rk <- rank(full_v, ties.method = "average") / n_cols
          x[idx] <- rk[rmat@j[idx] + 1L]
        }
      }
    }
    rmat@x <- x
    out <- methods::as(rmat, "CsparseMatrix")
    rownames(out) <- rownames(mat)
    colnames(out) <- colnames(mat)
    return(out)
  }

  out <- matrix(NA_real_, nrow = n_rows, ncol = n_cols, dimnames = dimnames(mat))
  for (i in seq_len(n_rows)) {
    v <- mat[i, ]
    fin <- is.finite(v)
    if (!any(fin)) next
    vf <- v[fin]
    if (all(vf >= 0)) {
      nz <- which(vf > 0)
      n_tot <- length(vf)
      res_v <- numeric(n_tot)
      if (length(nz) > 0L) {
        n_zero <- n_tot - length(nz)
        res_v[nz] <- (rank(vf[nz], ties.method = "average") + n_zero) / n_tot
      }
      out[i, fin] <- res_v
    } else {
      out[i, fin] <- rank(vf, ties.method = "average") / length(vf)
    }
  }
  out
}

#' Extract concise, auditable IF-THEN feature rules per cluster in original or rank units
#'
#' Fits shallow class-balanced binary decision trees (works natively on dense and sparse dgCMatrix),
#' competes exact 1D Fisher target-ordered categorical subset rules on nominal columns (<= 64 levels),
#' and audits every primary numeric threshold with the local-boundary cliff test (`is_sharp_cliff`,
#' `cliff_ratio`, `fold_support`) to separate crisp biological switches from smooth gradient cutpoints.
#' @param consensus Result returned by `claris()` or `resolve_consensus()` (or cluster vector when `raw_df` provided)
#' @param raw_df Original feature matrix, sparse dgCMatrix, or data.frame
#' @param max_depth Maximum number of conjunctive conditions per rule (default 2)
#' @param min_support Minimum observations matched by a rule (default 5)
#' @param audit_cliffs Logical; run local-boundary cliff & fold-support audit (default TRUE)
#' @param rule_scale Feature scale used during rule induction: `"raw"` (default, native
#'   feature units) or `"within_cell_rank"` (within-observation `[0, 1]` percentile ranks,
#'   invariant to any monotone per-cell scaling such as `CP1K` / `CP10K` / `CP100K` for
#'   cross-pipeline rule transfer without affecting clustering).
#' @return Object of class "cluster_rules"
#' @export
extract_cluster_rules <- function(
  consensus,
  raw_df = NULL,
  max_depth = 2L,
  min_support = 5L,
  audit_cliffs = TRUE,
  rule_scale = c("raw", "within_cell_rank")
) {
  rule_scale <- match.arg(rule_scale)
  if (inherits(consensus, c("claris_fit", "autolabeller_fit"))) {
    consensus <- consensus$consensus
  }
  if (is.null(raw_df) && is.list(consensus)) {
    raw_df <- consensus$raw_df
  }
  if (is.null(raw_df)) {
    stop("'raw_df' must be provided (or stored inside consensus$raw_df).")
  }

  clusters <- if (inherits(consensus, "consensus_result")) {
    consensus$clusters$cluster
  } else if (is.data.frame(consensus)) {
    consensus$cluster
  } else {
    consensus
  }

  # Detect native nominal columns if raw_df is a mixed data.frame
  cat_cols_df <- list()
  if (is.data.frame(raw_df)) {
    for (nm in colnames(raw_df)) {
      v <- raw_df[[nm]]
      if (is.factor(v) || is.character(v)) {
        cat_cols_df[[nm]] <- v
      }
    }
  }

  mat <- to_numeric_matrix(raw_df)
  is_sp <- inherits(mat, "sparseMatrix")
  if (!is_sp) {
    storage.mode(mat) <- "double"
  }
  keep <- !is.na(clusters) & clusters != 0 & clusters != "0" & clusters != "Noise"
  mat_keep <- mat[keep, , drop = FALSE]
  if (is_sp) {
    if (length(mat_keep@x) > 0L && any(!is.finite(mat_keep@x))) {
      mat_keep@x[!is.finite(mat_keep@x)] <- 0
    }
  } else {
    mat_keep[!is.finite(mat_keep)] <- NA_real_
  }
  if (identical(rule_scale, "within_cell_rank")) {
    mat_keep <- transform_within_cell_rank(mat_keep)
  }

  cl_keep <- as.character(clusters[keep])
  lvls <- sort(unique(cl_keep))
  K <- length(lvls)
  rows <- vector("list", K)

  for (c_idx in seq_len(K)) {
    c_lbl <- lvls[c_idx]
    y_bin <- as.integer(cl_keep == c_lbl)
    n_pos <- sum(y_bin == 1L)
    n_neg <- length(y_bin) - n_pos

    if (is_sp) {
      # Densify only top discriminative columns so implicit 0s are explicit numeric 0.0 (not Missing)
      mu_pos <- as.numeric(Matrix::colMeans(mat_keep[y_bin == 1L, , drop = FALSE]))
      mu_neg <- as.numeric(Matrix::colMeans(mat_keep[y_bin == 0L, , drop = FALSE]))
      top_c <- order(abs(mu_pos - mu_neg), decreasing = TRUE)[seq_len(min(150L, ncol(mat_keep)))]
      mat_fit <- as.matrix(mat_keep[, top_c, drop = FALSE])
    } else {
      mat_fit <- mat_keep
    }

    dtr <- xgboost::xgb.DMatrix(mat_fit, label = y_bin, missing = NA)
    bst <- xgboost::xgb.train(
      params = list(
        objective = "binary:logistic",
        max_depth = as.integer(max_depth),
        eta = 1.0,
        min_child_weight = 1.0,
        reg_lambda = 0.01,
        scale_pos_weight = n_neg / max(1L, n_pos),
        tree_method = "hist",
        eval_metric = "logloss",
        nthread = min(.default_threads(), 4L)
      ),
      data = dtr,
      nrounds = 1L,
      verbose = FALSE
    )

    eff_min_sup <- min(as.integer(min_support), max(1L, as.integer(floor(n_pos * 0.5))))
    r_obj <- parse_single_tree_rules(bst, mat_fit, y_bin, min_support = eff_min_sup)

    # Compete exact 1D Fisher target-ordered categorical subset rules on nominal columns
    # Prefer concise 1-clause Fisher subset rule on ties (replaces verbose _lev_x_ dummy chains)
    if (length(cat_cols_df) > 0L) {
      for (nm in names(cat_cols_df)) {
        f_rule <- find_best_fisher_cat_rule(cat_cols_df[[nm]][keep], nm, y_bin, min_support = eff_min_sup)
        if (!is.null(f_rule) && (f_rule$f1 > r_obj$f1 + 1e-6 ||
            (abs(f_rule$f1 - r_obj$f1) <= 1e-6 && grepl("_lev_x_", r_obj$rule, fixed = TRUE)))) {
          r_obj <- f_rule
        }
      }
    }

    # Audit primary split with local-boundary cliff test
    is_sharp <- NA
    c_ratio <- NA_real_
    f_sup <- NA_character_
    if (isTRUE(audit_cliffs)) {
      if (isTRUE(r_obj$is_categorical)) {
        # Categorical exact subset split is inherently discrete when precision & recall are strong
        is_sharp <- (r_obj$f1 >= 0.70)
        c_ratio <- if (r_obj$precision > 0) r_obj$precision / max(0.05, 1.0 - r_obj$precision) else 0.0
        f_sup <- "cat"
      } else if (!is.na(r_obj$primary_feat) && r_obj$primary_feat %in% colnames(mat_fit) && is.finite(r_obj$primary_split)) {
        aud <- audit_rule_cliff(
          x_col = mat_fit[, r_obj$primary_feat],
          y_bin = y_bin,
          threshold = r_obj$primary_split,
          k_folds = 5L,
          n_features = ncol(mat_keep)
        )
        is_sharp <- aud$is_sharp_cliff
        c_ratio <- aud$cliff_ratio
        f_sup <- aud$fold_support
      }
    }

    rows[[c_idx]] <- dplyr::tibble(
      cluster = c_lbl,
      n_cluster = n_pos,
      rule = r_obj$rule,
      precision = r_obj$precision,
      recall = r_obj$recall,
      f1 = r_obj$f1,
      support = r_obj$support,
      is_sharp_cliff = is_sharp,
      cliff_ratio = c_ratio,
      fold_support = f_sup
    )
  }

  structure(
    list(rules = do.call(rbind, rows), rule_scale = rule_scale),
    class = "cluster_rules"
  )
}

#' @export
print.cluster_rules <- function(x, ...) {
  sc <- if (!is.null(x$rule_scale)) x$rule_scale else "raw"
  cat(sprintf("=== Induced Cluster IF-THEN Rules (scale: %s) ===\n", sc))
  df_r <- as.data.frame(x$rules)
  df_r$precision <- round(df_r$precision, 3L)
  df_r$recall <- round(df_r$recall, 3L)
  df_r$f1 <- round(df_r$f1, 3L)
  if ("cliff_ratio" %in% colnames(df_r)) {
    df_r$cliff_ratio <- round(df_r$cliff_ratio, 2L)
  }
  print(df_r, right = FALSE, row.names = FALSE)
  invisible(x)
}

# S3 methods are registered via roxygen2 @export tags in NAMESPACE.
