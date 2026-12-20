# General Visualizers for CLARIS Fit Objects
# 1. plot.claris_fit(): publication-ready plots (embedding, stability, rules, barriers, shap)
#    using ggplot2 when available, with clean base-R graphics fallback.
# 2. claris_report(): standalone offline interactive HTML explorer for ANY claris_fit.

# Internal helper: extract clean 2D coordinates from any consensus embedding (N x D)
.extract_2d_coords <- function(emb) {
  M <- as.matrix(emb)
  storage.mode(M) <- "double"
  M[!is.finite(M)] <- 0
  if (ncol(M) <= 1L) {
    return(cbind(Dim1 = M[, 1L], Dim2 = rep(0, nrow(M))))
  }
  if (ncol(M) == 2L) {
    colnames(M) <- c("Dim1", "Dim2")
    return(M)
  }
  # Project >2D consensus coordinates cleanly to 2D via centered SVD (deterministic, fast)
  mu <- colMeans(M)
  Mc <- sweep(M, 2L, mu, "-")
  sv <- svd(Mc, nu = 2L, nv = 2L)
  coords <- sweep(sv$u[, 1:2, drop = FALSE], 2L, sv$d[1:2], "*")
  colnames(coords) <- c("Dim1", "Dim2")
  coords
}

# Internal zero-dependency JSON serializer (avoids adding jsonlite to Imports)
.to_json_lite <- function(x) {
  if (is.null(x)) return("null")
  if (is.logical(x) && length(x) == 1L) {
    return(if (is.na(x)) "null" else if (x) "true" else "false")
  }
  if (is.numeric(x) && length(x) == 1L) {
    return(if (!is.finite(x)) "null" else formatC(x, digits = 6L, format = "g"))
  }
  if (is.character(x) && length(x) == 1L) {
    if (is.na(x)) return("null")
    s <- gsub("\\\\", "\\\\\\\\", x)
    s <- gsub("\"", "\\\\\"", s)
    s <- gsub("\n", "\\\\n", s, fixed = TRUE)
    s <- gsub("\r", "\\\\r", s, fixed = TRUE)
    s <- gsub("\t", "\\\\t", s, fixed = TRUE)
    s <- gsub("</", "<\\/", s, fixed = TRUE)
    return(paste0("\"", s, "\""))
  }
  if (is.data.frame(x)) {
    n <- nrow(x)
    if (n == 0L) return("[]")
    cn <- colnames(x)
    rows <- vapply(seq_len(n), function(i) {
      fields <- vapply(seq_along(cn), function(j) {
        paste0(.to_json_lite(cn[j]), ":", .to_json_lite(x[[j]][i]))
      }, character(1L))
      paste0("{", paste(fields, collapse = ","), "}")
    }, character(1L))
    return(paste0("[", paste(rows, collapse = ","), "]"))
  }
  if (is.matrix(x)) {
    rows <- vapply(seq_len(nrow(x)), function(i) {
      vals <- vapply(seq_len(ncol(x)), function(j) .to_json_lite(x[i, j]), character(1L))
      paste0("[", paste(vals, collapse = ","), "]")
    }, character(1L))
    return(paste0("[", paste(rows, collapse = ","), "]"))
  }
  if (is.list(x)) {
    nms <- names(x)
    if (!is.null(nms) && all(nzchar(nms))) {
      fields <- vapply(seq_along(x), function(i) {
        paste0(.to_json_lite(nms[i]), ":", .to_json_lite(x[[i]]))
      }, character(1L))
      return(paste0("{", paste(fields, collapse = ","), "}"))
    }
    vals <- vapply(x, .to_json_lite, character(1L))
    return(paste0("[", paste(vals, collapse = ","), "]"))
  }
  # Atomic vector of length != 1
  if (length(x) == 0L) return("[]")
  vals <- vapply(seq_along(x), function(i) .to_json_lite(x[i]), character(1L))
  paste0("[", paste(vals, collapse = ","), "]")
}

.escape_html <- function(x) {
  s <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  s <- gsub("<", "&lt;", s, fixed = TRUE)
  s <- gsub(">", "&gt;", s, fixed = TRUE)
  s <- gsub("\"", "&quot;", s, fixed = TRUE)
  gsub("'", "&#39;", s, fixed = TRUE)
}

.fmt_cl_label <- function(x) {
  s <- as.character(x)
  ifelse(grepl("^[0-9]+$", s), paste0("C", s), s)
}

#' Plot Diagnostics and Explanations for a CLARIS Fit
#'
#' General-purpose visualizer for any `"claris_fit"` (or `"autolabeller_fit"`)
#' object. Uses `ggplot2` when installed and falls back cleanly to base R
#' graphics.
#'
#' @param x A `"claris_fit"` object returned by `claris()` (or `"autolabeller_fit"`).
#' @param type Visualization type:
#'   - `"embedding"`: 2D consensus embedding colored by cluster, margin, stability,
#'     or transitional status, with optional top-rival topology bridges.
#'   - `"stability"`: Per-cluster median bootstrap margin & mean stability summary.
#'   - `"rules"`: Induced IF-THEN biomarker rule F1 & cliff-audit summary.
#'   - `"barriers"`: Heatmap of inter-cluster C++ Genie-MST LCA barrier heights.
#'   - `"shap"`: Top Global TreeSHAP feature drivers per cluster.
#' @param color_by For `type = "embedding"`, color aesthetic: `"cluster"` (default),
#'   `"margin"`, `"stability"`, or `"transitional"`.
#' @param show_rivals Logical; draw dashed edges connecting each cluster centroid to
#'   its `top_rival` when `type = "embedding"` (default `TRUE`).
#' @param transition_threshold Margin threshold reference line for `type = "stability"`
#'   (default `0.25`).
#' @param top_n Maximum features per cluster when `type = "shap"` (default `3L`).
#' @param ... Unused.
#' @return A `ggplot` object when `ggplot2` is installed, or invisible `x` in base R mode.
#' @export
plot.claris_fit <- function(
  x,
  type = c("embedding", "stability", "rules", "barriers", "shap"),
  color_by = c("cluster", "margin", "stability", "transitional"),
  show_rivals = TRUE,
  transition_threshold = 0.25,
  top_n = 3L,
  ...
) {
  type <- match.arg(type)
  color_by <- match.arg(color_by)
  has_gg <- requireNamespace("ggplot2", quietly = TRUE)

  if (type == "embedding") {
    coords <- .extract_2d_coords(x$consensus$emb)
    cl_chr <- as.character(x$clusters)
    df_p <- data.frame(
      Dim1 = coords[, 1L],
      Dim2 = coords[, 2L],
      cluster = factor(cl_chr, levels = sort(unique(cl_chr))),
      stringsAsFactors = FALSE
    )
    if (!is.null(x$stability)) {
      df_p$margin <- x$stability$obs$margin
      df_p$stability <- x$stability$obs$stability
      df_p$transitional <- ifelse(x$stability$obs$is_transitional, "Transitional", "Crisp Core")
    } else if (color_by != "cluster") {
      stop("color_by = '", color_by, "' requires stability; fit with compute_stability = TRUE.")
    }

    # Centroids and optional top-rival edges
    lvls <- levels(df_p$cluster)
    cents <- data.frame(
      cluster = lvls,
      Dim1 = vapply(lvls, function(l) stats::median(df_p$Dim1[df_p$cluster == l]), numeric(1L)),
      Dim2 = vapply(lvls, function(l) stats::median(df_p$Dim2[df_p$cluster == l]), numeric(1L)),
      n = vapply(lvls, function(l) sum(df_p$cluster == l), integer(1L)),
      stringsAsFactors = FALSE
    )
    cents$label <- paste0(.fmt_cl_label(cents$cluster), " (n=", cents$n, ")")

    rival_edges <- NULL
    if (isTRUE(show_rivals) && !is.null(x$stability)) {
      cs <- x$stability$cluster_summary
      if (!is.null(cs) && "top_rival" %in% colnames(cs)) {
        e_rows <- lapply(seq_len(nrow(cs)), function(i) {
          c1 <- as.character(cs$cluster[i])
          c2 <- as.character(cs$top_rival[i])
          i1 <- match(c1, cents$cluster)
          i2 <- match(c2, cents$cluster)
          if (is.na(i1) || is.na(i2) || i1 == i2) return(NULL)
          data.frame(
            x = cents$Dim1[i1], y = cents$Dim2[i1],
            xend = cents$Dim1[i2], yend = cents$Dim2[i2]
          )
        })
        e_rows <- Filter(Negate(is.null), e_rows)
        if (length(e_rows) > 0L) rival_edges <- do.call(rbind, e_rows)
      }
    }

    if (has_gg) {
      aes_col <- switch(
        color_by,
        cluster = ggplot2::aes(x = Dim1, y = Dim2, colour = cluster),
        margin = ggplot2::aes(x = Dim1, y = Dim2, colour = margin),
        stability = ggplot2::aes(x = Dim1, y = Dim2, colour = stability),
        transitional = ggplot2::aes(x = Dim1, y = Dim2, colour = transitional)
      )
      p <- ggplot2::ggplot(df_p, aes_col) +
        ggplot2::geom_point(alpha = 0.72, size = 1.6) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::labs(
          title = sprintf("CLARIS Consensus Embedding (N=%d, K=%d)", nrow(df_p), length(lvls)),
          subtitle = paste0("Colored by: ", color_by, if (!is.null(rival_edges)) " | Dashed lines: top-rival topology" else ""),
          x = "Consensus Dim 1", y = "Consensus Dim 2"
        )
      if (!is.null(rival_edges)) {
        p <- p + ggplot2::geom_segment(
          data = rival_edges,
          mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
          inherit.aes = FALSE, linetype = "dashed", alpha = 0.45, linewidth = 0.6
        )
      }
      p <- p + ggplot2::geom_label(
        data = cents,
        mapping = ggplot2::aes(x = Dim1, y = Dim2, label = label),
        inherit.aes = FALSE, size = 3.0, alpha = 0.85, label.padding = ggplot2::unit(0.18, "lines")
      )
      return(p)
    }

    # Base R fallback
    cols <- grDevices::hcl.colors(max(3L, length(lvls)), "Dark 3")
    pt_col <- cols[as.integer(df_p$cluster)]
    graphics::plot(
      df_p$Dim1, df_p$Dim2, col = pt_col, pch = 19, cex = 0.7,
      xlab = "Consensus Dim 1", ylab = "Consensus Dim 2",
      main = sprintf("CLARIS Consensus Embedding (N=%d, K=%d)", nrow(df_p), length(lvls))
    )
    if (!is.null(rival_edges)) {
      graphics::segments(rival_edges$x, rival_edges$y, rival_edges$xend, rival_edges$yend, lty = 2, col = "gray50")
    }
    graphics::text(cents$Dim1, cents$Dim2, labels = cents$label, cex = 0.8, font = 2)
    return(invisible(x))
  }

  if (type == "stability") {
    if (is.null(x$stability)) {
      stop("Stability summary not found; refit with compute_stability = TRUE.")
    }
    cs <- as.data.frame(x$stability$cluster_summary)
    cs$cluster_lbl <- paste0(.fmt_cl_label(cs$cluster), " (n=", cs$n, ")")
    ord <- order(cs$median_margin)
    cs$cluster_lbl <- factor(cs$cluster_lbl, levels = cs$cluster_lbl[ord])
    cs$status <- ifelse(cs$median_margin < transition_threshold, "Transitional / Borderline", "Crisp Discrete")

    if (has_gg) {
      return(
        ggplot2::ggplot(cs, ggplot2::aes(x = median_margin, y = cluster_lbl, fill = status)) +
          ggplot2::geom_col(width = 0.65, alpha = 0.88) +
          ggplot2::geom_vline(xintercept = transition_threshold, linetype = "dashed", linewidth = 0.7) +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::labs(
            title = "Per-Cluster Bootstrap Stability Margin",
            subtitle = sprintf("Dashed line = transition cutoff (%.2f); higher margin = crisper lineage", transition_threshold),
            x = "Median Leave-One-Out Margin", y = NULL, fill = "Regime"
          )
      )
    }

    graphics::barplot(
      cs$median_margin[ord], names.arg = as.character(cs$cluster_lbl[ord]),
      horiz = TRUE, las = 1, xlab = "Median Bootstrap Margin",
      main = "Per-Cluster Bootstrap Stability Margin"
    )
    graphics::abline(v = transition_threshold, lty = 2)
    return(invisible(x))
  }

  if (type == "rules") {
    if (is.null(x$rules)) {
      stop("Cluster rules not found; refit with compute_rules = TRUE.")
    }
    rf <- as.data.frame(x$rules$rules)
    rf$label <- paste0(.fmt_cl_label(rf$cluster), ": ", ifelse(nchar(rf$rule) > 36L, paste0(substr(rf$rule, 1L, 33L), "..."), rf$rule))
    ord <- order(rf$f1)
    rf$label <- factor(rf$label, levels = rf$label[ord])
    rf$cliff_tag <- ifelse(!is.na(rf$is_sharp_cliff) & rf$is_sharp_cliff, "Sharp Cliff", "Gradient / Other")

    if (has_gg) {
      return(
        ggplot2::ggplot(rf, ggplot2::aes(x = f1, y = label, fill = cliff_tag)) +
          ggplot2::geom_col(width = 0.65, alpha = 0.9) +
          ggplot2::xlim(0, 1.05) +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::labs(
            title = "Induced IF-THEN Biomarker Rules & OOF Cliff Audit",
            subtitle = "F1 fidelity in raw original feature units",
            x = "Rule F1 Score", y = NULL, fill = "Boundary Type"
          )
      )
    }

    graphics::barplot(
      rf$f1[ord], names.arg = .fmt_cl_label(rf$cluster[ord]),
      horiz = TRUE, las = 1, xlim = c(0, 1), xlab = "Rule F1",
      main = "Induced Cluster IF-THEN Rule Fidelity"
    )
    return(invisible(x))
  }

  if (type == "barriers") {
    if (is.null(x$manifold_index) || is.null(x$manifold_index$cluster_barriers)) {
      stop("Manifold LCA barrier matrix not found; refit with build_index = TRUE.")
    }
    B <- x$manifold_index$cluster_barriers
    rn <- rownames(B)
    cn <- colnames(B)
    df_b <- expand.grid(ClusterA = rn, ClusterB = cn, stringsAsFactors = FALSE)
    df_b$Barrier <- as.numeric(B)

    if (has_gg) {
      return(
        ggplot2::ggplot(df_b, ggplot2::aes(x = ClusterA, y = ClusterB, fill = Barrier)) +
          ggplot2::geom_tile() +
          ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", Barrier)), size = 3.0) +
          ggplot2::theme_minimal(base_size = 11) +
          ggplot2::labs(
            title = "Inter-Cluster Genie-MST LCA Topological Barriers",
            subtitle = "Normalized minimax barrier height (higher = deeper topological valley)",
            x = "Cluster", y = "Cluster", fill = "Barrier"
          )
      )
    }

    graphics::image(t(B[nrow(B):1L, , drop = FALSE]), main = "Inter-Cluster LCA Barriers")
    return(invisible(x))
  }

  # type == "shap"
  shap_obj <- x$shap
  if (is.null(shap_obj)) {
    stop("TreeSHAP explanation not found; fit with compute_shap = TRUE or run explain_clusters_shap(fit).")
  }
  g_raw <- if (!is.null(shap_obj$global_drivers)) shap_obj$global_drivers else shap_obj$global_shap
  if (is.null(g_raw) || nrow(g_raw) == 0L) {
    stop("TreeSHAP global_drivers table is empty.")
  }
  gdf <- as.data.frame(g_raw)
  gdf <- gdf[gdf$rank <= as.integer(top_n), , drop = FALSE]
  gdf$cluster_lbl <- paste0("Cluster ", gdf$cluster)

  if (has_gg) {
    return(
      ggplot2::ggplot(gdf, ggplot2::aes(x = mean_abs_shap, y = stats::reorder(feature, mean_abs_shap))) +
        ggplot2::geom_col(width = 0.65, alpha = 0.9) +
        ggplot2::facet_wrap(~cluster_lbl, scales = "free_y") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::labs(
          title = "Global TreeSHAP Top Feature Drivers per Cluster",
          x = "Mean |SHAP| (log-odds impact)", y = NULL
        )
    )
  }

  graphics::barplot(gdf$mean_abs_shap, names.arg = paste0(.fmt_cl_label(gdf$cluster), ":", gdf$feature), las = 2, main = "Global TreeSHAP")
  invisible(x)
}

#' @rdname plot.claris_fit
#' @export
plot.autolabeller_fit <- plot.claris_fit

#' Export a Standalone Interactive HTML Visual Explorer for Any CLARIS Fit
#'
#' Generates a zero-dependency, completely offline interactive HTML file for any
#' `"claris_fit"` (or `"autolabeller_fit"`) object. Includes an interactive 2D
#' consensus manifold canvas (colorable by Cluster, Bootstrap Margin, Stability,
#' Transitional status, or Cliff Audit, with top-rival bridges and a live
#' transition-margin slider), click-to-inspect Cluster Dossiers (induced IF-THEN
#' rules, cliff ratio, Global & Contrastive Sibling TreeSHAP), and an
#' inter-cluster LCA topological barrier heatmap. (`autolabeller_report()` is
#' retained as a backward-compatible alias.)
#'
#' @param fit A `"claris_fit"` (or `"autolabeller_fit"`) object returned by `claris()`.
#' @param file Output HTML file path (default `tempfile("claris_report_", fileext = ".html")`).
#' @param title Report title displayed in the header (default `"CLARIS Discovery Report"`).
#' @param max_points Maximum points rendered on the 2D scatter canvas (stratified
#'   downsampling across clusters when `N > max_points`, default `5000L`).
#' @param open Logical; open the generated HTML report in the default browser
#'   (default `FALSE`).
#' @return Invisibly returns the normalized output file path.
#' @export
#' @examples
#' set.seed(42)
#' X <- rbind(matrix(rnorm(120, 0, 0.35), 40, 3), matrix(rnorm(120, 4, 0.35), 40, 3))
#' colnames(X) <- c("GeneA", "GeneB", "GeneC")
#' fit <- claris(X, k = 2L, embedder = "pacmap", iter = 6L, oof_refine = FALSE)
#' html_file <- claris_report(fit, file = tempfile(fileext = ".html"), open = FALSE)
#' file.exists(html_file)
claris_report <- function(
  fit,
  file = tempfile("claris_report_", fileext = ".html"),
  title = "CLARIS Discovery Report",
  max_points = 5000L,
  open = FALSE
) {
  if (!inherits(fit, c("claris_fit", "autolabeller_fit"))) {
    stop("'fit' must be a 'claris_fit' object returned by claris().")
  }

  coords <- .extract_2d_coords(fit$consensus$emb)
  n_tot <- nrow(coords)
  cl_chr <- as.character(fit$clusters)
  lvls <- sort(unique(cl_chr[!is.na(cl_chr)]))

  # Stratified downsampling for smooth 60fps canvas rendering on large N
  if (n_tot > as.integer(max_points)) {
    keep_idx <- unlist(lapply(lvls, function(l) {
      rows_l <- which(cl_chr == l)
      quota <- max(5L, as.integer(round(as.integer(max_points) * length(rows_l) / n_tot)))
      if (length(rows_l) <= quota) rows_l else rows_l[as.integer(seq(1L, length(rows_l), length.out = quota))]
    }), use.names = FALSE)
    keep_idx <- sort(unique(keep_idx))
  } else {
    keep_idx <- seq_len(n_tot)
  }

  obs_stab <- if (!is.null(fit$stability)) fit$stability$obs$stability else rep(1.0, n_tot)
  obs_marg <- if (!is.null(fit$stability)) fit$stability$obs$margin else rep(1.0, n_tot)
  obs_tran <- if (!is.null(fit$stability)) fit$stability$obs$is_transitional else rep(FALSE, n_tot)
  obs_riv <- if (!is.null(fit$stability) && "rival_cluster" %in% colnames(fit$stability$obs)) {
    rv <- as.character(fit$stability$obs$rival_cluster)
    ifelse(is.na(rv), "", rv)
  } else {
    rep("", n_tot)
  }

  # Normalize 2D coordinates to [0.06, 0.94] for clean canvas framing
  norm01 <- function(v) {
    rng <- range(v, na.rm = TRUE)
    if (!all(is.finite(rng)) || (rng[2L] - rng[1L]) < 1e-12) return(rep(0.5, length(v)))
    0.06 + 0.88 * (v - rng[1L]) / (rng[2L] - rng[1L])
  }
  x_n <- round(norm01(coords[, 1L]), 4L)
  y_n <- round(norm01(coords[, 2L]), 4L)

  pts_df <- data.frame(
    id = keep_idx,
    x = x_n[keep_idx],
    y = y_n[keep_idx],
    c = cl_chr[keep_idx],
    s = round(obs_stab[keep_idx], 3L),
    m = round(obs_marg[keep_idx], 3L),
    t = as.logical(obs_tran[keep_idx]),
    r = obs_riv[keep_idx],
    stringsAsFactors = FALSE
  )

  # Per-cluster summary combining stability, rules, centroids, and optional SHAP
  cs_tab <- if (!is.null(fit$stability)) as.data.frame(fit$stability$cluster_summary) else NULL
  rl_tab <- if (!is.null(fit$rules)) as.data.frame(fit$rules$rules) else NULL
  g_raw <- if (!is.null(fit$shap)) {
    if (!is.null(fit$shap$global_drivers)) fit$shap$global_drivers else fit$shap$global_shap
  } else NULL
  c_raw <- if (!is.null(fit$shap)) {
    if (!is.null(fit$shap$sibling_drivers)) fit$shap$sibling_drivers else fit$shap$contrastive_shap
  } else NULL
  gshap_tab <- if (!is.null(g_raw) && nrow(g_raw) > 0L) as.data.frame(g_raw) else NULL
  cshap_tab <- if (!is.null(c_raw) && nrow(c_raw) > 0L) as.data.frame(c_raw) else NULL

  clusters_list <- lapply(lvls, function(cl) {
    rows_c <- which(cl_chr == cl)
    cs_i <- if (!is.null(cs_tab)) which(as.character(cs_tab$cluster) == cl)[1L] else NA_integer_
    rl_i <- if (!is.null(rl_tab)) which(as.character(rl_tab$cluster) == cl)[1L] else NA_integer_

    g_list <- list()
    if (!is.null(gshap_tab)) {
      sub_g <- gshap_tab[as.character(gshap_tab$cluster) == cl, , drop = FALSE]
      sub_g <- sub_g[order(sub_g$rank), , drop = FALSE]
      if (nrow(sub_g) > 0L) {
        k_g <- min(5L, nrow(sub_g))
        g_list <- lapply(seq_len(k_g), function(i) {
          list(f = as.character(sub_g$feature[i]), v = round(as.numeric(sub_g$mean_abs_shap[i]), 3L))
        })
      }
    }

    c_pair <- ""
    c_list <- list()
    if (!is.null(cshap_tab) && nrow(cshap_tab) > 0L) {
      # Find first sibling pair involving this cluster (exact string match, safe for parentheses/+)
      p_str <- as.character(cshap_tab$pair)
      hit <- which(vapply(strsplit(p_str, " vs ", fixed = TRUE), function(parts) any(parts == cl), logical(1L)))
      if (length(hit) > 0L) {
        c_pair <- p_str[hit[1L]]
        sub_c <- cshap_tab[p_str == c_pair, , drop = FALSE]
        sub_c <- sub_c[order(sub_c$rank), , drop = FALSE]
        k_c <- min(5L, nrow(sub_c))
        c_list <- lapply(seq_len(k_c), function(i) {
          list(f = as.character(sub_c$feature[i]), v = round(as.numeric(sub_c$mean_abs_shap[i]), 3L))
        })
      }
    }

    list(
      id = cl,
      n = length(rows_c),
      pct = round(100 * length(rows_c) / n_tot, 2L),
      cx = round(stats::median(x_n[rows_c]), 4L),
      cy = round(stats::median(y_n[rows_c]), 4L),
      stab = if (!is.na(cs_i)) round(as.numeric(cs_tab$mean_stability[cs_i]), 3L) else NA_real_,
      margin = if (!is.na(cs_i)) round(as.numeric(cs_tab$median_margin[cs_i]), 3L) else NA_real_,
      pct_trans = if (!is.na(cs_i)) round(as.numeric(cs_tab$pct_transitional[cs_i]), 1L) else NA_real_,
      rival = if (!is.na(cs_i) && "top_rival" %in% colnames(cs_tab)) as.character(cs_tab$top_rival[cs_i]) else "",
      rule = if (!is.na(rl_i)) as.character(rl_tab$rule[rl_i]) else "(not computed)",
      prec = if (!is.na(rl_i)) round(as.numeric(rl_tab$precision[rl_i]), 3L) else NA_real_,
      rec = if (!is.na(rl_i)) round(as.numeric(rl_tab$recall[rl_i]), 3L) else NA_real_,
      f1 = if (!is.na(rl_i)) round(as.numeric(rl_tab$f1[rl_i]), 3L) else NA_real_,
      support = if (!is.na(rl_i)) as.integer(rl_tab$support[rl_i]) else NA_integer_,
      sharp = if (!is.na(rl_i) && "is_sharp_cliff" %in% colnames(rl_tab) && !is.na(rl_tab$is_sharp_cliff[rl_i])) isTRUE(rl_tab$is_sharp_cliff[rl_i]) else FALSE,
      cliff = if (!is.na(rl_i) && "cliff_ratio" %in% colnames(rl_tab)) round(as.numeric(rl_tab$cliff_ratio[rl_i]), 2L) else NA_real_,
      folds = if (!is.na(rl_i) && "fold_support" %in% colnames(rl_tab)) as.character(rl_tab$fold_support[rl_i]) else "",
      gshap = g_list,
      cshap_pair = c_pair,
      cshap = c_list
    )
  })

  barriers_mat <- if (!is.null(fit$manifold_index) && !is.null(fit$manifold_index$cluster_barriers)) {
    round(fit$manifold_index$cluster_barriers, 2L)
  } else {
    NULL
  }

  payload <- list(
    title = title,
    n_total = n_tot,
    n_rendered = nrow(pts_df),
    k = length(lvls),
    embedder = as.character(fit$params$embedder),
    cutter = as.character(fit$params$cutter),
    iter = as.integer(fit$params$iter),
    has_stability = !is.null(fit$stability),
    has_rules = !is.null(fit$rules),
    has_shap = !is.null(fit$shap),
    clusters = clusters_list,
    points = pts_df,
    barrier_labels = if (!is.null(barriers_mat)) rownames(barriers_mat) else character(0),
    barriers = barriers_mat
  )
  json_str <- .to_json_lite(payload)

  html <- paste0(
'<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>', .escape_html(title), '</title>
<style>
  :root {
    --bg: #f8fafc; --card: #ffffff; --fg: #0f172a; --muted: #64748b;
    --border: #e2e8f0; --accent: #eef2ff; --primary: #2563eb;
    --ok: #16a34a; --warn: #d97706; --err: #dc2626; --code-bg: #f1f5f9;
  }
  [data-theme="dark"] {
    --bg: #0b1120; --card: #111827; --fg: #f1f5f9; --muted: #94a3b8;
    --border: #1f2937; --accent: #1e293b; --primary: #3b82f6;
    --ok: #22c55e; --warn: #f59e0b; --err: #ef4444; --code-bg: #0f172a;
  }
  * { box-sizing: border-box; }
  body { margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
         background: var(--bg); color: var(--fg); font-size: 13px; line-height: 1.45; }
  .wrap { max-width: 1180px; margin: 0 auto; padding: 20px 16px; }
  .hdr { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center;
         gap: 12px; padding-bottom: 14px; border-bottom: 1px solid var(--border); margin-bottom: 16px; }
  h1 { margin: 0; font-size: 20px; font-weight: 650; }
  .sub { color: var(--muted); font-size: 12px; margin-top: 3px; }
  .btn { font-size: 12px; padding: 5px 10px; border-radius: 6px; border: 1px solid var(--border);
         background: var(--card); color: var(--fg); cursor: pointer; }
  .btn.active { background: var(--primary); color: #fff; border-color: var(--primary); font-weight: 600; }
  .kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 10px; margin-bottom: 14px; }
  .card { background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 12px; }
  .kpi-lbl { font-size: 11px; color: var(--muted); }
  .kpi-val { font-size: 18px; font-weight: 650; font-family: ui-monospace, SFMono-Regular, monospace; margin-top: 2px; }
  .bar { display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 10px; margin-bottom: 14px; }
  .grid { display: grid; grid-template-columns: 7fr 5fr; gap: 14px; margin-bottom: 14px; }
  @media (max-width: 880px) { .grid { grid-template-columns: 1fr; } }
  canvas { width: 100%; height: 400px; display: block; border-radius: 6px; border: 1px solid var(--border); cursor: pointer; }
  .mono { font-family: ui-monospace, SFMono-Regular, monospace; }
  .rule-box { background: var(--code-bg); border: 1px solid var(--border); border-radius: 6px;
              padding: 8px 10px; font-size: 12px; word-break: break-word; margin: 6px 0; }
  .badge { font-size: 11px; padding: 2px 7px; border-radius: 4px; border: 1px solid var(--border); font-family: ui-monospace, monospace; }
  .shap-row { display: flex; align-items: center; gap: 8px; margin: 5px 0; font-size: 12px; }
  .shap-bar-bg { flex: 1; height: 8px; background: var(--bg); border-radius: 4px; overflow: hidden; }
  .shap-bar { height: 100%; border-radius: 4px; }
  table { width: 100%; border-collapse: collapse; font-size: 12px; }
  th, td { text-align: left; padding: 6px 8px; border-bottom: 1px solid var(--border); }
  th { color: var(--muted); font-weight: 600; }
  tr.row-sel { background: var(--accent); font-weight: 600; }
  tr.row-click:hover { background: var(--bg); cursor: pointer; }
  .tip { position: absolute; pointer-events: none; background: var(--card); border: 1px solid var(--border);
         border-radius: 6px; padding: 6px 8px; font-size: 12px; box-shadow: 0 4px 12px rgba(0,0,0,.15); display: none; z-index: 5; }
  .bmat { display: grid; gap: 3px; margin-top: 8px; font-family: ui-monospace, monospace; font-size: 11px; }
  .bcell { padding: 6px 4px; text-align: center; border-radius: 4px; }
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 id="rep-title"></h1>
      <div id="rep-sub" class="sub"></div>
    </div>
    <button class="btn" onclick="toggleTheme()">Toggle Light / Dark</button>
  </div>

  <div class="kpis" id="kpi-strip"></div>

  <div class="card bar">
    <div style="display:flex; flex-wrap:wrap; gap:6px; align-items:center;">
      <span style="color:var(--muted); font-size:12px;">Color by:</span>
      <button class="btn active" id="m-cluster" onclick="setMode(\'cluster\')">Cluster</button>
      <button class="btn" id="m-margin" onclick="setMode(\'margin\')">Bootstrap Margin</button>
      <button class="btn" id="m-stability" onclick="setMode(\'stability\')">Stability</button>
      <button class="btn" id="m-cliff" onclick="setMode(\'cliff\')">OOF Cliff Audit</button>
    </div>
    <div style="display:flex; flex-wrap:wrap; gap:12px; align-items:center; font-size:12px; color:var(--muted);">
      <label>Transition cutoff:
        <input id="sl-thresh" type="range" min="0" max="0.8" step="0.05" value="0.25" oninput="onThresh()">
        <span id="sl-val" class="mono" style="color:var(--fg);">0.25</span>
      </label>
      <label style="cursor:pointer;"><input id="ck-rivals" type="checkbox" checked onchange="draw()"> Top-rival bridges</label>
    </div>
  </div>

  <div class="grid">
    <div class="card" style="position:relative;">
      <div style="display:flex; justify-content:space-between; margin-bottom:8px; font-size:12px;">
        <strong>2D Consensus Manifold</strong>
        <span style="color:var(--muted);">Hover points for sample triage &middot; Click any cluster to inspect dossier</span>
      </div>
      <div style="position:relative;">
        <canvas id="cv"></canvas>
        <div id="tip" class="tip"></div>
      </div>
    </div>

    <div class="card" id="dossier"></div>
  </div>

  <div class="card" style="margin-bottom:14px; overflow-x:auto;">
    <strong style="font-size:12px;">Cluster Summary, Stability &amp; Cliff-Audited Rules (click any row)</strong>
    <table style="margin-top:8px;">
      <thead>
        <tr>
          <th>Cluster</th><th>N</th><th>%</th><th>Stability</th><th>Margin</th>
          <th>Top Rival</th><th>Cliff</th><th>Induced IF-THEN Rule</th><th>F1</th>
        </tr>
      </thead>
      <tbody id="tbl-body"></tbody>
    </table>
  </div>

  <div class="card" id="barrier-card" style="display:none; overflow-x:auto;">
    <strong style="font-size:12px;">Inter-Cluster Genie-MST LCA Topological Barriers (Higher = Deeper Valley)</strong>
    <div id="barrier-grid" class="bmat"></div>
  </div>
</div>

<script>
const DATA = ', json_str, ';
const PALETTE = ["#2563eb","#dc2626","#16a34a","#d97706","#9333ea","#0891b2","#e11d48","#65a30d","#ea580c","#4f46e5","#0d9488","#b45309"];
let mode = "cluster";
let thresh = 0.25;
let selId = DATA.clusters.length ? DATA.clusters[0].id : null;
const byId = Object.fromEntries(DATA.clusters.map((c, idx) => [c.id, Object.assign({col: PALETTE[idx % PALETTE.length]}, c)]));

function css(v) { return getComputedStyle(document.documentElement).getPropertyValue(v).trim(); }
function escHtml(s) {
  return String(s == null ? "" : s)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/\'/g, "&#39;");
}
function fmtCl(id) {
  const s = String(id == null ? "" : id);
  return /^\\d+$/.test(s) ? ("C" + s) : s;
}
function toggleTheme() {
  const cur = document.documentElement.getAttribute("data-theme");
  document.documentElement.setAttribute("data-theme", cur === "dark" ? "light" : "dark");
  draw(); renderBarriers();
}

function setMode(m) {
  mode = m;
  for (const k of ["cluster","margin","stability","cliff"]) {
    document.getElementById("m-" + k).classList.toggle("active", k === m);
  }
  draw();
}
function onThresh() {
  thresh = parseFloat(document.getElementById("sl-thresh").value);
  document.getElementById("sl-val").textContent = thresh.toFixed(2);
  draw(); renderTable(); renderDossier();
}
function selectCluster(id) { selId = id; renderDossier(); renderTable(); draw(); }

function initHeader() {
  document.getElementById("rep-title").textContent = DATA.title;
  document.getElementById("rep-sub").textContent =
    `CLARIS | N = ${DATA.n_total.toLocaleString()} (rendered ${DATA.n_rendered.toLocaleString()}) | K = ${DATA.k} | embedder = ${DATA.embedder} | cutter = ${DATA.cutter} | iter = ${DATA.iter}`;
  const meanStab = DATA.clusters.reduce((a,c)=>a+(c.stab||0)*c.n,0) / Math.max(1, DATA.n_total);
  const sharpCnt = DATA.clusters.filter(c=>c.sharp).length;
  const medF1 = DATA.clusters.map(c=>c.f1).filter(v=>v!=null).sort((a,b)=>a-b);
  const midIdx = Math.floor(medF1.length / 2);
  const f1Val = medF1.length
    ? (medF1.length % 2 === 1 ? medF1[midIdx] : 0.5 * (medF1[midIdx - 1] + medF1[midIdx]))
    : null;
  const f1Mid = f1Val != null ? f1Val.toFixed(3) : "&mdash;";
  document.getElementById("kpi-strip").innerHTML = `
    <div class="card"><div class="kpi-lbl">Observations &times; Clusters</div><div class="kpi-val">${DATA.n_total.toLocaleString()} / K=${DATA.k}</div></div>
    <div class="card"><div class="kpi-lbl">Weighted Mean Stability</div><div class="kpi-val">${DATA.has_stability ? meanStab.toFixed(3) : "&mdash;"}</div></div>
    <div class="card"><div class="kpi-lbl">Sharp Cliff Clusters</div><div class="kpi-val">${DATA.has_rules ? sharpCnt + " / " + DATA.k : "&mdash;"}</div></div>
    <div class="card"><div class="kpi-lbl">Median Induced Rule F1</div><div class="kpi-val">${f1Mid}</div></div>`;
}

function renderDossier() {
  const c = byId[selId];
  if (!c) return;
  const isTrans = c.margin != null && c.margin < thresh;
  let pctTrans = c.pct_trans;
  if (DATA.has_stability && DATA.points && DATA.points.length) {
    const cPts = DATA.points.filter(p => p.c === c.id && p.m != null);
    if (cPts.length > 0 && (Math.abs(thresh - 0.25) > 1e-9 || cPts.length === c.n)) {
      pctTrans = (100 * cPts.filter(p => p.m < thresh).length) / cPts.length;
    }
  }
  let shapHtml = "";
  if (c.gshap && c.gshap.length) {
    const mx = Math.max(...c.gshap.map(x=>x.v), 0.01);
    shapHtml += `<div style="margin-top:10px;"><strong style="font-size:12px;">Global TreeSHAP Drivers</strong>` +
      c.gshap.map(g => `<div class="shap-row"><span class="mono" style="width:110px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;" title="${escHtml(g.f)}">${escHtml(g.f)}</span><div class="shap-bar-bg"><div class="shap-bar" style="width:${Math.round(g.v/mx*100)}%;background:var(--primary);"></div></div><span class="mono" style="width:42px;text-align:right;color:var(--muted);">${g.v.toFixed(2)}</span></div>`).join("") + `</div>`;
  }
  if (c.cshap && c.cshap.length) {
    const mx = Math.max(...c.cshap.map(x=>x.v), 0.01);
    shapHtml += `<div style="margin-top:10px; padding-top:8px; border-top:1px solid var(--border);"><strong style="font-size:12px;">Contrastive Sibling TreeSHAP (${escHtml(c.cshap_pair)})</strong>` +
      c.cshap.map(g => `<div class="shap-row"><span class="mono" style="width:110px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;" title="${escHtml(g.f)}">${escHtml(g.f)}</span><div class="shap-bar-bg"><div class="shap-bar" style="width:${Math.round(g.v/mx*100)}%;background:var(--warn);"></div></div><span class="mono" style="width:42px;text-align:right;color:var(--muted);">${g.v.toFixed(2)}</span></div>`).join("") + `</div>`;
  }
  if (!shapHtml) {
    shapHtml = `<div style="margin-top:10px; font-size:12px; color:var(--muted);">TreeSHAP not computed on this fit (re-run with <code>compute_shap = TRUE</code> to include SHAP drivers).</div>`;
  }

  const hdrTitle = /^\\d+$/.test(String(c.id)) ? ("Cluster " + escHtml(c.id)) : escHtml(c.id);
  document.getElementById("dossier").innerHTML = `
    <div style="display:flex; justify-content:space-between; align-items:flex-start; gap:8px; padding-bottom:8px; border-bottom:1px solid var(--border);">
      <div>
        <div style="font-size:16px; font-weight:650;">${hdrTitle}</div>
        <div style="font-size:12px; color:var(--muted);">${c.n} rows (${c.pct}%) ${c.rival ? "&middot; Top Rival: " + escHtml(fmtCl(c.rival)) : ""}</div>
      </div>
      <span class="badge" style="color:${c.sharp ? "var(--ok)" : "var(--warn)"}; border-color:${c.sharp ? "var(--ok)" : "var(--warn)"};">
        ${c.sharp ? "SHARP CLIFF" : "GRADIENT / CONTINUUM"}
      </span>
    </div>
    <div style="display:grid; grid-template-columns:repeat(3,1fr); gap:8px; margin:10px 0; text-align:center;">
      <div class="card" style="padding:8px;"><div class="kpi-lbl">Stability</div><div class="mono" style="font-weight:650;">${c.stab != null ? c.stab.toFixed(3) : "&mdash;"}</div></div>
      <div class="card" style="padding:8px;"><div class="kpi-lbl">Med Margin</div><div class="mono" style="font-weight:650; color:${isTrans ? "var(--warn)" : "var(--ok)"};">${c.margin != null ? c.margin.toFixed(3) : "&mdash;"}</div></div>
      <div class="card" style="padding:8px;"><div class="kpi-lbl">Transitional</div><div class="mono" style="font-weight:650;">${pctTrans != null ? pctTrans.toFixed(1) + "%" : "&mdash;"}</div></div>
    </div>
    <div style="font-size:12px; display:flex; justify-content:space-between;">
      <strong>Induced IF-THEN Rule</strong>
      <span class="mono" style="color:var(--muted);">${c.cliff != null ? "Cliff " + c.cliff.toFixed(2) + "x" : ""} ${c.folds ? "&middot; " + escHtml(c.folds) + " folds" : ""}</span>
    </div>
    <div class="rule-box mono">${escHtml(c.rule)}</div>
    <div class="mono" style="font-size:12px; color:var(--muted); display:flex; gap:14px; flex-wrap:wrap;">
      <span>Prec: ${c.prec != null ? c.prec.toFixed(3) : "&mdash;"}</span>
      <span>Rec: ${c.rec != null ? c.rec.toFixed(3) : "&mdash;"}</span>
      <span>F1: ${c.f1 != null ? c.f1.toFixed(3) : "&mdash;"}</span>
      <span>Support: ${c.support != null ? c.support : "&mdash;"}</span>
    </div>
    ${shapHtml}`;
}

function renderTable() {
  document.getElementById("tbl-body").innerHTML = DATA.clusters.map(c => `
    <tr class="row-click ${c.id === selId ? "row-sel" : ""}" data-cid="${escHtml(c.id)}" onclick="selectCluster(this.dataset.cid)">
      <td class="mono">${escHtml(fmtCl(c.id))}</td>
      <td class="mono">${c.n}</td>
      <td class="mono">${c.pct}%</td>
      <td class="mono">${c.stab != null ? c.stab.toFixed(3) : "&mdash;"}</td>
      <td class="mono" style="color:${c.margin != null && c.margin < thresh ? "var(--warn)" : "var(--ok)"};">${c.margin != null ? c.margin.toFixed(3) : "&mdash;"}</td>
      <td class="mono">${c.rival ? escHtml(fmtCl(c.rival)) : "&mdash;"}</td>
      <td class="mono">${c.cliff != null ? c.cliff.toFixed(2) + "x" + (c.sharp ? " &#9733;" : "") : "&mdash;"}</td>
      <td class="mono">${escHtml(c.rule)}</td>
      <td class="mono">${c.f1 != null ? c.f1.toFixed(3) : "&mdash;"}</td>
    </tr>`).join("");
}

function renderBarriers() {
  if (!DATA.barriers || !DATA.barrier_labels || DATA.barrier_labels.length < 2) return;
  document.getElementById("barrier-card").style.display = "block";
  const L = DATA.barrier_labels;
  const B = DATA.barriers;
  let mx = 0.01;
  for (const r of B) for (const v of r) if (v > mx) mx = v;
  const g = document.getElementById("barrier-grid");
  const maxLbl = Math.max(...L.map(l => fmtCl(l).length), 4);
  const hdrW = Math.min(220, Math.max(84, maxLbl * 7 + 16));
  g.style.gridTemplateColumns = `${hdrW}px repeat(${L.length}, minmax(64px, 1fr))`;
  let html = `<div></div>` + L.map(l => `<div class="bcell" style="font-weight:600;color:var(--muted);overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${escHtml(fmtCl(l))}">${escHtml(fmtCl(l))}</div>`).join("");
  for (let i = 0; i < L.length; i++) {
    html += `<div class="bcell" style="font-weight:600;color:var(--muted);text-align:left;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${escHtml(fmtCl(L[i]))}">${escHtml(fmtCl(L[i]))}</div>`;
    for (let j = 0; j < L.length; j++) {
      const v = B[i][j];
      const a = i === j ? 0.05 : (0.12 + 0.72 * (v / mx));
      html += `<div class="bcell" style="background:rgba(37,99,235,${a.toFixed(2)});">${v.toFixed(2)}</div>`;
    }
  }
  g.innerHTML = html;
}

function draw() {
  const cv = document.getElementById("cv");
  const rect = cv.getBoundingClientRect();
  if (rect.width < 10) return;
  const dpr = window.devicePixelRatio || 1;
  cv.width = Math.round(rect.width * dpr);
  cv.height = Math.round(rect.height * dpr);
  const ctx = cv.getContext("2d");
  ctx.scale(dpr, dpr);
  const W = rect.width, H = rect.height;

  ctx.fillStyle = css("--bg");
  ctx.fillRect(0, 0, W, H);

  if (document.getElementById("ck-rivals").checked) {
    for (const c of DATA.clusters) {
      const rv = byId[c.rival];
      if (!rv) continue;
      const focus = (c.id === selId || rv.id === selId);
      ctx.save();
      ctx.beginPath();
      ctx.setLineDash([4, 4]);
      ctx.strokeStyle = focus ? css("--warn") : css("--muted");
      ctx.globalAlpha = focus ? 0.85 : 0.35;
      ctx.lineWidth = focus ? 2 : 1;
      ctx.moveTo(c.cx * W, (1 - c.cy) * H);
      ctx.lineTo(rv.cx * W, (1 - rv.cy) * H);
      ctx.stroke();
      ctx.restore();
    }
  }

  const ok = css("--ok"), warn = css("--warn"), pri = css("--primary"), mut = css("--muted");
  for (const p of DATA.points) {
    const c = byId[p.c];
    let col = c ? c.col : pri;
    if (mode === "margin") col = (p.m < thresh) ? warn : (p.m >= 0.55 ? ok : pri);
    else if (mode === "stability") col = (p.s >= 0.85) ? ok : (p.s >= 0.65 ? pri : warn);
    else if (mode === "cliff") col = (c && c.sharp) ? ok : mut;
    ctx.fillStyle = col;
    ctx.globalAlpha = (p.c === selId) ? 0.92 : 0.38;
    ctx.beginPath();
    ctx.arc(p.x * W, (1 - p.y) * H, p.c === selId ? 3.2 : 2.3, 0, Math.PI * 2);
    ctx.fill();
  }
  ctx.globalAlpha = 1;

  ctx.font = "600 12px -apple-system, sans-serif";
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  for (const c of DATA.clusters) {
    const x = c.cx * W, y = (1 - c.cy) * H;
    const isSel = c.id === selId;
    const lbl = fmtCl(c.id) + " (" + c.n + ")";
    const tw = ctx.measureText(lbl).width + 10;
    ctx.fillStyle = css("--card");
    ctx.strokeStyle = isSel ? css("--fg") : css("--border");
    ctx.lineWidth = isSel ? 1.8 : 1;
    ctx.beginPath();
    ctx.roundRect(x - tw / 2, y - 9, tw, 18, 4);
    ctx.fill(); ctx.stroke();
    ctx.fillStyle = css("--fg");
    ctx.fillText(lbl, x, y);
  }
}

const cvEl = document.getElementById("cv");
const tipEl = document.getElementById("tip");

cvEl.addEventListener("mousemove", (e) => {
  const r = cvEl.getBoundingClientRect();
  const W = r.width, H = r.height;
  const px = e.clientX - r.left;
  const py = e.clientY - r.top;
  let best = null, bd = 100;
  for (const p of DATA.points) {
    const dx = p.x * W - px;
    const dy = (1 - p.y) * H - py;
    const d2 = dx * dx + dy * dy;
    if (d2 < bd) { bd = d2; best = p; }
  }
  if (!best) {
    tipEl.style.display = "none";
    return;
  }
  const isT = best.m != null && best.m < thresh;
  const statusLbl = isT ? `<span style="color:var(--warn);font-weight:600;">Transitional</span>` : `<span style="color:var(--ok);font-weight:600;">Crisp Core</span>`;
  tipEl.innerHTML = `
    <div class="mono" style="font-weight:650;">Sample #${escHtml(best.id)} &middot; ${escHtml(fmtCl(best.c))}</div>
    <div class="mono" style="font-size:11px;color:var(--muted);">Margin m<sub>i</sub>=${best.m != null ? best.m.toFixed(3) : "&mdash;"} &middot; Stab=${best.s != null ? best.s.toFixed(3) : "&mdash;"}</div>
    <div style="font-size:11px;">Status: ${statusLbl}${best.r ? " &middot; Rival: " + escHtml(fmtCl(best.r)) : ""}</div>`;
  tipEl.style.display = "block";
  const tw = tipEl.offsetWidth || 180;
  const th = tipEl.offsetHeight || 56;
  const left = (px + 12 + tw > W) ? Math.max(4, px - tw - 12) : (px + 12);
  const top = (py + 12 + th > H) ? Math.max(4, py - th - 12) : (py + 12);
  tipEl.style.left = left + "px";
  tipEl.style.top = top + "px";
});

cvEl.addEventListener("mouseleave", () => {
  tipEl.style.display = "none";
});

cvEl.addEventListener("click", (e) => {
  const r = e.currentTarget.getBoundingClientRect();
  const mx = (e.clientX - r.left) / r.width;
  const my = 1 - (e.clientY - r.top) / r.height;
  let best = null, bd = 1e9;
  for (const c of DATA.clusters) {
    const d = Math.hypot(c.cx - mx, c.cy - my);
    if (d < bd) { bd = d; best = c; }
  }
  if (best && bd < 0.25) selectCluster(best.id);
});

window.addEventListener("resize", draw);
initHeader();
renderDossier();
renderTable();
renderBarriers();
draw();
</script>
</body>
</html>')

  dir.create(dirname(normalizePath(file, mustWork = FALSE)), recursive = TRUE, showWarnings = FALSE)
  writeLines(html, con = file, useBytes = TRUE)
  out_path <- normalizePath(file, mustWork = FALSE)
  if (isTRUE(open) && interactive()) {
    utils::browseURL(paste0("file://", out_path))
  }
  invisible(out_path)
}

#' @rdname claris_report
#' @export
autolabeller_report <- claris_report
