#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib AutoLabeller, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom methods as
## usethis namespace: end
NULL

utils::globalVariables(c(
  "cluster", "rank", "Dim1", "Dim2", "margin", "stability", "transitional",
  "x", "y", "xend", "yend", "label", "median_margin", "cluster_lbl", "status",
  "f1", "cliff_tag", "ClusterA", "ClusterB", "Barrier", "mean_abs_shap", "feature"
))
