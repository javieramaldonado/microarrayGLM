#' Simulated microarray dataset with differential expression
#'
#' A small simulated microarray dataset for demonstrating gene filtering
#' and GLM-based differential expression analysis.
#'
#' The dataset contains:
#' - 100 genes
#' - 20 samples (10 Control, 10 Case)
#' - 10 truly differentially expressed genes
#'
#' @format A list with:
#' \describe{
#'   \item{expr_matrix}{Numeric matrix (100 genes x 20 samples)}
#'   \item{group_bin}{Factor indicating Control vs Case}
#' }
#'
#' @source Simulated data generated within the package
#' @details
#' The first 10 genes were simulated with a shift in mean expression
#' between Control and Case samples to represent true differential expression.
"microarray_example"
