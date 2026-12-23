#' Directed modularity of a partition
#'
#' `cld_modularity()` computes the directed, weighted modularity of a
#' partition (Leicht & Newman 2008):
#'
#' \deqn{Q_d = \frac{1}{m} \sum_{ij} \left[ A_{ij} -
#' \frac{k^{in}_i k^{out}_j}{m} \right] \delta(c_i, c_j)}{Qd = sum(Aij -
#' kin_i * kout_j / m) over same-community pairs, divided by m}
#'
#' where \eqn{A} is the weight matrix, \eqn{m} its total weight, \eqn{k^{in}}
#' and \eqn{k^{out}} the weighted in-/out-degrees and \eqn{\delta} indicates
#' that \eqn{i} and \eqn{j} are in the same community. This is the quality
#' function used by `cld_fcp()`; NMI- and kappa-based alternatives (which
#' presuppose ground-truth communities and are only meaningful on synthetic
#' benchmarks) are not implemented — a documented limitation.
#'
#' @param A Weight matrix (n x n matrix; typically the blended FCP matrix or
#'   a flow-weighted adjacency).
#' @param membership Community label per node (numeric or character vector of
#'   length n).
#'
#' @return The directed modularity value (numeric scalar).
#'
#' @references
#' Leicht, E. A., & Newman, M. E. J. (2008). Community structure in directed
#' networks. \emph{Physical Review Letters}, 100(11), 118703.
#'
#' @examples
#' A <- matrix(0, 3, 3)
#' A[1, 2] <- 1; A[2, 3] <- 1; A[3, 1] <- 1
#' CLDRana::cld_modularity(A, membership = c(1, 1, 2))    # two pairs together
#' CLDRana::cld_modularity(A, membership = c(1, 2, 3))   # nothing together
#' @export
cld_modularity <- function(A, membership) {
  if (!is.matrix(A) || nrow(A) != ncol(A)) {
    stop("`A` must be a square weight matrix", call. = FALSE)
  }
  if (length(membership) != nrow(A) || anyNA(membership)) {
    stop("`membership` must be a community label per node", call. = FALSE)
  }
  m <- sum(A)
  if (m == 0) {
    return(0)
  }
  kin <- colSums(A)
  kout <- rowSums(A)
  same <- outer(membership, membership, function(a, b) a == b)
  sum((A - outer(kin, kout) / m) * same) / m
}
