#' Flow-directed interaction index of a Fuzzy Causal Loop Diagram
#'
#' `cld_flow_interaction()` computes the flow-directed interaction index of
#' Bucci Cintra, Zucca and Kaymak (FUZZ-IEEE 2025, Eq. 5) from an FCLD: the
#' flow capacity of each directed pair relative to the total flow of the
#' system, with the FCLD weight magnitudes interpreted as the flow (Eq. 4):
#'
#' \deqn{I^D_{ij} = \frac{|W_{ij}|}{\sum_{kl} |W_{kl}|}}
#'
#' Non-existing links receive 0. The result feeds the FCP blend
#' \eqn{F = \alpha A + (1 - \alpha) I^D} in [cld_fcp()].
#'
#' @param f A fuzzified diagram of class `fcldrana`, created with
#'   [cld_fuzzy()].
#'
#' @return An n x n matrix with the normalized flow interaction index
#'   (entries sum to 1).
#'
#' @seealso [cld_fcp()] for the pre-processing itself.
#'
#' @references
#' Bucci Cintra, F., Zucca, C., & Kaymak, U. (2025). An analysis of
#' customizable fuzzy flow capacity pre-processing for community detection.
#' \emph{IEEE FUZZ 2025}.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' CLDRana::cld_flow_interaction(CLDRana::cld_fuzzy(CLDRana::import_cld(edg), seed = 1))
#' @export
cld_flow_interaction <- function(f) {
  .check_fuzzy(f)
  M <- abs(f$weights)
  s <- sum(M)
  if (s == 0) {
    return(matrix(0, nrow(M), ncol(M), dimnames = dimnames(M)))
  }
  M / s
}
