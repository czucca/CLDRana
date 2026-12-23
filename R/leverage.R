#' Identify leverage factors by triangulating validated evidence
#'
#' `cld_leverage()` identifies strategically important variables by
#' triangulating several families of evidence, in the spirit of Zucca et al.
#' (2023): only centrality measures that pass the conditional uniform graph
#' validation ([cld_cug_test()]) are used, and they are combined with the
#' loop-participation counts ([cld_loop_participation()]). The reinforcing and
#' balancing participation counts are kept as separate families of evidence.
#'
#' A variable is flagged as a leverage factor when it ranks in the top `top`
#' of at least half of the evidence families. All per-family ranks are
#' returned so the agreement can be inspected; no composite score is computed.
#'
#' @param x A causal loop diagram of class `cldrana`, created with
#'   [import_cld()].
#' @param top Number of top-ranked variables per evidence family that count as
#'   "high". Default `3`.
#' @param alpha Significance threshold passed to [cld_cug_test()].
#' @param nsim Number of simulations passed to [cld_cug_test()].
#' @param seed Optional integer seed passed to [cld_cug_test()].
#'
#' @return A list with components:
#'
#'   * `scores`: data frame with one row per variable, the value of each
#'   evidence family (validated centrality measures and the participation
#'   counts), `n_top_families`, and the `leverage` flag.
#'   * `cug`: the validation table returned by [cld_cug_test()].
#'   * `validated_measures`: names of the centrality measures that passed
#'   validation.
#'   * `families`: names of all evidence families used.
#'
#'   If no centrality measure passes validation, the warning-free fallback is
#'   triangulation on the participation families alone.
#'
#' @seealso [cld_centrality()], [cld_cug_test()],
#'   [cld_loop_participation()].
#'
#' @references
#' Zucca, C., et al. (2023). Outdoor nature-based play in early learning and
#' childcare centres: Identifying the determinants of implementation using
#' causal loop diagrams and social network analysis. \emph{Health & Place},
#' 79, 102955.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' lev <- cld_leverage(import_cld(edg), nsim = 200, seed = 1)
#' lev$scores
#' @export
cld_leverage <- function(x, top = 3, alpha = 0.05, nsim = 1000, seed = NULL) {
  .check_cld(x)
  if (!is.numeric(top) || length(top) != 1L || is.na(top) ||
      top < 1 || top != floor(top)) {
    stop("`top` must be a single integer >= 1", call. = FALSE)
  }
  top <- as.integer(top)

  cent <- cld_centrality(x)
  cug <- cld_cug_test(x, nsim = nsim, alpha = alpha, seed = seed)
  validated <- cug$measure[cug$significant]

  col_for <- c(degree = "total_degree", betweenness = "betweenness",
               eigenvector = "eigenvector")
  part <- cld_loop_participation(x, share = FALSE)
  families <- list()
  for (mv in validated) {
    families[[mv]] <- cent[[col_for[[mv]]]]
  }
  families[["n_reinforcing"]] <- part$n_reinforcing
  families[["n_balancing"]] <- part$n_balancing

  if (length(validated) == 0L) {
    warning("no centrality measure passed the CUG validation; triangulating ",
            "on loop participation alone", call. = FALSE)
  }

  ranks <- lapply(families, function(v) rank(-v, ties.method = "min"))
  is_top <- sapply(ranks, function(r) r <= top)
  n_top <- as.integer(rowSums(is_top))
  leverage <- n_top >= ceiling(length(families) / 2)

  scores <- data.frame(node = x$nodes, stringsAsFactors = FALSE)
  for (nm in names(families)) {
    scores[[nm]] <- unname(families[[nm]])
  }
  scores$n_top_families <- n_top
  scores$leverage <- leverage

  list(
    scores = scores,
    cug = cug,
    validated_measures = unname(validated),
    families = names(families)
  )
}
