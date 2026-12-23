#' Validate centrality measures with conditional uniform graph tests
#'
#' `cld_cug_test()` assesses whether each candidate centrality measure is able
#' to discriminate the diagram from random structure, following the
#' conditional uniform graph (CUG) approach of Zucca et al. (2023). For each
#' measure, `nsim` random directed graphs with the same number of nodes and
#' links as the diagram (no self-loops) are simulated, the chosen statistic of
#' the centrality measure is computed on each, and the observed statistic is
#' compared against this null distribution. Measures whose observed statistic
#' is not extreme relative to the null (large p-value) should not be used to
#' identify leverage factors.
#'
#' The statistic is a one-number summary of a centrality vector; `"max"` (the
#' default) captures concentration of importance in one variable. For
#' `eigenvector`, both the observed and the simulated statistic are computed
#' on link magnitudes (`abs(A)`), since the comparison concerns structure.
#'
#' @param x A causal loop diagram of class `cldrana`, created with
#'   [import_cld()].
#' @param measures Character vector of measures to validate: any of
#'   `"degree"`, `"betweenness"`, `"eigenvector"`.
#' @param nsim Number of random graphs to simulate. Default `1000`.
#' @param statistic One-number summary of a centrality vector: `"max"`
#'   (default), `"mean"`, or `"sd"`.
#' @param alpha Significance threshold for the two-sided Monte-Carlo p-value.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A data frame with one row per measure and columns `measure`,
#'   `observed` (the statistic on the diagram), `null_mean`, `null_sd`,
#'   `p_value` (two-sided Monte-Carlo p-value), and `significant`
#'   (`p_value <= alpha`).
#'
#' @seealso [cld_centrality()] for the measures themselves,
#'   [cld_leverage()] which consumes the validation results.
#'
#' @references
#' Zucca, C., et al. (2023). Outdoor nature-based play in early learning and
#' childcare centres. \emph{Health & Place}, 79, 102955. Butts, C. T. (2008).
#' Social network analysis with sna. \emph{Journal of Statistical Software},
#' 24(6).
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' cld_cug_test(import_cld(edg), nsim = 200, seed = 1)
#' @export
cld_cug_test <- function(x, measures = c("degree", "betweenness",
                                         "eigenvector"),
                         nsim = 1000, statistic = c("max", "mean", "sd"),
                         alpha = 0.05, seed = NULL) {
  .check_cld(x)
  statistic <- match.arg(statistic)
  measures <- match.arg(measures, several.ok = TRUE)
  if (!is.numeric(nsim) || length(nsim) != 1L || is.na(nsim) ||
      nsim < 1 || nsim != floor(nsim)) {
    stop("`nsim` must be a single integer >= 1", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha < 0 || alpha > 1) {
    stop("`alpha` must be a number between 0 and 1", call. = FALSE)
  }
  nsim <- as.integer(nsim)
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L) {
      stop("`seed` must be NULL or a single number", call. = FALSE)
    }
    set.seed(seed)
  }

  A <- .cld_adjacency_matrix(x)
  n <- nrow(A)
  m <- sum(A != 0)
  if (m == 0L) {
    stop("the diagram has no links to validate measures against",
         call. = FALSE)
  }

  observed <- vapply(measures, function(mv) {
    .cug_statistic(.centrality_vector_abs(A, mv), statistic)
  }, numeric(1))

  total_pairs <- n * (n - 1L)
  null <- matrix(0, nsim, length(measures),
                 dimnames = list(NULL, measures))
  for (i in seq_len(nsim)) {
    Asim <- .random_digraph(n, m)
    for (j in seq_along(measures)) {
      null[i, j] <- .cug_statistic(.centrality_vector_abs(Asim,
                                                          measures[j]),
                                   statistic)
    }
  }

  pvals <- vapply(seq_along(measures), function(j) {
    nm <- mean(null[, j])
    mean(abs(null[, j] - nm) >= abs(observed[j] - nm))
  }, numeric(1))

  data.frame(
    measure = measures,
    observed = unname(observed),
    null_mean = vapply(seq_along(measures),
                       function(j) mean(null[, j]), numeric(1)),
    null_sd = vapply(seq_along(measures),
                     function(j) stats::sd(null[, j]), numeric(1)),
    p_value = pvals,
    significant = pvals <= alpha,
    stringsAsFactors = FALSE
  )
}

# One-number statistic of a centrality vector --------------------------------
# @noRd
.cug_statistic <- function(v, statistic) {
  switch(statistic,
    max = max(v),
    mean = mean(v),
    sd = if (length(v) > 1L) stats::sd(v) else 0
  )
}

# Centrality vector on the magnitude structure of a (signed or binary)
# adjacency matrix, used for CUG comparisons.
# @noRd
.centrality_vector_abs <- function(A, measure) {
  Am <- abs(A)
  G <- Am != 0
  switch(measure,
    degree = as.numeric(rowSums(G) + colSums(G)),
    betweenness = .betweenness_centrality(G),
    eigenvector = {
      v <- .power_iteration(t(Am))
      if (max(abs(v$x)) > 0) v$x / max(abs(v$x)) else v$x
    }
  )
}

# Random directed graph with n nodes, m distinct links, no self-loops --------
# @noRd
.random_digraph <- function(n, m) {
  total_pairs <- n * (n - 1L)
  if (m > total_pairs) {
    stop("more links than possible ordered pairs", call. = FALSE)
  }
  idx <- sample.int(total_pairs, m)
  r <- (idx - 1L) %/% (n - 1L) + 1L
  o <- (idx - 1L) %% (n - 1L)
  c_pos <- o + 1L
  c_pos <- c_pos + (c_pos >= r)  # skip the diagonal
  A <- matrix(0, n, n)
  A[cbind(r, c_pos)] <- 1
  A
}
