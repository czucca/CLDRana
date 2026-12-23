#' Validate loop participation with a conditional uniform graph test
#'
#' `cld_cug_participation()` is the standalone CUG validation of the
#' loop-participation measure — the alternative (not complementary) evidence
#' family to the centrality measures. It asks: *is the concentration of loop
#' membership among the diagram's variables more extreme than in random
#' directed graphs of the same size and density?*
#'
#' The procedure mirrors [cld_cug_test()]: `nsim` random digraphs with the
#' same number of nodes and links (no self-loops) are simulated; on each, the
#' chosen statistic of the participation vector is computed and compared with
#' the observed one through a two-sided Monte-Carlo p-value.
#'
#' Because loop counts grow exponentially in random graphs, the enumeration
#' is bounded on both sides: `max_length` defines *which* loops count
#' (semantics of the measure), and `max_loops` is a censoring budget that
#' stops the enumeration of a graph once that many distinct loops have been
#' recorded. Both bounds are applied identically to the observed diagram and
#' to every null graph; censoring is reported, never hidden (when both the
#' observed diagram and most nulls saturate, the p-value is uninformative by
#' saturation and should be interpreted as such).
#'
#' As for all CUG validations, note that CLDs are typically constructed to
#' contain feedback, so a significant result is expected in most applied
#' settings; the test is most informative as a guard against *absent* or
#' *non-extreme* loop structure.
#'
#' @param x A causal loop diagram of class `cldrana`, created with
#'   [import_cld()].
#' @param max_length Maximum loop length defining which loops count. Default
#'   `NULL` (no limit beyond the number of nodes). Applied identically to the
#'   observed diagram and to every null graph.
#' @param min_length Minimum loop length. Default `1` (self-loops included).
#' @param max_loops Enumeration budget: stop counting a graph once this many
#'   distinct loops have been recorded. Default `10000`.
#' @param statistic One-number summary of the participation vector: `"max"`
#'   (the highest per-node loop count; default) or `"share"` (the share of
#'   all enumerated loops passing through the busiest node, which normalizes
#'   for loop abundance).
#' @param nsim Number of random graphs to simulate. Default `1000`.
#' @param alpha Significance threshold for the two-sided Monte-Carlo p-value.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A data frame with one row and columns `statistic`, `observed`,
#'   `null_mean`, `null_sd`, `p_value`, `significant` (`p_value <= alpha`),
#'   `truncated_observed` (whether the observed enumeration hit the budget),
#'   `null_truncated` (share of null graphs that hit the budget), and the
#'   bounds used (`max_length`, `max_loops`).
#'
#' @seealso [cld_loop_participation()] for the measure itself,
#'   [cld_cug_test()] for the centrality validation,
#'   [cld_leverage()] for the triangulation (which this function is
#'   deliberately outside of).
#'
#' @references
#' Butts, C. T. (2008). Social network analysis: A methodological
#' introduction. \emph{Asian Journal of Social Psychology}, 11(1), 13-41.
#' Johnson, D. B. (1975). Finding all the elementary circuits of a directed
#' graph. \emph{SIAM Journal on Computing}, 4(1), 77-84.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' CLDRana::cld_cug_participation(CLDRana::import_cld(edg), nsim = 200, seed = 1)
#' @export
cld_cug_participation <- function(x, max_length = NULL, min_length = 1,
                                  max_loops = 10000,
                                  statistic = c("max", "share"),
                                  nsim = 1000, alpha = 0.05, seed = NULL) {
  .check_cld(x)
  statistic <- match.arg(statistic)
  bounds <- .check_loop_bounds(min_length, max_length, length(x$nodes))
  if (!is.numeric(max_loops) || length(max_loops) != 1L || is.na(max_loops) ||
      max_loops < 1 || max_loops != floor(max_loops)) {
    stop("`max_loops` must be a single integer >= 1", call. = FALSE)
  }
  max_loops <- as.integer(max_loops)
  if (!is.numeric(nsim) || length(nsim) != 1L || is.na(nsim) ||
      nsim < 1 || nsim != floor(nsim)) {
    stop("`nsim` must be a single integer >= 1", call. = FALSE)
  }
  nsim <- as.integer(nsim)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha < 0 || alpha > 1) {
    stop("`alpha` must be a number between 0 and 1", call. = FALSE)
  }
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
    stop("the diagram has no links to validate participation against",
         call. = FALSE)
  }

  .part_statistic <- function(cycles) {
    counts <- tabulate(match(unlist(cycles), x$nodes), n)
    if (statistic == "max") {
      as.numeric(max(counts))
    } else {
      total <- length(cycles)
      if (total == 0L) return(0)
      as.numeric(max(counts)) / total
    }
  }

  obs <- .enumerate_loops_budgeted(.cld_adjacency(x), bounds$min,
                                   bounds$max, max_loops)
  observed <- .part_statistic(obs$cycles)

  null <- numeric(nsim)
  null_trunc <- logical(nsim)
  for (i in seq_len(nsim)) {
    Asim <- .random_digraph(n, m, p_pos = 0.5)
    G <- Asim != 0
    adj <- rep(list(character(0)), n)
    names(adj) <- x$nodes
    for (u in seq_len(n)) {
      targets <- x$nodes[which(G[u, ])]
      if (length(targets) > 0L) adj[[u]] <- targets
    }
    res <- .enumerate_loops_budgeted(adj, bounds$min, bounds$max, max_loops)
    null[i] <- .part_statistic(res$cycles)
    null_trunc[i] <- res$truncated
  }

  nm <- mean(null)
  p_value <- mean(abs(null - nm) >= abs(observed - nm))

  data.frame(
    statistic = statistic,
    observed = observed,
    null_mean = nm,
    null_sd = if (nsim > 1L) stats::sd(null) else 0,
    p_value = p_value,
    significant = p_value <= alpha,
    truncated_observed = obs$truncated,
    null_truncated = mean(null_trunc),
    max_length = bounds$max,
    max_loops = max_loops,
    stringsAsFactors = FALSE
  )
}
