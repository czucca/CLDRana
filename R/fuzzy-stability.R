#' Assess the stability of FCLD weights across independent runs
#'
#' `cld_fuzzy_stability()` repeats the FCLD weight assignment `runs` times and
#' quantifies how reproducible the weights are, following the validation
#' methodology of Zucca et al. (IPMU 2026):
#'
#' * locally, the per-edge mean, standard deviation, and coefficient of
#'   variation `CV` (in percent of the mean weight magnitude) over the runs;
#' * the median of the per-edge `CV` across edges — the paper's stability
#'   criterion (below 10 percent indicates stable weights);
#' * globally, the median pairwise Pearson correlation between the full
#'   weight vectors of every pair of runs (values near 1 indicate that the
#'   overall weight pattern is reproduced across runs).
#'
#' @param f A fuzzified diagram of class `fcldrana`, created with
#'   [cld_fuzzy()].
#' @param runs Number of independent repetitions of the weight assignment.
#'   Default `1000` (as in the paper); smaller values are fine for quick
#'   checks.
#' @param seed Optional integer seed for reproducibility (applied once, before
#'   the sequence of runs).
#'
#' @return A list with components:
#'
#'   * `edges`: data frame with one row per causal link and columns `from`,
#'   `to`, `mean`, `sd`, `cv` (percent; `NA` for edges with zero mean weight
#'   and nonzero variability).
#'   * `median_cv`: median of the finite per-edge `cv` values.
#'   * `median_pearson`: median pairwise Pearson correlation between run
#'   weight vectors.
#'   * `runs`: the number of runs used.
#'
#' @seealso [cld_fuzzy()] for the weight assignment.
#'
#' @references
#' Zucca, C., Dortmans, J., Bocsárdi, A. G., & Kaymak, U. (2026). Fuzzy
#' Causal Loop Diagrams. \emph{IPMU 2026}, CCIS 3021, pp. 281-294.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' f <- CLDRana::cld_fuzzy(CLDRana::import_cld(edg), seed = 1)
#' CLDRana::cld_fuzzy_stability(f, runs = 50, seed = 2)$median_cv
#' @export
cld_fuzzy_stability <- function(f, runs = 1000, seed = NULL) {
  .check_fuzzy(f)
  if (!is.numeric(runs) || length(runs) != 1L || is.na(runs) ||
      runs < 1 || runs != floor(runs)) {
    stop("`runs` must be a single integer >= 1", call. = FALSE)
  }
  runs <- as.integer(runs)
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L) {
      stop("`seed` must be NULL or a single number", call. = FALSE)
    }
    set.seed(seed)
  }
  params <- f$fuzzy
  n <- length(f$nodes)

  # collect the weight matrices of all runs (edges only, in edge order)
  edg <- f$edges
  e_rows <- match(edg$from, f$nodes)
  e_cols <- match(edg$to, f$nodes)
  V <- matrix(0, runs, nrow(edg))

  for (i in seq_len(runs)) {
    W <- .fuzzy_weights(f, params$damping, params$walks, params$walk_length)
    V[i, ] <- W[cbind(e_rows, e_cols)]
  }

  means <- colMeans(V)
  sds <- apply(V, 2L, stats::sd)
  cv <- ifelse(means != 0, sds / abs(means) * 100,
               ifelse(sds == 0, 0, NA_real_))
  edges <- data.frame(
    from = edg$from,
    to = edg$to,
    mean = means,
    sd = sds,
    cv = cv,
    stringsAsFactors = FALSE
  )

  median_cv <- if (any(is.finite(cv))) stats::median(cv[is.finite(cv)]) else
    NA_real_
  pr <- suppressWarnings(stats::cor(t(V)))
  median_pearson <- stats::median(pr[upper.tri(pr)])

  list(edges = edges, median_cv = median_cv, median_pearson = median_pearson,
       runs = runs)
}
