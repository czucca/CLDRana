#' Convert a causal loop diagram into a Fuzzy Causal Loop Diagram
#'
#' `cld_fuzzy()` implements the FCLD construction of Zucca, Dortmans,
#' Bocsárdi and Kaymak (IPMU 2026): a modified random walk (PageRank-style)
#' learns, from the diagram's own structure, an importance weight for every
#' causal relationship. The result is a diagram of class `c("fcldrana",
#' "cldrana")` — the original validated data object with an added `weights`
#' matrix W in the FCM range from -1 to 1: magnitude = topological importance of
#' the relationship, sign = the original polarity.
#'
#' Algorithm (3 steps): (1) build a transition matrix by row-normalizing the
#' adjacency, replacing dangling nodes with a uniform distribution and adding
#' teleportation `T_mod = damping * T + (1 - damping)/n`; (2) perform `walks`
#' random walks of length `walk_length` from every node and record edge
#' traversal frequencies (only hops onto edges of the original diagram
#' count); (3) normalize the frequencies by their global maximum and apply
#' the edge polarity. Complexity is linear in the number of walk steps.
#'
#' Defaults follow the paper: damping 0.85 (PageRank convention), 40 walks
#' per node of 20 steps.
#'
#' @param x A causal loop diagram of class `cldrana`, created with
#'   [import_cld()].
#' @param damping Teleportation factor in (0, 1). Default `0.85`.
#' @param walks Number of random walks initiated from each node. Default
#'   `40`.
#' @param walk_length Number of steps per walk. Default `20`.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return The input diagram, of class `c("fcldrana", "cldrana")`, with two
#'   added components: `weights` (n x n matrix, `W[i, j]` between -1 and 1 for
#'   existing links, 0 otherwise) and `fuzzy` (the parameters used).
#'
#' @seealso [cld_fuzzy_stability()] to assess weight reproducibility,
#'   [cld_fuzzy_centrality()] for weighted centrality measures.
#'
#' @references
#' Zucca, C., Dortmans, J., Bocsárdi, A. G., & Kaymak, U. (2026). Fuzzy
#' Causal Loop Diagrams: Structure-Informed Diagrams Enabling Qualitative
#' Information for Computational Analysis of Systems. \emph{IPMU 2026},
#' CCIS 3021, pp. 281-294.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' f <- CLDRana::cld_fuzzy(CLDRana::import_cld(edg), seed = 1)
#' f$weights
#' @export
cld_fuzzy <- function(x, damping = 0.85, walks = 40, walk_length = 20,
                      seed = NULL) {
  .check_cld(x)
  if (!is.numeric(damping) || length(damping) != 1L || is.na(damping) ||
      damping <= 0 || damping >= 1) {
    stop("`damping` must be a single number in (0, 1)", call. = FALSE)
  }
  if (!is.numeric(walks) || length(walks) != 1L || is.na(walks) ||
      walks < 1 || walks != floor(walks)) {
    stop("`walks` must be a single integer >= 1", call. = FALSE)
  }
  if (!is.numeric(walk_length) || length(walk_length) != 1L ||
      is.na(walk_length) || walk_length < 1 ||
      walk_length != floor(walk_length)) {
    stop("`walk_length` must be a single integer >= 1", call. = FALSE)
  }
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L) {
      stop("`seed` must be NULL or a single number", call. = FALSE)
    }
    set.seed(seed)
  }
  W <- .fuzzy_weights(x, damping, walks, walk_length)
  x$weights <- W
  x$fuzzy <- list(damping = damping, walks = as.integer(walks),
                  walk_length = as.integer(walk_length))
  class(x) <- c("fcldrana", "cldrana")
  x
}

# Internal check that f is a fuzzified diagram -------------------------------
# @noRd
.check_fuzzy <- function(f) {
  if (!inherits(f, "cldrana") || is.null(f$weights) ||
      !is.matrix(f$weights) ||
      !identical(dim(f$weights), rep(length(f$nodes), 2L))) {
    stop("`f` must be a fuzzified diagram created with cld_fuzzy()",
         call. = FALSE)
  }
}

# Algorithm 1: weight assignment to a CLD ------------------------------------
# @noRd
.fuzzy_weights <- function(x, damping, walks, walk_length) {
  A <- .cld_adjacency_matrix(x)
  n <- nrow(A)
  G <- A != 0

  # Step 1: transition matrix (row-stochastic, dangling rows uniform,
  # teleportation)
  rs <- rowSums(G)
  T0 <- G / pmax(rs, 1)
  dangling <- rs == 0
  if (any(dangling)) T0[dangling, ] <- 1 / n
  Tm <- damping * T0 + (1 - damping) / n
  cumT <- t(apply(Tm, 1L, cumsum))

  # Step 2: random walks, counting traversals of original edges
  Freq <- matrix(0, n, n)
  walks <- as.integer(walks)
  walk_length <- as.integer(walk_length)
  for (v in seq_len(n)) {
    pos <- rep(v, walks)
    for (step in seq_len(walk_length)) {
      r <- stats::runif(walks)
      # one sample from row pos[k] of Tm for each walk
      nxt <- max.col(cumT[pos, , drop = FALSE] >= r, ties.method = "first")
      nxt <- pmin(nxt, n)
      exists <- A[cbind(pos, nxt)] != 0
      if (any(exists)) {
        key <- (pos[exists] - 1L) * n + nxt[exists]
        Freq <- Freq + matrix(tabulate(key, n * n), n, n, byrow = TRUE)
      }
      pos <- nxt
    }
  }

  # Step 3: normalize by the global maximum, apply polarity
  fmax <- max(Freq)
  if (fmax == 0) {
    return(matrix(0, n, n, dimnames = dimnames(A)))
  }
  Freq / fmax * A
}
