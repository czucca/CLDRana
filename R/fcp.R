#' Fuzzy Flow Capacity Pre-processing for community detection
#'
#' `cld_fcp()` implements the customizable Flow Capacity Pre-processing of
#' Bucci Cintra, Zucca and Kaymak (FUZZ-IEEE 2025, Algorithm 1) on top of a
#' Fuzzy Causal Loop Diagram: the FCLD weight magnitudes are the flow
#' (Eq. 4), the flow-directed interaction index is computed from them
#' (Eq. 5), and the blended weight matrix
#'
#' \deqn{F = \alpha A + (1 - \alpha) I^D, \qquad A = |W|}
#'
#' is fed to a community detection algorithm while the mixing parameter
#' \eqn{\alpha} is tuned on a training set of diagrams by maximizing the
#' directed modularity (Leicht & Newman 2008).
#'
#' As in the paper's own setup, both \eqn{A} and \eqn{I^D} derive from the
#' same flow information, so the blend mixes scale and normalization — the
#' reason why, there as here, FCP gains are largest for algorithms whose
#' baseline partition is already approximately correct.
#'
#' Two documented limitations (see also the package-level disclaimer):
#' modularity is the only implemented quality function (NMI- and
#' kappa-based alternatives presuppose ground-truth communities and are
#' deferred), and `"louvain"` is the paper's primary algorithm reimplemented
#' here as a directed, weighted local-moving Louvain optimizing the same
#' directed modularity \eqn{Q_d} (igraph's Louvain and Leiden are
#' undirected-only, and Girvan-Newman — igraph's one directed method — is
#' offered as the hierarchical alternative). Self-loops are removed from
#' the blended matrix before detection (with a warning) as they are not
#' used by the algorithms.
#'
#' @param x A fuzzified diagram of class `fcldrana`, created with
#'   [cld_fuzzy()]; the FCLD weights are the flow.
#' @param algorithm Community detection algorithm: `"louvain"` (default; the
#'   directed local-moving implementation of this package, run on the
#'   blended matrix, no extra dependency) or `"girvan_newman"`
#'   (igraph's directed hierarchical method; requires the optional
#'   `igraph` package; the partition is the dendrogram cut maximizing
#'   directed modularity, with edge weights used as distances \eqn{1/F}, so
#'   stronger relationships are shorter).
#' @param alpha_range Numeric vector of candidate mixing parameters in
#'   \eqn{[0, 1]}. Default `seq(0, 1, by = 0.1)`.
#' @param runs Number of executions per (diagram, alpha) pair, averaged for
#'   the training quality and maximized for the final partition. Default
#'   `10` (the paper's protocol).
#' @param training Optional list of `fcldrana` diagrams used to tune alpha
#'   (supervised method). Default `NULL`, meaning `list(x)` — tuning on the
#'   target diagram itself, as in the paper's experiments.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A list with components:
#'
#'   * `alpha`: the optimal mixing parameter.
#'   * `quality_table`: data frame with columns `alpha` and `mean_quality`
#'   (averaged over the training set and `runs`).
#'   * `communities`: data frame with columns `node` and `community` for the
#'   target diagram.
#'   * `F`: the blended weight matrix at the optimal alpha.
#'   * `algorithm`: the algorithm used.
#'
#' @seealso [cld_fuzzy()] to build the FCLD, [cld_flow_interaction()] for
#'   the flow index, [cld_modularity()] for the quality function,
#'   [cld_fcp_benchmark()] for synthetic test diagrams.
#'
#' @references
#' Bucci Cintra, F., Zucca, C., & Kaymak, U. (2025). An analysis of
#' customizable fuzzy flow capacity pre-processing for community detection.
#' \emph{IEEE FUZZ 2025}. Leicht, E. A., & Newman, M. E. J. (2008). Community
#' structure in directed networks. \emph{Physical Review Letters}, 100(11),
#' 118703. Blondel, V. D., Guillaume, J.-L., Lambiotte, R., & Lefebvre, E.
#' (2008). Fast unfolding of communities in large networks. \emph{Journal of
#' Statistical Mechanics}, 2008(10), P10008.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' f <- CLDRana::cld_fuzzy(CLDRana::import_cld(edg), seed = 1)
#' res <- CLDRana::cld_fcp(f, alpha_range = seq(0, 1, 0.25), runs = 3, seed = 1)
#' res$communities
#' @export
cld_fcp <- function(x, algorithm = c("louvain", "girvan_newman"),
                    alpha_range = seq(0, 1, by = 0.1), runs = 10,
                    training = NULL, seed = NULL) {
  .check_fuzzy(x)
  algorithm <- match.arg(algorithm)
  if (!is.numeric(alpha_range) || length(alpha_range) == 0L ||
      anyNA(alpha_range) || any(alpha_range < 0) || any(alpha_range > 1)) {
    stop("`alpha_range` must be numeric values in [0, 1]", call. = FALSE)
  }
  alpha_range <- sort(unique(alpha_range))
  if (!is.numeric(runs) || length(runs) != 1L || is.na(runs) ||
      runs < 1 || runs != floor(runs)) {
    stop("`runs` must be a single integer >= 1", call. = FALSE)
  }
  runs <- as.integer(runs)
  if (is.null(training)) training <- list(x)
  if (!is.list(training) || length(training) == 0L) {
    stop("`training` must be NULL or a list of fcldrana diagrams",
         call. = FALSE)
  }
  for (g in training) .check_fuzzy(g)
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L) {
      stop("`seed` must be NULL or a single number", call. = FALSE)
    }
    set.seed(seed)
  }

  blend <- function(g, alpha) {
    A <- abs(g$weights)
    alpha * A + (1 - alpha) * cld_flow_interaction(g)
  }

  detect <- function(F) {
    if (any(diag(F) != 0)) {
      warning("self-loops are ignored by the community detection ",
              "algorithms; they were removed from the blended matrix",
              call. = FALSE)
      diag(F) <- 0
    }
    if (algorithm == "louvain") {
      mem <- .louvain_directed(F)
    } else {
      if (!requireNamespace("igraph", quietly = TRUE)) {
        stop("algorithm 'girvan_newman' requires the 'igraph' package ",
             "(install it, or use algorithm = 'louvain')", call. = FALSE)
      }
      g <- igraph::graph_from_adjacency_matrix(F, mode = "directed",
                                               weighted = TRUE,
                                               diag = TRUE)
      # Girvan-Newman: edge betweenness treats weights as distances, so
      # stronger flow (higher F) must be the shorter route
      igraph::E(g)$weight <- 1 / igraph::E(g)$weight
      com <- igraph::cluster_edge_betweenness(g, directed = TRUE,
                                              weights = igraph::E(g)$weight)
      mem <- as.integer(com$membership)
    }
    list(membership = mem, quality = cld_modularity(F, mem))
  }

  # alpha search on the training set
  quality_table <- data.frame(alpha = alpha_range,
                              mean_quality = NA_real_)
  for (a in seq_along(alpha_range)) {
    qsum <- 0
    for (g in training) {
      F <- blend(g, alpha_range[a])
      qs <- replicate(runs, detect(F)$quality)
      qsum <- qsum + mean(qs)
    }
    quality_table$mean_quality[a] <- qsum / length(training)
  }
  best_alpha <- alpha_range[which.max(quality_table$mean_quality)]

  # final application to the target diagram: keep the best of `runs`
  F_final <- blend(x, best_alpha)
  best_quality <- -Inf
  best_membership <- NULL
  for (r in seq_len(runs)) {
    res <- detect(F_final)
    if (res$quality > best_quality) {
      best_quality <- res$quality
      best_membership <- res$membership
    }
  }

  list(
    alpha = best_alpha,
    quality_table = quality_table,
    communities = data.frame(node = x$nodes, community = best_membership,
                             stringsAsFactors = FALSE),
    F = F_final,
    algorithm = algorithm
  )
}

# Directed, weighted local-moving Louvain (base R) ---------------------------
# Optimizes the directed modularity Q_d (Leicht-Newman) by iteratively
# moving single nodes to the neighbouring community with the largest gain,
# until no move improves. Single-level (no community aggregation), which is
# ample for CLD-sized diagrams. Returns an integer membership vector.
# @noRd
.louvain_directed <- function(F, max_pass = 50) {
  n <- nrow(F)
  m <- sum(F)
  if (m <= 0 || n == 0) {
    return(rep(1L, n))
  }
  kout <- rowSums(F)
  kin <- colSums(F)
  mem <- seq_len(n)
  # per-community state: internal weight, total out-weight, total in-weight
  in_c <- diag(F)
  Sout <- kout
  Sin <- kin

  improved <- TRUE
  pass <- 0L
  while (improved && pass < max_pass) {
    improved <- FALSE
    pass <- pass + 1L
    for (i in sample(seq_len(n))) {
      a <- mem[i]
      nbs <- unique(c(mem[which(F[i, ] != 0)], mem[which(F[, i] != 0)]))
      wout_a <- sum(F[i, mem == a])
      win_a <- sum(F[mem == a, i])
      Aii <- F[i, i]
      best_dq <- 0
      best_c <- a
      for (c in unique(c(a, nbs))) {
        if (c == a) next
        wout_c <- sum(F[i, mem == c])
        win_c <- sum(F[mem == c, i])
        # community a after removing i
        in_a_new <- in_c[a] - (wout_a + win_a - Aii)
        Sout_a <- Sout[a] - kout[i]
        Sin_a <- Sin[a] - kin[i]
        # community c after inserting i
        in_c_new <- in_c[c] + wout_c + win_c
        Sout_c <- Sout[c] + kout[i]
        Sin_c <- Sin[c] + kin[i]
        dq <- (in_c_new - Sout_c * Sin_c / m -
                 (in_c[c] - Sout[c] * Sin[c] / m)) +
              (in_a_new - Sout_a * Sin_a / m -
                 (in_c[a] - Sout[a] * Sin[a] / m))
        if (dq > best_dq + 1e-12) {
          best_dq <- dq
          best_c <- c
        }
      }
      if (best_c != a) {
        wout_b <- sum(F[i, mem == best_c])
        win_b <- sum(F[mem == best_c, i])
        in_c[a] <- in_c[a] - (wout_a + win_a - Aii)
        Sout[a] <- Sout[a] - kout[i]
        Sin[a] <- Sin[a] - kin[i]
        in_c[best_c] <- in_c[best_c] + wout_b + win_b
        Sout[best_c] <- Sout[best_c] + kout[i]
        Sin[best_c] <- Sin[best_c] + kin[i]
        mem[i] <- best_c
        improved <- TRUE
      }
    }
  }
  as.integer(factor(mem, levels = unique(mem)))
}
