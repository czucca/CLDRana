#' Node-level centrality measures of a causal loop diagram
#'
#' `cld_centrality()` computes standard node-level centrality measures on the
#' diagram: in-, out- and total degree, betweenness centrality (shortest-path
#' routing on the diagram's structure), and eigenvector centrality. These are
#' the candidate measures for the leverage-point analysis; they should be
#' validated with [cld_cug_test()] before being used to identify leverage
#' factors (Zucca et al. 2023).
#'
#' Eigenvector centrality is computed by power iteration on the \emph{signed}
#' adjacency. When the sign structure prevents convergence (e.g. a diagram
#' whose dominant feedback is a single balancing loop, whose adjacency has a
#' complex spectrum), the function falls back to the magnitude matrix
#' \code{abs(A)} with a warning; the returned values are then based on link
#' magnitudes and are rescaled so the maximum equals 1. For \emph{acyclic}
#' diagrams the dominant eigenvalue is 0 and the eigenvector column is 0 for
#' all variables (the measure is degenerate without feedback).
#'
#' @param x A causal loop diagram of class `cldrana`, created with
#'   [import_cld()].
#'
#' @return A data frame with one row per variable and columns `node`,
#'   `in_degree`, `out_degree`, `total_degree`, `betweenness`, and
#'   `eigenvector`.
#'
#' @seealso [cld_cug_test()] to validate the measures,
#'   [cld_leverage()] for the triangulated leverage analysis,
#'   [cld_loop_participation()] for the feedback-embeddedness evidence.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' cld_centrality(import_cld(edg))
#' @export
cld_centrality <- function(x) {
  .check_cld(x)
  A <- .cld_adjacency_matrix(x)
  n <- nrow(A)
  G <- A != 0
  in_degree <- as.integer(colSums(G))
  out_degree <- as.integer(rowSums(G))
  data.frame(
    node = x$nodes,
    in_degree = in_degree,
    out_degree = out_degree,
    total_degree = in_degree + out_degree,
    betweenness = .betweenness_centrality(G),
    eigenvector = .eigenvector_centrality(A),
    stringsAsFactors = FALSE
  )
}

# Signed adjacency matrix (rows = sources, columns = targets) ----------------
# @noRd
.cld_adjacency_matrix <- function(x) {
  n <- length(x$nodes)
  A <- matrix(0, n, n, dimnames = list(x$nodes, x$nodes))
  edg <- x$edges
  if (nrow(edg) > 0L) {
    A[cbind(match(edg$from, x$nodes), match(edg$to, x$nodes))] <- edg$sign
  }
  A
}

# Breadth-first search from s on a binary adjacency matrix G: distances and
# number of shortest paths from s to every node.
# @noRd
.bfs_paths <- function(G, s) {
  n <- nrow(G)
  d <- rep(Inf, n)
  sig <- rep(0, n)
  d[s] <- 0
  sig[s] <- 1
  queue <- s
  qi <- 1L
  while (qi <= length(queue)) {
    u <- queue[qi]
    qi <- qi + 1L
    for (v in which(G[u, ])) {
      if (is.infinite(d[v])) {
        d[v] <- d[u] + 1
        sig[v] <- sig[u]
        queue <- c(queue, v)
      } else if (d[v] == d[u] + 1) {
        sig[v] <- sig[v] + sig[u]
      }
    }
  }
  list(d = d, sig = sig)
}

# Unweighted betweenness centrality via shortest-path counting ---------------
# @noRd
.betweenness_centrality <- function(G) {
  n <- nrow(G)
  bet <- numeric(n)
  if (n < 3L) {
    return(bet)
  }
  # forward distances/path counts from every node, and the same on the
  # reversed graph (i.e. distances/paths TO every node)
  dF <- matrix(Inf, n, n)
  sF <- matrix(0, n, n)
  dB <- matrix(Inf, n, n)
  sB <- matrix(0, n, n)
  for (i in seq_len(n)) {
    r <- .bfs_paths(G, i)
    dF[i, ] <- r$d
    sF[i, ] <- r$sig
    r <- .bfs_paths(t(G), i)
    dB[i, ] <- r$d
    sB[i, ] <- r$sig
  }
  for (s in seq_len(n)) {
    for (t in seq_len(n)) {
      if (s == t || !is.finite(dF[s, t])) next
      stot <- sF[s, t]
      for (v in seq_len(n)) {
        if (v == s || v == t) next
        if (is.finite(dF[s, v]) && is.finite(dB[t, v]) &&
            dF[s, v] + dB[t, v] == dF[s, t]) {
          bet[v] <- bet[v] + sF[s, v] * sB[t, v] / stot
        }
      }
    }
  }
  bet
}

# Power iteration for the dominant eigenvector -------------------------------
# @noRd
.power_iteration <- function(B, max_iter = 1000L, tol = 1e-8) {
  n <- nrow(B)
  x <- rep(1, n) / sqrt(n)
  for (i in seq_len(max_iter)) {
    y <- as.numeric(B %*% x)
    lam <- sqrt(sum(y^2))
    if (lam < .Machine$double.eps) {
      return(list(x = rep(0, n), converged = TRUE))
    }
    x_new <- y / lam
    diff <- max(abs(x_new - x))
    x <- x_new
    if (diff < tol) {
      return(list(x = x, converged = TRUE))
    }
  }
  list(x = x, converged = FALSE)
}

# Sign-aware eigenvector centrality with magnitude fallback ------------------
# @noRd
.eigenvector_centrality <- function(A) {
  n <- nrow(A)
  if (n == 0L || all(A == 0)) {
    return(rep(0, n))
  }
  r <- .power_iteration(t(A))
  if (!r$converged) {
    warning("eigenvector centrality did not converge on the signed ",
            "adjacency (the sign structure does not admit a real dominant ",
            "eigenvector); using link magnitudes instead", call. = FALSE)
    r <- .power_iteration(t(abs(A)))
  }
  v <- r$x
  mx <- max(abs(v))
  if (mx > 0) v <- v / mx
  v
}
