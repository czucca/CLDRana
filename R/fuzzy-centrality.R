#' Weighted centrality measures of a Fuzzy Causal Loop Diagram
#'
#' `cld_fuzzy_centrality()` computes node-level centrality measures on the
#' FCLD weight matrix, the FCLD-side evidence for the leverage-point analysis
#' (Zucca et al., IPMU 2026, Sect. 4.3): strength degrees (sums of absolute
#' weights), weighted betweenness (shortest paths with causal distance defined
#' as the inverse of link importance, so stronger relationships are shorter),
#' and weighted eigenvector centrality.
#'
#' As in `cld_centrality()`, eigenvector centrality is computed by power
#' iteration on the signed weight matrix, falling back to link magnitudes
#' (with a warning) when the sign structure admits no real dominant
#' eigenvector. Values are rescaled so the maximum equals 1. For acyclic
#' weight structures (e.g. a weighted chain without feedback) the dominant
#' eigenvalue is 0 and the eigenvector column is 0 for all variables.
#'
#' @param f A fuzzified diagram of class `fcldrana`, created with
#'   [cld_fuzzy()].
#'
#' @return A data frame with one row per variable and columns `node`,
#'   `out_strength`, `in_strength`, `total_strength`, `betweenness`, and
#'   `eigenvector`.
#'
#' @seealso [cld_fuzzy()] for the weight assignment,
#'   [cld_centrality()] for the unweighted counterparts,
#'   [cld_leverage()] for the unweighted triangulation.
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
#' CLDRana::cld_fuzzy_centrality(f)
#' @export
cld_fuzzy_centrality <- function(f) {
  .check_fuzzy(f)
  W <- f$weights
  n <- nrow(W)
  M <- abs(W)
  out_strength <- as.numeric(rowSums(M))
  in_strength <- as.numeric(colSums(M))
  D <- ifelse(M > 0, 1 / M, Inf)
  data.frame(
    node = f$nodes,
    out_strength = out_strength,
    in_strength = in_strength,
    total_strength = out_strength + in_strength,
    betweenness = .weighted_betweenness(D),
    eigenvector = .fuzzy_eigenvector(W),
    stringsAsFactors = FALSE
  )
}

# Sign-aware eigenvector centrality on the FCLD weight matrix ----------------
# @noRd
.fuzzy_eigenvector <- function(W) {
  n <- nrow(W)
  if (n == 0L || all(W == 0)) {
    return(rep(0, n))
  }
  r <- .power_iteration(t(W))
  if (!r$converged) {
    warning("eigenvector centrality did not converge on the signed ",
            "weight matrix; using link magnitudes instead", call. = FALSE)
    r <- .power_iteration(t(abs(W)))
  }
  v <- r$x
  mx <- max(abs(v))
  if (mx > 0) v <- v / mx
  v
}

# Dijkstra with shortest-path counting: distances and number of shortest
# paths from s to every node on the distance matrix D.
# @noRd
.dijkstra_paths <- function(D, s) {
  n <- nrow(D)
  d <- rep(Inf, n)
  sig <- rep(0, n)
  d[s] <- 0
  sig[s] <- 1
  settled <- rep(FALSE, n)
  tol <- 1e-9
  repeat {
    cand <- which(!settled & is.finite(d))
    if (length(cand) == 0L) break
    u <- cand[which.min(d[cand])]
    settled[u] <- TRUE
    for (v in which(is.finite(D[u, ]))) {
      if (settled[v]) next
      nd <- d[u] + D[u, v]
      if (nd < d[v] - tol) {
        d[v] <- nd
        sig[v] <- sig[u]
      } else if (abs(nd - d[v]) <= tol) {
        sig[v] <- sig[v] + sig[u]
      }
    }
  }
  list(d = d, sig = sig)
}

# Weighted betweenness centrality on a distance matrix -----------------------
# @noRd
.weighted_betweenness <- function(D) {
  n <- nrow(D)
  bet <- numeric(n)
  if (n < 3L) {
    return(bet)
  }
  dF <- matrix(Inf, n, n)
  sF <- matrix(0, n, n)
  dB <- matrix(Inf, n, n)
  sB <- matrix(0, n, n)
  for (i in seq_len(n)) {
    r <- .dijkstra_paths(D, i)
    dF[i, ] <- r$d
    sF[i, ] <- r$sig
    r <- .dijkstra_paths(t(D), i)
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
            abs(dF[s, v] + dB[t, v] - dF[s, t]) <= 1e-9) {
          bet[v] <- bet[v] + sF[s, v] * sB[t, v] / stot
        }
      }
    }
  }
  bet
}
