#' Directed, flow-weighted synthetic benchmark (modified LFR)
#'
#' `cld_fcp_benchmark()` generates the synthetic test networks of Bucci
#' Cintra, Zucca and Kaymak (FUZZ-IEEE 2025, §IV): a modified Lancichinetti–
#' Fortunato–Radicchi benchmark in which the graph is directed, nodes are
#' planted in ground-truth communities with a mixing parameter `mu`
#' (fraction of out-links leaving the community), and edge weights are
#' **max-flows**: \eqn{w_{ij} = maxflow(i, j)} computed on the unit-capacity
#' graph by an Edmonds–Karp algorithm (base R implementation).
#'
#' The result is directly consumable by [cld_fcp()]: the diagram is returned
#' as an `fcldrana`-compatible object whose weights carry the max-flow values
#' (all polarities positive — flows are non-negative quantities).
#'
#' Default parameters reproduce the paper's "Small50" configuration
#' (Table II: tau1 = 3, tau2 = 1.5, mu = 0.225, average degree 4, minimum
#' community size 6). Edmonds–Karp in base R scales poorly beyond a few
#' hundred nodes: it runs one max-flow per link, so keep `n` moderate
#' (up to ~250 with patience).
#'
#' @param n Number of nodes. Default `50`.
#' @param tau1 Power-law exponent of the degree distribution. Default `3`.
#' @param tau2 Power-law exponent of the community-size distribution.
#'   Default `1.5`.
#' @param mu Mixing parameter: fraction of out-links leaving the node's
#'   community. Default `0.225`.
#' @param avg_degree Target average out-degree. Default `4`.
#' @param min_community Minimum community size. Default `6`.
#' @param max_iter Maximum attempts to place out-stubs without creating
#'   self-loops or duplicate links (excess stubs are dropped). Default `100`.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A list with components:
#'
#'   * `diagram`: an `fcldrana`-compatible object (all-positive flows, class
#'   `c("fcldrana", "cldrana")`) with `weights` = max-flow values.
#'   * `communities`: integer community label per node (ground truth).
#'
#' @references
#' Bucci Cintra, F., Zucca, C., & Kaymak, U. (2025). An analysis of
#' customizable fuzzy flow capacity pre-processing for community detection.
#' \emph{IEEE FUZZ 2025}. Lancichinetti, A., Fortunato, S., & Radicchi, F.
#' (2008). Benchmark graphs for testing community detection algorithms.
#' \emph{Physical Review E}, 78(4), 046110.
#'
#' @examples
#' b <- CLDRana::cld_fcp_benchmark(n = 20, min_community = 4, seed = 1)
#' table(b$communities)
#' @export
cld_fcp_benchmark <- function(n = 50, tau1 = 3, tau2 = 1.5, mu = 0.225,
                              avg_degree = 4, min_community = 6,
                              max_iter = 100, seed = NULL) {
  if (!is.numeric(n) || length(n) != 1L || n < 2 || n != floor(n)) {
    stop("`n` must be a single integer >= 2", call. = FALSE)
  }
  n <- as.integer(n)
  if (!is.numeric(tau1) || tau1 <= 1 || !is.numeric(tau2) || tau2 <= 1) {
    stop("`tau1` and `tau2` must be numbers > 1", call. = FALSE)
  }
  if (!is.numeric(mu) || length(mu) != 1L || mu < 0 || mu > 1) {
    stop("`mu` must be a number in [0, 1]", call. = FALSE)
  }
  if (!is.numeric(avg_degree) || avg_degree < 1) {
    stop("`avg_degree` must be a number >= 1", call. = FALSE)
  }
  if (!is.numeric(min_community) || min_community < 2 ||
      min_community > n) {
    stop("`min_community` must be between 2 and `n`", call. = FALSE)
  }
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L) {
      stop("`seed` must be NULL or a single number", call. = FALSE)
    }
    set.seed(seed)
  }

  nodes <- as.character(seq_len(n))

  ## 1. degree sequence: power law in [1, kmax], rescaled to avg_degree
  kmax <- min(n - 1L, max(2L, as.integer(avg_degree * 5)))
  deg <- .pl_sample(n, tau1, 1, kmax)
  deg <- pmax(1L, round(deg * avg_degree / mean(deg)))
  deg <- pmin(deg, n - 1L)

  ## 2. community sizes: power law in [min_community, n] until n is filled
  sizes <- integer(0)
  total <- 0L
  while (total < n) {
    s <- .pl_sample(1, tau2, min_community, n)
    if (total + s > n) s <- n - total
    if (s < min_community && n - total >= min_community) s <- min_community
    sizes <- c(sizes, s)
    total <- total + s
  }
  membership <- rep(seq_along(sizes), times = sizes)
  members <- split(seq_len(n), membership)

  ## 3. out-stubs: (1 - mu) intra, mu inter community (independent quotas;
  ## rounding and pool exhaustion may yield slightly fewer links, and excess
  ## stubs are dropped rather than converted, preserving the mu semantics)
  from <- integer(0)
  to <- integer(0)
  for (i in seq_len(n)) {
    comm <- members[[as.character(membership[i])]]
    n_intra <- round((1 - mu) * deg[i])
    targets <- integer(0)
    if (n_intra > 0L && length(comm) > 1L) {
      targets <- .sample_targets(setdiff(comm, i), n_intra, from, to, i,
                                 max_iter)
    }
    n_inter <- round(mu * deg[i])
    if (n_inter > 0L) {
      outside <- setdiff(seq_len(n), comm)
      if (length(outside) > 0L) {
        targets <- c(targets, .sample_targets(outside, n_inter, from, to, i,
                                              max_iter))
      }
    }
    from <- c(from, rep(i, length(targets)))
    to <- c(to, targets)
  }
  keep <- from != to
  from <- from[keep]
  to <- to[keep]

  ## 4. max-flow weights: w_ij = maxflow(i, j) on the unit-capacity graph
  G <- matrix(0, n, n)
  G[cbind(from, to)] <- 1
  W <- matrix(0, n, n)
  for (e in seq_along(from)) {
    W[from[e], to[e]] <- .maxflow_unit(G, from[e], to[e])
  }

  edg <- data.frame(
    from = nodes[from],
    to = nodes[to],
    sign = rep("+", length(from)),
    stringsAsFactors = FALSE
  )
  diagram <- import_cld(edg)
  diagram$weights <- W
  diagram$fuzzy <- list(source = "cld_fcp_benchmark")
  class(diagram) <- c("fcldrana", "cldrana")

  list(diagram = diagram, communities = membership)
}

# Power-law sample via inverse CDF on [xmin, xmax] ---------------------------
# @noRd
.pl_sample <- function(n_samples, tau, xmin, xmax) {
  u <- stats::runif(n_samples)
  p1 <- xmin^(1 - tau)
  p2 <- xmax^(1 - tau)
  round(((u * (p2 - p1) + p1))^(1 / (1 - tau)))
}

# Sample distinct targets from a candidate pool, avoiding already-present
# links; excess requests are silently dropped after max_iter retries.
# @noRd
.sample_targets <- function(pool, k, from, to, self, max_iter) {
  if (length(pool) == 0L || k <= 0L) return(integer(0))
  taken <- unique(paste(from, to, sep = "->"))
  targets <- integer(0)
  for (iter in seq_len(max(1L, as.integer(max_iter)))) {
    cand <- sample(pool, k, replace = TRUE)
    cand <- cand[cand != self]
    new_keys <- paste(rep(self, length(cand)), cand, sep = "->")
    ok <- !new_keys %in% c(taken, paste(self, targets, sep = "->"))
    targets <- c(targets, unique(cand[ok]))
    if (length(targets) >= k) break
  }
  targets[seq_len(min(k, length(targets)))]
}

# Edmonds-Karp max-flow on a unit-capacity graph -----------------------------
# Returns the number of edge-disjoint paths from s to t.
# @noRd
.maxflow_unit <- function(G, s, t) {
  n <- nrow(G)
  R <- G
  flow <- 0L
  repeat {
    prev <- integer(n)
    prev[s] <- s
    queue <- s
    qi <- 1L
    found <- FALSE
    while (qi <= length(queue) && !found) {
      u <- queue[qi]
      qi <- qi + 1L
      for (v in which(R[u, ] > 0)) {
        if (prev[v] == 0L) {
          prev[v] <- u
          queue <- c(queue, v)
          if (v == t) {
            found <- TRUE
            break
          }
        }
      }
    }
    if (!found) break
    v <- t
    while (v != s) {
      u <- prev[v]
      R[u, v] <- R[u, v] - 1
      R[v, u] <- R[v, u] + 1
      v <- u
    }
    flow <- flow + 1L
    if (flow >= n) break  # more edge-disjoint paths than nodes is impossible
  }
  flow
}
