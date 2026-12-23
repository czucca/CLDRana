#' Loop participation of each variable
#'
#' `cld_loop_participation()` counts, for every variable of the diagram, how
#' many feedback loops it belongs to, split by loop polarity:
#' `n_reinforcing` counts the loops with positive sign product (growth
#' engines) and `n_balancing` the loops with negative product (regulators).
#' Optionally reports each variable's share of all loops. Variables outside
#' all feedback structures get zero counts; participation is strictly positive
#' if and only if the variable lies in a strongly connected component with at
#' least two variables (or has a self-loop).
#'
#' This function belongs to the leverage-point analysis (the node-level "how
#' many times a node is inside a loop" signal): the reinforcing/balancing
#' distinction is kept, with the two counts reported separately and never
#' merged. It reuses the loop enumeration engine of the loops component
#' ([cld_loops()]) — one enumeration, two consumers — with the same length
#' bounds; when a bound is active, counts are relative to the loops within
#' the bound. See the methods note `docs/loop-participation.pdf` in the
#' package sources for the formal definitions and properties.
#'
#' @param x A causal loop diagram of class `cldrana`, created with
#'   [import_cld()].
#' @param min_length Minimum loop length to include. Default `1` (all loops,
#'   including self-loops).
#' @param max_length Maximum loop length to include. Default `NULL` (no
#'   limit).
#' @param share Logical; if `TRUE` (default) a `share` column is added with
#'   the fraction of all enumerated loops containing the variable.
#'
#' @return A data frame with one row per variable and columns `node`,
#'   `n_loops`, `n_reinforcing`, `n_balancing`, and (if `share = TRUE`)
#'   `share`.
#'
#' @seealso [cld_loops()] for the loops themselves,
#'   [cld_loop_summary()] for counts by length and polarity.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' CLDRana::cld_loop_participation(CLDRana::import_cld(edg))
#' @export
cld_loop_participation <- function(x, min_length = 1, max_length = NULL,
                                   share = TRUE) {
  .check_cld(x)
  if (!is.logical(share) || length(share) != 1L || is.na(share)) {
    stop("`share` must be TRUE or FALSE", call. = FALSE)
  }
  bounds <- .check_loop_bounds(min_length, max_length, length(x$nodes))
  cyc <- .enumerate_loops(.cld_adjacency(x), bounds$min, bounds$max)
  signs <- .cld_signs(x)
  n_loops <- n_reinf <- n_bal <- stats::setNames(
    rep(0L, length(x$nodes)), x$nodes
  )
  for (cycle in cyc) {
    reinforcing <- .loop_sign_product(cycle, signs) > 0L
    for (v in cycle) {
      n_loops[[v]] <- n_loops[[v]] + 1L
      if (reinforcing) {
        n_reinf[[v]] <- n_reinf[[v]] + 1L
      } else {
        n_bal[[v]] <- n_bal[[v]] + 1L
      }
    }
  }
  out <- data.frame(
    node = x$nodes,
    n_loops = unname(n_loops),
    n_reinforcing = unname(n_reinf),
    n_balancing = unname(n_bal),
    stringsAsFactors = FALSE
  )
  if (isTRUE(share)) {
    out$share <- if (length(cyc) > 0L) out$n_loops / length(cyc) else 0
  }
  out
}
