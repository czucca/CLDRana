#' Find all feedback loops in a causal loop diagram
#'
#' `cld_loops()` enumerates every simple directed feedback loop of `x` and
#' classifies its polarity: the product of the loop's edge signs is +1 for a
#' \emph{reinforcing} loop and -1 for a \emph{balancing} loop. Each loop is
#' reported exactly once, with its node names in traversal order (canonically
#' rotated so the lexicographically smallest node comes first). Self-loops
#' (length 1) are included by default.
#'
#' Enumeration can be bounded with `min_length` and `max_length` to guard
#' against the exponential growth of the loop set in dense diagrams; when a
#' bound is active, the result is exact for all loops within the bound.
#'
#' @param x A causal loop diagram of class `cldrana`, created with
#'   [import_cld()].
#' @param min_length Minimum loop length (number of variables/edges in the
#'   loop). Default `1`, which includes self-loops; use `2` to exclude them.
#' @param max_length Maximum loop length. Default `NULL` means no limit (all
#'   lengths up to the number of nodes); a value larger than the number of
#'   nodes is capped at it.
#'
#' @return A data frame with one row per loop and columns:
#'
#'   * `loop`: loop identifier (`loop_1`, `loop_2`, ...), ordered by length
#'   then polarity (reinforcing first).
#'   * `length`: number of variables (edges) in the loop.
#'   * `polarity`: `"reinforcing"` if the product of edge signs is +1,
#'   `"balancing"` if it is -1.
#'   * `sign_product`: the product of the loop's edge signs (+1 or -1).
#'   * `nodes`: list column with the loop's variable names in traversal order.
#'
#'   Returns a zero-row data frame if no loop satisfies the bounds.
#'
#' @seealso [cld_loop_summary()] for counts by length and polarity,
#'   [cld_loop_participation()] for per-node counts.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' CLDRana::cld_loops(CLDRana::import_cld(edg))
#' @export
cld_loops <- function(x, min_length = 1, max_length = NULL) {
  .check_cld(x)
  bounds <- .check_loop_bounds(min_length, max_length, length(x$nodes))
  cyc <- .enumerate_loops(.cld_adjacency(x), bounds$min, bounds$max)
  if (length(cyc) == 0L) {
    return(.empty_loops_df())
  }
  signs <- .cld_signs(x)
  products <- vapply(cyc, function(nodes) .loop_sign_product(nodes, signs),
                     integer(1))
  ord <- order(lengths(cyc), -products)
  cyc <- cyc[ord]
  products <- products[ord]
  data.frame(
    loop = sprintf("loop_%d", seq_along(cyc)),
    length = lengths(cyc),
    polarity = ifelse(products > 0L, "reinforcing", "balancing"),
    sign_product = unname(products),
    nodes = I(unname(cyc)),
    stringsAsFactors = FALSE
  )
}

#' Count feedback loops by length and polarity
#'
#' `cld_loop_summary()` classifies the loops of a diagram by length (number of
#' variables) and polarity (reinforcing vs. balancing) and returns the counts,
#' with a final total row.
#'
#' @param x A causal loop diagram of class `cldrana`, or the data frame
#'   returned by [cld_loops()] (so an already-computed loop table can be
#'   summarized without re-enumeration).
#'
#' @return A data frame with columns `length` (loop length; `NA` on the total
#'   row), `reinforcing`, `balancing`, and `total` (row total). One row per
#'   loop length present, plus the total row; if the diagram has no loops, a
#'   single all-zero total row.
#'
#' @seealso [cld_loops()] for the loops themselves.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' CLDRana::cld_loop_summary(CLDRana::import_cld(edg))
#' @export
cld_loop_summary <- function(x) {
  loops <- if (inherits(x, "cldrana")) cld_loops(x) else x
  if (!is.data.frame(loops) ||
      !all(c("length", "polarity") %in% names(loops))) {
    stop("`x` must be a cldrana object or the data frame returned by ",
         "cld_loops()", call. = FALSE)
  }
  if (nrow(loops) == 0L) {
    return(data.frame(length = NA_integer_, reinforcing = 0L,
                      balancing = 0L, total = 0L))
  }
  pol <- ifelse(loops$polarity == "reinforcing", "reinforcing", "balancing")
  lens <- as.integer(loops$length)
  rows <- lapply(sort(unique(lens)), function(l) {
    idx <- lens == l
    c(l, sum(pol[idx] == "reinforcing"), sum(pol[idx] == "balancing"),
      sum(idx))
  })
  mat <- do.call(rbind, rows)
  out <- rbind(mat, c(NA, sum(mat[, 2L]), sum(mat[, 3L]), sum(mat[, 4L])))
  data.frame(
    length = as.integer(out[, 1L]),
    reinforcing = as.integer(out[, 2L]),
    balancing = as.integer(out[, 3L]),
    total = as.integer(out[, 4L])
  )
}

# Validate loop-length bounds ----------------------------------------------
# An explicit max_length < min_length is an error; a min_length beyond the
# number of nodes simply admits no loops (empty result).
# @noRd
.check_loop_bounds <- function(min_length, max_length, n_nodes) {
  if (!is.numeric(min_length) || length(min_length) != 1L ||
      is.na(min_length) || min_length < 1 || min_length != floor(min_length)) {
    stop("`min_length` must be a single integer >= 1", call. = FALSE)
  }
  min_length <- as.integer(min_length)
  if (is.null(max_length)) {
    max_length <- as.integer(n_nodes)
  } else {
    if (!is.numeric(max_length) || length(max_length) != 1L ||
        is.na(max_length) || max_length < 1 ||
        max_length != floor(max_length)) {
      stop("`max_length` must be NULL or a single integer >= 1", call. = FALSE)
    }
    max_length <- as.integer(max_length)
    if (max_length < min_length) {
      stop("`min_length` must not exceed `max_length`", call. = FALSE)
    }
  }
  max_length <- min(max_length, as.integer(n_nodes))
  list(min = min_length, max = max_length)
}

# Internal check that x is a cldrana object ---------------------------------
# @noRd
.check_cld <- function(x) {
  if (!inherits(x, "cldrana")) {
    stop("`x` must be a causal loop diagram created with import_cld()",
         call. = FALSE)
  }
}

# Adjacency list: named list, one character vector of targets per node ------
# @noRd
.cld_adjacency <- function(x) {
  adj <- rep(list(character(0)), length(x$nodes))
  names(adj) <- x$nodes
  edg <- x$edges
  for (i in seq_len(nrow(edg))) {
    adj[[edg$from[i]]] <- c(adj[[edg$from[i]]], edg$to[i])
  }
  adj
}

# Named vector of edge signs keyed by "from->to" ----------------------------
# @noRd
.cld_signs <- function(x) {
  keys <- paste(x$edges$from, "->", x$edges$to, sep = "")
  stats::setNames(x$edges$sign, keys)
}

# Product of edge signs along a closed walk of node names -------------------
# @noRd
.loop_sign_product <- function(nodes, signs) {
  prod <- 1L
  n <- length(nodes)
  for (i in seq_len(n)) {
    key <- paste(nodes[i], "->", nodes[(i %% n) + 1L], sep = "")
    prod <- prod * signs[[key]]
  }
  prod
}

# Enumerate simple directed cycles of an adjacency list within length bounds.
# Each cycle is returned once, canonically rotated so its lexicographically
# smallest node comes first (Johnson's enumeration principle).
# @noRd
.enumerate_loops <- function(adj, min_length, max_length) {
  .enumerate_loops_budgeted(adj, min_length, max_length,
                            .Machine$integer.max)$cycles
}

# Budgeted variant: stops once `budget` distinct loops have been recorded,
# returning them together with a truncation flag (censoring guard for
# Monte-Carlo use on random graphs, where loop counts are exponential).
# @noRd
.enumerate_loops_budgeted <- function(adj, min_length, max_length, budget) {
  keys <- new.env(parent = emptyenv())
  out <- list()
  stopped <- FALSE
  count <- 0L
  for (start in names(adj)) {
    if (stopped) break
    # depth-first search rooted at `start`; `path` includes the root
    dfs <- function(v, path) {
      if (stopped) return()
      for (nb in adj[[v]]) {
        if (stopped) return()
        if (identical(nb, start)) {
          len <- length(path)
          if (len >= min_length && len <= max_length) {
            cyc <- .rotate_canonical(path)
            key <- paste(cyc, collapse = "->")
            if (!isTRUE(exists(key, envir = keys, inherits = FALSE))) {
              assign(key, TRUE, envir = keys)
              count <<- count + 1L
              out[[length(out) + 1L]] <<- cyc
              if (count >= budget) {
                stopped <<- TRUE
                return()
              }
            }
          }
        } else if (!nb %in% path && length(path) < max_length) {
          dfs(nb, c(path, nb))
        }
      }
    }
    dfs(start, start)
  }
  list(cycles = out, truncated = stopped)
}

# Rotate a cycle (no repeated final node) so its smallest node is first ------
# @noRd
.rotate_canonical <- function(cycle) {
  i <- which(cycle == min(cycle))
  c(cycle[i:length(cycle)], cycle[seq_len(i - 1L)])
}

# Zero-row data frame with the columns of cld_loops() ------------------------
# @noRd
.empty_loops_df <- function() {
  data.frame(loop = character(0), length = integer(0),
             polarity = character(0), sign_product = integer(0),
             nodes = I(list()), stringsAsFactors = FALSE)
}
