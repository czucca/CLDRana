#' Import a causal loop diagram into a CLDRana data object
#'
#' `import_cld()` imports a causal loop diagram (CLD) given in one of three
#' input formats into CLDRana's own data object:
#'
#' * a data frame in signed edge-list format (columns `from`, `to`, `sign`),
#' * an `igraph` object (polarity read from edge attributes, see `polarity`),
#' * a `network` object (polarity read from edge attributes, see `polarity`).
#'
#' The result is a validated object of class `cld` that all other CLDRana
#' functions accept. Validation rejects empty or `NA` node names, invalid
#' polarity values, duplicated causal links, and links that reference nodes
#' missing from `nodes` (when the latter is given explicitly).
#'
#' @param x The diagram to import: a data frame, an `igraph` object, or a
#'   `network` object.
#' @param polarity Character string selecting which edge attribute holds the
#'   causal polarity in `igraph`/`network` input:
#'
#'   * `"auto"` (default): use the `sign` attribute when present; otherwise
#'   the `weight` attribute. When both attributes exist and disagree after
#'   coercion to +/-1, a warning is issued and `sign` is used. Matching is
#'   case-insensitive, so an attribute named `Sign` is found automatically.
#'   * `"sign"`: always use the `sign` edge attribute.
#'   * `"weight"`: always use the `weight` edge attribute.
#'
#'   Values must be interpretable as a polarity: `+`, `-`, `+1`, `-1`, `1`
#'   or `-1`. Ignored for data-frame input, which reads the `sign` column.
#' @param polarity_attr Optional explicit name of the edge attribute holding
#'   the causal polarity (e.g. `"Sign"`); overrides `polarity` when supplied.
#' @param ... Further arguments passed to or from other methods (currently
#'   unused).
#'
#' @return An object of class `cldrana`: a list with components `nodes`
#'   (character vector of variable names) and `edges` (data frame with
#'   columns `from`, `to`, `sign`, where `sign` is an integer with value
#'   `1L` for positive and `-1L` for negative links).
#'
#' @seealso The class of the return value is `"cldrana"`.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' CLDRana::import_cld(edg)
#' @export
import_cld <- function(x, polarity = c("auto", "sign", "weight"),
                       polarity_attr = NULL, ...) {
  UseMethod("import_cld")
}

#' @rdname import_cld
#' @export
import_cld.data.frame <- function(x, polarity = c("auto", "sign", "weight"),
                                  polarity_attr = NULL, ...) {
  if (!is.data.frame(x)) {
    stop("`x` must be a data frame with columns 'from', 'to', 'sign'",
         call. = FALSE)
  }
  needed <- c("from", "to", "sign")
  missing_cols <- setdiff(needed, names(x))
  if (length(missing_cols) > 0L) {
    stop("`x` is missing required column(s): ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  .new_cld(nodes = NULL, from = x$from, to = x$to, sign = x$sign)
}

#' @rdname import_cld
#' @export
import_cld.igraph <- function(x, polarity = c("auto", "sign", "weight"),
                              polarity_attr = NULL, ...) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("importing igraph objects requires the 'igraph' package",
         call. = FALSE)
  }
  if (!inherits(x, "igraph")) {
    stop("`x` must be an igraph object", call. = FALSE)
  }
  if (!igraph::is_directed(x)) {
    stop("`x` is an undirected graph; CLDs are directed, so please supply ",
         "a directed graph", call. = FALSE)
  }
  polarity <- .select_polarity_igraph(x, match.arg(polarity), polarity_attr)
  el <- igraph::as_edgelist(x, names = TRUE)
  vnames <- igraph::vertex_attr(x, "name")
  if (is.null(vnames)) {
    vnames <- as.character(seq_len(igraph::vcount(x)))
  }
  .new_cld(nodes = as.character(vnames),
           from = as.character(el[, 1L]),
           to = as.character(el[, 2L]),
           sign = polarity)
}

#' @rdname import_cld
#' @export
import_cld.network <- function(x, polarity = c("auto", "sign", "weight"),
                               polarity_attr = NULL, ...) {
  if (!requireNamespace("network", quietly = TRUE)) {
    stop("importing network objects requires the 'network' package",
         call. = FALSE)
  }
  if (!inherits(x, "network")) {
    stop("`x` must be a network object", call. = FALSE)
  }
  if (!network::is.directed(x)) {
    stop("`x` is an undirected network; CLDs are directed, so please ",
         "supply a directed network", call. = FALSE)
  }
  polarity <- .select_polarity_network(x, match.arg(polarity), polarity_attr)
  el <- network::as.edgelist(x)
  vnames <- network::network.vertex.names(x)
  if (nrow(el) == 0L) {
    return(.new_cld(nodes = as.character(vnames), from = character(0),
                    to = character(0), sign = character(0)))
  }
  .new_cld(nodes = as.character(vnames),
           from = as.character(vnames[el[, 1L]]),
           to = as.character(vnames[el[, 2L]]),
           sign = polarity)
}

# Shared constructor and validation for all import_cld() methods ------------
# @noRd
.new_cld <- function(nodes, from, to, sign) {
  from <- as.character(from)
  to <- as.character(to)
  if (length(from) == 0L) {
    stop("the diagram must contain at least one causal link", call. = FALSE)
  }
  if (anyNA(from) || anyNA(to) ||
      any(!nzchar(from)) || any(!nzchar(to))) {
    stop("'from' and 'to' must be non-missing, non-empty node names",
         call. = FALSE)
  }

  sign <- .coerce_sign(sign)
  edges <- data.frame(from = from, to = to, sign = sign,
                      stringsAsFactors = FALSE)

  keys <- paste(from, "->", to, sep = "")
  if (anyDuplicated(keys)) {
    dup <- unique(keys[duplicated(keys)])
    stop("duplicated causal link(s): ", paste(dup, collapse = ", "),
         call. = FALSE)
  }

  if (is.null(nodes)) {
    nodes <- .node_order(from, to)
  } else {
    if (!is.character(nodes) || length(nodes) == 0L || anyNA(nodes) ||
        any(!nzchar(nodes))) {
      stop("`nodes` must be a character vector of non-empty names",
           call. = FALSE)
    }
    if (anyDuplicated(nodes)) {
      dup <- unique(nodes[duplicated(nodes)])
      stop("duplicated node name(s): ", paste(dup, collapse = ", "),
           call. = FALSE)
    }
    orphans <- setdiff(unique(c(from, to)), nodes)
    if (length(orphans) > 0L) {
      stop("link(s) reference node(s) missing from `nodes`: ",
           paste(orphans, collapse = ", "), call. = FALSE)
    }
  }

  structure(list(nodes = nodes, edges = edges), class = "cldrana")
}

# Coerce a polarity specification to integer +1L / -1L ----------------------
# Accepts "+", "-", "+1", "-1", 1 or -1 (per element). Returns NULL (rather
# than stopping) when values cannot be coerced; callers decide what that
# means for their input.
# @noRd
.coerce_sign <- function(sign) {
  s_chr <- as.character(sign)
  if (anyNA(s_chr) || any(!nzchar(s_chr))) {
    stop("polarity must be non-missing ('+', '-', '+1', '-1', 1 or -1)",
         call. = FALSE)
  }
  s_num <- suppressWarnings(as.numeric(s_chr))
  out <- rep(NA_integer_, length(s_chr))
  out[s_chr == "+"] <- 1L
  out[s_chr == "-"] <- -1L
  num_ok <- is.na(out) & !is.na(s_num) & s_num %in% c(1, -1)
  out[num_ok] <- as.integer(s_num[num_ok])
  if (anyNA(out)) {
    bad <- unique(s_chr[is.na(out)])
    stop("invalid polarity value(s): ", paste(bad, collapse = ", "),
         " (expected '+', '-', '+1', '-1', 1 or -1)", call. = FALSE)
  }
  out
}

# Node names in order of first appearance in the edge list ------------------
# @noRd
.node_order <- function(from, to) {
  seen <- character(0)
  for (v in c(from, to)) {
    if (!v %in% seen) seen <- c(seen, v)
  }
  seen
}

# Polarity selection for igraph input ---------------------------------------
# @noRd
.select_polarity_igraph <- function(g, polarity, polarity_attr = NULL) {
  names_all <- igraph::edge_attr_names(g)
  sign <- .attr_by_name(g, names_all, polarity_attr, "sign",
                        igraph::edge_attr)
  weight <- .attr_by_name(g, names_all, NULL, "weight", igraph::edge_attr)
  .pick_polarity(sign, weight, polarity, what = "igraph",
                 polarity_attr = polarity_attr, available = names_all)
}

# Polarity selection for network input --------------------------------------
# @noRd
.select_polarity_network <- function(net, polarity, polarity_attr = NULL) {
  names_all <- network::list.edge.attributes(net)
  sign <- .attr_by_name(net, names_all, polarity_attr, "sign",
                        network::get.edge.attribute)
  weight <- .attr_by_name(net, names_all, NULL, "weight",
                          network::get.edge.attribute)
  .pick_polarity(sign, weight, polarity, what = "network",
                 polarity_attr = polarity_attr, available = names_all)
}

# Fetch an edge attribute case-insensitively; polarity_attr overrides -------
# (the override itself is also matched case-insensitively when no exact
# attribute name exists)
# @noRd
.attr_by_name <- function(x, names_all, explicit, base, getter) {
  if (!is.null(explicit)) {
    if (explicit %in% names_all) {
      return(getter(x, explicit))
    }
    hit <- names_all[tolower(names_all) == tolower(explicit)]
    if (length(hit) > 0L) {
      return(getter(x, hit[1L]))
    }
    stop("edge attribute '", explicit, "' not found; available: ",
         paste(names_all, collapse = ", "), call. = FALSE)
  }
  hit <- names_all[tolower(names_all) == base]
  if (length(hit) > 0L) return(getter(x, hit[1L]))
  NULL
}

# Shared polarity selection: handles sign/weight co-existence ---------------
# @noRd
.pick_polarity <- function(sign, weight, polarity, what,
                           polarity_attr = NULL, available = character(0)) {
  if (polarity == "weight") {
    if (is.null(weight)) {
      stop(what, " object has no 'weight' edge attribute", call. = FALSE)
    }
    return(weight)
  }
  if (polarity == "sign") {
    if (is.null(sign)) {
      stop(what, " object has no 'sign' edge attribute", call. = FALSE)
    }
    return(sign)
  }
  # polarity == "auto": prefer 'sign', fall back to 'weight'
  if (is.null(sign)) {
    if (is.null(weight)) {
      msg <- paste(what, "object has neither a 'sign' nor a 'weight' edge",
                   "attribute holding the causal polarity")
      if (!is.null(polarity_attr) || length(available) > 0L) {
        msg <- paste0(msg, "; available edge attributes: ",
                      paste(available, collapse = ", "))
      }
      stop(msg, call. = FALSE)
    }
    return(weight)
  }
  if (!is.null(weight)) {
    w_int <- tryCatch(.coerce_sign(weight), error = function(e) NULL)
    s_int <- tryCatch(.coerce_sign(sign), error = function(e) NULL)
    if (!is.null(w_int) && !is.null(s_int) && !identical(w_int, s_int)) {
      warning("the 'sign' and 'weight' edge attributes disagree; ",
              "using 'sign'", call. = FALSE)
    }
  }
  sign
}
