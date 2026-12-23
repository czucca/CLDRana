#' Plot a causal loop diagram
#'
#' `cld_plot()` draws the whole diagram: variables as labelled nodes, causal
#' links as curved arrows labelled with their polarity (+ / -). Layouts:
#' force-directed ("spring", via igraph through ggraph), "circular" (all
#' nodes evenly spaced on a circle), or fully user-supplied `coords`. For
#' the loop-centric view in which feedback loops are drawn as circles, see
#' [cld_plot_loops()].
#'
#' Requires the optional packages 'ggplot2' and 'ggraph' (ggraph works
#' directly on igraph objects; no tidygraph is used).
#'
#' @param x A causal loop diagram of class `cldrana` (or `fcldrana`).
#' @param layout `"spring"` (default) or `"circular"`.
#' @param coords Optional n x 2 matrix of node positions overriding `layout`.
#' @param edge_labels Logical; draw + / - polarity labels on the links.
#' @param curvature Edge curvature passed to ggraph's arc geom. Default
#'   `0.35`.
#' @param node_size Base node label size. Default `4`.
#' @param label_width Characters per line for wrapped node labels. Default
#'   `12`.
#' @param seed Optional integer seed (reproducibility of the spring layout).
#'
#' @return A ggplot object, drawn immediately when called interactively
#'   (class `"ggraph"` `"ggplot"`; also returned invisibly for further
#'   modification with `+`).
#'
#' @seealso [cld_plot_loops()] for the loop-centric circular view.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' \dontrun{
#' CLDRana::cld_plot(CLDRana::import_cld(edg))
#' }
#' @export
cld_plot <- function(x, layout = c("spring", "circular"), coords = NULL,
                     edge_labels = TRUE, curvature = 0.35, node_size = 4,
                     label_width = 12, seed = NULL) {
  .check_cld(x)
  .cld_plot_packages()
  layout <- match.arg(layout)
  n <- length(x$nodes)
  edg <- x$edges

  nodes_df <- data.frame(
    name = .wrap_labels(x$nodes, label_width),
    stringsAsFactors = FALSE
  )
  edges_df <- data.frame(
    from = edg$from,
    to = edg$to,
    polarity = ifelse(edg$sign > 0, "positive", "negative"),
    edge_colour = ifelse(edg$sign > 0, "grey35", "#c0392b"),
    label = ifelse(edg$sign > 0, "+", "-"),
    stringsAsFactors = FALSE
  )
  g <- igraph::graph_from_data_frame(edges_df,
                                     directed = TRUE, vertices = nodes_df)

  if (!is.null(coords)) {
    if (!is.numeric(coords) || !is.matrix(coords) || nrow(coords) != n ||
        ncol(coords) != 2L || anyNA(coords)) {
      stop("`coords` must be a numeric n x 2 matrix of node positions",
           call. = FALSE)
    }
    lay <- ggraph::ggraph(g, layout = "manual", x = coords[, 1],
                          y = coords[, 2])
  } else if (layout == "spring") {
    if (!is.null(seed)) {
      if (!is.numeric(seed) || length(seed) != 1L) {
        stop("`seed` must be NULL or a single number", call. = FALSE)
      }
      set.seed(seed)
    }
    lay <- ggraph::ggraph(g, layout = "fr")
  } else {
    ang <- seq(0, 2 * pi, length.out = n + 1L)[seq_len(n)]
    lay <- ggraph::ggraph(g, layout = "manual", x = cos(ang),
                          y = sin(ang))
  }

  p <- lay +
    ggraph::geom_edge_arc(
      ggplot2::aes(colour = .data$edge_colour, label = .data$label),
      strength = curvature,
      angle_calc = "along",
      label_dodge = ggplot2::unit(2, "mm"),
      label_size = 3,
      arrow = ggplot2::arrow(angle = 25, length = ggplot2::unit(2.5, "mm"),
                             type = "closed"),
      end_cap = ggraph::circle(3.5, "mm")
    ) +
    ggplot2::scale_colour_identity(guide = "none") +
    ggraph::geom_node_label(
      ggplot2::aes(label = .data$name),
      fill = "#4a7ba6", colour = "white", size = node_size * 0.7,
      label.r = ggplot2::unit(0.2, "lines")
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(legend.position = "bottom",
                   plot.title = ggplot2::element_text(hjust = 0.5))
  print(p)   # draw immediately in interactive sessions
  invisible(p)
}

#' Plot feedback loops as circles
#'
#' `cld_plot_loops()` draws the loop-centric view of a CLD in the style of
#' circular loop visualizations: every selected feedback loop is laid out as
#' a **circle** (its variables evenly spaced on the ring, connected by
#' curved, polarity-labelled arrows), loop rings are dashed and coloured by
#' polarity (blue = reinforcing, orange = balancing), and variables not in
#' any selected loop are faded onto an outer ring (optional).
#'
#' Variables shared by several loops appear once, at the average of their
#' ring positions. Requires the optional packages 'ggplot2' and 'ggraph'.
#'
#' @param x A causal loop diagram of class `cldrana` (or `fcldrana`).
#' @param loops Character vector of loop identifiers (`loop_1`, ...), as
#'   returned by [cld_loops()], or integer row indices. Default `NULL` =
#'   all loops.
#' @param include_rest Logical; draw variables outside the selected loops on
#'   a faded outer ring. Default `TRUE`.
#' @param radius Radius of each loop circle. Default `0.45`.
#' @param curvature Edge curvature for ggraph's arc geom. Default `0.45`.
#' @param node_size Base node label size. Default `4`.
#' @param label_width Characters per line for wrapped node labels. Default
#'   `12`.
#'
#' @return A ggplot object, drawn immediately when called interactively
#'   (class `"ggraph"` `"ggplot"`; also returned invisibly for further
#'   modification with `+`).
#'
#' @seealso [cld_plot()] for the whole-diagram view, [cld_loops()] for the
#'   loop table.
#'
#' @examples
#' edg <- data.frame(
#'   from = c("Population", "Births", "Population", "Deaths"),
#'   to = c("Births", "Population", "Deaths", "Population"),
#'   sign = c("+", "+", "+", "-")
#' )
#' \dontrun{
#' CLDRana::cld_plot_loops(CLDRana::import_cld(edg))
#' }
#' @export
cld_plot_loops <- function(x, loops = NULL, include_rest = TRUE,
                           radius = 0.45, curvature = 0.45, node_size = 4,
                           label_width = 12) {
  .check_cld(x)
  .cld_plot_packages()
  loops_df <- cld_loops(x)
  if (nrow(loops_df) == 0L) {
    stop("the diagram has no loops to plot", call. = FALSE)
  }
  if (is.null(loops)) {
    sel <- loops_df
  } else {
    if (is.numeric(loops)) {
      if (any(loops < 1) || any(loops > nrow(loops_df)) ||
          any(loops != floor(loops))) {
        stop("`loops` row indices out of range", call. = FALSE)
      }
      sel <- loops_df[as.integer(loops), , drop = FALSE]
    } else {
      if (!all(loops %in% loops_df$loop)) {
        stop("unknown loop identifier(s): ",
             paste(setdiff(loops, loops_df$loop), collapse = ", "),
             call. = FALSE)
      }
      sel <- loops_df[match(loops, loops_df$loop), , drop = FALSE]
    }
  }
  if (nrow(sel) > 8L) {
    warning("plotting ", nrow(sel), " loops; overlapping circles are ",
            "likely - consider selecting a subset", call. = FALSE)
  }

  n <- length(x$nodes)
  pos <- matrix(NA_real_, n, 2L, dimnames = list(x$nodes, c("x", "y")))
  K <- nrow(sel)
  if (K == 1L) {
    centers <- matrix(c(0, 0), 1L, 2L)
  } else if (K == 2L) {
    centers <- matrix(c(-1.1, 0, 1.1, 0), 2L, 2L, byrow = TRUE)
  } else {
    ang_c <- seq(-pi / 2, 2 * pi - pi / 2, length.out = K + 1L)[seq_len(K)]
    centers <- cbind(cos(ang_c), sin(ang_c)) * 1.4
  }
  for (k in seq_len(K)) {
    ln <- sel$nodes[[k]]
    L <- length(ln)
    ang <- -pi / 2 + 2 * pi * seq_len(L) / L
    pts <- cbind(centers[k, 1] + radius * cos(ang),
                 centers[k, 2] + radius * sin(ang))
    rownames(pts) <- ln
    for (v in ln) {
      if (is.na(pos[v, 1])) {
        pos[v, ] <- pts[v, ]
      } else {
        pos[v, ] <- colMeans(rbind(pos[v, ], pts[v, ]))
      }
    }
  }
  rest <- x$nodes[is.na(pos[, 1])]
  if (include_rest && length(rest) > 0L) {
    ang_r <- seq(0, 2 * pi,
                 length.out = length(rest) + 1L)[seq_len(length(rest))]
    pos[rest, ] <- cbind(cos(ang_r), sin(ang_r)) * 2.3
  }
  present <- x$nodes[!is.na(pos[, 1])]

  nodes_df <- data.frame(
    name = .wrap_labels(present, label_width),
    in_loop = present %in% unlist(sel$nodes),
    stringsAsFactors = FALSE
  )
  edg <- x$edges
  edges_df <- data.frame(
    from = edg$from,
    to = edg$to,
    polarity = ifelse(edg$sign > 0, "positive", "negative"),
    edge_colour = ifelse(edg$sign > 0, "grey35", "#c0392b"),
    label = ifelse(edg$sign > 0, "+", "-"),
    stringsAsFactors = FALSE
  )
  keep <- edg$from %in% present & edg$to %in% present
  edges_df <- edges_df[keep, , drop = FALSE]
  g <- igraph::graph_from_data_frame(edges_df,
                                     directed = TRUE, vertices = nodes_df)

  loop_cols <- c(reinforcing = "#2c7fb8", balancing = "#d95f02")
  p <- ggraph::ggraph(g, layout = "manual", x = pos[present, 1],
                      y = pos[present, 2])
  # dashed loop rings coloured by polarity
  tt <- seq(0, 2 * pi, length.out = 200)
  for (k in seq_len(K)) {
    ln <- sel$nodes[[k]]
    cc <- colMeans(pos[ln, , drop = FALSE])
    ring_r <- mean(sqrt(rowSums((pos[ln, , drop = FALSE] -
                                   matrix(cc, length(ln), 2,
                                          byrow = TRUE))^2)))
    pol <- if (sel$polarity[k] == "reinforcing") "reinforcing" else "balancing"
    p <- p + ggplot2::annotate(
      "path",
      x = cc[1] + ring_r * cos(tt),
      y = cc[2] + ring_r * sin(tt),
      colour = unname(loop_cols[pol]), linetype = "dashed", linewidth = 0.7
    )
  }
  p <- p +
    ggraph::geom_edge_arc(
      ggplot2::aes(colour = .data$edge_colour, label = .data$label),
      strength = curvature,
      angle_calc = "along",
      label_dodge = ggplot2::unit(2, "mm"),
      label_size = 3,
      arrow = ggplot2::arrow(angle = 25, length = ggplot2::unit(2.5, "mm"),
                             type = "closed"),
      end_cap = ggraph::circle(3.5, "mm")
    ) +
    ggplot2::scale_colour_identity(guide = "none") +
    ggraph::geom_node_label(
      ggplot2::aes(label = .data$name),
      fill = ifelse(nodes_df$in_loop, "#4a7ba6", "grey82"),
      colour = ifelse(nodes_df$in_loop, "white", "grey25"),
      label.padding = ggplot2::unit(0.3, "lines"),
      label.r = ggplot2::unit(0.2, "lines"),
      show.legend = FALSE
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::labs(
      caption = paste("dashed ring: reinforcing loop (",
                      loop_cols[["reinforcing"]],
                      ") / balancing loop (", loop_cols[["balancing"]],
                      ")", sep = "")
    ) +
    ggplot2::coord_equal()
  print(p)   # draw immediately in interactive sessions
  invisible(p)
}

utils::globalVariables(c(".data"))  # rlang pronoun used in ggplot2 aes()

# Ensure the optional visualization packages are available -------------------
# @noRd
.cld_plot_packages <- function() {
  ok <- vapply(c("ggplot2", "ggraph"), function(p) {
    requireNamespace(p, quietly = TRUE)
  }, logical(1))
  if (!all(ok)) {
    stop("visualization requires the optional packages 'ggplot2' and ",
         "'ggraph' (install with install.packages(c(\"ggplot2\", ",
         "\"ggraph\")))", call. = FALSE)
  }
}

# Wrap long labels over several lines ----------------------------------------
# @noRd
.wrap_labels <- function(labels, width = 12) {
  vapply(labels, function(s) {
    paste(strwrap(s, width = width), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}
