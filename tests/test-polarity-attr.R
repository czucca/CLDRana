## tests/test-polarity-attr.R — case-insensitive and explicit attribute names
library(CLDRana)
skip_ig <- !requireNamespace("igraph", quietly = TRUE)
skip_net <- !requireNamespace("network", quietly = TRUE)
if (skip_ig || skip_net) {
  cat("test-polarity-attr.R: SKIPPED (igraph/network missing)\n")
} else {
  ## igraph object with capitalised attribute name, as in real data ----------
  g <- igraph::make_graph(c("A", "B", "B", "C"), directed = TRUE)
  igraph::E(g)$Sign <- c("+", "-")  # capital S: her Construction-NL case
  xg <- import_cld(g)
  stopifnot(inherits(xg, "cldrana"))
  stopifnot(identical(xg$edges$sign, c(1L, -1L)))

  ## explicit override wins ---------------------------------------------------
  g2 <- g
  igraph::E(g2)$teken <- c("-", "+")  # another custom name
  x2 <- import_cld(g2, polarity_attr = "teken")
  stopifnot(identical(x2$edges$sign, c(-1L, 1L)))
  x2b <- import_cld(g2, polarity_attr = "SIGN")  # override + case handled
  stopifnot(identical(x2b$edges$sign, c(1L, -1L)))

  ## network object with capitalised name --------------------------------------
  net <- network::network(matrix(c(1, 2, 2, 3), ncol = 2, byrow = TRUE),
                          matrix.type = "edgelist", directed = TRUE)
  network::network.vertex.names(net) <- c("A", "B", "C")
  network::set.edge.attribute(net, "Sign", c("+", "-"))
  xn <- import_cld(net)
  stopifnot(identical(xn$edges$sign, c(1L, -1L)))
  xn2 <- import_cld(net, polarity_attr = "Sign")
  stopifnot(identical(xn2$edges$sign, c(1L, -1L)))

  ## errors: missing override attribute; unknown names listed in message ------
  expect_error <- function(expr, pattern) {
    res <- tryCatch(expr, error = function(e) e)
    stopifnot(inherits(res, "error"))
    stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
  }
  expect_error(import_cld(g, polarity_attr = "polarity"),
               "edge attribute 'polarity' not found")
  expect_error(import_cld(g, polarity_attr = "polarity"),
               "available: Sign")
  g3 <- igraph::make_graph(c("A", "B"), directed = TRUE)  # no attrs at all
  expect_error(import_cld(g3),
               "neither a 'sign' nor a 'weight' edge attribute")

  cat("test-polarity-attr.R: all tests passed\n")
}
