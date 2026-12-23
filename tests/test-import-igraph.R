## tests/test-import-igraph.R — import from igraph objects (igraph optional)
skip <- !requireNamespace("igraph", quietly = TRUE)
if (skip) {
  cat("test-import-igraph.R: SKIPPED (igraph not installed)\n")
} else {
  g_add <- function(sign_attr, attr_name = "sign", directed = TRUE,
                    names = c("A", "B", "C")) {
    g <- igraph::make_graph(c("A", "B", "B", "C"), directed = directed)
    if (!is.null(names)) igraph::V(g)$name <- names
    if (!is.null(sign_attr)) igraph::edge_attr(g, attr_name) <- sign_attr
    g
  }

  ## sign attribute ------------------------------------------------------------
  x <- CLDRana::import_cld(g_add(c("+", "-")))
  stopifnot(inherits(x, "cldrana"))
  stopifnot(identical(x$nodes, c("A", "B", "C")))
  stopifnot(identical(x$edges$from, c("A", "B")))
  stopifnot(identical(x$edges$to, c("B", "C")))
  stopifnot(identical(x$edges$sign, c(1L, -1L)))

  ## weight attribute (auto falls back to it when sign is absent) ---------------
  xw <- CLDRana::import_cld(g_add(c("+", "-"), attr_name = "weight"))
  stopifnot(identical(xw$edges$sign, c(1L, -1L)))
  xw2 <- CLDRana::import_cld(g_add(c("+", "-"), attr_name = "weight"),
                    polarity = "weight")
  stopifnot(identical(xw2$edges$sign, c(1L, -1L)))

  ## sign and weight co-exist, agreeing: no warning, sign used ------------------
  g_both <- g_add(c("+", "-"))
  igraph::edge_attr(g_both, "weight") <- c("+", "-")
  res <- withCallingHandlers(
    CLDRana::import_cld(g_both),
    warning = function(w) { warn <<- conditionMessage(w); invokeRestart("muffleWarning") })
  warn <- NULL
  stopifnot(is.null(warn))
  stopifnot(identical(res$edges$sign, c(1L, -1L)))

  ## sign and weight co-exist, disagreeing: warning, sign wins ------------------
  g_conf <- g_add(c("+", "-"))
  igraph::edge_attr(g_conf, "weight") <- c("-", "+")
  res <- withCallingHandlers(
    CLDRana::import_cld(g_conf),
    warning = function(w) { warn <<- conditionMessage(w); invokeRestart("muffleWarning") })
  stopifnot(!is.null(warn), grepl("disagree", warn))
  stopifnot(identical(res$edges$sign, c(1L, -1L)))

  ## polarity = "weight" forces the weight attribute ----------------------------
  res <- CLDRana::import_cld(g_conf, polarity = "weight")
  stopifnot(identical(res$edges$sign, c(-1L, 1L)))

  ## numeric polarity values are accepted ---------------------------------------
  xnum <- CLDRana::import_cld(g_add(c(1, -1)))
  stopifnot(identical(xnum$edges$sign, c(1L, -1L)))

  ## unnamed vertices get index-based names -------------------------------------
  g0 <- igraph::make_graph(c(1, 2, 2, 3), directed = TRUE)
  igraph::edge_attr(g0, "sign") <- c("+", "-")
  x0 <- CLDRana::import_cld(g0)
  stopifnot(identical(x0$nodes, c("1", "2", "3")))

  ## errors ---------------------------------------------------------------------
  expect_error <- function(expr, pattern) {
    res <- tryCatch(expr, error = function(e) e)
    stopifnot(inherits(res, "error"))
    stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
  }
  expect_error(CLDRana::import_cld(g_add(NULL)), "neither a 'sign' nor a 'weight'")
  expect_error(CLDRana::import_cld(g_add(NULL), polarity = "sign"),
               "no 'sign' edge attribute")
  expect_error(CLDRana::import_cld(g_add(NULL, attr_name = "weight"),
                          polarity = "sign"),
               "no 'sign' edge attribute")
  expect_error(CLDRana::import_cld(g_add(c("+", "?"))), "invalid polarity value")
  expect_error(
    CLDRana::import_cld(g_add(c("+", "-"), directed = FALSE)),
    "undirected graph"
  )
  expect_error(CLDRana::import_cld("not an igraph"), "no applicable method")

  cat("test-import-igraph.R: all tests passed\n")
}
