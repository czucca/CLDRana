## tests/test-import-network.R — import from network objects (optional dep)
skip <- !requireNamespace("network", quietly = TRUE)
if (skip) {
  cat("test-import-network.R: SKIPPED (network not installed)\n")
} else {
  net_add <- function(sign_attr, attr_name = "sign", directed = TRUE) {
    net <- network::network(matrix(c(1, 2, 2, 3), ncol = 2, byrow = TRUE),
                            matrix.type = "edgelist", directed = directed)
    network::network.vertex.names(net) <- c("A", "B", "C")
    if (!is.null(sign_attr)) {
      network::set.edge.attribute(net, attr_name, sign_attr)
    }
    net
  }

  ## sign attribute ------------------------------------------------------------
  x <- CLDRana::import_cld(net_add(c("+", "-")))
  stopifnot(inherits(x, "cldrana"))
  stopifnot(identical(x$nodes, c("A", "B", "C")))
  stopifnot(identical(x$edges$from, c("A", "B")))
  stopifnot(identical(x$edges$to, c("B", "C")))
  stopifnot(identical(x$edges$sign, c(1L, -1L)))

  ## weight attribute (auto falls back to it when sign is absent) ---------------
  xw <- CLDRana::import_cld(net_add(c("+", "-"), attr_name = "weight"))
  stopifnot(identical(xw$edges$sign, c(1L, -1L)))
  xw2 <- CLDRana::import_cld(net_add(c("+", "-"), attr_name = "weight"),
                    polarity = "weight")
  stopifnot(identical(xw2$edges$sign, c(1L, -1L)))

  ## sign and weight co-exist, agreeing: no warning, sign used ------------------
  net_both <- net_add(c("+", "-"))
  network::set.edge.attribute(net_both, "weight", c("+", "-"))
  warn <- NULL
  res <- withCallingHandlers(
    CLDRana::import_cld(net_both),
    warning = function(w) { warn <<- conditionMessage(w); invokeRestart("muffleWarning") })
  stopifnot(is.null(warn))
  stopifnot(identical(res$edges$sign, c(1L, -1L)))

  ## sign and weight co-exist, disagreeing: warning, sign wins ------------------
  net_conf <- net_add(c("+", "-"))
  network::set.edge.attribute(net_conf, "weight", c("-", "+"))
  warn <- NULL
  res <- withCallingHandlers(
    CLDRana::import_cld(net_conf),
    warning = function(w) { warn <<- conditionMessage(w); invokeRestart("muffleWarning") })
  stopifnot(!is.null(warn), grepl("disagree", warn))
  stopifnot(identical(res$edges$sign, c(1L, -1L)))

  ## polarity = "weight" forces the weight attribute ----------------------------
  res <- CLDRana::import_cld(net_conf, polarity = "weight")
  stopifnot(identical(res$edges$sign, c(-1L, 1L)))

  ## numeric polarity values are accepted ---------------------------------------
  xnum <- CLDRana::import_cld(net_add(c(1, -1)))
  stopifnot(identical(xnum$edges$sign, c(1L, -1L)))

  ## errors ---------------------------------------------------------------------
  expect_error <- function(expr, pattern) {
    res <- tryCatch(expr, error = function(e) e)
    stopifnot(inherits(res, "error"))
    stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
  }
  expect_error(CLDRana::import_cld(net_add(NULL)),
               "neither a 'sign' nor a 'weight'")
  expect_error(CLDRana::import_cld(net_add(NULL), polarity = "sign"),
               "no 'sign' edge attribute")
  expect_error(CLDRana::import_cld(net_add(c("+", "?"))), "invalid polarity value")
  expect_error(
    CLDRana::import_cld(net_add(c("+", "-"), directed = FALSE)),
    "undirected network"
  )
  expect_error(CLDRana::import_cld("not a network"), "no applicable method")

  cat("test-import-network.R: all tests passed\n")
}
