## tests/test-centrality.R — CLDRana::cld_centrality() with hand-verified values

## worked example from docs/loop-participation.pdf ---------------------------
edg <- data.frame(
  from = c("A", "B", "A", "C", "B", "C", "D", "A", "E",
           "G", "G", "G", "H", "K"),
  to = c("B", "A", "C", "A", "C", "B", "A", "E", "D",
         "H", "I", "J", "K", "L"),
  sign = c("+", "+", "+", "+", "+", "-", "-", "+", "+",
           "+", "+", "+", "+", "+"),
  stringsAsFactors = FALSE
)
c <- CLDRana::cld_centrality(CLDRana::import_cld(edg))

## degrees (hand-verified) ----------------------------------------------------
deg <- setNames(c$in_degree + c$out_degree, c$node)
stopifnot(identical(unname(deg[c("A", "B", "C", "D", "E", "G", "H", "K",
                                  "L")]),
                    c(6L, 4L, 4L, 2L, 2L, 3L, 2L, 2L, 1L)))
stopifnot(identical(c$in_degree[c$node == "G"], 0L))
stopifnot(identical(c$out_degree[c$node == "L"], 0L))

## betweenness (verified against igraph in a separate check below) -----------
bet <- setNames(round(c$betweenness, 6), c$node)
stopifnot(identical(unname(bet[c("A", "B", "C", "D", "E", "G", "H", "K",
                                 "L")]),
                    c(9, 0, 0, 3, 3, 0, 2, 2, 0)))

## cross-check against igraph when available ---------------------------------
if (requireNamespace("igraph", quietly = TRUE)) {
  g <- igraph::make_graph(c(t(edg[, 1:2])), directed = TRUE)
  ig <- igraph::betweenness(g, directed = TRUE)
  names(ig) <- igraph::V(g)$name
  stopifnot(max(abs(bet[names(ig)] - round(ig, 6))) < 1e-6)
}

## eigenvector: all-positive triangle gives equal centralities ----------------
tri <- CLDRana::import_cld(data.frame(from = c("A", "B", "C"),
                             to = c("B", "C", "A"),
                             sign = c("+", "+", "+"),
                             stringsAsFactors = FALSE))
ct <- CLDRana::cld_centrality(tri)
stopifnot(all(abs(ct$eigenvector - 1) < 1e-8))

## sign-aware fallback: single balancing loop -> warning, |A| used ------------
bal <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "A"),
                             sign = c("-", "+"), stringsAsFactors = FALSE))
warn <- NULL
cb <- withCallingHandlers(
  CLDRana::cld_centrality(bal),
  warning = function(w) {
    warn <<- conditionMessage(w); invokeRestart("muffleWarning")
  })
stopifnot(!is.null(warn), grepl("did not converge", warn))
stopifnot(all(abs(cb$eigenvector - 1) < 1e-8))  # symmetric magnitudes

## reinforcing loop does NOT trigger the fallback ------------------------------
reinf <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "A"),
                               sign = c("+", "+"), stringsAsFactors = FALSE))
warn2 <- NULL
cr <- withCallingHandlers(
  CLDRana::cld_centrality(reinf),
  warning = function(w) {
    warn2 <<- conditionMessage(w); invokeRestart("muffleWarning")
  })
stopifnot(is.null(warn2))

## errors ---------------------------------------------------------------------
res <- tryCatch(CLDRana::cld_centrality("nope"), error = function(e) e)
stopifnot(inherits(res, "error"))

cat("test-centrality.R: all tests passed\n")
