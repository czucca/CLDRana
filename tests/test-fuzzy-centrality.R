## tests/test-fuzzy-centrality.R — CLDRana::cld_fuzzy_centrality() with crafted weights

## helper: attach hand-made weights to a diagram ------------------------------
fcld <- function(x, W) {
  x$weights <- W
  x$fuzzy <- list(damping = 0.85, walks = 40L, walk_length = 20L)
  class(x) <- c("fcldrana", "cldrana")
  x
}

## chain A -> B -> C: B routes the only A->C path ------------------------------
chain <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "C"),
                               sign = c("+", "+"),
                               stringsAsFactors = FALSE))
W1 <- matrix(0, 3, 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
W1["A", "B"] <- 0.8
W1["B", "C"] <- 0.2
c1 <- CLDRana::cld_fuzzy_centrality(fcld(chain, W1))

stopifnot(identical(c1$node, c("A", "B", "C")))
stopifnot(identical(c1$out_strength, c(0.8, 0.2, 0)))
stopifnot(identical(c1$in_strength, c(0, 0.8, 0.2)))
stopifnot(identical(c1$total_strength, c(0.8, 1, 0.2)))
## weighted betweenness: A->C is routed through B only
stopifnot(abs(c1$betweenness[c1$node == "B"] - 1) < 1e-9)
stopifnot(abs(c1$betweenness[c1$node == "A"]) < 1e-9,
          abs(c1$betweenness[c1$node == "C"]) < 1e-9)
## eigenvector rescaled to max 1, non-negative on a positive-weight DAG
stopifnot(all(c1$eigenvector >= 0))
## an acyclic chain has a nilpotent weight matrix: eigenvector is degenerate
stopifnot(all(c1$eigenvector == 0))

## weighted 3-cycle: eigenvector is defined, max-normalized --------------------
triW <- CLDRana::import_cld(data.frame(from = c("A", "B", "C"),
                              to = c("B", "C", "A"),
                              sign = c("+", "+", "+"),
                              stringsAsFactors = FALSE))
Wt <- matrix(0, 3, 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
Wt["A", "B"] <- 0.8
Wt["B", "C"] <- 0.2
Wt["C", "A"] <- 0.9
ct <- CLDRana::cld_fuzzy_centrality(fcld(triW, Wt))
stopifnot(all(ct$eigenvector >= 0), max(ct$eigenvector) == 1)

## stronger direct link changes the routing ------------------------------------
## A->C (0.9) is now shorter than A->B->C: B loses all betweenness
chain2 <- CLDRana::import_cld(data.frame(from = c("A", "B", "A"),
                                to = c("B", "C", "C"),
                                sign = c("+", "+", "+"),
                                stringsAsFactors = FALSE))
W2 <- matrix(0, 3, 3, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
W2["A", "B"] <- 0.8
W2["B", "C"] <- 0.2
W2["A", "C"] <- 0.9
c2 <- CLDRana::cld_fuzzy_centrality(fcld(chain2, W2))
stopifnot(abs(c2$betweenness[c2$node == "B"]) < 1e-9)

## ... and a weak direct link does not ----------------------------------------
W3 <- W2
W3["A", "C"] <- 0.1
c3 <- CLDRana::cld_fuzzy_centrality(fcld(chain2, W3))
stopifnot(abs(c3$betweenness[c3$node == "B"] - 1) < 1e-9)

## sign-aware fallback on a single balancing loop ------------------------------
bal <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "A"),
                             sign = c("-", "+"), stringsAsFactors = FALSE))
Wb <- matrix(0, 2, 2, dimnames = list(c("A", "B"), c("A", "B")))
Wb["A", "B"] <- -1
Wb["B", "A"] <- 1
warn <- NULL
cb <- withCallingHandlers(
  CLDRana::cld_fuzzy_centrality(fcld(bal, Wb)),
  warning = function(w) {
    warn <<- conditionMessage(w); invokeRestart("muffleWarning")
  })
stopifnot(!is.null(warn), grepl("did not converge", warn))
stopifnot(all(abs(cb$eigenvector - 1) < 1e-8))

## errors ----------------------------------------------------------------------
res <- tryCatch(CLDRana::cld_fuzzy_centrality(cyc <- CLDRana::import_cld(data.frame(
  from = "A", to = "B", sign = "+", stringsAsFactors = FALSE))),
  error = function(e) e)
stopifnot(inherits(res, "error"))

cat("test-fuzzy-centrality.R: all tests passed\n")
