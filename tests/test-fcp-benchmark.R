## tests/test-fcp-benchmark.R — CLDRana::cld_fcp_benchmark() and Edmonds-Karp max-flow

## max-flow correctness: diamond gives 2 edge-disjoint paths ------------------
G <- matrix(0, 4, 4)
G[1, 2] <- 1; G[1, 3] <- 1; G[2, 4] <- 1; G[3, 4] <- 1
stopifnot(identical(CLDRana:::.maxflow_unit(G, 1, 4), 2L))
## chain: bottleneck 1
Gc <- matrix(0, 3, 3)
Gc[1, 2] <- 1; Gc[2, 3] <- 1
stopifnot(identical(CLDRana:::.maxflow_unit(Gc, 1, 3), 1L))
## no path: 0
stopifnot(identical(CLDRana:::.maxflow_unit(Gc, 3, 1), 0L))

## benchmark structure and reproducibility ------------------------------------
b <- CLDRana::cld_fcp_benchmark(n = 30, avg_degree = 3, min_community = 4, mu = 0.2,
                       seed = 1)
stopifnot(identical(names(b), c("diagram", "communities")))
stopifnot(inherits(b$diagram, "fcldrana"), inherits(b$diagram, "cldrana"))
stopifnot(identical(b$diagram$nodes, as.character(1:30)))
stopifnot(length(b$communities) == 30L, all(b$communities >= 1))
## weights: positive on links, zero elsewhere
W <- b$diagram$weights
edg <- b$diagram$edges
stopifnot(all(W[cbind(match(edg$from, b$diagram$nodes),
                      match(edg$to, b$diagram$nodes))] > 0))
stopifnot(all(W[W > 0] >= 1))  # maxflow >= 1 on every link
stopifnot(all(W[W > 0] <= 30))
## flows are positive quantities: no negative weights
stopifnot(all(W >= 0))
## the imported links carry positive polarity (flows)
stopifnot(all(edg$sign == 1L))
## the diagram is directly consumable by cld_fcp
f <- CLDRana::cld_fuzzy(b$diagram, seed = 1)
res <- suppressWarnings(CLDRana::cld_fcp(f, alpha_range = c(0, 0.5, 1), runs = 2,
                                seed = 1))
stopifnot(nrow(res$communities) == 30L)

## reproducibility --------------------------------------------------------------
b2 <- CLDRana::cld_fcp_benchmark(n = 30, avg_degree = 3, min_community = 4, mu = 0.2,
                        seed = 1)
stopifnot(identical(b$diagram$edges, b2$diagram$edges))
stopifnot(identical(b$diagram$weights, b2$diagram$weights))
stopifnot(identical(b$communities, b2$communities))

## mixing parameter behaves in the right direction ------------------------------
## mu = 0: all out-links stay inside the community
b0 <- CLDRana::cld_fcp_benchmark(n = 30, avg_degree = 3, min_community = 4, mu = 0,
                        seed = 1)
e0 <- b0$diagram$edges
intra <- sum(b0$communities[match(e0$from, 1:30)] ==
               b0$communities[match(e0$to, 1:30)])
stopifnot(intra == nrow(e0))

## errors ----------------------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}
expect_error(CLDRana::cld_fcp_benchmark(n = 1), "`n` must be")
expect_error(CLDRana::cld_fcp_benchmark(tau1 = 1), "`tau1` and `tau2` must be")
expect_error(CLDRana::cld_fcp_benchmark(mu = 2), "`mu` must be")
expect_error(CLDRana::cld_fcp_benchmark(min_community = 100), "`min_community` must be")
expect_error(CLDRana::cld_fcp_benchmark(seed = c(1, 2)), "`seed` must be")

cat("test-fcp-benchmark.R: all tests passed\n")
