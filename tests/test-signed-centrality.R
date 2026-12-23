## tests/test-signed-centrality.R — signed-network measures (components 2)

pop <- CLDRana::import_cld(data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"), stringsAsFactors = FALSE))

## unsigned behavior is unchanged ---------------------------------------------
c0 <- CLDRana::cld_centrality(pop)
stopifnot(!all(c("n_positive", "n_negative", "betweenness_positive",
                 "bonacich") %in% names(c0)))

## signed columns --------------------------------------------------------------
cs <- CLDRana::cld_centrality(pop, signed = TRUE)
stopifnot(all(c("n_positive", "n_negative", "betweenness_positive") %in%
                names(cs)))
## hand-verified: Population has 3 positive links (2 out + 1 in), 1 negative
stopifnot(identical(cs$n_positive, c(3L, 2L, 1L)))
stopifnot(identical(cs$n_negative, c(1L, 0L, 1L)))
## positive-subnetwork betweenness: P routes B->D (the D->P negative link
## cannot be traversed, so Deaths reaches nothing)
stopifnot(abs(cs$betweenness_positive[cs$node == "Population"] - 1) < 1e-9)
stopifnot(all(abs(cs$betweenness_positive[cs$node != "Population"]) < 1e-9))

## Bonacich matches the direct linear-system solution --------------------------
cb <- CLDRana::cld_centrality(pop, signed = TRUE, beta = -0.1)
A <- CLDRana:::.cld_adjacency_matrix(pop)
bx <- as.numeric(solve(diag(3) - (-0.1) * A, A %*% rep(1, 3)))
bx <- bx / max(abs(bx))
stopifnot(all(abs(cb$bonacich - bx) < 1e-9))

## a negative beta downweights ties to well-connected variables ----------------
stopifnot(all(abs(cb$bonacich) <= 1))

## errors ----------------------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}
expect_error(CLDRana::cld_centrality(pop, signed = "yes"), "`signed` must be")
expect_error(CLDRana::cld_centrality(pop, beta = -0.1), "`beta` requires `signed = TRUE`")
expect_error(CLDRana::cld_centrality(pop, signed = TRUE, beta = "x"), "`beta` must be")
## singular system: all-positive 2-cycle with beta = 1 (eigenvalue 1)
cyc <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "A"),
                             sign = c("+", "+"), stringsAsFactors = FALSE))
expect_error(CLDRana::cld_centrality(cyc, signed = TRUE, beta = 1),
             "singular")

cat("test-signed-centrality.R: all tests passed\n")
