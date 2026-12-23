## tests/test-cug.R — CLDRana::cld_cug_test()

edg <- data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"),
  stringsAsFactors = FALSE
)
x <- CLDRana::import_cld(edg)

## structure and reproducibility ----------------------------------------------
r1 <- CLDRana::cld_cug_test(x, nsim = 200, seed = 1)
r2 <- CLDRana::cld_cug_test(x, nsim = 200, seed = 1)
stopifnot(identical(r1, r2))
stopifnot(identical(r1$measure, c("degree", "betweenness", "eigenvector")))
stopifnot(all(r1$p_value >= 0 & r1$p_value <= 1))
stopifnot(all(r1$null_sd >= 0))
stopifnot(is.logical(r1$significant))
stopifnot(all(r1$significant == (r1$p_value <= 0.05)))

## subset of measures ----------------------------------------------------------
r3 <- CLDRana::cld_cug_test(x, measures = "betweenness", nsim = 100, seed = 1)
stopifnot(identical(r3$measure, "betweenness"))

## statistic argument ----------------------------------------------------------
r4 <- CLDRana::cld_cug_test(x, statistic = "mean", nsim = 100, seed = 1)
stopifnot(identical(r4$measure, c("degree", "betweenness", "eigenvector")))

## a star is detected as structurally extreme for degree -----------------------
star <- CLDRana::import_cld(data.frame(
  from = rep("hub", 6),
  to = c("n1", "n2", "n3", "n4", "n5", "n6"),
  sign = rep("+", 6), stringsAsFactors = FALSE))
rs <- CLDRana::cld_cug_test(star, measures = "degree", nsim = 500, seed = 1)
stopifnot(rs$significant)

## errors ----------------------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}
expect_error(CLDRana::cld_cug_test("nope"), "must be a causal loop diagram")
expect_error(CLDRana::cld_cug_test(x, measures = "closeness"),
             "'arg' should be one of")
expect_error(CLDRana::cld_cug_test(x, nsim = 0), "`nsim` must be")
expect_error(CLDRana::cld_cug_test(x, alpha = 2), "`alpha` must be")
expect_error(CLDRana::cld_cug_test(x, seed = c(1, 2)), "`seed` must be")

cat("test-cug.R: all tests passed\n")
