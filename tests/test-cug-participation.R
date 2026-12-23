## tests/test-cug-participation.R — CLDRana::cld_cug_participation()

pop <- CLDRana::import_cld(data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"), stringsAsFactors = FALSE))

## structure and reproducibility ----------------------------------------------
r1 <- CLDRana::cld_cug_participation(pop, nsim = 200, seed = 1)
r2 <- CLDRana::cld_cug_participation(pop, nsim = 200, seed = 1)
stopifnot(identical(r1, r2))
stopifnot(nrow(r1) == 1L)
stopifnot(identical(names(r1),
                    c("statistic", "observed", "null_mean", "null_sd",
                      "p_value", "significant", "truncated_observed",
                      "null_truncated", "max_length", "max_loops")))
stopifnot(r1$p_value >= 0, r1$p_value <= 1)
stopifnot(is.logical(r1$significant), is.logical(r1$truncated_observed))
stopifnot(!r1$truncated_observed)
stopifnot(identical(r1$statistic, "max"))
stopifnot(identical(r1$max_length, 3L), identical(r1$max_loops, 10000L))

## observed statistic matches the direct participation computation -------------
p <- CLDRana::cld_loop_participation(pop, share = FALSE)
stopifnot(identical(r1$observed, as.numeric(max(p$n_loops))))

## share statistic: busiest node share of all loops ----------------------------
rs <- CLDRana::cld_cug_participation(pop, statistic = "share", nsim = 200, seed = 1)
stopifnot(identical(rs$statistic, "share"))
stopifnot(abs(rs$observed - max(p$n_loops) / 2) < 1e-12)  # 2 loops total

## bounds are honoured ----------------------------------------------------------
r2l <- CLDRana::cld_cug_participation(pop, min_length = 2, nsim = 100, seed = 1)
stopifnot(identical(r2l$observed, 2))  # only 2-loops: max participation 2? P sits in both 2-loops -> 2? P in P-B and P-D loops = 2
r2m <- CLDRana::cld_cug_participation(pop, max_loops = 1, nsim = 50, seed = 1)
stopifnot(r2m$truncated_observed)

## acyclic diagram: observed 0, test still well-defined -------------------------
acyclic <- CLDRana::import_cld(data.frame(from = c("A", "A", "B"),
                                 to = c("B", "C", "C"),
                                 sign = c("+", "+", "+"),
                                 stringsAsFactors = FALSE))
ra <- CLDRana::cld_cug_participation(acyclic, nsim = 100, seed = 1)
stopifnot(identical(ra$observed, 0))
stopifnot(is.finite(ra$p_value))

## errors -----------------------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}
expect_error(CLDRana::cld_cug_participation("nope"), "must be a causal loop diagram")
expect_error(CLDRana::cld_cug_participation(pop, max_length = 0), "`max_length` must be")
## min_length beyond the node count simply admits no loops (no error)
rbig <- CLDRana::cld_cug_participation(pop, min_length = 5, nsim = 50, seed = 1)
stopifnot(identical(rbig$observed, 0))
expect_error(CLDRana::cld_cug_participation(pop, max_loops = 0), "`max_loops` must be")
expect_error(CLDRana::cld_cug_participation(pop, statistic = "mean"),
             "'arg' should be one of")
expect_error(CLDRana::cld_cug_participation(pop, nsim = 0), "`nsim` must be")
expect_error(CLDRana::cld_cug_participation(pop, alpha = 2), "`alpha` must be")
expect_error(CLDRana::cld_cug_participation(pop, seed = c(1, 2)), "`seed` must be")

cat("test-cug-participation.R: all tests passed\n")
