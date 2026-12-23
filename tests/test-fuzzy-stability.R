## tests/test-fuzzy-stability.R — CLDRana::cld_fuzzy_stability()

cyc <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "A"),
                             sign = c("+", "+"), stringsAsFactors = FALSE))
f <- CLDRana::cld_fuzzy(cyc, seed = 1)

## stability on the 4-link population diagram ----------------------------------
pop <- CLDRana::import_cld(data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"), stringsAsFactors = FALSE))
st <- CLDRana::cld_fuzzy_stability(CLDRana::cld_fuzzy(pop, seed = 1), runs = 30, seed = 2)
stopifnot(identical(names(st),
                    c("edges", "median_cv", "median_pearson", "runs")))
stopifnot(nrow(st$edges) == 4L)
stopifnot(identical(names(st$edges),
                    c("from", "to", "mean", "sd", "cv")))
stopifnot(identical(st$runs, 30L))

## stable weights: median CV well below 10%, correlations near 1 ---------------
stopifnot(st$median_cv < 10)
stopifnot(st$median_pearson > 0.99)
## signed edges can have negative mean weight; CV uses the magnitude ---------
stopifnot(all(abs(st$edges$mean) > 0.9))
stopifnot(all(is.finite(st$edges$cv)), all(st$edges$cv < 10))
stopifnot(is.finite(st$median_cv), is.finite(st$median_pearson))

## reproducibility --------------------------------------------------------------
st2 <- CLDRana::cld_fuzzy_stability(CLDRana::cld_fuzzy(pop, seed = 1), runs = 30, seed = 2)
stopifnot(identical(st$edges, st2$edges))
stopifnot(identical(st$median_pearson, st2$median_pearson))

## runs argument is honoured ----------------------------------------------------
st1 <- CLDRana::cld_fuzzy_stability(f, runs = 1, seed = 3)
stopifnot(identical(st1$runs, 1L), is.na(st1$median_pearson) ||
            st1$median_pearson == 1)  # one run: no pairs

## errors -----------------------------------------------------------------------
res <- tryCatch(CLDRana::cld_fuzzy_stability(cyc), error = function(e) e)
stopifnot(inherits(res, "error"))
stopifnot(grepl("must be a fuzzified diagram", conditionMessage(res)))
res <- tryCatch(CLDRana::cld_fuzzy_stability(f, runs = 0), error = function(e) e)
stopifnot(inherits(res, "error"))

cat("test-fuzzy-stability.R: all tests passed\n")
