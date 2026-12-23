## tests/test-signed-cug-leverage.R — signed measures in CUG and leverage

pop <- CLDRana::import_cld(data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"), stringsAsFactors = FALSE))

## CUG with signed measures ----------------------------------------------------
r <- CLDRana::cld_cug_test(pop, measures = c("n_positive", "n_negative",
                                    "betweenness_positive"),
                  nsim = 200, seed = 1)
stopifnot(identical(r$measure, c("n_positive", "n_negative",
                                 "betweenness_positive")))
stopifnot(r$observed[r$measure == "n_positive"] == 3)
stopifnot(all(r$p_value >= 0 & r$p_value <= 1))
## sign composition of the null matches the observed diagram (3 of 4 positive)
r2 <- CLDRana::cld_cug_test(pop, measures = "n_positive", nsim = 200, seed = 1)
stopifnot(identical(r[r$measure == "n_positive", ],
                    r2[r2$measure == "n_positive", ]))

## bonacich requires beta -------------------------------------------------------
res <- tryCatch(CLDRana::cld_cug_test(pop, measures = "bonacich", nsim = 50),
                error = function(e) e)
stopifnot(inherits(res, "error"))
stopifnot(grepl("`beta` must be supplied", conditionMessage(res)))
rb <- CLDRana::cld_cug_test(pop, measures = "bonacich", beta = -0.1, nsim = 100,
                   seed = 1)
stopifnot(identical(rb$measure, "bonacich"), is.finite(rb$observed))

## leverage with the signed battery --------------------------------------------
lev <- suppressWarnings(CLDRana::cld_leverage(pop, signed = TRUE, nsim = 200,
                                     seed = 1))
stopifnot(identical(lev$cug$measure,
                    c("degree", "betweenness", "eigenvector", "n_positive",
                      "n_negative", "betweenness_positive")))
## every validated measure contributes a scores column; participation is
## always present (on this tiny diagram nothing may pass validation)
stopifnot(all(c("node", "n_reinforcing", "n_balancing", "n_top_families",
                "leverage") %in% names(lev$scores)))
stopifnot(all(lev$validated_measures %in% names(lev$scores)))

## subset of signed measures (signed = TRUE required, as in cld_centrality) --
lev2 <- CLDRana::cld_leverage(pop, measures = "n_positive", signed = TRUE,
                     nsim = 200, seed = 1)
stopifnot(identical(lev2$cug$measure, "n_positive"))

## bonacich in leverage without beta -> error -----------------------------------
res <- tryCatch(CLDRana::cld_leverage(pop, measures = "bonacich", nsim = 50),
                error = function(e) e)
stopifnot(inherits(res, "error"))

## cug table containing measures outside the battery -> error -------------------
r_all <- CLDRana::cld_cug_test(pop, measures = "n_positive", beta = NULL, nsim = 50,
                      seed = 1)
res <- tryCatch(CLDRana::cld_leverage(pop, cug = r_all, signed = FALSE),
                error = function(e) e)
stopifnot(inherits(res, "error"))

cat("test-signed-cug-leverage.R: all tests passed\n")
