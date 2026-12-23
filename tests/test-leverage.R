## tests/test-leverage.R — cld_leverage()
library(CLDRana)

edg <- data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"),
  stringsAsFactors = FALSE
)
lev <- cld_leverage(import_cld(edg), nsim = 200, seed = 1)

## structure -------------------------------------------------------------------
stopifnot(identical(names(lev),
                    c("scores", "cug", "validated_measures", "families")))
stopifnot(identical(lev$scores$node, c("Population", "Births", "Deaths")))
stopifnot(all(c("n_reinforcing", "n_balancing", "n_top_families",
                "leverage") %in% names(lev$scores)))
stopifnot(identical(lev$cug$measure, c("degree", "betweenness",
                                       "eigenvector")))
stopifnot(all(lev$families %in%
                c("degree", "betweenness", "eigenvector", "n_reinforcing",
                  "n_balancing")))

## participation evidence is present and split ---------------------------------
stopifnot(identical(lev$scores$n_reinforcing, c(1L, 1L, 0L)))
stopifnot(identical(lev$scores$n_balancing, c(1L, 0L, 1L)))

## Population dominates: it is in the top of at least half the families -------
pop <- lev$scores[lev$scores$node == "Population", ]
others <- lev$scores[lev$scores$node != "Population", ]
stopifnot(pop$n_top_families >= max(others$n_top_families))
stopifnot(is.logical(lev$scores$leverage))

## consistency: n_top_families = number of families where rank <= top ---------
## recompute ranks directly and compare
fams <- lev$families
ranks <- sapply(fams, function(f) rank(-lev$scores[[f]],
                                       ties.method = "min"))
ntop <- rowSums(ranks <= 3)
stopifnot(identical(as.integer(ntop), lev$scores$n_top_families))
stopifnot(identical(lev$scores$leverage,
                    ntop >= ceiling(length(fams) / 2)))

## top argument ----------------------------------------------------------------
lev1 <- cld_leverage(import_cld(edg), top = 1, nsim = 200, seed = 1)
stopifnot(is.list(lev1), nrow(lev1$scores) == 3L)

## errors ----------------------------------------------------------------------
res <- tryCatch(cld_leverage("nope"), error = function(e) e)
stopifnot(inherits(res, "error"))
res <- tryCatch(cld_leverage(import_cld(edg), top = 0),
                error = function(e) e)
stopifnot(inherits(res, "error"))

cat("test-leverage.R: all tests passed\n")
