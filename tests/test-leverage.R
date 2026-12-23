## tests/test-leverage.R — CLDRana::cld_leverage()

edg <- data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"),
  stringsAsFactors = FALSE
)
lev <- CLDRana::cld_leverage(CLDRana::import_cld(edg), nsim = 200, seed = 1)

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
lev1 <- CLDRana::cld_leverage(CLDRana::import_cld(edg), top = 1, nsim = 200, seed = 1)
stopifnot(is.list(lev1), nrow(lev1$scores) == 3L)

## errors ----------------------------------------------------------------------
res <- tryCatch(CLDRana::cld_leverage("nope"), error = function(e) e)
stopifnot(inherits(res, "error"))
res <- tryCatch(CLDRana::cld_leverage(CLDRana::import_cld(edg), top = 0),
                error = function(e) e)
stopifnot(inherits(res, "error"))

## customization 1: reuse a pre-computed CUG table (no re-simulation) ---------
x <- CLDRana::import_cld(edg)
r <- CLDRana::cld_cug_test(x, nsim = 200, seed = 1)
lev_r <- CLDRana::cld_leverage(x, cug = r, nsim = 999, seed = 99)  # nsim/seed ignored
lev_a <- suppressWarnings(CLDRana::cld_leverage(x, nsim = 200, seed = 1))
stopifnot(identical(lev_r$cug, r))
stopifnot(identical(lev_r$scores, lev_a$scores))

## customization 2: manual override of the validation verdicts ----------------
r_f <- r
r_f$significant <- TRUE  # user decides all measures count
lev_f <- CLDRana::cld_leverage(x, cug = r_f)
stopifnot(all(c("degree", "betweenness", "eigenvector") %in%
                lev_f$validated_measures))

## customization 3: hand-subset of the validation table ------------------------
r_b <- r[r$measure == "betweenness", ]
lev_b <- suppressWarnings(CLDRana::cld_leverage(x, cug = r_b))
stopifnot(identical(lev_b$validated_measures,
                    if (r_b$significant) "betweenness" else character(0)))

## customization 4: centralities skipped entirely ------------------------------
lev_p <- CLDRana::cld_leverage(x, measures = character(0))
stopifnot(nrow(lev_p$cug) == 0L)
stopifnot(identical(lev_p$validated_measures, character(0)))
stopifnot(identical(lev_p$families, c("n_reinforcing", "n_balancing")))

## customization 5: battery restricted to one measure -------------------------
lev_m <- CLDRana::cld_leverage(x, measures = "betweenness", nsim = 200, seed = 1)
stopifnot(identical(lev_m$cug$measure, "betweenness"))

## invalid cug table rejected --------------------------------------------------
res <- tryCatch(CLDRana::cld_leverage(x, cug = data.frame(wrong = 1)),
                error = function(e) e)
stopifnot(inherits(res, "error"))

cat("test-leverage.R: all tests passed\n")
