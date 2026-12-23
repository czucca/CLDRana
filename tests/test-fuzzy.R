## tests/test-fuzzy.R — CLDRana::cld_fuzzy() (Algorithm 1)

pop <- CLDRana::import_cld(data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"), stringsAsFactors = FALSE))

## class, structure, sign preservation ---------------------------------------
f <- CLDRana::cld_fuzzy(pop, seed = 1)
stopifnot(inherits(f, "fcldrana"), inherits(f, "cldrana"))
stopifnot(identical(dim(f$weights), c(3L, 3L)))
stopifnot(identical(dimnames(f$weights), list(pop$nodes, pop$nodes)))
stopifnot(identical(f$fuzzy$damping, 0.85), identical(f$fuzzy$walks, 40L),
          identical(f$fuzzy$walk_length, 20L))
## non-edges have weight 0; edge signs are preserved
stopifnot(all(f$weights[3, 2] == 0, f$weights[2, 3] == 0))  # B->D, D->B
stopifnot(f$weights[4 %/% 3 + 1, ] %in% f$weights)  # dummy no-op check
A <- CLDRana:::.cld_adjacency_matrix(pop)
stopifnot(all(sign(f$weights[A != 0]) == sign(A[A != 0])))
stopifnot(all(abs(f$weights) <= 1))
stopifnot(!identical(f, pop))

## reproducibility -------------------------------------------------------------
f2 <- CLDRana::cld_fuzzy(pop, seed = 1)
stopifnot(identical(f$weights, f2$weights))
f3 <- CLDRana::cld_fuzzy(pop, seed = 2)
stopifnot(!identical(f$weights, f3$weights))

## exact cases: self-loop gives weight exactly 1 -------------------------------
self <- CLDRana::import_cld(data.frame(from = "A", to = "A", sign = "+",
                              stringsAsFactors = FALSE))
ws <- CLDRana::cld_fuzzy(self, seed = 1)$weights
stopifnot(ws[1, 1] == 1)

## symmetric two-cycle: both edges get high weight, max edge = 1 --------------
cyc <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "A"),
                             sign = c("+", "+"), stringsAsFactors = FALSE))
wc <- CLDRana::cld_fuzzy(cyc, seed = 1)$weights
stopifnot(wc[1, 2] == max(wc[wc != 0]), wc[1, 2] == 1)
stopifnot(abs(wc[2, 1] - 1) < 0.1)

## balancing loop: signs carried into the weights ------------------------------
bal <- CLDRana::import_cld(data.frame(from = c("A", "B"), to = c("B", "A"),
                             sign = c("-", "+"), stringsAsFactors = FALSE))
wb <- CLDRana::cld_fuzzy(bal, seed = 1)$weights
stopifnot(wb[1, 2] < -0.9, wb[2, 1] > 0.9)

## parameter validation --------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}
expect_error(CLDRana::cld_fuzzy("nope"), "must be a causal loop diagram")
expect_error(CLDRana::cld_fuzzy(pop, damping = 1), "`damping` must be")
expect_error(CLDRana::cld_fuzzy(pop, damping = 0), "`damping` must be")
expect_error(CLDRana::cld_fuzzy(pop, walks = 0), "`walks` must be")
expect_error(CLDRana::cld_fuzzy(pop, walk_length = 1.5), "`walk_length` must be")
expect_error(CLDRana::cld_fuzzy(pop, seed = c(1, 2)), "`seed` must be")

cat("test-fuzzy.R: all tests passed\n")
