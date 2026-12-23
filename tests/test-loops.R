## tests/test-loops.R — cld_loops() and cld_loop_summary()
library(CLDRana)

## worked example from docs/loop-participation.pdf ---------------------------
edg <- data.frame(
  from = c("A", "B", "A", "C", "B", "C", "D", "A", "E",
           "G", "G", "G", "H", "K"),
  to = c("B", "A", "C", "A", "C", "B", "A", "E", "D",
         "H", "I", "J", "K", "L"),
  sign = c("+", "+", "+", "+", "+", "-", "-", "+", "+",
           "+", "+", "+", "+", "+"),
  stringsAsFactors = FALSE
)
x <- import_cld(edg)
loops <- cld_loops(x)

## six loops: 3 reinforcing, 3 balancing, in the expected order --------------
stopifnot(nrow(loops) == 6L)
stopifnot(identical(loops$length, c(2L, 2L, 2L, 3L, 3L, 3L)))
stopifnot(identical(loops$polarity,
                    c("reinforcing", "reinforcing", "balancing",
                      "reinforcing", "balancing", "balancing")))
stopifnot(identical(loops$sign_product, c(1L, 1L, -1L, 1L, -1L, -1L)))
## canonical rotation: lexicographically smallest node first
stopifnot(identical(loops$nodes[[1]], c("A", "B")))   # A->B->A
stopifnot(identical(loops$nodes[[2]], c("A", "C")))   # A->C->A
stopifnot(identical(loops$nodes[[3]], c("B", "C")))   # B->C->B
stopifnot(identical(loops$nodes[[4]], c("A", "B", "C")))  # A->B->C->A
stopifnot(identical(loops$nodes[[5]], c("A", "C", "B")))  # A->C->B->A
stopifnot(identical(loops$nodes[[6]], c("A", "E", "D")))  # A->E->D->A
## each loop reported exactly once
stopifnot(!anyDuplicated(vapply(loops$nodes, paste, collapse = "->",
                                character(1))))

## nodes not in any loop get no row ------------------------------------------
stopifnot(all(vapply(loops$nodes, function(ns) all(ns %in% c("A", "B", "C", "D", "E")),
                     logical(1))))

## summary table --------------------------------------------------------------
s <- cld_loop_summary(x)
stopifnot(identical(s$length, c(2L, 3L, NA_integer_)))
stopifnot(identical(s$reinforcing, c(2L, 1L, 3L)))
stopifnot(identical(s$balancing, c(1L, 2L, 3L)))
stopifnot(identical(s$total, c(3L, 3L, 6L)))

## summary can consume the cld_loops() output directly ------------------------
s2 <- cld_loop_summary(loops)
stopifnot(identical(s, s2))

## self-loops: included at min_length = 1, excluded at min_length = 2 ---------
self <- import_cld(data.frame(from = "A", to = "A", sign = "+",
                              stringsAsFactors = FALSE))
ls1 <- cld_loops(self)
stopifnot(nrow(ls1) == 1L, ls1$length == 1L, ls1$polarity == "reinforcing")
stopifnot(nrow(cld_loops(self, min_length = 2)) == 0L)

## max_length bound -----------------------------------------------------------
l2 <- cld_loops(x, max_length = 2)
stopifnot(nrow(l2) == 3L, all(l2$length == 2L))
l3 <- cld_loops(x, max_length = 2, min_length = 2)
stopifnot(identical(l2, l3))

## no loops: zero-row data frame and all-zero summary -------------------------
acyclic <- import_cld(data.frame(from = c("A", "A", "B"),
                                 to = c("B", "C", "C"),
                                 sign = c("+", "+", "+"),
                                 stringsAsFactors = FALSE))
l0 <- cld_loops(acyclic)
stopifnot(nrow(l0) == 0L)
stopifnot(identical(names(l0), names(loops)))
s0 <- cld_loop_summary(acyclic)
stopifnot(nrow(s0) == 1L, s0$reinforcing == 0L, s0$balancing == 0L,
          s0$total == 0L, is.na(s0$length))

## errors ---------------------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}
expect_error(cld_loops("nope"), "must be a causal loop diagram")
expect_error(cld_loop_summary("nope"),
             "must be a cldrana object or the data frame")
expect_error(cld_loops(x, min_length = 0), "`min_length` must be")
expect_error(cld_loops(x, min_length = 1.5), "`min_length` must be")
expect_error(cld_loops(x, max_length = 0), "`max_length` must be")
expect_error(cld_loops(x, min_length = 3, max_length = 2),
             "`min_length` must not exceed")

cat("test-loops.R: all tests passed\n")
