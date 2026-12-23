## tests/test-import-edgelist.R — import from signed edge-list data frames

## valid import --------------------------------------------------------------
edg <- data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"),
  stringsAsFactors = FALSE
)
x <- CLDRana::import_cld(edg)
stopifnot(inherits(x, "cldrana"))
stopifnot(identical(x$nodes, c("Population", "Births", "Deaths")))
stopifnot(identical(x$edges$sign, c(1L, 1L, 1L, -1L)))
stopifnot(identical(names(x$edges), c("from", "to", "sign")))

## sign coercions ------------------------------------------------------------
for (s in c("+", "+1", 1)) {
  one <- CLDRana::import_cld(data.frame(from = "A", to = "A", sign = s,
                               stringsAsFactors = FALSE))
  stopifnot(identical(one$edges$sign, 1L))
}
for (s in c("-", "-1", -1)) {
  one <- CLDRana::import_cld(data.frame(from = "A", to = "A", sign = s,
                               stringsAsFactors = FALSE))
  stopifnot(identical(one$edges$sign, -1L))
}

## self-loops are allowed -----------------------------------------------------
self <- CLDRana::import_cld(data.frame(from = "A", to = "A", sign = "-",
                              stringsAsFactors = FALSE))
stopifnot(inherits(self, "cldrana"))

## errors --------------------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}

## a character vector never dispatches: R's own method-dispatch error applies
expect_error(CLDRana::import_cld("not a data frame"), "no applicable method")
expect_error(
  CLDRana::import_cld(data.frame(from = "A", to = "B")),
  "missing required column"
)
expect_error(
  CLDRana::import_cld(data.frame(from = NA, to = "B", sign = "+")),
  "non-missing, non-empty node names"
)
expect_error(
  CLDRana::import_cld(data.frame(from = "A", to = "B", sign = "?")),
  "invalid polarity value"
)
expect_error(
  CLDRana::import_cld(data.frame(from = c("A", "A"), to = c("B", "B"),
                        sign = c("+", "+"))),
  "duplicated causal link"
)
stopifnot(!inherits("nope", "cldrana"))

cat("test-import-edgelist.R: all tests passed\n")
