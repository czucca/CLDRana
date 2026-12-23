## tests/test-plot.R — CLDRana::cld_plot() and CLDRana::cld_plot_loops() (ggplot2/ggraph)
if (!requireNamespace("ggraph", quietly = TRUE) ||
    !requireNamespace("ggplot2", quietly = TRUE)) {
  cat("test-plot.R: SKIPPED (ggplot2/ggraph not installed)\n")
} else {
  pop <- CLDRana::import_cld(data.frame(
    from = c("Population", "Births", "Population", "Deaths"),
    to = c("Births", "Population", "Deaths", "Population"),
    sign = c("+", "+", "+", "-"), stringsAsFactors = FALSE))

  ## cld_plot: all layouts return ggplot objects ------------------------------
  p1 <- CLDRana::cld_plot(pop, seed = 1)
  stopifnot(inherits(p1, "ggplot"))
  p2 <- CLDRana::cld_plot(pop, layout = "circular")
  stopifnot(inherits(p2, "ggplot"))
  p3 <- CLDRana::cld_plot(pop, coords = cbind(seq(-1, 1, length.out = 3),
                                     rep(0, 3)))
  stopifnot(inherits(p3, "ggplot"))

  ## cld_plot_loops: all loops, subset by id, subset by index, rest off -------
  p4 <- CLDRana::cld_plot_loops(pop)
  stopifnot(inherits(p4, "ggplot"))
  p5 <- suppressWarnings(CLDRana::cld_plot_loops(pop, loops = "loop_1",
                                        include_rest = FALSE))
  stopifnot(inherits(p5, "ggplot"))
  p6 <- suppressWarnings(CLDRana::cld_plot_loops(pop, loops = 2))
  stopifnot(inherits(p6, "ggplot"))

  ## reproducibility of the spring layout with a seed -------------------------
  p7 <- CLDRana::cld_plot(pop, seed = 1)
  d1 <- ggplot2::layer_data(p1)
  d7 <- ggplot2::layer_data(p7)
  ## layer_data returns edge drawing data; compare x/y positions
  stopifnot(identical(d1[order(d1$group), c("x", "y")],
                      d7[order(d7$group), c("x", "y")]))

  ## the plots must also survive a real draw (grob conversion) ----------------
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  ggplot2::ggsave(tmp, p1, width = 6, height = 5, dpi = 60)
  ggplot2::ggsave(tmp, p4, width = 6, height = 5, dpi = 60)
  stopifnot(file.size(tmp) > 0)

  ## errors --------------------------------------------------------------------
  expect_error <- function(expr, pattern) {
    res <- tryCatch(expr, error = function(e) e)
    stopifnot(inherits(res, "error"))
    stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
  }
  expect_error(CLDRana::cld_plot("nope"), "must be a causal loop diagram")
  expect_error(CLDRana::cld_plot(pop, layout = "radial"), "'arg' should be one of")
  expect_error(CLDRana::cld_plot(pop, coords = matrix(1, 2, 2)),
               "`coords` must be a numeric n x 2 matrix")
  expect_error(CLDRana::cld_plot_loops("nope"), "must be a causal loop diagram")
  expect_error(CLDRana::cld_plot_loops(pop, loops = "loop_99"),
               "unknown loop identifier")
  expect_error(CLDRana::cld_plot_loops(pop, loops = 99), "out of range")

  ## a diagram with a self-loop still plots ------------------------------------
  self <- CLDRana::import_cld(data.frame(from = "A", to = "A", sign = "+",
                                stringsAsFactors = FALSE))
  ps <- suppressWarnings(CLDRana::cld_plot_loops(self))
  stopifnot(inherits(ps, "ggplot"))

  cat("test-plot.R: all tests passed\n")
}
