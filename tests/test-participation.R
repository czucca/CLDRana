## tests/test-participation.R — CLDRana::cld_loop_participation()

## worked example from docs/loop-participation.pdf ----------------------------
edg <- data.frame(
  from = c("A", "B", "A", "C", "B", "C", "D", "A", "E",
           "G", "G", "G", "H", "K"),
  to = c("B", "A", "C", "A", "C", "B", "A", "E", "D",
         "H", "I", "J", "K", "L"),
  sign = c("+", "+", "+", "+", "+", "-", "-", "+", "+",
           "+", "+", "+", "+", "+"),
  stringsAsFactors = FALSE
)
p <- CLDRana::cld_loop_participation(CLDRana::import_cld(edg))

## one row per node, all nodes present (in edge-list order of appearance) -----
stopifnot(identical(p$node,
                    c("A", "B", "C", "D", "E", "G", "H", "K", "I", "J", "L")))

## hand-verified counts (T, T+, T-) -------------------------------------------
expected <- data.frame(
  node = c("A", "B", "C", "D", "E", "G", "H", "K", "I", "J", "L"),
  n_loops = c(5L, 4L, 4L, 1L, 1L, 0L, 0L, 0L, 0L, 0L, 0L),
  n_reinforcing = c(3L, 2L, 2L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L),
  n_balancing = c(2L, 2L, 2L, 1L, 1L, 0L, 0L, 0L, 0L, 0L, 0L)
)
stopifnot(identical(p[, c("node", "n_loops", "n_reinforcing", "n_balancing")],
                    expected))

## stratification adds up to the total ----------------------------------------
stopifnot(all(p$n_reinforcing + p$n_balancing == p$n_loops))

## share of all loops ----------------------------------------------------------
stopifnot(all(abs(p$share - p$n_loops / 6) < 1e-12))
stopifnot(abs(p$share[p$node == "A"] - 5 / 6) < 1e-12)

## incidence identity: sum of participation = sum of loop lengths --------------
loops <- CLDRana::cld_loops(CLDRana::import_cld(edg))
stopifnot(sum(p$n_loops) == sum(loops$length))

## share = FALSE drops the column ---------------------------------------------
p0 <- CLDRana::cld_loop_participation(CLDRana::import_cld(edg), share = FALSE)
stopifnot(!"share" %in% names(p0))

## length bounds: counts relative to bounded enumeration -----------------------
## with max_length = 2: 3 loops (AB, AC, BC); B and C each in 2 of them
p2 <- CLDRana::cld_loop_participation(CLDRana::import_cld(edg), min_length = 2, max_length = 2)
stopifnot(identical(p2$n_loops[p2$node == "A"], 2L))
stopifnot(identical(p2$n_loops[p2$node == "B"], 2L))
stopifnot(identical(p2$n_loops[p2$node == "D"], 0L))
stopifnot(all(abs(p2$share - p2$n_loops / 3) < 1e-12))

## self-loops are counted at min_length = 1 ------------------------------------
self <- CLDRana::import_cld(data.frame(from = "A", to = "A", sign = "-",
                              stringsAsFactors = FALSE))
ps <- CLDRana::cld_loop_participation(self)
stopifnot(identical(ps$n_loops, 1L), identical(ps$n_balancing, 1L))

## support characterization: zero participation outside cyclic components ------
stopifnot(all(p$n_loops[p$node %in% c("G", "H", "I", "J", "K", "L")] == 0L))

## no loops: all zeros, share 0 -------------------------------------------------
pz <- CLDRana::cld_loop_participation(CLDRana::import_cld(data.frame(
  from = "A", to = "B", sign = "+", stringsAsFactors = FALSE)))
stopifnot(all(pz$n_loops == 0L), identical(pz$share, c(0, 0)))

## errors -----------------------------------------------------------------------
res <- tryCatch(CLDRana::cld_loop_participation("nope"), error = function(e) e)
stopifnot(inherits(res, "error"))
res <- tryCatch(CLDRana::cld_loop_participation(CLDRana::import_cld(data.frame(
  from = "A", to = "B", sign = "+", stringsAsFactors = FALSE)),
  share = "yes"), error = function(e) e)
stopifnot(inherits(res, "error"))

cat("test-participation.R: all tests passed\n")
