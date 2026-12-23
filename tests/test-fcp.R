## tests/test-fcp.R — cld_modularity, cld_flow_interaction, cld_fcp

## cld_modularity: hand-computed example --------------------------------------
A <- matrix(0, 3, 3)
A[1, 2] <- 1; A[2, 3] <- 1; A[3, 1] <- 1
## m = 3, kin = kout = (1,1,1); membership c(1,1,2):
## same-community pairs: (1,2): 1 - 1/3; (2,1): 0 - 1/3; diagonal 3 * (0 - 1/3)
## Q = (1/3) * (2/3 - 1/3 - 1) = -2/9
stopifnot(abs(CLDRana::cld_modularity(A, c(1, 1, 2)) - (-2 / 9)) < 1e-12)
## singletons: only diagonal terms -> Q = -1/3
stopifnot(abs(CLDRana::cld_modularity(A, c(1, 2, 3)) - (-1 / 3)) < 1e-12)

## oracle cross-check against igraph (directed, weighted, no self-loops) ------
set.seed(7)
n <- 12
Am <- matrix(0, n, n)
idx <- sample(which(lower.tri(Am) | upper.tri(Am)), 25)
Am[idx] <- sample(c(1, 2, 3), 25, replace = TRUE)
mem <- sample(1:3, n, replace = TRUE)
g <- igraph::graph_from_adjacency_matrix(Am, mode = "directed",
                                         weighted = TRUE, diag = FALSE)
stopifnot(abs(CLDRana::cld_modularity(Am, mem) -
                igraph::modularity(g, mem, weights = igraph::E(g)$weight,
                                   directed = TRUE)) < 1e-9)

## cld_flow_interaction: normalized to total flow ------------------------------
pop <- CLDRana::import_cld(data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-"), stringsAsFactors = FALSE))
f <- CLDRana::cld_fuzzy(pop, seed = 1)
I <- CLDRana::cld_flow_interaction(f)
stopifnot(all(I >= 0), abs(sum(I) - 1) < 1e-12)
stopifnot(all(I[abs(pop$edges |> (\(e) cbind(match(e$from, pop$nodes),
                                             match(e$to, pop$nodes)))())]
              > 0))

## cld_fcp: structure, determinism, errors -------------------------------------
res <- suppressWarnings(
  CLDRana::cld_fcp(f, alpha_range = seq(0, 1, 0.25), runs = 3, seed = 1))
stopifnot(identical(names(res),
                    c("alpha", "quality_table", "communities", "F",
                      "algorithm")))
stopifnot(res$alpha %in% seq(0, 1, 0.25))
stopifnot(nrow(res$quality_table) == 5L,
          all(is.finite(res$quality_table$mean_quality)))
stopifnot(identical(res$communities$node, pop$nodes))
stopifnot(all(is.finite(res$communities$community)))
stopifnot(identical(dim(res$F), c(3L, 3L)))
stopifnot(identical(res$algorithm, "louvain"))
## reproducibility
res2 <- suppressWarnings(
  CLDRana::cld_fcp(f, alpha_range = seq(0, 1, 0.25), runs = 3, seed = 1))
stopifnot(identical(res$communities, res2$communities),
          identical(res$quality_table, res2$quality_table))

## girvan_newman branch ---------------------------------------------------------
rg <- suppressWarnings(
  CLDRana::cld_fcp(f, algorithm = "girvan_newman",
          alpha_range = c(0, 1), runs = 2, seed = 1))
stopifnot(identical(rg$algorithm, "girvan_newman"))
stopifnot(nrow(rg$communities) == 3L)

## leiden is not an option (igraph's is undirected-only) ------------------------
res <- tryCatch(CLDRana::cld_fcp(f, algorithm = "leiden"), error = function(e) e)
stopifnot(inherits(res, "error"))

## directed Louvain recovers planted structure on a crafted matrix -------------
## two disjoint 2-cycles: optimal communities are {1,2} and {3,4}
F2 <- matrix(0, 4, 4)
F2[1, 2] <- 1; F2[2, 1] <- 1; F2[3, 4] <- 1; F2[4, 3] <- 1
set.seed(11)
mem <- CLDRana:::.louvain_directed(F2)
stopifnot(identical(mem[1], mem[2]), identical(mem[3], mem[4]),
          mem[1] != mem[3])
## and it beats the singleton partition on modularity
stopifnot(CLDRana::cld_modularity(F2, mem) > CLDRana::cld_modularity(F2, seq_len(4)))

## errors ----------------------------------------------------------------------
expect_error <- function(expr, pattern) {
  res <- tryCatch(expr, error = function(e) e)
  stopifnot(inherits(res, "error"))
  stopifnot(grepl(pattern, conditionMessage(res), fixed = TRUE))
}
expect_error(CLDRana::cld_fcp("nope"), "must be a fuzzified diagram")
expect_error(CLDRana::cld_fcp(f, alpha_range = c(-0.5, 0.5)), "`alpha_range` must be")
expect_error(CLDRana::cld_fcp(f, runs = 0), "`runs` must be")
expect_error(CLDRana::cld_fcp(f, training = "x"), "`training` must be")

cat("test-fcp.R: all tests passed\n")
