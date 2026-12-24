library(paretoRSM)

# The 3^4 factorial is an orthogonal array of strength four, so both criteria are zero.
ff <- as.matrix(expand.grid(rep(list(-1:1), 4)))
v <- hec_hsc(ff)
stopifnot(all(abs(v) < 1e-8))

# Values of the 33-run design for five factors, as reported in the paper (same candidate sets).
d33 <- catalogue_design(5, 33)
v33 <- hec_hsc(d33, candidate_sets(5, 33, R = 5, u = 1000, seed = 20261112))
stopifnot(abs(v33["HEC"] - 0.500) < 0.001, abs(v33["HSC"] - 0.601) < 0.001)

# Every catalogue design has three levels in every column. Only the DSD at p = 4 and n = 9 has infinite HSC.
stopifnot(nrow(catalogue_sizes()) == 26)
for (i in seq_len(nrow(catalogue_sizes()))) {
  s <- catalogue_sizes()[i, ]
  d <- catalogue_design(s$p, s$n)
  stopifnot(nrow(d) == s$n, ncol(d) == s$p, all(apply(d, 2, function(x) length(unique(x)) == 3)))
  stopifnot(is.finite(hec_hsc(d)["HSC"]) == !(s$p == 4 && s$n == 9))
}

# A short search returns non-dominated designs, and the lasso analysis runs.
fr <- pareto_front(4, 10, random_starts = 1, method = "coordinate", niter = 2000, max_rounds = 2)
stopifnot(inherits(fr, "pareto_front"), nrow(fr$values) == length(fr$designs))
best <- choose_design(fr, reps = 5)
stopifnot(length(best$scores) == length(fr$designs), all(is.finite(best$scores)),
          identical(best$design, fr$designs[[which.max(best$scores)]]))

# Values reported in the paper for six factors in 13 runs.
stopifnot(all(abs(hec_hsc(catalogue_design(6, 13)) - c(0.943, 2.403)) < 0.001))
set.seed(1)
d <- catalogue_design(5, 21)
y <- 3 * d[, 1] - 2 * d[, 2] + 4 * d[, 1] * d[, 2] + rnorm(nrow(d))
sel <- lasso_select(d, y)$terms
stopifnot(all(c("x1", "x2", "x1:x2") %in% sel))

# The analysis also works when no term is selected.
ff <- as.matrix(expand.grid(rep(list(-1:1), 4)))
k <- vapply(1:20, function(i) { set.seed(i); length(lasso_select(ff, rnorm(81))$terms) }, 0L)
stopifnot(any(k == 0))
