#' @useDynLib paretoRSM, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

# Designs are stored internally with levels 0, 1, 2. User-facing functions take and return coded levels -1, 0, 1.
to_internal <- function(design) {
  d <- as.matrix(design)
  if (!all(d %in% c(-1, 0, 1))) stop("design must have levels -1, 0 and 1")
  storage.mode(d) <- "double"
  unname(d) + 1
}
to_coded <- function(d) {
  d <- d - 1
  colnames(d) <- paste0("x", seq_len(ncol(d)))
  d
}

#' Second-order model matrix
#'
#' Main effects, pure quadratic terms and two-factor interactions of a three-level design, in that order.
#'
#' @param design A matrix with levels -1, 0 and 1, one row per run and one column per factor.
#' @return A matrix with \eqn{2p + p(p-1)/2} columns, named \code{x1}, \code{x1^2}, \code{x1:x2}, and so on.
#' @examples
#' second_order_matrix(catalogue_design(4, 9))[1:3, ]
#' @export
second_order_matrix <- function(design) {
  x <- as.matrix(design); p <- ncol(x); pr <- utils::combn(p, 2)
  X <- cbind(x, x^2, vapply(seq_len(ncol(pr)), function(j) x[, pr[1, j]] * x[, pr[2, j]], numeric(nrow(x))))
  colnames(X) <- term_names(p)
  X
}
term_names <- function(p) {
  pr <- utils::combn(p, 2)
  c(paste0("x", seq_len(p)), paste0("x", seq_len(p), "^2"), paste0("x", pr[1, ], ":x", pr[2, ]))
}

ideal_lengths <- function(p, n) sqrt(n * c(rep(2 / 3, p), rep(2 / 9, p), rep(4 / 9, choose(p, 2))))
info_matrix <- function(d) {                          # d with levels 0, 1, 2
  X <- second_order_matrix(d - 1)
  Z <- sweep(sweep(X, 2, colMeans(X)), 2, ideal_lengths(ncol(d), nrow(d)), "/")
  crossprod(Z)
}

#' Candidate sets for HEC and HSC
#'
#' Each candidate set contains all \eqn{p} main effects and \eqn{r} second-order terms, \eqn{r = 1, \dots, R}.
#' For each \eqn{r}, all sets are used if there are at most \code{u}; otherwise \code{u} sets are drawn at random.
#'
#' @param p Number of factors.
#' @param n Number of runs.
#' @param R Largest number of second-order terms. The default is \eqn{\min(5, n - 1 - p)}.
#' @param u Largest number of sets for each \eqn{r}.
#' @param seed Seed for drawing the sets. The same sets should be used for all designs that are compared.
#' @return A list of \code{R} integer matrices; row \eqn{i} of matrix \eqn{r} holds the column indices of one set in
#'   \code{\link{second_order_matrix}}.
#' @export
candidate_sets <- function(p, n, R = min(5L, n - 1L - p), u = 1000, seed = 20261221 + 100 * p + n) {
  if (R < 1) stop("n must be at least p + 2")
  N2 <- p + choose(p, 2)
  set.seed(seed)
  lapply(seq_len(R), function(r) {
    sec <- if (choose(N2, r) <= u) t(utils::combn(N2, r)) else t(replicate(u, sort(sample(N2, r))))
    if (r == 1) sec <- matrix(sec, ncol = 1)
    S <- cbind(matrix(seq_len(p), nrow(sec), p, byrow = TRUE), p + sec)
    storage.mode(S) <- "integer"
    S
  })
}

#' Heredity estimation and selection criteria
#'
#' Computes HEC and HSC of a three-level design. For each candidate set \eqn{F}, \eqn{\tau_F} measures how far the
#' scaled information matrix of \eqn{F} is from the identity, and \eqn{\delta_F} checks the irrepresentable condition
#' for the inactive terms. HEC and HSC are the 95th percentiles of \eqn{\tau_F} and \eqn{\delta_F}, averaged over
#' \eqn{r = 1, \dots, R}. Smaller values are better; both are zero for an orthogonal array of strength four.
#'
#' @param design A matrix with levels -1, 0 and 1.
#' @param sets Candidate sets from \code{\link{candidate_sets}}. By default they are drawn for the size of the design.
#' @return A named vector with elements \code{HEC} and \code{HSC}. HSC is \code{Inf} if, for some
#'   \eqn{r}, more than 5\% of the candidate sets give a singular information matrix.
#' @examples
#' hec_hsc(catalogue_design(4, 12))
#' @export
hec_hsc <- function(design, sets = candidate_sets(ncol(design), nrow(design))) {
  crit_internal(to_internal(design), sets)
}
crit_internal <- function(d, sets) {
  v <- criteria_cpp(info_matrix(d), sets, 0.95)
  names(v) <- c("HEC", "HSC")
  v
}
