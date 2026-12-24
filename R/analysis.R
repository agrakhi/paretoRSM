kmeans_split <- function(a) {                        # 1-D k-means with two groups; returns the larger group
  if (all(a == 0)) return(integer(0))
  o <- order(a); v <- a[o]; n <- length(v); best <- Inf; cut <- n
  for (i in seq_len(n - 1)) {
    l <- v[1:i]; u <- v[(i + 1):n]
    ss <- sum((l - mean(l))^2) + sum((u - mean(u))^2)
    if (ss < best) { best <- ss; cut <- i }
  }
  sort(o[(cut + 1):n])
}
bic_ols <- function(Xs, y, set) {
  n <- length(y)
  if (length(set) + 1 >= n) return(Inf)
  rss <- if (length(set) == 0) sum((y - mean(y))^2) else
    sum(stats::lm.fit(cbind(1, Xs[, set, drop = FALSE]), y)$residuals^2)
  n * log(rss / n) + (length(set) + 1) * log(n)
}
standardize <- function(X) {
  n <- nrow(X); mu <- colMeans(X)
  s <- sqrt(colSums(sweep(X, 2, mu)^2) / n); s[s < 1e-12] <- 1
  sweep(sweep(X, 2, mu), 2, s, "/")
}
select_index <- function(Xs, y) {
  B <- as.matrix(glmnet::glmnet(Xs, y, intercept = TRUE, standardize = FALSE)$beta)
  sets <- lapply(seq_len(ncol(B)), function(j) kmeans_split(abs(B[, j])))
  keys <- vapply(sets, paste, "", collapse = ","); ub <- !duplicated(keys)
  bic <- vapply(sets[ub], function(s) bic_ols(Xs, y, s), 0)
  sets[ub][[which.min(bic)]]
}

#' Select active terms by the lasso
#'
#' The columns of the second-order model matrix are centered and scaled to sum of squares \eqn{n}. Along the lasso
#' path, the absolute coefficients at each penalty are split into two groups by one-dimensional k-means, and the
#' terms in the group with the larger values are declared active. The declared set with the smallest BIC after a
#' least squares refit is returned.
#'
#' @param design A matrix with levels in \eqn{[-1, 1]}, one row per run.
#' @param y Responses, one per run.
#' @return A list with \code{terms} (names of the selected terms) and \code{fit} (the least squares refit of the
#'   selected model on the coded factors, as returned by \code{\link[stats]{lm}}).
#' @examples
#' d <- catalogue_design(5, 21)
#' set.seed(1)
#' y <- 3 * d[, 1] - 2 * d[, 2] + 4 * d[, 1] * d[, 2] + 2 * d[, 1]^2 + rnorm(nrow(d))
#' lasso_select(d, y)$terms
#' @export
lasso_select <- function(design, y) {
  X <- second_order_matrix(design)
  sel <- select_index(standardize(X), y)
  df <- data.frame(y = y, X[, sel, drop = FALSE], check.names = FALSE)
  names(df) <- c("y", sprintf("t%d", seq_along(sel)))
  fit <- stats::lm(y ~ ., data = df)
  names(fit$coefficients) <- c("(Intercept)", colnames(X)[sel])
  list(terms = colnames(X)[sel], fit = fit)
}

#' Choose a design from the Pareto front
#'
#' Scores every design on the front by a screening simulation and returns the design with the highest mean score
#' (power minus type I error). The true models obey strong heredity. In each replicate, \eqn{\lceil m/2 \rceil} main
#' effects are active, chosen at random, together with \eqn{\lfloor m/2 \rfloor} second-order terms chosen at random
#' among those whose parent main effects are all active. Active coefficients are \eqn{s|z|} with
#' \eqn{z \sim N(\mu, 1)} and random signs \eqn{s}, and the errors are standard normal. All designs use the same true
#' models and errors.
#'
#' @param front An object from \code{\link{pareto_front}}.
#' @param m Numbers of active terms. The default is \eqn{\lceil n/6 \rceil} and \eqn{\lfloor n/3 \rfloor}, where
#'   \eqn{n} is the number of runs.
#' @param mu Mean signal size.
#' @param reps Number of replicates for each value of \code{m}.
#' @param seed Seed of the simulation.
#' @return A list with \code{design} (the chosen design), \code{values} (its HEC and HSC) and \code{scores} (mean
#'   score of every design on the front).
#' @examples
#' \donttest{
#' fr <- pareto_front(4, 10, random_starts = 1, method = "coordinate")
#' choose_design(fr, reps = 20)$values
#' }
#' @export
choose_design <- function(front, m = NULL, mu = 5, reps = 100, seed = 1) {
  p <- ncol(front$designs[[1]]); n <- nrow(front$designs[[1]]); N <- 2 * p + choose(p, 2)
  if (is.null(m)) m <- unique(pmin(c(ceiling(n / 6), floor(n / 3)), 2 * p))
  if (any(m < 1 | m > 2 * p | m != round(m))) stop("m must be whole numbers between 1 and 2p")
  pre <- lapply(front$designs, function(d) { X <- second_order_matrix(d); list(X = X, Xs = standardize(X)) })
  pr <- utils::combn(p, 2)
  parents <- c(as.list(seq_len(p)), lapply(seq_len(ncol(pr)), function(j) pr[, j]))   # of the second-order terms
  set.seed(seed)
  score <- matrix(NA, 0, length(pre))
  for (k in m) for (r in seq_len(reps)) {
    mains <- sample(p, ceiling(k / 2))
    ok <- p + which(vapply(parents, function(a) all(a %in% mains), TRUE))
    active <- sort(c(mains, ok[sample.int(length(ok), floor(k / 2))]))
    b <- numeric(N); b[active] <- abs(stats::rnorm(length(active), mu, 1)) * sample(c(-1, 1), length(active), TRUE)
    e <- stats::rnorm(n)
    score <- rbind(score, vapply(pre, function(z) {
      sel <- select_index(z$Xs, drop(z$X %*% b) + e)
      mean(active %in% sel) - mean(setdiff(seq_len(N), active) %in% sel)
    }, 0))
  }
  ms <- colMeans(score); best <- which.max(ms)
  list(design = front$designs[[best]], values = front$values[best, ], scores = ms)
}
