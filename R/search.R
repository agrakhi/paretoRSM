# Archive of non-dominated designs
which_dominates <- function(a, b, tol = 1e-10) {
  if (all(b <= a + tol) && any(b < a - tol)) return(2L)
  if (all(a <= b + tol) && any(a < b - tol)) return(1L)
  0L
}
valid_design <- function(d) all(apply(d, 2, function(col) length(unique(col)) == 3))
empty_front <- function() list(designs = list(), vals = matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("HEC", "HSC"))))
front_add <- function(front, d, val) {
  if (length(front$designs)) {
    ch <- apply(front$vals, 1, function(v) which_dominates(v, val))
    dup <- apply(front$vals, 1, function(v) all(v == val | abs(v - val) <= 1e-10, na.rm = TRUE))
    if (any(ch == 1L) || any(dup)) return(front)
    keep <- ch != 2L
    front$designs <- front$designs[keep]
    front$vals <- front$vals[keep, , drop = FALSE]
  }
  front$designs[[length(front$designs) + 1]] <- d
  front$vals <- rbind(front$vals, val)
  front
}
delete_dominated <- function(designs, sets) {
  front <- empty_front()
  for (d in designs) front <- front_add(front, d, crit_internal(d, sets))
  front
}
same_value <- function(v, vals) any(apply(vals, 1, function(w) all(w == v | abs(w - v) <= 1e-6, na.rm = TRUE)))

# Coordinate exchange with enhanced elitism
coord_exchange <- function(init, sets, niter) {
  n <- nrow(init); m <- ncol(init)
  moves <- expand.grid(shift = 1:2, j = seq_len(m), i = seq_len(n))[, c("i", "j", "shift")]
  current <- init; cur_val <- crit_internal(current, sets)
  front <- front_add(empty_front(), current, cur_val)
  idx <- 1; iter <- 1
  while (iter <= niter && idx <= nrow(moves)) {
    mv <- moves[idx, ]
    cand <- current
    cand[mv$i, mv$j] <- (cand[mv$i, mv$j] + mv$shift) %% 3
    if (valid_design(cand)) {                       # a change that leaves a factor without a level is skipped
      val <- crit_internal(cand, sets)
      choice <- which_dominates(cur_val, val)
      if (choice != 1L) front <- front_add(front, cand, val)
      if (choice == 2L) { current <- cand; cur_val <- val; idx <- 1 } else idx <- idx + 1
    } else idx <- idx + 1
    iter <- iter + 1
  }
  front
}
epcea <- function(start, sets, niter, max_rounds, max_front, verbose) {
  prev <- coord_exchange(start, sets, niter)
  new_designs <- prev$designs; round <- 0
  while (length(new_designs) > 0 && round < max_rounds && length(prev$designs) <= max_front) {
    round <- round + 1
    cands <- prev$designs
    for (d in new_designs) cands <- c(cands, coord_exchange(d, sets, niter)$designs)
    nxt <- delete_dominated(cands, sets)
    is_new <- vapply(seq_len(nrow(nxt$vals)), function(i) !same_value(nxt$vals[i, ], prev$vals), TRUE)
    new_designs <- nxt$designs[is_new]; prev <- nxt
    if (verbose) message(sprintf("  coordinate exchange, round %d: %d designs on the front", round, length(prev$designs)))
  }
  prev
}

# Row exchange over the 3^p factorial
full_factorial <- function(p) unname(as.matrix(expand.grid(rep(list(0:2), p))))
row_exchange <- function(start, sets, max_passes, max_minutes, verbose) {
  ff <- full_factorial(ncol(start)); t0 <- Sys.time()
  key <- function(m) apply(m, 1, paste, collapse = "")
  cur <- match(key(start), key(ff))
  free <- setdiff(seq_len(nrow(ff)), cur)
  for (k in which(duplicated(cur))) repeat {        # the row exchange works with distinct runs
    cand <- cur; cand[k] <- free[sample.int(length(free), 1)]
    if (valid_design(ff[cand, ])) { cur <- cand; free <- setdiff(free, cur[k]); break }
  }
  cur_val <- crit_internal(ff[cur, ], sets)
  archive <- front_add(empty_front(), ff[cur, ], cur_val)
  for (pass in seq_len(max_passes)) {
    accepted <- 0
    for (pos in seq_along(cur)) {
      if (as.numeric(difftime(Sys.time(), t0, units = "mins")) > max_minutes) return(archive)
      for (cand in setdiff(seq_len(nrow(ff)), cur)) {
        new <- cur; new[pos] <- cand
        if (!valid_design(ff[new, ])) next
        val <- crit_internal(ff[new, ], sets)
        ch <- which_dominates(cur_val, val)
        if (ch != 1L) archive <- front_add(archive, ff[new, ], val)
        if (ch == 2L) { cur <- new; cur_val <- val; accepted <- accepted + 1 }
      }
    }
    if (verbose) message(sprintf("  row exchange, pass %d: %d exchanges accepted", pass, accepted))
    if (accepted == 0) break
  }
  archive
}

random_start <- function(p, n) {
  repeat { d <- matrix(sample(0:2, n * p, replace = TRUE), n, p); if (valid_design(d)) return(d) }
}
repair_start <- function(d) {                        # give every factor all three levels
  for (j in seq_len(ncol(d))) for (lv in setdiff(0:2, d[, j])) {
    ok <- which(vapply(seq_len(nrow(d)), function(i) sum(d[, j] == d[i, j]) > 1, TRUE))
    d[ok[sample.int(length(ok), 1)], j] <- lv
  }
  d
}

#' Construct Pareto-efficient designs
#'
#' Approximates the Pareto front of HEC and HSC for \code{p} three-level factors in \code{n} runs. Each search keeps
#' an archive of the non-dominated designs it finds. The coordinate exchange changes one level at a time and restarts
#' from every new design on its archive (enhanced elitism). The row exchange replaces a run by any point of the
#' \eqn{3^p} factorial. The final front holds the non-dominated designs of all archives.
#'
#' @param p Number of factors.
#' @param n Number of runs, at least \code{p + 2}.
#' @param random_starts Number of random starting designs for each search.
#' @param start_designs Optional list of starting designs with levels -1, 0 and 1, such as a DSD or an optimal
#'   design. A factor that misses a level in a starting design is given that level in one run.
#' @param method Which searches to run: \code{"both"}, \code{"coordinate"} or \code{"row"}.
#' @param sets Candidate sets from \code{\link{candidate_sets}}.
#' @param niter Largest number of coordinate changes in one exchange.
#' @param max_rounds Largest number of elitism rounds.
#' @param max_front Largest archive size before the elitism rounds stop.
#' @param max_passes Largest number of passes of the row exchange.
#' @param max_minutes Time limit in minutes for each row exchange.
#' @param seed Seed for the random starting designs.
#' @param verbose Print progress.
#' @return An object of class \code{pareto_front}: a list with \code{designs} (coded levels) and \code{values}
#'   (a matrix with columns HEC and HSC), ordered by HEC.
#' @examples
#' \donttest{
#' fr <- pareto_front(4, 10, random_starts = 1, method = "coordinate")
#' fr$values
#' }
#' @export
pareto_front <- function(p, n, random_starts = 1, start_designs = list(), method = c("both", "coordinate", "row"),
                         sets = candidate_sets(p, n), niter = 20000, max_rounds = 100, max_front = 100,
                         max_passes = 20, max_minutes = Inf, seed = 1, verbose = FALSE) {
  method <- match.arg(method)
  if (n < p + 2) stop("n must be at least p + 2")
  set.seed(seed)
  starts <- c(lapply(seq_len(random_starts), function(i) random_start(p, n)),
              lapply(start_designs, function(d) repair_start(to_internal(d))))
  if (!length(starts)) stop("no starting designs")
  archives <- list()
  for (s in seq_along(starts)) {
    if (method %in% c("both", "coordinate")) {
      if (verbose) message(sprintf("start %d of %d: coordinate exchange", s, length(starts)))
      archives <- c(archives, epcea(starts[[s]], sets, niter, max_rounds, max_front, verbose)$designs)
    }
    if (method %in% c("both", "row")) {
      if (verbose) message(sprintf("start %d of %d: row exchange", s, length(starts)))
      archives <- c(archives, row_exchange(starts[[s]], sets, max_passes, max_minutes, verbose)$designs)
    }
  }
  fr <- delete_dominated(archives, sets)
  o <- order(fr$vals[, 1])
  structure(list(designs = lapply(fr$designs[o], to_coded), values = fr$vals[o, , drop = FALSE]),
            class = "pareto_front")
}

#' @export
print.pareto_front <- function(x, ...) {
  cat(sprintf("Pareto front of HEC and HSC: %d designs with %d runs and %d factors\n",
              length(x$designs), nrow(x$designs[[1]]), ncol(x$designs[[1]])))
  print(round(x$values, 3))
  invisible(x)
}
