#' Run sizes in the catalogue
#'
#' The catalogue has a Pareto-efficient design for each number of factors \eqn{p = 4, \dots, 8} at five run sizes,
#' from the size of the smallest definitive screening design (DSD) to \eqn{N + 1}, where \eqn{N = 2p + p(p-1)/2} is
#' the number of terms. For \eqn{p = 4} and \eqn{n = 9} the design is the DSD, because the searches found no design
#' that is better on both criteria. The catalogue also has the 33-run design for five factors used for
#' hyperparameter tuning in the paper.
#'
#' @return A data frame with columns \code{p} and \code{n}.
#' @examples
#' catalogue_sizes()
#' @export
catalogue_sizes <- function() {
  f <- list.files(system.file("extdata", "catalogue", package = "paretoRSM"), pattern = "^p[0-9]+_n[0-9]+\\.csv$")
  pn <- do.call(rbind, lapply(regmatches(f, gregexpr("[0-9]+", f)), as.integer))
  out <- data.frame(p = pn[, 1], n = pn[, 2])
  out[order(out$p, out$n), , drop = FALSE]
}

#' Design from the catalogue
#'
#' @param p Number of factors.
#' @param n Number of runs; see \code{\link{catalogue_sizes}}.
#' @return A matrix with levels -1, 0 and 1, one row per run, and columns \code{x1}, ..., \code{xp}.
#' @examples
#' d <- catalogue_design(6, 13)
#' hec_hsc(d)
#' @export
catalogue_design <- function(p, n) {
  f <- system.file("extdata", "catalogue", sprintf("p%d_n%d.csv", p, n), package = "paretoRSM")
  if (!nzchar(f)) stop(sprintf("no design for p = %d and n = %d; see catalogue_sizes()", p, n))
  d <- as.matrix(utils::read.csv(f))
  colnames(d) <- paste0("x", seq_len(ncol(d)))
  d
}
