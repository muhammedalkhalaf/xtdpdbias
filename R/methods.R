#' Methods for xtdpdbias objects
#'
#' Printing, summaries and extractor functions for the estimates returned
#' by \code{\link{xtlsdvc}}, \code{\link{xtdpdbc}}, \code{\link{xtdpdqml}}
#' and \code{\link{xtspj}}.
#'
#' @param x,object an object of class \code{"xtdpdbias"}.
#' @param digits number of significant digits.
#' @param ... further arguments (ignored).
#' @return \code{coef} and \code{vcov} return the coefficient vector and its
#'   variance matrix, \code{nobs} the number of observations, and
#'   \code{summary} an object of class \code{"summary.xtdpdbias"} with the
#'   coefficient table.
#' @name xtdpdbias-methods
NULL

#' @rdname xtdpdbias-methods
#' @export
coef.xtdpdbias <- function(object, ...) object$coefficients

#' @rdname xtdpdbias-methods
#' @export
vcov.xtdpdbias <- function(object, ...) object$vcov

#' @rdname xtdpdbias-methods
#' @importFrom stats nobs
#' @export
nobs.xtdpdbias <- function(object, ...) object$nobs

#' @rdname xtdpdbias-methods
#' @export
print.xtdpdbias <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\n", x$method, "\n\n", sep = "")
  cat("Call:\n"); print(x$call)
  cat("\nCoefficients:\n")
  print.default(format(x$coefficients, digits = digits), print.gap = 2L, quote = FALSE)
  cat("\nObservations:", x$nobs, "  Units:", x$ngroups, "\n")
  invisible(x)
}

#' @rdname xtdpdbias-methods
#' @export
summary.xtdpdbias <- function(object, ...) {
  V <- object$vcov
  tab <- if (all(V == 0)) {
    out <- cbind(Estimate = object$coefficients)
    out
  } else .coef_table(object$coefficients, V, df = object$df)
  structure(list(object = object, table = tab), class = "summary.xtdpdbias")
}

#' @rdname xtdpdbias-methods
#' @export
print.summary.xtdpdbias <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  o <- x$object
  cat("\n", o$method, "\n\n", sep = "")
  cat("Call:\n"); print(o$call)
  cat("\nObservations:", o$nobs, "  Units:", o$ngroups)
  if (!is.null(o$Tbar)) cat("  Average T:", format(o$Tbar, digits = 4L))
  cat("\n")
  se <- switch(o$se_type %||% "",
               none = "not computed (use vcov > 1 for bootstrap standard errors)",
               bootstrap = paste0("parametric bootstrap, ", nrow(o$boot), " replications"),
               robust = "robust (clustered by unit)",
               conventional = "conventional",
               unadjusted = "unadjusted",
               oim = "observed information matrix",
               opg = "outer product of the gradients",
               ols = "least squares (within regression)",
               cluster = "clustered by unit", o$se_type)
  cat("Standard errors:", se, "\n\n")
  stats::printCoefmat(x$table, digits = digits, has.Pvalue = ncol(x$table) > 1L,
                      P.values = ncol(x$table) > 1L)
  if (!is.null(o$sigma)) cat("\nsigma_e:", format(o$sigma, digits = digits), "\n")
  if (!is.null(o$sigma2)) cat("\nsigma_e^2:", format(o$sigma2, digits = digits), "\n")
  if (!is.null(o$overid))
    cat(sprintf("Hansen overidentification test: chi2(%d) = %.4f, p = %.4f\n",
                o$overid$df, o$overid$statistic, o$overid$p.value))
  if (!is.null(o$maxeig))
    cat("Maximum eigenvalue of the gradient:", format(o$maxeig, digits = digits), "\n")
  if (!is.null(o$loglik) && is.finite(o$loglik))
    cat("Log likelihood:", format(o$loglik, digits = digits + 2L), "\n")
  invisible(x)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
