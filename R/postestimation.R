#' Predictions, residuals and scores
#'
#' Linear predictions, residuals, unit-specific error components and
#' parameter-level or equation-level scores after \code{\link{xtlsdvc}},
#' \code{\link{xtdpdbc}} and \code{\link{xtdpdqml}}.
#'
#' The types follow the definitions of the corresponding Stata commands:
#' \describe{
#'   \item{\code{"xb"}}{the linear prediction \eqn{x_{it}'\hat\beta}
#'     (including the lagged dependent variable), computed for every
#'     observation of \code{data} for which the regressors are available.}
#'   \item{\code{"ue"}}{the combined residual \eqn{u_i + e_{it} = y_{it} -
#'     x_{it}'\hat\beta}.}
#'   \item{\code{"u"}}{the unit-specific error component, the mean of the
#'     dependent variable over the estimation sample of each unit minus the
#'     mean of the linear prediction.}
#'   \item{\code{"e"}}{the idiosyncratic error component \eqn{e_{it} =
#'     y_{it} - x_{it}'\hat\beta - u_i}.}
#'   \item{\code{"xbu"}}{the prediction including the unit-specific error
#'     component.}
#'   \item{\code{"scores"}}{for \code{xtdpdbc}, the parameter-level scores
#'     \eqn{-\hat G' W m_{it}(\hat\theta)}, where \eqn{m_{it}} are the
#'     observation-level contributions to the moment functions, \eqn{\hat G}
#'     their Jacobian and \eqn{W} the weighting matrix; for
#'     \code{xtdpdqml}, the equation-level scores, the derivatives of the
#'     log-likelihood contributions with respect to the linear index of
#'     each equation.}
#' }
#' After \code{xtdpdqml}, the types \code{"xb"} to \code{"xbu"} refer to the
#' model in levels; after its fixed-effects model, which is estimated in
#' first differences, \code{"dxb"} is the prediction of the first-differenced
#' dependent variable and \code{"de"} the first-differenced residual. The
#' random-effects estimation sample includes the initial observations.
#'
#' @param object an object of class \code{"xtdpdbias"}.
#' @param type the type of prediction.
#' @param ... further arguments (ignored).
#' @return A numeric vector with one element per row of the data used in
#'   the estimation, in their original order, or for \code{"scores"} a
#'   matrix with one column per parameter (or equation). Observations
#'   outside the estimation sample are \code{NA} for all types except
#'   \code{"xb"} and \code{"ue"}.
#' @examples
#' data(abdata)
#' fit <- xtdpdbc(n ~ w + k, data = abdata, index = c("id", "year"))
#' head(predict(fit, "e"))
#' @export
predict.xtdpdbias <- function(object, type = c("xb", "ue", "e", "u", "xbu", "scores", "dxb", "de"), ...) {
  type <- match.arg(type)
  P <- object$panel
  if (is.null(P))
    stop("predictions are not available for this estimator", call. = FALSE)
  if (type == "scores") {
    if (is.null(P$scores))
      stop("scores are not available for this model", call. = FALSE)
    out <- matrix(NA_real_, P$n, ncol(P$scores),
                  dimnames = list(NULL, colnames(P$scores)))
    out[P$rows, ] <- P$scores
    return(out)
  }
  if (type %in% c("dxb", "de")) {
    if (is.null(P$dxb))
      stop("'dxb' and 'de' are available after the fixed-effects model of xtdpdqml()",
           call. = FALSE)
    return(if (type == "dxb") P$dxb else P$dy - P$dxb)
  }
  xb <- P$xb
  if (type == "xb") return(xb)
  ue <- P$y - xb
  if (type == "ue") return(ue)
  insmp <- logical(P$n); insmp[P$rows] <- TRUE
  u <- rep(NA_real_, P$n)
  g <- as.character(P$id[insmp])
  m <- tapply(P$y[insmp], g, mean) - tapply(xb[insmp], g, mean, na.rm = TRUE)
  u[insmp] <- m[g]
  switch(type, u = u, e = ue - u, xbu = xb + u)
}

#' Arellano-Bond test for serial correlation
#'
#' Tests for autocorrelation of the first-differenced residuals (Arellano
#' and Bond, 1991) after \code{\link{xtdpdbc}} or \code{\link{xtdpdqml}}.
#'
#' The statistic is \eqn{z = \sum_i a_i / \sqrt{v}} with \eqn{a_i =
#' \sum_t \Delta\hat e_{it} \Delta\hat e_{i,t-k}}. Its variance accounts
#' for the estimation of the coefficients through \eqn{c = -\sum_i\sum_t
#' \Delta x_{it} \Delta\hat e_{i,t-k}}: with heteroskedasticity-robust
#' standard errors, or after the two-step random-effects estimator of
#' \code{xtdpdbc}, \eqn{v = \sum_i a_i^2 + 2 c' V_m \sum_i s_i a_i + c'
#' \hat V c}, with unit-level scores \eqn{s_i} and the model-based variance
#' \eqn{V_m}; otherwise \eqn{v = \hat\sigma^2 \sum_i w_i' H w_i + c' \hat V
#' c}, where \eqn{w_i} collects the lagged differenced residuals and
#' \eqn{H} is the covariance structure of first-differenced white noise.
#' After the fixed-effects model of \code{xtdpdqml}, the residuals are
#' already in first differences.
#'
#' @param object an object returned by \code{\link{xtdpdbc}} or
#'   \code{\link{xtdpdqml}} (with \code{stationary = FALSE}).
#' @param order integer vector of the orders of autocorrelation to test.
#' @return A data frame with the order, the \eqn{z} statistic and its
#'   two-sided p-value.
#' @references Arellano, M. and Bond, S. (1991). Some tests of
#'   specification for panel data: Monte Carlo evidence and an application
#'   to employment equations. \emph{Review of Economic Studies}, 58(2),
#'   277--297. \doi{10.2307/2297968}
#' @examples
#' data(abdata)
#' fit <- xtdpdbc(n ~ w + k, data = abdata, index = c("id", "year"))
#' serial_test(fit, order = 1:2)
#' @export
serial_test <- function(object, order = 1:2) {
  if (!inherits(object, "xtdpdbias") || !(object$cmd %||% "") %in% c("xtdpdbc", "xtdpdqml"))
    stop("'object' must be returned by xtdpdbc() or xtdpdqml()", call. = FALSE)
  order <- as.integer(order)
  if (any(order < 1L)) stop("'order' must contain positive integers", call. = FALSE)
  P <- object$panel
  if (is.null(P$serial))
    stop("the serial correlation test is not available for this model", call. = FALSE)
  z <- vapply(order, function(k) .ab_serial(P, object, k), numeric(1))
  data.frame(order = order, z = z, p.value = 2 * stats::pnorm(-abs(z)))
}

## Arellano-Bond statistic of order k. P$serial holds: de (first-differenced
## residuals), dW (the matching differenced regressors), unit, a logical
## 'robust', the scores (observation level, aligned with the levels sample)
## and their unit identifiers, the model-based and the reported variance,
## and sigma2.
.ab_serial <- function(P, object, k) {
  Sr <- P$serial
  de <- Sr$de; dW <- Sr$dW; un <- Sr$unit
  num <- 0; cvec <- 0; wHw <- 0
  ai <- numeric(0); uid <- character(0)
  for (g in unique(un)) {
    r <- which(un == g)
    e <- de[r]; n <- length(e)
    w <- rep(0, n)
    ok <- !is.na(e)
    if (n > k) w[(k + 1L):n] <- e[seq_len(n - k)]
    w[is.na(w)] <- 0
    e0 <- e; e0[!ok] <- 0
    w[!ok] <- 0
    a <- sum(w * e0)
    num <- num + a
    ai <- c(ai, a); uid <- c(uid, g)
    cvec <- cvec - colSums(dW[r, , drop = FALSE] * w)
    if (!Sr$robust) {
      Hw <- 2 * w - c(w[-1L], 0) - c(0, w[-n])
      wHw <- wHw + sum(w * Hw)
    }
  }
  V <- Sr$V
  cvec <- cvec[colnames(V)]
  quad <- drop(t(cvec) %*% V %*% cvec)
  if (Sr$robust) {
    Si <- rowsum(Sr$scores, Sr$sunit)[uid, , drop = FALSE]
    cross <- drop(t(cvec) %*% Sr$Vmb %*% colSums(Si * ai))
    v <- sum(ai^2) + 2 * cross + quad
  } else {
    v <- Sr$sigma2 * wHw + quad
  }
  num / sqrt(v)
}

#' Overidentification test
#'
#' Sargan-Hansen test of the overidentifying restrictions after the
#' random-effects or hybrid models of \code{\link{xtdpdbc}}.
#'
#' @param object an object returned by \code{\link{xtdpdbc}} with
#'   \code{model = "re"} or \code{"hybrid"}.
#' @return A list with the statistic, the degrees of freedom and the
#'   p-value. The statistic is the Hansen J statistic after the two-step
#'   estimator and the Sargan statistic after the one-step estimator, for
#'   which it is not asymptotically valid.
#' @examples
#' \donttest{
#' data(abdata)
#' fit <- xtdpdbc(n ~ w + k, data = abdata, index = c("id", "year"), model = "re",
#'               twostep = FALSE)
#' overid_test(fit)
#' }
#' @export
overid_test <- function(object) {
  if (!inherits(object, "xtdpdbias") || !identical(object$cmd, "xtdpdbc"))
    stop("'object' must be returned by xtdpdbc()", call. = FALSE)
  if (is.null(object$overid))
    stop("the overidentification test is not available with model = \"fe\"", call. = FALSE)
  o <- object$overid
  if (o$df == 0) message("note: coefficients are just-identified")
  else if (!object$twostep) message("note: asymptotically invalid, use the two-step estimator")
  c(o, list(test = if (object$twostep) "Hansen" else "Sargan"))
}

#' Generalized Hausman test
#'
#' Compares the coefficients of two \code{\link{xtdpdbc}} estimations on
#' the same sample, for instance a random-effects or hybrid model against
#' the fixed-effects model, using the cluster-robust variance of the
#' difference suggested by White (1982), computed from the
#' parameter-level scores.
#'
#' With \eqn{\psi_{ji} = V_{m,j} \sum_t s_{jit}} for estimator \eqn{j}, the
#' statistic is \eqn{d' (\sum_i (\psi_{1i} - \psi_{2i})(\psi_{1i} -
#' \psi_{2i})')^{-} d}, where \eqn{d} is the difference of the compared
#' coefficients. By default the degrees of freedom are the absolute
#' difference of the numbers of overidentifying restrictions of the two
#' models, at most the rank of the variance matrix.
#'
#' @param object1,object2 objects returned by \code{\link{xtdpdbc}}.
#' @param vars names of the coefficients to compare; by default all
#'   coefficients of \code{object1} except the intercept.
#' @param df degrees of freedom (optional).
#' @return A list with the statistic, the degrees of freedom and the
#'   p-value.
#' @references White, H. (1982). Maximum likelihood estimation of
#'   misspecified models. \emph{Econometrica}, 50(1), 1--25.
#'   \doi{10.2307/1912526}
#' @examples
#' \donttest{
#' data(abdata)
#' fe <- xtdpdbc(n ~ w + k, data = abdata, index = c("id", "year"))
#' re <- xtdpdbc(n ~ w + k, data = abdata, index = c("id", "year"), model = "re",
#'               twostep = FALSE)
#' hausman_test(re, fe)
#' }
#' @export
hausman_test <- function(object1, object2, vars = NULL, df = NULL) {
  for (o in list(object1, object2))
    if (!inherits(o, "xtdpdbias") || !identical(o$cmd, "xtdpdbc"))
      stop("both objects must be returned by xtdpdbc()", call. = FALSE)
  P1 <- object1$panel; P2 <- object2$panel
  if (!identical(sort(P1$rows), sort(P2$rows)))
    stop("estimation samples must coincide", call. = FALSE)
  b1 <- object1$coefficients; b2 <- object2$coefficients
  if (is.null(vars)) vars <- setdiff(names(b1), "(Intercept)")
  miss <- setdiff(vars, intersect(names(b1), names(b2)))
  if (length(miss)) stop(paste(miss, collapse = ", "), " not found", call. = FALSE)
  psi <- function(P) {
    S <- matrix(0, P$n, ncol(P$scores)); S[P$rows, ] <- P$scores
    rs <- rowsum(S[P$rows, , drop = FALSE], P$id[P$rows])
    (rs %*% P$Vmb)[, vars, drop = FALSE]
  }
  p1 <- psi(P1); p2 <- psi(P2)
  p2 <- p2[rownames(p1), , drop = FALSE]
  d <- b1[vars] - b2[vars]
  V <- crossprod(p1 - p2)
  stat <- drop(t(d) %*% .ginv(V) %*% d)
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  rk <- sum(ev > max(ev) * 1e-12)
  if (is.null(df)) {
    q <- function(o) if (is.null(o$overid)) 0 else o$overid$df
    df <- min(abs(q(object1) - q(object2)), rk)
  }
  df <- as.integer(df)
  p <- if (df > 0) stats::pchisq(stat, df, lower.tail = FALSE) else {
    warning("zero degrees of freedom; specify 'df'", call. = FALSE)
    NA_real_
  }
  list(statistic = stat, df = df, p.value = p)
}
