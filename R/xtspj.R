#' Split-panel jackknife estimation of fixed-effect panel data models
#'
#' Computes the maximum likelihood (ML) estimator of the common parameters
#' of a fixed-effect panel data model and its first-order split-panel
#' jackknife (half-panel jackknife) bias correction of Dhaene and Jochmans
#' (2015), in the two variants of Sun and Dhaene (2019): the jackknifed ML
#' estimator (\code{method = "parm"}) and the maximiser of the jackknifed
#' log-likelihood (\code{method = "like"}). The computations follow the
#' Stata command \code{xtspj}.
#'
#' Each unit's time series is split into two halves; for an odd number of
#' periods both splitting schemes are averaged. For unbalanced panels the
#' jackknifed log-likelihood is formed unit by unit. The half-panel
#' estimates are computed for each balanced sub-panel formed by the units
#' with the same number of periods and averaged with weights proportional
#' to the number of observations (Sun and Dhaene, 2019, section 3); as in
#' \code{xtspj}, the jackknifed ML estimate subtracts this average from
#' twice the ML estimate of the full panel, except for
#' \code{model = "regress"}, where the jackknifed estimates of the
#' sub-panels are averaged. Units whose time series has gaps are not
#' allowed. Lagged dependent variables must be created beforehand.
#'
#' The supported models are the linear regression (\code{"regress"},
#' computed by within-group least squares, and \code{"linear"}, computed
#' by Gaussian ML), the probit, logit, Poisson and negative binomial
#' (mean dispersion, as \code{nbreg}) models, and the exponential, gamma
#' and Weibull duration models with the parameterisations of
#' \code{xtspj}. Units that are not informative in the full panel or in
#' any of the half-panels (for example, a binary outcome that does not
#' vary) are dropped.
#'
#' The variance matrix is the inverse of minus the Hessian of the
#' concentrated log-likelihood of the full panel, evaluated at the
#' reported estimate, with the fixed effects maximising the log-likelihood
#' at that estimate (Sun and Dhaene, 2019, section 2.5). In unbalanced
#' panels the half-panels of each sub-panel are formed from the periods
#' of its own units. For \code{model = "regress"}
#' it is the least-squares variance of the within regression, optionally
#' heteroskedasticity-robust (HC1) or clustered by unit.
#'
#' @param formula a formula \code{y ~ x1 + x2}; no intercept is estimated.
#' @param data a data frame.
#' @param index character vector with the names of the unit and time
#'   variables.
#' @param model one of \code{"regress"}, \code{"linear"}, \code{"probit"},
#'   \code{"logit"}, \code{"poisson"}, \code{"negbin"}, \code{"exponential"},
#'   \code{"gamma"}, \code{"weibull"}, or a user-written model given as a
#'   list with elements \code{loglik}, a function \code{function(y, u)}
#'   returning the log-likelihood contributions, where \code{u} is a matrix
#'   with the linear index (including the fixed effect) in its first column
#'   and, for models with an ancillary parameter, that parameter in its
#'   second column; optionally \code{gradient} and \code{hessian},
#'   functions of \code{(y, u)} returning the derivatives with respect to
#'   the columns of \code{u} (an \eqn{n \times M} matrix and an \eqn{n
#'   \times M(M+1)/2} matrix ordered as 11, 12, 22), computed numerically
#'   when omitted; \code{M} (1 or 2, the number of columns of \code{u});
#'   \code{aux} (name of the ancillary parameter); \code{start} (its
#'   starting value); and \code{check}, a function of a unit's outcomes
#'   returning \code{FALSE} for units that are not informative.
#' @param method \code{"none"} (uncorrected ML), \code{"parm"} (jackknifed
#'   ML) or \code{"like"} (jackknifed log-likelihood).
#' @param vce for \code{model = "regress"}: \code{"ols"}, \code{"robust"}
#'   or \code{"cluster"}.
#' @param alpha_vcov fixed effects at which the Hessian is evaluated for
#'   \code{method = "like"} or \code{"parm"} in the likelihood models:
#'   \code{"ml"} (default) maximises the log-likelihood of each unit at the
#'   reported estimate (Sun and Dhaene, 2019, section 2.5); \code{"stata"}
#'   reproduces the Stata command \code{xtspj}, which takes one Newton step
#'   from zero. With \code{"stata"} the returned fixed effects are the same
#'   one-step values.
#' @param tol convergence tolerance for the Newton-Raphson iterations.
#' @param maxit maximum number of iterations.
#'
#' @return An object of class \code{"xtdpdbias"}; its element \code{alpha}
#'   holds the estimated fixed effects, maximising the log-likelihood of
#'   each unit at the reported coefficients (for \code{model = "regress"},
#'   the unit means of \eqn{y - x'b}).
#'
#' @references
#' Dhaene, G. and Jochmans, K. (2015). Split-panel jackknife estimation of
#' fixed-effect models. \emph{The Review of Economic Studies}, 82(3),
#' 991--1030. \doi{10.1093/restud/rdv007}
#'
#' Sun, Y. and Dhaene, G. (2019). xtspj: A command for split-panel
#' jackknife estimation. \emph{The Stata Journal}, 19(2), 335--374.
#' \doi{10.1177/1536867X19854016}
#'
#' @examples
#' data(abdata)
#' ab <- abdata
#' ab$Ln <- with(ab, ave(n, id, FUN = function(v) c(NA, v[-length(v)])))
#' xtspj(n ~ Ln + w + k, data = ab, index = c("id", "year"),
#'       model = "regress", method = "parm")
#' @export
xtspj <- function(formula, data, index,
                  model = c("regress", "linear", "probit", "logit", "poisson",
                            "negbin", "exponential", "gamma", "weibull"),
                  method = c("none", "parm", "like"),
                  vce = c("ols", "robust", "cluster"), alpha_vcov = c("ml", "stata"),
                  tol = 1e-10, maxit = 200L) {
  cl <- match.call()
  user_fam <- NULL
  if (is.list(model)) {
    user_fam <- .spj_user_family(model)
    model <- "user"
  } else model <- match.arg(model)
  method <- match.arg(method); vce <- match.arg(vce); alpha_vcov <- match.arg(alpha_vcov)
  d <- .panel_prepare(data, index)
  id <- d[[index[1L]]]; tt <- d[[index[2L]]]
  y <- .lhs_vector(formula, d)
  X <- .rhs_matrix(formula, d)
  if (ncol(X) == 0L) stop("the model needs at least one regressor", call. = FALSE)
  ok <- stats::complete.cases(y, X)
  y <- y[ok]; X <- X[ok, , drop = FALSE]; id <- id[ok]; tt <- tt[ok]
  ## no gaps allowed
  gap <- tapply(tt, id, function(v) any(diff(v) != 1))
  if (any(gap)) stop("gaps in the time series of some units are not allowed", call. = FALSE)
  Ti <- stats::ave(tt, id, FUN = length)
  keep <- Ti >= 2
  pos <- stats::ave(tt, id, FUN = seq_along)
  y <- y[keep]; X <- X[keep, , drop = FALSE]; id <- id[keep]; Ti <- Ti[keep]; pos <- pos[keep]
  dep <- .depname(formula)
  halves <- function(T) list(S11 = seq_len(ceiling(T / 2)),
                             S12 = if (T > 1) (ceiling(T / 2) + 1):T else integer(0),
                             S21 = seq_len(floor(T / 2)),
                             S22 = (floor(T / 2) + 1):T)
  in_half <- function(k) unlist(Map(function(p, T) p %in% halves(T)[[k]], pos, Ti))
  hs <- lapply(1:4, in_half)
  ## drop units that are not informative
  if (model != "regress") {
    fam <- if (is.null(user_fam)) .spj_family(model) else user_fam
    okfull <- tapply(y, id, fam$check)
    good <- names(okfull)[okfull]
    th_start <- NULL
    if (method != "none") {
      s0 <- as.character(id) %in% good
      K0 <- ncol(X) + (fam$M == 2L)
      st0 <- rep(0, K0); if (fam$M == 2L) st0[K0] <- .spj_aux_start(fam, y[s0])
      th_start <- .spj_newton(y[s0], X[s0, , drop = FALSE], id[s0],
                              list(list(rows = seq_len(sum(s0)), w = 1)), fam, st0,
                              tol, maxit)$theta
    }
    if (method != "none") for (k in 1:4) {
      okh <- tapply(y[hs[[k]]], id[hs[[k]]], fam$check)
      good <- intersect(good, names(okh)[okh])
    }
    sel <- as.character(id) %in% good
    y <- y[sel]; X <- X[sel, , drop = FALSE]; id <- id[sel]; Ti <- Ti[sel]; pos <- pos[sel]
    hs <- lapply(hs, function(h) h[sel])
  }
  if (!length(y)) stop("no informative units", call. = FALSE)
  nm <- colnames(X)
  if (model == "regress") {
    res <- .spj_regress(y, X, id, Ti, hs, method, vce)
  } else {
    res <- .spj_ml(y, X, id, Ti, hs, method, fam, tol, maxit, th_start, alpha_vcov)
    nm <- c(nm, fam$aux[fam$M == 2L])
  }
  b <- res$b; names(b) <- nm
  V <- res$V; dimnames(V) <- list(nm, nm)
  alpha <- data.frame(id = unique(id), alpha = unname(res$alpha))
  names(alpha)[1L] <- index[1L]
  structure(list(coefficients = b, vcov = V, nobs = length(y), alpha = alpha,
                 ngroups = length(unique(id)), loglik = res$ll, model = model,
                 spj_method = method, converged = res$converged, depvar = dep,
                 call = cl, method = paste0("SPJ (", model, ", ", method, ")"),
                 se_type = if (model == "regress") vce else "oim"),
            class = "xtdpdbias")
}

.spj_within <- function(y, X, g) {
  Xd <- X - apply(X, 2L, function(v) stats::ave(v, g))
  if (!is.matrix(Xd)) Xd <- matrix(Xd, ncol = ncol(X))
  yd <- y - stats::ave(y, g)
  list(XX = crossprod(Xd), Xy = drop(crossprod(Xd, yd)), Xd = Xd, yd = yd)
}

.spj_regress <- function(y, X, id, Ti, hs, method, vce) {
  w0 <- .spj_within(y, X, id)
  bfull <- drop(solve(w0$XX, w0$Xy))
  if (method == "none") {
    b <- bfull
  } else if (method == "like") {
    A <- 2 * w0$XX; v <- 2 * w0$Xy
    for (k in 1:4) {
      h <- hs[[k]]
      wk <- .spj_within(y[h], X[h, , drop = FALSE], id[h])
      A <- A - wk$XX / 2; v <- v - wk$Xy / 2
    }
    b <- drop(solve(A, v))
  } else {
    M <- length(y); b <- 0
    for (Tj in sort(unique(Ti))) {
      j <- Ti == Tj
      est <- function(r) { w <- .spj_within(y[r], X[r, , drop = FALSE], id[r]); drop(solve(w$XX, w$Xy)) }
      bj <- est(j)
      hb <- lapply(1:4, function(k) est(j & hs[[k]]))
      n1 <- ceiling(Tj / 2); n2 <- floor(Tj / 2)
      t1 <- (n1 * hb[[1]] + (Tj - n1) * hb[[2]]) / Tj
      t2 <- (n2 * hb[[3]] + (Tj - n2) * hb[[4]]) / Tj
      b <- b + sum(j) / M * (2 * bj - (t1 + t2) / 2)
    }
  }
  ## variance from the within regression (as regress, noconstant)
  e <- w0$yd - drop(w0$Xd %*% bfull)
  n <- length(y); k <- ncol(X)
  XXi <- solve(w0$XX)
  V <- switch(vce,
    ols = sum(e^2) / (n - k) * XXi,
    robust = n / (n - k) * XXi %*% crossprod(w0$Xd * e) %*% XXi,
    cluster = {
      G <- length(unique(id)); s <- rowsum(w0$Xd * e, id)
      G / (G - 1) * (n - 1) / (n - k) * XXi %*% crossprod(s) %*% XXi
    })
  al <- tapply(y - drop(X %*% b), factor(id, levels = unique(id)), mean)
  list(b = b, V = V, ll = NA_real_, converged = TRUE, alpha = al)
}

## Fixed-effect ML with possibly several weighted pieces (each piece has
## its own fixed effects). pieces: list of list(rows, w).
.spj_newton <- function(y, X, id, pieces, fam, theta0, tol, maxit) {
  p <- ncol(X); M <- fam$M; K <- p + (M == 2L)
  rows <- unlist(lapply(pieces, `[[`, "rows"))
  pid <- rep(seq_along(pieces), vapply(pieces, function(z) length(z$rows), 1L))
  w <- rep(vapply(pieces, `[[`, 1, "w"), vapply(pieces, function(z) length(z$rows), 1L))
  grp <- paste(pid, id[rows])
  gf <- factor(grp, levels = unique(grp))
  G <- nlevels(gf)
  ys <- y[rows]; Xs <- X[rows, , drop = FALSE]
  uidx <- as.integer(gf)
  evalu <- function(theta, alpha) {
    u1 <- drop(Xs %*% theta[seq_len(p)]) + alpha[uidx]
    u <- if (M == 2L) cbind(u1, theta[K]) else cbind(u1)
    fam$ev(ys, u)
  }
  inner <- function(theta, alpha) {
    for (it in 1:100) {
      e <- evalu(theta, alpha)
      ga <- rowsum(e$g[, 1], uidx, reorder = FALSE)[, 1]
      ha <- rowsum(e$h[, 1], uidx, reorder = FALSE)[, 1]
      step <- -ga / pmin(ha, -1e-12)
      step <- pmax(pmin(step, 5), -5)
      step[!is.finite(step)] <- 0
      alpha <- alpha + step
      if (max(abs(step)) < 1e-12) break
    }
    alpha
  }
  obj <- function(theta, alpha) sum(w * evalu(theta, alpha)$ll)
  theta <- theta0
  alpha <- rep(0, G)
  alpha <- inner(theta, alpha)
  f0 <- obj(theta, alpha)
  conv <- FALSE
  for (it in seq_len(maxit)) {
    e <- evalu(theta, alpha)
    der <- .spj_blocks(e, Xs, w, uidx, G, p, M)
    Hs <- der$Hstar; gs <- der$gstar
    dlt <- tryCatch(-solve(Hs, gs), error = function(err) -.ginv(Hs) %*% gs)
    dlt <- drop(dlt)
    step <- 1
    repeat {
      th1 <- theta + step * dlt
      a1 <- inner(th1, alpha)
      f1 <- obj(th1, a1)
      if (is.finite(f1) && f1 >= f0 - 1e-10 * abs(f0)) break
      step <- step / 2
      if (step < 1e-8) break
    }
    theta <- th1; alpha <- a1
    chg <- max(abs(step * dlt))
    if (!is.finite(chg) || !is.finite(f1)) break
    f0 <- f1
    if (chg < tol) { conv <- TRUE; break }
  }
  e <- evalu(theta, alpha)
  der <- .spj_blocks(e, Xs, w, uidx, G, p, M)
  list(theta = theta, alpha = alpha, Hstar = der$Hstar, ll = f0, converged = conv)
}

.spj_blocks <- function(e, Xs, w, uidx, G, p, M) {
  K <- p + (M == 2L)
  g1 <- w * e$g[, 1]; h11 <- w * e$h[, 1]
  gth <- c(colSums(Xs * g1), if (M == 2L) sum(w * e$g[, 2]))
  Hth <- matrix(0, K, K)
  Hth[1:p, 1:p] <- crossprod(Xs, Xs * h11)
  if (M == 2L) {
    h12 <- w * e$h[, 2]; h22 <- w * e$h[, 3]
    Hth[1:p, K] <- Hth[K, 1:p] <- colSums(Xs * h12)
    Hth[K, K] <- sum(h22)
  }
  ga <- rowsum(g1, uidx, reorder = FALSE)[, 1]
  ha <- rowsum(h11, uidx, reorder = FALSE)[, 1]
  Hat <- rowsum(Xs * h11, uidx, reorder = FALSE)
  if (M == 2L) Hat <- cbind(Hat, rowsum(w * e$h[, 2], uidx, reorder = FALSE)[, 1])
  Hstar <- Hth - crossprod(Hat, Hat / ha)
  gstar <- gth - colSums(Hat * (ga / ha))
  list(Hstar = Hstar, gstar = gstar)
}

.spj_ml <- function(y, X, id, Ti, hs, method, fam, tol, maxit, th_start = NULL,
                    alpha_vcov = "ml") {
  p <- ncol(X); K <- p + (fam$M == 2L)
  th0 <- rep(0, K)
  if (fam$M == 2L) th0[K] <- .spj_aux_start(fam, y)
  full <- list(list(rows = seq_along(y), w = 1))
  fit0 <- .spj_newton(y, X, id, full, fam, th0, tol, maxit)
  if (method == "none") {
    b <- fit0$theta; H <- fit0$Hstar; ll <- fit0$ll; conv <- fit0$converged
  } else if (method == "like") {
    pcs <- c(list(list(rows = seq_along(y), w = 2)),
             lapply(1:4, function(k) list(rows = which(hs[[k]]), w = -0.5)))
    f <- .spj_newton(y, X, id, pcs, fam, if (is.null(th_start)) fit0$theta else th_start,
                     tol, maxit)
    b <- f$theta; conv <- f$converged; ll <- f$ll
    H <- .spj_newton(y, X, id, full, fam, b, tol, 0L)$Hstar
  } else {
    M <- length(y); b <- 0; conv <- TRUE
    for (Tj in sort(unique(Ti))) {
      j <- which(Ti == Tj)
      est <- function(r) {
        f <- .spj_newton(y, X, id, list(list(rows = r, w = 1)), fam, fit0$theta, tol, maxit)
        conv <<- conv && f$converged
        f$theta
      }
      hb <- lapply(1:4, function(k) est(intersect(j, which(hs[[k]]))))
      n1 <- ceiling(Tj / 2); n2 <- floor(Tj / 2)
      t1 <- (n1 * hb[[1]] + (Tj - n1) * hb[[2]]) / Tj
      t2 <- (n2 * hb[[3]] + (Tj - n2) * hb[[4]]) / Tj
      b <- b + length(j) / M * (t1 + t2) / 2
    }
    b <- 2 * fit0$theta - b
    ll <- NA_real_
    H <- .spj_newton(y, X, id, full, fam, b, tol, 0L)$Hstar
  }
  af <- .spj_newton(y, X, id, full, fam, b, tol, 0L)$alpha
  if (identical(alpha_vcov, "stata") && method != "none") {
    ## as the Stata command: fixed effects after one Newton step from zero
    uidx <- as.integer(factor(id, levels = unique(id)))
    u1 <- drop(X %*% b[seq_len(p)])
    ev <- function(a) fam$ev(y, if (fam$M == 2L) cbind(u1 + a[uidx], b[K]) else cbind(u1 + a[uidx]))
    e0 <- ev(rep(0, max(uidx)))
    af <- -rowsum(e0$g[, 1], uidx, reorder = FALSE)[, 1] /
      rowsum(e0$h[, 1], uidx, reorder = FALSE)[, 1]
    H <- .spj_blocks(ev(af), X, rep(1, length(y)), uidx, max(uidx), p, fam$M)$Hstar
  }
  V <- tryCatch(solve(-H), error = function(e) .ginv(-H))
  if (!conv) warning("the Newton-Raphson iterations did not converge", call. = FALSE)
  list(b = b, V = V, ll = ll, converged = conv, alpha = af)
}

.spj_aux_start <- function(fam, y) {
  if (!is.null(fam$start)) return(fam$start)
  switch(fam$aux, ln_sigma2 = log(stats::var(y)), lnalpha = 0, k = 1, ln_k = 0, 0)
}

## Build a family from a user-written model (see ?xtspj).
.spj_user_family <- function(model) {
  if (!is.function(model$loglik))
    stop("a user-written model needs a function 'loglik'", call. = FALSE)
  M <- as.integer(if (is.null(model$M)) 1L else model$M)
  if (!M %in% 1:2) stop("'M' must be 1 or 2", call. = FALSE)
  ll <- model$loglik; gr <- model$gradient; hs <- model$hessian
  ev <- function(y, u) {
    l <- ll(y, u)
    g <- if (is.function(gr)) as.matrix(gr(y, u)) else {
      vapply(seq_len(M), function(j) {
        h <- 1e-5 * pmax(abs(u[, j]), 1)
        up <- u; dn <- u; up[, j] <- u[, j] + h; dn[, j] <- u[, j] - h
        (ll(y, up) - ll(y, dn)) / (2 * h)
      }, numeric(length(y)))
    }
    if (!is.matrix(g)) g <- matrix(g, ncol = M)
    H <- if (is.function(hs)) as.matrix(hs(y, u)) else {
      pr <- if (M == 1L) list(c(1, 1)) else list(c(1, 1), c(1, 2), c(2, 2))
      vapply(pr, function(jk) {
        j <- jk[1L]; k <- jk[2L]
        h <- 1e-4 * pmax(abs(u[, j]), 1)
        f <- function(du) { uu <- u; uu[, j] <- uu[, j] + du; ll(y, uu) }
        if (j == k) (f(h) - 2 * l + f(-h)) / h^2 else {
          hk <- 1e-4 * pmax(abs(u[, k]), 1)
          g4 <- function(a, b) { uu <- u; uu[, j] <- uu[, j] + a; uu[, k] <- uu[, k] + b; ll(y, uu) }
          (g4(h, hk) - g4(h, -hk) - g4(-h, hk) + g4(-h, -hk)) / (4 * h * hk)
        }
      }, numeric(length(y)))
    }
    if (!is.matrix(H)) H <- matrix(H, ncol = if (M == 1L) 1L else 3L)
    list(ll = l, g = g, h = H)
  }
  list(M = M, aux = if (is.null(model$aux)) "aux" else model$aux,
       start = if (is.null(model$start)) 0 else model$start, ev = ev,
       check = if (is.function(model$check)) model$check else function(y) TRUE)
}
