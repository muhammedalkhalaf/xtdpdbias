#' Quasi-maximum likelihood estimation of dynamic short-T panel data models
#'
#' Computes the unconditional quasi-maximum likelihood (QML) estimators of
#' the first-order dynamic panel data model
#' \deqn{y_{it} = \lambda y_{i,t-1} + x_{it}'\beta + u_i + e_{it}}{y[it] = lambda y[i,t-1] + x[it]'beta + u[i] + e[it]}
#' for a large number of units and a short, fixed time dimension: the
#' transformed (first-differenced) likelihood estimator of Hsiao, Pesaran
#' and Tahmiscioglu (2002) for fixed effects, and the estimator of
#' Bhargava and Sargan (1983) for random effects. The initial
#' observations are projected on the exogenous regressors of all periods
#' up to the shortest time length of the panel. The computations follow the
#' Stata command \code{xtdpdqml} (Kripfganz, 2016), including its treatment
#' of unbalanced panels.
#'
#' In the fixed-effects model the constant term of the model in levels is
#' obtained with the two-stage approach of Kripfganz and Schwarz (2019):
#' the residuals \eqn{y_{it} - \lambda y_{i,t-1} - x_{it}'\beta} are
#' averaged, and its standard error accounts for the first-stage
#' estimation error.
#'
#' With \code{stationary = TRUE} the process is assumed to have started in
#' the infinite past with stationary regressors: in the fixed-effects model
#' the intercept of the initial-observations equation is zero and, without
#' time-varying regressors, \eqn{\omega = 2/(1+\lambda)}.
#'
#' @param formula a formula \code{y ~ x1 + x2}; the lagged dependent
#'   variable is added by the function.
#' @param data a data frame.
#' @param index character vector with the names of the unit and time
#'   variables.
#' @param model \code{"fe"} or \code{"re"}.
#' @param projection optional list of projection specifications, each a
#'   list with elements \code{vars} (regressor names), \code{leads}
#'   (maximum number of leads; \code{Inf}, the default, for all
#'   available), \code{difference} (fixed-effects model; \code{TRUE}, the
#'   default, projects on the first differences of the variables, \code{FALSE}
#'   on their levels from the period before the first model period
#'   onwards, in addition to the default differenced projection) and
#'   \code{omit} (\code{TRUE} excludes the variables from the projection).
#'   Regressors not named in a differenced specification are projected
#'   with all available leads (first differences in the fixed-effects
#'   model, levels in the random-effects model).
#' @param omit names of regressors excluded from the initial-observations
#'   projection.
#' @param stationary logical; impose the stationarity restrictions. In the
#'   fixed-effects model the intercept of the initial-observations
#'   equation is zero and, without time-varying regressors, \eqn{\omega =
#'   2/(1+\lambda)}. In the random-effects model the covariance of the
#'   initial observations with the unit-specific effect equals
#'   \eqn{\sigma^2_u/(1-\lambda)}; without time-varying regressors (and
#'   with the default projection) the initial-observations coefficients
#'   equal their long-run values and \eqn{\sigma^2_{e0} = \sigma^2_u/(1-\lambda)^2
#'   + \sigma^2_e/(1-\lambda^2)}; without a constant term the intercept of
#'   the initial-observations equation is zero.
#' @param effects logical; with \code{FALSE} the unit-specific error
#'   component of the random-effects model is dropped.
#' @param constant logical; include a constant term.
#' @param vce \code{"oim"} (observed information), \code{"opg"} (outer
#'   product of the gradients) or \code{"robust"} (sandwich, clustered by
#'   unit).
#' @param tol convergence tolerance.
#'
#' @return An object of class \code{"xtdpdbias"}; \code{coefficients} and
#'   \code{vcov} contain the model coefficients and \code{params} and
#'   \code{vcov_params} all quasi-maximum likelihood parameter estimates.
#'
#' @references
#' Bhargava, A. and Sargan, J. D. (1983). Estimating dynamic random effects
#' models from panel data covering short time periods. \emph{Econometrica},
#' 51(6), 1635--1659. \doi{10.2307/1912110}
#'
#' Hsiao, C., Pesaran, M. H. and Tahmiscioglu, A. K. (2002). Maximum
#' likelihood estimation of fixed effects dynamic panel data models
#' covering short time periods. \emph{Journal of Econometrics}, 109(1),
#' 107--150. \doi{10.1016/S0304-4076(01)00143-9}
#'
#' Kripfganz, S. (2016). Quasi-maximum likelihood estimation of linear
#' dynamic short-T panel-data models. \emph{The Stata Journal}, 16(4),
#' 1013--1038. \doi{10.1177/1536867X1601600411}
#'
#' @examples
#' data(abdata)
#' xtdpdqml(n ~ w + k, data = abdata, index = c("id", "year"))
#' @export
xtdpdqml <- function(formula, data, index, model = c("fe", "re"),
                     projection = NULL, omit = character(0), stationary = FALSE,
                     effects = TRUE, constant = TRUE,
                     vce = c("oim", "opg", "robust"), tol = 1e-10) {
  cl <- match.call()
  model <- match.arg(model); vce <- match.arg(vce)
  d <- .panel_prepare(data, index)
  id <- d[[index[1L]]]; tt <- d[[index[2L]]]
  y <- .lhs_vector(formula, d)
  X <- .rhs_matrix(formula, d)
  dep <- .depname(formula)
  ## sample: consecutive non-missing observations, no gaps
  touse <- stats::complete.cases(y, X)
  okunit <- tapply(seq_along(y), id, function(r) {
    r <- r[touse[r]]
    length(r) >= 3L && all(diff(tt[r]) == 1)
  })
  if (any(!okunit)) message("note: ", sum(!okunit),
    " units dropped due to gaps or an insufficient number of observations")
  touse <- touse & as.logical(okunit[as.character(id)])
  yfull <- y; Xfull <- X; idfull <- id; ttfull <- tt; orow <- d$.row[touse]
  y <- y[touse]; X <- X[touse, , drop = FALSE]; id <- id[touse]; tt <- tt[touse]
  idx <- split(seq_along(y), factor(id, levels = unique(id)))
  Tl <- lengths(idx)                       # levels observations per unit
  Tstar <- min(Tl) - 1L                    # shortest number of model periods
  kx <- ncol(X); xn <- colnames(X)
  ## projection variables and leads
  pspec <- .qml_pspec(projection, omit, xn, model)
  if (model == "fe") {
    res <- .qml_fe(y, X, idx, Tstar, pspec, stationary, constant, vce, dep, tol)
  } else if (!stationary) {
    res <- .qml_re(y, X, idx, Tstar, pspec, effects, constant, vce, dep, tol)
  } else {
    tvx <- if (kx) vapply(seq_len(kx), function(j)
      any(abs(X[, j] - stats::ave(X[, j], id)) > 1e-12), logical(1)) else logical(0)
    dflt <- is.null(projection) && !length(omit)
    stat <- if (any(tvx) || !dflt) 2L else 1L
    res <- .qml_re_stat(y, X, idx, Tstar, pspec, effects, constant, vce, dep, tol, stat)
  }
  res$panel <- .qml_panel(res, model, stationary, vce, d, orow, idx, yfull, Xfull,
                          idfull, ttfull, dep, which(touse))
  res$cmd <- "xtdpdqml"
  res$call <- cl; res$depvar <- dep; res$ngroups <- length(idx)
  res$method <- if (model == "fe") "QML, fixed effects (Hsiao, Pesaran and Tahmiscioglu)" else
    "QML, random effects (Bhargava and Sargan)"
  res$se_type <- vce
  class(res) <- "xtdpdbias"
  res
}

## Projection specifications: the default (all regressors with all
## leads; first differences in the fixed-effects model) for regressors not
## named in a differenced specification, followed by the user's
## specifications in their order (as in the Stata command).
.qml_pspec <- function(projection, omit, xn, model) {
  if (!is.null(projection) && !is.list(projection[[1L]])) projection <- list(projection)
  named <- character(0); user <- list()
  for (sp in projection) {
    if (is.null(sp$vars)) stop("each projection specification needs 'vars'", call. = FALSE)
    bad <- setdiff(sp$vars, xn)
    if (length(bad)) stop("projection variable '", bad[1L], "' is not a regressor", call. = FALSE)
    dif <- if (model == "fe") !isFALSE(sp$difference) else TRUE
    om <- isTRUE(sp$omit)
    if (dif || om) named <- c(named, sp$vars)
    if (!om) for (v in sp$vars)
      user[[length(user) + 1L]] <- list(var = v, leads = if (is.null(sp$leads)) Inf else sp$leads,
                                        level = model == "fe" && !dif)
  }
  out <- list()
  for (v in setdiff(xn, c(named, omit)))
    out[[length(out) + 1L]] <- list(var = v, leads = Inf, level = FALSE)
  c(out, Filter(function(e) !(e$var %in% omit), user))
}

## Build the projection regressors of the initial observation of a unit.
## Xu: first differences (fixed effects, offset 0) or levels (random
## effects, offset 1); Xl: levels (fixed effects, for level projections).
.qml_proj <- function(Xu, pspec, Tstar, offset, prefix, Xl = NULL) {
  out <- numeric(0); nm <- character(0)
  lead <- function(s) if (s == 1) "F" else paste0("F", s)
  for (sp in pspec) {
    nl <- min(sp$leads, Tstar - 1L + offset)
    if (isTRUE(sp$level)) {
      out <- c(out, Xl[1L, sp$var]); nm <- c(nm, paste0("L.", sp$var))
      for (s in 0:nl) {
        out <- c(out, Xl[2L + s, sp$var])
        nm <- c(nm, if (s == 0) sp$var else paste0(lead(s), ".", sp$var))
      }
      next
    }
    for (s in 0:nl) {
      out <- c(out, Xu[1L + s, sp$var])
      nm <- c(nm, if (s == 0) paste0(prefix, sp$var) else
        paste0(lead(s), if (nzchar(prefix)) prefix else ".", sp$var))
    }
  }
  names(out) <- nm
  out
}

## ------------------------------------------------------------------
## Fixed effects: transformed likelihood
## ------------------------------------------------------------------
.qml_fe <- function(y, X, idx, Tstar, pspec, stationary, constant, vce, dep, tol) {
  kx <- ncol(X)
  units <- lapply(idx, function(r) {
    dy <- diff(y[r]); dX <- diff(X[r, , drop = FALSE])
    list(dy = dy, dX = dX, T = length(dy), lev = r, Xl = X[r, , drop = FALSE])
  })
  pj <- function(u) .qml_proj(u$dX, pspec, Tstar, 0L, "D.", u$Xl)
  pn <- names(pj(units[[1L]]))
  P <- t(vapply(units, pj, numeric(length(pn))))
  if (length(pn) == 0L) P <- matrix(0, length(units), 0L)
  if (!is.matrix(P)) P <- matrix(P, nrow = length(units))
  colnames(P) <- pn
  P <- cbind("(Intercept)" = 1, P)
  keep <- .keep_independent(P)
  P <- P[, keep, drop = FALSE]
  P <- if (stationary) P[, -1L, drop = FALSE] else cbind(P[, -1L, drop = FALSE], "(Intercept)" = 1)
  ## drop model regressors without variation in differences
  dXall <- do.call(rbind, lapply(units, `[[`, "dX"))
  xkeep <- if (kx) which(apply(dXall, 2L, function(v) any(abs(v) > 1e-12))) else integer(0)
  if (kx && length(xkeep) < kx) {
    message("note: regressor(s) without time variation omitted: ",
            paste(colnames(X)[-xkeep], collapse = ", "))
    X <- X[, xkeep, drop = FALSE]; kx <- ncol(X)
    units <- lapply(units, function(u) { u$dX <- u$dX[, xkeep, drop = FALSE]; u })
  }
  np <- ncol(P)
  for (i in seq_along(units)) units[[i]]$p <- P[i, ]
  K <- 1L + kx + np
  noX <- kx == 0L
  restr_omega <- stationary && noX
  ## design: r = z - Z gamma
  build <- function(lam_fixed = NULL) lapply(units, function(u) {
    T <- u$T
    Z <- matrix(0, T, K)
    Z[1L, 1L + kx + seq_len(np)] <- u$p
    if (T > 1L) {
      Z[2:T, 1L] <- u$dy[1:(T - 1L)]
      if (kx) Z[2:T, 1L + seq_len(kx)] <- u$dX[2:T, , drop = FALSE]
    }
    list(z = u$dy, Z = Z, T = T)
  })
  des <- build()
  Ts <- vapply(des, `[[`, 1L, "T")
  Omega <- function(T, om) {
    O <- diag(2, T); O[1L, 1L] <- om
    if (T > 1L) { O[cbind(1:(T - 1L), 2:T)] <- -1; O[cbind(2:T, 1:(T - 1L))] <- -1 }
    O
  }
  ## concentrated log likelihood in omega (and lambda if omega restricted)
  gls <- function(om, lam = NULL) {
    A <- 0; v <- 0
    Oi <- lapply(sort(unique(Ts)), function(T) solve(Omega(T, om))); names(Oi) <- sort(unique(Ts))
    for (dd in des) {
      Z <- dd$Z; z <- dd$z
      if (!is.null(lam)) { z <- z - lam * Z[, 1L]; Z <- Z[, -1L, drop = FALSE] }
      O <- Oi[[as.character(dd$T)]]
      A <- A + crossprod(Z, O %*% Z); v <- v + crossprod(Z, O %*% z)
    }
    g <- if (length(v)) drop(solve(A, v)) else numeric(0)
    q <- 0
    for (dd in des) {
      Z <- dd$Z; z <- dd$z
      if (!is.null(lam)) { z <- z - lam * Z[, 1L]; Z <- Z[, -1L, drop = FALSE] }
      r <- if (length(g)) z - Z %*% g else z
      q <- q + drop(crossprod(r, Oi[[as.character(dd$T)]] %*% r))
    }
    list(g = g, s2 = q / sum(Ts))
  }
  loglik <- function(par) {
    lam <- par[1L]; om <- if (restr_omega) 2 / (1 + lam) else par[length(par)]
    s2 <- par[K + 1L]
    if (s2 <= 0 || any(1 + Ts * (om - 1) <= 0)) return(-Inf)
    g <- par[seq_len(K)]
    tot <- 0
    for (dd in des) {
      r <- dd$z - dd$Z %*% g
      tot <- tot - dd$T / 2 * log(2 * pi * s2) - 0.5 * log(1 + dd$T * (om - 1)) -
        drop(crossprod(r, solve(Omega(dd$T, om), r))) / (2 * s2)
    }
    tot
  }
  ## per-unit scores (analytic)
  scores <- function(par) {
    lam <- par[1L]; om <- if (restr_omega) 2 / (1 + lam) else par[length(par)]
    s2 <- par[K + 1L]; g <- par[seq_len(K)]
    t(vapply(des, function(dd) {
      T <- dd$T; O <- Omega(T, om); Oi <- solve(O)
      r <- drop(dd$z - dd$Z %*% g); a <- drop(Oi %*% r)
      sg <- drop(crossprod(dd$Z, a)) / s2
      ss <- -T / (2 * s2) + sum(r * a) / (2 * s2^2)
      so <- -T / (2 * (1 + T * (om - 1))) + a[1L]^2 / (2 * s2)
      if (restr_omega) {
        sg[1L] <- sg[1L] + so * (-2 / (1 + lam)^2)
        c(sg, ss)
      } else c(sg, ss, so)
    }, numeric(K + 1L + !restr_omega)))
  }
  ## maximise
  if (restr_omega) {
    f_lam <- function(lam) { gg <- gls(2 / (1 + lam), lam); tot <- loglik(c(lam, gg$g, gg$s2)); if (is.finite(tot)) tot else -1e300 }
    o <- stats::optimize(f_lam, c(-0.99, 3), maximum = TRUE, tol = 1e-12)
    lam <- o$maximum; gg <- gls(2 / (1 + lam), lam)
    par <- c(lam, gg$g, gg$s2)
  } else {
    lo <- 1 - 1 / max(Ts) + 1e-8
    f_om <- function(om) { gg <- gls(om); tot <- loglik(c(gg$g, gg$s2, om)); if (is.finite(tot)) tot else -1e300 }
    o <- stats::optimize(f_om, c(lo, lo + 50), maximum = TRUE, tol = 1e-12)
    om <- o$maximum; gg <- gls(om)
    par <- c(gg$g, gg$s2, om)
  }
  par <- .qml_newton(par, loglik, scores, tol)
  H <- .qml_hess(par, scores)
  S <- scores(par)
  V <- switch(vce, oim = solve(-H), opg = solve(crossprod(S)),
              robust = { Hi <- solve(-H); Hi %*% crossprod(S) %*% Hi })
  pnames <- c(paste0("LD.", dep), if (kx) paste0("D.", colnames(X)), if (np) paste0("initobs:", colnames(P)),
              "sigma2e", if (!restr_omega) "omega")
  names(par) <- pnames; dimnames(V) <- list(pnames, pnames)
  if (restr_omega) {
    gr <- c(-2 / (1 + par[1L])^2, rep(0, length(par) - 1L))
    vo <- drop(t(gr) %*% V %*% gr); co <- drop(V %*% gr)
    V <- rbind(cbind(V, co), c(co, vo)); par <- c(par, omega = 2 / (1 + par[1L]))
    pnames <- c(pnames, "omega"); dimnames(V) <- list(pnames, pnames)
  }
  ## main coefficients in levels, with the two-stage constant term
  km <- 1L + kx
  b <- par[seq_len(km)]; Vb <- V[seq_len(km), seq_len(km), drop = FALSE]
  mn <- c(paste0("L.", dep), colnames(X))
  if (constant) {
    ly <- unlist(lapply(units, function(u) y[u$lev][-length(u$lev)]))
    yy <- unlist(lapply(units, function(u) y[u$lev][-1L]))
    XX <- do.call(rbind, lapply(units, function(u) X[u$lev[-1L], , drop = FALSE]))
    res <- yy - b[1L] * ly - drop(XX %*% b[-1L])
    cc <- mean(res)
    dbar <- c(mean(ly), colMeans(XX))
    gid <- rep(seq_along(units), Ts)
    n <- length(res)
    ## two-stage variance: second-stage (clustered) variance plus the
    ## propagated first-stage variance
    sr <- rowsum(res - cc, gid)[, 1L] / n
    ## influence of the first stage on the second stage (Murphy-Topel)
    Am <- solve(-H)[seq_len(km), , drop = FALSE]
    cs <- drop(Am %*% crossprod(S, sr))
    vc <- sum(sr^2) - 2 * sum(dbar * cs) + drop(t(dbar) %*% Vb %*% dbar)
    cvb <- cs - drop(Vb %*% dbar)
    b <- c(b, cc)
    Vb <- rbind(cbind(Vb, cvb), c(cvb, vc))
    mn <- c(mn, "(Intercept)")
  }
  names(b) <- mn; dimnames(Vb) <- list(mn, mn)
  ## equation-level scores for every observation (not under stationarity)
  osc <- NULL
  if (!restr_omega) {
    s2 <- par[K + 1L]; om <- par[length(par)]; g <- par[seq_len(K)]
    osc <- do.call(rbind, lapply(des, function(dd) {
      T <- dd$T; O <- Omega(T, om)
      r <- drop(dd$z - dd$Z %*% g); a <- drop(solve(O, r))
      ## observation-level split of the quadratic form through the
      ## factorisation Omega = U U' with U upper triangular (as in Stata)
      J <- diag(T)[T:1, , drop = FALSE]
      U <- J %*% t(chol(J %*% O %*% J)) %*% J
      v <- backsolve(U, r)
      cbind(c(0, a[-1L]) / s2, c(a[1L], rep(0, T - 1L)) / s2,
            -1 / (2 * s2) + v^2 / (2 * s2^2),
            -1 / (2 * (1 + T * (om - 1))) + c(a[1L]^2 / (2 * s2), rep(0, T - 1L)))
    }))
    colnames(osc) <- c("model", "initobs", "sigma2e", "omega")
  }
  list(coefficients = b, vcov = Vb, params = par, vcov_params = V,
       loglik = as.numeric(loglik(par)), nobs = sum(Ts), model = "fe",
       obs_scores = osc, unit_scores = S, vcov_mb = solve(-H), K = K, kmod = km)
}

## Hessian from central differences of the analytic scores, with steps
## proportional to the size of each parameter and Richardson extrapolation
.qml_hess <- function(par, scores, h = 1e-4) {
  k <- length(par); H <- matrix(0, k, k)
  cd <- function(j, step) {
    e <- rep(0, k); e[j] <- step
    (colSums(scores(par + e)) - colSums(scores(par - e))) / (2 * step)
  }
  for (j in seq_len(k)) {
    st <- h * max(abs(par[j]), 1e-3)
    H[, j] <- (4 * cd(j, st / 2) - cd(j, st)) / 3
  }
  (H + t(H)) / 2
}

.qml_newton <- function(par, loglik, scores, tol, maxit = 100L) {
  f0 <- loglik(par)
  for (it in seq_len(maxit)) {
    g <- colSums(scores(par))
    H <- .qml_hess(par, scores)
    st <- tryCatch(-solve(H, g), error = function(e) rep(0, length(par)))
    step <- 1
    repeat {
      p1 <- par + step * st; f1 <- loglik(p1)
      if (is.finite(f1) && f1 >= f0 - 1e-12 * abs(f0)) break
      step <- step / 2
      if (step < 1e-10) { p1 <- par; f1 <- f0; break }
    }
    par <- p1; f0 <- f1
    if (max(abs(step * st)) < tol) break
  }
  par
}

## ------------------------------------------------------------------
## Random effects: Bhargava and Sargan (1983)
## ------------------------------------------------------------------
.qml_re <- function(y, X, idx, Tstar, pspec, effects, constant, vce, dep, tol) {
  kx <- ncol(X)
  pn <- if (length(pspec)) names(.qml_proj(X[idx[[1L]], , drop = FALSE], pspec, Tstar, 1L, "")) else character(0)
  P <- if (length(pspec)) t(vapply(idx, function(r) .qml_proj(X[r, , drop = FALSE], pspec, Tstar, 1L, ""),
                                   numeric(length(pn)))) else matrix(0, length(idx), 0L)
  if (!is.matrix(P)) P <- matrix(P, nrow = length(idx))
  colnames(P) <- pn
  P <- cbind("(Intercept)" = 1, P)
  keep <- .keep_independent(P)
  P <- P[, keep, drop = FALSE]
  P <- cbind(P[, -1L, drop = FALSE], "(Intercept)" = 1)
  np <- ncol(P)
  kc <- as.integer(constant)
  K <- 1L + kx + kc + np
  des <- lapply(seq_along(idx), function(i) {
    r <- idx[[i]]; T <- length(r) - 1L
    Z <- matrix(0, T + 1L, K)
    Z[1L, 1L + kx + kc + seq_len(np)] <- P[i, ]
    Z[-1L, 1L] <- y[r[-length(r)]]
    if (kx) Z[-1L, 1L + seq_len(kx)] <- X[r[-1L], , drop = FALSE]
    if (kc) Z[-1L, 1L + kx + 1L] <- 1
    list(z = y[r], Z = Z, T = T)
  })
  Ts <- vapply(des, `[[`, 1L, "T")
  Sig <- function(T, psi) {
    su <- psi[1L]; se <- psi[2L]; s0 <- psi[3L]; ph <- psi[4L]
    S <- matrix(su, T + 1L, T + 1L) + diag(se, T + 1L)
    S[1L, ] <- S[, 1L] <- ph * s0
    S[1L, 1L] <- s0
    S
  }
  dSig <- function(T, psi) {
    n <- T + 1L; s0 <- psi[3L]; ph <- psi[4L]
    A <- matrix(1, n, n); A[1L, ] <- A[, 1L] <- 0
    B <- diag(1, n); B[1L, 1L] <- 0
    C <- matrix(0, n, n); C[1L, ] <- C[, 1L] <- ph; C[1L, 1L] <- 1
    D <- matrix(0, n, n); D[1L, ] <- D[, 1L] <- s0; D[1L, 1L] <- 0
    list(A, B, C, D)
  }
  full_psi <- function(v) if (effects) v else c(0, v[1L], v[2L], 0)
  npsi <- if (effects) 4L else 2L
  gls <- function(psi) {
    A <- 0; v <- 0
    uT <- sort(unique(Ts))
    Si <- lapply(uT, function(T) {
      S <- Sig(T, psi)
      ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
      if (!all(is.finite(ev)) || min(ev) <= 1e-10 * max(abs(ev))) return(NULL)
      tryCatch(solve(S), error = function(e) NULL)
    })
    if (any(vapply(Si, is.null, TRUE))) return(NULL)
    names(Si) <- uT
    for (dd in des) {
      O <- Si[[as.character(dd$T)]]
      A <- A + crossprod(dd$Z, O %*% dd$Z); v <- v + crossprod(dd$Z, O %*% dd$z)
    }
    drop(solve(A, v))
  }
  loglik <- function(par) {
    g <- par[seq_len(K)]; psi <- full_psi(par[K + seq_len(npsi)])
    tot <- 0
    for (T in sort(unique(Ts))) {
      S <- Sig(T, psi)
      ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
      if (any(ev <= 0)) return(-Inf)
    }
    for (dd in des) {
      S <- Sig(dd$T, psi); r <- dd$z - dd$Z %*% g
      tot <- tot - (dd$T + 1) / 2 * log(2 * pi) - 0.5 * determinant(S)$modulus -
        0.5 * drop(crossprod(r, solve(S, r)))
    }
    as.numeric(tot)
  }
  scores <- function(par) {
    g <- par[seq_len(K)]; psi <- full_psi(par[K + seq_len(npsi)])
    t(vapply(des, function(dd) {
      S <- Sig(dd$T, psi); Si <- solve(S)
      r <- drop(dd$z - dd$Z %*% g); a <- drop(Si %*% r)
      sg <- drop(crossprod(dd$Z, a))
      dS <- dSig(dd$T, psi)
      sp <- vapply(dS, function(Dk) 0.5 * (drop(t(a) %*% Dk %*% a) - sum(Si * Dk)), 1)
      c(sg, if (effects) sp else sp[2:3])
    }, numeric(K + npsi)))
  }
  conc <- function(v) {
    psi <- full_psi(c(exp(v[1L:(npsi - effects * 1L)]), if (effects) v[npsi]))
    if (effects) psi <- c(exp(v[1:3]), v[4])
    g <- gls(psi); if (is.null(g)) return(-1e300)
    ll <- loglik(c(g, if (effects) psi else psi[2:3]))
    if (is.finite(ll)) ll else -1e300
  }
  ## starting values from pooled least squares
  Zall <- do.call(rbind, lapply(des, function(d) d$Z[-1L, , drop = FALSE]))
  zall <- unlist(lapply(des, function(d) d$z[-1L]))
  b0 <- qr.solve(Zall[, 1L:(1L + kx + kc), drop = FALSE], zall)
  res <- zall - Zall[, 1L:(1L + kx + kc), drop = FALSE] %*% b0
  P0 <- vapply(des, function(d) d$z[1L], 1)
  pi0 <- qr.solve(P, P0); r0 <- P0 - P %*% pi0
  vr <- stats::var(drop(res)); v0r <- stats::var(drop(r0))
  um <- tapply(drop(res), rep(seq_along(des), Ts), mean)
  su0 <- max(stats::var(um) - vr / mean(Ts), vr / 10)
  starts <- if (effects) list(c(log(su0), log(max(vr - su0, vr / 10)), log(v0r), 0),
                              c(log(vr / 2), log(vr / 2), log(v0r), 0.2),
                              c(log(vr / 4), log(vr * 0.75), log(v0r), 0.5)) else
    list(c(log(vr), log(v0r)))
  best <- NULL
  for (st in starts) {
    o <- stats::optim(st, function(v) -conc(v), method = "Nelder-Mead",
                      control = list(maxit = 3000, reltol = 1e-12))
    o <- stats::optim(o$par, function(v) -conc(v), method = "BFGS",
                      control = list(maxit = 2000, reltol = 1e-15))
    if (is.null(best) || o$value < best$value) best <- o
  }
  o <- best
  psi <- if (effects) c(exp(o$par[1:3]), o$par[4]) else c(0, exp(o$par), 0)
  g <- gls(psi)
  par <- c(g, if (effects) psi else psi[2:3])
  par <- .qml_newton(par, loglik, scores, tol)
  H <- .qml_hess(par, scores)
  S <- scores(par)
  V <- switch(vce, oim = solve(-H), opg = solve(crossprod(S)),
              robust = { Hi <- solve(-H); Hi %*% crossprod(S) %*% Hi })
  mn <- c(paste0("L.", dep), colnames(X), if (constant) "(Intercept)")
  pnames <- c(mn, paste0("initobs:", colnames(P)),
              if (effects) c("sigma2u", "sigma2e", "sigma2e0", "phi") else c("sigma2e", "sigma2e0"))
  names(par) <- pnames; dimnames(V) <- list(pnames, pnames)
  km <- length(mn)
  ## equation-level scores for every observation
  g <- par[seq_len(K)]; psi <- full_psi(par[K + seq_len(npsi)])
  ## observation-level split (as in Stata): the initial observation
  ## contributes its marginal likelihood and the shift of the conditional
  ## mean; the later observations the likelihood conditional on it, with
  ## covariance (sigma2u - phi^2 sigma2e0) J + sigma2e I, split by period
  osc <- do.call(rbind, lapply(des, function(dd) {
    T <- dd$T; S <- Sig(T, psi)
    r <- drop(dd$z - dd$Z %*% g); a <- drop(solve(S, r))
    su <- psi[1L]; se <- psi[2L]; s0 <- psi[3L]; ph <- psi[4L]
    r0 <- r[1L]; e <- r[-1L] - ph * r0
    Sc <- matrix(su - ph^2 * s0, T, T) + diag(se, T); Sci <- solve(Sc)
    b <- drop(Sci %*% e)
    dc <- -0.5 * sum(Sci) / T + 0.5 * e * drop(Sci %*% rep(sum(b), T))
    dv <- -0.5 * sum(diag(Sci)) / T + 0.5 * e * drop(Sci %*% b)
    out <- cbind(c(0, a[-1L]), c(a[1L], rep(0, T)),
                 c(0, dc), c(0, dv),
                 c(-1 / (2 * s0) + r0^2 / (2 * s0^2), -ph^2 * dc),
                 c(r0 * sum(b), -2 * ph * s0 * dc))
    if (effects) out else out[, c(1L, 2L, 4L, 5L), drop = FALSE]
  }))
  colnames(osc) <- c("model", "initobs", if (effects) c("sigma2u", "sigma2e", "sigma2e0", "phi") else
    c("sigma2e", "sigma2e0"))
  list(coefficients = par[seq_len(km)], vcov = V[seq_len(km), seq_len(km), drop = FALSE],
       params = par, vcov_params = V, loglik = loglik(par),
       nobs = sum(Ts + 1L), model = "re", obs_scores = osc, unit_scores = S,
       vcov_mb = solve(-H), K = K, kmod = km)
}

## ------------------------------------------------------------------
## Random effects under stationarity
## ------------------------------------------------------------------
## stat = 2: cov(initial observations, u_i) = sigma2u / (1 - lambda), i.e.
##   phi = sigma2u / ((1 - lambda) sigma2e0);
## stat = 1 (no time-varying regressors, default projection): in addition
##   the initial-observations coefficients equal (beta, c) / (1 - lambda) and
##   sigma2e0 = sigma2u / (1 - lambda)^2 + sigma2e / (1 - lambda^2).
## Without a constant term the initial-observations intercept is zero.
.qml_re_stat <- function(y, X, idx, Tstar, pspec, effects, constant, vce, dep, tol, stat) {
  kx <- ncol(X); kc <- as.integer(constant)
  if (stat == 2L) {
    pn <- if (length(pspec)) names(.qml_proj(X[idx[[1L]], , drop = FALSE], pspec, Tstar, 1L, "")) else character(0)
    P <- if (length(pspec)) t(vapply(idx, function(r) .qml_proj(X[r, , drop = FALSE], pspec, Tstar, 1L, ""),
                                     numeric(length(pn)))) else matrix(0, length(idx), 0L)
    if (!is.matrix(P)) P <- matrix(P, nrow = length(idx))
    colnames(P) <- pn
    if (constant) {
      P <- cbind("(Intercept)" = 1, P)
      P <- P[, .keep_independent(P), drop = FALSE]
      P <- cbind(P[, -1L, drop = FALSE], "(Intercept)" = 1)
    } else if (ncol(P)) {
      P <- P[, .keep_independent(P), drop = FALSE]
    }
  } else {
    ## long-run restrictions: the initial observation depends on the
    ## (time-invariant) regressors and the constant through (beta, c)/(1-lambda)
    P <- cbind(X[vapply(idx, `[`, 1L, 1L), , drop = FALSE], if (constant) "(Intercept)" = 1)
  }
  np <- ncol(P)
  K <- 1L + kx + kc + np
  des <- lapply(seq_along(idx), function(i) {
    r <- idx[[i]]; T <- length(r) - 1L
    Z <- matrix(0, T + 1L, K)
    Z[1L, 1L + kx + kc + seq_len(np)] <- P[i, ]
    Z[-1L, 1L] <- y[r[-length(r)]]
    if (kx) Z[-1L, 1L + seq_len(kx)] <- X[r[-1L], , drop = FALSE]
    if (kc) Z[-1L, 1L + kx + 1L] <- 1
    list(z = y[r], Z = Z, T = T)
  })
  Ts <- vapply(des, `[[`, 1L, "T")
  Sig <- function(T, psi) {
    S <- matrix(psi[1L], T + 1L, T + 1L) + diag(psi[2L], T + 1L)
    S[1L, ] <- S[, 1L] <- psi[4L] * psi[3L]
    S[1L, 1L] <- psi[3L]
    S
  }
  dSig <- function(T, psi) {
    n <- T + 1L
    A <- matrix(1, n, n); A[1L, ] <- A[, 1L] <- 0
    B <- diag(1, n); B[1L, 1L] <- 0
    C <- matrix(0, n, n); C[1L, ] <- C[, 1L] <- psi[4L]; C[1L, 1L] <- 1
    D <- matrix(0, n, n); D[1L, ] <- D[, 1L] <- psi[3L]; D[1L, 1L] <- 0
    list(A, B, C, D)
  }
  ## free parameters: lambda, beta, c, [pi (stat 2)], [su], se, [s0 (stat 2)]
  nfl <- 1L + kx + kc + if (stat == 2L) np else 0L
  nv <- (if (effects) 1L else 0L) + 1L + (if (stat == 2L) 1L else 0L)
  full <- function(th) {
    lam <- th[1L]; lin <- th[seq_len(nfl)]
    v <- th[nfl + seq_len(nv)]
    su <- if (effects) v[1L] else 0
    se <- v[1L + effects]
    s0 <- if (stat == 2L) v[nv] else su / (1 - lam)^2 + se / (1 - lam^2)
    ph <- if (effects) su / ((1 - lam) * s0) else 0
    g <- if (stat == 2L) lin else c(lin, lin[-1L] / (1 - lam))
    list(g = g, psi = c(su, se, s0, ph))
  }
  ll_full <- function(g, psi) {
    tot <- 0
    for (T in sort(unique(Ts))) {
      ev <- eigen(Sig(T, psi), symmetric = TRUE, only.values = TRUE)$values
      if (any(!is.finite(ev)) || any(ev <= 0)) return(-Inf)
    }
    for (dd in des) {
      S <- Sig(dd$T, psi); r <- dd$z - dd$Z %*% g
      tot <- tot - (dd$T + 1) / 2 * log(2 * pi) - 0.5 * determinant(S)$modulus -
        0.5 * drop(crossprod(r, solve(S, r)))
    }
    as.numeric(tot)
  }
  loglik <- function(th) { f <- full(th); if (any(!is.finite(f$psi))) -Inf else ll_full(f$g, f$psi) }
  sc_full <- function(g, psi) t(vapply(des, function(dd) {
    S <- Sig(dd$T, psi); Si <- solve(S)
    r <- drop(dd$z - dd$Z %*% g); a <- drop(Si %*% r)
    sp <- vapply(dSig(dd$T, psi), function(Dk) 0.5 * (drop(t(a) %*% Dk %*% a) - sum(Si * Dk)), 1)
    c(drop(crossprod(dd$Z, a)), sp)
  }, numeric(K + 4L)))
  ## analytic Jacobian of (g, psi) with respect to the free parameters
  jac <- function(th) {
    lam <- th[1L]; lin <- th[seq_len(nfl)]; v <- th[nfl + seq_len(nv)]
    p <- length(th); J <- matrix(0, K + 4L, p)
    J[seq_len(nfl), seq_len(nfl)] <- diag(nfl)
    iv <- nfl + seq_len(nv)                       # positions of the variances
    isu <- if (effects) iv[1L] else NA; ise <- iv[1L + effects]
    f <- full(th); su <- f$psi[1L]; s0 <- f$psi[3L]
    ds0 <- numeric(p)
    if (stat == 2L) {
      ds0[iv[nv]] <- 1
    } else {
      J[nfl + seq_len(np), 1L] <- lin[-1L] / (1 - lam)^2
      J[cbind(nfl + seq_len(np), 1L + seq_len(np))] <- 1 / (1 - lam)
      ds0[1L] <- 2 * su / (1 - lam)^3 + 2 * lam * f$psi[2L] / (1 - lam^2)^2
      if (effects) ds0[isu] <- 1 / (1 - lam)^2
      ds0[ise] <- 1 / (1 - lam^2)
    }
    if (effects) J[K + 1L, isu] <- 1
    J[K + 2L, ise] <- 1
    J[K + 3L, ] <- ds0
    if (effects) {
      dph <- -su / ((1 - lam) * s0^2) * ds0
      dph[1L] <- dph[1L] + su / ((1 - lam)^2 * s0)
      dph[isu] <- dph[isu] + 1 / ((1 - lam) * s0)
      J[K + 4L, ] <- dph
    }
    J
  }
  scores <- function(th) { f <- full(th); sc_full(f$g, f$psi) %*% jac(th) }
  ## profile: given lambda and the variance parameters, GLS for the rest
  gls <- function(lam, v) {
    f <- full(c(lam, rep(0, nfl - 1L), v)); psi <- f$psi
    if (any(!is.finite(psi)) || psi[3L] <= 0) return(NULL)
    Si <- list()
    for (T in sort(unique(Ts))) {
      S <- Sig(T, psi)
      ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
      if (!all(is.finite(ev)) || min(ev) <= 1e-10 * max(abs(ev))) return(NULL)
      Si[[as.character(T)]] <- solve(S)
    }
    if (nfl == 1L) return(c(lam, v))
    A <- 0; b <- 0
    for (dd in des) {
      Z <- dd$Z; z <- dd$z - lam * Z[, 1L]
      Zr <- if (stat == 2L) Z[, -1L, drop = FALSE] else {
        Zm <- Z[, 1L + seq_len(kx + kc), drop = FALSE]
        Zm[1L, ] <- Z[1L, 1L + kx + kc + seq_len(np)] / (1 - lam)
        Zm
      }
      O <- Si[[as.character(dd$T)]]
      A <- A + crossprod(Zr, O %*% Zr); b <- b + crossprod(Zr, O %*% z)
    }
    out <- tryCatch(drop(solve(A, b)), error = function(e) NULL)
    if (is.null(out)) NULL else c(lam, out, v)
  }
  prof <- function(w) {
    th <- gls(w[1L], exp(w[-1L]))
    if (is.null(th)) return(1e300)
    ll <- loglik(th)
    if (is.finite(ll)) -ll else 1e300
  }
  ## starting values from the unrestricted random-effects estimates
  st <- tryCatch(.qml_re(y, X, idx, Tstar, pspec, effects, constant, "oim", dep, 1e-6)$params,
                 error = function(e) NULL)
  lam0 <- if (is.null(st)) 0.5 else min(max(st[1L], -0.9), 0.9)
  vv <- if (is.null(st)) c(if (effects) 0.1, 0.1, if (stat == 2L) 0.5) else {
    nv0 <- if (effects) 4L else 2L; pv <- st[length(st) - rev(seq_len(nv0)) + 1L]
    if (effects) c(pv[1L], pv[2L], if (stat == 2L) pv[3L]) else c(pv[1L], if (stat == 2L) pv[2L])
  }
  starts <- list(c(lam0, log(pmax(vv, 1e-6))), c(0.5, log(pmax(vv, 1e-6))),
                 c(lam0 / 2, log(pmax(vv, 1e-6) * 2)))
  best <- NULL
  for (s0 in starts) {
    o <- stats::optim(s0, prof, method = "Nelder-Mead", control = list(maxit = 4000, reltol = 1e-13))
    o <- stats::optim(o$par, prof, method = "BFGS", control = list(maxit = 2000, reltol = 1e-15))
    if (is.null(best) || o$value < best$value) best <- o
  }
  th <- gls(best$par[1L], exp(best$par[-1L]))
  th <- .qml_newton(th, loglik, scores, tol)
  H <- .qml_hess(th, scores)
  S <- scores(th)
  Vf <- switch(vce, oim = solve(-H), opg = solve(crossprod(S)),
               robust = { Hi <- solve(-H); Hi %*% crossprod(S) %*% Hi })
  J <- jac(th)
  f <- full(th)
  par <- c(f$g, f$psi)
  V <- J %*% Vf %*% t(J)
  mn <- c(paste0("L.", dep), colnames(X), if (constant) "(Intercept)")
  ion <- if (stat == 2L) colnames(P) else c(colnames(X), if (constant) "(Intercept)")
  pnames <- c(mn, if (length(ion)) paste0("initobs:", ion),
    "sigma2u", "sigma2e", "sigma2e0", "phi")
  keep <- if (effects) seq_along(par) else setdiff(seq_along(par), c(K + 1L, K + 4L))
  par <- par[keep]; V <- V[keep, keep, drop = FALSE]; pnames <- pnames[keep]
  names(par) <- pnames; dimnames(V) <- list(pnames, pnames)
  km <- length(mn)
  list(coefficients = par[seq_len(km)], vcov = V[seq_len(km), seq_len(km), drop = FALSE],
       params = par, vcov_params = V, loglik = loglik(th),
       nobs = sum(Ts + 1L), model = "re", stationary = TRUE)
}

## Quantities for predict() and serial_test() after xtdpdqml.
.qml_panel <- function(res, model, stationary, vce, d, orow, idx, y, X, id, tt, dep, tpos) {
  nd <- nrow(d); inv <- order(d$.row)
  b <- res$coefficients
  ly <- .lagk(y, id, tt, 1L)
  xn <- setdiff(names(b), c(paste0("L.", dep), "(Intercept)"))
  xb <- b[1L] * ly + if (length(xn)) drop(X[, xn, drop = FALSE] %*% b[xn]) else 0
  if ("(Intercept)" %in% names(b)) xb <- xb + b[["(Intercept)"]]
  rows_s <- if (model == "fe") unlist(lapply(idx, function(r) r[-1L])) else unlist(idx)
  P <- list(n = nd, id = id[inv], y = y[inv], xb = xb[inv], rows = orow[rows_s])
  ## first-differenced equation of the fixed-effects model
  dy <- .diff1(y, id, tt); dX <- if (length(xn)) apply(X[, xn, drop = FALSE], 2L, .diff1, id = id, tt = tt) else NULL
  if (!is.null(dX) && !is.matrix(dX)) dX <- matrix(dX, ncol = length(xn))
  ldy <- .lagk(dy, id, tt, 1L)
  lam <- res$params[[1L]]
  if (model == "fe") {
    bx <- res$params[1L + seq_along(xn)]
    dxb <- lam * ldy + if (length(xn)) drop(dX %*% bx) else 0
    P$dxb <- dxb[inv]; P$dy <- dy[inv]
  }
  if (!is.null(res$obs_scores)) {
    P$scores <- res$obs_scores
  }
  if (!stationary && !is.null(res$unit_scores)) {
    km <- res$kmod
    V0 <- if (vce == "robust") res$vcov_mb else res$vcov_params
    dimnames(V0) <- dimnames(res$vcov_params)
    mnames <- names(res$params)[seq_len(if (model == "fe") 1L + length(xn) else km)]
    us <- res$unit_scores; colnames(us) <- names(res$params)
    un <- as.character(names(idx))
    pos <- tpos[unlist(lapply(idx, function(r) r[-1L]))]
    if (model == "fe") {
      de <- (dy - dxb)[pos]
      dW <- cbind(ldy, dX)[pos, , drop = FALSE]
    } else {
      e <- (y - xb)
      ## idiosyncratic residual: the unit mean of y over all sample
      ## observations minus the mean of the prediction (as in Stata)
      fidx <- lapply(idx, function(r) tpos[r])
      u <- unlist(lapply(fidx, function(r) rep(mean(y[r]) - mean(xb[r], na.rm = TRUE), length(r))))
      eid <- rep(NA_real_, length(y)); eid[unlist(fidx)] <- e[unlist(fidx)] - u
      de <- .diff1(eid, id, tt)[pos]
      W <- cbind(ly, if (length(xn)) X[, xn, drop = FALSE], if ("(Intercept)" %in% names(b)) 1)
      dW <- apply(W, 2L, .diff1, id = id, tt = tt)
      if (!is.matrix(dW)) dW <- matrix(dW, ncol = ncol(W))
      dW <- dW[pos, , drop = FALSE]
    }
    dW[is.na(dW)] <- 0
    colnames(dW) <- mnames
    unit <- rep(un, lengths(idx) - 1L)
    P$serial <- list(de = de, dW = dW, unit = unit, robust = TRUE,
                     scores = us, sunit = un,
                     Vmb = V0[mnames, , drop = FALSE],
                     V = res$vcov_params[mnames, mnames, drop = FALSE])
  }
  P$differenced <- FALSE
  P
}
