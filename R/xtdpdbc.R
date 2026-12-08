#' Bias-corrected method of moments estimator for dynamic panel data
#'
#' Computes the bias-corrected method of moments estimator of Breitung,
#' Kripfganz and Hayakawa (2022) for the linear dynamic panel data model
#' \deqn{y_{it} = \sum_{l=1}^{p} \lambda_l y_{i,t-l} + x_{it}'\beta + \alpha_i + u_{it}}{y[it] = sum_l lambda_l y[i,t-l] + x[it]'beta + alpha[i] + u[it]}
#' with strictly exogenous regressors. The first-order conditions of the
#' within-groups estimator are corrected for their bias at the source,
#' which yields a just-identified nonlinear method of moments estimator
#' (fixed effects). Under a random-effects assumption for all or some of
#' the regressors, moment conditions for the model in levels are added and
#' the overidentified model is estimated by one-step or two-step GMM. The
#' computations follow the Stata command \code{xtdpdbc} (Kripfganz and
#' Breitung).
#'
#' The fixed-effects estimator is equivalent to the adjusted profile
#' likelihood estimator of Dhaene and Jochmans (2016) and, with one lag, to
#' the iterative estimator of Bun and Carree (2005). Because the moment
#' functions are nonlinear, several solutions exist; at the correct
#' solution all eigenvalues of the gradient of the moment functions are
#' negative (the maximum eigenvalue, divided by the number of units, is
#' reported as \code{maxeig}). If this is not the case, the optimisation is
#' restarted from random initial values for the first autoregressive
#' coefficient (\code{reinit} times).
#'
#' Units with gaps are dropped, and each unit needs at least \eqn{2p+1}
#' consecutive observations.
#'
#' Variance options: \code{"robust"} is the sandwich estimator of Theorem
#' 1(i) of Breitung, Kripfganz and Hayakawa (2022) with the empirical
#' gradient of the moment functions, clustered by unit;
#' \code{"conventional"} is the same sandwich estimator. In Stata,
#' \code{vce(conventional)} and \code{vce(robust)} coincide for balanced
#' panels and for the two-step random-effects estimator; for unbalanced
#' panels the Stata command applies an undocumented modification of the
#' conventional estimator, so its standard errors can differ from these by
#' up to about one or two percent. \code{"unadjusted"} uses the variance of
#' the uncorrected estimator under homoskedasticity, with the expected
#' gradient (fixed effects and one-step), or \eqn{(G'WG)^{-1}} (two-step).
#' With \code{csd = TRUE} the variance is made robust to weak
#' cross-sectional dependence when the number of periods is large (section
#' 5): with \code{vce = "robust"} the moment contributions are clustered by
#' time period; with \code{vce = "conventional"} a time-invariant
#' cross-sectional covariance matrix of the residuals is used. This
#' requires a balanced panel and the fixed-effects model.
#'
#' @param formula a formula \code{y ~ x1 + x2}; lags of the dependent
#'   variable are added by the function.
#' @param data a data frame.
#' @param index character vector with the names of the unit and time
#'   variables.
#' @param model \code{"fe"} (fixed effects), \code{"re"} (random effects)
#'   or \code{"hybrid"}.
#' @param hybrid with \code{model = "hybrid"}, the names of the regressors
#'   that satisfy the random-effects assumption.
#' @param lags number of lags of the dependent variable.
#' @param teffects logical; add time dummies (the first period of the
#'   estimation sample is the base).
#' @param twostep logical; two-step GMM for the random-effects and hybrid
#'   models.
#' @param correction logical; \code{FALSE} gives the uncorrected
#'   estimator.
#' @param vce \code{"conventional"}, \code{"robust"} or \code{"unadjusted"}.
#' @param csd logical; variance robust to cross-sectional dependence
#'   (clustered by time period; balanced panels only).
#' @param small logical; small-sample degrees-of-freedom adjustment and
#'   \eqn{t} statistics.
#' @param constant logical; include a constant term.
#' @param start optional initial values for the coefficients.
#' @param reinit maximum number of random re-initialisations.
#' @param eigtol tolerance for the maximum eigenvalue.
#' @param tol convergence tolerance.
#' @param maxit maximum number of Gauss-Newton iterations.
#'
#' @return An object of class \code{"xtdpdbias"}; \code{overid} contains
#'   the Hansen test for the random-effects and hybrid models.
#'
#' @references
#' Breitung, J., Kripfganz, S. and Hayakawa, K. (2022). Bias-corrected
#' method of moments estimators for dynamic panel data models.
#' \emph{Econometrics and Statistics}, 24, 116--132.
#' \doi{10.1016/j.ecosta.2021.07.001}
#'
#' @examples
#' data(abdata)
#' xtdpdbc(n ~ w + k, data = abdata, index = c("id", "year"), vce = "robust")
#' \donttest{
#' xtdpdbc(n ~ w + k, data = abdata, index = c("id", "year"), model = "re")
#' }
#' @export
xtdpdbc <- function(formula, data, index, model = c("fe", "re", "hybrid"),
                    hybrid = NULL, lags = 1L, teffects = FALSE, twostep = TRUE,
                    correction = TRUE,
                    vce = c("conventional", "robust", "unadjusted"),
                    csd = FALSE, small = FALSE, constant = TRUE, start = NULL, reinit = 10L,
                    eigtol = 0, tol = 1e-12, maxit = 100L) {
  cl <- match.call()
  model <- match.arg(model); vce <- match.arg(vce)
  lags <- as.integer(lags)
  if (lags < 1L) stop("'lags' must be at least 1", call. = FALSE)
  if (model == "fe") twostep <- FALSE
  if (!correction && vce == "conventional") vce <- "unadjusted"
  d <- .panel_prepare(data, index)
  id <- d[[index[1L]]]; tt <- d[[index[2L]]]
  y <- .lhs_vector(formula, d)
  X <- .rhs_matrix(formula, d)
  dep <- .depname(formula)
  if (model == "hybrid") {
    if (is.null(hybrid) || !all(hybrid %in% colnames(X)))
      stop("'hybrid' must name regressors of the model", call. = FALSE)
    if (all(colnames(X) %in% hybrid)) model <- "re"
  }
  ## sample: consecutive non-missing y and X, at least 2p + 1 per unit
  touse <- stats::complete.cases(y, X)
  okunit <- tapply(seq_along(y), id, function(r) {
    r <- r[touse[r]]
    length(r) >= 2L * lags + 1L && all(diff(tt[r]) == 1)
  })
  touse <- touse & as.logical(okunit[as.character(id)])
  if (any(!okunit)) message("note: ", sum(!okunit),
    " units dropped due to gaps or an insufficient number of observations")
  L <- sapply(seq_len(lags), function(l) .lagk(y, id, tt, l))
  if (!is.matrix(L)) L <- matrix(L, ncol = lags)
  touse <- touse & stats::complete.cases(L)
  colnames(L) <- if (lags == 1L) paste0("L.", dep) else paste0("L", seq_len(lags), ".", dep)
  ## time effects
  if (teffects) {
    per <- sort(unique(tt[touse]))
    TD <- sapply(per[-1L], function(p) as.numeric(tt == p))
    if (!is.matrix(TD)) TD <- matrix(TD, ncol = length(per) - 1L)
    colnames(TD) <- paste0("year", per[-1L])
    X <- cbind(X, TD)
  }
  ys <- y[touse]; Ls <- L[touse, , drop = FALSE]; Xs <- X[touse, , drop = FALSE]
  ids <- id[touse]
  ## drop collinear and, for fixed effects, time-invariant regressors
  if (ncol(Xs)) {
    tinv <- vapply(seq_len(ncol(Xs)), function(j)
      all(abs(Xs[, j] - stats::ave(Xs[, j], ids)) < 1e-12), logical(1))
    re_vars <- if (model == "re") colnames(Xs) else if (model == "hybrid") c(hybrid, if (teffects) colnames(TD)) else character(0)
    drop <- tinv & !(colnames(Xs) %in% re_vars)
    if (any(drop)) {
      message("note: time-invariant regressor(s) omitted: ", paste(colnames(Xs)[drop], collapse = ", "))
      Xs <- Xs[, !drop, drop = FALSE]
    }
    Z0 <- cbind(Ls, Xs, if (constant) 1)
    keep <- .keep_independent(Z0)
    keepx <- keep[keep > lags & keep <= lags + ncol(Xs)] - lags
    if (!all(seq_len(lags) %in% keep))
      stop("the lagged dependent variable is collinear with the regressors", call. = FALSE)
    if (length(keepx) < ncol(Xs)) {
      message("note: collinear regressor(s) omitted: ",
              paste(colnames(Xs)[-keepx], collapse = ", "))
      Xs <- Xs[, keepx, drop = FALSE]
    }
  }
  re_idx <- if (model == "re") seq_len(ncol(Xs)) else if (model == "hybrid")
    which(colnames(Xs) %in% c(hybrid, if (teffects) colnames(TD))) else integer(0)
  dat <- .bc_data(ys, Ls, Xs, ids, tt[touse])
  K <- lags + ncol(Xs)
  if (csd && model != "fe")
    stop("'csd' is only available with model = \"fe\"", call. = FALSE)
  if (csd && length(unique(vapply(dat$units, `[[`, 1L, "T"))) > 1L)
    stop("'csd' requires a balanced panel", call. = FALSE)
  nmc <- c(colnames(Ls), colnames(Xs))
  ## initial values: within-groups estimator
  W <- cbind(Ls, Xs)
  Wd <- W - apply(W, 2L, function(v) stats::ave(v, ids))
  yd <- ys - stats::ave(ys, ids)
  th_fe <- drop(qr.solve(Wd, yd))
  th0 <- if (is.null(start)) th_fe else start[seq_len(K)]
  fit <- .bc_estimate(dat, th0, lags, re_idx, model, twostep, correction, constant,
                      reinit, eigtol, tol, maxit)
  th <- fit$theta
  V <- .bc_vcov(dat, fit, lags, re_idx, model, correction, constant, vce, csd)
  b <- fit$coef
  nm <- c(nmc, if (constant) "(Intercept)")
  names(b) <- nm; dimnames(V) <- list(nm, nm)
  N <- length(ys); Ng <- length(dat$units)
  df <- NULL
  if (small) {
    V <- Ng / (Ng - 1) * (N - 1) / (N - length(b)) * V
    df <- Ng - 1
  }
  overid <- NULL
  if (model != "fe") {
    q <- fit$nmom; k <- length(fit$theta_all)
    overid <- list(statistic = fit$J, df = q - k,
                   p.value = stats::pchisq(fit$J, q - k, lower.tail = FALSE))
  }
  ## quantities for predict(), serial_test() and hausman_test()
  a <- fit$args
  Wt <- if (model == "fe") .bc_W1(dat, lags, re_idx, constant) else fit$W
  G <- do.call(.bc_jac, c(list(dat, fit$theta_all), a))
  Cm <- do.call(.bc_obs_moments, c(list(dat, fit$theta_all), a))
  S <- -Cm %*% Wt %*% G
  colnames(S) <- nm
  Vmb <- .ginv(t(G) %*% Wt %*% G); dimnames(Vmb) <- list(nm, nm)
  Xall <- cbind(L, X[, colnames(Xs), drop = FALSE], if (constant) 1)
  xb_all <- drop(Xall %*% b)
  nd <- nrow(d); ord <- d$.row
  rows_s <- ord[touse]
  dsgn <- cbind(Ls, Xs, if (constant) 1); colnames(dsgn) <- nm
  pdat <- list(n = nd, id = id[order(ord)], y = y[order(ord)],
               xb = xb_all[order(ord)], rows = rows_s,
               sid = ids, stime = tt[touse], design = dsgn,
               scores = S, Vmb = Vmb)
  ## first-differenced residuals and regressors for serial_test()
  eid <- drop(ys - dsgn %*% b)
  first <- c(TRUE, ids[-1L] != ids[-length(ids)])
  de <- c(NA, diff(eid)); de[first] <- NA
  dW <- rbind(NA, diff(dsgn)); dW[first, ] <- 0
  dimnames(dW) <- list(NULL, nm)
  pdat$serial <- list(de = de, dW = dW, unit = as.character(ids),
                      robust = vce == "robust" || (model != "fe" && fit$twostep),
                      scores = S, sunit = as.character(ids), Vmb = Vmb,
                      V = V, sigma2 = fit$sigma2)
  structure(list(coefficients = b, vcov = V, nobs = N, ngroups = Ng,
                 sigma2 = fit$sigma2, maxeig = fit$maxeig, converged = fit$converged,
                 overid = overid, df = df, model = model, lags = lags,
                 depvar = dep, call = cl,
                 method = paste0("Bias-corrected MM (", model, if (model != "fe")
                   paste0(", ", if (twostep) "two-step" else "one-step"), ")"),
                 se_type = vce, cmd = "xtdpdbc", twostep = fit$twostep,
                 nmom = fit$nmom, panel = pdat),
            class = "xtdpdbias")
}

.bc_data <- function(ys, Ls, Xs, ids, tts = NULL) {
  f <- factor(ids, levels = unique(ids))
  idx <- split(seq_along(ys), f)
  units <- lapply(idx, function(r) {
    L <- Ls[r, , drop = FALSE]; X <- Xs[r, , drop = FALSE]; T <- length(r)
    list(y = ys[r], L = L, X = X, T = T, t = if (is.null(tts)) seq_len(T) else tts[r],
         Ld = L - rep(colMeans(L), each = T), Xd = X - rep(colMeans(X), each = T))
  })
  list(units = units, N = length(ys), uT = sort(unique(lengths(idx))))
}

## b_T^{(l)}(lambda), l = 1..p, and its Jacobian with respect to lambda.
.bc_bT <- function(lam, T) {
  p <- length(lam)
  v <- numeric(T)
  for (t in seq_len(T)) {
    s <- 1
    for (j in seq_len(p)) if (t - j >= 1L) s <- s + lam[j] * v[t - j]
    v[t] <- s
  }
  vapply(seq_len(p), function(l) -sum(v[seq_len(max(T - l, 0))]) / T^2, 1)
}

.bc_dbT <- function(lam, T, h = 1e-6) {
  p <- length(lam)
  out <- matrix(0, p, p)
  for (k in seq_len(p)) {
    e <- rep(0, p); e[k] <- h
    out[, k] <- (.bc_bT(lam + e, T) - .bc_bT(lam - e, T)) / (2 * h)
  }
  out
}

## Moment functions of all units (rows) at theta = (lambda, beta, cons).
.bc_moments <- function(dat, theta, p, re_idx, model, correction, constant) {
  lam <- theta[seq_len(p)]
  kx <- ncol(dat$units[[1L]]$X)
  beta <- theta[p + seq_len(kx)]
  cons <- if (constant) theta[p + kx + 1L] else 0
  uT <- dat$uT
  bt <- if (correction) lapply(uT, function(T) .bc_bT(lam, T)) else NULL
  if (!is.null(bt)) names(bt) <- uT
  t(vapply(dat$units, function(u) {
    e <- drop(u$y - u$L %*% lam - u$X %*% beta)
    T <- u$T
    ec <- e - mean(e)
    ma <- drop(crossprod(u$Ld, e))
    if (correction) {
      s2 <- sum(ec * e) / (T - 1)
      ma <- ma - T * bt[[as.character(T)]] * s2
    }
    mb <- drop(crossprod(u$Xd, e))
    v <- e - cons
    if (model == "fe") {
      c(ma, mb, if (constant) sum(v))
    } else {
      c(ma, mb, drop(crossprod(u$X[, re_idx, drop = FALSE], v)), if (constant) sum(v))
    }
  }, numeric(.bc_nmom(p, kx, re_idx, model, constant))))
}

.bc_nmom <- function(p, kx, re_idx, model, constant)
  p + kx + (if (model == "fe") 0L else length(re_idx)) + as.integer(constant)

.bc_jac <- function(dat, theta, ..., h = 1e-6) {
  g0 <- colSums(.bc_moments(dat, theta, ...))
  J <- matrix(0, length(g0), length(theta))
  for (k in seq_along(theta)) {
    e <- rep(0, length(theta)); e[k] <- h * max(1, abs(theta[k]))
    J[, k] <- (colSums(.bc_moments(dat, theta + e, ...)) -
               colSums(.bc_moments(dat, theta - e, ...))) / (2 * e[k])
  }
  J
}

## Weighting matrix of the one-step random-effects estimator.
.bc_W1 <- function(dat, p, re_idx, constant) {
  A <- 0
  for (u in dat$units) {
    T <- u$T
    Ld <- u$L - rep(colMeans(u$L), each = T)
    Xd <- u$X - rep(colMeans(u$X), each = T)
    Z <- cbind(Ld, Xd, u$X[, re_idx, drop = FALSE], if (constant) 1)
    A <- A + crossprod(Z)
  }
  .ginv(A)
}

.bc_gn <- function(dat, theta, W, args, tol, maxit) {
  conv <- FALSE
  obj <- function(th) { g <- colSums(do.call(.bc_moments, c(list(dat, th), args))); drop(t(g) %*% W %*% g) }
  f0 <- obj(theta)
  for (it in seq_len(maxit)) {
    G <- do.call(.bc_jac, c(list(dat, theta), args))
    g <- colSums(do.call(.bc_moments, c(list(dat, theta), args)))
    A <- t(G) %*% W
    st <- tryCatch(drop(-solve(A %*% G, A %*% g)), error = function(e) NULL)
    if (is.null(st) || any(!is.finite(st))) break
    step <- 1
    repeat {
      th1 <- theta + step * st
      f1 <- obj(th1)
      if (is.finite(f1) && f1 <= f0 + 1e-15 * abs(f0)) break
      step <- step / 2
      if (step < 1e-10) break
    }
    theta <- th1; f0 <- f1
    if (max(abs(step * st)) < tol || f0 < 1e-28) { conv <- TRUE; break }
  }
  list(theta = theta, f = f0, converged = conv)
}

.bc_estimate <- function(dat, th0, p, re_idx, model, twostep, correction, constant,
                         reinit, eigtol, tol, maxit) {
  kx <- ncol(dat$units[[1L]]$X)
  args <- list(p = p, re_idx = re_idx, model = model, correction = correction,
               constant = constant)
  ## constant term starting value
  cons0 <- if (constant) {
    mean(unlist(lapply(dat$units, function(u)
      u$y - u$L %*% th0[seq_len(p)] - u$X %*% th0[p + seq_len(kx)])))
  } else NULL
  start <- c(th0, cons0)
  q <- .bc_nmom(p, kx, re_idx, model, constant)
  W1 <- if (model == "fe") diag(q) else .bc_W1(dat, p, re_idx, constant)
  solve1 <- function(st) {
    r <- .bc_gn(dat, st, W1, args, tol, maxit)
    r$maxeig <- .bc_maxeig(dat, r$theta, args, p)
    r
  }
  r <- solve1(start)
  tries <- 0L
  while ((!is.finite(r$maxeig) || r$maxeig > eigtol) && tries < reinit) {
    tries <- tries + 1L
    st <- rep(0, length(start)); st[1L] <- stats::runif(1)
    if (constant) st[length(st)] <- mean(unlist(lapply(dat$units, `[[`, "y")))
    r <- solve1(st)
  }
  if (!is.finite(r$maxeig) || r$maxeig > eigtol)
    warning("correct solution not found -- try alternative initial values", call. = FALSE)
  W <- W1; r1 <- r
  if (model != "fe" && twostep) {
    M <- do.call(.bc_moments, c(list(dat, r$theta), args))
    W <- .ginv(crossprod(M))
    r <- .bc_gn(dat, r$theta, W, args, tol, maxit)
    r$maxeig <- .bc_maxeig(dat, r$theta, args, p)
  }
  g <- colSums(do.call(.bc_moments, c(list(dat, r$theta), args)))
  J <- NA_real_
  if (model != "fe") {
    M1 <- do.call(.bc_moments, c(list(dat, r1$theta), args))
    J <- if (twostep) drop(t(g) %*% .ginv(crossprod(M1)) %*% g) else
      drop(t(g) %*% W1 %*% g) / .bc_sigma2(dat, r$theta, p)
  }
  th <- r$theta
  list(theta = th[seq_len(p + kx)], theta_all = th, coef = th, W = W, args = args,
       twostep = twostep, J = J, nmom = q, sigma2 = .bc_sigma2(dat, th, p),
       maxeig = r$maxeig, converged = r$converged)
}

## Maximum eigenvalue of the gradient of the moment functions of the
## slope coefficients, divided by the number of units.
.bc_maxeig <- function(dat, theta, args, p) {
  G <- do.call(.bc_jac, c(list(dat, theta), args))
  K <- length(theta) - as.integer(args$constant)
  ev <- eigen(G[seq_len(K), seq_len(K), drop = FALSE], only.values = TRUE)$values
  max(Re(ev)) / length(dat$units)
}

.bc_vcov <- function(dat, fit, p, re_idx, model, correction, constant, vce, csd = FALSE) {
  th <- fit$theta_all; args <- fit$args; W <- fit$W
  M <- do.call(.bc_moments, c(list(dat, th), args))
  S <- if (csd) .bc_csd_meat(dat, th, args, vce == "robust") else crossprod(M)
  G <- do.call(.bc_jac, c(list(dat, th), args))
  kx <- length(th) - p - as.integer(constant)
  sandwich <- function(G) {
    A <- solve(t(G) %*% W %*% G)
    A %*% t(G) %*% W %*% S %*% W %*% G %*% A
  }
  ## expected gradient (Theorem 1(i)): the derivatives of the unit-specific
  ## variance estimates in the bias correction are replaced by their
  ## expectations
  Gexp <- function(pooled = FALSE) {
    a0 <- args; a0$correction <- FALSE
    G0 <- do.call(.bc_jac, c(list(dat, th), a0))
    if (!correction) return(G0)
    lam <- th[seq_len(p)]; adj <- matrix(0, p, p)
    for (u in dat$units) {
      e <- drop(u$y - u$L %*% lam - u$X %*% th[p + seq_len(kx)])
      T <- u$T
      s2 <- if (pooled) fit$sigma2 else sum((e - mean(e)) * e) / (T - 1)
      b <- .bc_bT(lam, T)
      adj <- adj + T * s2 * (.bc_dbT(lam, T) - 2 * T / (T - 1) * tcrossprod(b))
    }
    G0[seq_len(p), seq_len(p)] <- G0[seq_len(p), seq_len(p)] - adj
    G0
  }
  if (vce %in% c("robust", "conventional")) {
    V <- sandwich(G)
  } else {
    if (model == "fe") {
      B <- Gexp(TRUE)
      Z <- 0
      for (u in dat$units) {
        T <- u$T
        Wd <- cbind(u$L, u$X); Wd <- Wd - rep(colMeans(Wd), each = T)
        Zi <- cbind(Wd, if (constant) 1)
        Z <- Z + crossprod(Zi)
      }
      Bi <- solve(B)
      V <- Bi %*% (fit$sigma2 * Z) %*% t(Bi)
    } else {
      if (fit$twostep) {
        V <- solve(t(G) %*% W %*% G)
      } else {
        Ge <- Gexp(TRUE)
        V <- fit$sigma2 * solve(t(Ge) %*% W %*% Ge)
      }
    }
  }
  V
}

.bc_sigma2 <- function(dat, th, p) {
  kx <- ncol(dat$units[[1L]]$X)
  s2n <- 0; s2d <- 0
  for (u in dat$units) {
    e <- drop(u$y - u$L %*% th[seq_len(p)] - u$X %*% th[p + seq_len(kx)])
    s2n <- s2n + sum((e - mean(e)) * e); s2d <- s2d + u$T - 1
  }
  s2n / s2d
}

## Meat of the variance estimator robust to cross-sectional dependence
## (Breitung, Kripfganz and Hayakawa, 2022, section 5, second form of
## S(theta)), with contributions (w_it - mean_i w)(e_it - mean_i e).
## robust = TRUE: clustered by time period, sum_t W_t' e_t e_t' W_t.
## robust = FALSE: a time-invariant cross-sectional covariance matrix
## Omega = T^{-1} sum_t e_t e_t' is used, sum_t W_t' Omega W_t.
## Balanced panels only.
.bc_csd_meat <- function(dat, theta, args, robust = TRUE) {
  p <- args$p; kx <- ncol(dat$units[[1L]]$X)
  lam <- theta[seq_len(p)]; beta <- theta[p + seq_len(kx)]
  Ng <- length(dat$units)
  Wl <- vector("list", Ng); El <- Wl; tl <- Wl
  for (j in seq_len(Ng)) {
    u <- dat$units[[j]]
    e <- drop(u$y - u$L %*% lam - u$X %*% beta)
    Ld <- u$L - rep(colMeans(u$L), each = u$T)
    Wl[[j]] <- cbind(Ld, u$Xd, if (args$constant) 1)
    El[[j]] <- e - mean(e)
    tl[[j]] <- u$t
  }
  tt <- unlist(tl); W <- do.call(rbind, Wl); e <- unlist(El)
  if (robust) return(crossprod(rowsum(W * e, tt)))
  per <- sort(unique(tt)); Tn <- length(per)
  ## N x T matrix of residuals and per-period regressor blocks (units in
  ## the same order in every period)
  uid <- rep(seq_len(Ng), vapply(Wl, nrow, 1L))
  E <- matrix(0, Ng, Tn); E[cbind(uid, match(tt, per))] <- e
  Om <- tcrossprod(E) / Tn
  S <- 0
  for (k in seq_len(Tn)) {
    r <- which(tt == per[k]); Wt <- W[r[order(uid[r])], , drop = FALSE]
    S <- S + crossprod(Wt, Om %*% Wt)
  }
  S
}

## Observation-level contributions to the moment functions, in the order
## of the units in 'dat' (n x q matrix); their sums over the observations
## of a unit are the unit-level moments of .bc_moments().
.bc_obs_moments <- function(dat, theta, p, re_idx, model, correction, constant) {
  lam <- theta[seq_len(p)]
  kx <- ncol(dat$units[[1L]]$X)
  beta <- theta[p + seq_len(kx)]
  cons <- if (constant) theta[p + kx + 1L] else 0
  do.call(rbind, lapply(dat$units, function(u) {
    T <- u$T
    e <- drop(u$y - u$L %*% lam - u$X %*% beta)
    v <- e - cons
    ma <- u$Ld * v
    if (correction)
      ma <- ma - outer(T / (T - 1) * (v - mean(v)) * v, .bc_bT(lam, T))
    cbind(ma, u$Xd * v,
          if (model != "fe") u$X[, re_idx, drop = FALSE] * v,
          if (constant) v)
  }))
}
