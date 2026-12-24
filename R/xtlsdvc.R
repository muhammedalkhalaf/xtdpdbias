#' Bias-corrected LSDV estimator for dynamic panel data models
#'
#' Computes the bias-corrected least-squares dummy variable (LSDVC)
#' estimator of the first-order dynamic panel data model
#' \deqn{y_{it} = \gamma y_{i,t-1} + x_{it}'\beta + \eta_i + \varepsilon_{it}}{y[it] = g y[i,t-1] + x[it]'b + eta[i] + e[it]}
#' with strictly exogenous regressors, using the bias approximations of
#' Kiviet (1995), Bun and Kiviet (2003) and their extension to unbalanced
#' panels by Bruno (2005a). The computations follow the Stata command
#' \code{xtlsdvc} (Bruno, 2005b).
#'
#' The bias approximation is evaluated at a consistent initial estimate,
#' which is the Anderson and Hsiao (1981) instrumental variables estimator
#' (\code{"ah"}), the one-step Arellano and Bond (1991) difference GMM
#' estimator (\code{"ab"}), the one-step Blundell and Bond (1998) system
#' GMM estimator (\code{"bb"}), or values supplied by the user
#' (\code{"my"}). Standard errors are obtained by a parametric bootstrap
#' that resamples normal errors, as in Bruno (2005b), when \code{vcov} is
#' larger than one.
#'
#' @param formula a formula \code{y ~ x1 + x2}; the lagged dependent
#'   variable is added by the function and must not be included.
#' @param data a data frame. Lags are matched on the time value; units with
#'   gaps in time and rows with missing values give a warning.
#' @param index character vector with the names of the unit and time
#'   variables.
#' @param initial initial estimator: \code{"ah"}, \code{"ab"}, \code{"bb"}
#'   or \code{"my"}.
#' @param bias order of the bias approximation: 1 for \eqn{O(1/T)}, 2 for
#'   \eqn{O(1/(NT))}, 3 for \eqn{O(1/(NT^2))}.
#' @param vcov number of bootstrap replications for the standard errors;
#'   0 (the default) for none.
#' @param my with \code{initial = "my"}, a numeric vector with the initial
#'   coefficient of the lagged dependent variable, the coefficients of the
#'   regressors (in the order of the formula) and, as last element, the
#'   error variance.
#' @param seed seed for the bootstrap; the state of the random number
#'   generator is restored afterwards. With \code{NULL} the current state is
#'   used.
#'
#' @return An object of class \code{"xtdpdbias"} with elements
#'   \code{coefficients}, \code{vcov}, \code{coef_lsdv}, \code{vcov_lsdv},
#'   \code{initial_coef}, \code{sigma}, \code{nobs}, \code{ngroups},
#'   \code{Tbar} and \code{call}.
#'
#' @references
#' Bruno, G. S. F. (2005a). Approximating the bias of the LSDV estimator
#' for dynamic unbalanced panel data models. \emph{Economics Letters},
#' 87(3), 361--366. \doi{10.1016/j.econlet.2005.01.005}
#'
#' Bruno, G. S. F. (2005b). Estimation and inference in dynamic unbalanced
#' panel-data models with a small number of individuals. \emph{The Stata
#' Journal}, 5(4), 473--500. \doi{10.1177/1536867X0500500401}
#'
#' Bun, M. J. G. and Kiviet, J. F. (2003). On the diminishing returns of
#' higher-order terms in asymptotic expansions of bias. \emph{Economics
#' Letters}, 79(2), 145--152. \doi{10.1016/S0165-1765(02)00299-9}
#'
#' Kiviet, J. F. (1995). On bias, inconsistency, and efficiency of various
#' estimators in dynamic panel data models. \emph{Journal of
#' Econometrics}, 68(1), 53--78. \doi{10.1016/0304-4076(94)01643-E}
#'
#' @examples
#' data(abdata)
#' fit <- xtlsdvc(n ~ w + k, data = abdata, index = c("id", "year"),
#'                initial = "ab", bias = 3)
#' fit
#' \donttest{
#' fitb <- xtlsdvc(n ~ w + k, data = abdata, index = c("id", "year"),
#'                 initial = "ab", bias = 3, vcov = 50, seed = 1)
#' summary(fitb)
#' }
#' @export
xtlsdvc <- function(formula, data, index, initial = c("ah", "ab", "bb", "my"),
                    bias = 1L, vcov = 0L, my = NULL, seed = NULL) {
  cl <- match.call()
  initial <- match.arg(initial)
  bias <- as.integer(bias)
  if (!bias %in% 1:3) stop("'bias' must be 1, 2 or 3", call. = FALSE)
  vcov <- as.integer(vcov)
  if (vcov == 1L || vcov < 0L)
    stop("'vcov' must be 0 or larger than 1", call. = FALSE)
  if (initial == "my" && is.null(my))
    stop("initial = \"my\" requires the vector 'my'", call. = FALSE)
  d <- .panel_prepare(data, index)
  id <- d[[index[1L]]]; tt <- d[[index[2L]]]
  y <- .lhs_vector(formula, d)
  X <- .rhs_matrix(formula, d)
  dep <- .depname(formula)
  .warn_gaps(id, tt, stats::complete.cases(y, X))
  ly <- .lagk(y, id, tt, 1L)
  if (all(abs(.diff1(y, id, tt)[!is.na(ly)]) < 1e-14, na.rm = TRUE))
    stop("the dependent variable may not be time-invariant", call. = FALSE)
  ## drop time-invariant regressors (over the usable sample)
  use0 <- stats::complete.cases(y, ly, X)
  if (ncol(X)) {
    tinv <- vapply(seq_len(ncol(X)), function(j) {
      dx <- .diff1(X[, j], id, tt)[use0]
      all(is.na(dx) | abs(dx) < 1e-14)
    }, logical(1))
    if (any(tinv)) {
      message("note: time-invariant regressor(s) discarded: ",
              paste(colnames(X)[tinv], collapse = ", "))
      X <- X[, !tinv, drop = FALSE]
    }
    keep <- .keep_independent(cbind(ly, X)[use0, , drop = FALSE])
    if (!1L %in% keep) stop("the lagged dependent variable is collinear with the regressors", call. = FALSE)
    if (length(keep) < ncol(X) + 1L) {
      message("note: collinear regressor(s) dropped: ",
              paste(colnames(X)[-(keep[-1L] - 1L)], collapse = ", "))
      X <- X[, keep[-1L] - 1L, drop = FALSE]
    }
  }
  if (initial == "my" && length(my) != ncol(X) + 2L)
    stop("'my' must have length equal to the number of regressors plus two", call. = FALSE)

  fit <- .lsdvc_core(y, X, id, tt, initial, bias, my)
  b <- fit$coef
  nm <- c(paste0("L.", dep), colnames(X))
  names(b) <- nm
  V <- matrix(0, length(b), length(b), dimnames = list(nm, nm))
  boot <- NULL
  if (vcov > 1L) {
    if (!is.null(seed)) .local_seed(seed)
    boot <- .lsdvc_boot(y, X, id, tt, initial, bias, my, b, fit$sigma, vcov)
    V <- stats::cov(boot)
    dimnames(V) <- list(nm, nm)
  }
  names(fit$b_lsdv) <- nm
  dimnames(fit$V_lsdv) <- list(nm, nm)
  ini <- fit$init; if (!is.null(ini)) names(ini) <- nm[seq_along(ini)]
  ## quantities for predict()
  ord <- d$.row; inv <- order(ord)
  xb_all <- drop(cbind(ly, X) %*% b)
  smp <- which(stats::complete.cases(y, ly, X))
  pdat <- list(n = nrow(d), id = id[inv], y = y[inv], xb = xb_all[inv],
               rows = ord[smp])
  structure(list(coefficients = b, vcov = V, coef_lsdv = fit$b_lsdv,
                 vcov_lsdv = fit$V_lsdv, initial_coef = ini,
                 sigma = fit$sigma, nobs = fit$nobs, ngroups = fit$ngroups,
                 Tbar = fit$nobs / fit$ngroups, bias = bias, initial = initial,
                 reps = vcov, boot = boot, depvar = dep, call = cl,
                 method = "LSDVC", se_type = if (vcov > 1L) "bootstrap" else "none",
                 cmd = "xtlsdvc", panel = pdat),
            class = "xtdpdbias")
}

## Core computation of xtlsdvc_1 (one LSDVC fit).
.lsdvc_core <- function(y, X, id, tt, initial, bias, my = NULL) {
  kx <- ncol(X)
  ly <- .lagk(y, id, tt, 1L)
  if (initial == "my") {
    gam <- my[1L]; bx <- if (kx) my[1L + seq_len(kx)] else numeric(0)
    s2 <- my[length(my)]
    init <- my[seq_len(kx + 1L)]
  } else {
    init <- switch(initial,
                   ah = .init_ah(y, X, id, tt),
                   ab = .init_ab(y, X, id, tt),
                   bb = .init_bb(y, X, id, tt))
    gam <- init[1L]; bx <- init[-1L]
  }
  xb <- if (kx) drop(X %*% bx) else 0
  res <- y - gam * ly - xb
  ## LSDV (within) regression of y on L.y and X
  use <- stats::complete.cases(y, ly, X, res)
  W0 <- cbind(ly, X)[use, , drop = FALSE]
  g <- id[use]
  dm <- function(v) v - stats::ave(v, g)
  Wd <- apply(W0, 2L, dm); if (!is.matrix(Wd)) Wd <- matrix(Wd, ncol = ncol(W0))
  yd <- dm(y[use])
  XtX <- crossprod(Wd)
  b_lsdv <- drop(solve(XtX, crossprod(Wd, yd)))
  e_w <- yd - drop(Wd %*% b_lsdv)
  ng <- length(unique(g)); n <- sum(use)
  s2_lsdv <- sum(e_w^2) / (n - ng - ncol(Wd))
  V_lsdv <- s2_lsdv * solve(XtX)
  dim <- ncol(Wd)

  ## full grid of periods after the first one (xtlsdvc: tsfill, full and
  ## dropping the first period of each unit)
  periods <- sort(unique(tt))
  periods <- periods[periods >= min(periods)]
  grid <- seq(min(periods), max(periods))[-1L]
  T <- length(grid)
  units <- unique(id[use])
  Lm <- matrix(0, T, T); if (T > 1L) Lm[cbind(2:T, 1:(T - 1L))] <- 1
  GA <- solve(diag(T) - gam * Lm)
  C <- Lm %*% GA
  key <- paste(id, tt, sep = "\r")
  e1 <- c(1, rep(0, dim - 1L))
  WMW <- WPMW <- WPPW <- matrix(0, dim, dim)
  uMu <- 0; trP <- trPP <- trPtP <- trPtPP <- trPPPP <- 0; summ <- 0
  for (u in units) {
    pos <- match(paste(u, grid, sep = "\r"), key)
    s <- !is.na(pos) & use[ifelse(is.na(pos), 1L, pos)] & !is.na(pos)
    Ti <- sum(s)
    S <- diag(as.numeric(s), T)
    summ <- summ + Ti - 1
    M <- S %*% (diag(T) - matrix(1 / Ti, T, T)) %*% S
    z <- function(v) { out <- v[pos]; out[is.na(out)] <- 0; out }
    eps <- z(res); lyi <- z(ly)
    Xi <- if (kx) vapply(seq_len(kx), function(j) z(X[, j]), numeric(T)) else NULL
    if (kx && !is.matrix(Xi)) Xi <- matrix(Xi, nrow = T)
    Lybar <- lyi - C %*% M %*% eps
    Wi <- cbind(Lybar, Xi)
    P <- M %*% C
    PtP <- crossprod(P)
    trP <- trP + sum(diag(P))
    trPP <- trPP + sum(diag(P %*% P))
    trPtP <- trPtP + sum(diag(PtP))
    trPtPP <- trPtPP + sum(diag(PtP %*% P))
    trPPPP <- trPPPP + sum(diag(PtP %*% PtP))
    WMW <- WMW + crossprod(Wi, M %*% Wi)
    WPMW <- WPMW + crossprod(Wi, P %*% M %*% Wi)
    uMu <- uMu + drop(crossprod(eps, M %*% eps))
    WPPW <- WPPW + crossprod(Wi, P %*% t(P) %*% Wi)
  }
  if (initial != "my") s2 <- uMu / (summ - dim)
  Q <- solve(WMW + s2 * trPtP * tcrossprod(e1))
  PtPPM <- Q %*% WPMW
  trPM <- sum(diag(PtPPM))
  QWPPW <- Q %*% WPPW
  trQWPPW <- sum(diag(QWPPW))
  q11 <- Q[1L, 1L]
  Qe1 <- Q %*% e1
  b1 <- s2 * trP * Qe1
  b2 <- -s2 * (PtPPM + trPM * diag(dim) + 2 * s2 * q11 * trPtPP * diag(dim)) %*% Qe1
  b3 <- s2^2 * trP * (2 * q11 * QWPPW %*% Qe1 +
          drop(t(e1) %*% t(Q) %*% WPPW %*% Qe1 + q11 * trQWPPW + 2 * trPPPP * q11^2) * Qe1)
  bi <- switch(bias, b1, b1 + b2, b1 + b2 + b3)
  list(coef = drop(b_lsdv - bi), b_lsdv = b_lsdv, V_lsdv = V_lsdv,
       sigma = sqrt(s2), nobs = summ + length(units), ngroups = length(units),
       init = if (initial == "my") NULL else init, use = use)
}

## Parametric bootstrap of Bruno (2005b): simulate y recursively from the
## first usable observation, with normal errors and the estimated effects.
.lsdvc_boot <- function(y, X, id, tt, initial, bias, my, b, sigma, reps) {
  kx <- ncol(X)
  ly <- .lagk(y, id, tt, 1L)
  xb <- if (kx) drop(X %*% b[-1L]) else rep(0, length(y))
  resc <- y - b[1L] * ly - xb
  use <- stats::complete.cases(resc)
  theta <- stats::ave(ifelse(use, resc, 0), id, FUN = function(v) v)
  theta <- tapply(resc[use], id[use], mean)
  ## keep usable observations and their start-up values
  lead_use <- .lagk(as.numeric(use), id, tt, -1L)
  keep <- use | (!use & !is.na(lead_use) & lead_use == 1)
  yk <- y[keep]; idk <- id[keep]; ttk <- tt[keep]
  Xk <- X[keep, , drop = FALSE]; xbk <- xb[keep]
  thk <- theta[as.character(idk)]
  first <- !duplicated(idk)
  out <- matrix(NA_real_, reps, length(b))
  for (r in seq_len(reps)) {
    eps <- sigma * stats::rnorm(length(yk))
    ys <- yk
    for (i in seq_along(ys)) {
      if (!first[i]) {
        prev <- if (ttk[i - 1L] == ttk[i] - 1L && idk[i - 1L] == idk[i]) ys[i - 1L] else NA_real_
        ys[i] <- b[1L] * prev + xbk[i] + thk[i] + eps[i]
      }
    }
    f <- try(.lsdvc_core(ys, Xk, idk, ttk, initial, bias, my), silent = TRUE)
    if (!inherits(f, "try-error")) {
      cf <- f$coef; cf[is.na(cf)] <- 0
      out[r, ] <- cf
    }
  }
  out[stats::complete.cases(out), , drop = FALSE]
}
