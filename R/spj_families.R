## Log-likelihood contributions and derivatives with respect to the linear
## indices for the models supported by xtspj(). u is an n x M matrix of
## indices (u[, 1] contains the fixed effect; u[, 2], if present, the
## ancillary parameter). Each function returns list(ll, g, h) where g is
## n x M and h is n x M(M+1)/2 ordered as (11, 12, 22).

.spj_family <- function(model) {
  switch(model,
    linear = list(M = 2L, aux = "ln_sigma2", ev = function(y, u) {
      s2 <- exp(u[, 2]); r <- y - u[, 1]
      ll <- -0.5 * log(2 * pi) - 0.5 * u[, 2] - r^2 / (2 * s2)
      g1 <- r / s2; g2 <- -0.5 + r^2 / (2 * s2)
      list(ll = ll, g = cbind(g1, g2),
           h = cbind(-1 / s2, -r / s2, -r^2 / (2 * s2)))
    }, check = function(y) length(y) >= 1L),
    probit = list(M = 1L, ev = function(y, u) {
      q <- 2 * y - 1; z <- q * u[, 1]
      lp <- stats::pnorm(z, log.p = TRUE)
      lam <- exp(stats::dnorm(z, log = TRUE) - lp)
      g <- q * lam
      list(ll = lp, g = cbind(g), h = cbind(-lam * (z + lam)))
    }, check = function(y) length(unique(y)) > 1L),
    logit = list(M = 1L, ev = function(y, u) {
      p <- stats::plogis(u[, 1])
      ll <- y * stats::plogis(u[, 1], log.p = TRUE) +
        (1 - y) * stats::plogis(-u[, 1], log.p = TRUE)
      list(ll = ll, g = cbind(y - p), h = cbind(-p * (1 - p)))
    }, check = function(y) length(unique(y)) > 1L),
    poisson = list(M = 1L, ev = function(y, u) {
      m <- exp(u[, 1])
      list(ll = y * u[, 1] - m - lgamma(y + 1), g = cbind(y - m), h = cbind(-m))
    }, check = function(y) any(y > 0)),
    negbin = list(M = 2L, aux = "lnalpha", ev = function(y, u) {
      m <- exp(u[, 1]); a <- exp(u[, 2]); r <- 1 / a
      ll <- lgamma(y + r) - lgamma(r) - lgamma(y + 1) +
        r * log(r / (r + m)) + y * log(m / (r + m))
      g1 <- (y - m) / (1 + a * m)
      ## derivatives with respect to ln(alpha)
      dg <- digamma(y + r) - digamma(r)
      g2 <- r * (log1p(a * m) - dg) - m * (y + r) / (r + m) + y
      h11 <- -m * (1 + a * y) / (1 + a * m)^2
      h12 <- -(y - m) * a * m / (1 + a * m)^2
      h22 <- .nb_h22(y, m, a)
      list(ll = ll, g = cbind(g1, g2), h = cbind(h11, h12, h22))
    }, check = function(y) any(y > 0)),
    exponential = list(M = 1L, ev = function(y, u) {
      ey <- y * exp(-u[, 1])
      list(ll = -u[, 1] - ey, g = cbind(-1 + ey), h = cbind(-ey))
    }, check = function(y) all(y > 0)),
    gamma = list(M = 2L, aux = "k", ev = function(y, u) {
      k <- u[, 2]; ey <- y * exp(-u[, 1])
      ll <- -lgamma(k) - k * u[, 1] + (k - 1) * log(y) - ey
      list(ll = ll, g = cbind(-k + ey, -digamma(k) - u[, 1] + log(y)),
           h = cbind(-ey, rep(-1, length(y)), -trigamma(k)))
    }, check = function(y) all(y > 0)),
    weibull = list(M = 2L, aux = "ln_k", ev = function(y, u) {
      k <- exp(u[, 2]); yk <- y^k; m <- exp(u[, 1]); ly <- log(y)
      ll <- u[, 2] + (k - 1) * ly + u[, 1] - m * yk
      g1 <- 1 - m * yk
      g2 <- 1 + k * ly - m * yk * k * ly
      h11 <- -m * yk
      h12 <- -m * yk * k * ly
      h22 <- k * ly - m * k * ly * yk * (1 + k * ly)
      list(ll = ll, g = cbind(g1, g2), h = cbind(h11, h12, h22))
    }, check = function(y) all(y > 0)),
    stop("unknown model", call. = FALSE))
}

## Second derivative of the negative binomial log likelihood with respect
## to ln(alpha), by exact differentiation of the score.
.nb_h22 <- function(y, m, a) {
  r <- 1 / a
  dg <- digamma(y + r) - digamma(r)
  tg <- trigamma(y + r) - trigamma(r)
  ## g2(a) = r*(log1p(a m) - dg) - m (y + r)/(r + m) + y, with r = 1/a
  ## d/d ln a = a d/da; dr/da = -r^2
  dr <- -r^2
  d_log <- m / (1 + a * m)
  d_dg <- tg * dr
  t1 <- dr * (log1p(a * m) - dg) + r * (d_log - d_dg)
  num <- (y + r); den <- (r + m)
  t2 <- -m * (dr * den - num * dr) / den^2
  a * (t1 + t2)
}
