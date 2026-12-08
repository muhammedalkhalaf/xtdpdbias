## One-step GMM and IV estimators used to initialise the LSDV bias
## correction (Anderson-Hsiao, Arellano-Bond, Blundell-Bond).

.ginv <- function(A, tol = sqrt(.Machine$double.eps)) {
  s <- svd(A)
  pos <- s$d > max(tol * s$d[1L], 0)
  if (!any(pos)) return(array(0, dim(A)[2L:1L]))
  s$v[, pos, drop = FALSE] %*% ((1 / s$d[pos]) * t(s$u[, pos, drop = FALSE]))
}

## Generic one-step GMM with unit-specific weighting blocks.
## rows: list over units of row indices; Hfun(unit rows) returns H_i.
.gmm1 <- function(yv, X, Z, units, Hlist) {
  keepz <- colSums(Z != 0) > 0
  Z <- Z[, keepz, drop = FALSE]
  A <- matrix(0, ncol(Z), ncol(Z))
  for (g in seq_along(units)) {
    r <- units[[g]]
    Zi <- Z[r, , drop = FALSE]
    A <- A + crossprod(Zi, Hlist[[g]] %*% Zi)
  }
  W <- .ginv(A)
  ZX <- crossprod(Z, X)
  Zy <- crossprod(Z, yv)
  M <- t(ZX) %*% W
  b <- drop(solve(M %*% ZX, M %*% Zy))
  names(b) <- colnames(X)
  b
}

.Hdiff <- function(tt) {
  n <- length(tt)
  H <- diag(2, n)
  if (n > 1L) for (a in 1:(n - 1L)) for (b in (a + 1L):n)
    if (abs(tt[a] - tt[b]) == 1) H[a, b] <- H[b, a] <- -1
  H
}

## GMM-style instrument block: one column per (period, lag) pair.
.gmm_block <- function(v, id, tt, rows_t, minlag, maxlag = Inf) {
  cols <- list(); nm <- character(0)
  periods <- sort(unique(tt[rows_t]))
  out <- NULL
  for (p in periods) {
    rr <- rows_t[tt[rows_t] == p]
    lags <- seq(minlag, min(maxlag, p - min(tt) ), by = 1L)
    lags <- lags[lags >= minlag]
    for (L in lags) {
      vv <- .lagk(v, id, tt, L)[rr]
      col <- numeric(length(rows_t))
      col[match(rr, rows_t)] <- ifelse(is.na(vv), 0, vv)
      if (any(col != 0)) { cols[[length(cols) + 1L]] <- col; nm <- c(nm, paste0("t", p, "L", L)) }
    }
  }
  if (!length(cols)) return(matrix(0, length(rows_t), 0L))
  out <- do.call(cbind, cols)
  colnames(out) <- nm
  out
}

## Anderson-Hsiao: 2SLS of D.y on LD.y and D.x with L2.y as instrument.
.init_ah <- function(y, X, id, tt) {
  dy <- .diff1(y, id, tt)
  ly <- .lagk(y, id, tt, 1L)
  ldy <- .diff1(ly, id, tt)
  l2y <- .lagk(y, id, tt, 2L)
  dX <- .dmat(X, id, tt)
  ok <- stats::complete.cases(dy, ldy, l2y, dX)
  R <- cbind(ldy, dX)[ok, , drop = FALSE]
  Z <- cbind(l2y, dX)[ok, , drop = FALSE]
  Pz <- Z %*% .ginv(crossprod(Z)) %*% crossprod(Z, R)
  b <- drop(solve(crossprod(Pz, R), crossprod(Pz, dy[ok])))
  names(b) <- c("L.y", colnames(X))
  b
}

## Arellano-Bond one-step difference GMM (as xtabond, noconstant).
.init_ab <- function(y, X, id, tt) {
  dy <- .diff1(y, id, tt)
  ldy <- .lagk(dy, id, tt, 1L)
  dX <- .dmat(X, id, tt)
  ok <- which(stats::complete.cases(dy, ldy, dX))
  Zg <- .gmm_block(y, id, tt, ok, minlag = 2L)
  Z <- cbind(Zg, dX[ok, , drop = FALSE])
  R <- cbind(ldy, dX)[ok, , drop = FALSE]
  colnames(R) <- c("L.y", colnames(X))
  units <- split(seq_along(ok), id[ok])
  Hl <- lapply(units, function(r) .Hdiff(tt[ok][r]))
  .gmm1(dy[ok], R, Z, units, Hl)
}

## Blundell-Bond one-step system GMM (as xtabond2 y L.y x, gmm(L.y)
## iv(x) noconstant).
.init_bb <- function(y, X, id, tt) {
  ly <- .lagk(y, id, tt, 1L)
  dy <- .diff1(y, id, tt)
  dly <- .lagk(dy, id, tt, 1L)
  dX <- .dmat(X, id, tt)
  okd <- which(stats::complete.cases(dy, dly, dX))
  okl <- which(stats::complete.cases(y, ly, X))
  nd <- length(okd); nl <- length(okl)
  ## difference equation instruments: lags 1+ of L.y (= y_{t-2}, ...)
  Zd <- .gmm_block(ly, id, tt, okd, minlag = 1L)
  ## level equation instruments: D.(L.y) at lag 0
  Zl <- .gmm_block(dly, id, tt, okl, minlag = 0L, maxlag = 0L)
  Z <- rbind(cbind(Zd, matrix(0, nd, ncol(Zl))),
             cbind(matrix(0, nl, ncol(Zd)), Zl))
  Z <- cbind(Z, rbind(dX[okd, , drop = FALSE], X[okl, , drop = FALSE]))
  R <- rbind(cbind(dly[okd], dX[okd, , drop = FALSE]),
             cbind(ly[okl], X[okl, , drop = FALSE]))
  colnames(R) <- c("L.y", colnames(X))
  yy <- c(dy[okd], y[okl])
  idd <- c(id[okd], id[okl]); ttt <- c(tt[okd], tt[okl])
  typ <- c(rep(1L, nd), rep(2L, nl))
  units <- split(seq_along(yy), factor(idd, levels = unique(idd)))
  Hl <- lapply(units, function(r) {
    tr <- ttt[r]; ty <- typ[r]; n <- length(r)
    H <- matrix(0, n, n)
    for (a in 1:n) for (b in 1:n) {
      if (ty[a] == 1L && ty[b] == 1L) {
        H[a, b] <- if (tr[a] == tr[b]) 2 else if (abs(tr[a] - tr[b]) == 1) -1 else 0
      } else if (ty[a] == 2L && ty[b] == 2L) {
        H[a, b] <- as.numeric(tr[a] == tr[b])
      } else {
        td <- if (ty[a] == 1L) tr[a] else tr[b]
        tl <- if (ty[a] == 1L) tr[b] else tr[a]
        H[a, b] <- if (tl == td) 1 else if (tl == td - 1) -1 else 0
      }
    }
    H
  })
  .gmm1(yy, R, Z, units, Hl)
}

.dmat <- function(X, id, tt) {
  out <- matrix(NA_real_, nrow(X), ncol(X), dimnames = list(NULL, colnames(X)))
  for (j in seq_len(ncol(X))) out[, j] <- .diff1(X[, j], id, tt)
  out
}
