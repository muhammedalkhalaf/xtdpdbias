## Internal utilities: panel data preparation, time-series operators and
## common printing methods.

.panel_prepare <- function(data, index) {
  if (!is.data.frame(data)) stop("'data' must be a data frame", call. = FALSE)
  if (!is.character(index) || length(index) != 2L)
    stop("'index' must give the names of the unit and time variables", call. = FALSE)
  if (!all(index %in% names(data)))
    stop("variables in 'index' not found in 'data'", call. = FALSE)
  id <- data[[index[1L]]]
  tt <- data[[index[2L]]]
  if (!is.numeric(tt) || any(is.na(tt)) || any(tt != round(tt)))
    stop("the time variable must be integer valued without missing values", call. = FALSE)
  if (anyNA(id)) stop("the unit variable may not contain missing values", call. = FALSE)
  o <- order(id, tt)
  data <- data[o, , drop = FALSE]
  data$.row <- o
  rownames(data) <- NULL
  key <- paste(data[[index[1L]]], data[[index[2L]]], sep = "\r")
  if (anyDuplicated(key))
    stop("repeated time values within a unit", call. = FALSE)
  attr(data, "index") <- index
  data
}

## Lag (k > 0) or lead (k < 0) of a variable, matched on the time value
## within units (gaps give NA).
.lagk <- function(x, id, tt, k = 1L) {
  key <- paste(id, tt, sep = "\r")
  src <- match(paste(id, tt - k, sep = "\r"), key)
  x[src]
}

.diff1 <- function(x, id, tt) x - .lagk(x, id, tt, 1L)

## Evaluate the right-hand side of a formula into a numeric matrix
## (factors expanded into dummies, intercept removed).
.rhs_matrix <- function(formula, data) {
  rhs <- stats::delete.response(stats::terms(formula, data = data))
  if (length(attr(rhs, "term.labels")) == 0L)
    return(matrix(numeric(0), nrow(data), 0L))
  mf <- stats::model.frame(rhs, data, na.action = stats::na.pass)
  X <- stats::model.matrix(rhs, mf)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  storage.mode(X) <- "double"
  X
}

.lhs_vector <- function(formula, data) {
  f <- stats::terms(formula, data = data)
  if (attr(f, "response") == 0L) stop("the formula needs a dependent variable", call. = FALSE)
  y <- eval(attr(f, "variables")[[2L]], data, environment(formula))
  as.numeric(y)
}

.depname <- function(formula) deparse(formula[[2L]])

## Drop columns that are linearly dependent on earlier columns, in the
## given order (as Stata's _rmcoll); returns the indices of the columns
## kept.
.keep_independent <- function(X, tol = 1e-9) {
  if (ncol(X) == 0L) return(integer(0))
  keep <- integer(0)
  Q <- matrix(0, nrow(X), 0L)
  for (j in seq_len(ncol(X))) {
    v <- X[, j]
    nv <- sqrt(sum(v^2))
    if (nv == 0) next
    r <- if (ncol(Q)) v - Q %*% crossprod(Q, v) else v
    r <- if (ncol(Q)) r - Q %*% crossprod(Q, r) else r
    nr <- sqrt(sum(r^2))
    if (nr > tol * max(1, nv)) {
      keep <- c(keep, j)
      Q <- cbind(Q, r / nr)
    }
  }
  keep
}

.coef_table <- function(b, V, df = NULL, level = 0.95) {
  se <- sqrt(pmax(diag(V), 0))
  se[se == 0] <- NA_real_
  stat <- b / se
  if (is.null(df)) {
    p <- 2 * stats::pnorm(-abs(stat))
    q <- stats::qnorm(1 - (1 - level) / 2)
    lab <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  } else {
    p <- 2 * stats::pt(-abs(stat), df)
    q <- stats::qt(1 - (1 - level) / 2, df)
    lab <- c("Estimate", "Std. Error", "t value", "Pr(>|t|)")
  }
  out <- cbind(b, se, stat, p)
  colnames(out) <- lab
  rownames(out) <- names(b)
  out
}

## Report gaps in time and missing values inside the units. The estimators
## match lags on the time value, so the affected rows are left out.
.warn_gaps <- function(id, tt, ok) {
  gap <- tapply(tt, id, function(v) any(diff(v) > 1))
  if (any(gap))
    warning(sum(gap), " unit(s) have gaps in the time variable; rows whose lag is ",
            "missing are not used", call. = FALSE)
  if (any(!ok))
    warning(sum(!ok), " row(s) have missing values; they, and rows whose lag needs ",
            "them, are not used", call. = FALSE)
  invisible(NULL)
}

## Set a seed for the calling function and restore the state of the random
## number generator when that function ends.
.local_seed <- function(seed, envir = parent.frame()) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  restore <- function() {
    if (is.null(old)) rm(".Random.seed", envir = globalenv())
    else assign(".Random.seed", old, envir = globalenv())
  }
  do.call("on.exit", list(as.call(list(restore)), add = TRUE), envir = envir)
  set.seed(seed)
}
