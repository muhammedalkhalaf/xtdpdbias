#' Employment data of Arellano and Bond (1991)
#'
#' Unbalanced panel of 140 companies in the United Kingdom observed from
#' 1976 to 1984, used by Arellano and Bond (1991) to estimate employment
#' equations.
#'
#' @format A data frame with 1031 rows and 15 variables:
#' \describe{
#'   \item{id}{company identifier}
#'   \item{year}{year}
#'   \item{n}{log of employment}
#'   \item{w}{log of the real wage}
#'   \item{k}{log of the gross capital stock}
#'   \item{ys}{log of industry output}
#'   \item{yr1976, yr1977, yr1978, yr1979, yr1980, yr1981, yr1982, yr1983, yr1984}{year dummies}
#' }
#' @source Arellano, M. and Bond, S. (1991). Some tests of specification
#'   for panel data: Monte Carlo evidence and an application to employment
#'   equations. \emph{The Review of Economic Studies}, 58(2), 277--297.
#'   \doi{10.2307/2297968}. The data are those distributed as
#'   \code{EmplUK} with the \pkg{plm} package, in logarithms.
"abdata"
