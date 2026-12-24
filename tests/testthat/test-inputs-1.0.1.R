test_that("gaps and missing values are reported", {
  data(abdata, package = "xtdpdbias")
  f <- function(d) xtlsdvc(n ~ w + k, d, c("id", "year"), initial = "ah")
  expect_no_warning(f(abdata))
  i <- which(abdata$id == abdata$id[1])[4]
  expect_warning(a <- f(abdata[-i, ]), "1 unit\\(s\\) have gaps")
  d <- abdata
  d$n[i] <- NA
  expect_warning(b <- f(d), "1 row\\(s\\) have missing")
  expect_equal(a$coefficients, b$coefficients)
})

test_that("the seed does not change the generator of the session", {
  data(abdata, package = "xtdpdbias")
  f <- function(s) xtlsdvc(n ~ w, abdata, c("id", "year"), initial = "ah", vcov = 5, seed = s)
  set.seed(99)
  u <- runif(1)
  set.seed(99)
  a <- f(1)
  expect_identical(runif(1), u)
  expect_equal(a$vcov, f(1)$vcov)
})
