## Reference values computed with the Stata command xtdpdqml (version 1.4.3).
I <- c("id", "year")

test_that("fixed-effects QML reproduces xtdpdqml", {
  f <- xtdpdqml(n ~ w + k, abdata, I)
  expect_equal(unname(f$params[c(1:3, 17:18)]),
               c(0.724842, -0.468891, 0.270254, 0.0122248, 1.17083), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(vcov(f)))), c(0.036892, 0.048969, 0.026366, 0.167508),
               tolerance = 1e-3)
  expect_equal(unname(coef(f))[4], 1.84697, tolerance = 1e-5)
  expect_equal(f$loglik, 646.426, tolerance = 1e-5)
  f <- xtdpdqml(n ~ 1, abdata, I, stationary = TRUE)
  expect_equal(unname(f$params), c(1.099968, 0.021724, 0.952395), tolerance = 1e-5)
})

test_that("random-effects QML reproduces xtdpdqml", {
  skip_on_cran()
  f <- xtdpdqml(n ~ w + k, abdata, I, model = "re")
  expect_equal(unname(coef(f)), c(0.654233, -0.381058, 0.294455, 1.663846), tolerance = 1e-5)
  expect_equal(unname(f$params[c("sigma2u", "sigma2e", "sigma2e0", "phi")]),
               c(0.0308831, 0.0118879, 0.326696, 0.296165), tolerance = 1e-4)
  expect_equal(unname(sqrt(diag(vcov(f)))), c(0.02607, 0.04136, 0.02166, 0.1479), tolerance = 1e-3)
})
