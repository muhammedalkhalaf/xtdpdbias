## Reference values computed with the Stata command xtdpdbc (version 1.3.2).
I <- c("id", "year")

test_that("fixed-effects estimates reproduce xtdpdbc", {
  f <- xtdpdbc(n ~ w + k, abdata, I, vce = "robust")
  expect_equal(unname(coef(f)), c(0.7795513, -0.4609536, 0.2429143, 1.750505), tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(vcov(f)))), c(0.1171015, 0.1117199, 0.0580169, 0.4455191),
               tolerance = 1e-4)
  expect_equal(unname(f$sigma2), 0.0126923, tolerance = 1e-4)
  f <- xtdpdbc(n ~ w + k, abdata, I, vce = "unadjusted")
  expect_equal(unname(sqrt(diag(vcov(f)))), c(0.064148, 0.050737, 0.037430, 0.192968),
               tolerance = 1e-4)
  f <- xtdpdbc(n ~ w + k, abdata, I, lags = 2)
  expect_equal(unname(coef(f)), c(0.846057, -0.145999, -0.381414, 0.271262, 1.595492),
               tolerance = 1e-5)
  f <- xtdpdbc(n ~ w + k, abdata, I, correction = FALSE)
  expect_equal(unname(coef(f))[1:3], c(0.528010, -0.501308, 0.369441), tolerance = 1e-5)
})

test_that("random-effects estimates reproduce xtdpdbc", {
  skip_on_cran()
  f <- xtdpdbc(n ~ w + k, abdata, I, model = "re", vce = "robust")
  expect_equal(unname(coef(f)), c(0.642401, -0.301036, 0.307534, 1.427429), tolerance = 1e-3)
  expect_equal(unname(sqrt(diag(vcov(f)))), c(0.0559358, 0.0775378, 0.047089, 0.2735669),
               tolerance = 1e-3)
  expect_equal(f$overid$statistic, 9.80933, tolerance = 1e-3)
})
