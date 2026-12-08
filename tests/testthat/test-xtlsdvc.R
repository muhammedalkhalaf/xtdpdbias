## Reference values computed with the Stata command xtlsdvc (version 1.0.4)
## on the same data.
I <- c("id", "year")

test_that("initial estimators reproduce xtabond, ivreg and xtabond2", {
  d <- xtdpdbias:::.panel_prepare(abdata, I)
  X <- as.matrix(d[, c("w", "k")])
  expect_equal(unname(xtdpdbias:::.init_ah(d$n, X, d$id, d$year)),
               c(1.09363521, -0.55656561, 0.13539033), tolerance = 1e-5)
  expect_equal(unname(xtdpdbias:::.init_ab(d$n, X, d$id, d$year)),
               c(0.49514069, -0.60703388, 0.33754161), tolerance = 1e-5)
  expect_equal(unname(xtdpdbias:::.init_bb(d$n, X, d$id, d$year)),
               c(0.70439708, 0.12027721, 0.24067752), tolerance = 1e-5)
})

test_that("LSDVC estimates reproduce xtlsdvc", {
  f <- xtlsdvc(n ~ w + k, abdata, I, initial = "ab", bias = 3)
  expect_equal(unname(coef(f)), c(0.67112581, -0.49597267, 0.31559671), tolerance = 1e-5)
  expect_equal(f$sigma, 0.10834657, tolerance = 1e-5)
  expect_equal(unname(f$coef_lsdv), c(0.52800995, -0.50130802, 0.36944105), tolerance = 1e-5)
  expect_equal(nobs(f), 891)
  f <- xtlsdvc(n ~ w + k, abdata, I, initial = "ah", bias = 1)
  expect_equal(unname(coef(f)), c(0.78711659, -0.53482158, 0.28728960), tolerance = 1e-5)
  f <- xtlsdvc(n ~ w + k, abdata, I, initial = "bb", bias = 2)
  expect_equal(unname(coef(f)), c(0.73019007, -0.49833111, 0.29814679), tolerance = 1e-5)
  f <- xtlsdvc(n ~ w + k, abdata, I, initial = "my", bias = 3, my = c(0.6, 0.2, -0.5, 0.02))
  expect_equal(unname(coef(f)), c(0.67269496, -0.51135765, 0.34458975), tolerance = 1e-5)
  f <- xtlsdvc(n ~ 1, abdata, I, initial = "ah", bias = 3)
  expect_equal(unname(coef(f)), 0.96479776, tolerance = 1e-5)
})

test_that("bootstrap standard errors are computed", {
  f <- xtlsdvc(n ~ w + k, abdata, I, initial = "ah", bias = 1, vcov = 5, seed = 1)
  expect_true(all(diag(vcov(f)) > 0))
  expect_s3_class(summary(f), "summary.xtdpdbias")
})
