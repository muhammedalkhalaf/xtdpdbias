## Reference values computed with the Stata command xtspj.
I <- c("id", "year")
ab <- abdata
ab$Ln <- with(ab, ave(n, id, FUN = function(v) c(NA, v[-length(v)])))

test_that("linear models reproduce xtspj", {
  f <- xtspj(n ~ Ln + w + k, ab, I, model = "regress", method = "none")
  expect_equal(unname(coef(f)), c(0.5280099525, -0.501308021, 0.3694410524), tolerance = 1e-5)
  expect_equal(unname(diag(vcov(f))), c(0.0007054308259, 0.001914188241, 0.0004548823884),
               tolerance = 1e-5)
  f <- xtspj(n ~ Ln + w + k, ab, I, model = "regress", method = "none", vce = "robust")
  expect_equal(unname(diag(vcov(f))), c(0.002660430691, 0.007322322567, 0.001114747887),
               tolerance = 1e-5)
  sd <- utils::read.csv(test_path("simdyn.csv"))
  f <- xtspj(y ~ Ly + x, sd, c("id", "t"), model = "regress", method = "parm")
  expect_equal(unname(coef(f)), c(0.5429539, 0.8342359), tolerance = 1e-6)
  f <- xtspj(y ~ Ly + x, sd, c("id", "t"), model = "regress", method = "like")
  expect_equal(unname(coef(f)), c(0.4816579, 0.7975163), tolerance = 1e-6)
  f <- xtspj(y ~ Ly + x, sd, c("id", "t"), model = "linear", method = "like")
  expect_equal(unname(coef(f))[1:2], c(0.4816579, 0.7975163), tolerance = 1e-6)
})

test_that("Poisson models reproduce xtspj", {
  sc <- utils::read.csv(test_path("simcount.csv"))
  f <- xtspj(ycnt ~ x1 + x2, sc, c("id", "t"), model = "poisson", method = "none")
  expect_equal(unname(coef(f)), c(0.4084163797, -0.3231909794), tolerance = 1e-6)
  expect_equal(unname(diag(vcov(f))), c(0.0008567658841, 0.01014832136), tolerance = 1e-5)
  f <- xtspj(ycnt ~ x1 + x2, sc, c("id", "t"), model = "poisson", method = "like")
  expect_equal(unname(coef(f)), c(0.3833517017, -0.3706910185), tolerance = 1e-6)
  skip_on_cran()
  f <- xtspj(ycnt ~ x1 + x2, sc, c("id", "t"), model = "poisson", method = "parm")
  expect_equal(unname(coef(f)), c(0.3670082323, -0.3348794062), tolerance = 1e-4)
})
