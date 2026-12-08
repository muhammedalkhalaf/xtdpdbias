## Reference values computed with Stata (xtdpdqml 1.4.3, xtdpdbc 1.3.2)
## on the Arellano-Bond data (webuse abdata).
I <- c("id", "year")

test_that("serial correlation tests after xtdpdqml match Stata", {
  data(abdata, package = "xtdpdbias", envir = environment())
  fe <- xtdpdqml(n ~ w + k, data = abdata, index = I)
  st <- serial_test(fe, 1:3)
  expect_equal(st$z, c(-3.32411545481835, -0.927981296612624, 0.546530026829197),
               tolerance = 1e-5)
  fr <- xtdpdqml(n ~ w + k, data = abdata, index = I, vce = "robust")
  expect_equal(serial_test(fr)$z, c(-3.07838202514544, -0.911953331047538),
               tolerance = 1e-5)
  re <- xtdpdqml(n ~ w + k, data = abdata, index = I, model = "re")
  expect_equal(serial_test(re)$z, c(-2.95394856417014, -0.725817339271933),
               tolerance = 1e-5)
})

test_that("predictions are internally consistent", {
  data(abdata, package = "xtdpdbias", envir = environment())
  for (f in list(xtdpdbc(n ~ w + k, data = abdata, index = I),
                 xtlsdvc(n ~ w + k, data = abdata, index = I, initial = "ab"),
                 xtdpdqml(n ~ w + k, data = abdata, index = I, model = "re"))) {
    xb <- predict(f, "xb"); ue <- predict(f, "ue"); u <- predict(f, "u")
    e <- predict(f, "e"); xbu <- predict(f, "xbu")
    expect_length(xb, nrow(abdata))
    expect_equal(ue, abdata$n - xb)
    expect_equal(e + u, ue)
    expect_equal(xbu, xb + u)
  }
  fe <- xtdpdqml(n ~ w + k, data = abdata, index = I)
  expect_equal(predict(fe, "de"), {
    dn <- ave(abdata$n, abdata$id, FUN = function(v) c(NA, diff(v)))
    dn - predict(fe, "dxb")
  })
})

test_that("parameter-level scores of xtdpdbc sum to zero", {
  data(abdata, package = "xtdpdbias", envir = environment())
  f <- xtdpdbc(n ~ w + k, data = abdata, index = I)
  s <- predict(f, "scores")
  expect_equal(unname(colSums(s, na.rm = TRUE)), rep(0, 4), tolerance = 1e-6)
  q <- xtdpdqml(n ~ w + k, data = abdata, index = I)
  sq <- predict(q, "scores")
  expect_equal(ncol(sq), 4L)
  expect_lt(abs(sum(sq[, "omega"], na.rm = TRUE)), 1e-5)
})

test_that("serial, overid and Hausman tests run after xtdpdbc", {
  data(abdata, package = "xtdpdbias", envir = environment())
  fe <- xtdpdbc(n ~ w + k, data = abdata, index = I)
  re <- suppressWarnings(xtdpdbc(n ~ w + k, data = abdata, index = I, model = "re"))
  st <- serial_test(fe)
  expect_true(all(is.finite(st$z)))
  ov <- overid_test(re)
  expect_equal(ov$df, re$overid$df)
  h <- hausman_test(re, fe)
  expect_true(is.finite(h$statistic) && h$statistic >= 0)
  expect_error(hausman_test(re, xtdpdbc(n ~ w + k, data = abdata[abdata$year > 1977, ],
                                         index = I)), "samples")
})

test_that("csd variance requires a balanced panel and fixed effects", {
  d <- read.csv(test_path("simdyn.csv"))
  d <- d[d$t <= 9, ]
  f <- xtdpdbc(y ~ x, data = d, index = c("id", "t"), vce = "robust", csd = TRUE)
  expect_true(all(is.finite(sqrt(diag(vcov(f))))))
  data(abdata, package = "xtdpdbias", envir = environment())
  expect_error(xtdpdbc(n ~ w, data = abdata, index = I, csd = TRUE), "balanced")
  expect_error(xtdpdbc(y ~ x, data = d, index = c("id", "t"), model = "re", csd = TRUE), "fe")
})

test_that("user-written xtspj models reproduce the built-in ones", {
  d <- read.csv(test_path("simcount.csv"))
  up <- list(loglik = function(y, u) y * u[, 1] - exp(u[, 1]) - lgamma(y + 1),
             check = function(y) any(y > 0))
  fm <- ycnt ~ x1 + x2
  for (me in c("none", "like")) {
    a <- xtspj(fm, d, c("id", "t"), model = up, method = me)
    b <- xtspj(fm, d, c("id", "t"), model = "poisson", method = me)
    expect_equal(coef(a), coef(b), tolerance = 1e-7)
    expect_equal(vcov(a), vcov(b), tolerance = 1e-5)
  }
  expect_equal(nrow(b$alpha), b$ngroups)
})

test_that("alpha_vcov = 'stata' evaluates the Hessian at one-step fixed effects", {
  d <- read.csv(test_path("simcount.csv"))
  a <- xtspj(ycnt ~ x1 + x2, d, c("id", "t"), model = "poisson", method = "like")
  b <- xtspj(ycnt ~ x1 + x2, d, c("id", "t"), model = "poisson", method = "like",
             alpha_vcov = "stata")
  expect_equal(coef(a), coef(b))
  expect_true(all(is.finite(diag(vcov(b)))))
  expect_false(isTRUE(all.equal(vcov(a), vcov(b))))
})
