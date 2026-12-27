# Tests of the internal helpers. They do not need INLA.

test_that("check_sigma() fills in defaults and rejects bad values", {
  expect_equal(check_sigma(c(inflation = 2)),
               c(mean = 10, precision = 10, inflation = 2))
  expect_error(check_sigma(c(mean = -1)), "positive")
  expect_error(check_sigma(c(foo = 1)), "named numeric vector")
  expect_error(check_sigma(5), "named numeric vector")
})

test_that("check_response() rejects invalid responses", {
  expect_error(check_response("a"), "numeric")
  expect_error(check_response(c(0, NA, 0.5)), "Missing values")
  expect_error(check_response(c(0, 0.5, 1.2)), "\\[0, 1\\]")
  expect_error(check_response(c(0, 1, 1)), "no observations in \\(0, 1\\)")
})

test_that("check_response() needs zeros or ones, but not both", {
  expect_silent(check_response(c(0.2, 0.5, 1)))
  expect_silent(check_response(c(0, 0.2, 0.5)))
  expect_error(check_response(c(0.2, 0.5, 0.8)), "no zeros and no ones")
})

test_that("model_name() names the model from the inflation in the data", {
  expect_equal(model_name(TRUE, TRUE, "beta"), "zero-and-one inflated beta")
  expect_equal(model_name(TRUE, FALSE, "bessel"), "zero-inflated bessel")
  expect_equal(model_name(FALSE, TRUE, "beta"), "one-inflated beta")
})

test_that("one_sided_matrix() builds design matrices", {
  d <- data.frame(x = c(1, 2, 3), g = factor(c("a", "b", "a")))
  M <- one_sided_matrix(~ x + g, d, "zero")
  expect_equal(colnames(M), c("(Intercept)", "x", "gb"))
  expect_equal(nrow(M), 3)
  expect_equal(ncol(one_sided_matrix(~ 1, d, "zero")), 1)
})

test_that("one_sided_matrix() rejects invalid formulas and missing values", {
  d <- data.frame(x = c(1, NA, 3))
  expect_error(one_sided_matrix(y ~ x, d, "zero"), "one-sided")
  expect_error(one_sided_matrix(~ f(x, model = "iid"), d, "zero"),
               "fixed effects only")
  expect_error(one_sided_matrix(~ x, d, "zero"), "Missing values")
})

test_that("default_init() starts intercepts from the data and slopes at zero", {
  y  <- c(0, 0, 1, 0.2, 0.5, 0.7, 0.4, 0.6)
  V  <- cbind("(Intercept)" = 1, x = 1:8)
  Z0 <- cbind("(Intercept)" = rep(1, 8))
  Z1 <- cbind("(Intercept)" = 1, z = 8:1)

  init <- default_init(y, V, Z0, Z1)
  expect_length(init, 5)
  expect_true(is.finite(init[1]))           # log(phi) from the moments
  expect_equal(init[2], 0)                  # precision slope
  expect_equal(init[3], qlogis(2 / 8))      # proportion of zeros
  expect_equal(init[4], qlogis(1 / 6))      # proportion of ones among y > 0
  expect_equal(init[5], 0)                  # one slope
})

test_that("bessel_g() matches equation (8) of the bessel regression paper", {
  phi <- c(0.1, 1, 10)
  e1 <- vapply(phi, function(p) {
    integrate(function(u) exp(-p * u) / u, 1, Inf, rel.tol = 1e-10)$value
  }, numeric(1))
  expect_equal(bessel_g(phi), (1 - phi + phi^2 * exp(phi) * e1) / 2,
               tolerance = 1e-6)
})

test_that("bessel_phi() inverts bessel_g() and stays finite at the limits", {
  for (phi in c(0.1, 5, 1000)) {
    expect_equal(bessel_phi(bessel_g(phi)), phi, tolerance = 1e-3)
  }
  expect_true(is.finite(log(bessel_phi(0.9))))
  expect_true(is.finite(log(bessel_phi(1e-12))))
})
