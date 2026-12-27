# Tests of zoib_inla(). They need INLA, so the whole file is skipped when
# INLA is not installed, and on CRAN because each fit takes a few seconds.
skip_if_not_installed("INLA")
skip_on_cran()
suppressPackageStartupMessages(library(INLA))

sim <- simulate_zoib()
fit <- zoib_inla(y ~ x1 + x2, data = sim$data, precision = ~ x1,
                 zero = ~ x2, one = ~ x1 + x3)

test_that("zoib_inla() returns an inla object with the zoib information", {
  expect_s3_class(fit, "inla")
  expect_equal(class(fit)[1], "zoib_inla")
  expect_equal(fit$zoib$n_theta, 7)
  expect_equal(fit$zoib$theta_names,
               c("precision_(Intercept)", "precision_x1",
                 "zero_(Intercept)", "zero_x2",
                 "one_(Intercept)", "one_x1", "one_x3"))
  expect_equal(sum(fit$zoib$counts), nrow(sim$data))
})

test_that("zoib_inla() recovers the simulated parameters", {
  s <- summary(fit)
  est <- rbind(s$mean, s$precision, s$zero, s$one)
  truth <- unlist(sim$truth, use.names = FALSE)
  # Distance from the truth in posterior standard deviations
  z <- abs(est$mean - truth) / est$sd
  expect_true(all(z < 4))
})

test_that("summary() groups and names the coefficients", {
  s <- summary(fit)
  expect_s3_class(s, "summary.zoib_inla")
  expect_equal(rownames(s$zero), c("zero_(Intercept)", "zero_x2"))
  expect_equal(nrow(s$other), 0)
  expect_output(print(s), "Zeros, logit P\\(y = 0\\)")
})

test_that("INLA functions work on the result", {
  hpd <- inla.hpdmarginal(0.95, fit$marginals.fixed$x1)
  expect_true(hpd[1] < hpd[2])
})

test_that("zoib_inla() checks its arguments", {
  expect_error(zoib_inla(y ~ x1, data = df), "data frame")
  expect_error(zoib_inla(y ~ x1, data = sim$data, family = "gaussian"),
               "should be one of")
  expect_error(zoib_inla(y ~ x1, data = sim$data, control.family = list()),
               "set by zoib_inla")
  expect_error(zoib_inla(y ~ x1, data = sim$data,
                         zero = ~ f(x2, model = "iid")),
               "fixed effects only")
  expect_error(zoib_inla(y ~ x1, data = sim$data, init = 1:2),
               "'init' must be")
})

test_that("f() terms work in the mean, with their hyperparameters last", {
  d <- sim$data
  d$group <- rep(1:20, length.out = nrow(d))
  fit_re <- zoib_inla(y ~ x1 + x2 + f(group, model = "iid"), data = d,
                      precision = ~ x1, zero = ~ x2, one = ~ x1 + x3)
  s <- summary(fit_re)
  expect_equal(nrow(s$other), 1)
  expect_match(rownames(s$other), "group")
})

test_that("the bessel family recovers the simulated parameters", {
  sim_bessel <- simulate_zoib(family = "bessel")
  fit_bessel <- zoib_inla(y ~ x1 + x2, data = sim_bessel$data,
                          precision = ~ x1, zero = ~ x2, one = ~ x1 + x3,
                          family = "bessel")
  s <- summary(fit_bessel)
  est <- rbind(s$mean, s$precision, s$zero, s$one)
  truth <- unlist(sim_bessel$truth, use.names = FALSE)
  z <- abs(est$mean - truth) / est$sd
  expect_true(all(z < 4))
  expect_output(print(s), "inflated bessel regression")
})

test_that("the model is chosen from the zeros and ones in the response", {
  set.seed(7)
  n <- 500
  d <- data.frame(x = runif(n, -1, 1))
  mu <- plogis(0.3 + d$x)

  # Zeros only: the 'one' formula is not used
  d$y <- rzoib(n, mu, phi = 20, p0 = plogis(-1 + d$x))
  expect_message(
    fit_zero <- zoib_inla(y ~ x, data = d, zero = ~ x, num.threads = "1:1"),
    "No ones in the response: fitting a zero-inflated beta"
  )
  s <- summary(fit_zero)
  expect_equal(fit_zero$zoib$theta_names,
               c("precision_(Intercept)", "zero_(Intercept)", "zero_x"))
  expect_equal(nrow(s$one), 0)
  expect_output(print(s), "^Zero-inflated beta regression")
  est <- rbind(s$mean, s$precision, s$zero)
  expect_true(all(abs(est$mean - c(0.3, 1, log(20), -1, 1)) / est$sd < 4))

  # Ones only, with the bessel family
  d$y <- rzoib(n, mu, phi = 20, q1 = plogis(-1 + d$x), family = "bessel")
  expect_message(
    fit_one <- zoib_inla(y ~ x, data = d, one = ~ x, family = "bessel",
                         num.threads = "1:1"),
    "No zeros in the response: fitting a one-inflated bessel"
  )
  s <- summary(fit_one)
  expect_equal(fit_one$zoib$theta_names,
               c("precision_(Intercept)", "one_(Intercept)", "one_x"))
  expect_equal(nrow(s$zero), 0)
  est <- rbind(s$mean, s$precision, s$one)
  expect_true(all(abs(est$mean - c(0.3, 1, log(20), -1, 1)) / est$sd < 4))

  # Neither zeros nor ones: not an inflated model
  d$y <- rzoib(n, mu, phi = 20)
  expect_error(zoib_inla(y ~ x, data = d), "no zeros and no ones")
})

test_that("zoib_inla() needs a coefficient in each part of the model", {
  expect_error(zoib_inla(y ~ x1, data = sim$data, zero = ~ 0),
               "at least one coefficient")
})
