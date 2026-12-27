test_that("rzoib() draws zeros, ones and beta values in the right proportions", {
  set.seed(42)
  n <- 1e5
  y <- rzoib(n, mu = 0.6, phi = 20, p0 = 0.2, q1 = 0.25)

  expect_length(y, n)
  expect_true(all(y >= 0 & y <= 1))
  expect_equal(mean(y == 0), 0.2, tolerance = 0.02)
  expect_equal(mean(y == 1), 0.25 * (1 - 0.2), tolerance = 0.02)
  expect_equal(mean(y[y > 0 & y < 1]), 0.6, tolerance = 0.02)
})

test_that("rzoib() recycles vector parameters", {
  y <- rzoib(6, mu = c(0.3, 0.7), phi = 10, p0 = c(1, 0), q1 = 0)
  expect_true(all(y[c(1, 3, 5)] == 0))           # p0 = 1
  expect_true(all(y[c(2, 4, 6)] > 0 & y[c(2, 4, 6)] < 1))
})

test_that("rzoib() rejects invalid parameters", {
  expect_error(rzoib(-1, 0.5, 10, 0.1, 0.1), "'n'")
  expect_error(rzoib(10, 1.2, 10, 0.1, 0.1), "'mu'")
  expect_error(rzoib(10, 0.5, -1, 0.1, 0.1), "'phi'")
  expect_error(rzoib(10, 0.5, 10, 1.5, 0.1), "'p0' and 'q1'")
  expect_error(rzoib(10, 0.5, 10, 0.1, NA), "'q1'")
})

test_that("rzoib() draws from the bessel distribution", {
  set.seed(42)
  n <- 1e5
  y <- rzoib(n, mu = 0.3, phi = 5, p0 = 0.2, q1 = 0.25, family = "bessel")
  inside <- y[y > 0 & y < 1]

  expect_equal(mean(y == 0), 0.2, tolerance = 0.02)
  expect_equal(mean(y == 1), 0.25 * (1 - 0.2), tolerance = 0.02)
  expect_equal(mean(inside), 0.3, tolerance = 0.02)
  expect_equal(var(inside), 0.3 * 0.7 * bessel_g(5), tolerance = 0.03)
})
