# Simulate ZOIB data with the parametrisation used by zoib_inla().
# testthat loads helper-*.R files automatically before running the tests.
simulate_zoib <- function(n = 1000, seed = 1234, family = "beta") {
  set.seed(seed)
  x1 <- rbinom(n, 1, 0.5)
  x2 <- runif(n, -1, 1)
  x3 <- rnorm(n)

  truth <- list(
    mean      = c(0.3, 1.6, 0.5),     # (Intercept), x1, x2
    precision = c(3, 0.5),            # (Intercept), x1
    zero      = c(-2, 0.5),           # (Intercept), x2
    one       = c(-1.5, -0.8, 0.6)    # (Intercept), x1, x3
  )

  y <- rzoib(n,
             mu  = plogis(cbind(1, x1, x2) %*% truth$mean),
             phi = exp(cbind(1, x1) %*% truth$precision),
             p0  = plogis(cbind(1, x2) %*% truth$zero),
             q1  = plogis(cbind(1, x1, x3) %*% truth$one),
             family = family)

  list(data = data.frame(y = y, x1 = x1, x2 = x2, x3 = x3), truth = truth)
}
