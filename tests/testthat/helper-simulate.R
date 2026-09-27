# Simulate ZOIB data with the parametrisation used by zoib_inla().
# testthat loads helper-*.R files automatically before running the tests.
simulate_zoib <- function(n = 1000, seed = 1234) {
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

  mu  <- plogis(cbind(1, x1, x2) %*% truth$mean)
  phi <- exp(cbind(1, x1) %*% truth$precision)
  p0  <- plogis(cbind(1, x2) %*% truth$zero)
  q1  <- plogis(cbind(1, x1, x3) %*% truth$one)   # P(y = 1 | y > 0)

  u <- runif(n)
  y <- rbeta(n, mu * phi, (1 - mu) * phi)
  y[u < p0] <- 0
  y[u >= p0 & u < p0 + q1 * (1 - p0)] <- 1

  list(data = data.frame(y = y, x1 = x1, x2 = x2, x3 = x3), truth = truth)
}
