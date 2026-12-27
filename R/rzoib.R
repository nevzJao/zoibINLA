#' Simulate from a zero-and-one inflated beta distribution
#'
#' Draws random values from the ZOIB distribution with the parametrisation
#' used by [zoib_inla()]:
#'
#' \deqn{P(y = 0) = p_0, \quad P(y = 1) = q_1 (1 - p_0),}
#' \deqn{y \mid 0 < y < 1 \sim \mathrm{Beta}(\mu\phi, (1 - \mu)\phi).}
#'
#' With `family = "bessel"`, the values in (0, 1) follow the bessel
#' distribution of Barreto-Souza, Mayrink and Simas (2020) instead of the beta.
#' It is simulated as \eqn{Y_1 / (Y_1 + Y_2)}, where \eqn{Y_1} and \eqn{Y_2} are
#' independent inverse-Gaussian variables.
#'
#' All parameters are recycled to length `n`, so they can be vectors, for
#' example computed from covariates.
#'
#' @param n Number of values to draw.
#' @param mu Mean of the beta or bessel part, in (0, 1).
#' @param phi Precision of the beta or bessel part, positive.
#' @param p0 Probability of a zero, in \[0, 1\]. With the default of 0, there
#'   are no zeros (one-inflated distribution).
#' @param q1 Probability of a one given that the value is not zero,
#'   \eqn{P(y = 1 \mid y > 0)}, in \[0, 1\]. With the default of 0, there are no
#'   ones (zero-inflated distribution).
#' @param family Distribution of the values in (0, 1): `"beta"` (the default)
#'   or `"bessel"`.
#'
#' @return A numeric vector of length `n` with values in \[0, 1\].
#'
#' @inherit zoib_inla references
#'
#' @examples
#' set.seed(1)
#' y <- rzoib(1000, mu = 0.6, phi = 20, p0 = 0.1, q1 = 0.2)
#' mean(y == 0)   # close to 0.1
#' mean(y == 1)   # close to 0.2 * (1 - 0.1) = 0.18
#'
#' # Parameters that depend on a covariate
#' x <- runif(1000, -1, 1)
#' y <- rzoib(1000, mu = plogis(0.5 + x), phi = 20,
#'            p0 = plogis(-2 + x), q1 = 0.2)
#'
#' # Bessel distribution for the values in (0, 1)
#' y <- rzoib(1000, mu = 0.6, phi = 20, p0 = 0.1, q1 = 0.2, family = "bessel")
#' @export
rzoib <- function(n, mu, phi, p0 = 0, q1 = 0, family = c("beta", "bessel")) {
  family <- match.arg(family)
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 0 ||
      n != round(n)) {
    stop("'n' must be a single non-negative whole number.", call. = FALSE)
  }
  args <- list(mu = mu, phi = phi, p0 = p0, q1 = q1)
  for (name in names(args)) {
    if (!is.numeric(args[[name]]) || length(args[[name]]) == 0L ||
        anyNA(args[[name]])) {
      stop("'", name, "' must be a numeric vector without missing values.",
           call. = FALSE)
    }
  }
  if (any(mu <= 0 | mu >= 1)) {
    stop("'mu' must lie in (0, 1).", call. = FALSE)
  }
  if (any(phi <= 0)) {
    stop("'phi' must be positive.", call. = FALSE)
  }
  if (any(p0 < 0 | p0 > 1) || any(q1 < 0 | q1 > 1)) {
    stop("'p0' and 'q1' must lie in [0, 1].", call. = FALSE)
  }

  mu  <- rep_len(as.vector(mu), n)
  phi <- rep_len(as.vector(phi), n)
  p0  <- rep_len(as.vector(p0), n)
  q1  <- rep_len(as.vector(q1), n)

  # One uniform draw splits [0, 1] into the three parts: zero, one and (0, 1)
  u <- stats::runif(n)
  y <- if (family == "bessel") {
    y1 <- rinvgauss(mu * phi)
    y1 / (y1 + rinvgauss((1 - mu) * phi))
  } else {
    stats::rbeta(n, mu * phi, (1 - mu) * phi)
  }
  y[u < p0] <- 0
  y[u >= p0 & u < p0 + q1 * (1 - p0)] <- 1
  y
}

# Inverse-Gaussian draws with mean a and shape a^2, one for each element of a,
# with the method of Michael, Schucany and Haas (1976). The smaller root is
# written as a^2 / larger root to avoid cancellation.
rinvgauss <- function(a) {
  n <- length(a)
  w <- stats::rnorm(n)^2
  x <- a^2 / (a + (w + sqrt(w^2 + 4 * a * w)) / 2)
  ifelse(stats::runif(n) <= a / (a + x), x, a^2 / x)
}
