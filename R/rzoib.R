#' Simulate from a zero-and-one inflated beta distribution
#'
#' Draws random values from the ZOIB distribution with the parametrisation
#' used by [zoib_inla()]:
#'
#' \deqn{P(y = 0) = p_0, \quad P(y = 1) = q_1 (1 - p_0),}
#' \deqn{y \mid 0 < y < 1 \sim \mathrm{Beta}(\mu\phi, (1 - \mu)\phi).}
#'
#' All parameters are recycled to length `n`, so they can be vectors, for
#' example computed from covariates.
#'
#' @param n Number of values to draw.
#' @param mu Mean of the beta part, in (0, 1).
#' @param phi Precision of the beta part, positive.
#' @param p0 Probability of a zero, in \[0, 1\].
#' @param q1 Probability of a one given that the value is not zero,
#'   \eqn{P(y = 1 \mid y > 0)}, in \[0, 1\].
#'
#' @return A numeric vector of length `n` with values in \[0, 1\].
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
#' @export
rzoib <- function(n, mu, phi, p0, q1) {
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

  # One uniform draw splits [0, 1] into the three parts: zero, one and beta
  u <- stats::runif(n)
  y <- stats::rbeta(n, mu * phi, (1 - mu) * phi)
  y[u < p0] <- 0
  y[u >= p0 & u < p0 + q1 * (1 - p0)] <- 1
  y
}
