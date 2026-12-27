# Internal helpers for zoib_inla(). None of these are exported.

# Fill in the default prior standard deviations and validate user values.
check_sigma <- function(sigma) {
  default <- c(mean = 10, precision = 10, inflation = 10)
  if (!is.numeric(sigma) || is.null(names(sigma)) ||
      !all(names(sigma) %in% names(default))) {
    stop("'sigma' must be a named numeric vector with elements ",
         "'mean', 'precision' and/or 'inflation'.", call. = FALSE)
  }
  if (any(!is.finite(sigma) | sigma <= 0)) {
    stop("All elements of 'sigma' must be positive.", call. = FALSE)
  }
  default[names(sigma)] <- sigma
  default
}

# Validate the response of a ZOIB model.
check_response <- function(y) {
  if (!is.numeric(y)) {
    stop("The response must be numeric.", call. = FALSE)
  }
  if (anyNA(y)) {
    stop("Missing values in the response are not supported yet.",
         call. = FALSE)
  }
  if (any(y < 0 | y > 1)) {
    stop("The response must lie in [0, 1].", call. = FALSE)
  }
  if (!any(y > 0 & y < 1)) {
    stop("There are no observations in (0, 1) for the beta part.",
         call. = FALSE)
  }
  if (!any(y == 0)) {
    warning("No zeros observed: the 'zero' coefficients will be driven ",
            "by the prior.", call. = FALSE)
  }
  if (!any(y == 1)) {
    warning("No ones observed: the 'one' coefficients will be driven ",
            "by the prior.", call. = FALSE)
  }
  invisible(y)
}

# Design matrix of a one-sided formula with fixed effects only.
one_sided_matrix <- function(f, data, what) {
  if (!inherits(f, "formula") || length(f) != 2L) {
    stop("'", what, "' must be a one-sided formula, such as ~ x1 + x2.",
         call. = FALSE)
  }
  if ("f" %in% all.names(f)) {
    stop("'", what, "' accepts fixed effects only; f() terms go in the ",
         "mean formula.", call. = FALSE)
  }
  mf <- stats::model.frame(f, data, na.action = stats::na.pass)
  M <- stats::model.matrix(f, mf)
  if (anyNA(M)) {
    stop("Missing values in the covariates of '", what,
         "' are not supported.", call. = FALSE)
  }
  M
}

# Initial values for the hyperparameters (lambda, gamma0, gamma1):
# intercepts from simple moment estimates, all other coefficients at zero.
default_init <- function(y, V, Z0, Z1, family = "beta") {
  n <- length(y)
  clamp <- function(p) min(max(p, 0.5 / n), 1 - 0.5 / n)

  interior <- y[y > 0 & y < 1]
  phi <- 10
  if (length(interior) > 1) {
    m <- mean(interior)
    v <- stats::var(interior)
    if (is.finite(v) && v > 0 && m * (1 - m) / v - 1 > 0) {
      phi <- if (family == "bessel") {
        bessel_phi(v / (m * (1 - m)))
      } else {
        m * (1 - m) / v - 1
      }
    }
  }

  c(intercept_start(V, log(phi)),
    intercept_start(Z0, stats::qlogis(clamp(mean(y == 0)))),
    intercept_start(Z1, stats::qlogis(clamp(mean(y[y > 0] == 1)))))
}

# Var(y) / (mu * (1 - mu)) of the bessel distribution. This is equation (8) of
# Barreto-Souza, Mayrink and Simas (2020), (1 - phi + phi^2 exp(phi) E1(phi)) / 2,
# written as a single integral to avoid cancellation when phi is large.
bessel_g <- function(phi) {
  vapply(phi, function(p) {
    stats::integrate(function(t) t^2 * exp(-t) / (t + p), 0, Inf,
                     rel.tol = 1e-8)$value / 2
  }, numeric(1))
}

# Precision of the bessel distribution with a given bessel_g(phi). The result
# is only a starting value, so it is kept within [exp(-5), exp(15)].
bessel_phi <- function(g) {
  lim <- c(-5, 15)
  if (g >= bessel_g(exp(lim[1]))) return(exp(lim[1]))
  if (g <= bessel_g(exp(lim[2]))) return(exp(lim[2]))
  exp(stats::uniroot(function(l) log(bessel_g(exp(l))) - log(g), lim)$root)
}

# Vector of zeros with `value` at the intercept column, if there is one.
intercept_start <- function(M, value) {
  start <- numeric(ncol(M))
  start[colnames(M) == "(Intercept)"] <- value
  start
}
