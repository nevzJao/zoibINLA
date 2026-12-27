#' Zero- and/or one-inflated beta and bessel regression with INLA
#'
#' @description
#' Fits a zero-and-one inflated beta (ZOIB) regression with 'INLA', using a
#' custom log-likelihood written in C (the `cloglike` family). The values in
#' (0, 1) can also follow the bessel distribution instead of the beta. The
#' model is
#'
#' \deqn{P(y = 0) = p_0 = \mathrm{logit}^{-1}(Z_0 \gamma_0)}
#' \deqn{P(y = 1) = p_1 = \mathrm{logit}^{-1}(Z_1 \gamma_1)(1 - p_0)}
#' \deqn{y \mid 0 < y < 1 \sim \mathrm{Beta}(\mu\phi, (1 - \mu)\phi)}
#'
#' with \eqn{\mathrm{logit}(\mu) = \eta} and \eqn{\log(\phi) = V\lambda}. With
#' `family = "bessel"`, the last line becomes
#' \eqn{y \mid 0 < y < 1 \sim \mathrm{Bessel}(\mu, \phi)}.
#'
#' If the response has no zeros or no ones, that part is left out of the
#' model. See 'Choice of the model' below.
#'
#' @section Choice of the model:
#' The model is chosen from the response, so there is no argument for it:
#'
#' \tabular{lll}{
#'   \strong{Zeros} \tab \strong{Ones} \tab \strong{Model} \cr
#'   yes \tab yes \tab zero-and-one inflated \cr
#'   yes \tab no  \tab zero-inflated, with \eqn{p_1 = 0} \cr
#'   no  \tab yes \tab one-inflated, with \eqn{p_0 = 0} \cr
#'   no  \tab no  \tab none: the function stops with an error
#' }
#'
#' When a part is left out, its formula (`zero` or `one`) is not used and a
#' message says so.
#'
#' @details
#' The mean is modelled through the INLA linear predictor \eqn{\eta}, so
#' `formula` accepts fixed effects and `f()` terms. The coefficients of the
#' precision (\eqn{\lambda}) and of the inflation parts (\eqn{\gamma_0},
#' \eqn{\gamma_1}) are hyperparameters, so `precision`, `zero` and `one`
#' accept fixed effects only. Keep the total number of these coefficients
#' small: INLA integrates over hyperparameters numerically, and both speed
#' and accuracy degrade beyond roughly 10 to 15 of them.
#'
#' The beta distribution has the mean and precision parametrisation of Ferrari
#' and Cribari-Neto (2004).
#'
#' The bessel distribution of Barreto-Souza, Mayrink and Simas (2020) has
#' density
#'
#' \deqn{f(y) = \frac{\mu(1 - \mu)\phi e^{\phi}}{\pi [y(1 - y)]^{3/2}}
#'   \frac{K_1(\phi\zeta(y))}{\zeta(y)}, \quad
#'   \zeta(y) = \sqrt{1 + \frac{(y - \mu)^2}{y(1 - y)}},}
#'
#' where \eqn{K_1} is the modified Bessel function of order 1. Its mean is
#' \eqn{\mu}, as in the beta, and \eqn{\phi} is also a precision, but the two
#' variances differ for the same \eqn{\phi}. Do not compare \eqn{\lambda}
#' between the two families directly.
#'
#' All coefficients have independent normal priors with mean zero. Their
#' standard deviations are set with `sigma`.
#'
#' Load 'INLA' with `library(INLA)` before calling this function if
#' `formula` has `f()` terms.
#'
#' @param formula Formula for the mean, e.g. `y ~ x1 + f(id, model = "iid")`.
#' @param data A data frame with the response and all covariates.
#' @param precision One-sided formula for \eqn{\log(\phi)}. Fixed effects
#'   only.
#' @param zero One-sided formula for \eqn{\mathrm{logit}(p_0)}. Fixed effects
#'   only. Not used if the response has no zeros.
#' @param one One-sided formula for \eqn{\mathrm{logit} P(y = 1 \mid y > 0)}.
#'   Fixed effects only. Defaults to `zero`. Not used if the response has no
#'   ones.
#' @param sigma Named numeric vector with the standard deviations of the
#'   normal priors: `mean` (fixed effects of the mean), `precision`
#'   (\eqn{\lambda}) and `inflation` (\eqn{\gamma_0} and \eqn{\gamma_1}).
#'   Elements not given keep their default of 10.
#' @param init Optional numeric vector of initial values for the
#'   hyperparameters, in the order \eqn{\lambda}, \eqn{\gamma_0},
#'   \eqn{\gamma_1}, without the parts left out of the model. By default, intercepts start at values estimated from
#'   the data and all other coefficients start at zero.
#' @param control.fixed Optional list overriding the priors of the mean's
#'   fixed effects set through `sigma`, as in `INLA::control.fixed`.
#' @param family Distribution of the values in (0, 1): `"beta"` (the default)
#'   or `"bessel"`.
#' @param ... Further arguments passed to [INLA::inla()], such as
#'   `control.compute`. `control.family` is set by this function and cannot
#'   be given.
#'
#' @return The fitted `inla` object, with class `c("zoib_inla", "inla")`.
#'   All 'INLA' functions work on it as on any other `inla` object. The
#'   element `zoib` holds the extra information used by the `zoib_inla`
#'   methods: the call, the family, the model that was fitted, the hyperparameter names and the counts of
#'   zeros, ones and values in (0, 1).
#'
#'   In `summary.hyperpar` and `marginals.hyperpar`, the ZOIB coefficients
#'   are the first hyperparameters, in the order given by `zoib$theta_names`.
#'   Each is the coefficient itself, on the scale of its linear predictor:
#'   log(phi) for `precision`, logit for `zero` and `one`.
#'
#' @references
#' Barreto-Souza, W., Mayrink, V. D. and Simas, A. B. (2020). Bessel
#' regression model: Robustness to analyze bounded data. arXiv:2003.05157.
#'
#' Ferrari, S. L. P. and Cribari-Neto, F. (2004). Beta regression for modelling
#' rates and proportions. Journal of Applied Statistics, 31(7), 799-815.
#' \doi{10.1080/0266476042000214501}
#'
#' @examplesIf requireNamespace("INLA", quietly = TRUE)
#' library(INLA)
#' set.seed(1)
#' n <- 300
#' d <- data.frame(x1 = rbinom(n, 1, 0.5), x2 = runif(n, -1, 1))
#' d$y <- rzoib(n, mu = plogis(0.3 + 1.6 * d$x1), phi = exp(3),
#'              p0 = plogis(-2 + 0.5 * d$x2), q1 = plogis(-1.5))
#'
#' # num.threads = "1:1" keeps INLA to a single core; you can leave it out
#' fit <- zoib_inla(y ~ x1, data = d, zero = ~ x2, one = ~ 1,
#'                  num.threads = "1:1")
#' summary(fit)
#'
#' # Any INLA function works on the result
#' inla.hpdmarginal(0.95, fit$marginals.fixed$x1)
#'
#' # Bessel distribution for the values in (0, 1)
#' fit_bessel <- zoib_inla(y ~ x1, data = d, zero = ~ x2, one = ~ 1,
#'                         family = "bessel", num.threads = "1:1")
#' summary(fit_bessel)
#'
#' # Without ones in the response, the model is zero-inflated
#' d$y0 <- rzoib(n, mu = plogis(0.3 + 1.6 * d$x1), phi = exp(3), p0 = 0.2)
#' fit_zero <- zoib_inla(y0 ~ x1, data = d, num.threads = "1:1")
#' fit_zero
#' @export
zoib_inla <- function(formula, data, precision = ~ 1, zero = ~ 1, one = zero,
                      sigma = c(mean = 10, precision = 10, inflation = 10),
                      init = NULL, control.fixed = list(),
                      family = c("beta", "bessel"), ...) {
  call <- match.call()
  family <- match.arg(family)

  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("Package 'INLA' is required. ",
         "See https://www.r-inla.org/download/", call. = FALSE)
  }
  if ("control.family" %in% names(list(...))) {
    stop("'control.family' is set by zoib_inla() and cannot be given.",
         call. = FALSE)
  }
  sigma <- check_sigma(sigma)
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.", call. = FALSE)
  }

  # Response
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop("'formula' must be a two-sided formula, such as y ~ x1 + x2.",
         call. = FALSE)
  }
  y <- eval(formula[[2]], data, environment(formula))
  check_response(y)
  n <- length(y)
  has_zeros <- any(y == 0)
  has_ones <- any(y == 1)
  model <- model_name(has_zeros, has_ones, family)
  if (!has_zeros) {
    message("No zeros in the response: fitting a ", model, " regression. ",
            "'zero' is not used.")
  }
  if (!has_ones) {
    message("No ones in the response: fitting a ", model, " regression. ",
            "'one' is not used.")
  }

  # Design matrices of the hyperparameter parts
  V  <- one_sided_matrix(precision, data, "precision")
  # A part without columns is left out of the model, see src/zoib.c
  no_part <- matrix(0, n, 0)
  Z0 <- if (has_zeros) one_sided_matrix(zero, data, "zero") else no_part
  Z1 <- if (has_ones) one_sided_matrix(one, data, "one") else no_part
  if ((has_zeros && ncol(Z0) == 0) || (has_ones && ncol(Z1) == 0)) {
    stop("'zero' and 'one' need at least one coefficient, such as ~ 1.",
         call. = FALSE)
  }
  if (nrow(V) != n || nrow(Z0) != n || nrow(Z1) != n) {
    stop("The response and the covariates have different numbers of rows.",
         call. = FALSE)
  }

  n_theta <- ncol(V) + ncol(Z0) + ncol(Z1)
  theta_block <- rep(c("precision", "zero", "one"),
                     c(ncol(V), ncol(Z0), ncol(Z1)))
  theta_names <- paste(theta_block, c(colnames(V), colnames(Z0), colnames(Z1)),
                       sep = "_")

  if (is.null(init)) {
    init <- default_init(y, V, Z0, Z1, family)
  } else if (!is.numeric(init) || length(init) != n_theta) {
    stop("'init' must be a numeric vector of length ", n_theta,
         " (lambda, gamma0, gamma1).", call. = FALSE)
  }

  # Custom likelihood defined in src/zoib.c
  cloglike <- INLA::inla.cloglike.define(
    model      = "inla_cloglike_zoib",
    shlib      = .zoib_shlib(),
    n          = n,
    n.theta    = n_theta,
    M2         = as.integer(ncol(V)),
    M30        = as.integer(ncol(Z0)),
    M31        = as.integer(ncol(Z1)),
    family     = match(family, c("beta", "bessel")) - 1L,
    sigma_phi  = sigma[["precision"]],
    sigma_infl = sigma[["inflation"]],
    init       = as.numeric(init)
  )

  # The response carries y and the rows of V, Z0 and Z1, as src/zoib.c expects
  inla_data <- as.list(data)
  inla_data$zoib_response <- INLA::inla.mdata(unname(cbind(y, V, Z0, Z1)))
  inla_formula <- formula
  inla_formula[[2]] <- as.name("zoib_response")

  prec_mean <- 1 / sigma[["mean"]]^2
  control_fixed <- utils::modifyList(
    list(mean.intercept = 0, prec.intercept = prec_mean,
         mean = 0, prec = prec_mean),
    control.fixed
  )

  fit <- INLA::inla(
    inla_formula,
    data = inla_data,
    family = "cloglike",
    control.family = list(cloglike = cloglike),
    control.fixed = control_fixed,
    ...
  )

  # Keep the inla object so that all INLA functions work on the result
  fit$zoib <- list(
    call = call,
    family = family,
    model = model,
    n_theta = n_theta,
    theta_names = theta_names,
    theta_block = theta_block,
    counts = c(zeros = sum(y == 0), ones = sum(y == 1),
               interior = sum(y > 0 & y < 1))
  )
  class(fit) <- c("zoib_inla", class(fit))
  fit
}

#' @export
print.zoib_inla <- function(x, ...) {
  counts <- x$zoib$counts
  cat(model_title(x$zoib$model), "\n\nCall:\n", sep = "")
  print(x$zoib$call)
  cat("\nObservations: ", counts[["zeros"]], " zeros, ",
      counts[["ones"]], " ones, ", counts[["interior"]], " in (0, 1)\n",
      sep = "")
  cat("\nUse summary() to see the posterior summaries.\n")
  invisible(x)
}

#' Summarise a ZOIB fit
#'
#' Posterior summaries of a [zoib_inla()] fit, grouped by model part, with
#' the hyperparameters named after their covariates. For INLA's standard
#' summary, use `NextMethod()` or `INLA:::summary.inla(object)`.
#'
#' @param object An object of class `zoib_inla`.
#' @param ... Not used.
#' @return An object of class `summary.zoib_inla`.
#' @export
summary.zoib_inla <- function(object, ...) {
  cols <- c("mean", "sd", "0.025quant", "0.5quant", "0.975quant")
  info <- object$zoib
  hyper <- object$summary.hyperpar
  idx <- seq_len(info$n_theta)

  # INLA lists the likelihood hyperparameters first, then the latent ones
  zoib <- hyper[idx, cols, drop = FALSE]
  rownames(zoib) <- info$theta_names

  structure(
    list(
      call = info$call,
      family = info$family,
      model = info$model,
      counts = info$counts,
      mean = object$summary.fixed[, cols, drop = FALSE],
      precision = zoib[info$theta_block == "precision", , drop = FALSE],
      zero = zoib[info$theta_block == "zero", , drop = FALSE],
      one = zoib[info$theta_block == "one", , drop = FALSE],
      other = hyper[-idx, cols, drop = FALSE]
    ),
    class = "summary.zoib_inla"
  )
}

#' @export
print.summary.zoib_inla <- function(x, digits = 3, ...) {
  cat(model_title(x$model), "\n\nCall:\n", sep = "")
  print(x$call)
  cat("\nObservations: ", x$counts[["zeros"]], " zeros, ",
      x$counts[["ones"]], " ones, ", x$counts[["interior"]], " in (0, 1)\n",
      sep = "")

  sections <- list(
    "Mean, logit(mu):" = x$mean,
    "Precision, log(phi):" = x$precision,
    "Zeros, logit P(y = 0):" = x$zero,
    "Ones, logit P(y = 1 | y > 0):" = x$one,
    "Other hyperparameters:" = x$other
  )
  for (title in names(sections)) {
    tab <- sections[[title]]
    if (nrow(tab) > 0) {
      cat("\n", title, "\n", sep = "")
      print(round(tab, digits))
    }
  }
  invisible(x)
}
