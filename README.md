# zoibINLA

<!-- badges: start -->
<!-- badges: end -->

zoibINLA fits zero-and-one inflated beta (ZOIB) and zero-and-one inflated
bessel regression models with [INLA](https://www.r-inla.org), using a custom
log-likelihood written in C.

Proportions, rates and other responses in [0, 1] often have exact zeros and
ones, which the beta and bessel distributions cannot handle. The inflated
model combines a probability of zero, a probability of one and a continuous
distribution for the values in between, each with its own covariates:

- **Zeros:** P(y = 0) = p0, with logit(p0) = Z0 γ0
- **Ones:** P(y = 1) = q1 (1 − p0), with logit(q1) = Z1 γ1
- **Values in (0, 1):** a beta or bessel distribution with mean μ and
  precision φ, with logit(μ) = η and log(φ) = V λ

Choose the distribution of the values in (0, 1) with the `family` argument:

| `family` | Distribution | Reference |
|---|---|---|
| `"beta"` (default) | Beta(μφ, (1 − μ)φ) | [Ferrari and Cribari-Neto (2004)](https://doi.org/10.1080/0266476042000214501) |
| `"bessel"` | Bessel(μ, φ) | [Barreto-Souza, Mayrink and Simas (2020)](https://arxiv.org/abs/2003.05157) |

You do not need to say which inflation you have: `zoib_inla()` chooses the
model from the response and tells you when it leaves a part out.

| Zeros | Ones | Model |
|---|---|---|
| yes | yes | zero-and-one inflated (ZOIB) |
| yes | no | zero-inflated (ZIB) |
| no | yes | one-inflated (OIB) |
| no | no | none: the function stops with an error |

The mean is modelled through the INLA linear predictor η, so it accepts
random effects and all other `f()` terms. The result is a regular `inla`
object, so all INLA functions work on it.

## Installation

zoibINLA depends on INLA, which is not on CRAN. Install INLA first:

``` r
install.packages(
  "INLA",
  repos = c(getOption("repos"),
            INLA = "https://inla.r-inla-download.org/R/stable"),
  dep = TRUE
)
```

See the [INLA website](https://www.r-inla.org/download/) for details.

Then install zoibINLA from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("nevzJao/zoibINLA")
```

zoibINLA has C code, so installing it from GitHub needs a C compiler:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, or the
Xcode Command Line Tools on macOS (`xcode-select --install`).

## Example

``` r
library(INLA)
library(zoibINLA)

# Simulate data
set.seed(1)
n <- 1000
d <- data.frame(x1 = rbinom(n, 1, 0.5), x2 = runif(n, -1, 1))
d$y <- rzoib(n,
             mu  = plogis(0.3 + 1.6 * d$x1 + 0.5 * d$x2),
             phi = exp(3 + 0.5 * d$x1),
             p0  = plogis(-2 + 0.5 * d$x2),
             q1  = plogis(-1.5))

# Fit the model: one formula for each part
fit <- zoib_inla(y ~ x1 + x2, data = d,
                 precision = ~ x1,
                 zero = ~ x2,
                 one = ~ 1)

summary(fit)
```

`summary()` groups the results by model part and names each coefficient
after its covariate, such as `zero_x2`. Since `fit` is an `inla` object,
INLA functions work on it directly:

``` r
inla.hpdmarginal(0.95, fit$marginals.fixed$x1)
```

### Bessel distribution

Set `family = "bessel"` in both `rzoib()` and `zoib_inla()`. The formulas and
the output work in the same way:

``` r
d$y_bessel <- rzoib(n,
                    mu  = plogis(0.3 + 1.6 * d$x1 + 0.5 * d$x2),
                    phi = exp(3 + 0.5 * d$x1),
                    p0  = plogis(-2 + 0.5 * d$x2),
                    q1  = plogis(-1.5),
                    family = "bessel")

fit_bessel <- zoib_inla(y_bessel ~ x1 + x2, data = d,
                        precision = ~ x1,
                        zero = ~ x2,
                        one = ~ 1,
                        family = "bessel")

summary(fit_bessel)
```

## Things to know

- **Only the mean accepts `f()` terms.** The coefficients of the precision
  and of the zero and one parts are INLA hyperparameters, so their formulas
  accept fixed effects only.
- **The precision depends on the family.** The same φ gives different
  variances in the beta and in the bessel, so do not compare the precision
  coefficients of the two directly.
- **Priors.** All coefficients have normal priors with mean zero and
  standard deviation 10 by default. Change them with the `sigma` argument.

## License

GPL (>= 2).
