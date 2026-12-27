# zoibINLA 0.3.1

* The compiled code now sets `R_forceSymbols()`, as the development version of R
  asks. The models and their results do not change.
* The title of the package is now in the title case that CRAN uses.

# zoibINLA 0.3.0

* `zoib_inla()` now also fits zero-inflated and one-inflated models. It chooses
  the model from the response: a part without zeros or without ones is left
  out, with a message. Before, that part was kept and estimated from its prior,
  with a warning.
* `zoib_inla()` now gives an error when the response has no zeros and no ones,
  because no inflated model applies.
* In `rzoib()`, `p0` and `q1` now have a default of 0.

# zoibINLA 0.2.0

* `zoib_inla()` and `rzoib()` have a new argument `family`. Use
  `family = "bessel"` for the bessel distribution of Barreto-Souza, Mayrink
  and Simas (2020) in place of the beta.
* The documentation cites Ferrari and Cribari-Neto (2004) for the
  parametrisation of the beta distribution.
* `src/cgeneric.h` now has the copyright and license notice of the INLA
  package, and no longer needs OpenMP to compile.

# zoibINLA 0.1.0

* Initial package structure.
* Added `zoib_inla()`, a ZOIB regression with a custom log-likelihood in C.
* `zoib_inla()` now returns the `inla` object, with class
  `c("zoib_inla", "inla")`, so all INLA functions work on the result.
* `zoib_inla()` now gives a clear error when `data` is not a data frame.
* Added `rzoib()` to simulate from the ZOIB distribution.
* Added a vignette: `vignette("zoibINLA")`.
