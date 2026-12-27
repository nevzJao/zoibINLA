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
