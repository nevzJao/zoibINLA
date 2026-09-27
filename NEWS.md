# zoibINLA 0.1.0

# zoibINLA 0.0.0.9000

* Initial package structure.
* Added `zoib_inla()`, a ZOIB regression with a custom log-likelihood in C.
* `zoib_inla()` now returns the `inla` object, with class
  `c("zoib_inla", "inla")`, so all INLA functions work on the result.
* `zoib_inla()` now gives a clear error when `data` is not a data frame.
* Added `rzoib()` to simulate from the ZOIB distribution.
* Added a vignette: `vignette("zoibINLA")`.
