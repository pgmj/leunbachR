# Changelog

## leunbachR (development version)

- [`leunbach_ipf()`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_ipf.md)
  has corrected degrees of freedom for the likelihood ratio test, which
  were often too high. **Asymptotic p-values change.** Use the new
  argument `df_type = "digram"` to get the values that DIGRAM reports.
- [`leunbach_ipf()`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_ipf.md)
  stops on invalid scores, which were removed without a message before,
  and on invalid maximum scores. **Results based on data with scores
  above the maximum, negative scores or decimals should be recomputed.**
- [`leunbach_ipf()`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_ipf.md)
  is much faster, has a new convergence rule (see `tol` and `max_iter`)
  and warns if the estimation does not converge. **Estimates change for
  long tests that did not converge before.**
- [`leunbach_bootstrap()`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_bootstrap.md)
  and
  [`leunbach_indirect_bootstrap()`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_indirect_bootstrap.md):
  - The average SEE is weighted by score frequency, following DIGRAM’s
    convention. **The average SEE changes.**
  - The same `seed` gives the same results in parallel and sequentially.
    **Seeded results from parallel runs change.**
  - `max_iter` and `tol` from the fit are used. **Results change for
    fits with other values than the defaults.**
  - The number of samples that did not converge is reported.
  - `options(mc.cores)` is used when `n_cores` is not specified. If
    neither is set, the bootstrap runs sequentially with a warning.
  - Random numbers drawn after a call with `seed`, and `mirai` daemons
    started by the user, are no longer affected.
- Indirect equating stops if the anchor test has different maximum
  scores in the two fits.
- [`summary()`](https://rdrr.io/r/base/summary.html) of a
  [`leunbach_ipf()`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_ipf.md)
  fit describes the direction of the Goodman-Kruskal gamma test
  correctly. The p-value does not change.
- R 3.6.0 or later is required.

## leunbachR 0.1.0

CRAN release: 2026-06-02

CRAN release: 2026-06-02

- First CRAN submission.
- Made `mirai` an optional Suggest; parallel processing is opt-in via
  `parallel = TRUE` and an explicit `n_cores` value. The package now has
  no hard dependencies beyond base R.
- Moved example datasets to `inst/extdata/` and updated the vignette to
  load them via
  [`system.file()`](https://rdrr.io/r/base/system.file.html).
- Replaced non-ASCII characters in documentation and console output.
- Added unit tests under `tests/testthat/` and runnable examples for all
  exported functions.

## leunbachR 0.0.3.1 (2026-01-27)

- Removed theta values output from indirect equating print functions.

## leunbachR 0.0.3 (2026-01-23)

- Fix for LRT df calculations.
- Fix for gamma test SE, p-value, reverse one-sided test.
- Fix for indirect equating boundary case.
- Fix for text labels of tests in indirect equating output.

## leunbachR 0.0.2 (2026-01-20)

- Theta scores added to output.
- Vignette describes how to export bootstrap equating table to CSV file.

## leunbachR 0.0.1 (2026-01-15)

- Initial release
