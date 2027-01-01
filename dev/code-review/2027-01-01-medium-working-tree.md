# Code review 2027-01-01: uncommitted changes, medium

Scope: all uncommitted changes on top of commit 65b65df, after the fixes in `2027-01-01-high-R-folder.md`.
No finding has to be fixed before the changes are committed. All existing tests passed in the review.

| # | Finding | Location | Severity | Checked | Status |
|---|---|---|---|---|---|
| 1 | Bootstrap ignores the user's `tol` and `max_iter` | `R/bootstrap_direct.R:353`, `R/equate_indirect.R:737`, `:762` | pre-existing | by reading; timing from the review | fixed 2027-01-01 |
| 2 | Number of bootstrap samples that did not converge is not shown | same lines | nit | by reading | fixed 2027-01-01 |
| 3 | Bootstrap refits calculate df that are not used | `R/ipf.R:564` | nit | by reading; timing from the review | fixed 2027-01-01 |
| 4 | Invalid `max_score1` or `max_score2` gives an unclear error or is accepted | `R/helpers.R:696` | nit | reproduced | fixed 2027-01-01 |
| 5 | Indirect example in the vignette does not specify maximum scores | `vignettes/leunbachR.Rmd`, `fit_ab` and `fit_bc` | nit | by reading | fixed 2027-01-01 |

Line numbers refer to the working tree on 2027-01-01, before the fixes.

**1. Settings not passed on.** The refits call `leunbach_ipf()` with the default `tol` and `max_iter`, and the fit object does
not store the values that were used. The new warning tells users to raise `max_iter`. If they do, the observed LR comes from
a more precise fit than the bootstrap LRs it is compared with. A higher `tol` does not make the bootstrap faster: with
simulated 0-30 scores (n = 1000), 20 samples took 11.8 s with `tol = 1e-3`, the same as with the default.
Suggested fix: store `tol` and `max_iter` in the fit and use them in the refits.

**2. Convergence in the bootstrap.** `suppressWarnings()` hides the warning, and `converged` is not kept. The printed number of
valid samples includes those that did not converge. This is documented, but the number is not available.
Suggested fix: store and print the number of samples that did not converge.

**3. Unused df.** `calculate_df()` took 0.055 s for 0-60 scores and 0.66 s for 0-100 scores. For 1000 samples of the latter
this is about 11 minutes. Suggested fix: skip the calculation in the refits.

**4. Maximum score.** `max_score1 = NA` gives "missing value where TRUE/FALSE needed" and `"5"` gives "non-numeric argument to
binary operator". `5.5` is accepted when the highest score is 5. Suggested fix: check that the maximum is one whole number
of 0 or more.

**5. Vignette.** The direct example says to specify the maximum scores, but the indirect example does not do it. With data
where the highest anchor score differs between the samples, a copy of the example stops with an error.
Suggested fix: `max_score1 = 10, max_score2 = 10` in both calls, after checking that 10 is the maximum for all three tests.

## Fixes (2027-01-01)

- **1.** The fit stores `max_iter` and `tol`, and the refits use them through `refit_bootstrap()` in `R/helpers.R`. Fits saved
  with version 0.1.0 do not have these values, and then the defaults are used.
- **2.** Both bootstrap functions return `n_not_converged`, and print it when it is above 0. In the indirect bootstrap, a
  sample is counted when one or both models did not converge. These samples are still included in the results.
- **3.** The refits use `df_type = "digram"`, which does not need the rank calculation. The df from the refits are not used. With
  simulated 0-100 scores, one fit with `tol = 1` took 1.2 s instead of 1.9 s (one run of each).
- **4.** `check_max_score()` in `R/helpers.R` stops unless the maximum is a single whole number of 0 or more.
- **5.** Both models in the indirect example have maximum scores of 10. Each test in `data1.csv` has 10 dichotomous items.

Checks: all tests pass, including new tests for 1, 2 and 4. `R CMD check --as-cran` including the vignette gives Status OK
(without manual and the CRAN incoming check). With default settings, results for `data1.csv` are identical before and after
the changes: two fits, a seeded direct bootstrap and a seeded indirect bootstrap (40 samples each). Help pages were generated
in a copy, as before, and only the three changed files were taken from it.
