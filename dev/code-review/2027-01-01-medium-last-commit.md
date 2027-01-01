# Code review 2027-01-01: last commit (65b65df), medium

Scope: `git diff HEAD~1`, which touches `README.md`, `CRAN-SUBMISSION` and `inst/CITATION`.
No R code is in the diff. The R code has **not** been reviewed in full.
Findings were checked by reading the source. No R code was run for that check.

| # | Finding | Location | Severity | Status |
|---|---|---|---|---|
| 1 | Default bootstrap call stops when `mirai` is installed | `R/bootstrap_direct.R:64`, `R/equate_indirect.R:398` | pre-existing bug | fixed 2027-01-01 |
| 2 | README links to an intro article that has no source | `README.md:25` | pre-existing | fixed 2027-01-01 |
| 3 | Citation year follows today's date | `inst/CITATION:6` | nit | fixed 2027-01-01 |
| 4 | GitHub and CRAN versions differ but are both 0.1.0 | `DESCRIPTION`, `inst/CITATION` | nit | fixed 2027-01-01 |
| 5 | README has no development-version install line | `README.md:18` | nit | fixed 2027-01-01 |
| 6 | Same seed gives different results in parallel and sequentially | `R/bootstrap_direct.R` and `R/equate_indirect.R`, `set.seed(seed)` in the single-sample functions | pre-existing bug | fixed 2027-01-01 |

All findings describe the code before the fixes. Line numbers also refer to that version.

**How 1 was fixed:** `parallel = TRUE` stays the default. `n_cores = NULL` now uses `getOption("mc.cores")`,
and if that is unset too, a warning is given and the bootstrap runs sequentially, as in easyRasch2.
The documentation recommends `options(mc.cores = N)` with N = available high-performance cores
(decided by Magnus).

## Pre-existing

**1. Default bootstrap call.** `leunbach_bootstrap()` and `leunbach_indirect_bootstrap()` default to
`parallel = TRUE, n_cores = NULL`. With `mirai` installed, NULL reaches `stop()`. Without `mirai`, the
same call runs sequentially. The `n_cores` help says NULL uses all cores minus one, and NEWS says
parallel is opt-in. Suggested fix: default to `parallel = FALSE` in both functions and correct the help.

**2. Intro link.** `articles/intro.html` has no source in `vignettes/`. An old copy remains in the local
`origin/gh-pages` ref because the workflow deploys with `clean: false`. The live site was not checked.
Suggested fix: link to `articles/leunbachR.html`.

**6. Seeds (found while testing the fix for 1).** `mirai` workers use the L'Ecuyer-CMRG generator and an
ordinary R session uses Mersenne-Twister, so `set.seed(seed)` draws different bootstrap samples in the two
modes. Both are valid samples, but a seeded analysis is not reproduced when the mode changes.
Suggested fix: set the generator kind explicitly next to the seed, as easyRasch2 does. This changes the
results of seeded parallel runs. Then add tests that compare the two modes.

**How 6 was fixed:** `set_seed_pinned()` in `R/helpers.R` sets R's default generators with the seed, in the
main session and in the workers. `restore_rng_kind()` puts the caller's generator back on exit. New tests
compare the two modes for both bootstrap functions, also when the session uses L'Ecuyer-CMRG. Seeded
sequential results were identical to commit 65b65df in a comparison with 30 iterations per function.

## Nits

**3. Citation year.** `format(Sys.Date(), "%Y")` gives 2027 today for a version submitted in May 2026.
Suggested fix: use the year from the package metadata, with a fixed fallback.

**4. Version number.** `inst/CITATION` was added after the SHA recorded in `CRAN-SUBMISSION` (38b2a97).
Suggested fix: bump to 0.1.0.9000 with a NEWS entry.

**5. Development install.** The commit removed the pak/remotes/devtools instructions.
Suggested fix: add one line with `pak::pkg_install("pgmj/leunbachR")`.
