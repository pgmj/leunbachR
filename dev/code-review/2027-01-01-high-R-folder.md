# Code review 2027-01-01: all of `R/`, high

Scope: every file in `R/`, including the uncommitted changes on top of commit 65b65df.
"Reproduced" means that the finding was run again after the review, with a small separate script.
All findings have been fixed or documented, see the three sections on fixes at the end.

| # | Finding | Location | Severity | Checked | Status |
|---|---|---|---|---|---|
| 1 | Bootstrap needs R 3.6.0, DESCRIPTION allows 3.5.0 | `R/helpers.R:637` | important (new) | by reading | fixed 2027-01-01 |
| 2 | LR test df 1 too high when a minimum observed score is 0 | `R/ipf.R:611` | pre-existing | reproduced, 7 DIGRAM results | fixed 2027-01-01, `df_type = "digram"` matches DIGRAM |
| 3 | LR test df too high when a score inside the range is unobserved | `R/ipf.R:580` | pre-existing | reproduced | fixed 2027-01-01, together with 2 |
| 4 | Out-of-range scores are dropped without a message | `R/ipf.R:134` | pre-existing | reproduced | fixed 2027-01-01 |
| 5 | Long tests never reach convergence | `R/ipf.R:289` | pre-existing | reproduced | fixed 2027-01-01 |
| 6 | Indirect equating accepts anchors that do not match | `R/equate_indirect.R:90` | pre-existing | reproduced | fixed 2027-01-01 |
| 7 | Parallel bootstrap closes the user's own mirai workers | `R/bootstrap_direct.R:408`, `R/equate_indirect.R:819` | pre-existing | reproduced | fixed 2027-01-01 |
| 8 | `seed` resets the random number stream of the session | `R/bootstrap_direct.R:87`, `R/equate_indirect.R:423` | pre-existing | reproduced | fixed 2027-01-01 |
| 9 | Indirect bootstrap excludes samples that lack an extreme score | `R/equate_indirect.R:161` | pre-existing | reproduced | documented 2027-01-01 |
| 10 | `summary()` states the gamma test in the wrong direction | `R/ipf.R:751` | pre-existing | DIGRAM source and Nielsen 2020 | fixed 2027-01-01 |

Line numbers refer to the working tree on 2027-01-01.

## Important (introduced by the uncommitted changes)

**1. R version.** `set_seed_pinned()` passes `sample.kind` to `set.seed()`. That argument was added in
R 3.6.0. Not run on R 3.5. Suggested fix: `R (>= 3.6.0)` in DESCRIPTION.

## Pre-existing: results

**2. LR df, minimum score 0.** `calculate_statistics()` adds 1 df when `xmin == 0 || ymin == 0`. The model has
n_gamma + n_delta - 3 free parameters regardless of the minimum score. Two 0/1 scores give a saturated
model (G2 = 0), but the code reports df = 1. The adjustment was added in 0.0.3 (f76d3d0), perhaps to match
DIGRAM. Suggested fix: check the Pascal source, then remove the adjustment or document the difference.

**3. LR df, gaps.** `orbit_df` counts cells whose expected count is always 0. With Test 1 scores 0, 2, 4, 6 and
Test 2 scores 0-4 (n = 1000), the code reports df = 19 and a direct count of cells gives 3.
Suggested fix: count only cells where both `gamma` and `delta` are positive. Affects the asymptotic p-value.

**4. Out-of-range scores.** With `max_score1 = 6` and Test 1 scores up to 10, 355 of 500 respondents were used
and no warning was given. Suggested fix: stop on scores outside 0 to max and on non-integer scores.

**6. Anchor mismatch.** A 0-5 anchor in A-B and a 0-20 test in B-C gave a complete equating table without a
warning. Suggested fix: stop when the possible anchor ranges differ, warn when only observed ranges differ.

**9. Extreme scores.** When the highest source score had one respondent (n = 150), indirect equating gave NA for
that score in 12 of 30 resamples and direct equating in 0 of 30. The indirect SEE and interval therefore rest
on a selected set of samples. Suggested fix: use the same rule in both functions, and document it.

**10. Gamma test text.** The statistic is (expected - observed) / SE with an upper-tail p-value, so a small p means
that the observed correlation is lower than expected. `summary()` says "exceeds".

## Pre-existing: behaviour

**5. Convergence.** The absolute change in gamma and delta is compared with 1e-10, but gamma can be very large.
Two 0-30 scores (n = 1000): largest gamma 4.6e11, fitted margins within 3e-7 of the observed, still
`converged = FALSE` after 1000 iterations and 12 s. Each bootstrap sample has the same cost.
Suggested fix: use the change in log parameters or the margin difference, and warn at `max_iter`.

**7. mirai workers.** `daemons(0)` on exit also closes workers the user started (1 connection before, 0 after).
Suggested fix: a separate `.compute` profile.

**8. Random number stream.** `rnorm(1)` after two calls with the same seed gave the same value both times. In a
simulation loop, all data sets after the first would be identical. Suggested fix: save `.Random.seed` and
restore it on exit.

## Comparison with DIGRAM (added later on 2027-01-01)

Sources, all in `dev/pascal/` (ignored by git, must not be published): the DIGRAM Pascal source, the supplement to
Adroher et al. (2019) with DIGRAM 4.06 output, and Nielsen et al. (2020).
Where this section differs from the suggestions above, this section applies.

**Benchmark.** The ESS x MOS table in the supplement (N = 671) was fitted with `leunbach_ipf()`. LR = 382.39, df = 426,
p = 0.936, both gamma coefficients, the gamma SE and p = 0.5117 are all equal to the published values, and so are all
46 equated scores (expected to 1 decimal, and rounded) in both directions. Could be used as a unit test.

**Finding 2, df 1 too high: confirmed, and DIGRAM has it too.** "Rank" is the number of free cells minus the rank of the
design matrix (total score + Test 1 + Test 2).

| Table | Published df | Rank df |
|---|---|---|
| ESS x MOS (Adroher 2019) | 426 | 425 |
| VA x NS (Nielsen 2020) | 367 | 366 |
| VA x GF (Nielsen 2020) | 392 | at most 391 |
| NS x GF (Nielsen 2020) | 273 | at most 272 |

The Pascal code starts from the correct formula and then adds 1 for each unobserved score. For Test 1 this is done in a
loop. For Test 2 the loop statement is missing, so the check runs once, with whatever index the previous loop left
behind. If that index is outside the observed range, df increases by 1. This is the likely cause, but the compiled program
was not run. Nothing in the source depends on the minimum score being 0.

**Finding 3, gaps: DIGRAM has the same error.** It also counts the full width of each orbit. Counting cells is not always
enough, because some gap patterns make one more parameter unidentifiable (n = 20000, simulated):

| Scores | Package df | Cell count | Rank |
|---|---|---|---|
| 0-4 x 0-4, no gap | 10 | 9 | 9 |
| Test 1 score 2 never used | 11 | 5 | 5 |
| Test 1 only 0, 2, 4, 6 and Test 2 0-4 | 19 | 3 | 4 |
| Both only 0, 2, 4, 6 | 14 | 4 | 4 |

Suggested fix for 2 and 3 together: compute df from the rank. Only the asymptotic p-value changes, not the bootstrap
p-value, the equating or the SEE.

**Finding 5, convergence.** DIGRAM stops when the largest difference between observed and fitted margins is at most
0.0001. Compared with a stricter solution, that rule gave equated scores within 0.00001 for ESS x MOS, 0-10 and 0-30
scores. Existing results are fine for 0-30 scores (1000 iterations: difference 3e-9), but 0-60 scores had not converged
after 1000 iterations (largest difference in equated scores 0.014) and needed about 10500. A vectorised version of the same
algorithm ran 1000 iterations for 0-30 scores in about 0.25 s instead of 12 s.

**Finding 6, anchors.** Observed anchor ranges differ in DIGRAM's own example (ESS 0-23 and 0-24), so a difference in
observed range should not give a warning. Stop only when the possible ranges differ.

**Finding 9, extreme scores.** DIGRAM does the same: the supplement reports 38.4% failed samples for the highest MOS
score and computes the SEE from the rest. Keep the behaviour and document it.

**Finding 10, gamma text.** Confirmed: the alternative is an observed correlation weaker than expected.

**Person fit, no error.** `analyze_orbits()` gives 35.9 expected persons and p = 0.40 for ESS x MOS, the supplement
p = 0.6515. The 2019 output is reproduced exactly with a nominal 5%. The Pascal source uses the exact critical levels, as the
package does, and the published 481.5 expected persons for VA x NS (Nielsen 2020) is reproduced that way (481.6).

## Fix for findings 2 and 3 (2027-01-01)

Decided by Magnus: report the correct df, document it, and include an option that matches DIGRAM.

`leunbach_ipf()` has a new last argument, `df_type = c("corrected", "digram")`. The calculation is in `calculate_df()` in
`R/ipf.R`. "corrected" uses the rank of the design matrix. "digram" follows the Pascal source: it always adds 1, corrects
for unobserved Test 1 scores, and does not correct for unobserved Test 2 scores.

**The old rule was not the DIGRAM rule.** It added 1 only when a minimum score was 0, and corrected for unobserved scores
on both tests. Data set 3c (`dev/pascal/data/`) explains why this looked right: both minimum scores are 1, and Test 2 score
10 is unobserved. The old code got 282 by correcting for score 10, DIGRAM gets 282 by adding 1. All available output agrees
with both rules, so the choice between them rests on the source. They differ when both minimum scores are above 0 and no
score is unobserved, and when a Test 2 score is unobserved and a minimum score is 0.

| Data | DIGRAM | `"digram"` | `"corrected"` | p, DIGRAM | p, corrected |
|---|---|---|---|---|---|
| 3a | 63 | 63 | 62 | 0.790 | 0.763 |
| 3b | 63 | 63 | 62 | 0.253 | 0.226 |
| 3c | 282 | 282 | 263 | 0.967 | 0.844 |
| ESS x MOS | 426 | 426 | 425 | 0.936 | 0.932 |
| VA x NS | 367 | 367 | 366 | | |
| VA x GF | 392 | 392 | 391 | | |
| NS x GF | 273 | 273 | 272 | | |

The last three are based on the published score ranges and observed total scores, not on the data. VA x GF and NS x GF
assume that all scores and total scores were observed.

Also equal to the printouts for 3a, 3b and 3c: LR, the gamma test, the person fit summary and all equated scores in both
directions. Bootstrap p-values for 3a with 400 samples: LR 0.88 (DIGRAM 0.905), gamma 0.677 (0.689).

Checks: all test files pass, `R CMD check` (without manual and vignettes) gives Status OK, and the vignette builds. New
tests use 3a, which is already in `inst/extdata/`. Help pages were generated with roxygen2 8.1.1 in a copy, and only
`leunbach_ipf.Rd` and `calculate_statistics.Rd` were taken from it, since DESCRIPTION has 7.3.3.

**New information on finding 9.** The printouts for 3a to 3c report failed samples in the direct bootstrap too, for scores
that are the lowest or highest in a sample (the percentages for the lowest scores sum to 100). The package reports 0% failed
there. The SEE values are close (3a, score 1: 0.33, DIGRAM 0.36).

## Fixes for findings 1, 4, 6, 7, 8 and 10, and documentation of 9 (2027-01-01)

- **1.** DESCRIPTION requires R 3.6.0.
- **4.** `check_scores()` in `R/helpers.R` stops on scores above the maximum, negative scores, decimals and non-numeric
  columns. The message lists the scores found.
- **6.** `leunbach_indirect_equate()` stops when the maximum score of the anchor test differs between the fits. This also
  happens when no maximum was specified and the highest observed score differs between the samples. The message says to
  specify `max_score1` or `max_score2`. Different observed ranges are accepted when the maximum is the same.
- **7.** The workers use a separate mirai compute profile, "leunbachR".
- **8.** `save_rng()` and `restore_rng()` replace `restore_rng_kind()`. With a seed, the random number stream of the session
  is the same before and after the call, in parallel and sequentially. Without a seed, the call uses one draw from the
  stream, so `set.seed()` before the call still gives reproducible results.
- **9.** Both bootstrap help pages have a section on extreme scores. The behaviour is unchanged.
- **10.** `summary()` says that the test is for an observed correlation lower than expected.

Checks: all tests pass, `R CMD check --as-cran` (without manual, vignettes and the CRAN incoming check, tests run
separately) gives Status OK, and the vignette builds. Results for `data1.csv` are identical before and after the changes:
two fits, a seeded direct bootstrap, a seeded indirect bootstrap, and a direct bootstrap after `set.seed()`. The
comparison with DIGRAM above was repeated, with the same result.

## Fix for finding 5, convergence (2027-01-01)

- The fitting loop in `leunbach_ipf()` is vectorised. The steps of the algorithm are the same.
- It stops when observed and fitted score frequencies differ by at most `tol` (default 1e-6, DIGRAM uses 1e-4 with the
  same type of rule). The default for `max_iter` is 10000 instead of 1000. The fit has a new element, `margin_diff`.
- A warning is given when `max_iter` is reached. Bootstrap samples that do not converge are included without a warning,
  and this is documented.

| Data | Old | New | Largest difference in equated scores |
|---|---|---|---|
| 3a, 3b, 3c | 23-25 iterations, 0.04-0.15 s | 14-16 iterations, 0.01 s or less | 4e-8 |
| ESS x MOS | 82 iterations, 0.56 s | 47 iterations, 0.02 s | 1e-7 |
| 0-30, n = 1000, simulated | 1000 iterations, not converged, 12 s | 10000 iterations, not converged, 0.6 s | 0.004 |

No rounded score changed in any of these. All comparisons with DIGRAM above were repeated, with the same results.

**Data that do not reach 1e-6.** When very few respondents have the lowest or highest scores, some score parameters have no
finite estimate. The margin difference then decreases in proportion to 1 / iterations, so neither 1e-6 nor a moderately
higher `max_iter` is enough. Compared with 300000 to 600000 iterations (simulated data, one data set each):

| Data | Margin difference at 10000 | Largest difference in equated scores at 1000 / 10000 |
|---|---|---|
| 0-30, n = 1000 | 1e-4 | 0.006 / 0.001 |
| 0-60, n = 1000 | 2e-4 | 0.20 / 0.07 |
| 0-60, n = 5000 | 4e-6 | 0.008 / 0.0004 |

The largest differences are at the highest 1 to 4 scores. No rounded score differed from 1000 iterations on. The value
0.014 for 0-60 scores given earlier in this file was too low, because the comparison solution had not converged either. In
60 bootstrap samples from the 0-30 data, 27 had not reached 1e-6 after 20000 iterations.

**Bootstrap compared with DIGRAM** (DIGRAM: 1000 samples. Package: 10000 samples for 3a and 3b, 2500 for 3c):

| Data | LR p, DIGRAM | LR p, package | Gamma p, DIGRAM | Gamma p, package |
|---|---|---|---|---|
| 3a | 0.905 | 0.886 | 0.689 | 0.731 |
| 3b | 0.337 | 0.337 | 0.909 | 0.915 |
| 3c | 0.539 | 0.524 | 0.234 | 0.212 |

The gamma p-value for 3a differs by 2.7 standard errors, the others by less than 2. With six comparisons this is not
clear evidence of a difference. The variation between 20 seeds was not larger than expected.

**Average SEE, changed 2027-01-01.** The SEE for each score agreed with DIGRAM, but the average was calculated
differently. DIGRAM weights by score frequency, the package used a plain mean over scores: 3b 0.125 (0.072 when weighted, DIGRAM 0.07), 3c
0.409 (0.463 when weighted, DIGRAM 0.46), 3a 0.224 (0.216 when weighted, DIGRAM 0.23). The average is now
weighted by the frequency of the scores that are equated from (`average_see()`), for direct and indirect equating, and
this is documented in the help pages and in the printed output. The averages published in Adroher et al. (2019) agree with
weighting too: direct ESS to MOS 0.393 (published 0.39, plain mean 0.444), indirect MOS to PSQI 0.664 (published 0.67,
plain mean 0.781).

Checks: all tests pass, `R CMD check --as-cran` (without manual, vignettes and the CRAN incoming check, tests run
separately) gives Status OK, and the vignette builds.

## Vignette and comparison article (2027-01-01)

- `inst/extdata/data3a.csv` differs from `data3a_item.csv` for five respondents on Test C. Three with a score of 10 have 1,
  and two with 0 are missing. The file is unchanged, since the test against DIGRAM's output uses it. `data1.csv` has no
  differences from its item file.
- The vignette used Tests A and C from `data3a.csv`. They are uncorrelated (-0.07), and the maximum score for Test C was
  taken as 9. It now uses Tests A and B from the item file, maximum scores of 10, and two cores (the CRAN limit).
  The direct bootstrap uses 1000 samples instead of 100, which gave an LR p-value of 0.05 by simulation error (0.11 with
  4000 samples). The indirect bootstrap still uses 100.
- The article used the equivalent groups design for kernel equating, although the same respondents took both tests. It now
  uses the single group design, with one model for the joint score frequencies (B-splines with 3 degrees of freedom for
  each test and an interaction, lowest AIC of 3 to 6). Equated scores change by at most 0.002. The SEE is 6 to 17% lower for
  scores 0 to 9 and 31% lower for score 10.
- Checks: both documents render, and `R CMD check --as-cran` including the vignette gives Status OK (without manual and
  the CRAN incoming check, tests run separately).
