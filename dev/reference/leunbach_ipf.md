# Estimate Leunbach Score Parameters using Iterative Proportional Fitting

Estimates score parameters for Leunbach test equating based on the power
series distribution framework. The total score distribution in Rasch
models follows a power series distribution where score parameters are
defined by generalized symmetric functions of the item parameters.

## Usage

``` r
leunbach_ipf(
  data,
  max_score1 = NULL,
  max_score2 = NULL,
  max_iter = 10000,
  tol = 1e-06,
  verbose = FALSE,
  df_type = c("corrected", "digram")
)
```

## Arguments

- data:

  A data. frame or matrix with two columns: Column 1: Sum scores from
  Test 1 Column 2: Sum scores from Test 2

- max_score1:

  Maximum possible score for Test 1, a whole number (default: max
  observed). Scores above the maximum give an error.

- max_score2:

  Maximum possible score for Test 2 (default: max observed)

- max_iter:

  Maximum number of iterations for IPF. A warning is given if the
  estimation has not converged by then. See the section on convergence.

- tol:

  Convergence tolerance: the largest difference allowed between the
  observed and the fitted frequency of any score on the two tests

- verbose:

  Print iteration progress

- df_type:

  Type of degrees of freedom for the likelihood ratio test: "corrected"
  (default), or "digram" for the degrees of freedom that DIGRAM reports.
  See the section on degrees of freedom.

## Value

A list of class "leunbach_ipf" containing:

- gamma: Score parameters for Test1 (generalized symmetric functions)

- delta: Score parameters for Test2 (generalized symmetric functions)

- sigma: Score parameters for total score (Test1 + Test2)

- log_gamma: Log of gamma parameters

- log_delta: Log of delta parameters

- log_sigma: Log of sigma parameters

- fitted: Fitted frequency table

- observed: Observed frequency table

- iterations: Number of iterations used

- converged: Logical indicating convergence

- margin_diff: Largest difference between observed and fitted score
  frequencies

- max_iter, tol: The values used, which are also used in the bootstrap

- test1_scores: Score values for Test1

- test2_scores: Score values for Test2

- total_scores: Score values for total score

- g_sq: Likelihood ratio test statistic

- chi_sq: Pearson chi-square statistic

- df: Degrees of freedom

- df_type: Type of degrees of freedom used

- p_value: P-value for likelihood ratio test

## Details

The model is based on the power series distribution (PSD) for sum scores
in Rasch models. For a test with k polytomous items, the probability of
obtaining sum score r is:

\$\$P(R = r \| \theta) = \frac{\gamma_r \theta^r}{\sum_s \gamma_s
\theta^s}\$\$

where \\\gamma_r\\ is the generalized symmetric function of order r of
the item parameters, and \\\theta = exp(\beta)\\ is the person
parameter.

The model is over-parameterized, so we apply identification constraints:

- \\\gamma\_{min}\\ = 1 (lowest observed score parameter fixed at 1)

- \\\delta\_{min}\\ = 1 (lowest observed score parameter fixed at 1)

- The highest score parameters are constrained so that their product
  equals the product of all score parameters (Rasch-style constraint)

The sigma parameters for the total score (S = X + Y) are computed as:
\$\$\sigma_s = \sum\_{x+y=s} \gamma_x \delta_y\$\$

## Convergence

The estimation stops when the observed and fitted score frequencies
differ by at most `tol`. DIGRAM uses the same rule with a tolerance of
0.0001.

When very few respondents have the lowest or highest scores, the score
parameters for these scores may not have a finite estimate. The
estimation then continues until `max_iter`, and a warning is given. This
mainly affects the equated scores for the lowest and highest scores,
before rounding. Use a higher `max_iter` to see if they change.

## Degrees of freedom

With `df_type = "corrected"`, the degrees of freedom are the number of
cells in the score table that can be non-zero, minus the number of
parameters that can be estimated. Scores and total scores that no
respondent has are left out. When all of them are observed, the degrees
of freedom are \\(k_1 - 2)(k_2 - 2)\\, where \\k_1\\ and \\k_2\\ are the
number of different scores on each test.

DIGRAM usually reports 1 degree of freedom more than this. The
difference is larger when a score between the lowest and the highest
observed score is missing from the data. The p-value is then too large,
and misfit may be missed. Use `df_type = "digram"` to compare results
with DIGRAM output.

`df_type` affects `df` and the asymptotic `p_value` only. The likelihood
ratio statistic, the equated scores, and the bootstrap p-values and
standard errors from
[`leunbach_bootstrap()`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_bootstrap.md)
are the same for both types. The asymptotic p-value is not reliable when
many cells have small expected counts. Use the bootstrap p-value in that
case.

## References

Leunbach, G. (1976). A probabilistic measurement model for assessing
whether two tests measure the same personal factor. Copenhagen: Danish
Institute for Educational Research.

Adroher, N. D., Kreiner, S., Young, C., Mills, R., & Tennant, A. (2019).
Test equating sleep scales: Applying the Leunbach's model. BMC Medical
Research Methodology, 19(1), 141.
[doi:10.1186/s12874-019-0768-y](https://doi.org/10.1186/s12874-019-0768-y)

Kreiner, S. (2007). Validity and objectivity: Reflections on the role
and nature of Rasch models. Nordic Psychology, 59(3), 268-298.
[doi:10.1027/1901-2276.59.3.268](https://doi.org/10.1027/1901-2276.59.3.268)

## Examples

``` r
# Simulate test score data
set.seed(123)
n <- 500
theta <- rnorm(n)
test1 <- pmin(pmax(round(3 + 1.5 * theta + rnorm(n, sd = 0.8)), 0), 6)
test2 <- pmin(pmax(round(2.5 + 1.3 * theta + rnorm(n, sd = 0.7)), 0), 5)
score_data <- data.frame(test1 = test1, test2 = test2)

# Estimate parameters (specifying max possible scores)
fit <- leunbach_ipf(score_data, max_score1 = 6, max_score2 = 5, verbose = TRUE)
#> Leunbach Test Equating - Score Parameter Estimation
#> ====================================================
#> 
#> Power Series Distribution Model with Generalized Symmetric Functions
#> 
#> Data summary:
#>   N = 500 observations
#>   Test1: scores 0 to 6 (observed:  0 to 6)
#>   Test2: scores 0 to 5 (observed:  0 to 5)
#>   Total:  scores 0 to 11 (observed: 0 to 11)
#> 
#> Estimating score parameters via IPF...
#> 
#>   Iteration 1: largest margin difference = 2.85e+01
#>   Iteration 2: largest margin difference = 2.05e+01
#>   Iteration 3: largest margin difference = 1.62e+01
#>   Iteration 4: largest margin difference = 1.34e+01
#>   Iteration 5: largest margin difference = 1.14e+01
#>   Iteration 6: largest margin difference = 9.83e+00
#>   Iteration 7: largest margin difference = 8.62e+00
#>   Iteration 8: largest margin difference = 7.65e+00
#>   Iteration 9: largest margin difference = 6.85e+00
#>   Iteration 10: largest margin difference = 6.18e+00
#>   Iteration 100: largest margin difference = 4.01e-02
#>   Iteration 200: largest margin difference = 3.08e-04
#>   Iteration 300: largest margin difference = 2.38e-06
#> 
#> Converged after 318 iterations
print(fit)
#> Leunbach Score Parameter Estimation
#> ====================================
#> Power Series Distribution with Generalized Symmetric Functions
#> 
#> N = 500 observations
#> 
#> Test 1 score parameters (gamma):
#> 
#>  Score Frequency      Gamma Log_Gamma
#>      0        32    1.00000  0.000000
#>      1        49   47.50219  3.860776
#>      2        99  607.69555  6.409674
#>      3       135 1480.82353  7.300354
#>      4        96  529.56493  6.272056
#>      5        56   50.08794  3.913780
#>      6        33    0.80244 -0.220098
#> 
#> Test 2 score parameters (delta):
#> 
#>  Score Frequency      Delta Log_Delta
#>      0        39   1.000000  0.000000
#>      1        84  42.348633  3.745936
#>      2       120 221.281396  5.399435
#>      3       134 234.333668  5.456746
#>      4        73  34.813932  3.550018
#>      5        50   1.246199  0.220098
#> 
#> Total score parameters (sigma = Test1 + Test2):
#> 
#>  Score Frequency        Sigma Log_Sigma
#>      0        19      1.00000  0.000000
#>      1        22     89.85082  4.498151
#>      2        30   2840.62973  7.951781
#>      3        46  37961.58365 10.544330
#>      4        59 208878.31231 12.249507
#>      5        70 494213.64829 13.110723
#>      6        69 487527.10485 13.097101
#>      7        62 187523.00415 12.141657
#>      8        51  32196.49380 10.379613
#>      9        23   2591.74007  7.860085
#>     10        26     90.35563  4.503753
#>     11        23      1.00000  0.000000
#> 
#> Converged:  TRUE (after 318 iterations)
#> 
#> --- Goodness of Fit ---
#> 
#> 1. Likelihood Ratio Test:
#>    LR = 18.30  DF = 20  p = 0.5676
#> 
#> 2. Goodman-Kruskal Gamma Test (one-sided):
#>    Gamma (observed) = 0.7649
#>    Gamma (expected) = 0.7630
#>    SE = 0.0219
#>    Z = -0.09  p = 0.5339
#> 
#> 3. Orbit Analysis:
#>    Use analyze_orbits() to assess person fit within total score strata
summary(fit)
#> Leunbach Score Parameter Estimation - Summary
#> ==============================================
#> Power Series Distribution with Generalized Symmetric Functions
#> 
#> N = 500 observations
#> Test 1: scores 0 to 6 (observed:  0 to 6)
#> Test 2: scores 0 to 5 (observed: 0 to 5)
#> Total:  scores 0 to 11 (observed:  0 to 11)
#> 
#> === Goodness of Fit ===
#> 
#> 1. Likelihood Ratio Test (observed vs expected counts):
#>    Likelihood ratio G^2 =    18.30 (df = 20, p = 0.5676)
#>    Pearson chi-square  =    17.31
#> 
#> 2. Goodman-Kruskal Gamma Test (one-sided):
#>    Tests if observed correlation is lower than expected under the model.
#>    Gamma (observed)    =   0.7649
#>    Gamma (expected)    =   0.7630
#>    Standard error      =   0.0219
#>    Z statistic         =    -0.09 (p = 0.5339, one-sided)
#> 
#> 3. Orbit Analysis (person fit):
#>    Run analyze_orbits() separately to assess the number of cases
#>    outside 95% confidence regions of orbit distributions.
#> 
#> Converged: TRUE (after 318 iterations)
```
