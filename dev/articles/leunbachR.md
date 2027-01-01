# Introduction to Leunbach test equating

This document provides an overview of how to do direct and indirect
equating using the `leunbachR` package for R, which is based on the
DIGRAM implementation of the Leunbach method.

Direct equating is made using the common person link between tests,
meaning that the same individuals have taken two different tests that do
not share any items.

Indirect equating connects test A and C through test B, where some
respondents have taken both tests A and B and some have taken both tests
B and C, but none have taken tests A and C, thus the indirect connection
between A and C through B.

A basic assumption of the Leunbach method is that the observed sum score
is a sufficient metric for the latent score, meaning that the items
underlying the sum score fulfill the psychometric requirements of a
Rasch model.

## Setup

First, we load the package and set our seed for reproducibility of
bootstrap results.

``` r

library(leunbachR)
set.seed(1234) # for reproducibility of bootstrap results
```

## Direct equating

The data file contains item responses and sum scores from tests with 10
items each. We only need the two variables with the sum scores from the
tests that we want to equate, here Test A and Test B. This is the type
of input expected by the functions in `leunbachR`. Data needs to be in
the form/class of either a data.frame or matrix.

``` r

d3a_path <- system.file("extdata", "data3a_item.csv", package = "leunbachR")
d3a <- read.csv(d3a_path)[, c("a_sum", "b_sum")]
head(d3a)
```

    ##   a_sum b_sum
    ## 1     1     3
    ## 2     4     4
    ## 3     4     9
    ## 4     6     6
    ## 5     8     6
    ## 6     6     8

Equating is only meaningful when the two tests measure the same thing,
so we first check that the sum scores are correlated. The tests of model
fit below do not show this, since uncorrelated scores can also fit the
Leunbach model.

``` r

cor(d3a$a_sum, d3a$b_sum, method = "spearman")
```

    ## [1] 0.356035

Next, we estimate the model. You should specify the maximum possible
score for each test. Otherwise the highest observed score is used, which
may be lower.

``` r

fit <- leunbach_ipf(d3a, max_score1 = 10, max_score2 = 10, verbose = FALSE)
```

For most functions in this package, you can use
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) to investigate
the results. All functions have documentation that you can access using
for instance
[`?leunbach_ipf`](https://pgmj.github.io/leunbachR/dev/reference/leunbach_ipf.md)
in the R console.

``` r

summary(fit)
```

    ## Leunbach Score Parameter Estimation - Summary
    ## ==============================================
    ## Power Series Distribution with Generalized Symmetric Functions
    ## 
    ## N = 500 observations
    ## Test 1: scores 0 to 10 (observed:  0 to 10)
    ## Test 2: scores 0 to 10 (observed: 0 to 10)
    ## Total:  scores 0 to 20 (observed:  0 to 20)
    ## 
    ## === Goodness of Fit ===
    ## 
    ## 1. Likelihood Ratio Test (observed vs expected counts):
    ##    Likelihood ratio G^2 =    84.48 (df = 80, p = 0.3446)
    ##    Pearson chi-square  =    97.71
    ## 
    ## 2. Goodman-Kruskal Gamma Test (one-sided):
    ##    Tests if observed correlation is lower than expected under the model.
    ##    Gamma (observed)    =   0.3155
    ##    Gamma (expected)    =   0.3098
    ##    Standard error      =   0.0345
    ##    Z statistic         =    -0.16 (p = 0.5652, one-sided)
    ## 
    ## 3. Orbit Analysis (person fit):
    ##    Run analyze_orbits() separately to assess the number of cases
    ##    outside 95% confidence regions of orbit distributions.
    ## 
    ## Converged: TRUE (after 45 iterations)

``` r

print(fit)
```

    ## Leunbach Score Parameter Estimation
    ## ====================================
    ## Power Series Distribution with Generalized Symmetric Functions
    ## 
    ## N = 500 observations
    ## 
    ## Test 1 score parameters (gamma):
    ## 
    ##  Score Frequency      Gamma Log_Gamma
    ##      0         4   1.000000  0.000000
    ##      1        15   6.200342  1.824604
    ##      2        33  22.224812  3.101209
    ##      3        72  76.854437  4.341913
    ##      4        86 129.259543  4.861822
    ##      5        94 167.798615  5.122765
    ##      6        88 156.696830  5.054313
    ##      7        44  66.869459  4.202742
    ##      8        41  49.406123  3.900074
    ##      9        20  16.855278  2.824664
    ##     10         3   1.383656  0.324729
    ## 
    ## Test 2 score parameters (delta):
    ## 
    ##  Score Frequency      Delta Log_Delta
    ##      0         6   1.000000  0.000000
    ##      1        12   3.474107  1.245337
    ##      2        28  12.869321  2.554846
    ##      3        61  45.103838  3.808967
    ##      4        89  92.329839  4.525367
    ##      5        98 125.280279  4.830553
    ##      6        94 122.245298  4.806030
    ##      7        63  69.970475  4.248073
    ##      8        42  36.051597  3.584951
    ##      9         5   2.725215  1.002547
    ##     10         2   0.722723 -0.324729
    ## 
    ## Total score parameters (sigma = Test1 + Test2):
    ## 
    ##  Score Frequency        Sigma Log_Sigma
    ##      0         0     1.000000  0.000000
    ##      1         1     9.674449  2.269488
    ##      2         2    56.634784  4.036623
    ##      3         6   278.963838  5.631082
    ##      4         5  1054.267371  6.960601
    ##      5        30  3306.105695  8.103526
    ##      6        30  8820.599007  9.084845
    ##      7        47 19309.028372  9.868328
    ##      8        50 34616.290566 10.452080
    ##      9        52 50979.612833 10.839181
    ##     10        59 61199.256385 11.021890
    ##     11        45 60647.914670 11.012841
    ##     12        54 49499.047911 10.809709
    ##     13        51 33404.107229 10.416434
    ##     14        29 19157.817769  9.860466
    ##     15        20  8649.848434  9.065297
    ##     16        10  3425.168938  8.138906
    ##     17         6   887.445169  6.788347
    ##     18         3   131.524205  4.879191
    ##     19         0    15.952455  2.769613
    ##     20         0     1.000000  0.000000
    ## 
    ## Converged:  TRUE (after 45 iterations)
    ## 
    ## --- Goodness of Fit ---
    ## 
    ## 1. Likelihood Ratio Test:
    ##    LR = 84.48  DF = 80  p = 0.3446
    ## 
    ## 2. Goodman-Kruskal Gamma Test (one-sided):
    ##    Gamma (observed) = 0.3155
    ##    Gamma (expected) = 0.3098
    ##    SE = 0.0345
    ##    Z = -0.16  p = 0.5652
    ## 
    ## 3. Orbit Analysis:
    ##    Use analyze_orbits() to assess person fit within total score strata

### Analyze orbits

``` r

orb <- analyze_orbits(fit)
summary(orb)
```

    ## Leunbach Orbit Analysis - Summary
    ## ==================================
    ## 
    ## Significant differences between Test1 and Test2:
    ##   Test1  Test2     N    P(T1<T2)   P(T1>T2)
    ##   --------------------------------------------
    ##       0      6      1    0.0139          
    ##       2      7      2    0.0349          
    ##       3      8      2    0.0468          
    ##       4      9      1    0.0122          
    ##       5      9      1    0.0287          
    ##       5     10      1    0.0140          
    ##       6      1      1              0.0317
    ##       7      0      1              0.0035
    ##       8      0      1              0.0014
    ##       8      1      2              0.0037
    ##       8      2      2              0.0114
    ##       9      3      1              0.0157
    ##       9      4      1              0.0485
    ## 
    ## 17 (3.4%) persons with significant differences
    ## 21.7 (4.3%) expected
    ## 
    ## 95% CI: [2.6%, 6.1%]
    ## Chi-square = 1.07, df = 1, p = 0.3020

``` r

print(orb)
```

    ## Leunbach Orbit Analysis
    ## =======================
    ## 
    ## N = 500 observations
    ## Significance level:  5.0%
    ## 
    ## Critical levels for person fit assessment:
    ## 
    ##  Score  N Crit_Left Crit_Right Crit_Combined DF
    ##      1  1     0.000      0.000         0.000  1
    ##      2  2     0.000      0.000         0.000  2
    ##      3  6     0.000      0.000         0.000  3
    ##      4  5     0.000      0.000         0.000  4
    ##      5 30     3.789      0.000         3.789  5
    ##      6 30     1.386      1.776         3.162  6
    ##      7 47     4.288      3.166         7.453  7
    ##      8 50     1.357      0.814         2.171  8
    ##      9 52     3.494      2.058         5.552  9
    ##     10 59     1.338      1.137         2.475 10
    ##     11 45     4.676      4.040         8.716  9
    ##     12 54     0.456      1.572         2.027  8
    ##     13 51     1.221      4.846         6.066  7
    ##     14 29     2.875      0.667         3.541  6
    ##     15 20     1.402      2.004         3.406  5
    ##     16 10     3.306      4.938         8.245  4
    ##     17  6     0.000      0.000         0.000  3
    ##     18  3     0.000      0.000         0.000  2
    ## 
    ## 17 (3.4%) persons with significant differences between measurements
    ## 21.7 (4.3%) expected
    ## 
    ## 95% Confidence interval: [2.6%, 6.1%]
    ## Chi-square = 1.07, df = 1, p = 0.3020

``` r

plot(orb)
```

![](leunbachR_files/figure-html/unnamed-chunk-8-1.png)

``` r

plot(orb, type = "significant")
```

![](leunbachR_files/figure-html/unnamed-chunk-8-2.png)

Specific total scores can also be analyzed.

``` r

get_orbit(orb, total_score = 5)
```

    ##   test1 test2 expected_pct cum_left cum_right observed
    ## 1     0     5         3.79     3.79    100.00        0
    ## 2     1     4        17.32    21.11     96.21        4
    ## 3     2     3        30.32    51.43     78.89       10
    ## 4     3     2        29.92    81.34     48.57        9
    ## 5     4     1        13.58    94.92     18.66        5
    ## 6     5     0         5.08   100.00      5.08        2

### Equating

``` r

leunbach_equate(fit, direction = "1to2")
```

    ## Leunbach Equating:  Test1 to Test2
    ## Method: optimize
    ## ==========================================
    ## 
    ##  Test1    Theta Expected_Test2 Rounded_Test2
    ##      0 -5.00000           0.00             0
    ##      1 -1.98309           0.79             1
    ##      2 -1.32610           1.90             2
    ##      3 -0.86245           3.07             3
    ##      4 -0.45201           4.16             4
    ##      5 -0.07040           5.11             5
    ##      6  0.28936           5.95             6
    ##      7  0.65912           6.71             7
    ##      8  1.12900           7.53             8
    ##      9  2.01276           8.80             9
    ##     10  5.00000          10.00            10

### Bootstrap

If you have installed the package `mirai` and have a computer with
multiple CPU cores, you can significantly reduce the time needed for
bootstrap by setting `options(mc.cores)`. Replace `2` with the number of
high-performance CPU cores your computer has available. Note that not
all cores are equal. For instance, on a modern Mac, you should only use
the “performance cores”, not the “efficiency cores”.

``` r

options(mc.cores = 2)
```

Setting the option `verbose = TRUE` outputs a progress bar.

It is recommended to use at least 1000 bootstrap iterations. With fewer,
the p-values and standard errors are less precise.

``` r

boot <- leunbach_bootstrap(fit, verbose = FALSE, nsim = 1000)
```

``` r

print(boot)
```

    ## Leunbach Model - Parametric Bootstrap Results
    ## ==============================================
    ## 
    ## Bootstrap samples: 1000 (1000 valid)
    ## Processing:  parallel (2 cores)
    ## Optimization method: optimize
    ## SEE type: rounded scores
    ## 
    ## Assessment of significance by parametric bootstrapping:
    ## 
    ## 1. Likelihood Ratio Test:
    ##    Observed LR = 84.48 (df = 80)
    ##    Asymptotic p-value:   p = 0.3446
    ##    Bootstrap p-value:   p = 0.1030
    ## 
    ## 2. Goodman-Kruskal Gamma Test (one-sided):
    ##    Observed Z = -0.16
    ##    Asymptotic p-value:   p = 0.5652
    ##    Bootstrap p-value:   p = 0.8590
    ## 
    ## Equating Test1 to Test2 (with 95% CI)
    ## ============================================================================
    ## 
    ##                                                                 Frequency of bootstrap errors
    ## Score      Theta  Rounded  Expected    95% CI          SEE      -2    -1     0    +1    +2
    ## --------------------------------------------------------------------------------------------------
    ##     0   -5.00000        0     0.00    [ 0.00,  0.00]   0.03     0.0   0.0  99.9   0.1   0.0
    ##     1   -1.98309        1     0.79    [ 0.27,  1.35]   0.35     0.0  12.9  86.2   0.9   0.0
    ##     2   -1.32610        2     1.90    [ 1.29,  2.40]   0.30     0.0   8.5  90.6   0.9   0.0
    ##     3   -0.86245        3     3.07    [ 2.69,  3.38]   0.07     0.0   0.3  99.5   0.2   0.0
    ##     4   -0.45201        4     4.16    [ 3.92,  4.37]   0.03     0.0   0.0  99.9   0.1   0.0
    ##     5   -0.07040        5     5.11    [ 4.92,  5.32]   0.00     0.0   0.0 100.0   0.0   0.0
    ##     6    0.28936        6     5.95    [ 5.75,  6.16]   0.00     0.0   0.0 100.0   0.0   0.0
    ##     7    0.65912        7     6.71    [ 6.48,  6.96]   0.20     0.0   4.1  95.9   0.0   0.0
    ##     8    1.12900        8     7.53    [ 7.20,  7.98]   0.50     0.0  44.6  55.4   0.0   0.0
    ##     9    2.01276        9     8.80    [ 7.97, 10.00]   0.52     0.0  25.9  68.5   5.6   0.0
    ##    10    5.00000       10    10.00    [ 9.00, 10.00]   0.32     0.1  11.2  88.7   0.0   0.0
    ## --------------------------------------------------------------------------------------------------
    ## Average SEE (weighted by score frequency): 0.13
    ## 
    ## Equating Test2 to Test1 (with 95% CI)
    ## ============================================================================
    ## 
    ##                                                                 Frequency of bootstrap errors
    ## Score      Theta  Rounded  Expected    95% CI          SEE      -2    -1     0    +1    +2
    ## --------------------------------------------------------------------------------------------------
    ##     0   -5.00000        0     0.00    [ 0.00,  0.00]   0.14     0.0   0.0  98.1   1.9   0.0
    ##     1   -1.81356        1     1.21    [ 0.67,  1.78]   0.35     0.0   0.5  85.9  13.6   0.0
    ##     2   -1.28092        2     2.09    [ 1.61,  2.52]   0.20     0.0   1.2  95.8   3.0   0.0
    ##     3   -0.88971        3     2.94    [ 2.61,  3.22]   0.09     0.0   0.9  99.1   0.0   0.0
    ##     4   -0.51364        4     3.84    [ 3.63,  4.08]   0.04     0.0   0.2  99.8   0.0   0.0
    ##     5   -0.11756        5     4.87    [ 4.65,  5.09]   0.00     0.0   0.0 100.0   0.0   0.0
    ##     6    0.31399        6     6.07    [ 5.80,  6.34]   0.03     0.0   0.0  99.9   0.1   0.0
    ##     7    0.81746        7     7.38    [ 7.05,  7.73]   0.43     0.0   0.0  76.3  23.7   0.0
    ##     8    1.43527        8     8.45    [ 8.01,  9.03]   0.49     0.0   0.0  58.8  41.1   0.1
    ##     9    2.18568        9     9.12    [ 8.64, 10.00]   0.34     0.0   0.6  86.7  12.7   0.0
    ##    10    5.00000       10    10.00    [ 9.00, 10.00]   0.19     0.0   3.6  96.4   0.0   0.0
    ## --------------------------------------------------------------------------------------------------
    ## Average SEE (weighted by score frequency): 0.15

You can also get the equating table as a separate object.

``` r

get_equating_table(boot)
```

    ##    Test1 log_theta rounded expected ci_lower ci_upper  see
    ## 0      0   -5.0000       0     0.00     0.00     0.00 0.03
    ## 1      1   -1.9831       1     0.79     0.27     1.35 0.35
    ## 2      2   -1.3261       2     1.90     1.29     2.40 0.30
    ## 3      3   -0.8624       3     3.07     2.69     3.38 0.07
    ## 4      4   -0.4520       4     4.16     3.92     4.37 0.03
    ## 5      5   -0.0704       5     5.11     4.92     5.32 0.00
    ## 6      6    0.2894       6     5.95     5.75     6.16 0.00
    ## 7      7    0.6591       7     6.71     6.48     6.96 0.20
    ## 8      8    1.1290       8     7.53     7.20     7.98 0.50
    ## 9      9    2.0128       9     8.80     7.97    10.00 0.52
    ## 10    10    5.0000      10    10.00     9.00    10.00 0.32

Write the table to a CSV file (this vignette writes to a temporary
directory; in your own work, replace
[`tempdir()`](https://rdrr.io/r/base/tempfile.html) with the path you
want).

``` r

write.csv(get_equating_table(boot),
          file = file.path(tempdir(), "eqtable.csv"),
          row.names = FALSE)
```

## Indirect equating

For this, we read a dataset with three tests.

``` r

d1_path <- system.file("extdata", "data1.csv", package = "leunbachR")
d1 <- read.delim(d1_path, sep = ";")
head(d1)
```

    ##   a_sum b_sum c_sum
    ## 1     2     4    NA
    ## 2     2     5    NA
    ## 3     5     7    NA
    ## 4     4     5    NA
    ## 5     5     5    NA
    ## 6     7     7    NA

We will estimate two models before the indirect equating procedure. Test
A with Test B; and Test B with Test C. Then the results will be used to
indirectly equate Test A with Test C

The code below uses base R methods to select the columns in the
dataframe, first 1 and 2, second 2 and 3. All three tests have a maximum
score of 10. The maximum score for Test B has to be the same in both
models.

``` r

fit_ab <- leunbach_ipf(d1[,c(1,2)], max_score1 = 10, max_score2 = 10)
```

    ## Warning in leunbach_ipf(d1[, c(1, 2)], max_score1 = 10, max_score2 = 10):
    ## Removed 500 rows with missing values

``` r

fit_bc <- leunbach_ipf(d1[,c(2,3)], max_score1 = 10, max_score2 = 10)
```

    ## Warning in leunbach_ipf(d1[, c(2, 3)], max_score1 = 10, max_score2 = 10):
    ## Removed 500 rows with missing values

You can of course use the objects `fit_ab` and `fit_bc` to analyze
orbits too, but we’ll skip that step here.

``` r

indirect1 <- leunbach_indirect_equate(fit_ab, fit_bc,
                                     direction_ab = "1to2",
                                     direction_bc = "1to2")
print(indirect1)
```

    ## Leunbach Indirect Equating
    ## ==========================
    ## 
    ## Path: Test A -> Test B -> Test C
    ## Method: optimize
    ## 
    ## Source (Test A) range:  0 to 10
    ## Anchor (Test B) range: 0 to 10
    ## Target (Test C) range: 0 to 10
    ## 
    ##  Score_Test A Expected_Test C Rounded_Test C
    ##             0            0.00              0
    ##             1            1.23              1
    ##             2            2.20              2
    ##             3            3.22              3
    ##             4            4.19              4
    ##             5            5.08              5
    ##             6            5.98              6
    ##             7            7.09              7
    ##             8            8.44              8
    ##             9            9.42              9
    ##            10           10.00             10

To get the table as a dataframe:

``` r

id1table <- indirect1[["equating_table"]]
```

### Bootstrap

Here we only use 100 bootstrap iterations, to keep the time needed to
build this vignette short.

``` r

boot_indirect1 <- leunbach_indirect_bootstrap(fit_ab, fit_bc,
                                             direction_ab = "1to2",
                                             direction_bc = "1to2",
                                             nsim = 100,
                                             verbose = FALSE)
```

``` r

print(boot_indirect1)
```

    ## Leunbach Indirect Equating - Parametric Bootstrap Results
    ## ==========================================================
    ## 
    ## Path: Test A -> Test B -> Test C
    ## Bootstrap samples: 100 (100 valid)
    ## Samples that did not converge: 14 (included in the results)
    ## Processing:  parallel (2 cores)
    ## Optimization method: optimize
    ## SEE type: rounded scores
    ## 
    ## Assessment of significance by parametric bootstrapping:
    ## 
    ## Equating A-B (Test A -> Test B):
    ##   1. Likelihood Ratio Test:
    ##      Observed LR = 77.72 (df = 78)
    ##      Asymptotic p-value:    p = 0.4877
    ##      Bootstrap p-value:    p = 0.0900
    ##   2. Goodman-Kruskal Gamma Test (one-sided):
    ##      Observed Z = -0.10
    ##      Asymptotic p-value:   p = 0.5404
    ##      Bootstrap p-value:    p = 0.8100
    ## 
    ## Equating B-C (Test B -> Test C):
    ##   1. Likelihood Ratio Test:
    ##      Observed LR = 82.73 (df = 79)
    ##      Asymptotic p-value:    p = 0.3649
    ##      Bootstrap p-value:    p = 0.0700
    ##   2. Goodman-Kruskal Gamma Test (one-sided):
    ##      Observed Z = -0.26
    ##      Asymptotic p-value:   p = 0.6021
    ##      Bootstrap p-value:    p = 0.9400
    ## 
    ## Indirect Equating: Test A -> Test C (with 95% CI)
    ## =======================================================================================
    ## 
    ##                                                          Frequency of bootstrap errors
    ## Score      Rounded  Expected    95% CI          SEE      -2    -1     0    +1    +2   Failed%
    ## --------------------------------------------------------------------------------------------------------
    ##     0        0     0.00    [ 0.00,  1.00]   0.48     0.0   0.0  64.0  36.0   0.0     0.0%
    ##     1        1     1.23    [ 0.13,  1.89]   0.54     0.0   8.0  69.0  23.0   0.0     0.0%
    ##     2        2     2.20    [ 1.49,  2.76]   0.38     0.0   3.0  85.0  12.0   0.0     0.0%
    ##     3        3     3.22    [ 2.72,  3.63]   0.29     0.0   0.0  91.0   9.0   0.0     0.0%
    ##     4        4     4.19    [ 3.88,  4.46]   0.10     0.0   0.0  99.0   1.0   0.0     0.0%
    ##     5        5     5.08    [ 4.83,  5.38]   0.00     0.0   0.0 100.0   0.0   0.0     0.0%
    ##     6        6     5.98    [ 5.70,  6.35]   0.00     0.0   0.0 100.0   0.0   0.0     0.0%
    ##     7        7     7.09    [ 6.65,  7.58]   0.22     0.0   0.0  95.0   5.0   0.0     0.0%
    ##     8        8     8.44    [ 7.76,  9.25]   0.52     0.0   0.0  56.0  43.0   1.0     0.0%
    ##     9        9     9.42    [ 8.71, 10.00]   0.52     0.0   1.0  55.0  44.0   0.0     0.0%
    ##    10       10    10.00    [ 9.36, 10.00]   0.23     0.0   5.3  94.7   0.0   0.0     6.0%
    ## --------------------------------------------------------------------------------------------------------
    ## Average SEE (weighted by score frequency): 0.18

``` r

summary(boot_indirect1)
```

    ## Leunbach Indirect Equating - Bootstrap Summary
    ## ===============================================
    ## 
    ## Path: Test A -> Test B -> Test C
    ## Bootstrap samples:  100 (100 valid)
    ## Samples that did not converge: 14 (included in the results)
    ## Confidence level: 95%
    ## SEE type: rounded scores
    ## 
    ## Model Fit Summary:
    ## 
    ## Equating A-B (Test A -> Test B):
    ##   LR test:     asymptotic p = 0.4877, bootstrap p = 0.0900
    ##   Gamma test:  asymptotic p = 0.5404, bootstrap p = 0.8100
    ## 
    ## Equating B-C (Test B -> Test C):
    ##   LR test:     asymptotic p = 0.3649, bootstrap p = 0.0700
    ##   Gamma test: asymptotic p = 0.6021, bootstrap p = 0.9400
    ## 
    ## Average SEE (weighted by score frequency): 0.18
    ## 
    ## Scores with >5% bootstrap failures:
    ##   Score 10: 6.0% failed

Get a clean table and write to a CSV file (again writing to a temporary
directory so the vignette does not touch the user’s filespace).

``` r

indirect_table <- get_indirect_equating_table(boot_indirect1)
indirect_table
```

    ##    Test A expected ci_lower ci_upper rounded  see pct_failed
    ## 0       0     0.00     0.00     1.00       0 0.48          0
    ## 1       1     1.23     0.13     1.89       1 0.54          0
    ## 2       2     2.20     1.49     2.76       2 0.38          0
    ## 3       3     3.22     2.72     3.63       3 0.29          0
    ## 4       4     4.19     3.88     4.46       4 0.10          0
    ## 5       5     5.08     4.83     5.38       5 0.00          0
    ## 6       6     5.98     5.70     6.35       6 0.00          0
    ## 7       7     7.09     6.65     7.58       7 0.22          0
    ## 8       8     8.44     7.76     9.25       8 0.52          0
    ## 9       9     9.42     8.71    10.00       9 0.52          0
    ## 10     10    10.00     9.36    10.00      10 0.23          6

``` r

write.csv(indirect_table,
          file = file.path(tempdir(), "indirect_table.csv"),
          row.names = FALSE)
```

``` r

plot(boot_indirect1, type = "equating")
```

![](leunbachR_files/figure-html/unnamed-chunk-23-1.png)

``` r

plot(boot_indirect1, type = "see")
```

![](leunbachR_files/figure-html/unnamed-chunk-24-1.png)
