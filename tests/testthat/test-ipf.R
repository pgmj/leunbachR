test_that("leunbach_ipf returns a leunbach_ipf object with expected fields", {
  d <- make_paired_scores(n = 300, max1 = 6, max2 = 5)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)

  expect_s3_class(fit, "leunbach_ipf")
  expect_true(fit$converged)
  expect_equal(length(fit$gamma), 7)
  expect_equal(length(fit$delta), 6)
  expect_equal(length(fit$sigma), 12)
  expect_true(is.numeric(fit$g_sq))
  expect_true(is.numeric(fit$df))
  expect_true(fit$df >= 0)
})

test_that("leunbach_ipf rejects bad input", {
  expect_error(leunbach_ipf(list(1, 2)), "data.frame or matrix")
  expect_error(leunbach_ipf(matrix(1:9, ncol = 3)), "exactly two columns")
})

test_that("identification constraints hold: gamma[xmin] = delta[ymin] = 1", {
  d <- make_paired_scores(n = 300, max1 = 6, max2 = 5)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  expect_equal(unname(fit$gamma[as.character(fit$xmin)]), 1)
  expect_equal(unname(fit$delta[as.character(fit$ymin)]), 1)
})

test_that("print and summary methods run without error", {
  d <- make_paired_scores()
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  expect_output(print(fit), "Leunbach Score Parameter Estimation")
  expect_output(summary(fit), "Likelihood Ratio Test")
})

test_that("data3a reproduces the DIGRAM output", {
  d <- read.csv(system.file("extdata", "data3a.csv", package = "leunbachR"),
                sep = ";")
  d <- d[complete.cases(d), ]
  fit <- leunbach_ipf(d, df_type = "digram")

  expect_equal(nrow(d), 498)
  expect_equal(unname(round(fit$g_sq, 2)), 53.75)
  expect_equal(fit$df, 63)
  expect_equal(unname(round(fit$p_value, 3)), 0.790)
  expect_equal(round(fit$gk_gamma_expected, 3), -0.050)
  expect_equal(round(fit$gk_gamma_observed, 3), -0.046)
  expect_equal(round(fit$gk_gamma_se, 4), 0.0395)
  expect_equal(round(fit$gk_gamma_p, 4), 0.5405)
  expect_equal(leunbach_equate(fit)$equating_table[, 4],
               c(1, 2, 3, 3, 4, 5, 6, 7, 8, 8, 9))

  expect_equal(leunbach_ipf(d)$df, 62)
})

test_that("corrected df is (k1 - 2)(k2 - 2) when all scores are observed", {
  expect_equal(leunbach_ipf(expand.grid(0:4, 0:5))$df, 12)
  expect_equal(leunbach_ipf(expand.grid(1:5, 2:7))$df, 12)

  # Two 0/1 scores give a saturated model without a p-value
  saturated <- leunbach_ipf(expand.grid(0:1, 0:1))
  expect_equal(saturated$df, 0)
  expect_true(is.na(saturated$p_value))
  expect_output(print(saturated), "DF = 0")
})

test_that("df is correct when scores are missing from the data", {
  gap1 <- expand.grid(c(0, 1, 3, 4), 0:4)
  gap2 <- expand.grid(0:4, c(0, 1, 3, 4))
  # 20 cells - 9 total scores - (4 + 5 - 3) score parameters
  expect_equal(leunbach_ipf(gap1)$df, 5)
  expect_equal(leunbach_ipf(gap2)$df, 5)
  # Even and odd total scores are separate: 1 more unidentifiable parameter
  # 20 cells - 11 total scores - (4 + 5 - 4) score parameters
  expect_equal(leunbach_ipf(expand.grid(c(0, 2, 4, 6), 0:4))$df, 4)

  # DIGRAM treats missing scores differently for the two tests
  expect_equal(leunbach_ipf(gap1, df_type = "digram")$df, 11)
  expect_equal(leunbach_ipf(gap2, df_type = "digram")$df, 10)
})

test_that("df_type only affects df and the asymptotic p-value", {
  d <- make_paired_scores()
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  fit_digram <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5,
                             df_type = "digram")
  differs <- c("df", "p_value", "df_type")

  expect_equal(fit$df_type, "corrected")
  expect_equal(fit_digram$df, fit$df + 1)
  expect_equal(unclass(fit)[setdiff(names(fit), differs)],
               unclass(fit_digram)[setdiff(names(fit), differs)])
  expect_output(print(fit_digram), "as in DIGRAM")
  expect_output(summary(fit_digram), "as in DIGRAM")
  expect_error(leunbach_ipf(d, df_type = "other"), "should be one of")
})

test_that("leunbach_ipf stops on scores outside the possible range", {
  d <- make_paired_scores()
  expect_error(leunbach_ipf(d, max_score1 = 4, max_score2 = 5),
               "above max_score1 = 4. Found: 5, 6")
  # Maximum scores in the wrong order
  expect_error(leunbach_ipf(d, max_score1 = 5, max_score2 = 6),
               "order of the two columns")

  negative <- replace(d, cbind(1, 2), -1)
  expect_error(leunbach_ipf(negative), "Test 2 scores must be whole numbers")
  decimal <- replace(d, cbind(1, 1), 2.5)
  expect_error(leunbach_ipf(decimal), "Found: 2.5")
  text <- data.frame(as.character(d$test1), d$test2)
  expect_error(leunbach_ipf(text), "must be numeric")
})

test_that("summary describes the direction of the gamma test", {
  fit <- leunbach_ipf(make_paired_scores())
  expect_output(summary(fit), "lower than expected")
})

test_that("fitted margins match the observed margins at convergence", {
  d <- make_paired_scores()
  fit <- leunbach_ipf(d, max_score1 = 7, max_score2 = 5)
  expect_true(fit$converged)
  expect_lte(fit$margin_diff, 1e-6)
  expect_equal(rowSums(fit$fitted), fit$row_margins, tolerance = 1e-6)
  expect_equal(colSums(fit$fitted), fit$col_margins, tolerance = 1e-6)

  # The fitted frequencies follow from the parameters
  total <- outer(fit$test1_scores, fit$test2_scores, "+")
  ratio <- (fit$total_score_freq / fit$sigma)[as.character(total)]
  ratio[is.na(ratio)] <- 0
  expect_equal(unname(fit$fitted), unname(outer(fit$gamma, fit$delta)) * ratio)
})

test_that("leunbach_ipf warns when the estimation does not converge", {
  d <- make_paired_scores()
  expect_warning(fit <- leunbach_ipf(d, max_iter = 2), "did not converge in 2")
  expect_false(fit$converged)
  expect_equal(fit$iterations, 2)
  expect_gt(fit$margin_diff, 1e-6)
})

test_that("leunbach_ipf stops on invalid maximum scores", {
  d <- make_paired_scores()
  for (bad in list(NA, "6", 6.5, -1, Inf, c(6, 7))) {
    expect_error(leunbach_ipf(d, max_score1 = bad),
                 "max_score1 must be a single whole number")
    expect_error(leunbach_ipf(d, max_score2 = bad),
                 "max_score2 must be a single whole number")
  }
})
