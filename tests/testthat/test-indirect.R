make_indirect_fits <- function(seed = 1) {
  set.seed(seed)
  n <- 250
  theta1 <- rnorm(n)
  a <- pmin(pmax(round(3 + 1.5 * theta1 + rnorm(n, sd = 0.8)), 0), 6)
  b1 <- pmin(pmax(round(2.5 + 1.3 * theta1 + rnorm(n, sd = 0.7)), 0), 5)

  theta2 <- rnorm(n)
  b2 <- pmin(pmax(round(2.5 + 1.3 * theta2 + rnorm(n, sd = 0.7)), 0), 5)
  cc <- pmin(pmax(round(3 + 1.4 * theta2 + rnorm(n, sd = 0.8)), 0), 6)

  list(
    fit_ab = leunbach_ipf(data.frame(a, b1), max_score1 = 6, max_score2 = 5),
    fit_bc = leunbach_ipf(data.frame(b2, cc), max_score1 = 5, max_score2 = 6)
  )
}

test_that("leunbach_indirect_equate produces a valid table", {
  fits <- make_indirect_fits()
  ind <- leunbach_indirect_equate(fits$fit_ab, fits$fit_bc,
                                  direction_ab = "1to2",
                                  direction_bc = "1to2")
  expect_s3_class(ind, "leunbach_indirect")
  expect_true(is.data.frame(ind$equating_table))
  expect_true(all(c("source", "theta", "expected", "rounded") %in%
                    names(ind$equating_table)))
})

test_that("indirect equating respects target score bounds", {
  fits <- make_indirect_fits()
  ind <- leunbach_indirect_equate(fits$fit_ab, fits$fit_bc,
                                  direction_ab = "1to2",
                                  direction_bc = "1to2")
  expected <- ind$equating_table$expected
  expected <- expected[!is.na(expected)]
  expect_true(all(expected >= ind$target_min))
  expect_true(all(expected <= ind$target_max))
})

test_that("leunbach_indirect_equate rejects bad input", {
  expect_error(leunbach_indirect_equate(list(), list()),
               "fit_ab must be a leunbach_ipf object")
})

test_that("indirect bootstrap warns and runs sequentially when no cores are set", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  old <- options(mc.cores = NULL)
  on.exit(options(old), add = TRUE)
  fits <- make_indirect_fits()
  expect_warning(
    boot <- leunbach_indirect_bootstrap(fits$fit_ab, fits$fit_bc,
                                        direction_ab = "1to2",
                                        direction_bc = "1to2",
                                        nsim = 5, seed = 1),
    "mc.cores"
  )
  expect_false(boot$parallel)
})

test_that("indirect bootstrap uses options(mc.cores)", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  old <- options(mc.cores = 2)
  on.exit(options(old), add = TRUE)
  fits <- make_indirect_fits()
  boot <- leunbach_indirect_bootstrap(fits$fit_ab, fits$fit_bc,
                                      direction_ab = "1to2",
                                      direction_bc = "1to2",
                                      nsim = 10, seed = 1)
  expect_true(boot$parallel)
  expect_equal(boot$n_cores, 2)
})

test_that("indirect bootstrap gives the same results in parallel and sequentially", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  fits <- make_indirect_fits()
  run <- function(...) {
    boot <- leunbach_indirect_bootstrap(fits$fit_ab, fits$fit_bc,
                                        direction_ab = "1to2",
                                        direction_bc = "1to2",
                                        nsim = 10, seed = 1, ...)
    boot[setdiff(names(boot), c("parallel", "n_cores"))]
  }
  sequential <- run(parallel = FALSE)
  expect_equal(run(n_cores = 2), sequential)

  # Same results when the session uses another generator, which is restored
  old_kind <- RNGkind("L'Ecuyer-CMRG")
  on.exit(RNGkind(old_kind[1], old_kind[2], old_kind[3]), add = TRUE)
  expect_equal(run(parallel = FALSE), sequential)
  expect_equal(RNGkind()[1], "L'Ecuyer-CMRG")
})

test_that("indirect equating stops when the anchor maximum differs", {
  fits <- make_indirect_fits()
  # Wrong direction: Test A (0-6) is used as the anchor instead of B (0-5)
  expect_error(
    leunbach_indirect_equate(fits$fit_ab, fits$fit_bc, direction_ab = "2to1"),
    "anchor test is 6 in fit_ab and 5 in fit_bc"
  )
  expect_error(
    leunbach_indirect_bootstrap(fits$fit_ab, fits$fit_bc, nsim = 2,
                                direction_ab = "2to1", parallel = FALSE),
    "anchor test is 6"
  )
})

test_that("anchor tests can have different observed ranges", {
  d_ab <- expand.grid(a = 0:3, b = 0:3)
  d_bc <- expand.grid(b = 0:4, c = 0:3)
  expect_error(leunbach_indirect_equate(leunbach_ipf(d_ab), leunbach_ipf(d_bc)),
               "max_score1 or max_score2")
  ind <- leunbach_indirect_equate(leunbach_ipf(d_ab, max_score2 = 4),
                                  leunbach_ipf(d_bc))
  expect_s3_class(ind, "leunbach_indirect")
})

test_that("average SEE is weighted by the frequency of the source scores", {
  fits <- make_indirect_fits()
  run <- function(direction_ab, fit_ab) {
    leunbach_indirect_bootstrap(fit_ab, fits$fit_bc, nsim = 10,
                                direction_ab = direction_ab, seed = 1,
                                parallel = FALSE)
  }
  boot <- run("1to2", fits$fit_ab)
  expect_equal(boot$avg_see, weighted.mean(boot$see, fits$fit_ab$row_margins))

  # Test A as the second test in the fit
  swapped <- fits$fit_ab$observed
  cells <- which(swapped > 0, arr.ind = TRUE)
  d <- data.frame(b = cells[, 2] - 1, a = cells[, 1] - 1)
  fit_ba <- leunbach_ipf(d[rep(seq_len(nrow(d)), swapped[cells]), ],
                         max_score1 = 5, max_score2 = 6)
  boot <- run("2to1", fit_ba)
  expect_equal(boot$avg_see, weighted.mean(boot$see, fit_ba$col_margins))
})

test_that("indirect bootstrap uses max_iter and tol from each fit", {
  fits <- make_indirect_fits()
  limit <- function(fit) {
    fit$max_iter <- 2
    fit
  }
  run <- function(fit_ab, fit_bc) {
    leunbach_indirect_bootstrap(fit_ab, fit_bc, nsim = 5, seed = 1,
                                parallel = FALSE)
  }
  expect_equal(run(fits$fit_ab, fits$fit_bc)$n_not_converged, 0)
  # One model that does not converge is enough
  expect_equal(run(limit(fits$fit_ab), fits$fit_bc)$n_not_converged, 5)
  boot <- run(fits$fit_ab, limit(fits$fit_bc))
  expect_equal(boot$n_not_converged, 5)
  expect_output(print(boot), "did not converge: 5")
  expect_output(summary(boot), "did not converge: 5")
})
