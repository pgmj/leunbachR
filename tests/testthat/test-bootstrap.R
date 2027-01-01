test_that("leunbach_bootstrap runs sequentially when parallel = FALSE", {
  skip_on_cran()
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  boot <- leunbach_bootstrap(fit, nsim = 10, parallel = FALSE, seed = 1)

  expect_s3_class(boot, "leunbach_bootstrap")
  expect_equal(boot$nsim, 10)
  expect_false(boot$parallel)
  expect_true(is.numeric(boot$p_lr))
  expect_true(boot$p_lr >= 0 && boot$p_lr <= 1)
})

test_that("get_equating_table returns clean data frame", {
  skip_on_cran()
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  boot <- leunbach_bootstrap(fit, nsim = 10, parallel = FALSE, seed = 1)
  tab <- get_equating_table(boot, direction = "1to2")
  expect_true(is.data.frame(tab))
  expect_true(all(c("log_theta", "rounded", "expected",
                    "ci_lower", "ci_upper", "see") %in% names(tab)))
})

test_that("get_equating_table rejects non-bootstrap input", {
  expect_error(get_equating_table(list()), "leunbach_bootstrap object")
})

test_that("bootstrap warns and runs sequentially when no cores are set", {
  skip_if_not_installed("mirai")
  old <- options(mc.cores = NULL)
  on.exit(options(old), add = TRUE)
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  expect_warning(
    boot <- leunbach_bootstrap(fit, nsim = 5, seed = 1),
    "mc.cores"
  )
  expect_false(boot$parallel)
  expect_equal(boot$n_cores, 1L)
})

test_that("bootstrap uses options(mc.cores) unless n_cores is given", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  old <- options(mc.cores = 2)
  on.exit(options(old), add = TRUE)
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  boot <- leunbach_bootstrap(fit, nsim = 10, seed = 1)
  expect_true(boot$parallel)
  expect_equal(boot$n_cores, 2)
  boot <- leunbach_bootstrap(fit, nsim = 10, n_cores = 1, seed = 1)
  expect_equal(boot$n_cores, 1)
})

test_that("bootstrap gives the same results in parallel and sequentially", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  run <- function(...) {
    boot <- leunbach_bootstrap(fit, nsim = 10, seed = 1, ...)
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

test_that("bootstrap does not change the random numbers of the session", {
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  boot <- function(...) leunbach_bootstrap(fit, nsim = 3, parallel = FALSE, ...)

  set.seed(10)
  expected <- rnorm(4)
  set.seed(10)
  first <- rnorm(2)
  boot(seed = 1)
  expect_equal(c(first, rnorm(2)), expected)

  # Without a seed, set.seed() still makes the bootstrap reproducible
  set.seed(10)
  a <- boot()
  set.seed(10)
  b <- boot()
  expect_equal(a$lr_bootstrap, b$lr_bootstrap)
  expect_false(isTRUE(all.equal(a$lr_bootstrap, boot()$lr_bootstrap)))

  # A session where no random numbers have been drawn
  rm(".Random.seed", envir = globalenv())
  boot(seed = 1)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  set.seed(1)
})

test_that("parallel bootstrap leaves mirai daemons of the user running", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  mirai::daemons(1)
  on.exit(mirai::daemons(0), add = TRUE)
  before <- mirai::call_mirai(mirai::mirai(Sys.getpid()))$data

  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  boot <- leunbach_bootstrap(fit, nsim = 4, n_cores = 1, seed = 1)
  expect_equal(boot$n_valid, 4)

  expect_equal(mirai::call_mirai(mirai::mirai(Sys.getpid()))$data, before)
  expect_equal(mirai::status(.compute = "leunbachR")$connections, 0)
})

test_that("average SEE is weighted by score frequency", {
  # Max score 7 has no respondents and must not affect the average
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 7, max_score2 = 5)
  boot <- leunbach_bootstrap(fit, nsim = 20, parallel = FALSE, seed = 1)
  expect_equal(boot$avg_see_1to2,
               weighted.mean(boot$see_1to2[1:7], table(d$test1)))
  expect_equal(boot$avg_see_2to1, weighted.mean(boot$see_2to1, table(d$test2)))
  expect_output(print(boot), sprintf("score frequency\\): %.2f",
                                     boot$avg_see_1to2))
})

test_that("bootstrap uses max_iter and tol from the fit", {
  d <- make_paired_scores(n = 200)
  run <- function(fit, ...) leunbach_bootstrap(fit, nsim = 5, seed = 1, ...)

  # Too few iterations for any sample to converge
  expect_warning(
    fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5, max_iter = 2)
  )
  boot <- run(fit, parallel = FALSE)
  expect_equal(boot$n_valid, 5)
  expect_equal(boot$n_not_converged, 5)
  expect_output(print(boot), "did not converge: 5")

  # The same number of iterations is enough with a high tolerance
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5, max_iter = 2, tol = 100)
  boot <- run(fit, parallel = FALSE)
  expect_equal(boot$n_not_converged, 0)
  expect_false(any(grepl("did not converge", capture.output(print(boot)))))
})

test_that("bootstrap accepts fits without stored max_iter and tol", {
  d <- make_paired_scores(n = 200)
  fit <- leunbach_ipf(d, max_score1 = 6, max_score2 = 5)
  old_fit <- fit
  old_fit$max_iter <- old_fit$tol <- NULL
  run <- function(fit) leunbach_bootstrap(fit, nsim = 5, seed = 1,
                                          parallel = FALSE)
  expect_equal(run(old_fit)$lr_bootstrap, run(fit)$lr_bootstrap)
})

test_that("samples that do not converge are counted in parallel too", {
  skip_on_cran()
  skip_if_not_installed("mirai")
  d <- make_paired_scores(n = 200)
  fit <- suppressWarnings(
    leunbach_ipf(d, max_score1 = 6, max_score2 = 5, max_iter = 2)
  )
  boot <- leunbach_bootstrap(fit, nsim = 5, seed = 1, n_cores = 2)
  expect_true(boot$parallel)
  expect_equal(boot$n_not_converged, 5)
})
