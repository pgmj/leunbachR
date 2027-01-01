#' @title Helper Functions for Leunbach Model
#' @description Utility functions for bootstrap and equating

#' Generate parametric bootstrap table
#'
#' @description
#' Generates a bootstrap contingency table by sampling from the fitted model.
#' For each total score, samples are drawn from the multinomial distribution
#' defined by the conditional probabilities P(X=x | S=s).
#'
#' @param test1_scores Score values for Test 1
#' @param test2_scores Score values for Test 2
#' @param total_scores Total score values
#' @param total_score_freq Observed frequency for each total score
#' @param gamma Score parameters for Test 1
#' @param delta Score parameters for Test 2
#' @param sigma Total score parameters
#' @param xmin Minimum observed Test 1 score
#' @param xmax Maximum observed Test 1 score
#' @param ymin Minimum observed Test 2 score
#' @param ymax Maximum observed Test 2 score
#'
#' @return A matrix (contingency table) of bootstrap counts
#' @keywords internal
parametric_eq_bootstrap <- function(test1_scores, test2_scores, total_scores,
                                    total_score_freq, gamma, delta, sigma,
                                    xmin, xmax, ymin, ymax) {
  
  n_test1 <- length(test1_scores)
  n_test2 <- length(test2_scores)
  
  boot_table <- matrix(0, nrow = n_test1, ncol = n_test2)
  rownames(boot_table) <- test1_scores
  colnames(boot_table) <- test2_scores
  
  for (s in total_scores) {
    s_char <- as.character(s)
    n_s <- total_score_freq[s_char]
    
    if (! is.na(n_s) && n_s > 0) {
      valid_cells <- list()
      probs <- numeric()
      
      for (x in test1_scores) {
        y <- s - x
        if (y >= min(test2_scores) && y <= max(test2_scores)) {
          x_char <- as.character(x)
          y_char <- as.character(y)
          
          gamma_x <- gamma[x_char]
          delta_y <- delta[y_char]
          
          if (! is.na(gamma_x) && ! is.na(delta_y) && gamma_x > 0 && delta_y > 0) {
            valid_cells[[length(valid_cells) + 1]] <- c(x, y)
            probs <- c(probs, gamma_x * delta_y)
          }
        }
      }
      
      if (length(probs) > 0 && sum(probs) > 0) {
        probs <- probs / sum(probs)
        
        if (length(probs) == 1) {
          counts <- n_s
        } else {
          counts <- as.vector(rmultinom(1, size = n_s, prob = probs))
        }
        
        for (i in seq_along(valid_cells)) {
          x <- valid_cells[[i]][1]
          y <- valid_cells[[i]][2]
          x_idx <- which(test1_scores == x)
          y_idx <- which(test2_scores == y)
          boot_table[x_idx, y_idx] <- counts[i]
        }
      }
    }
  }
  
  return(boot_table)
}


#' Convert contingency table to data frame
#'
#' @description
#' Converts a contingency table (matrix of counts) to a data frame with
#' one row per observation, suitable for input to leunbach_ipf().
#'
#' @param tab Contingency table (matrix)
#' @param test1_scores Score values for Test 1
#' @param test2_scores Score values for Test 2
#'
#' @return A data frame with columns test1 and test2
#' @keywords internal
table_to_data <- function(tab, test1_scores, test2_scores) {
  
  test1 <- numeric()
  test2 <- numeric()
  
  for (i in seq_along(test1_scores)) {
    for (j in seq_along(test2_scores)) {
      count <- tab[i, j]
      if (count > 0) {
        test1 <- c(test1, rep(test1_scores[i], count))
        test2 <- c(test2, rep(test2_scores[j], count))
      }
    }
  }
  
  data.frame(test1 = test1, test2 = test2)
}


#' Calculate Bootstrap Standard Error of Equating
#'
#' @description
#' Computes the standard error of equating from bootstrap samples
#' using the standard deviation of the bootstrap distribution.
#'
#' @param boot_matrix Matrix of bootstrap equated scores (nsim x n_scores)
#'
#' @return Named vector of SEE values for each score
#' @keywords internal
calculate_bootstrap_see <- function(boot_matrix) {
  
  n_scores <- ncol(boot_matrix)
  see <- numeric(n_scores)
  names(see) <- colnames(boot_matrix)
  
  for (i in 1:n_scores) {
    boot_values <- boot_matrix[, i]
    valid <- ! is.na(boot_values)
    S <- sum(valid)
    
    if (S > 1) {
      boot_valid <- boot_values[valid]
      boot_mean <- sum(boot_valid) / S
      see[i] <- sqrt(sum((boot_valid - boot_mean)^2) / (S - 1))
    } else {
      see[i] <- NA
    }
  }
  
  return(see)
}


#' Average SEE, weighted by the observed frequency of each score
#'
#' Scores without respondents or without a SEE are left out.
#'
#' @keywords internal
#' @noRd
average_see <- function(see, frequency) {
  keep <- !is.na(see) & frequency > 0
  sum(see[keep] * frequency[keep]) / sum(frequency[keep])
}


#' Compute frequency of bootstrap equating errors
#'
#' @description
#' Computes the frequency distribution of equating errors (differences between
#' bootstrap equated scores and observed equated scores) for each source score.
#'
#' @param boot_rounded Matrix of bootstrap rounded scores (nsim x n_scores)
#' @param observed_rounded Vector of observed rounded scores
#' @param scores Vector of source scores
#'
#' @return Matrix of error frequencies (n_scores x 5) for errors -2, -1, 0, +1, +2
#' @keywords internal
compute_error_frequencies <- function(boot_rounded, observed_rounded, scores) {
  
  n_scores <- length(scores)
  error_levels <- c(-2, -1, 0, 1, 2)
  n_levels <- length(error_levels)
  
  freq_matrix <- matrix(0, nrow = n_scores, ncol = n_levels)
  rownames(freq_matrix) <- scores
  colnames(freq_matrix) <- error_levels
  
  for (i in 1:n_scores) {
    obs <- observed_rounded[i]
    if (is.na(obs)) next
    
    boot_vals <- boot_rounded[, i]
    boot_vals <- boot_vals[! is.na(boot_vals)]
    
    if (length(boot_vals) == 0) next
    
    errors <- boot_vals - obs
    
    # Count errors at each level
    for (j in 1:n_levels) {
      e <- error_levels[j]
      if (e == -2) {
        freq_matrix[i, j] <- sum(errors <= e)
      } else if (e == 2) {
        freq_matrix[i, j] <- sum(errors >= e)
      } else {
        freq_matrix[i, j] <- sum(errors == e)
      }
    }
    
    total <- length(boot_vals)
    if (total > 0) {
      freq_matrix[i, ] <- round(100 * freq_matrix[i, ] / total, 1)
    }
  }
  
  return(freq_matrix)
}


#' Print SEE table for one direction
#'
#' @description
#' Prints a formatted table showing equating results with bootstrap
#' confidence intervals, standard errors, and error frequencies.
#'
#' @param x A leunbach_bootstrap object
#' @param direction "1to2" or "2to1"
#'
#' @keywords internal
print_see_table <- function(x, direction = "1to2") {
  
  conf_pct <- round(x$conf_level * 100)
  
  if (direction == "1to2") {
    cat(sprintf("Equating Test1 to Test2 (with %d%% CI)\n", conf_pct))
    cat("============================================================================\n\n")
    
    eq_table <- x$eq_1to2$equating_table
    see <- x$see_1to2
    avg_see <- x$avg_see_1to2
    ci_lower <- x$ci_lower_1to2
    ci_upper <- x$ci_upper_1to2
    error_freq <- x$error_freq_1to2
    source_min <- x$fit$xmin
    source_max <- x$fit$xmax
    scores <- x$fit$test1_scores
  } else {
    cat(sprintf("Equating Test2 to Test1 (with %d%% CI)\n", conf_pct))
    cat("============================================================================\n\n")
    
    eq_table <- x$eq_2to1$equating_table
    see <- x$see_2to1
    avg_see <- x$avg_see_2to1
    ci_lower <- x$ci_lower_2to1
    ci_upper <- x$ci_upper_2to1
    error_freq <- x$error_freq_2to1
    source_min <- x$fit$ymin
    source_max <- x$fit$ymax
    scores <- x$fit$test2_scores
  }
  
  valid <- scores >= source_min & scores <= source_max
  
  cat("                                                                Frequency of bootstrap errors\n")
  cat(sprintf("Score      Theta  Rounded  Expected    %d%% CI          SEE      -2    -1     0    +1    +2\n", conf_pct))
  cat("--------------------------------------------------------------------------------------------------\n")
  
  for (i in which(valid)) {
    theta_val <- eq_table[i, 2]
    if (is.na(theta_val) || theta_val <= 0) {
      log_theta_str <- "       NA"
    } else {
      log_theta_str <- sprintf("%9.5f", log(theta_val))
    }
    ci_str <- sprintf("[%5.2f, %5.2f]", ci_lower[i], ci_upper[i])
    cat(sprintf("%5d  %s  %7d    %5.2f   %15s  %5.2f   %5.1f %5.1f %5.1f %5.1f %5.1f\n",
                eq_table[i, 1], log_theta_str, eq_table[i, 4], eq_table[i, 3],
                ci_str, see[i],
                error_freq[i, 1], error_freq[i, 2], error_freq[i, 3],
                error_freq[i, 4], error_freq[i, 5]))
  }
  
  cat("--------------------------------------------------------------------------------------------------\n")
  
  cat(sprintf("Average SEE (weighted by score frequency): %.2f\n", avg_see))
}


#' Print SEE table for indirect equating
#' @keywords internal
print_indirect_see_table <- function(x) {
  
  conf_pct <- round(x$conf_level * 100)
  
  cat(sprintf("Indirect Equating: %s -> %s (with %d%% CI)\n",
              x$indirect_eq$source_name, x$indirect_eq$target_name, conf_pct))
  cat("=======================================================================================\n\n")
  
  valid <- x$source_scores >= x$source_min & x$source_scores <= x$source_max
  
  # Get theta values from indirect equating table
  #theta_values <- x$indirect_eq$equating_table$theta
  
  cat("                                                         Frequency of bootstrap errors\n")
  cat(sprintf("Score      Rounded  Expected    %d%% CI          SEE      -2    -1     0    +1    +2   Failed%%\n", conf_pct))
  cat("--------------------------------------------------------------------------------------------------------\n")
  
  for (i in which(valid)) {
    if (is.na(x$observed_expected[i])) next
    
    # theta_val <- theta_values[i]
    # if (is.na(theta_val) || theta_val <= 0) {
    #   log_theta_str <- "       NA"
    # } else {
    #   log_theta_str <- sprintf("%9.5f", log(theta_val))
    # }
    ci_str <- sprintf("[%5.2f, %5.2f]", x$ci_lower[i], x$ci_upper[i])
    cat(sprintf("%5d  %7d    %5.2f   %15s  %5.2f   %5.1f %5.1f %5.1f %5.1f %5.1f   %5.1f%%\n",
                x$source_scores[i], #log_theta_str, 
                x$observed_rounded[i], x$observed_expected[i],
                ci_str, x$see[i],
                x$error_freq[i, 1], x$error_freq[i, 2], x$error_freq[i, 3],
                x$error_freq[i, 4], x$error_freq[i, 5],
                x$prop_failed[i]))
  }
  
  cat("--------------------------------------------------------------------------------------------------------\n")
  cat(sprintf("Average SEE (weighted by score frequency): %.2f\n", x$avg_see))
}


#' Diagnostic function for equating
#'
#' @description
#' Diagnoses potential issues with person parameter estimation by displaying
#' theta values and expected scores for each source score.
#'
#' @param fit A leunbach_ipf object
#' @param direction Direction of equating:  "1to2" or "2to1"
#' @param method Optimization method: "optimize" or "newton"
#'
#' @return Invisibly returns `NULL`; called for its side effect of printing
#'   a diagnostic table.
#'
#' @examples
#' set.seed(123)
#' n <- 400
#' theta <- rnorm(n)
#' test1 <- pmin(pmax(round(3 + 1.5 * theta + rnorm(n, sd = 0.8)), 0), 6)
#' test2 <- pmin(pmax(round(2.5 + 1.3 * theta + rnorm(n, sd = 0.7)), 0), 5)
#' fit <- leunbach_ipf(data.frame(test1, test2),
#'                     max_score1 = 6, max_score2 = 5)
#' diagnose_equating(fit, direction = "1to2")
#'
#' @export
diagnose_equating <- function(fit, direction = c("1to2", "2to1"),
                              method = c("optimize", "newton")) {
  
  direction <- match.arg(direction)
  method <- match.arg(method)
  
  if (direction == "1to2") {
    source_scores <- fit$test1_scores
    source_gamma <- fit$gamma
    source_min <- fit$xmin
    source_max <- fit$xmax
    target_gamma <- fit$delta
    target_min <- fit$ymin
    target_max <- fit$ymax
  } else {
    source_scores <- fit$test2_scores
    source_gamma <- fit$delta
    source_min <- fit$ymin
    source_max <- fit$ymax
    target_gamma <- fit$gamma
    target_min <- fit$xmin
    target_max <- fit$xmax
  }
  
  cat("Diagnostic for equating\n")
  cat("=======================\n\n")
  cat(sprintf("Method: %s\n", method))
  cat(sprintf("Source range: %d to %d\n", source_min, source_max))
  cat(sprintf("Target range:  %d to %d\n\n", target_min, target_max))
  
  cat("Score  Theta (raw)    Theta (log)    Expected Target\n")
  cat("-----------------------------------------------------\n")
  
  for (x in source_scores[source_scores >= source_min & source_scores <= source_max]) {
    theta <- estimate_person_parameter(x, source_gamma, source_min, source_max,
                                       method = method)
    
    if (! is.na(theta) && theta > 0) {
      true_score <- calculate_true_score(theta, target_gamma, target_min, target_max)
      cat(sprintf("%5d  %12.6f  %12.6f  %12.2f\n",
                  x, theta, log(theta), true_score))
    } else {
      cat(sprintf("%5d  %12s  %12s  %12s\n", x, "NA", "NA", "NA"))
    }
  }
}


#' Extract equating table with bootstrap confidence intervals
#'
#' @description
#' Extracts equating results from a bootstrap object as a clean data frame
#' with log theta values, confidence intervals and standard errors.
#'
#' @param boot A leunbach_bootstrap object
#' @param direction "1to2" or "2to1"
#'
#' @return A data frame with equating results and CIs
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' n <- 300
#' theta <- rnorm(n)
#' test1 <- pmin(pmax(round(3 + 1.5 * theta + rnorm(n, sd = 0.8)), 0), 6)
#' test2 <- pmin(pmax(round(2.5 + 1.3 * theta + rnorm(n, sd = 0.7)), 0), 5)
#' fit <- leunbach_ipf(data.frame(test1, test2),
#'                     max_score1 = 6, max_score2 = 5)
#' boot <- leunbach_bootstrap(fit, nsim = 25, parallel = FALSE, seed = 1)
#' get_equating_table(boot, direction = "1to2")
#' }
#'
#' @export
get_equating_table <- function(boot, direction = c("1to2", "2to1")) {
  
  if (!inherits(boot, "leunbach_bootstrap")) {
    stop("Input must be a leunbach_bootstrap object")
  }
  
  direction <- match.arg(direction)
  
  if (direction == "1to2") {
    eq_table <- boot$eq_1to2$equating_table
    see <- boot$see_1to2
    ci_lower <- boot$ci_lower_1to2
    ci_upper <- boot$ci_upper_1to2
    source_min <- boot$fit$xmin
    source_max <- boot$fit$xmax
    scores <- boot$fit$test1_scores
  } else {
    eq_table <- boot$eq_2to1$equating_table
    see <- boot$see_2to1
    ci_lower <- boot$ci_lower_2to1
    ci_upper <- boot$ci_upper_2to1
    source_min <- boot$fit$ymin
    source_max <- boot$fit$ymax
    scores <- boot$fit$test2_scores
  }
  
  valid <- scores >= source_min & scores <= source_max
  
  # Get theta values and convert to log_theta
  theta_vals <- eq_table[valid, 2]
  log_theta <- ifelse(is.na(theta_vals) | theta_vals <= 0, NA, round(log(theta_vals), 4))
  
  result <- data.frame(
    source_score = eq_table[valid, 1],
    log_theta = log_theta,
    rounded = eq_table[valid, 4],
    expected = round(eq_table[valid, 3], 2),
    ci_lower = round(ci_lower[valid], 2),
    ci_upper = round(ci_upper[valid], 2),
    see = round(see[valid], 2)
  )
  
  colnames(result)[1] <- colnames(eq_table)[1]
  
  return(result)
}


#' Calculate Goodman-Kruskal Gamma and test statistic
#'
#' @description
#' Computes Goodman & Kruskal's Gamma coefficient for both observed and
#' expected tables, and tests whether they differ significantly.
#' Gamma measures the strength of association between two ordinal variables.
#' Uses a one-sided test following the DIGRAM implementation.
#'
#' @param observed Observed contingency table
#' @param expected Expected (fitted) contingency table
#' @param xmin Minimum observed Test 1 score
#' @param xmax Maximum observed Test 1 score
#' @param ymin Minimum observed Test 2 score
#' @param ymax Maximum observed Test 2 score
#'
#' @return A list containing:
#'   - gamma_observed: Gamma coefficient for observed data
#'   - gamma_expected: Gamma coefficient for expected data
#'   - se_gamma: Standard error of gamma
#'   - z_statistic: Z statistic (expected - observed) / SE
#'   - p_value: One-sided p-value from standard normal
#'
#' @keywords internal
calculate_gamma_test <- function(observed, expected, xmin, xmax, ymin, ymax) {
  
  # Get row and column names as numeric scores
  row_scores <- as.numeric(rownames(observed))
  col_scores <- as.numeric(colnames(observed))
  
  # Get indices for the observed range
  row_idx <- which(row_scores >= xmin & row_scores <= xmax)
  col_idx <- which(col_scores >= ymin & col_scores <= ymax)
  
  if (length(row_idx) < 2 || length(col_idx) < 2) {
    return(list(gamma_observed = NA, gamma_expected = NA, 
                se_gamma = NA, z_statistic = NA, p_value = NA))
  }
  
  # Subset tables to observed range
  obs_tab <- observed[row_idx, col_idx, drop = FALSE]
  exp_tab <- expected[row_idx, col_idx, drop = FALSE]
  
  n_row <- nrow(obs_tab)
  n_col <- ncol(obs_tab)
  
  # Pre-compute C_ij and D_ij matrices for observed table
  # C_ij = cells concordant with (i,j): above-left + below-right
  # D_ij = cells discordant with (i,j): above-right + below-left
  
  C_obs <- matrix(0, nrow = n_row, ncol = n_col)
  D_obs <- matrix(0, nrow = n_row, ncol = n_col)
  
  for (i in 1:n_row) {
    for (j in 1:n_col) {
      c_sum <- 0
      d_sum <- 0
      
      # Above and to the left (concordant)
      if (i > 1 && j > 1) {
        c_sum <- c_sum + sum(obs_tab[1:(i-1), 1:(j-1)])
      }
      
      # Below and to the right (concordant)
      if (i < n_row && j < n_col) {
        c_sum <- c_sum + sum(obs_tab[(i+1):n_row, (j+1):n_col])
      }
      
      # Above and to the right (discordant)
      if (i > 1 && j < n_col) {
        d_sum <- d_sum + sum(obs_tab[1:(i-1), (j+1):n_col])
      }
      
      # Below and to the left (discordant)
      if (i < n_row && j > 1) {
        d_sum <- d_sum + sum(obs_tab[(i+1):n_row, 1:(j-1)])
      }
      
      C_obs[i, j] <- c_sum
      D_obs[i, j] <- d_sum
    }
  }
  
  # Calculate P (concordant pairs) and Q (discordant pairs) for observed
  # P = sum(C_ij * n_ij) / 2, Q = sum(D_ij * n_ij) / 2
  P_obs <- sum(C_obs * obs_tab) / 2
  Q_obs <- sum(D_obs * obs_tab) / 2
  
  if ((P_obs + Q_obs) == 0) {
    return(list(gamma_observed = NA, gamma_expected = NA, 
                se_gamma = NA, z_statistic = NA, p_value = NA))
  }
  
  gamma_observed <- (P_obs - Q_obs) / (P_obs + Q_obs)
  
  # Pre-compute C_ij and D_ij matrices for expected table
  C_exp <- matrix(0, nrow = n_row, ncol = n_col)
  D_exp <- matrix(0, nrow = n_row, ncol = n_col)
  
  for (i in 1:n_row) {
    for (j in 1:n_col) {
      c_sum <- 0
      d_sum <- 0
      
      if (i > 1 && j > 1) {
        c_sum <- c_sum + sum(exp_tab[1:(i-1), 1:(j-1)])
      }
      
      if (i < n_row && j < n_col) {
        c_sum <- c_sum + sum(exp_tab[(i+1):n_row, (j+1):n_col])
      }
      
      if (i > 1 && j < n_col) {
        d_sum <- d_sum + sum(exp_tab[1:(i-1), (j+1):n_col])
      }
      
      if (i < n_row && j > 1) {
        d_sum <- d_sum + sum(exp_tab[(i+1):n_row, 1:(j-1)])
      }
      
      C_exp[i, j] <- c_sum
      D_exp[i, j] <- d_sum
    }
  }
  
  # Calculate P and Q for expected
  P_exp <- sum(C_exp * exp_tab) / 2
  Q_exp <- sum(D_exp * exp_tab) / 2
  
  if ((P_exp + Q_exp) == 0) {
    gamma_expected <- NA
  } else {
    gamma_expected <- (P_exp - Q_exp) / (P_exp + Q_exp)
  }
  
  # Calculate standard error using expected table (following DIGRAM)
  # psi_ij = 2 * (Q * C_ij - P * D_ij) / (P + Q)^2
  # sigma^2 = sum(n_ij * psi_ij^2)
  # se = sqrt(sigma^2)
  
  psi_exp <- 2 * (Q_exp * C_exp - P_exp * D_exp) / (P_exp + Q_exp)^2
  sigma2_exp <- sum(exp_tab * psi_exp^2)
  
  if (sigma2_exp > 0) {
    se_gamma <- sqrt(sigma2_exp)
  } else {
    se_gamma <- NA
  }
  
  # Z test: (expected - observed) / SE
  # One-sided p-value following DIGRAM: tests if observed gamma is lower than expected
  if (!is.na(se_gamma) && se_gamma > 0) {
    z_statistic <- (gamma_expected - gamma_observed) / se_gamma
    p_value <- 1 - pnorm(z_statistic)  # One-sided p-value (lower tail)
  } else {
    z_statistic <- NA
    p_value <- NA
  }
  
  list(
    gamma_observed = gamma_observed,
    gamma_expected = gamma_expected,
    se_gamma = se_gamma,
    z_statistic = z_statistic,
    p_value = p_value
  )
}


#' Set a seed with R's default random number generators
#'
#' mirai workers use the "L'Ecuyer-CMRG" generator and an ordinary R session
#' uses "Mersenne-Twister", so `set.seed(seed)` alone gives different bootstrap
#' samples in parallel and sequentially.
#'
#' @keywords internal
#' @noRd
set_seed_pinned <- function(seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
}


#' Save and restore the state of the session's random number generator
#'
#' Used by the bootstrap functions, so that they do not change the random
#' numbers that the user draws afterwards.
#'
#' @keywords internal
#' @noRd
save_rng <- function() {
  list(
    seed = get0(".Random.seed", envir = globalenv(), inherits = FALSE),
    kind = RNGkind()
  )
}

restore_rng <- function(state) {
  # Needed when there is no seed to restore, since the seed includes the kind
  if (!identical(RNGkind(), state$kind)) {
    # sample.kind = "Rounding" gives a warning
    suppressWarnings(RNGkind(state$kind[1], state$kind[2], state$kind[3]))
  }
  if (!is.null(state$seed)) {
    assign(".Random.seed", state$seed, envir = globalenv())
  } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    rm(".Random.seed", envir = globalenv())
  }
  invisible(NULL)
}


#' Stop if scores are not whole numbers from 0 to the maximum score
#'
#' @keywords internal
#' @noRd
check_scores <- function(scores, max_score, test) {
  show <- function(x) {
    x <- sort(unique(x))
    paste0(paste(x[seq_len(min(5, length(x)))], collapse = ", "), if (length(x) > 5) ", ...")
  }
  
  invalid <- !is.finite(scores) | scores < 0 | scores != round(scores)
  if (any(invalid)) {
    stop(sprintf("Test %d scores must be whole numbers of 0 or more. Found: %s",
                 test, show(scores[invalid])), call. = FALSE)
  }
  
  too_high <- scores > max_score
  if (any(too_high)) {
    stop(sprintf(
      paste0("Test %d has %d scores above max_score%d = %s. Found: %s\n",
             "Check the maximum scores and the order of the two columns."),
      test, sum(too_high), test, format(max_score), show(scores[too_high])
    ), call. = FALSE)
  }
}


#' Stop if a maximum score is not a single whole number of 0 or more
#'
#' @keywords internal
#' @noRd
check_max_score <- function(max_score, test) {
  valid <- is.numeric(max_score) && length(max_score) == 1 &&
    is.finite(max_score) && max_score >= 0 && max_score == round(max_score)
  if (!valid) {
    stop(sprintf("max_score%d must be a single whole number of 0 or more.", test),
         call. = FALSE)
  }
}


#' Estimate the model in a bootstrap sample
#'
#' Uses the same convergence settings as the original fit. Warnings about
#' convergence are suppressed, since the bootstrap functions count the samples
#' that did not converge.
#'
#' @param boot_data Data frame with the scores in the bootstrap sample
#' @param fit_data List with test1_scores, test2_scores, max_iter and tol from
#'   the original fit
#'
#' @keywords internal
#' @noRd
refit_bootstrap <- function(boot_data, fit_data) {
  args <- list(
    boot_data,
    max_score1 = max(fit_data$test1_scores),
    max_score2 = max(fit_data$test2_scores),
    # The df are not used here, and "digram" is much faster for long tests
    df_type = "digram"
  )
  # Fits from version 0.1.0 do not include these, and then the defaults are used
  args$max_iter <- fit_data$max_iter
  args$tol <- fit_data$tol
  suppressWarnings(do.call(leunbach_ipf, args))
}


#' Print the number of bootstrap samples that did not converge, if any
#'
#' @keywords internal
#' @noRd
print_not_converged <- function(n, indent = "") {
  if (isTRUE(n > 0)) {
    cat(sprintf("%sSamples that did not converge: %d (included in the results)\n",
                indent, n))
  }
}
