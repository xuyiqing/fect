

# Suggested packages that the sensitivity engine (R/honest-*.R) calls for the
# requested analyses. Sorted and unique; character(0) when nothing is computed.
.fect_sens_needs <- function(rm, smooth, numPostPeriods) {
  if (!isTRUE(rm) && !isTRUE(smooth)) {
    return(character(0))
  }
  needs <- c("tibble", "purrr", "TruncatedNormal")
  if (isTRUE(rm)) {
    needs <- c(needs, "pracma")
  }
  if (isTRUE(smooth)) {
    needs <- c(needs, "Rglpk")
  }
  if (numPostPeriods > 1) {
    needs <- c(needs, "lpSolveAPI", "Matrix", "pracma")
  } else {
    needs <- c(needs, "matrixStats")
  }
  sort(unique(needs))
}

# Stop with one install line when a needed Suggested package is missing.
.fect_sens_check_packages <- function(needs) {
  miss <- needs[!vapply(needs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss) > 0) {
    stop("fect_sens() needs the package(s) ",
         paste0("'", miss, "'", collapse = ", "), ". Install with:\n",
         "install.packages(c(", paste0("\"", miss, "\"", collapse = ", "), "))",
         call. = FALSE)
  }
  invisible(NULL)
}

fect_sens <- function(
    fect.out,
    post.periods = NA, # Post-treatment periods
    l_vec = NA, # Optional custom weighting vector
    Mbarvec = seq(0, 1, by = 0.1), # Vector of Mbar for RM analysis
    Mvec = seq(0, 0.25, 0.05), # Vector of M for Smoothness analysis
    periodMbarvec = c(0, 0.5), # Vector of Mbar for period-by-period RM analysis
    periodMvec = c(0, 0.1), # Vector of M for Smoothness analysis
    parallel = FALSE,
    cores = NULL) {
  .fect_stop_if_conformal(fect.out, "fect_sens()")
  if (!identical(parallel, FALSE)) {
    if (is.null(cores)) {
      cores <- parallelly::availableCores(omit = 2, max = 8) # use at most 8 cores
    }
    cl <- parallel::makeCluster(cores)
    doParallel::registerDoParallel(cl)
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }

  # -------------------------------------------------------------------
  # 1) Identify relevant periods and extract fect estimates + vcov
  # -------------------------------------------------------------------
  # We want event-time strings for pre and post
  pre.periods <- fect.out$placebo.period[1]:fect.out$placebo.period[2]
  ## Default: every post-treatment event time from 1 up to the last one in
  ## est.att. (Before 2.4.8 the default was 1:n - a - b, which R reads as
  ## (1:n) - a - b, so it held negative event times and the call stopped.)
  if (any(is.na(post.periods))) {
    event.times <- suppressWarnings(as.numeric(rownames(fect.out$est.att)))
    post.periods <- seq_len(max(c(0, event.times[!is.na(event.times)])))
    if (length(post.periods) == 0) {
      stop("fect_sens: the fit has no post-treatment event times.", call. = FALSE)
    }
  }
  .fect_sens_check_packages(.fect_sens_needs(
    rm = !is.null(Mbarvec) && length(Mbarvec) > 0 ||
      !is.null(periodMbarvec) && length(periodMbarvec) > 0,
    smooth = !is.null(Mvec) && length(Mvec) > 0 ||
      !is.null(periodMvec) && length(periodMvec) > 0,
    numPostPeriods = length(post.periods)))
  all.periods.char <- as.character(c(pre.periods, post.periods))

  # Make sure that:
  #   - rownames(fect.out$est.att) match these event times (e.g. "-2","-1","0","1", etc.)
  #   - fect.out$att.vcov has dimension names that match rownames(fect.out$est.att)
  # If 'att.vcov' lacks dimnames, you can do:
  #   dimnames(fect.out$att.vcov) <- list(rownames(fect.out$est.att),
  #                                       rownames(fect.out$est.att))

  # Numeric indices corresponding to those event-time strings
  idx <- match(all.periods.char, rownames(fect.out$est.att))
  ## The restrictions compare neighboring periods, so none may be missing
  ## (for example a period that fect() dropped).
  if (anyNA(idx)) {
    gap <- as.numeric(all.periods.char[is.na(idx)])
    hint <- if (any(gap <= 0)) {
      ## the placebo periods end at 0, and one of them alone is not enough
      last <- max(gap[gap <= 0])
      if (last < -1) {
        paste0("Fit again with placebo.period = c(", last + 1, ", 0).")
      } else {
        "It cannot use this fit: it needs the last two periods before treatment."
      }
    } else if (min(gap) > min(post.periods)) {
      paste0("Choose \"post.periods\" without a gap, for example post.periods = ",
             min(post.periods), if (min(gap) - 1 > min(post.periods))
               paste0(":", min(gap) - 1), ".")
    } else {
      "Choose \"post.periods\" without a gap."
    }
    stop("fect_sens() needs an estimate at every event time it uses; est.att ",
         "has none at ", paste(all.periods.char[is.na(idx)], collapse = ", "),
         ". ", hint, call. = FALSE)
  }

  # Extract DTE estimates (beta.hat) and var-cov (vcov.hat)
  beta.hat <- fect.out$est.att[idx, 1]

  if (is.matrix(fect.out$att.vcov)) {
    vcov.hat <- fect.out$att.vcov[idx, idx]
  } else if (is.matrix(fect.out$att.boot)) {
    # Fallback: compute vcov from bootstrap samples if att.vcov is unavailable
    vcov.hat <- cov(t(fect.out$att.boot[idx, , drop = FALSE]),
                    use = "pairwise.complete.obs")
    if (!is.matrix(vcov.hat)) {
      stop("fect_sens requires a valid variance-covariance matrix. ",
           "Could not compute one from bootstrap samples. ",
           "Please re-run fect() with se = TRUE and sufficient nboots.",
           call. = FALSE)
    }
  } else {
    stop("fect_sens requires a valid variance-covariance matrix (att.vcov) from fect(). ",
         "Please re-run fect() with se = TRUE and ensure sufficient bootstrap iterations (nboots).",
         call. = FALSE)
  }

  # Counts of pre and post periods
  numPrePeriods <- length(pre.periods)
  numPostPeriods <- length(post.periods)

  # -------------------------------------------------------------------
  # 2) Construct weights for an "overall" post-treatment ATT
  # -------------------------------------------------------------------
  # If the user did NOT provide a custom weighting vector l_vec,
  # default to count-based weighting (counts from each post period).
  if (any(is.na(l_vec))) {
    # Indices for post-periods in the rownames
    post.idx <- match(as.character(post.periods), rownames(fect.out$est.att))
    post.idx <- post.idx[!is.na(post.idx)]

    count <- fect.out$count[post.idx]
    w.att <- count / sum(count)
  } else {
    w.att <- l_vec
  }

  # We will attach everything to the original fect.out in new sub-lists.
  # For each approach (RM or Smoothness), we will store both:
  #   (a) Weighted-average results
  #   (b) Period-by-period results

  # Initialize empty placeholders
  fect.out$RM_Sensitivity <- NULL
  fect.out$Smooth_Sensitivity <- NULL
  rm_sens_results <- rm_original_cs <- rm_period_output <- NULL
  smooth_sens_results <- sm_original_cs <- smooth_period_output <- NULL

  # -------------------------------------------------------------------
  # 3) Relative Magnitude Analysis (RM), if Mbarvec is non-empty
  # -------------------------------------------------------------------
  if (!is.null(Mbarvec) && length(Mbarvec) > 0) {
    # 3a) Weighted-average, across the entire post-treatment window
    rm_sens_results <- suppressWarnings(createSensitivityResults_relativeMagnitudes(
      betahat = beta.hat,
      sigma = vcov.hat,
      numPrePeriods = numPrePeriods,
      numPostPeriods = numPostPeriods,
      l_vec = w.att,
      Mbarvec = Mbarvec,
      parallel = parallel
    ))


    rm_original_cs <- suppressWarnings(constructOriginalCS(
      betahat        = beta.hat,
      sigma          = vcov.hat,
      numPrePeriods  = numPrePeriods,
      numPostPeriods = numPostPeriods,
      l_vec          = w.att
    ))
  }
  if (!is.null(periodMbarvec) && length(periodMbarvec) > 0) {
    # 3b) Period-by-period robust confidence sets
    #     We'll loop over each post-treatment period and set a vector of 0s except 1 for that period
    rm_period_output <- cbind.data.frame() # Will accumulate results

    for (t_i in seq_len(numPostPeriods)) {
      # l_vec for the "t_i-th" post period (in 1..numPostPeriods)
      # We need a vector of length numPrePeriods + numPostPeriods
      # Set that post period's position to 1
      dte_l <- rep(0, numPostPeriods)
      dte_l[t_i] <- 1

      # For each t_i, we run createSensitivityResults_relativeMagnitudes
      # across all Mbar in Mbarvec
      honest.dte <- suppressWarnings(createSensitivityResults_relativeMagnitudes(
        betahat        = beta.hat,
        sigma          = vcov.hat,
        numPrePeriods  = numPrePeriods,
        numPostPeriods = numPostPeriods,
        l_vec          = dte_l,
        Mbarvec        = periodMbarvec,
        parallel       = parallel
      ))

      # Convert to data.frame
      # The returned object typically has columns lb, ub, Mbar, etc.
      # We add a column for the actual "post period"
      honest.dte <- as.data.frame(honest.dte)
      # Actual event time is post.periods[t_i]
      honest.dte$postPeriod <- post.periods[t_i]

      # Append
      rm_period_output <- rbind(rm_period_output, honest.dte)
    }
  }
  # Store results in fect.out$sensitivity.rm (overall and period-by-period
  # parts are kept independently: either may be NULL)
  if (!is.null(rm_sens_results) || !is.null(rm_period_output)) {
    fect.out$sensitivity.rm <- list(
      results = rm_sens_results,
      original = rm_original_cs,
      periods = rm_period_output
    )
  }

  # -------------------------------------------------------------------
  # 4) Smoothness Analysis (C-LF), if Mvec is non-empty
  # -------------------------------------------------------------------
  if (!is.null(Mvec) && length(Mvec) > 0) {
    # 4a) Weighted-average analysis

    smooth_sens_results <- suppressWarnings(createSensitivityResults(
      betahat = beta.hat,
      sigma = vcov.hat,
      numPrePeriods = numPrePeriods,
      numPostPeriods = numPostPeriods,
      method = "C-LF",
      l_vec = w.att,
      Mvec = Mvec,
      parallel = parallel
    ))

    sm_original_cs <- suppressWarnings(constructOriginalCS(
      betahat        = beta.hat,
      sigma          = vcov.hat,
      numPrePeriods  = numPrePeriods,
      numPostPeriods = numPostPeriods,
      l_vec          = w.att
    ))
  }
  if (!is.null(periodMvec) && length(periodMvec) > 0) {
    # 4b) Period-by-period robust confidence sets
    smooth_period_output <- cbind.data.frame()

    for (t_i in seq_len(numPostPeriods)) {
      # l_vec for the "t_i-th" post period
      dte_l <- rep(0, numPostPeriods)
      dte_l[t_i] <- 1

      honest.dte <- suppressWarnings(createSensitivityResults(
        betahat = beta.hat,
        sigma = vcov.hat,
        numPrePeriods = numPrePeriods,
        numPostPeriods = numPostPeriods,
        method = "C-LF",
        l_vec = dte_l,
        Mvec = periodMvec,
        parallel = parallel
      ))

      honest.dte <- as.data.frame(honest.dte)
      honest.dte$postPeriod <- post.periods[t_i]

      smooth_period_output <- rbind(smooth_period_output, honest.dte)
    }
  }
  # Store results in fect.out$sensitivity.smooth
  if (!is.null(smooth_sens_results) || !is.null(smooth_period_output)) {
    fect.out$sensitivity.smooth <- list(
      results = smooth_sens_results,
      original = sm_original_cs,
      periods = smooth_period_output
    )
  }
  # -------------------------------------------------------------------
  # 5) Return the updated fect.out
  # -------------------------------------------------------------------
  return(fect.out)
}
