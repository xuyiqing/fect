###################################################################
## CV Helper Functions — single canonical implementation of one
## (r, fold) or (lambda, fold) scoring iteration for each call site.
##
## All functions are internal (prefix ".") and not exported.
## Used by cv.R (notyettreated path) and fect_nevertreated.R (nevertreated path).
###################################################################

## Threshold (Nco * TT) above which CV parallelism auto-enables for each method.
## Used when parallel = TRUE (auto mode); overridden when parallel = "cv".
## CFE value is a placeholder — empirical tuning is deferred to Phase 3.
.CV_PARALLEL_THRESH <- list(ife = 20000L, mc = 20000L, cfe = 60000L)


## Build a PSOCK cluster that inherits the parent's `.libPaths()` so that
## workers can find `fect` (and other user-installed packages) regardless
## of how the parent R session was launched (e.g. Quarto render, RStudio,
## bare Rscript). The default `future::plan(future::multisession)` does
## not propagate libPaths, which causes "no package called 'fect'" worker
## init errors in non-default R session contexts. Use this helper anywhere
## the package would otherwise call `future::plan(future::multisession,
## workers = cores)`. Returns the cluster object; caller is responsible
## for calling `future::plan(future::cluster, workers = cl)` and the
## subsequent on.exit cleanup.
.fect_make_future_cluster <- function(cores) {
    cl <- parallelly::makeClusterPSOCK(
        workers      = cores,
        rscript_libs = .libPaths(),
        autoStop     = TRUE
    )
    ## Pre-load packages on workers with messages + warnings suppressed
    ## (v2.4.2+). Without this, each worker fires "package was built under
    ## R version X.Y.Z" warnings from the user's local R / package skew on
    ## first use of mvtnorm / future / etc., once per worker. These are
    ## informational, not actionable, but they clutter user-facing output
    ## (especially under parametric bootstrap where mvtnorm::rmvnorm
    ## fires per worker).
    parallel::clusterEvalQ(cl, {
        suppressPackageStartupMessages({
            suppressWarnings({
                ## Pre-load packages used inside parallel paths.
                requireNamespace("mvtnorm",       quietly = TRUE)
                requireNamespace("future",        quietly = TRUE)
                requireNamespace("future.apply",  quietly = TRUE)
                requireNamespace("doParallel",    quietly = TRUE)
                requireNamespace("foreach",       quietly = TRUE)
            })
        })
        ## Suppress "built under R version" warnings for any subsequent
        ## library() / requireNamespace() inside this worker.
        options(warn.conflicts = FALSE)
    })
    cl
}


## Run `expr` with "package was built under R version" warnings
## suppressed (they fire from parallel workers loading packages
## compiled against a slightly newer R; informational, not actionable).
## Other warnings pass through normally. Use to wrap parallel-execution
## entry points (future_lapply / foreach calls) so user-facing output
## isn't cluttered. Added v2.4.2.
.fect_with_quiet_pkg_warnings <- function(expr) {
    withCallingHandlers(
        expr,
        warning = function(w) {
            msg <- conditionMessage(w)
            if (grepl("was built under R version", msg, fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    )
}


## Normalize the cv.method argument across all CV entry points
## (fect_cv, fect_binary_cv, fect_nevertreated, fect_mspe).
##
## Adds `"block"` as a forward-looking alias for `"all_units"` (added in
## v2.3.0; the names will be unified in v2.4.0 alongside a new `cv.units`
## parameter). Emits a one-time deprecation `message()` when the user
## passes the legacy `"all_units"` or `"treated_units"` strings, then
## maps `"block"` -> `"all_units"` so all internal code paths stay
## unchanged in this release.
##
## Returns the canonical (internal) cv.method string. `loo` and
## `rolling` pass through unchanged.

## Check `cv.donut` against `cv.nobs` for block cross-validation. Block folds
## (cv.sample() in R/support.R) hold out runs of cv.nobs consecutive periods
## and, when cv.nobs >= 3, score only positions cv.donut .. cv.nobs -
## cv.donut - 1 of each run. With 2 * cv.donut >= cv.nobs nothing is left to
## score, and the CV used to stop with the internal "No residuals to score."
## Rolling and loo folds do not use cv.donut. Takes the normalized cv.method
## ("all_units" = block).
.fect_check_cv_donut <- function(cv.donut, cv.nobs, cv.method) {
    if (!is.numeric(cv.donut) || length(cv.donut) != 1 || is.na(cv.donut) ||
        cv.donut < 0 || cv.donut != round(cv.donut)) {
        stop("\"cv.donut\" must be a non-negative whole number.", call. = FALSE)
    }
    if (cv.method %in% c("all_units", "treated_units") &&
        cv.nobs >= 3 && 2 * cv.donut >= cv.nobs) {
        stop(sprintf(paste0(
            "\"cv.donut\" = %d leaves no held-out period to score when ",
            "\"cv.nobs\" = %d. Block cross-validation holds out cv.nobs ",
            "consecutive periods and scores only the middle ",
            "cv.nobs - 2 * cv.donut of them. Use cv.donut <= %d, or a larger ",
            "cv.nobs."), as.integer(cv.donut), as.integer(cv.nobs),
            as.integer((cv.nobs - 1) %/% 2)), call. = FALSE)
    }
    invisible(TRUE)
}

.fect_normalize_cv_method <- function(cv.method,
                                      allowed = c("rolling", "block",
                                                  "all_units",
                                                  "treated_units",
                                                  "loo")) {
    cv.method <- match.arg(cv.method, allowed)
    if (cv.method == "all_units") {
        message('Note: cv.method = "all_units" is being deprecated; ',
                'use cv.method = "block" instead. ',
                'Both names produce identical behavior in this release.')
    }
    if (cv.method == "block") {
        cv.method <- "all_units"  # internal dispatch alias
    }
    if (cv.method == "treated_units") {
        message('Note: cv.method = "treated_units" is a legacy name ',
                '(block masking with anchors in treated pre-treatment cells); ',
                'it still works.')
    }
    cv.method
}


## --------------------------------------------------------------------------
## 2a. IFE all_units variant (notyettreated context)
##     Called from cv.R IFE loop (both serial and parallel branches)
## --------------------------------------------------------------------------
.fect_cv_score_one_ife_all <- function(
    ii,            # fold index (integer, 1..k)
    r,             # candidate rank (integer)
    YY,            # TT×N outcome matrix (masked-zero version)
    Y0CV,          # TT×N×k array of initial Y0 per fold
    X,             # TT×N×p covariate array
    II,            # TT×N observation indicator
    W.use,         # TT×N weight matrix or scalar 0
    WW,            # TT×N weight matrix (unmasked) or NULL
    beta0CV,       # p×1×k or 1×0×k array of initial beta0 per fold
    rmCV,          # list of k integer vectors (masked indices)
    estCV,         # list of k integer vectors (scored indices)
    T.on,          # TT×N matrix of event-time indicators
    force,         # integer: force FE type
    cv_tol,        # numeric tolerance for CV fits
    max.iteration, # integer
    use_weight     # integer: 0 or 1
) {
    II.cv <- II
    II.cv[rmCV[[ii]]] <- 0
    YY.cv <- YY
    YY.cv[rmCV[[ii]]] <- 0
    if (use_weight) {
        W.use2 <- W.use
        W.use2[rmCV[[ii]]] <- 0
    } else {
        W.use2 <- as.matrix(0)
    }
    est.cv.fit <- inter_fe_ub(
        YY.cv, as.matrix(Y0CV[, , ii]), X, II.cv,
        W.use2, as.matrix(beta0CV[, , ii]),
        r, force, cv_tol, max.iteration
    )$fit
    resid_ii <- YY[estCV[[ii]]] - est.cv.fit[estCV[[ii]]]
    idx_ii <- as.character(T.on[estCV[[ii]]])
    idx_ii[which(is.na(idx_ii))] <- "Control"
    obs_w_ii <- if (use_weight == 1) WW[estCV[[ii]]] else NULL
    list(resid = resid_ii, time_idx = idx_ii, obs_w = obs_w_ii)
}


## --------------------------------------------------------------------------
## 2b. MC all_units variant (notyettreated context)
##     Helper defined for symmetry; parallel branch wired in Phase 2.
## --------------------------------------------------------------------------
.fect_cv_score_one_mc_all <- function(
    ii,
    lambda_i,
    YY,
    Y0CV,
    X,
    II,
    W.use,
    WW,
    beta0CV,
    rmCV,
    estCV,
    T.on,
    force,
    cv_tol,
    max.iteration,
    use_weight
) {
    II.cv <- II; II.cv[rmCV[[ii]]] <- 0
    YY.cv <- YY; YY.cv[rmCV[[ii]]] <- 0
    W.use2 <- if (use_weight) {
        W2 <- W.use; W2[rmCV[[ii]]] <- 0; W2
    } else {
        as.matrix(0)
    }
    est.cv.fit <- inter_fe_mc(
        YY.cv, as.matrix(Y0CV[, , ii]), X, II.cv,
        W.use2, as.matrix(beta0CV[, , ii]),
        1L, lambda_i, force, cv_tol, max.iteration
    )$fit
    resid_ii <- YY[estCV[[ii]]] - est.cv.fit[estCV[[ii]]]
    idx_ii <- as.character(T.on[estCV[[ii]]]); idx_ii[is.na(idx_ii)] <- "Control"
    obs_w_ii <- if (use_weight == 1) WW[estCV[[ii]]] else NULL
    list(resid = resid_ii, time_idx = idx_ii, obs_w = obs_w_ii)
}


## --------------------------------------------------------------------------
## 2c. nevertreated IFE all_units variant
##     Replaces the inline body in fect_nevertreated.R IFE all_units foreach block
## --------------------------------------------------------------------------
.fect_cv_score_one_ife_nt_all <- function(
    ii,
    YY.co,
    Y0CV.co,
    X.co,
    II.co,
    W.use,
    W,
    beta0CV.co,
    rmCV,
    estCV,
    r,
    force,
    cv_tol,
    max.iteration
) {
    II.co.cv <- II.co; II.co.cv[rmCV[[ii]]] <- 0
    YY.co.cv <- YY.co; YY.co.cv[rmCV[[ii]]] <- 0
    W.cv <- if (!is.null(W)) {
        W2 <- W.use; W2[rmCV[[ii]]] <- 0; W2
    } else {
        as.matrix(0)
    }
    est.cv.fit <- inter_fe_ub(
        YY.co.cv, as.matrix(Y0CV.co[, , ii]), X.co, II.co.cv,
        W.cv, as.matrix(beta0CV.co[, , ii]),
        r, force, cv_tol, max.iteration
    )$fit
    resid_ii <- YY.co[estCV[[ii]]] - est.cv.fit[estCV[[ii]]]
    list(
        resid    = resid_ii,
        time_idx = rep("Control", length(resid_ii)),
        obs_w    = if (!is.null(W)) W.use[estCV[[ii]]] else NULL
    )
}


## --------------------------------------------------------------------------
## 2d. nevertreated IFE treated_units variant
##     Uses precomputed F.hat, U.tr, pre from the outer r-loop.
## --------------------------------------------------------------------------
.fect_cv_score_one_ife_nt_tr <- function(
    ii,
    U.tr,
    F.hat,
    pre,
    r,
    force,
    rmCV.tr,
    estCV.tr,
    W.tr,
    T.on,
    tr,
    TT,
    Ntr
) {
    pre.cv <- pre; pre.cv[rmCV.tr[[ii]]] <- 0
    if (r == 0) {
        if (force %in% c(1, 3)) {
            alpha.cv <- rep(0, Ntr)
            for (j in 1:Ntr) {
                pre_t <- which(pre.cv[, j] == 1)
                if (length(pre_t) > 0) alpha.cv[j] <- mean(U.tr[pre_t, j])
            }
            fitted.cv <- matrix(alpha.cv, TT, Ntr, byrow = TRUE)
        } else {
            fitted.cv <- matrix(0, TT, Ntr)
        }
    } else {
        fitted.cv <- matrix(0, TT, Ntr)
        for (j in 1:Ntr) {
            pre_t <- which(pre.cv[, j] == 1)
            if (length(pre_t) >= ncol(F.hat)) {
                F.pre <- as.matrix(F.hat[pre_t, , drop = FALSE])
                lam <- try(
                    solve(t(F.pre) %*% F.pre) %*% t(F.pre) %*% U.tr[pre_t, j],
                    silent = TRUE
                )
                if (!"try-error" %in% class(lam)) fitted.cv[, j] <- F.hat %*% lam
            }
        }
    }
    resid_ii <- U.tr[estCV.tr[[ii]]] - fitted.cv[estCV.tr[[ii]]]
    obs_w_ii <- if (!is.null(W.tr)) W.tr[estCV.tr[[ii]]] else NULL
    idx_ii <- NULL
    if (!is.null(T.on)) {
        T.on.tr <- T.on[, tr, drop = FALSE]
        idx_ii <- as.character(T.on.tr[estCV.tr[[ii]]])
        idx_ii[is.na(idx_ii)] <- "Control"
    }
    list(resid = resid_ii, time_idx = idx_ii, obs_w = obs_w_ii)
}


## --------------------------------------------------------------------------
## 2e. nevertreated CFE all_units variant
##     Same structure as 2c but calls complex_fe_ub with full CFE argument list
## --------------------------------------------------------------------------
.fect_cv_score_one_cfe_nt_all <- function(
    ii,
    YY.co,
    Y0CV.co,
    X.co,
    II.co,
    W.use,
    W,
    beta0CV.co,
    X.extra.FE.co.fit,
    X.Z.co,
    X.Q.co,
    X.gamma.co,
    X.kappa.co,
    Zgamma.id,
    kappaQ.id,
    rmCV,
    estCV,
    r,
    force,
    cv_tol,
    max.iteration
) {
    II.co.cv <- II.co; II.co.cv[rmCV[[ii]]] <- 0
    YY.co.cv <- YY.co; YY.co.cv[rmCV[[ii]]] <- 0
    W.cv <- if (!is.null(W)) {
        W2 <- W.use; W2[rmCV[[ii]]] <- 0; W2
    } else {
        as.matrix(0)
    }
    est.cv.co <- complex_fe_ub(
        YY.co.cv, as.matrix(Y0CV.co[, , ii]), X.co,
        X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
        Zgamma.id, kappaQ.id,
        II.co.cv, W.cv, as.matrix(beta0CV.co[, , ii]),
        r, force = force, cv_tol, max.iteration
    )
    resid_ii <- YY.co[estCV[[ii]]] - est.cv.co$fit[estCV[[ii]]]
    list(
        capped   = est.cv.co$niter > max.iteration, # stopped before it converged
        resid    = resid_ii,
        time_idx = rep("Control", length(resid_ii)),
        obs_w    = if (!is.null(W)) W.use[estCV[[ii]]] else NULL
    )
}


## --------------------------------------------------------------------------
## 2f. nevertreated CFE treated_units variant
##     Same structure as 2d: F.hat, U.tr, pre passed in as arguments.
##     Body is identical to IFE treated_units — factor loadings computation
##     is independent of whether the control fit used IFE or CFE.
## --------------------------------------------------------------------------
.fect_cv_score_one_cfe_nt_tr <- function(
    ii,
    U.tr,
    F.hat,
    pre,
    r,
    force,
    rmCV.tr,
    estCV.tr,
    W.tr,
    T.on,
    tr,
    TT,
    Ntr,
    trends = NULL,
    labels = NULL
) {
    pre.cv <- pre; pre.cv[rmCV.tr[[ii]]] <- 0
    if (length(trends) + length(labels) > 0) {
        fitted.cv <- .fect_treated_fit(
            U.tr, pre.cv == 1,
            if (r != 0) F.hat else if (force %in% c(1, 3)) matrix(1, TT, 1),
            trends, labels)$fit
    } else if (r == 0) {
        if (force %in% c(1, 3)) {
            alpha.cv <- rep(0, Ntr)
            for (j in 1:Ntr) {
                pre_t <- which(pre.cv[, j] == 1)
                if (length(pre_t) > 0) alpha.cv[j] <- mean(U.tr[pre_t, j])
            }
            fitted.cv <- matrix(alpha.cv, TT, Ntr, byrow = TRUE)
        } else {
            fitted.cv <- matrix(0, TT, Ntr)
        }
    } else {
        fitted.cv <- matrix(0, TT, Ntr)
        for (j in 1:Ntr) {
            pre_t <- which(pre.cv[, j] == 1)
            if (length(pre_t) >= ncol(F.hat)) {
                F.pre <- as.matrix(F.hat[pre_t, , drop = FALSE])
                lam <- try(
                    solve(t(F.pre) %*% F.pre) %*% t(F.pre) %*% U.tr[pre_t, j],
                    silent = TRUE
                )
                if (!"try-error" %in% class(lam)) fitted.cv[, j] <- F.hat %*% lam
            }
        }
    }
    resid_ii <- U.tr[estCV.tr[[ii]]] - fitted.cv[estCV.tr[[ii]]]
    obs_w_ii <- if (!is.null(W.tr)) W.tr[estCV.tr[[ii]]] else NULL
    idx_ii <- NULL
    if (!is.null(T.on)) {
        T.on.tr <- T.on[, tr, drop = FALSE]
        idx_ii <- as.character(T.on.tr[estCV.tr[[ii]]])
        idx_ii[is.na(idx_ii)] <- "Control"
    }
    list(resid = resid_ii, time_idx = idx_ii, obs_w = obs_w_ii)
}


## --------------------------------------------------------------------------
## 3. Rolling-window mask builder
##    Shared helper for cv.method = "rolling" across fect_cv,
##    fect_nevertreated, fect_binary_cv, and fect_mspe.
##
##    Returns a list of length `k`, each element a list with the same
##    shape as cv.sample()'s output:
##        list(cv.id  = integer,   ## flat column-major indices to mask
##             est.id = integer)   ## flat column-major indices to score
##
##    Training floor (issue #167, 2.4.7): every held-out unit keeps at
##    least floor = max(min.T0, 2 * (r.max + 1)) observed periods before
##    its buffer and held-out block, where r.max is the largest rank the
##    cross-validation evaluates (.fect_cv_training_floor()). Before 2.4.7
##    the anchors started right after min.T0 observations, so with the
##    buffer a held-out unit could keep min.T0 - cv.buffer training
##    periods (4 at the defaults): the inner fit then dropped the unit
##    (its held-out cells silently unscored) or fitted its loadings on a
##    handful of points, and the wild fold errors pushed the rule to r = 0.
##    When no unit can meet the floor it is lowered to what the data
##    allow, never below min.T0, with a message (.fect_cv_fit_floor()).
##    The returned list carries the floor used as attr(, "floor").
##
##    Per fold (uses set.seed(seed + fold_id) when `seed` is supplied):
##      1. Sample max(1L, round(cv.prop * n_eligible)) units from the
##         eligible pool. Eligible = controls (all observed times) +
##         treated (observed times strictly before treatment onset).
##         A unit is eligible only if it has at least
##         floor + cv.buffer + cv.nobs observations in its eligible window.
##      2. For each sampled unit, draw a random anchor index a_idx in
##         seq.int(floor + cv.buffer + 1L, n_obs - cv.nobs + 1L). The mask
##         partitions cells into:
##           - holdout: obs_t[a_idx:(a_idx + cv.nobs - 1L)]
##                      -> added to BOTH cv.id (masked) and est.id (scored)
##           - past-side buffer (if cv.buffer > 0):
##             obs_t[max(1, a_idx - cv.buffer):(a_idx - 1L)]
##                      -> added to cv.id only (masked but not scored)
##           - drop-future: obs_t[(a_idx + cv.nobs):n_obs] (if any)
##                      -> added to cv.id only (rolling-window step)
##
##    (t, j) is mapped to vec(II) position via (j - 1L) * TT + t.
##
##    II    : TT x N indicator matrix (II[t, j] = 1 means unit j observed at t)
##    D     : TT x N treatment indicator (used to derive treatment-onset times)
##    r.max : largest rank the cross-validation evaluates; sets the floor
## --------------------------------------------------------------------------
.build_cv_mask_rolling <- function(II, D, k, cv.nobs, cv.buffer, cv.prop,
                                    min.T0, r.max, seed = NULL) {
    II <- as.matrix(II)
    D  <- as.matrix(D)
    if (!all(dim(II) == dim(D))) {
        stop(".build_cv_mask_rolling: II and D must have the same shape.")
    }
    TT <- nrow(II)
    N  <- ncol(II)
    k         <- as.integer(k);         if (k         < 1L) stop("k must be >= 1.")
    cv.nobs   <- as.integer(cv.nobs);   if (cv.nobs   < 1L) stop("cv.nobs must be >= 1.")
    cv.buffer <- as.integer(cv.buffer); if (cv.buffer < 0L) stop("cv.buffer must be >= 0.")
    min.T0    <- as.integer(min.T0);    if (min.T0    < 1L) stop("min.T0 must be >= 1.")
    if (!is.finite(cv.prop) || cv.prop <= 0 || cv.prop > 1) {
        stop(".build_cv_mask_rolling: cv.prop must satisfy 0 < cv.prop <= 1.")
    }
    r.max <- as.integer(r.max)
    if (length(r.max) != 1L || is.na(r.max) || r.max < 0L) {
        stop(".build_cv_mask_rolling: r.max must be a single integer >= 0.")
    }

    ## Per-unit treatment-onset time (NA when never treated).
    onset <- rep(NA_integer_, N)
    for (j in seq_len(N)) {
        treated_t <- which(D[, j] >= 1)
        if (length(treated_t) > 0L) onset[j] <- min(treated_t)
    }

    ## Per-unit eligible time vector:
    ##   - controls: all observed t (II == 1)
    ##   - treated:  observed t strictly before onset
    elig_times <- vector("list", N)
    for (j in seq_len(N)) {
        obs_t <- which(II[, j] == 1L)
        if (!is.na(onset[j])) obs_t <- obs_t[obs_t < onset[j]]
        elig_times[[j]] <- obs_t
    }

    ## Filter to units with enough eligible observations: the training
    ## floor, the buffer and the held-out block.
    elig_lengths <- vapply(elig_times, length, integer(1))
    train_floor <- .fect_cv_fit_floor(
        train_floor = .fect_cv_training_floor(min.T0, r.max), min.T0 = min.T0,
        elig_lengths = elig_lengths, cv.buffer = cv.buffer, cv.nobs = cv.nobs,
        r.max = r.max)
    eligible_units <- which(elig_lengths >= (train_floor + cv.buffer + cv.nobs))
    n_eligible <- length(eligible_units)

    if (n_eligible == 0L) {
        stop(".build_cv_mask_rolling: no eligible units have enough ",
             "observations (need >= floor + cv.buffer + cv.nobs = ",
             train_floor + cv.buffer + cv.nobs, ", with a training floor of ",
             train_floor, "). Lower min.T0, cv.buffer or cv.nobs, or set ",
             "CV = FALSE. (Before 2.4.7 such a panel ran with min.T0 - ",
             "cv.buffer training periods per held-out unit.)")
    }

    n_sample_per_fold <- max(1L, as.integer(round(cv.prop * n_eligible)))

    folds <- vector("list", k)
    for (fold_id in seq_len(k)) {
        if (!is.null(seed)) set.seed(as.integer(seed) + fold_id)

        sampled <- if (n_sample_per_fold >= n_eligible) {
            eligible_units
        } else {
            eligible_units[sort(sample.int(n_eligible, n_sample_per_fold))]
        }

        cv_id_acc  <- integer(0)
        est_id_acc <- integer(0)

        for (j in sampled) {
            obs_t <- elig_times[[j]]
            n_obs <- length(obs_t)
            ## a_idx - 1 - cv.buffer >= floor training periods stay observed
            lo <- train_floor + cv.buffer + 1L; hi <- n_obs - cv.nobs + 1L
            if (hi < lo) next
            valid <- seq.int(lo, hi)
            a_idx <- valid[sample.int(length(valid), 1L)]

            holdout_t <- obs_t[a_idx:(a_idx + cv.nobs - 1L)]
            buf_t <- if (cv.buffer > 0L) {
                bs <- max(1L, a_idx - cv.buffer)
                obs_t[bs:(a_idx - 1L)]
            } else integer(0)
            ## Future tail: every observed (II == 1) cell of this unit after
            ## the hold-out block. Under staggered adoption this equals the
            ## remaining pre-onset cells; with treatment reversals it also
            ## removes untreated cells observed after the unit switched
            ## treatment off, so the training window never sees the future.
            last_hold <- holdout_t[length(holdout_t)]
            all_obs_t <- which(II[, j] == 1L)
            drop_t <- all_obs_t[all_obs_t > last_hold]

            base <- (j - 1L) * TT
            holdout_idx <- base + as.integer(holdout_t)
            buf_idx     <- if (length(buf_t)  > 0L) base + as.integer(buf_t)  else integer(0)
            drop_idx    <- if (length(drop_t) > 0L) base + as.integer(drop_t) else integer(0)

            cv_id_acc  <- c(cv_id_acc, holdout_idx, buf_idx, drop_idx)
            est_id_acc <- c(est_id_acc, holdout_idx)
        }

        folds[[fold_id]] <- list(
            cv.id  = sort(unique(cv_id_acc)),
            est.id = sort(unique(est_id_acc))
        )
    }

    attr(folds, "floor") <- train_floor
    attr(folds, "r.max") <- r.max
    attr(folds, "n.eligible") <- n_eligible
    ## Record the pool the folds were drawn from, so callers can report it
    ## without re-deriving the eligibility rule (fect_binary_cv's
    ## cv.eligible.units).
    attr(folds, "eligible.units") <- eligible_units
    folds
}


## --------------------------------------------------------------------------
## 4. Training floor for the rolling masks (issue #167)
##    Shared by .build_cv_mask_rolling() and r.cv.rolling().
## --------------------------------------------------------------------------

## The floor: max(min.T0, 2 * (r.max + 1)) observed periods before the
## buffer and the held-out block. A unit's r loadings are fitted on its
## training periods alone, so judging a rank r needs a few more than r + 1
## of them; two per parameter is the rule used here (8 for r.max = 3, 12
## for fect()'s default r = c(0, 5)). min.T0 keeps its meaning for the fit
## itself and is the floor's lower bound.
.fect_cv_training_floor <- function(min.T0, r.max) {
    min.T0 <- as.integer(min.T0)
    r.max  <- as.integer(r.max)
    if (length(r.max) != 1L || is.na(r.max) || r.max < 0L) r.max <- 0L
    max(min.T0, 2L * (r.max + 1L))
}

## The floor the data allow. When at least one unit has floor + cv.buffer +
## cv.nobs eligible periods the floor stands. Otherwise it is lowered to
## the most any unit can give (its eligible periods minus the buffer and
## the block), never below min.T0, and a message names the floor used and
## the largest rank it can judge (floor / 2 - 1). If even min.T0 cannot be
## met the floor is returned as min.T0 and the caller stops with its "no
## eligible units" error. Returns the floor as an integer.
.fect_cv_fit_floor <- function(train_floor, min.T0, elig_lengths, cv.buffer, cv.nobs,
                               r.max, what = "rolling CV") {
    train_floor  <- as.integer(train_floor)
    min.T0 <- as.integer(min.T0)
    need   <- train_floor + cv.buffer + cv.nobs
    if (length(elig_lengths) == 0L) return(min.T0)
    if (any(elig_lengths >= need)) return(train_floor)
    capacity <- as.integer(max(elig_lengths)) - as.integer(cv.buffer) - as.integer(cv.nobs)
    if (capacity < min.T0) return(min.T0)
    message(sprintf(paste0(
        "%s: no unit has the %d observed pre-treatment periods that the ",
        "training floor of %d (for r up to %d) needs; using a floor of %d ",
        "periods, which can judge ranks up to about %d."),
        what, need, train_floor, r.max, capacity, max(capacity %/% 2L - 1L, 0L)))
    capacity
}


## The held-out cells `est` whose prediction the outcomes left in the fold determine.
## `held` are all cells the fold leaves out. A period effect or a group's effect
## without another outcome, or without one that is connected to the unit, stays at
## its starting value, so the error there says nothing about the model. The terms of
## a cfe model (extra fixed effects, `Z` by blocks of periods, `Q` by groups of
## units) are looked at together: two sets of groups can each be determined given
## the other, and not both.
.fect_cv_known <- function(est, held, II, force = 3, extra = NULL,
                           X.Z = NULL, X.gamma = NULL, Zgamma.id = NULL,
                           X.Q = NULL, X.kappa = NULL, kappaQ.id = NULL) {
    TT <- nrow(II)
    N  <- ncol(II)
    left <- II
    left[held] <- 0
    known <- .fect_all_identified(.fect_levels(II, left, 0 * II, FALSE, TRUE), TRUE,
                                  .fect_own_cells(left, 0 * II))
    number <- function(v) match(v, unique(v), incomparables = NA)
    unit <- force %in% c(1, 3)
    period <- force %in% c(2, 3)
    ## `x`, a matrix with a column for each coefficient of a level; `constant`: the
    ## model has a constant within each level, so the means of `x` do not matter. An
    ## orthonormal basis, since a trend in calendar years and its square, or a
    ## regressor with a large mean, cannot be told apart as they are.
    level <- value <- list()
    add <- function(v, x, constant = FALSE) {
        x <- as.matrix(x)
        x[is.na(x)] <- 0
        size <- sqrt(colSums(x^2))
        if (constant) x <- sweep(x, 2, colMeans(x))
        left.over <- sqrt(colSums(x^2))
        x <- sweep(x, 2, left.over, "/")[, left.over > 1e-13 * size, drop = FALSE]
        if (ncol(x) == 0) return(invisible())
        x <- qr(x, tol = 1e-9)
        x <- qr.Q(x)[, seq_len(x$rank), drop = FALSE]
        v <- number(v)
        same <- which(vapply(level, identical, logical(1), v))
        if (length(same) > 0) {
            value[[same[1]]] <<- cbind(value[[same[1]]], x)
        } else {
            level <<- c(level, list(v))
            value <<- c(value, list(x))
        }
    }
    one <- rep(1, TT * N)
    for (k in seq_len(if (length(dim(extra)) == 3L) dim(extra)[3] else 0L)) {
        add(c(extra[, , k]), one)
    }
    slices <- function(x, of) matrix(x[, , of], TT * N, length(of))
    for (k in seq_along(Zgamma.id)) {
        add(c(X.gamma[, , k]), slices(X.Z, Zgamma.id[[k]]), constant = period)
    }
    for (k in seq_along(kappaQ.id)) {
        add(c(X.kappa[, , k]), slices(X.Q, kappaQ.id[[k]]), constant = unit)
    }
    if (length(level) > 0) {
        if (unit) add(c(col(II)), one)
        if (period) add(c(row(II)), one)
        known <- known & determined_cells(c(left == 1), level, value)
    }
    est[known[est]]
}
