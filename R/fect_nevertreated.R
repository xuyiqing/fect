fect_nevertreated <- function(Y, # Outcome variable, (T*N) matrix
                        X, # Explanatory variables:  (T*N*p) array
                        D, #  Indicator for treated unit (tr==1)
                        W,
                        I,
                        II,
                        cm = FALSE,
                        II.cm = NULL,
                        T.on,
                        T.off = NULL,
                        T.on.carry = NULL,
                        T.on.balance = NULL,
                        balance.period = NULL,
                        CV = TRUE,
                        criterion = "mspe",
                        cv.method = "rolling",
                        k = 20,
                        cv.prop = 0.1,
                        cv.nobs = 3,
                        cv.donut = 1,
                        cv.buffer = 1,
                        min.T0 = 5,
                        r = 0, # r.end when CV==TRUE
                        r.end = 3,
                        binary = FALSE,
                        QR = FALSE,
                        force,
                        hasRevs = 1,
                        tol, # tolerance level
                        max.iteration = 1000,
                        boot = FALSE, # bootstrapped sample
                        placeboTest = 0,
                        placebo.period = NULL,
                        carryoverTest = 0,
                        carryover.period = NULL,
                        norm.para = NULL,
                        calendar.enp.seq = NULL,
                        time.on.seq = NULL,
                        time.off.seq = NULL,
                        time.on.balance.seq = NULL,
                        time.on.seq.W = NULL,
                        time.off.seq.W = NULL,
                        group.level = NULL,
                        group = NULL,
                        time.on.seq.group = NULL,
                        time.off.seq.group = NULL,
                        ## CFE-specific parameters (new)
                        method = "ife",           ## "ife" (existing) or "cfe" (new)
                        X.extra.FE = NULL,        ## TT x N x n_extra array
                        X.Z = NULL,               ## TT x N x n_z array
                        X.Q = NULL,               ## TT x N x n_q array
                        X.gamma = NULL,           ## TT x N x n_gamma array
                        X.kappa = NULL,           ## TT x N x n_kappa array
                        Zgamma.id = NULL,         ## list mapping gamma groups to Z columns
                        kappaQ.id = NULL,         ## list mapping kappa groups to Q columns
                        parallel = TRUE,
                        cores = NULL,
                        do_parallel_cv = NULL,  ## pre-computed flag from default.R; NULL means derive from parallel
                        loading.bound = "none",
                        gamma.loading = NULL,
                        gamma.loading.grid = NULL,
                        proportion = 0, ## event times with few treated units have no weight in CV
                        cv.rule = "min",
                        W.in.fit = TRUE,
                        fit.init = NULL ## warm-start aux surface (T x N_boot); v2.4.3+
                        ) {
    ## -------------------------------##
    ## Parsing data
    ## -------------------------------##
    cv.rule <- .fect_validate_cv_rule(cv.rule)
    carryover.pos <- placebo.pos <- na.pos <- NULL
    res.sd1 <- res.sd2 <- NULL
    wgt.implied <- NULL ## implied control weights (Nco x Ntr), set when r.cv > 0
    ## unit id and time
    TT <- dim(Y)[1]
    N <- dim(Y)[2]
    id <- 1:N
    time <- 1:TT
    if (is.null(X) == FALSE) {
        p <- dim(X)[3]
    } else {
        p <- 0
        X <- array(0, dim = c(1, 1, 0))
    }

    ## replicate data
    YY <- Y
    YY[which(II == 0)] <- 0 ## reset to 0

    ## once treated, always treated
    ## careful unbalanced case: calculate treated units
    ## treat reversals as always treated: this D splits the units and picks the
    ## cells the model is fitted on. The averages below use D.obs, the
    ## treatment itself.
    D.obs <- D
    D <- apply(D, 2, function(vec) {
        cumsum(vec)
    })
    D <- ifelse(D > 0, 1, 0)
    D.sum <- colSums(D)
    tr <- which(D.sum >= 1)
    Ntr <- length(tr)
    co <- which(D.sum == 0)
    Nco <- length(co)
    r <- min(r, TT, Nco)

    ## Slice warm-start aux surface to control units (the only units fed
    ## to complex_fe_ub / inter_fe_ub here). NULL preserves cold-start.
    fit.init.co <- NULL
    if (!is.null(fit.init)) {
        if (is.matrix(fit.init) && nrow(fit.init) == TT && ncol(fit.init) >= max(co)) {
            fit.init.co <- fit.init[, co, drop = FALSE]
        }
    }

    I.tr <- as.matrix(I[, tr]) ## maybe only 1 treated unit
    I.co <- I[, co, drop = FALSE]
    II.tr <- as.matrix(II[, tr])
    II.co <- II[, co, drop = FALSE]
    Y.tr <- as.matrix(Y[, tr])
    Y.co <- as.matrix(Y[, co])
    YY.tr <- as.matrix(YY[, tr])
    YY.co <- as.matrix(YY[, co])
    Ntr <- length(tr)
    Nco <- length(co)
    if (p == 0) {
        X.tr <- array(0, dim = c(TT, Ntr, 0))
        X.co <- array(0, dim = c(TT, Nco, 0))
    } else {
        X.tr <- array(NA, dim = c(TT, Ntr, p))
        X.co <- array(NA, dim = c(TT, Nco, p))
        for (j in 1:p) {
            X.tr[, , j] <- X[, tr, j]
            X.co[, , j] <- X[, co, j]
        }
    }

    ## ---- CFE array subsetting (co/tr split) ----
    if (method == "cfe") {
        ## helper to split a TT x N x k array into co/tr slices
        .split_array <- function(arr, co_idx, tr_idx, TT, Nco, Ntr) {
            if (!is.null(arr) && length(dim(arr)) == 3 && dim(arr)[3] > 0) {
                list(co = arr[, co_idx, , drop = FALSE],
                     tr = arr[, tr_idx, , drop = FALSE])
            } else {
                list(co = array(0, dim = c(TT, Nco, 0)),
                     tr = array(0, dim = c(TT, Ntr, 0)))
            }
        }
        efe.split  <- .split_array(X.extra.FE, co, tr, TT, Nco, Ntr)
        X.extra.FE.co <- efe.split$co;  X.extra.FE.tr <- efe.split$tr
        xz.split   <- .split_array(X.Z, co, tr, TT, Nco, Ntr)
        X.Z.co <- xz.split$co;  X.Z.tr <- xz.split$tr
        xq.split   <- .split_array(X.Q, co, tr, TT, Nco, Ntr)
        X.Q.co <- xq.split$co;  X.Q.tr <- xq.split$tr
        xg.split   <- .split_array(X.gamma, co, tr, TT, Nco, Ntr)
        X.gamma.co <- xg.split$co;  X.gamma.tr <- xg.split$tr
        xk.split   <- .split_array(X.kappa, co, tr, TT, Nco, Ntr)
        X.kappa.co <- xk.split$co;  X.kappa.tr <- xk.split$tr

        ## ---- Extra FE Type A/B classification ----
        n_extra <- dim(X.extra.FE.co)[3]
        fe_type <- character(0)
        typeA_idx <- integer(0)
        typeB_idx <- integer(0)

        if (n_extra > 0) {
            fe_type <- character(n_extra)
            ## (not `k`: that is the number of folds. Before 2.5.4 this loop used it,
            ## so cross-validation had as many folds as there are sets of groups.)
            for (s in seq_len(n_extra)) {
                ## the labels of the cells with an outcome (NA at absent
                ## cells; a unit may change groups) (#171)
                co_levels <- unique(stats::na.omit(X.extra.FE.co[, , s][II.co == 1]))
                tr_levels <- unique(stats::na.omit(X.extra.FE.tr[, , s][I.tr == 1]))
                overlap <- intersect(co_levels, tr_levels)
                if (length(overlap) == 0) {
                    fe_type[s] <- "A"
                } else {
                    fe_type[s] <- "B"
                    missing <- setdiff(tr_levels, co_levels)
                    if (length(missing) > 0) {
                        stop(paste0("Extra fixed effect dimension ", s,
                             " has levels in treated units not found in controls: ",
                             paste(missing, collapse = ", "),
                             ". Cannot estimate from controls."))
                    }
                }
            }
            typeA_idx <- which(fe_type == "A")
            typeB_idx <- which(fe_type == "B")
        }

        ## The sets of groups in the fit of the control units: all of them, except
        ## a Type-A set that their unit or period effects take up. Before 2.5.4
        ## every Type-A set was left out, so that fit was not least squares when a
        ## control unit changes groups, or without unit effects.
        taken_up <- vapply(typeA_idx, function(k) {
            v <- matrix(X.extra.FE.co[, , k], TT, Nco)
            v[II.co != 1] <- NA
            one <- function(margin) all(apply(v, margin, function(z) length(unique(z[!is.na(z)])) < 2))
            (force %in% c(1, 3) && one(2)) || (force %in% c(2, 3) && one(1))
        }, logical(1))
        co_sets <- sort(c(typeB_idx, typeA_idx[!taken_up]))
        X.extra.FE.co.fit <- X.extra.FE.co[, , co_sets, drop = FALSE]

        ## Terms of the treated units that the control units say nothing about:
        ## loadings on Q by kappa group and the Type-A extra effects. They are
        ## estimated with the unit effects and factor loadings, on the treated
        ## units' own untreated outcomes (.fect_treated_fit()).
        own.trends <- lapply(seq_along(kappaQ.id), function(k) list(
            group = X.kappa.tr[1, , k],
            Q = matrix(X.Q.tr[, 1, kappaQ.id[[k]]], TT)))
        own.labels <- lapply(typeA_idx, function(k) matrix(X.extra.FE.tr[, , k], TT, Ntr))
        own.terms <- length(own.trends) + length(own.labels) > 0
    }

    if (is.null(W) || !W.in.fit) {
        W.use <- as.matrix(0)
    } else {
        W.use <- as.matrix(W[, co, drop = FALSE])
        W.use[which(II.co == 0)] <- 0
    }
    ## Weights for the cross-validation fold fits and their scores: only
    ## weights that enter the model fit. Aggregation-only weights (W.agg,
    ## W.in.fit = FALSE) enter neither. Before 2.4.7 CV weighted by any W,
    ## and fect_cv() did not pass W.in.fit, so W.agg became a fit weight.
    W.cvfit <- if (isTRUE(W.in.fit)) W else NULL

    ## ---- cv.method validation ---- ##
    cv.method <- .fect_normalize_cv_method(
        cv.method,
        allowed = c("rolling", "block", "all_units", "treated_units", "loo")
    )
    if (isTRUE(CV == TRUE)) .fect_check_cv_donut(cv.donut, cv.nobs, cv.method)

    ## ---- W for treated units (scoring) ---- ##
    if (!is.null(W.cvfit)) {
        W.tr <- as.matrix(W[, tr, drop = FALSE])
    } else {
        W.tr <- NULL
    }

    if (!0 %in% I.tr) {
        ## a (TT*Ntr) matrix, time dimension: before treatment
        pre <- as.matrix(D[, tr] == 0 & II[, tr] == 1)
    } else {
        pre <- as.matrix(D[, tr] == 0 & I[, tr] == 1 & II[, tr] == 1)
    }

    T0 <- apply(pre, 2, sum)
    T0.min <- min(T0)
    ## A unit without pre-treatment periods has no effects whatever the rank, so
    ## it does not limit the ranks that cross-validation tries.
    T0.min.cv <- if (any(T0 > 0)) min(T0[T0 > 0]) else 0
    pre.v <- as.vector(pre) ## vectorized "pre-treatment" indicator
    ## vectorized pre-treatment grouping variable for the treated. The levels keep
    ## a unit without pre-treatment periods in the lists below: they are read by
    ## position, and a shorter list gave the units after it another unit's effect.
    id.tr.pre.v <- factor(rep(id, each = TT)[which(pre.v == 1)], levels = seq_len(Ntr))
    time.pre <- split(rep(time, Ntr)[which(pre.v == 1)], id.tr.pre.v) ## a list of pre-treatment periods
    sameT0 <- length(unique(T0)) == 1
    ## Rows 1:T0 hold a treated unit's pre-treatment periods only when they come
    ## first and in one block. A period held out in the middle (loo = TRUE, a
    ## placebo window that does not end at period 0) breaks this, as does a
    ## missing observation; such fits take the paths that read each unit's own
    ## periods (time.pre). Before 2.5.2 only missing observations did, so held-out
    ## periods went back into the loadings and outcomes met the wrong periods' factors.
    ## A unit without any pre-treatment period needs these paths, too: its fixed
    ## effect and loadings cannot be estimated, so its effects are missing.
    pre.block <- (!0 %in% I.tr) && T0.min > 0 && all(vapply(seq_len(Ntr), function(i)
        all(which(pre[, i]) == seq_len(T0[i])), logical(1)))

    ## ---- count.T.cv construction ---- ##
    count.T.cv <- NULL
    if (!is.null(T.on)) {
        t.on.full <- c(T.on)
        count.T.cv <- table(t.on.full)
        count.T.cv <- count.T.cv[which(as.numeric(names(count.T.cv)) <= 0)]
        if (length(count.T.cv) > 0) {
            ## event times with few treated units do not count (see `proportion`)
            few <- which(count.T.cv <= max(count.T.cv) * proportion)
            count.T.cv <- count.T.cv / mean(count.T.cv)
            nm <- names(count.T.cv)
            count.T.cv <- c(count.T.cv, median(count.T.cv))
            names(count.T.cv) <- c(nm, "Control")
            count.T.cv[few] <- 0
        }
    }

    ## ====================================================================
    ## Solver dispatch wrapper
    ## ====================================================================
    ## Dispatches to inter_fe (balanced, no fit weights) / inter_fe_ub
    ## (unbalanced, or weighted) for IFE, or complex_fe_ub for CFE.
    ## Eliminates balanced/unbalanced branching at each call site.

    ## TRUE when fit weights are present and differ across the observed
    ## cells. inter_fe() has no weight argument, so such a fit has to go
    ## through inter_fe_ub() even when no control cell is missing. Before
    ## 2.5.2 it went to inter_fe() and the weights were dropped without a
    ## message (#207). Equal weights give the unweighted fit, so they keep
    ## the inter_fe() shortcut. interFE() dispatches the same way.
    .w_varies <- function(W_in, I_obs) {
        if (length(W_in) <= 1) return(FALSE) ## 1 x 1 placeholder: no fit weights
        w <- W_in[I_obs == 1]
        length(w) > 1 && max(w) > min(w)
    }

    .estimate_co <- function(Y, Y0, X, I_obs, W_in, beta0_in, r, force,
                             tol, max.iteration, use_cfe = FALSE,
                             center = TRUE, fit_init = NULL) {
        ## an IFE fit on a balanced panel still iterates (EM) when weighted
        ife_weighted <- !use_cfe && .w_varies(W_in, I_obs)
        ## Center Y to improve convergence conditioning:
        ## removes grand mean from fit so tol applies to variation, not level.
        mu_init <- 0
        if (center && (0 %in% I_obs || ife_weighted)) {
            ## Only center where the EM iterates: unbalanced panels, and
            ## weighted IFE fits on balanced ones
            mu_init <- sum(Y * I_obs) / sum(I_obs)
            Y  <- Y - mu_init * I_obs   ## observed positions centered, zeros stay
            Y0 <- Y0 - mu_init          ## initial fit centered
            ## Centering the warm-start surface keeps it on the same scale
            ## as the centered Y; otherwise the EM would unwind centering on
            ## the very first iteration. Only apply when fit_init is non-null.
            if (!is.null(fit_init)) fit_init <- fit_init - mu_init
        }

        if (use_cfe) {
            out <- complex_fe_ub(Y, Y0, X,
                X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
                Zgamma.id, kappaQ.id,
                I_obs, W_in, beta0_in, r, force = force, tol, max.iteration,
                fit_init = fit_init)
        } else if (!0 %in% I_obs && !ife_weighted) {
            ## Balanced inter_fe does not yet expose fit_init (would require
            ## a separate C++ extension). Cold-start here is the safe default.
            out <- inter_fe(Y, X, r, force = force, beta0_in = beta0_in, tol, max.iteration)
        } else {
            out <- inter_fe_ub(Y, Y0, X, I_obs, W_in, beta0_in, r,
                        force = force, tol, max.iteration,
                        fit_init = fit_init)
        }

        ## Undo centering
        if (mu_init != 0) {
            out$mu  <- out$mu + mu_init
            out$fit <- out$fit + mu_init
        }
        out
    }

  if (method == "ife") {
    ## ====================================================================
    ## IFE PATH
    ## ====================================================================

    beta0 <- matrix(0, p, 1)
    # initial fit using Y.co: the starting value of inter_fe_ub(), needed
    # when a control cell is missing or the fit is weighted (#207)
    if (0 %in% I.co || .w_varies(W.use, I.co)) {
        data.ini <- matrix(NA, Nco * TT, (p + 3))
        data.ini[, 1] <- c(Y.co)
        data.ini[, 2] <- rep(1:Nco, each = TT)
        data.ini[, 3] <- rep(1:TT, Nco)
        if (p > 0) {
            for (i in 1:p) {
                data.ini[, (3 + i)] <- c(X.co[, , i])
            }
        }
        ## observed Y0 indicator:
        initialOut <- Y0.co <- beta0 <- FE0 <- xi0 <- factor0 <- NULL
        oci <- which(c(II.co) == 1)
        if (is.null(W) || !W.in.fit) {
            initialOut <- initialFit(data = data.ini, force = force, oci = oci)
        } else {
            initialOut <- initialFit(data = data.ini, force = force, w = c(W.use), oci = oci)
        }
        Y0.co <- initialOut$Y0
        beta0 <- initialOut$beta0
        if (p > 0 && sum(is.na(beta0)) > 0) {
            beta0[which(is.na(beta0))] <- 0
        }
    }


    validX <- 1 ## no multi-colinearity

    ## cross-validation only for gsynth
    if (CV == TRUE) {
        ## Two-tier tolerance: CV uses looser tol for r-selection speed,
        ## final estimation (after CV) uses the user's tol for precision.
        cv_tol <- max(tol, 1e-3)

        ## starting r
        if ((r > (T0.min.cv - 1) & force %in% c(0, 2)) | (r > (T0.min.cv - 2) & force %in% c(1, 3))) {
            message("r is too big compared with T0; reset to 0.")
            r <- 0
        }

        ## store all MSPE
        if (force %in% c(0, 2)) {
            r.max <- max(min((T0.min.cv - 1), r.end), 0)
        } else {
            r.max <- max(min((T0.min.cv - 2), r.end), 0)
        }
        ## The factors come from the never-treated units alone, so at most
        ## Nco - 1 of them can be estimated (fect's rule for a fixed r: at
        ## least r + 1 never-treated units). Before 2.4.7 a larger r reached
        ## panel_factor() and crashed ("Mat::head_cols(): size out of bounds")
        ## or fit an r that is not identified.
        r.max.co <- .fect_nt_r_max(Nco)
        r.capped.co <- r.max > r.max.co
        if (r.capped.co) {
            r <- min(r, r.max.co)
            .fect_nt_cap_message(Nco, r, r.max.co)
            r.max <- r.max.co
        }

        if (r.max == 0) {
            r.cv <- 0
            message(.fect_nt_no_cv_message(r.end, Nco, r.capped.co))
            est.co.best <- .estimate_co(YY.co, Y0.co, X.co, I.co, W.use, beta0, 0, force, cv_tol, max.iteration,
                                        fit_init = fit.init.co)
        } else {
            r.old <- r ## save the minimal number of factors
            r.cv <- r.old ## until a row scores (#175)

            message("Cross-validating ...", "\r")
            score_names <- c("MSPE", "WMSPE", "GMSPE", "WGMSPE",
                             "MAD", "Moment", "GMoment", "RMSE", "Bias")
            CV.out <- matrix(NA, (r.max - r.old + 1), 4 + length(score_names))
            colnames(CV.out) <- c("r", "sigma2", "IC", "PC", score_names)
            CV.out[, "r"] <- c(r.old:r.max)
            ## unscored rows hold NA (before 2.4.7 the sentinel 1e10, #175)
            CV.out[, score_names] <- NA_real_
            CV.out[, "PC"] <- NA_real_
            r.pc <- est.co.pc.best <- NULL

            ## Per-fold SE matrix parallel to CV.out (added v2.3.0). Populated
            ## below in both parallel and serial CV branches; consumed at the
            ## end of the IFE CV block to apply `cv.rule` (default "min").
            CV.out.se <- matrix(NA_real_, nrow(CV.out), ncol(CV.out))
            colnames(CV.out.se) <- colnames(CV.out)
            CV.out.se[, "r"] <- CV.out[, "r"]

            crit_col <- switch(criterion,
                mspe = "MSPE", wmspe = "WMSPE", gmspe = "GMSPE", wgmspe = "WGMSPE",
                mad = "MAD", moment = "Moment", gmoment = "GMoment", "MSPE")

            ## ---- cv.sample pre-computation (IFE) ---- ##
            if (cv.method != "loo" && r.max > 0) {
                if (cv.method %in% c("all_units", "rolling")) {
                    rm.count.co <- floor(sum(II.co) * cv.prop)
                    if (rm.count.co == 0 && cv.method == "all_units") {
                        message("cv.prop too small for control panel; falling back to LOO.")
                        cv.method <- "loo"
                    } else {
                        D.co.fake <- matrix(0, TT, Nco)
                        oci.co <- which(c(II.co) == 1)
                        ## Ensure data.ini exists (balanced IFE case skips its creation)
                        if (!exists("data.ini", inherits = FALSE) || is.null(data.ini)) {
                            data.ini <- matrix(NA, Nco * TT, (p + 3))
                            data.ini[, 1] <- c(Y.co)
                            data.ini[, 2] <- rep(1:Nco, each = TT)
                            data.ini[, 3] <- rep(1:TT, Nco)
                            if (p > 0) {
                                for (i.tmp in 1:p) {
                                    data.ini[, (3 + i.tmp)] <- c(X.co[, , i.tmp])
                                }
                            }
                        }
                        rmCV <- list()
                        ociCV <- list()
                        estCV <- list()
                        Y0CV.co <- array(NA, dim = c(TT, Nco, k))
                        if (p > 0) {
                            beta0CV.co <- array(NA, dim = c(p, 1, k))
                        } else {
                            beta0CV.co <- array(0, dim = c(1, 0, k))
                        }
                        flag.cv <- 0

                        ## ---- rolling-window pre-computation ---- ##
                        ## When rolling, masks come from .build_cv_mask_rolling
                        ## (per-fold sampling of cv.prop of eligible control
                        ## units; per-unit random anchor + cv.nobs scored
                        ## holdout + cv.buffer past-side buffer + drop-future
                        ## as the rolling-window step). Skip the con1/con2
                        ## block-CV feasibility checks --- rolling preserves
                        ## per-time donor coverage by construction via
                        ## per-fold unit sampling.
                        rolling_folds <- NULL
                        if (cv.method == "rolling") {
                            ## r.max: the largest rank this CV evaluates
                            ## (max(r), capped by the panel), which sets
                            ## the training floor (#167).
                            rolling_folds <- .build_cv_mask_rolling(
                                II = II.co, D = D.co.fake, k = k,
                                cv.nobs = cv.nobs, cv.buffer = cv.buffer,
                                cv.prop = cv.prop, min.T0 = min.T0,
                                r.max = r.max, seed = NULL
                            )
                        }

                        for (i.cv in 1:k) {
                            if (cv.method == "rolling") {
                                cv.n <- 0
                                cv.id  <- rolling_folds[[i.cv]]$cv.id
                                est.id <- rolling_folds[[i.cv]]$est.id
                            } else {
                                cv.n <- 0
                                repeat {
                                    cv.n <- cv.n + 1
                                    get.cv <- cv.sample(II.co, D.co.fake,
                                        count = rm.count.co,
                                        cv.count = cv.nobs,
                                        cv.treat = FALSE,
                                        cv.donut = cv.donut)
                                    cv.id <- get.cv$cv.id
                                    II.co.cv <- II.co
                                    II.co.cv[cv.id] <- 0
                                    II.co.cv.valid <- II.co
                                    II.co.cv.valid[cv.id] <- -1
                                    con1 <- sum(apply(II.co.cv, 1, sum) >= 1) == TT
                                    con2 <- sum(apply(II.co.cv, 2, sum) >= min.T0) == Nco
                                    if (con1 && con2) break
                                    if (cv.n >= 200) {
                                        flag.cv <- 1
                                        keep.1 <- which(apply(II.co.cv, 1, sum) < 1)
                                        keep.2 <- which(apply(II.co.cv, 2, sum) < min.T0)
                                        II.co.cv[keep.1, ] <- II.co[keep.1, ]
                                        II.co.cv[, keep.2] <- II.co[, keep.2]
                                        II.co.cv.valid[keep.1, ] <- II.co[keep.1, ]
                                        II.co.cv.valid[, keep.2] <- II.co[, keep.2]
                                        cv.id <- which(II.co.cv.valid != II.co)
                                        break
                                    }
                                }
                            }
                            rmCV[[i.cv]] <- cv.id
                            ociCV[[i.cv]] <- setdiff(oci.co, cv.id)
                            if (cv.method == "rolling") {
                                estCV[[i.cv]] <- est.id
                            } else if (cv.n < 200) {
                                estCV[[i.cv]] <- get.cv$est.id
                            } else {
                                cv.diff <- setdiff(get.cv$cv.id, cv.id)
                                estCV[[i.cv]] <- setdiff(get.cv$est.id, cv.diff)
                            }
                            estCV[[i.cv]] <- .fect_cv_known(estCV[[i.cv]], cv.id, II.co)
                            if (is.null(W) || !W.in.fit) {
                                initialOutCv <- initialFit(data = data.ini, force = force, oci = ociCV[[i.cv]])
                            } else {
                                initialOutCv <- initialFit(data = data.ini, force = force, w = c(W.use), oci = ociCV[[i.cv]])
                            }
                            Y0CV.co[, , i.cv] <- initialOutCv$Y0
                            if (p > 0) {
                                beta0cv <- initialOutCv$beta0
                                if (sum(is.na(beta0cv)) > 0) {
                                    beta0cv[which(is.na(beta0cv))] <- 0
                                }
                                beta0CV.co[, , i.cv] <- beta0cv
                            }
                        }
                        if (flag.cv == 1) {
                            message("Some control units have too few observations. Removed automatically in CV.\n")
                        }
                    }
                } else if (cv.method == "treated_units") {
                    rm.count.tr <- floor(sum(pre) * cv.prop)
                    if (rm.count.tr == 0) {
                        message("cv.prop too small for treated pre-treatment panel; falling back to LOO.")
                        cv.method <- "loo"
                    } else {
                        D.tr.fake <- matrix(0, TT, Ntr)
                        rmCV.tr <- list()
                        estCV.tr <- list()
                        flag.cv <- 0
                        for (i.cv in 1:k) {
                            cv.n <- 0
                            repeat {
                                cv.n <- cv.n + 1
                                get.cv <- cv.sample(pre, D.tr.fake,
                                    count = rm.count.tr,
                                    cv.count = cv.nobs,
                                    cv.treat = FALSE,
                                    cv.donut = cv.donut)
                                cv.id <- get.cv$cv.id
                                pre.cv <- pre
                                pre.cv[cv.id] <- 0
                                con1 <- TRUE
                                pre.rows <- which(rowSums(pre) > 0)
                                if (length(pre.rows) > 0) {
                                    con1 <- all(rowSums(pre.cv[pre.rows, , drop = FALSE]) >= 1)
                                }
                                con2 <- all(colSums(pre.cv) >= min(min.T0, 2))
                                if (con1 && con2) break
                                if (cv.n >= 200) {
                                    flag.cv <- 1
                                    pre.cv.valid <- pre
                                    pre.cv.valid[cv.id] <- -1
                                    keep.1 <- pre.rows[rowSums(pre.cv[pre.rows, , drop = FALSE]) < 1]
                                    keep.2 <- which(colSums(pre.cv) < min(min.T0, 2))
                                    if (length(keep.1) > 0) {
                                        pre.cv[keep.1, ] <- pre[keep.1, ]
                                        pre.cv.valid[keep.1, ] <- pre[keep.1, ]
                                    }
                                    if (length(keep.2) > 0) {
                                        pre.cv[, keep.2] <- pre[, keep.2]
                                        pre.cv.valid[, keep.2] <- pre[, keep.2]
                                    }
                                    cv.id <- which(pre.cv.valid != pre)
                                    break
                                }
                            }
                            rmCV.tr[[i.cv]] <- cv.id
                            if (cv.n < 200) {
                                estCV.tr[[i.cv]] <- get.cv$est.id
                            } else {
                                cv.diff <- setdiff(get.cv$cv.id, cv.id)
                                estCV.tr[[i.cv]] <- setdiff(get.cv$est.id, cv.diff)
                            }
                        }
                        if (flag.cv == 1) {
                            message("Some treated units have too few pre-treatment observations. Removed automatically in CV.\n")
                        }
                    }
                }
            }

            ## ---- Parallel backend setup (IFE CV) — Phase 3 flat dispatch ---- ##
            ## do_parallel_cv: pre-computed flag from default.R/cv.R (NULL means derive from parallel).
            ## parallel=TRUE (default from fect): auto-enable for all_units
            ##   when control panel is large enough (Nco*TT > .CV_PARALLEL_THRESH$ife)
            ## parallel=FALSE: force sequential (user override)
            ## parallel="cv": force parallel regardless of threshold
            if (is.null(do_parallel_cv)) {
                ## backwards-compat: derive from parallel if not pre-computed
                do_parallel_cv <- isTRUE(parallel) || "cv" %in% as.character(parallel)
            }
            if (!do_parallel_cv) {
                cv_ife_parallel <- FALSE
            } else {
                ## Explicit "cv" override: bypass threshold; auto mode: threshold gates
                use_explicit_cv_ife <- "cv" %in% as.character(parallel) && !isTRUE(parallel)
                ## Centralized threshold gate — replaces bespoke Nco * TT > 20000 check
                ife_threshold_met <- (Nco * TT) > .CV_PARALLEL_THRESH$ife
                cv_ife_parallel <- (cv.method %in% c("all_units", "rolling")) &&
                                   (ife_threshold_met || use_explicit_cv_ife) &&
                                   (k > 1)
            }
            if (cv_ife_parallel) {
                if (is.null(cores)) {
                    cores <- max(1L, min(parallelly::availableCores(omit = 2L), 8L))
                }
                old.future.plan.ife <- future::plan()
                on.exit(future::plan(old.future.plan.ife), add = TRUE, after = FALSE)
                future::plan(future::cluster, workers = .fect_make_future_cluster(cores))
                ## doFuture::registerDoFuture() removed — not needed for future_lapply dispatch
                avail <- parallelly::availableCores()
                msg_line <- sprintf("Parallel CV: using %d of %d available cores.", cores, avail)
                pad <- strrep(" ", max(0, 56 - nchar(msg_line)))
                message("\n",
                    " +----------------------------------------------------------+\n",
                    " | ", msg_line, pad, " |\n",
                    " |                                                          |\n",
                    " | To change: set cores = <n> in fect().                    |\n",
                    " | Default: min(available - 2, 8).                          |\n",
                    " +----------------------------------------------------------+\n")
            }

            ## ---- Task list construction (IFE flat r×k dispatch) ---- ##
            if (cv_ife_parallel) {
                r_seq_ife <- CV.out[, "r"]
                tasks_ife <- vector("list", length(r_seq_ife) * k)
                idx <- 1L
                for (ri in seq_along(r_seq_ife)) {
                    for (ii in 1:k) {
                        tasks_ife[[idx]] <- list(r = r_seq_ife[ri], ii = ii, ri = ri)
                        idx <- idx + 1L
                    }
                }
                ## Capture helper in closure for worker serialization
                .score_fn_ife_all <- .fect_cv_score_one_ife_nt_all
            }

            if (cv_ife_parallel) {
            ## ---- PARALLEL BRANCH: flat r×k future_lapply dispatch (IFE all_units) ---- ##

                ## Step 1: dispatch all (r, fold) scoring tasks
                fold_scores_ife <- future.apply::future_lapply(
                    tasks_ife,
                    FUN = function(task) {
                        .score_fn_ife_all(
                            ii            = task$ii,
                            YY.co         = YY.co,
                            Y0CV.co       = Y0CV.co,
                            X.co          = X.co,
                            II.co         = II.co,
                            W.use         = W.use,
                            W             = W.cvfit,
                            beta0CV.co    = beta0CV.co,
                            rmCV          = rmCV,
                            estCV         = estCV,
                            r             = task$r,
                            force         = force,
                            cv_tol        = cv_tol,
                            max.iteration = max.iteration
                        )
                    },
                    future.seed     = TRUE,
                    future.packages = "fect"
                )

                ## Step 2: sequential master walk — apply 1% rule in rank order
                n_r_ife <- length(r_seq_ife)
                for (i in seq_len(n_r_ife)) {
                    r <- unname(r_seq_ife[i])
                    ## Full-data fit (sequential in master) — needed for sigma2/IC/PC
                    est.co <- .estimate_co(YY.co, Y0.co, X.co, I.co, W.use, beta0, r, force, cv_tol, max.iteration)

                    if (p > 0) {
                        na.pos <- is.nan(est.co$beta)
                        beta <- est.co$beta
                        beta[is.nan(est.co$beta)] <- 0
                    }
                    if (is.null(norm.para)) {
                        sigma2 <- est.co$sigma2; IC <- est.co$IC; PC <- est.co$PC
                    } else {
                        sigma2 <- est.co$sigma2 * (norm.para[1]^2)
                        IC <- est.co$IC - log(est.co$sigma2) + log(sigma2)
                        PC <- est.co$PC * (norm.para[1]^2)
                    }

                    ## Aggregate fold scores for this rank
                    task_idx <- which(vapply(tasks_ife, function(t) t$ri == i, logical(1)))
                    all_resid    <- unlist(lapply(fold_scores_ife[task_idx], `[[`, "resid"))
                    all_time_idx <- unlist(lapply(fold_scores_ife[task_idx], `[[`, "time_idx"))
                    all_obs_w    <- if (!is.null(W.cvfit)) unlist(lapply(fold_scores_ife[task_idx], `[[`, "obs_w")) else c()

                    if (length(all_resid) == 0) {
                        scores <- c(MSPE = Inf, WMSPE = Inf, GMSPE = Inf, WGMSPE = Inf,
                                    MAD = Inf, Moment = Inf, GMoment = Inf, RMSE = Inf, Bias = Inf)
                        se_v <- setNames(rep(NA_real_, length(scores)), names(scores))
                    } else {
                        agg <- .fect_cv_aggregate_folds(
                            fold_list  = fold_scores_ife[task_idx],
                            count.T.cv = count.T.cv,
                            use_weight = as.integer(!is.null(W.cvfit)),
                            norm.para  = norm.para
                        )
                        scores <- agg$pooled
                        se_v   <- agg$se
                    }

                    ## 1% rule — identical logic to serial path
                    if (.fect_cv_improves(CV.out[, crit_col], scores[crit_col])) {
                        est.co.best <- est.co
                        r.cv <- r
                    } else {
                        if (r == r.cv + 1) message("*")
                    }
                    if (PC < .fect_cv_best(CV.out[, "PC"])) {
                        r.pc <- r
                        est.co.pc.best <- est.co
                    }
                    CV.out[i, 2:4] <- c(sigma2, IC, PC)
                    CV.out[i, score_names] <- scores[score_names]
                    ## Persist per-fold SEs for end-of-loop cv.rule application
                    for (cn in score_names) {
                        if (cn %in% names(se_v)) CV.out.se[i, cn] <- se_v[cn]
                    }
                    message("r = ", r, "; sigma2 = ",
                        sprintf("%.5f", sigma2), "; IC = ",
                        sprintf("%.5f", IC), "; PC = ",
                        sprintf("%.5f", PC), "; MSPE = ",
                        sprintf("%.5f", scores["MSPE"]), sep = "")
                } ## end per-r master walk (IFE parallel)

            } else {
            ## ---- SERIAL BRANCH (existing r-loop, all cv.method values) ---- ##

            for (i in 1:dim(CV.out)[1]) {
                r <- unname(CV.out[i, "r"])
                est.co <- .estimate_co(YY.co, Y0.co, X.co, I.co, W.use, beta0, r, force, cv_tol, max.iteration)

                if (p > 0) {
                    na.pos <- is.nan(est.co$beta)
                    beta <- est.co$beta
                    beta[is.nan(est.co$beta)] <- 0
                }

                if (is.null(norm.para)) {
                    sigma2 <- est.co$sigma2
                    IC <- est.co$IC
                    PC <- est.co$PC
                } else {
                    sigma2 <- est.co$sigma2 * (norm.para[1]^2)
                    IC <- est.co$IC - log(est.co$sigma2) + log(sigma2)
                    PC <- est.co$PC * (norm.para[1]^2)
                }

              if (cv.method == "loo") {
                ## ---- LOO CV (existing code) ---- ##
                if (r != 0) {
                    F.hat <- as.matrix(est.co$factor)
                    if (force %in% c(1, 3)) {
                        F.hat <- cbind(F.hat, rep(1, TT))
                    }
                }
                U.tr <- Y.tr
                if (p > 0) {
                    for (j in 1:p) {
                        U.tr <- U.tr - X.tr[, , j] * beta[j]
                    }
                }
                if (force != 0) {
                    U.tr <- U.tr - matrix(est.co$mu, TT, Ntr) ## grand mean
                }
                if (force %in% c(2, 3)) {
                    U.tr <- U.tr - matrix(est.co$xi, TT, Ntr, byrow = FALSE)
                }

                if (0 %in% I.tr) {
                    U.tr[which(I.tr == 0)] <- 0
                }

                U.sav <- U.tr

                resid_all <- c()
                cells_all <- NULL  ## the held-out cells: row and treated unit
                for (lv in unique(unlist(time.pre))) {
                    U.tr <- U.sav
                    if (max(T0) == T0.min & pre.block) {
                        U.lv <- as.matrix(U.tr[setdiff(c(1:T0.min), lv), ]) ## setdiff : x
                    } else {
                        U.tr.pre.v <- as.vector(U.tr)[which(pre.v == 1)] ## pre-treatment residual in a vector
                        U.tr.pre <- split(U.tr.pre.v, id.tr.pre.v) ##  a list of pretreatment residuals
                        if (pre.block) {
                            U.lv <- lapply(U.tr.pre, function(vec) {
                                return(vec[-lv])
                            }) ## a list
                        } else {
                            ## U.tr.pre.sav <- U.tr.pre
                            for (i.tr in 1:Ntr) {
                                U.tmp <- U.tr.pre[[i.tr]]
                                U.tr.pre[[i.tr]] <- U.tmp[!time.pre[[i.tr]] == lv]
                            }
                            U.lv <- U.tr.pre
                        }
                    }

                    if (r == 0) {
                        if (force %in% c(1, 3)) { ## take out unit fixed effect
                            if (max(T0) == T0.min & pre.block) {
                                alpha.tr.lv <- colMeans(U.lv)
                                U.tr <- U.tr - matrix(alpha.tr.lv, TT, Ntr, byrow = TRUE)
                            } else {
                                alpha.tr.lv <- sapply(U.lv, mean)
                                U.tr <- U.tr - matrix(alpha.tr.lv, TT, Ntr, byrow = TRUE)
                            }
                        }
                        e <- U.tr[which(time == lv), ] ## that period
                    } else {
                        F.lv <- as.matrix(F.hat[which(time != lv), ])
                        if (max(T0) == T0.min & pre.block) {
                            F.lv.pre <- F.hat[setdiff(c(1:T0.min), lv), ]
                            lambda.lv <- try(
                                solve(t(F.lv.pre) %*% F.lv.pre) %*% t(F.lv.pre) %*% U.lv,
                                silent = TRUE
                            )
                            if ("try-error" %in% class(lambda.lv)) {
                                break
                            }
                        } else {
                            if (pre.block) {
                                lambda.lv <- try(as.matrix(sapply(U.lv, function(vec) {
                                    F.lv.pre <- as.matrix(F.lv[1:length(vec), ])
                                    l.lv.tr <- solve(t(F.lv.pre) %*% F.lv.pre) %*% t(F.lv.pre) %*% vec
                                    return(l.lv.tr)
                                })), silent = TRUE)
                                if ("try-error" %in% class(lambda.lv)) {
                                    break
                                } else {
                                    if ((r == 1) & (force %in% c(0, 2))) {
                                        lambda.lv <- t(lambda.lv)
                                    }
                                }
                            } else {
                                if (force %in% c(1, 3)) {
                                    lambda.lv <- matrix(NA, (r + 1), Ntr)
                                } else {
                                    lambda.lv <- matrix(NA, r, Ntr)
                                }
                                test <- try(
                                    for (i.tr in which(T0 > 0)) {
                                        F.lv.pre <- as.matrix(F.hat[setdiff(time.pre[[i.tr]], lv), ])
                                        lambda.lv[, i.tr] <- solve(t(F.lv.pre) %*% F.lv.pre) %*% t(F.lv.pre) %*% as.matrix(U.lv[[i.tr]])
                                    },
                                    silent = TRUE
                                )
                                if ("try-error" %in% class(test)) {
                                    break
                                }
                            }
                        }
                        lambda.lv <- t(lambda.lv) ## N*r
                        e <- U.tr[which(time == lv), ] - c(F.hat[which(time == lv), ] %*% t(lambda.lv))
                    }
                    if (sameT0 == FALSE | !pre.block) {
                        e <- e[which(pre[which(time == lv), ] == TRUE)]
                    }
                    ## accumulate residuals
                    held <- if (sameT0 == FALSE | !pre.block) {
                        which(pre[which(time == lv), ] == TRUE)
                    } else {
                        seq_len(Ntr)
                    }
                    resid_all <- c(resid_all, e)
                    cells_all <- rbind(cells_all, cbind(rep(which(time == lv), length(held)), held))
                } ## end of leave-one-out

                if (length(resid_all) == 0) {
                    scores <- c(MSPE = Inf, WMSPE = Inf, GMSPE = Inf, WGMSPE = Inf,
                                MAD = Inf, Moment = Inf, GMoment = Inf, RMSE = Inf, Bias = Inf)
                } else {
                    ## each residual counts with its own event time and weight
                    ## (treated units can start in different periods)
                    time_idx_loo <- obs_w_loo <- NULL
                    ok <- is.finite(resid_all)
                    resid_all <- resid_all[ok]
                    cells_all <- cells_all[ok, , drop = FALSE]
                    if (!is.null(count.T.cv)) {
                        time_idx_loo <- as.character(T.on[, tr, drop = FALSE][cells_all])
                        time_idx_loo[!time_idx_loo %in% names(count.T.cv)] <- "Control"
                    }
                    if (!is.null(W.tr)) obs_w_loo <- W.tr[cells_all]
                    scores <- .score_residuals(
                        resid_all,
                        obs_weights = obs_w_loo,
                        time_index = time_idx_loo,
                        count_weights = count.T.cv,
                        norm.para = norm.para
                    )
                }

              } else if (cv.method %in% c("all_units", "rolling")) {
                ## ---- cv.sample "all_units" / "rolling" IFE CV (serial path — lapply only) ---- ##
                ## Rolling reuses the all_units scoring helper; only the rmCV/estCV
                ## fold construction differs (built via .build_cv_mask_rolling above).
                fold_results <- lapply(1:k, function(ii) {
                    .fect_cv_score_one_ife_nt_all(
                        ii       = ii,
                        YY.co    = YY.co,
                        Y0CV.co  = Y0CV.co,
                        X.co     = X.co,
                        II.co    = II.co,
                        W.use    = W.use,
                        W        = W.cvfit,
                        beta0CV.co = beta0CV.co,
                        rmCV     = rmCV,
                        estCV    = estCV,
                        r        = r,
                        force    = force,
                        cv_tol   = cv_tol,
                        max.iteration = max.iteration
                    )
                })
                if (length(fold_results) == 0L) {
                    scores <- c(MSPE = Inf, WMSPE = Inf, GMSPE = Inf, WGMSPE = Inf,
                                MAD = Inf, Moment = Inf, GMoment = Inf, RMSE = Inf, Bias = Inf)
                    se_v <- setNames(rep(NA_real_, length(scores)), names(scores))
                } else {
                    agg <- .fect_cv_aggregate_folds(
                        fold_list  = fold_results,
                        count.T.cv = count.T.cv,
                        use_weight = as.integer(!is.null(W.cvfit)),
                        norm.para  = norm.para
                    )
                    scores <- agg$pooled
                    se_v   <- agg$se
                }

              } else {
                ## ---- cv.sample "treated_units" IFE CV (serial path — lapply only) ---- ##
                if (r != 0) {
                    F.hat <- as.matrix(est.co$factor)
                    if (force %in% c(1, 3)) {
                        F.hat <- cbind(F.hat, rep(1, TT))
                    }
                }
                U.tr <- Y.tr
                if (p > 0) {
                    for (j in 1:p) {
                        U.tr <- U.tr - X.tr[, , j] * beta[j]
                    }
                }
                if (force != 0) {
                    U.tr <- U.tr - matrix(est.co$mu, TT, Ntr)
                }
                if (force %in% c(2, 3)) {
                    U.tr <- U.tr - matrix(est.co$xi, TT, Ntr, byrow = FALSE)
                }
                if (0 %in% I.tr) {
                    U.tr[which(I.tr == 0)] <- 0
                }

                fold_results <- lapply(1:k, function(ii) {
                    .fect_cv_score_one_ife_nt_tr(
                        ii       = ii,
                        U.tr     = U.tr,
                        F.hat    = F.hat,
                        pre      = pre,
                        r        = r,
                        force    = force,
                        rmCV.tr  = rmCV.tr,
                        estCV.tr = estCV.tr,
                        W.tr     = W.tr,
                        T.on     = T.on,
                        tr       = tr,
                        TT       = TT,
                        Ntr      = Ntr
                    )
                })
                if (length(fold_results) == 0L) {
                    scores <- c(MSPE = Inf, WMSPE = Inf, GMSPE = Inf, WGMSPE = Inf,
                                MAD = Inf, Moment = Inf, GMoment = Inf, RMSE = Inf, Bias = Inf)
                    se_v <- setNames(rep(NA_real_, length(scores)), names(scores))
                } else {
                    agg <- .fect_cv_aggregate_folds(
                        fold_list  = fold_results,
                        count.T.cv = count.T.cv,
                        use_weight = as.integer(!is.null(W.tr)),
                        norm.para  = norm.para
                    )
                    scores <- agg$pooled
                    se_v   <- agg$se
                }

              } ## end cv.method branching

                if (.fect_cv_improves(CV.out[, crit_col], scores[crit_col])) {
                    ## at least 1% improvement for selected criterion
                    est.co.best <- est.co ## interFE result with the best r
                    r.cv <- r
                } else {
                    if (r == r.cv + 1) message("*")
                }

                if (PC < .fect_cv_best(CV.out[, "PC"])) {
                    r.pc <- r
                    est.co.pc.best <- est.co
                }
                CV.out[i, 2:4] <- c(sigma2, IC, PC)
                CV.out[i, score_names] <- scores[score_names]
                ## Persist per-fold SEs for end-of-loop cv.rule application.
                ## Some serial paths (e.g., LOO branch) may leave se_v undefined;
                ## existsCheck protects those cases.
                if (exists("se_v", inherits = FALSE) && !is.null(se_v)) {
                    for (cn in score_names) {
                        if (cn %in% names(se_v)) CV.out.se[i, cn] <- se_v[cn]
                    }
                }
                message("r = ", r, "; sigma2 = ",
                    sprintf("%.5f", sigma2), "; IC = ",
                    sprintf("%.5f", IC), "; PC = ",
                    sprintf("%.5f", PC), "; MSPE = ",
                    sprintf("%.5f", scores["MSPE"]),
                    sep = ""
                )
            } ## end of while: search for r_star over

            } ## end SERIAL BRANCH (IFE)

            MSPE.best <- .fect_cv_best(CV.out[, "MSPE"])

            ## --- Apply cv.rule (added v2.3.0) -----------------------------
            ## Override r.cv based on the user-selected rule. The default "min"
            ## (since 2.4.7, #167) picks the argmin; "1se" the smallest r within
            ## one fold-SE of the minimum-CV-error r; "1pct" preserves the legacy
            ## 1% rule from the in-loop assignments above.
            if (criterion %in% c("mspe","wmspe","gmspe","wgmspe","mad","moment","gmoment")) {
                means <- CV.out[, crit_col]
                ses   <- CV.out.se[, crit_col]
                ## unscored or failed rows are NA (before 2.4.7 the sentinel 1e10)
                means[!is.finite(means)] <- NA_real_
                i_pick <- .fect_apply_cv_rule(means, ses, rule = cv.rule)
                if (!is.na(i_pick) && i_pick >= 1L && i_pick <= nrow(CV.out)) {
                    new_r_cv <- unname(CV.out[i_pick, "r"])
                    if (!is.null(new_r_cv) && is.finite(new_r_cv)) {
                        if (new_r_cv != as.integer(unname(r.cv))) {
                            message(sprintf(
                                "  [cv.rule = %s] r.cv adjusted from %d to %d",
                                cv.rule,
                                as.integer(unname(r.cv)),
                                as.integer(new_r_cv)
                            ))
                            est.co.best <- .estimate_co(
                                YY.co, Y0.co, X.co, I.co, W.use, beta0,
                                as.integer(new_r_cv), force, cv_tol, max.iteration
                            )
                        }
                        ## Preserve the in-loop names convention: serial path
                        ## leaves r.cv unnamed; parallel path sets names "r".
                        had_name <- !is.null(names(r.cv))
                        r.cv <- new_r_cv
                        if (had_name) names(r.cv) <- "r"
                    }
                }
            }
            ## --------------------------------------------------------------

            ## criterion = "pc": pick the r with the lowest PC, as fect's IFE
            ## path does. The rules above only serve the MSPE-family criteria;
            ## before 2.4.7 r.pc was tracked here but never used. The final fit
            ## below re-estimates the model at r.cv.
            if (identical(criterion, "pc") && !is.null(r.pc)) {
                r.cv <- r.pc
            }

            if (r > (T0.min.cv - 1)) {
                message(" (r hits maximum)")
            }
            message("\n r* = ", r.cv, sep = "")
            message("\n")
        }
    } else {
        r.cv <- r
        r.min <- r.max <- r
    }

    est.co.fect <- NULL

    est.co.best <- .estimate_co(YY.co, Y0.co, X.co, II.co, W.use, beta0, r.cv, force, tol, max.iteration,
                                fit_init = fit.init.co)

    if (boot == FALSE) {
        if (r.cv == 0) {
            est.co.fect <- est.co.best
        } else {
            est.co.fect <- .estimate_co(YY.co, Y0.co, X.co, II.co, W.use, beta0, 0, force, tol, max.iteration)
        }
    }
    validX <- est.co.best$validX
    validF <- ifelse(r.cv > 0, 1, 0)

    # get the counterfactual of X
    ## ## take out the effect of X
    U.tr.r0 <- U.tr <- Y.tr
    if (p > 0) {
        beta <- est.co.best$beta

        if (est.co.best$validX == 0) {
            beta <- matrix(0, p, 1)
        } else {
            beta <- est.co.best$beta
            beta[is.nan(est.co.best$beta)] <- 0
        }
        for (j in 1:p) {
            U.tr <- U.tr - X.tr[, , j] * beta[j]
        }

        if (boot == FALSE) {
            beta.r0 <- est.co.fect$beta
            if (est.co.fect$validX == 0) {
                beta.r0 <- matrix(0, p, 1)
            } else {
                beta.r0 <- est.co.fect$beta
                beta.r0[is.nan(est.co.fect$beta)] <- 0
            }
            for (j in 1:p) {
                U.tr.r0 <- U.tr.r0 - X.tr[, , j] * beta.r0[j]
            }
        }
    } else {
        beta <- NA
        beta.r0 <- NA
    }

    mu <- est.co.best$mu
    U.tr <- U.tr - matrix(mu, TT, Ntr) ## grand mean
    Y.fe.bar <- rep(mu, TT)

    if (boot == FALSE) {
        mu.r0 <- est.co.fect$mu
        U.tr.r0 <- U.tr.r0 - matrix(mu.r0, TT, Ntr)
        Y.fe.bar.r0 <- rep(mu.r0, TT)
    }

    if (force %in% c(2, 3)) {
        xi <- est.co.best$xi ## a (TT*1) matrix
        U.tr <- U.tr - matrix(c(xi), TT, Ntr, byrow = FALSE) ## will be adjusted at last
        Y.fe.bar <- Y.fe.bar + xi
        if (boot == FALSE) {
            xi.r0 <- est.co.fect$xi ## a (TT*1) matrix
            U.tr.r0 <- U.tr.r0 - matrix(c(xi.r0), TT, Ntr, byrow = FALSE)
            Y.fe.bar.r0 <- Y.fe.bar.r0 + xi.r0
        }
    }

    if (max(T0) == T0.min & pre.block) {
        U.tr.pre <- as.matrix(U.tr[1:T0.min, ])
        if (boot == FALSE) {
            U.tr.pre.r0 <- as.matrix(U.tr.r0[1:T0.min, ])
        }
    } else {
        ## not necessary to reset utr for ub data for pre.v doesn't include them
        U.tr.pre.v <- as.vector(U.tr)[which(pre.v == 1)] # pre-treatment residual in a vector
        U.tr.pre <- split(U.tr.pre.v, id.tr.pre.v) ##  a list of pretreatment residuals

        if (boot == FALSE) {
            U.tr.pre.v.r0 <- as.vector(U.tr.r0)[which(pre.v == 1)] # pre-treatment residual in a vector
            U.tr.pre.r0 <- split(U.tr.pre.v.r0, id.tr.pre.v) ##  a list of pretreatment residuals
        }
    }

    ## the error structure

    # for r=0
    if (force %in% c(1, 3)) { ## take out unit fixed effect
        if ((max(T0) == T0.min) & pre.block) {
            if (boot == FALSE) {
                alpha.tr.r0 <- as.matrix(colMeans(U.tr.pre.r0))
                U.tr.r0 <- U.tr.r0 - matrix(alpha.tr.r0, TT, Ntr, byrow = TRUE)
            }
        } else {
            if (boot == FALSE) {
                alpha.tr.r0 <- as.matrix(sapply(U.tr.pre.r0, mean))
                U.tr.r0 <- U.tr.r0 - matrix(alpha.tr.r0, TT, Ntr, byrow = TRUE)
            }
        }
    }
    if (boot == FALSE) {
        eff.r0 <- U.tr.r0
    }



    if (r.cv == 0) {
        if (force %in% c(1, 3)) { ## take out unit fixed effect
            if ((max(T0) == T0.min) & pre.block) {
                alpha.tr <- as.matrix(colMeans(U.tr.pre))
                U.tr <- U.tr - matrix(alpha.tr, TT, Ntr, byrow = TRUE)
            } else {
                alpha.tr <- as.matrix(sapply(U.tr.pre, mean))
                U.tr <- U.tr - matrix(alpha.tr, TT, Ntr, byrow = TRUE)
            }
        }
        eff <- U.tr
        lambda.tr <- NULL
        lambda.co <- NULL
    } else { ## Factors
        F.hat <- as.matrix(est.co.best$factor)
        if (force %in% c(1, 3)) {
            F.hat <- cbind(F.hat, rep(1, TT))
        }

        ## Bounded-loading dispatch: resolves use_bounded, gamma_use, and
        ## optional W_tr / loading.proj.resid diagnostics. See statsclaw-
        ## workspace/fect/runs/REQ-bounded-loadings/spec.md for the design.
        use_bounded <- identical(loading.bound, "simplex")
        W_tr <- NULL
        loading.proj.resid <- NULL

        if (use_bounded) {
            ## With a unit effect the free intercept is fitted jointly with the
            ## simplex-constrained loadings (profiled out; since 2.4.8).
            has_unit_fe <- force %in% c(1, 3)
            Lambda.co.raw <- as.matrix(est.co.best$lambda)   # Nco x r.cv (no intercept col)
            F.hat.raw     <- as.matrix(est.co.best$factor)   # TT  x r.cv (no intercept col)
            Nco_b         <- nrow(Lambda.co.raw)
            gamma_grid_use <- if (!is.null(gamma.loading.grid)) gamma.loading.grid
                              else .default_gamma_grid()
            gamma_use <- gamma.loading
            if (is.null(gamma_use)) {
                balanced_pre <- max(T0) == T0.min & pre.block
                if (balanced_pre) {
                    cv_F_pre <- F.hat.raw[1:T0.min, , drop = FALSE]
                    cv_U_pre <- U.tr.pre
                } else if (pre.block) {
                    ## Different T0 per unit; U.tr.pre is a list
                    cv_F_pre <- lapply(U.tr.pre, function(vec)
                        F.hat.raw[seq_along(vec), , drop = FALSE]
                    )
                    cv_U_pre <- lapply(U.tr.pre, as.numeric)
                } else {
                    ## Some missing observations in treated pre-period
                    cv_F_pre <- lapply(which(T0 > 0), function(i.tr)
                        F.hat.raw[time.pre[[i.tr]], , drop = FALSE]
                    )
                    cv_U_pre <- lapply(U.tr.pre[T0 > 0], as.numeric)
                }
                gamma_use <- .cv_gamma_loading(
                    U_tr_pre   = cv_U_pre,
                    F_hat_pre  = cv_F_pre,
                    Lambda_co  = Lambda.co.raw,
                    gamma_grid = gamma_grid_use,
                    cv_k       = 5L,
                    intercept  = has_unit_fe
                )$gamma_cv
            }
        }

        ## Lambda_tr (Ntr*r) or (Ntr*(r+1))
        if (max(T0) == T0.min & pre.block) {
            F.hat.pre <- F.hat[1:T0.min, ]
            if (!use_bounded) {
                lambda.tr <- try(solve(t(F.hat.pre) %*% F.hat.pre) %*% t(F.hat.pre) %*% U.tr.pre,
                    silent = TRUE
                )
                if ("try-error" %in% class(lambda.tr)) {
                    ## A7: stop, not a short list that crashed the bootstrap
                    ## collector (a replicate's try() turns this into a failure).
                    stop(sprintf("The treated units' factor loadings cannot be estimated: the estimated factors are collinear over the pre-treatment periods (too few distinct control units or pre-treatment periods for r = %d). Try a smaller r.", r.cv), call. = FALSE)
                }
            } else {
                ## Bounded: solve simplex QP per treated unit on the r-col F block only
                F.pre.r <- F.hat.raw[1:T0.min, , drop = FALSE]
                lambda.tr.r <- matrix(NA_real_, nrow = r.cv, ncol = Ntr)
                W_tr <- matrix(NA_real_, nrow = Ntr, ncol = Nco_b)
                loading.proj.resid <- numeric(Ntr)
                alpha_vec <- numeric(Ntr)
                for (i.tr in seq_len(Ntr)) {
                    sol <- .solve_bounded_loading_int(
                        u_pre     = U.tr.pre[, i.tr],
                        F_pre     = F.pre.r,
                        Lambda_co = Lambda.co.raw,
                        gamma     = gamma_use,
                        intercept = has_unit_fe
                    )
                    lambda.tr.r[, i.tr] <- sol$lambda_hat
                    W_tr[i.tr, ] <- sol$w
                    loading.proj.resid[i.tr] <- sol$resid_norm
                    if (has_unit_fe) alpha_vec[i.tr] <- sol$alpha
                }
                if (has_unit_fe) {
                    ## alpha.tr is not bounded; it is fitted jointly with the
                    ## loadings (centred fit, see .solve_bounded_loading_int)
                    lambda.tr <- rbind(lambda.tr.r, matrix(alpha_vec, nrow = 1L))
                } else {
                    lambda.tr <- lambda.tr.r
                }
            }
        } else {
            if (pre.block) {
                if (!use_bounded) {
                    lambda.tr <- try(as.matrix(sapply(U.tr.pre, function(vec) {
                        F.hat.pre <- as.matrix(F.hat[1:length(vec), ])
                        l.tr <- solve(t(F.hat.pre) %*% F.hat.pre) %*% t(F.hat.pre) %*% vec
                        return(l.tr) ## a vector of each individual lambdas
                    })), silent = TRUE)
                    if ("try-error" %in% class(lambda.tr)) {
                        stop(sprintf("The treated units' factor loadings cannot be estimated: the estimated factors are collinear over the pre-treatment periods (too few distinct control units or pre-treatment periods for r = %d). Try a smaller r.", r.cv), call. = FALSE)
                    }
                    if ((r.cv == 1) & (force %in% c(0, 2))) {
                        lambda.tr <- t(lambda.tr)
                    }
                } else {
                    lambda.tr.r <- matrix(NA_real_, nrow = r.cv, ncol = Ntr)
                    W_tr <- matrix(NA_real_, nrow = Ntr, ncol = Nco_b)
                    loading.proj.resid <- numeric(Ntr)
                    alpha_vec <- numeric(Ntr)
                    for (i.tr in seq_len(Ntr)) {
                        vec <- U.tr.pre[[i.tr]]
                        F.pre.i <- F.hat.raw[seq_along(vec), , drop = FALSE]
                        sol <- .solve_bounded_loading_int(
                            u_pre     = vec,
                            F_pre     = F.pre.i,
                            Lambda_co = Lambda.co.raw,
                            gamma     = gamma_use,
                            intercept = has_unit_fe
                        )
                        lambda.tr.r[, i.tr] <- sol$lambda_hat
                        W_tr[i.tr, ] <- sol$w
                        loading.proj.resid[i.tr] <- sol$resid_norm
                        if (has_unit_fe) alpha_vec[i.tr] <- sol$alpha
                    }
                    if (has_unit_fe) {
                        lambda.tr <- rbind(lambda.tr.r, matrix(alpha_vec, nrow = 1L))
                    } else {
                        lambda.tr <- lambda.tr.r
                    }
                }
            } else {
                if (!use_bounded) {
                    if (force %in% c(1, 3)) {
                        lambda.tr <- matrix(NA, (r.cv + 1), Ntr)
                    } else {
                        lambda.tr <- matrix(NA, r.cv, Ntr)
                    }
                    test <- try(
                        for (i.tr in which(T0 > 0)) {
                            F.hat.pre <- as.matrix(F.hat[time.pre[[i.tr]], ])
                            lambda.tr[, i.tr] <- solve(t(F.hat.pre) %*% F.hat.pre) %*% t(F.hat.pre) %*% as.matrix(U.tr.pre[[i.tr]])
                        },
                        silent = TRUE
                    )
                    if ("try-error" %in% class(test)) {
                        stop(sprintf("The treated units' factor loadings cannot be estimated: the estimated factors are collinear over the pre-treatment periods (too few distinct control units or pre-treatment periods for r = %d). Try a smaller r.", r.cv), call. = FALSE)
                    }
                } else {
                    lambda.tr.r <- matrix(NA_real_, nrow = r.cv, ncol = Ntr)
                    W_tr <- matrix(NA_real_, nrow = Ntr, ncol = Nco_b)
                    loading.proj.resid <- numeric(Ntr)
                    alpha_vec <- numeric(Ntr)
                    for (i.tr in which(T0 > 0)) {
                        vec    <- as.numeric(U.tr.pre[[i.tr]])
                        F.pre.i <- F.hat.raw[time.pre[[i.tr]], , drop = FALSE]
                        sol <- .solve_bounded_loading_int(
                            u_pre     = vec,
                            F_pre     = F.pre.i,
                            Lambda_co = Lambda.co.raw,
                            gamma     = gamma_use,
                            intercept = has_unit_fe
                        )
                        lambda.tr.r[, i.tr] <- sol$lambda_hat
                        W_tr[i.tr, ] <- sol$w
                        loading.proj.resid[i.tr] <- sol$resid_norm
                        if (has_unit_fe) alpha_vec[i.tr] <- sol$alpha
                    }
                    if (has_unit_fe) {
                        lambda.tr <- rbind(lambda.tr.r, matrix(alpha_vec, nrow = 1L))
                    } else {
                        lambda.tr <- lambda.tr.r
                    }
                }
            }
        }

        lambda.tr <- t(lambda.tr)
        eff <- U.tr - F.hat %*% t(lambda.tr)
        if (force %in% c(1, 3)) {
            alpha.tr <- as.matrix(lambda.tr[, (r.cv + 1), drop = FALSE])
            lambda.tr <- lambda.tr[, 1:r.cv, drop = FALSE]
        }
        if (boot == 0) {
            if (use_bounded && !is.null(W_tr)) {
                ## simplex weights: one column per treated unit, as below
                wgt.implied <- t(W_tr)
            } else {
                wgt.implied <- .fect_nt_implied_weights(est.co.best$lambda, lambda.tr)
            }
        }
    } ## end of r!=0 case


    fit.tr <- as.matrix(Y.tr - eff) ## also where the outcome is missing (Y.tr is 0)
    if (0 %in% I.tr) {
        eff[which(I.tr == 0)] <- 0 ## adjust
        if (boot == FALSE) {
            eff.r0[which(I.tr == 0)] <- 0
        }
    } ## missing data will be adjusted to NA finally

  } else if (method == "cfe") {
    ## ====================================================================
    ## CFE PATH (new code)
    ## ====================================================================

    ## ---- Validate sufficient control units ----
    if (Nco < 1) {
        stop("Too few never-treated (control) units for CFE estimation. ",
             "At least 1 control unit is required, but none was found.")
    }

    ## ---- Initial fit for co-only data ----
    beta0 <- matrix(0, p, 1)
    data.ini <- matrix(NA, Nco * TT, (p + 3))
    data.ini[, 1] <- c(Y.co)
    data.ini[, 2] <- rep(1:Nco, each = TT)
    data.ini[, 3] <- rep(1:TT, Nco)
    if (p > 0) {
        for (i in 1:p) {
            data.ini[, (3 + i)] <- c(X.co[, , i])
        }
    }
    initialOut <- Y0.co <- NULL
    oci <- which(c(II.co) == 1)
    ## W.agg-only weights (W.in.fit = FALSE) leave W.use as a 1 x 1
    ## placeholder, so they must not reach initialFit() (before 2.4.7 this
    ## crashed with "subscript out of bounds").
    if (is.null(W) || !W.in.fit) {
        initialOut <- initialFit(data = data.ini, force = force, oci = oci)
    } else {
        initialOut <- initialFit(data = data.ini, force = force, w = c(W.use), oci = oci)
    }
    Y0.co <- initialOut$Y0
    beta0 <- initialOut$beta0
    if (p > 0 && sum(is.na(beta0)) > 0) {
        beta0[which(is.na(beta0))] <- 0
    }

    validX <- 1

    ## ---- CV loop for CFE ----
    if (CV == TRUE) {
        ## Two-tier tolerance for CFE CV
        ## Unit trends (Q) are carried over the held-out periods, where a loose
        ## fit is far off, so these folds use a smaller one.
        cv_tol <- max(tol, if (length(kappaQ.id) > 0) 1e-4 else 1e-3)

        ## starting r
        if ((r > (T0.min.cv - 1) & force %in% c(0, 2)) | (r > (T0.min.cv - 2) & force %in% c(1, 3))) {
            message("r is too big compared with T0; reset to 0.")
            r <- 0
        }
        if (force %in% c(0, 2)) {
            r.max <- max(min((T0.min.cv - 1), r.end), 0)
        } else {
            r.max <- max(min((T0.min.cv - 2), r.end), 0)
        }
        ## at most Nco - 1 factors from the never-treated units (as in the IFE block)
        r.max.co <- .fect_nt_r_max(Nco)
        r.capped.co <- r.max > r.max.co
        if (r.capped.co) {
            r <- min(r, r.max.co)
            .fect_nt_cap_message(Nco, r, r.max.co)
            r.max <- r.max.co
        }

        if (r.max == 0) {
            r.cv <- 0
            message(.fect_nt_no_cv_message(r.end, Nco, r.capped.co))
            est.co.best <- complex_fe_ub(YY.co, Y0.co, X.co,
                X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
                Zgamma.id, kappaQ.id,
                II.co, W.use, beta0, 0, force = force, cv_tol, max.iteration,
                fit_init = fit.init.co)
        } else {
            r.old <- r
            r.cv <- r.old ## until a row scores (#175)
            message("Cross-validating ...", "\r")
            score_names <- c("MSPE", "WMSPE", "GMSPE", "WGMSPE",
                             "MAD", "Moment", "GMoment", "RMSE", "Bias")
            CV.out <- matrix(NA, (r.max - r.old + 1), 4 + length(score_names))
            colnames(CV.out) <- c("r", "sigma2", "IC", "PC", score_names)
            CV.out[, "r"] <- c(r.old:r.max)
            ## unscored rows hold NA (before 2.4.7 the sentinel 1e10, #175)
            CV.out[, score_names] <- NA_real_
            CV.out[, "PC"] <- NA_real_
            r.pc <- est.co.pc.best <- NULL

            ## Per-fold SEs parallel to CV.out, for applying `cv.rule` after the
            ## loop, as in the IFE block above. Before 2.4.7 this block kept its
            ## in-loop 1% rule whatever `cv.rule` was.
            CV.out.se <- matrix(NA_real_, nrow(CV.out), ncol(CV.out))
            colnames(CV.out.se) <- colnames(CV.out)
            CV.out.se[, "r"] <- CV.out[, "r"]
            ## Pooled scores (as before) plus per-fold SEs for one r. Folds
            ## without residuals add nothing to the pooled score and are left
            ## out of the SEs.
            n.trial <- n.capped <- 0
            .cfe_fold_scores <- function(fold_list, use_weight, np) {
                n.trial <<- n.trial + length(fold_list)
                n.capped <<- n.capped + sum(vapply(fold_list, function(fl) isTRUE(fl$capped), NA))
                fold_list <- Filter(function(fl) length(fl$resid) > 0, fold_list)
                if (length(fold_list) == 0L) {
                    return(list(pooled = c(MSPE = Inf, WMSPE = Inf, GMSPE = Inf,
                                           WGMSPE = Inf, MAD = Inf, Moment = Inf,
                                           GMoment = Inf, RMSE = Inf, Bias = Inf),
                                se = NULL))
                }
                .fect_cv_aggregate_folds(fold_list = fold_list,
                                         count.T.cv = count.T.cv,
                                         use_weight = as.integer(use_weight),
                                         norm.para = np)
            }

            crit_col <- switch(criterion,
                mspe = "MSPE", wmspe = "WMSPE", gmspe = "GMSPE", wgmspe = "WGMSPE",
                mad = "MAD", moment = "Moment", gmoment = "GMoment", "MSPE")

            ## ---- cv.sample pre-computation (CFE) ---- ##
            if (cv.method != "loo" && r.max > 0) {
                if (cv.method %in% c("all_units", "rolling")) {
                    rm.count.co <- floor(sum(II.co) * cv.prop)
                    if (rm.count.co == 0 && cv.method == "all_units") {
                        message("cv.prop too small for control panel; falling back to LOO.")
                        cv.method <- "loo"
                    } else {
                        D.co.fake <- matrix(0, TT, Nco)
                        oci.co <- which(c(II.co) == 1)
                        rmCV <- list()
                        ociCV <- list()
                        estCV <- list()
                        Y0CV.co <- array(NA, dim = c(TT, Nco, k))
                        if (p > 0) {
                            beta0CV.co <- array(NA, dim = c(p, 1, k))
                        } else {
                            beta0CV.co <- array(0, dim = c(1, 0, k))
                        }
                        flag.cv <- 0

                        ## ---- rolling-window pre-computation (CFE) ---- ##
                        rolling_folds <- NULL
                        if (cv.method == "rolling") {
                            ## r.max: the largest rank this CV evaluates
                            ## (max(r), capped by the panel), which sets
                            ## the training floor (#167).
                            rolling_folds <- .build_cv_mask_rolling(
                                II = II.co, D = D.co.fake, k = k,
                                cv.nobs = cv.nobs, cv.buffer = cv.buffer,
                                cv.prop = cv.prop, min.T0 = min.T0,
                                r.max = r.max, seed = NULL
                            )
                        }

                        for (i.cv in 1:k) {
                            if (cv.method == "rolling") {
                                cv.n <- 0
                                cv.id  <- rolling_folds[[i.cv]]$cv.id
                                est.id <- rolling_folds[[i.cv]]$est.id
                            } else {
                                cv.n <- 0
                                repeat {
                                    cv.n <- cv.n + 1
                                    get.cv <- cv.sample(II.co, D.co.fake,
                                        count = rm.count.co,
                                        cv.count = cv.nobs,
                                        cv.treat = FALSE,
                                        cv.donut = cv.donut)
                                    cv.id <- get.cv$cv.id
                                    II.co.cv <- II.co
                                    II.co.cv[cv.id] <- 0
                                    II.co.cv.valid <- II.co
                                    II.co.cv.valid[cv.id] <- -1
                                    con1 <- sum(apply(II.co.cv, 1, sum) >= 1) == TT
                                    con2 <- sum(apply(II.co.cv, 2, sum) >= min.T0) == Nco
                                    if (con1 && con2) break
                                    if (cv.n >= 200) {
                                        flag.cv <- 1
                                        keep.1 <- which(apply(II.co.cv, 1, sum) < 1)
                                        keep.2 <- which(apply(II.co.cv, 2, sum) < min.T0)
                                        II.co.cv[keep.1, ] <- II.co[keep.1, ]
                                        II.co.cv[, keep.2] <- II.co[, keep.2]
                                        II.co.cv.valid[keep.1, ] <- II.co[keep.1, ]
                                        II.co.cv.valid[, keep.2] <- II.co[, keep.2]
                                        cv.id <- which(II.co.cv.valid != II.co)
                                        break
                                    }
                                }
                            }
                            rmCV[[i.cv]] <- cv.id
                            ociCV[[i.cv]] <- setdiff(oci.co, cv.id)
                            if (cv.method == "rolling") {
                                estCV[[i.cv]] <- est.id
                            } else if (cv.n < 200) {
                                estCV[[i.cv]] <- get.cv$est.id
                            } else {
                                cv.diff <- setdiff(get.cv$cv.id, cv.id)
                                estCV[[i.cv]] <- setdiff(get.cv$est.id, cv.diff)
                            }
                            estCV[[i.cv]] <- .fect_cv_known(estCV[[i.cv]], cv.id, II.co,
                                                             force, X.extra.FE.co.fit,
                                                             X.Z.co, X.gamma.co, Zgamma.id,
                                                             X.Q.co, X.kappa.co, kappaQ.id)
                            if (is.null(W) || !W.in.fit) {
                                initialOutCv <- initialFit(data = data.ini, force = force, oci = ociCV[[i.cv]])
                            } else {
                                initialOutCv <- initialFit(data = data.ini, force = force, w = c(W.use), oci = ociCV[[i.cv]])
                            }
                            Y0CV.co[, , i.cv] <- initialOutCv$Y0
                            if (p > 0) {
                                beta0cv <- initialOutCv$beta0
                                if (sum(is.na(beta0cv)) > 0) {
                                    beta0cv[which(is.na(beta0cv))] <- 0
                                }
                                beta0CV.co[, , i.cv] <- beta0cv
                            }
                        }
                        if (flag.cv == 1) {
                            message("Some control units have too few observations. Removed automatically in CV.\n")
                        }
                        if (length(unlist(estCV)) == 0 && criterion != "pc") {
                            stop("Cross-validation cannot score any held-out outcome: the other ",
                                 "outcomes do not determine the effects of the groups (\"index\"), ",
                                 "\"Z\" or \"Q\" there. Set the number of factors with r and ",
                                 "CV = FALSE.", call. = FALSE)
                        }
                    }
                } else if (cv.method == "treated_units") {
                    rm.count.tr <- floor(sum(pre) * cv.prop)
                    if (rm.count.tr == 0) {
                        message("cv.prop too small for treated pre-treatment panel; falling back to LOO.")
                        cv.method <- "loo"
                    } else {
                        D.tr.fake <- matrix(0, TT, Ntr)
                        rmCV.tr <- list()
                        estCV.tr <- list()
                        flag.cv <- 0
                        for (i.cv in 1:k) {
                            cv.n <- 0
                            repeat {
                                cv.n <- cv.n + 1
                                get.cv <- cv.sample(pre, D.tr.fake,
                                    count = rm.count.tr,
                                    cv.count = cv.nobs,
                                    cv.treat = FALSE,
                                    cv.donut = cv.donut)
                                cv.id <- get.cv$cv.id
                                pre.cv <- pre
                                pre.cv[cv.id] <- 0
                                con1 <- TRUE
                                pre.rows <- which(rowSums(pre) > 0)
                                if (length(pre.rows) > 0) {
                                    con1 <- all(rowSums(pre.cv[pre.rows, , drop = FALSE]) >= 1)
                                }
                                con2 <- all(colSums(pre.cv) >= min(min.T0, 2))
                                if (con1 && con2) break
                                if (cv.n >= 200) {
                                    flag.cv <- 1
                                    pre.cv.valid <- pre
                                    pre.cv.valid[cv.id] <- -1
                                    keep.1 <- pre.rows[rowSums(pre.cv[pre.rows, , drop = FALSE]) < 1]
                                    keep.2 <- which(colSums(pre.cv) < min(min.T0, 2))
                                    if (length(keep.1) > 0) {
                                        pre.cv[keep.1, ] <- pre[keep.1, ]
                                        pre.cv.valid[keep.1, ] <- pre[keep.1, ]
                                    }
                                    if (length(keep.2) > 0) {
                                        pre.cv[, keep.2] <- pre[, keep.2]
                                        pre.cv.valid[, keep.2] <- pre[, keep.2]
                                    }
                                    cv.id <- which(pre.cv.valid != pre)
                                    break
                                }
                            }
                            rmCV.tr[[i.cv]] <- cv.id
                            if (cv.n < 200) {
                                estCV.tr[[i.cv]] <- get.cv$est.id
                            } else {
                                cv.diff <- setdiff(get.cv$cv.id, cv.id)
                                estCV.tr[[i.cv]] <- setdiff(get.cv$est.id, cv.diff)
                            }
                        }
                        if (flag.cv == 1) {
                            message("Some treated units have too few pre-treatment observations. Removed automatically in CV.\n")
                        }
                    }
                }
            }

            ## With terms of the treated units' own, some held-out outcomes cannot be
            ## predicted: the other periods say nothing about the effect of a region
            ## of theirs in this period. Score those that can be, the same ones at
            ## every number of factors compared. More factors leave fewer; numbers that
            ## leave less than half of what the smallest one does are not compared, so
            ## that a few units with a long history do not decide.
            r.most <- Inf
            if (own.terms && cv.method %in% c("loo", "treated_units")) {
                if (cv.method == "loo") {
                    periods.loo <- unique(unlist(time.pre))
                    rmCV.tr <- estCV.tr <- lapply(periods.loo, function(lv) {
                        which(pre & row(pre) == which(time == lv))
                    })
                }
                can.score <- function(r) {
                    own <- if (force %in% c(1, 3)) matrix(1, TT, 1)
                    if (r > 0) {
                        own <- cbind(as.matrix(complex_fe_ub(YY.co, Y0.co, X.co,
                            X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
                            Zgamma.id, kappaQ.id, II.co, W.use, beta0, r,
                            force = force, cv_tol, max.iteration)$factor), own)
                    }
                    Map(function(out, at) {
                        left <- pre
                        left[out] <- FALSE
                        check <- pre & FALSE
                        check[at] <- TRUE
                        at[.fect_treated_fit(matrix(0, TT, Ntr), left, own, own.trends,
                                             own.labels, check = check)$known[at]]
                    }, rmCV.tr, estCV.tr)
                }
                ranks <- sort(unname(CV.out[, "r"]))
                r.most <- ranks[1]
                scored <- can.score(r.most)
                n.scored <- length(unlist(scored))
                if (n.scored == 0 && criterion != "pc") {
                    stop("Cross-validation cannot score any held-out outcome: the other ",
                         "outcomes do not determine the effects of the treated units' ",
                         "own groups (\"index\") or their trends (\"Q\") there. Use ",
                         "cv.method = \"rolling\", or set the number of factors with r ",
                         "and CV = FALSE.", call. = FALSE)
                }
                for (r.try in rev(ranks[-1])) {
                    more <- can.score(r.try)
                    if (2 * length(unlist(more)) >= n.scored) {
                        r.most <- r.try
                        scored <- more
                        break
                    }
                }
                if (r.most < max(ranks) && criterion != "pc") {
                    message("Cross-validation compares up to ", r.most, " factor(s): with more, ",
                            "fewer than half of the held-out outcomes could be predicted, because ",
                            "the treated units' own groups (\"index\") or trends (\"Q\") are ",
                            "estimated from the same outcomes.")
                }
                estCV.tr <- scored
            }

            ## ---- Parallel backend setup (CFE CV) — Phase 3 flat dispatch ---- ##
            ## Reuse do_parallel_cv derived at IFE setup; if not yet set (CFE-only call), derive now.
            if (is.null(do_parallel_cv)) {
                do_parallel_cv <- isTRUE(parallel) || "cv" %in% as.character(parallel)
            }
            if (!do_parallel_cv) {
                cv_cfe_parallel <- FALSE
            } else {
                ## Re-derive explicitly for CFE block (do NOT reuse use_explicit_cv_ife)
                use_explicit_cv_cfe <- "cv" %in% as.character(parallel) && !isTRUE(parallel)
                ## Centralized threshold gate: CFE threshold is 60000L (higher overhead per fit)
                cfe_threshold_met <- (Nco * TT) > .CV_PARALLEL_THRESH$cfe
                cv_cfe_parallel <- (cv.method %in% c("all_units", "rolling")) &&
                                   (cfe_threshold_met || use_explicit_cv_cfe) &&
                                   (k > 1)
            }
            if (cv_cfe_parallel) {
                if (is.null(cores)) {
                    cores <- max(1L, min(parallelly::availableCores(omit = 2L), 8L))
                }
                old.future.plan.cfe <- future::plan()
                on.exit(future::plan(old.future.plan.cfe), add = TRUE, after = FALSE)
                future::plan(future::cluster, workers = .fect_make_future_cluster(cores))
                ## doFuture::registerDoFuture() removed — not needed for future_lapply dispatch
                avail <- parallelly::availableCores()
                msg_line <- sprintf("Parallel CV (CFE): using %d of %d available cores.", cores, avail)
                pad <- strrep(" ", max(0, 56 - nchar(msg_line)))
                message("\n",
                    " +----------------------------------------------------------+\n",
                    " | ", msg_line, pad, " |\n",
                    " |                                                          |\n",
                    " | To change: set cores = <n> in fect().                    |\n",
                    " | Default: min(available - 2, 8).                          |\n",
                    " +----------------------------------------------------------+\n")
            }

            ## ---- Task list construction (CFE flat r×k dispatch) ---- ##
            if (cv_cfe_parallel) {
                r_seq_cfe <- CV.out[, "r"]
                tasks_cfe <- vector("list", length(r_seq_cfe) * k)
                idx <- 1L
                for (ri in seq_along(r_seq_cfe)) {
                    for (ii in 1:k) {
                        tasks_cfe[[idx]] <- list(r = r_seq_cfe[ri], ii = ii, ri = ri)
                        idx <- idx + 1L
                    }
                }
                ## Capture helper in closure for worker serialization
                .score_fn_cfe_all <- .fect_cv_score_one_cfe_nt_all
            }

            if (cv_cfe_parallel) {
            ## ---- PARALLEL BRANCH: flat r×k future_lapply dispatch (CFE all_units) ---- ##

                ## Step 1: dispatch all (r, fold) scoring tasks
                fold_scores_cfe <- future.apply::future_lapply(
                    tasks_cfe,
                    FUN = function(task) {
                        .score_fn_cfe_all(
                            ii              = task$ii,
                            YY.co           = YY.co,
                            Y0CV.co         = Y0CV.co,
                            X.co            = X.co,
                            II.co           = II.co,
                            W.use           = W.use,
                            W               = W.cvfit,
                            beta0CV.co      = beta0CV.co,
                            X.extra.FE.co.fit = X.extra.FE.co.fit,
                            X.Z.co          = X.Z.co,
                            X.Q.co          = X.Q.co,
                            X.gamma.co      = X.gamma.co,
                            X.kappa.co      = X.kappa.co,
                            Zgamma.id       = Zgamma.id,
                            kappaQ.id       = kappaQ.id,
                            rmCV            = rmCV,
                            estCV           = estCV,
                            r               = task$r,
                            force           = force,
                            cv_tol          = cv_tol,
                            max.iteration   = max.iteration
                        )
                    },
                    future.seed     = TRUE,
                    future.packages = "fect"
                )

                ## Step 2: sequential master walk — apply 1% rule in rank order
                n_r_cfe <- length(r_seq_cfe)
                for (i in seq_len(n_r_cfe)) {
                    r <- unname(r_seq_cfe[i])
                    ## Full-data fit (sequential in master) — needed for sigma2/IC/PC
                    est.co <- complex_fe_ub(YY.co, Y0.co, X.co,
                        X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
                        Zgamma.id, kappaQ.id,
                        II.co, W.use, beta0, r, force = force, cv_tol, max.iteration)

                    if (p > 0) {
                        na.pos <- is.nan(est.co$beta)
                        beta <- est.co$beta
                        beta[is.nan(est.co$beta)] <- 0
                    }
                    if (is.null(norm.para)) {
                        sigma2 <- est.co$sigma2; IC <- est.co$IC; PC <- est.co$PC
                    } else {
                        sigma2 <- est.co$sigma2 * (norm.para[1]^2)
                        IC <- est.co$IC - log(est.co$sigma2) + log(sigma2)
                        PC <- est.co$PC * (norm.para[1]^2)
                    }

                    ## Aggregate fold scores for this rank
                    task_idx <- which(vapply(tasks_cfe, function(t) t$ri == i, logical(1)))
                    agg    <- .cfe_fold_scores(fold_scores_cfe[task_idx], !is.null(W.cvfit), norm.para)
                    scores <- agg$pooled
                    se_v   <- agg$se

                    ## 1% rule — identical logic to serial path
                    if (.fect_cv_improves(CV.out[, crit_col], scores[crit_col])) {
                        est.co.best <- est.co
                        r.cv <- r
                    } else {
                        if (r == r.cv + 1) message("*")
                    }
                    if (PC < .fect_cv_best(CV.out[, "PC"])) {
                        r.pc <- r
                        est.co.pc.best <- est.co
                    }
                    CV.out[i, 2:4] <- c(sigma2, IC, PC)
                    CV.out[i, score_names] <- scores[score_names]
                    if (!is.null(se_v)) {
                        for (cn in score_names) {
                            if (cn %in% names(se_v)) CV.out.se[i, cn] <- se_v[cn]
                        }
                    }
                    message("r = ", r, "; sigma2 = ",
                        sprintf("%.5f", sigma2), "; IC = ",
                        sprintf("%.5f", IC), "; PC = ",
                        sprintf("%.5f", PC), "; MSPE = ",
                        sprintf("%.5f", scores["MSPE"]), sep = "")
                } ## end per-r master walk (CFE parallel)

            } else {
            ## ---- SERIAL BRANCH (existing r-loop, all cv.method values) ---- ##

            for (i in 1:dim(CV.out)[1]) {
                r <- unname(CV.out[i, "r"])
                se_v <- NULL  # per-fold SEs; the LOO branch has no folds
                est.co <- complex_fe_ub(YY.co, Y0.co, X.co,
                    X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
                    Zgamma.id, kappaQ.id,
                    II.co, W.use, beta0, r, force = force, cv_tol, max.iteration)

                if (p > 0) {
                    na.pos <- is.nan(est.co$beta)
                    beta <- est.co$beta
                    beta[is.nan(est.co$beta)] <- 0
                }

                if (is.null(norm.para)) {
                    sigma2 <- est.co$sigma2
                    IC <- est.co$IC
                    PC <- est.co$PC
                } else {
                    sigma2 <- est.co$sigma2 * (norm.para[1]^2)
                    IC <- est.co$IC - log(est.co$sigma2) + log(sigma2)
                    PC <- est.co$PC * (norm.para[1]^2)
                }

              if (cv.method == "loo") {
                ## ---- LOO CV (existing code) ---- ##
                ## Build U.tr: subtract Layer 1 from Y.tr
                if (r != 0) {
                    F.hat <- as.matrix(est.co$factor)
                    if (force %in% c(1, 3)) {
                        F.hat <- cbind(F.hat, rep(1, TT))
                    }
                }
                U.tr <- Y.tr
                if (p > 0) {
                    for (j in 1:p) {
                        U.tr <- U.tr - X.tr[, , j] * beta[j]
                    }
                }
                if (force != 0) {
                    U.tr <- U.tr - matrix(est.co$mu, TT, Ntr)
                }
                if (force %in% c(2, 3)) {
                    U.tr <- U.tr - matrix(est.co$xi, TT, Ntr, byrow = FALSE)
                }

                ## Subtract gamma for treated (Layer 1)
                if (!is.null(est.co$gamma) && length(est.co$gamma) > 0) {
                    for (k_g in seq_along(est.co$gamma)) {
                        gamma.fit.tr.k <- .reconstruct_gamma_fit(
                            est.co$gamma[[k_g]], X.Z.tr, Zgamma.id[[k_g]])
                        U.tr <- U.tr - gamma.fit.tr.k
                    }
                }

                ## Subtract Type-B extra FE for treated (Layer 1)
                if (length(typeB_idx) > 0) {
                    typeB.fit.tr <- .extract_and_apply_typeB_fe(
                        est.co, X.co, X.extra.FE.co.fit, X.extra.FE.tr,
                        co_sets, typeB_idx, X.Z.co, X.gamma.co, X.Q.co, X.kappa.co,
                        Zgamma.id, kappaQ.id,
                        TT, Nco, Ntr, p, r, force)
                    U.tr <- U.tr - typeB.fit.tr
                }

                if (0 %in% I.tr) {
                    U.tr[which(I.tr == 0)] <- 0
                }

                U.sav <- U.tr
                own.cv <- if (r != 0) F.hat else if (force %in% c(1, 3)) matrix(1, TT, 1)

                ## Leave-one-out CV (same structure as IFE)
                resid_all <- c()
                cells_all <- NULL  ## the held-out cells: row and treated unit
                for (lv in unique(unlist(time.pre))) {
                    U.tr <- U.sav
                    if (own.terms) {
                        if (r > r.most) next
                        at <- which(time == lv)
                        held <- col(pre)[estCV.tr[[match(lv, periods.loo)]]]
                        if (length(held) == 0) next
                        pre.lv <- pre
                        pre.lv[at, ] <- FALSE
                        fit.lv <- .fect_treated_fit(U.sav, pre.lv, own.cv, own.trends, own.labels)$fit
                        resid_all <- c(resid_all, (U.sav - fit.lv)[at, held])
                        cells_all <- rbind(cells_all, cbind(rep(at, length(held)), held))
                        next
                    }
                    if (max(T0) == T0.min & pre.block) {
                        U.lv <- as.matrix(U.tr[setdiff(c(1:T0.min), lv), ])
                    } else {
                        U.tr.pre.v <- as.vector(U.tr)[which(pre.v == 1)]
                        U.tr.pre <- split(U.tr.pre.v, id.tr.pre.v)
                        if (pre.block) {
                            U.lv <- lapply(U.tr.pre, function(vec) {
                                return(vec[-lv])
                            })
                        } else {
                            for (i.tr in 1:Ntr) {
                                U.tmp <- U.tr.pre[[i.tr]]
                                U.tr.pre[[i.tr]] <- U.tmp[!time.pre[[i.tr]] == lv]
                            }
                            U.lv <- U.tr.pre
                        }
                    }

                    if (r == 0) {
                        if (force %in% c(1, 3)) {
                            if (max(T0) == T0.min & pre.block) {
                                alpha.tr.lv <- colMeans(U.lv)
                                U.tr <- U.tr - matrix(alpha.tr.lv, TT, Ntr, byrow = TRUE)
                            } else {
                                alpha.tr.lv <- sapply(U.lv, mean)
                                U.tr <- U.tr - matrix(alpha.tr.lv, TT, Ntr, byrow = TRUE)
                            }
                        }
                        e <- U.tr[which(time == lv), ]
                    } else {
                        F.lv <- as.matrix(F.hat[which(time != lv), ])
                        if (max(T0) == T0.min & pre.block) {
                            F.lv.pre <- F.hat[setdiff(c(1:T0.min), lv), ]
                            lambda.lv <- try(
                                solve(t(F.lv.pre) %*% F.lv.pre) %*% t(F.lv.pre) %*% U.lv,
                                silent = TRUE
                            )
                            if ("try-error" %in% class(lambda.lv)) {
                                break
                            }
                        } else {
                            if (pre.block) {
                                lambda.lv <- try(as.matrix(sapply(U.lv, function(vec) {
                                    F.lv.pre <- as.matrix(F.lv[1:length(vec), ])
                                    l.lv.tr <- solve(t(F.lv.pre) %*% F.lv.pre) %*% t(F.lv.pre) %*% vec
                                    return(l.lv.tr)
                                })), silent = TRUE)
                                if ("try-error" %in% class(lambda.lv)) {
                                    break
                                } else {
                                    if ((r == 1) & (force %in% c(0, 2))) {
                                        lambda.lv <- t(lambda.lv)
                                    }
                                }
                            } else {
                                if (force %in% c(1, 3)) {
                                    lambda.lv <- matrix(NA, (r + 1), Ntr)
                                } else {
                                    lambda.lv <- matrix(NA, r, Ntr)
                                }
                                test <- try(
                                    for (i.tr in which(T0 > 0)) {
                                        F.lv.pre <- as.matrix(F.hat[setdiff(time.pre[[i.tr]], lv), ])
                                        lambda.lv[, i.tr] <- solve(t(F.lv.pre) %*% F.lv.pre) %*%
                                            t(F.lv.pre) %*% as.matrix(U.lv[[i.tr]])
                                    },
                                    silent = TRUE
                                )
                                if ("try-error" %in% class(test)) {
                                    break
                                }
                            }
                        }
                        lambda.lv <- t(lambda.lv)
                        e <- U.tr[which(time == lv), ] - c(F.hat[which(time == lv), ] %*% t(lambda.lv))
                    }
                    if (sameT0 == FALSE | !pre.block) {
                        e <- e[which(pre[which(time == lv), ] == TRUE)]
                    }
                    ## accumulate residuals
                    held <- if (sameT0 == FALSE | !pre.block) {
                        which(pre[which(time == lv), ] == TRUE)
                    } else {
                        seq_len(Ntr)
                    }
                    resid_all <- c(resid_all, e)
                    cells_all <- rbind(cells_all, cbind(rep(which(time == lv), length(held)), held))
                } ## end of leave-one-out

                if (length(resid_all) == 0) {
                    scores <- c(MSPE = Inf, WMSPE = Inf, GMSPE = Inf, WGMSPE = Inf,
                                MAD = Inf, Moment = Inf, GMoment = Inf, RMSE = Inf, Bias = Inf)
                } else {
                    ## Build time indices for LOO residuals (CFE)
                    ## each residual counts with its own event time and weight
                    ## (treated units can start in different periods)
                    time_idx_loo <- obs_w_loo <- NULL
                    ok <- is.finite(resid_all)
                    resid_all <- resid_all[ok]
                    cells_all <- cells_all[ok, , drop = FALSE]
                    if (!is.null(count.T.cv)) {
                        time_idx_loo <- as.character(T.on[, tr, drop = FALSE][cells_all])
                        time_idx_loo[!time_idx_loo %in% names(count.T.cv)] <- "Control"
                    }
                    if (!is.null(W.tr)) obs_w_loo <- W.tr[cells_all]
                    scores <- .score_residuals(
                        resid_all,
                        obs_weights = obs_w_loo,
                        time_index = time_idx_loo,
                        count_weights = count.T.cv,
                        norm.para = norm.para
                    )
                }

              } else if (cv.method %in% c("all_units", "rolling")) {
                ## ---- cv.sample "all_units" / "rolling" CFE CV (serial path — lapply only) ---- ##
                ## Rolling reuses the all_units CFE scoring helper; only rmCV/estCV
                ## fold construction differs (built via .build_cv_mask_rolling above).
                fold_results <- lapply(1:k, function(ii) {
                    .fect_cv_score_one_cfe_nt_all(
                        ii              = ii,
                        YY.co           = YY.co,
                        Y0CV.co         = Y0CV.co,
                        X.co            = X.co,
                        II.co           = II.co,
                        W.use           = W.use,
                        W               = W.cvfit,
                        beta0CV.co      = beta0CV.co,
                        X.extra.FE.co.fit = X.extra.FE.co.fit,
                        X.Z.co          = X.Z.co,
                        X.Q.co          = X.Q.co,
                        X.gamma.co      = X.gamma.co,
                        X.kappa.co      = X.kappa.co,
                        Zgamma.id       = Zgamma.id,
                        kappaQ.id       = kappaQ.id,
                        rmCV            = rmCV,
                        estCV           = estCV,
                        r               = r,
                        force           = force,
                        cv_tol          = cv_tol,
                        max.iteration   = max.iteration
                    )
                })
                agg    <- .cfe_fold_scores(fold_results, !is.null(W.cvfit), norm.para)
                scores <- agg$pooled
                se_v   <- agg$se

              } else {
                ## ---- cv.sample "treated_units" CFE CV (serial path — lapply only) ---- ##
                ## Build U.tr: subtract Layer 1 from Y.tr
                if (r != 0) {
                    F.hat <- as.matrix(est.co$factor)
                    if (force %in% c(1, 3)) {
                        F.hat <- cbind(F.hat, rep(1, TT))
                    }
                }
                U.tr <- Y.tr
                if (p > 0) {
                    for (j in 1:p) {
                        U.tr <- U.tr - X.tr[, , j] * beta[j]
                    }
                }
                if (force != 0) {
                    U.tr <- U.tr - matrix(est.co$mu, TT, Ntr)
                }
                if (force %in% c(2, 3)) {
                    U.tr <- U.tr - matrix(est.co$xi, TT, Ntr, byrow = FALSE)
                }

                ## Subtract gamma for treated (Layer 1)
                if (!is.null(est.co$gamma) && length(est.co$gamma) > 0) {
                    for (k_g in seq_along(est.co$gamma)) {
                        gamma.fit.tr.k <- .reconstruct_gamma_fit(
                            est.co$gamma[[k_g]], X.Z.tr, Zgamma.id[[k_g]])
                        U.tr <- U.tr - gamma.fit.tr.k
                    }
                }

                ## Subtract Type-B extra FE for treated (Layer 1)
                if (length(typeB_idx) > 0) {
                    typeB.fit.tr <- .extract_and_apply_typeB_fe(
                        est.co, X.co, X.extra.FE.co.fit, X.extra.FE.tr,
                        co_sets, typeB_idx, X.Z.co, X.gamma.co, X.Q.co, X.kappa.co,
                        Zgamma.id, kappaQ.id,
                        TT, Nco, Ntr, p, r, force)
                    U.tr <- U.tr - typeB.fit.tr
                }

                if (0 %in% I.tr) {
                    U.tr[which(I.tr == 0)] <- 0
                }

                fold_results <- lapply(1:k, function(ii) {
                    .fect_cv_score_one_cfe_nt_tr(
                        ii       = ii,
                        U.tr     = U.tr,
                        F.hat    = F.hat,
                        pre      = pre,
                        r        = r,
                        force    = force,
                        rmCV.tr  = rmCV.tr,
                        estCV.tr = if (r > r.most) lapply(estCV.tr, `[`, 0) else estCV.tr,
                        W.tr     = W.tr,
                        T.on     = T.on,
                        tr       = tr,
                        TT       = TT,
                        Ntr      = Ntr,
                        trends   = own.trends,
                        labels   = own.labels
                    )
                })
                agg    <- .cfe_fold_scores(fold_results, !is.null(W.tr), norm.para)
                scores <- agg$pooled
                se_v   <- agg$se

              } ## end cv.method branching

                if (.fect_cv_improves(CV.out[, crit_col], scores[crit_col])) {
                    est.co.best <- est.co
                    r.cv <- r
                } else {
                    if (r == r.cv + 1) message("*")
                }

                if (PC < .fect_cv_best(CV.out[, "PC"])) {
                    r.pc <- r
                    est.co.pc.best <- est.co
                }
                CV.out[i, 2:4] <- c(sigma2, IC, PC)
                CV.out[i, score_names] <- scores[score_names]
                if (!is.null(se_v)) {
                    for (cn in score_names) {
                        if (cn %in% names(se_v)) CV.out.se[i, cn] <- se_v[cn]
                    }
                }
                message("r = ", r, "; sigma2 = ",
                    sprintf("%.5f", sigma2), "; IC = ",
                    sprintf("%.5f", IC), "; PC = ",
                    sprintf("%.5f", PC), "; MSPE = ",
                    sprintf("%.5f", scores["MSPE"]),
                    sep = ""
                )
            } ## end of CV loop

            } ## end SERIAL BRANCH (CFE)

            ## --- Apply cv.rule ----------------------------------------------
            ## As in the IFE block above: the in-loop assignments use the legacy
            ## 1% rule; override r.cv with the user's rule (default "min"). The
            ## final fit below re-estimates the model at r.cv.
            if (criterion %in% c("mspe","wmspe","gmspe","wgmspe","mad","moment","gmoment")) {
                means <- CV.out[, crit_col]
                ses   <- CV.out.se[, crit_col]
                ## unscored or failed rows are NA (before 2.4.7 the sentinel 1e10)
                means[!is.finite(means)] <- NA_real_
                i_pick <- .fect_apply_cv_rule(means, ses, rule = cv.rule)
                if (!is.na(i_pick) && i_pick >= 1L && i_pick <= nrow(CV.out)) {
                    new_r_cv <- unname(CV.out[i_pick, "r"])
                    if (!is.null(new_r_cv) && is.finite(new_r_cv)) {
                        if (new_r_cv != as.integer(unname(r.cv))) {
                            message(sprintf(
                                "  [cv.rule = %s] r.cv adjusted from %d to %d",
                                cv.rule,
                                as.integer(unname(r.cv)),
                                as.integer(new_r_cv)
                            ))
                        }
                        had_name <- !is.null(names(r.cv))
                        r.cv <- new_r_cv
                        if (had_name) names(r.cv) <- "r"
                    }
                }
            }
            ## -----------------------------------------------------------------

            ## criterion = "pc": the r with the lowest PC (as in the IFE block).
            if (identical(criterion, "pc") && !is.null(r.pc)) {
                r.cv <- r.pc
            }

            MSPE.best <- .fect_cv_best(CV.out[, "MSPE"])
            if (r > (T0.min.cv - 1)) {
                message(" (r hits maximum)")
            }
            message("\n r* = ", r.cv, sep = "")
            if (n.capped > 0) {
                message(n.capped, " of the ", n.trial, " trial fits of the cross-validation ",
                        "stopped at max.iteration = ", max.iteration, " rounds before they ",
                        "converged, so their scores are approximate. Trends (\"Q\") that run on ",
                        "over held-out periods converge slowly. Raise max.iteration, or compare ",
                        "with cv.method = \"block\".")
            }
            message("\n")
        }
    } else {
        r.cv <- r
        r.min <- r.max <- r
    }

    ## ---- Final fit with selected r.cv ----
    est.co.best <- complex_fe_ub(YY.co, Y0.co, X.co,
        X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
        Zgamma.id, kappaQ.id,
        II.co, W.use, beta0, r.cv, force = force, tol, max.iteration,
        fit_init = fit.init.co)

    ## Convergence check
    if (!is.null(est.co.best$niter) && est.co.best$niter >= max.iteration) {
        warning(paste0("CFE optimization did not converge within ", max.iteration,
            " iterations. Results may be unreliable."))
    }

    est.co.fect <- NULL
    if (boot == FALSE) {
        if (r.cv == 0) {
            est.co.fect <- est.co.best
        } else {
            est.co.fect <- complex_fe_ub(YY.co, Y0.co, X.co,
                X.extra.FE.co.fit, X.Z.co, X.Q.co, X.gamma.co, X.kappa.co,
                Zgamma.id, kappaQ.id,
                II.co, W.use, beta0, 0, force = force, tol, max.iteration)
        }
    }

    validX <- est.co.best$validX
    validF <- ifelse(r.cv > 0, 1, 0)

    ## ---- Three-Layer Projection ----
    ## Layer 1: subtract shared parameters from Y.tr
    U.tr.r0 <- U.tr <- Y.tr
    if (p > 0) {
        beta <- est.co.best$beta
        if (est.co.best$validX == 0) {
            beta <- matrix(0, p, 1)
        } else {
            beta <- est.co.best$beta
            beta[is.nan(est.co.best$beta)] <- 0
        }
        for (j in 1:p) {
            U.tr <- U.tr - X.tr[, , j] * beta[j]
        }
        if (boot == FALSE) {
            beta.r0 <- est.co.fect$beta
            if (est.co.fect$validX == 0) {
                beta.r0 <- matrix(0, p, 1)
            } else {
                beta.r0 <- est.co.fect$beta
                beta.r0[is.nan(est.co.fect$beta)] <- 0
            }
            for (j in 1:p) {
                U.tr.r0 <- U.tr.r0 - X.tr[, , j] * beta.r0[j]
            }
        }
    } else {
        beta <- NA
        beta.r0 <- NA
    }

    mu <- est.co.best$mu
    U.tr <- U.tr - matrix(mu, TT, Ntr)
    Y.fe.bar <- rep(mu, TT)

    if (boot == FALSE) {
        mu.r0 <- est.co.fect$mu
        U.tr.r0 <- U.tr.r0 - matrix(mu.r0, TT, Ntr)
        Y.fe.bar.r0 <- rep(mu.r0, TT)
    }

    if (force %in% c(2, 3)) {
        xi <- est.co.best$xi
        U.tr <- U.tr - matrix(c(xi), TT, Ntr, byrow = FALSE)
        Y.fe.bar <- Y.fe.bar + xi
        if (boot == FALSE) {
            xi.r0 <- est.co.fect$xi
            U.tr.r0 <- U.tr.r0 - matrix(c(xi.r0), TT, Ntr, byrow = FALSE)
            Y.fe.bar.r0 <- Y.fe.bar.r0 + xi.r0
        }
    }

    ## Subtract gamma for treated (Layer 1)
    if (!is.null(est.co.best$gamma) && length(est.co.best$gamma) > 0) {
        for (k_g in seq_along(est.co.best$gamma)) {
            gamma.fit.tr.k <- .reconstruct_gamma_fit(
                est.co.best$gamma[[k_g]], X.Z.tr, Zgamma.id[[k_g]])
            U.tr <- U.tr - gamma.fit.tr.k
        }
    }

    ## Subtract Type-B extra FE for treated (Layer 1)
    if (length(typeB_idx) > 0) {
        typeB.fit.tr <- .extract_and_apply_typeB_fe(
            est.co.best, X.co, X.extra.FE.co.fit, X.extra.FE.tr,
            co_sets, typeB_idx, X.Z.co, X.gamma.co, X.Q.co, X.kappa.co,
            Zgamma.id, kappaQ.id,
            TT, Nco, Ntr, p, r.cv, force)
        U.tr <- U.tr - typeB.fit.tr
    }

    ## Layer 2: estimate alpha, kappa, Type-A FE, lambda from pre-treatment
    ## Save Layer 1 residuals (before any Layer 2 subtractions)
    U.tr.L1 <- U.tr

    ## --- Helper: compute alpha (Ntr x 1) from current residuals ---
    .estimate_alpha <- function(U.cur) {
        if (!force %in% c(1, 3)) return(matrix(0, Ntr, 1))
        if (max(T0) == T0.min & pre.block) {
            return(as.matrix(colMeans(U.cur[1:T0.min, , drop = FALSE])))
        } else {
            U.pre.v <- as.vector(U.cur)[which(pre.v == 1)]
            U.pre.l <- split(U.pre.v, id.tr.pre.v)
            return(as.matrix(sapply(U.pre.l, mean)))
        }
    }

    ## --- Helper: estimate lambda fit (TT x Ntr) from residuals ---
    ## When force %in% c(1,3), F.hat.aug includes intercept column;
    ## alpha is embedded as the last column of lambda.
    ## Returns list(fit = TT x Ntr, lambda = Ntr x ncol(F.hat.aug))
    .estimate_lambda_fit <- function(U.cur, F.hat.aug) {
        ncol_f <- ncol(F.hat.aug)
        if (max(T0) == T0.min & pre.block) {
            F.pre <- F.hat.aug[1:T0.min, , drop = FALSE]
            U.pre <- as.matrix(U.cur[1:T0.min, ])
            lam <- try(solve(t(F.pre) %*% F.pre) %*% t(F.pre) %*% U.pre,
                       silent = TRUE)
            if ("try-error" %in% class(lam)) {
                return(list(fit = matrix(0, TT, Ntr),
                            lambda = matrix(0, Ntr, ncol_f), ok = FALSE))
            }
        } else if (pre.block) {
            lam <- try(as.matrix(sapply(seq_len(Ntr), function(j) {
                pre_t <- which(pre[, j])
                F.pre <- as.matrix(F.hat.aug[pre_t, , drop = FALSE])
                solve(t(F.pre) %*% F.pre) %*% t(F.pre) %*% U.cur[pre_t, j]
            })), silent = TRUE)
            if ("try-error" %in% class(lam)) {
                return(list(fit = matrix(0, TT, Ntr),
                            lambda = matrix(0, Ntr, ncol_f), ok = FALSE))
            }
            if (ncol_f == 1) lam <- t(lam)
        } else {
            lam <- matrix(NA, ncol_f, Ntr)
            test <- try(
                for (i.tr in which(T0 > 0)) {
                    F.pre <- as.matrix(F.hat.aug[time.pre[[i.tr]], , drop = FALSE])
                    lam[, i.tr] <- solve(t(F.pre) %*% F.pre) %*%
                        t(F.pre) %*% as.matrix(U.cur[time.pre[[i.tr]], i.tr])
                }, silent = TRUE)
            if ("try-error" %in% class(test)) {
                return(list(fit = matrix(0, TT, Ntr),
                            lambda = matrix(0, Ntr, ncol_f), ok = FALSE))
            }
        }
        lam_mat <- t(lam)  ## Ntr x ncol_f
        fit <- F.hat.aug %*% t(lam_mat)  ## TT x Ntr
        return(list(fit = fit, lambda = lam_mat, ok = TRUE))
    }

    has_alpha  <- force %in% c(1, 3)
    has_factor <- r.cv > 0
    alpha.tr   <- matrix(0, Ntr, 1)
    lambda.tr  <- NULL

    ## The factors, with a last column of ones for the unit effects: these are
    ## then the last loading.
    F.hat.aug <- NULL
    if (has_factor) {
        F.hat.aug <- as.matrix(est.co.best$factor)
        if (has_alpha) F.hat.aug <- cbind(F.hat.aug, rep(1, TT))
    }

    if (own.terms) {
        result <- .fect_treated_fit(
            U.tr.L1, pre, if (has_factor) F.hat.aug else if (has_alpha) matrix(1, TT, 1),
            own.trends, own.labels)
    } else if (has_factor) {
        result <- .estimate_lambda_fit(U.tr.L1, F.hat.aug)
    } else if (has_alpha) {
        alpha.tr <- .estimate_alpha(U.tr.L1)
        result <- list(fit = matrix(alpha.tr, TT, Ntr, byrow = TRUE), ok = TRUE)
    } else {
        result <- list(fit = matrix(0, TT, Ntr), ok = TRUE)
    }
    if (has_factor && !result$ok) {
        stop(sprintf("The treated units' factor loadings cannot be estimated: the estimated factors are collinear over the pre-treatment periods (too few distinct control units or pre-treatment periods for r = %d). Try a smaller r.", r.cv), call. = FALSE)
    }
    if (has_factor || own.terms) {
        if (has_alpha) alpha.tr <- result$lambda[, r.cv + 1, drop = FALSE]
        if (has_factor) lambda.tr <- result$lambda[, seq_len(r.cv), drop = FALSE]
    }

    ## Final residual = treatment effect
    eff <- U.tr <- U.tr.L1 - result$fit

    lambda.co <- if (has_factor) est.co.best$lambda else NULL

    ## Implied weights
    if (has_factor && boot == 0 && !is.null(lambda.tr)) {
        wgt.implied <- .fect_nt_implied_weights(est.co.best$lambda, lambda.tr)
    }

    ## The fit without factors, the baseline of the equivalence test. Before 2.5.4
    ## it left out the terms on Z and Q and the extra effects of the treated units.
    if (boot == FALSE && r.cv > 0) {
        for (k_g in seq_along(est.co.fect$gamma)) {
            U.tr.r0 <- U.tr.r0 - .reconstruct_gamma_fit(
                est.co.fect$gamma[[k_g]], X.Z.tr, Zgamma.id[[k_g]])
        }
        if (length(typeB_idx) > 0) {
            U.tr.r0 <- U.tr.r0 - .extract_and_apply_typeB_fe(
                est.co.fect, X.co, X.extra.FE.co.fit, X.extra.FE.tr,
                co_sets, typeB_idx, X.Z.co, X.gamma.co, X.Q.co, X.kappa.co,
                Zgamma.id, kappaQ.id,
                TT, Nco, Ntr, p, 0, force)
        }
    }
    if (boot == FALSE && own.terms) {
        U.tr.r0 <- U.tr.r0 - .fect_treated_fit(
            U.tr.r0, pre, if (has_alpha) matrix(1, TT, 1), own.trends, own.labels)$fit
    } else if (force %in% c(1, 3)) {
        if (boot == FALSE) {
            if ((max(T0) == T0.min) & pre.block) {
                alpha.tr.r0 <- as.matrix(colMeans(as.matrix(U.tr.r0[1:T0.min, ])))
            } else {
                U.tr.pre.v.r0 <- as.vector(U.tr.r0)[which(pre.v == 1)]
                U.tr.pre.r0 <- split(U.tr.pre.v.r0, id.tr.pre.v)
                alpha.tr.r0 <- as.matrix(sapply(U.tr.pre.r0, mean))
            }
            U.tr.r0 <- U.tr.r0 - matrix(alpha.tr.r0, TT, Ntr, byrow = TRUE)
        }
    }
    if (boot == FALSE) {
        eff.r0 <- if (r.cv == 0) eff else U.tr.r0
    }

    fit.tr <- as.matrix(Y.tr - eff) ## also where the outcome is missing (Y.tr is 0)
    if (0 %in% I.tr) {
        eff[which(I.tr == 0)] <- 0
        if (boot == FALSE) {
            eff.r0[which(I.tr == 0)] <- 0
        }
    }

  } ## end of method bifurcation

    ## -------------------------------##
    ## Summarize
    ## -------------------------------##

    ## counterfactuals for treated units
    Y.ct.tr <- as.matrix(Y.tr - eff)
    Y.ct.co <- Y.co - est.co.best$residuals
    # print(Y.ct.co)
    Y.ct <- Y
    Y.ct[, tr] <- Y.ct.tr
    Y.ct[, co] <- Y.ct.co

    if (boot == FALSE) {
        Y.ct.tr.r0 <- as.matrix(Y.tr - eff.r0)
        Y.ct.co.r0 <- Y.co - est.co.fect$residuals
        Y.ct.r0 <- Y
        Y.ct.r0[, tr] <- Y.ct.tr.r0
        Y.ct.r0[, co] <- Y.ct.co.r0
    }

    ## we first adjustment for normalization
    if (!is.null(norm.para)) {
        Y <- Y * norm.para[1]
        ## variance of the error term
        ## the IC from the normalized sigma2, before it is overwritten
        ## (before 2.4.7 the two logs cancelled: the IC stayed on the
        ## normalized scale)
        sigma2 <- est.co.best$sigma2 * (norm.para[1]^2)
        IC <- est.co.best$IC <- est.co.best$IC - log(est.co.best$sigma2) + log(sigma2)
        est.co.best$sigma2 <- sigma2
        PC <- est.co.best$PC <- est.co.best$PC * (norm.para[1]^2)

        ## output of estimates
        mu <- est.co.best$mu <- est.co.best$mu * norm.para[1]
        if (r.cv > 0) {
            est.co.best$lambda <- est.co.best$lambda * norm.para[1]
            lambda.tr <- lambda.tr * norm.para[1]
            ## singular values of E E' / (N T): the square of the scale
            ## (before 2.4.7 multiplied by sd(Y) once)
            est.co.best$VNT <- est.co.best$VNT * (norm.para[1]^2)
        }
        if (force %in% c(1, 3)) {
            est.co.best$alpha <- est.co.best$alpha * norm.para[1]
            alpha.tr <- alpha.tr * norm.para[1]
        }
        if (force %in% c(2, 3)) {
            xi <- est.co.best$xi <- est.co.best$xi * norm.para[1]
        }
        est.co.best$residuals <- est.co.best$residuals * norm.para[1]
        ## gamma (coefficients on Z) and kappa (loadings on Q): Z and Q are
        ## not divided by sd(Y), so the fit returns them on the Y / sd(Y)
        ## scale
        if (length(est.co.best$gamma) > 0) {
            est.co.best$gamma <- lapply(est.co.best$gamma, function(g) g * norm.para[1])
        }
        if (length(est.co.best$kappa) > 0) {
            est.co.best$kappa <- lapply(est.co.best$kappa, function(k) k * norm.para[1])
        }
        ## the balanced control solver returns no fit; NULL * sd(Y) would
        ## add an empty one (before 2.4.7 est$fit was numeric(0) then)
        if (!is.null(est.co.best$fit)) {
            est.co.best$fit <- est.co.best$fit * norm.para[1]
        }
        if (boot == FALSE && !is.null(est.co.fect$fit)) {
            est.co.fect$fit <- est.co.fect$fit * norm.para[1]
        }
        ## a variance (before 2.4.7 multiplied by sd(Y) once, so the default
        ## equivalence threshold 0.36 * sqrt(sigma2.fect) was too small by
        ## sqrt(sd(Y)))
        est.co.fect$sigma2 <- est.co.fect$sigma2 * (norm.para[1]^2)

        # estimated counterfactual
        Y.tr <- Y.tr * norm.para[1]
        Y.co <- Y.co * norm.para[1]

        Y.ct <- Y.ct * norm.para[1]
        Y.ct.tr <- Y.ct.tr * norm.para[1]
        Y.ct.co <- Y.ct.co * norm.para[1]
        eff <- eff * norm.para[1]

        if (boot == FALSE) {
            Y.ct.r0 <- Y.ct.r0 * norm.para[1]
            Y.ct.tr.r0 <- Y.ct.tr.r0 * norm.para[1]
            Y.ct.co.r0 <- Y.ct.co.r0 * norm.para[1]
            eff.r0 <- eff.r0 * norm.para[1]
        }
    }

    ## 0. relevant parameters
    IC <- est.co.best$IC
    sigma2 <- est.co.best$sigma2
    PC <- est.co.best$PC
    loglikelihood <- NULL

    if (p > 0) {
        na.pos <- is.nan(est.co.best$beta)
        beta <- est.co.best$beta
        if (sum(na.pos) > 0) {
            beta[na.pos] <- NA
        }
    } else {
        beta <- NA
    }

    tr.unit <- tr
    ## 1. estimated att and counterfactuals
    if (boot == FALSE) {
        Y.ct.equiv <- Y.ct.r0
    } else {
        Y.ct.equiv <- NULL
    }

    eff <- Y - Y.ct

    missing.index <- which(is.na(eff))
    if (length(missing.index) > 0) {
        I[missing.index] <- 0
        II[missing.index] <- 0
    }
    if (0 %in% I) {
        eff[which(I == 0)] <- NA
    }

    ## the effects of a treated unit without pre-treatment outcomes
    eff[is.nan(eff)] <- NA

    ## From here on D is the treatment itself, so that the averages take the
    ## treated cells only. They differ when treatment switches off: D.ever is
    ## 1 in the periods after it, too.
    D.ever <- D
    D <- D.obs

    complete.index <- which(!is.na(eff))
    att.avg <- sum(eff[complete.index] * D[complete.index]) / (sum(D[complete.index]))
    marginal <- NULL

    att.avg.balance <- NA
    if (!is.null(balance.period)) {
        complete.index2 <- which(!is.na(T.on.balance) & !is.na(eff))
        att.avg.balance <- sum(eff[complete.index2] * D[complete.index2]) / (sum(D[complete.index2]))
    }

    # weighted effect
    att.avg.W <- NA
    if (!is.null(W)) {
        att.avg.W <- sum(eff[complete.index] * D[complete.index] * W[complete.index]) / (sum(D[complete.index] * W[complete.index]))
    }

    ## att.avg.unit
    tr.pos <- which(apply(D, 2, sum) > 0)
    att.unit <- sapply(1:length(tr.pos), function(vec) {
        ## the unit's observed cells only: eff is NA where the outcome is
        ## missing (before 2.4.7 one such cell made the unit NA, so it was
        ## left out, and att.avg.unit was NaN when every treated unit had one)
        ok <- !is.na(eff[, tr.pos[vec]])
        d <- sum(D[ok, tr.pos[vec]])
        if (d > 0) {
            return(sum(eff[ok, tr.pos[vec]] * D[ok, tr.pos[vec]]) / d)
        } else {
            return(NA)
        }
    })
    att.avg.unit <- mean(att.unit, na.rm = TRUE)

    equiv.att.avg <- eff.equiv <- NULL
    if (boot == FALSE) {
        eff.equiv <- Y - Y.ct.equiv
        if (0 %in% I) {
            eff.equiv[which(I == 0)] <- NA
        }
        complete.index <- which(!is.na(eff.equiv))
        equiv.att.avg <- sum(eff.equiv[complete.index] * D[complete.index]) / (sum(D[complete.index]))
    }

    ## 2. rmse for treated units' observations under control
    if (binary == 0) {
        tr <- which(apply(D, 2, sum) > 0)
        ## the cells before treatment, on which the loadings are fitted
        tr.co <- which((as.matrix(1 - D.ever[, tr]) * as.matrix(II[, tr])) == 1)
        eff.tr <- as.matrix(eff[, tr])
        v.eff.tr <- eff.tr[tr.co]
        rmse <- sqrt(mean(v.eff.tr^2, na.rm = TRUE))
    }

    ## 3. unbalanced output
    ## Y.ct.full: the fitted values in every cell, with the covariates at 0
    ## where the outcome is missing, as for the other fits. Before 2.5.4 such
    ## a cell of a treated unit held 0, and with factors the never-treated
    ## units' columns held only the factor part.
    Y.ct.full <- Y.ct
    Y.ct.full[, tr.unit] <- fit.tr * (if (is.null(norm.para)) 1 else norm.para[1])
    if (is.matrix(est.co.best$fit) && identical(dim(est.co.best$fit), dim(Y.ct.co))) {
        ## (the solver for complete panels returns no fit, and has no gaps)
        Y.ct.full[, co] <- est.co.best$fit
    }
    res.full <- Y - Y.ct
    if (0 %in% I) {
        eff[which(I == 0)] <- NA
        Y.ct[which(I == 0)] <- NA
    }
    if (binary == FALSE) {
        res.full[which(II == 0)] <- NA
    }


    ## 4. dynamic effects
    t.on <- c(T.on)
    eff.v <- c(eff) ## a vector
    eff.equiv.v <- NULL
    if (binary == FALSE && boot == FALSE) {
        eff.equiv.v <- c(eff.equiv)
    }

    rm.pos1 <- which(is.na(eff.v))
    rm.pos2 <- which(is.na(t.on))

    eff.v.use1 <- eff.v
    t.on.use <- t.on
    n.on.use <- rep(1:N, each = TT)

    if (NA %in% eff.v | NA %in% t.on) {
        eff.v.use1 <- eff.v[-c(rm.pos1, rm.pos2)]
        t.on.use <- t.on[-c(rm.pos1, rm.pos2)]
        n.on.use <- n.on.use[-c(rm.pos1, rm.pos2)]
        if (binary == FALSE && boot == FALSE) {
            eff.equiv.v <- eff.equiv.v[-c(rm.pos1, rm.pos2)]
        }
    }

    pre.pos <- which(t.on.use <= 0)
    eff.pre <- cbind(eff.v.use1[pre.pos], t.on.use[pre.pos], n.on.use[pre.pos])
    colnames(eff.pre) <- c("eff", "period", "unit")

    pre.sd <- eff.pre.equiv <- NULL
    if (binary == FALSE && boot == FALSE) {
        eff.pre.equiv <- cbind(eff.equiv.v[pre.pos], t.on.use[pre.pos], n.on.use[pre.pos])
        colnames(eff.pre.equiv) <- c("eff.equiv", "period", "unit")

        pre.sd <- tapply(eff.pre.equiv[, 1], eff.pre.equiv[, 2], sd)
        pre.sd <- cbind(pre.sd, sort(unique(eff.pre.equiv[, 2])), table(eff.pre.equiv[, 2]))
        colnames(pre.sd) <- c("sd", "period", "count")
    }

    time.on <- sort(unique(t.on.use))
    att.on <- as.numeric(tapply(eff.v.use1, t.on.use, mean)) ## NA already removed
    count.on <- as.numeric(table(t.on.use))

    if (!is.null(time.on.seq)) {
        count.on.med <- att.on.med <- rep(NA, length(time.on.seq))
        att.on.med[which(time.on.seq %in% time.on)] <- att.on
        count.on.med[which(time.on.seq %in% time.on)] <- count.on
        att.on <- att.on.med
        count.on <- count.on.med
        time.on <- time.on.seq
    }

    if (!is.null(W)) {
        W.v <- c(W)
        rm.pos.W <- which(is.na(W))
        if (NA %in% eff.v | NA %in% t.on | NA %in% W.v) {
            eff.v.use.W <- eff.v[-c(rm.pos1, rm.pos2, rm.pos.W)]
            W.v.use <- W.v[-c(rm.pos1, rm.pos2, rm.pos.W)]
            t.on.use.W <- t.on[-c(rm.pos1, rm.pos2, rm.pos.W)]
            n.on.use.W <- n.on.use[-c(rm.pos1, rm.pos2, rm.pos.W)]
        } else {
            eff.v.use.W <- eff.v.use1
            t.on.use.W <- t.on.use
            n.on.use.W <- n.on.use
            W.v.use <- W.v
        }
        time.on.W <- sort(unique(t.on.use.W))
        att.on.sum.W <- as.numeric(tapply(eff.v.use.W * W.v.use, t.on.use.W, sum)) ## NA already removed
        W.on.sum <- as.numeric(tapply(W.v.use, t.on.use.W, sum))
        att.on.W <- att.on.sum.W / W.on.sum
        count.on.W <- as.numeric(table(t.on.use.W))

        if (!is.null(time.on.seq.W)) {
            att.on.sum.med.W <- W.on.sum.med <- count.on.med.W <- att.on.med.W <- rep(NA, length(time.on.seq.W))
            att.on.sum.med.W[which(time.on.seq.W %in% time.on.W)] <- att.on.sum.W
            att.on.med.W[which(time.on.seq.W %in% time.on.W)] <- att.on.W
            count.on.med.W[which(time.on.seq.W %in% time.on.W)] <- count.on.W
            W.on.sum.med[which(time.on.seq.W %in% time.on.W)] <- W.on.sum
            att.on.sum.W <- att.on.sum.med.W
            att.on.W <- att.on.med.W
            count.on.W <- count.on.med.W
            time.on.W <- time.on.seq.W
            W.on.sum <- W.on.sum.med
        }
    } else {
        att.on.sum.med.W <- att.on.sum.W <- count.on.med.W <- att.on.med.W <- W.on.sum.med <- att.on.W <- count.on.W <- time.on.W <- W.on.sum <- NULL
    }

    ## 4.2 balance effect
    balance.att <- NULL
    if (!is.null(balance.period)) {
        t.on.balance <- c(T.on.balance)
        rm.pos4 <- which(is.na(t.on.balance))
        t.on.balance.use <- t.on.balance

        if (NA %in% eff.v | NA %in% t.on.balance) {
            eff.v.use3 <- eff.v[-c(rm.pos1, rm.pos4)]
            t.on.balance.use <- t.on.balance[-c(rm.pos1, rm.pos4)]
        }

        balance.time <- sort(unique(t.on.balance.use))
        balance.att <- as.numeric(tapply(eff.v.use3, t.on.balance.use, mean)) ## NA already removed
        balance.count <- as.numeric(table(t.on.balance.use))

        if (!is.null(time.on.balance.seq)) {
            balance.att.med <- rep(NA, length(time.on.balance.seq))
            balance.count.med <- rep(0, length(time.on.balance.seq))
            balance.att.med[which(time.on.balance.seq %in% balance.time)] <- balance.att
            if (length(balance.count) > 0) {
                balance.count.med[which(time.on.balance.seq %in% balance.time)] <- balance.count
            }
            balance.count <- balance.count.med
            balance.att <- balance.att.med
            balance.time <- time.on.balance.seq
        }

        # placebo for balanced samples
        if (!is.null(placebo.period) && placeboTest == 1) {
            if (length(placebo.period) == 1) {
                balance.placebo.pos <- which(balance.time == placebo.period)
                balance.att.placebo <- balance.att[balance.placebo.pos]
            } else {
                balance.placebo.pos <- which(balance.time >= placebo.period[1] & balance.time <= placebo.period[2])
                balance.att.placebo <- .range_average(balance.att[balance.placebo.pos], balance.count[balance.placebo.pos])
            }
        }
    }

    ## 5. placebo effect, if placeboTest == 1
    if (!is.null(placebo.period) && placeboTest == 1) {
        if (length(placebo.period) == 1) {
            placebo.pos <- which(time.on == placebo.period)
            att.placebo <- att.on[placebo.pos]
        } else {
            placebo.pos <- which(time.on >= placebo.period[1] & time.on <= placebo.period[2])
            att.placebo <- .range_average(att.on[placebo.pos], count.on[placebo.pos])
        }

        if (!is.null(W)) {
            if (length(placebo.period) == 1) {
                placebo.pos.W <- which(time.on.W == placebo.period)
                att.placebo.W <- att.on.W[placebo.pos.W]
            } else {
                placebo.pos.W <- which(time.on.W >= placebo.period[1] & time.on.W <= placebo.period[2])
                att.placebo.W <- .range_ratio(att.on.sum.W[placebo.pos.W], W.on.sum[placebo.pos.W])
            }
        }
    }

    ## 6. switch-off effects
    eff.off.equiv <- off.sd <- eff.off <- NULL
    if (hasRevs == 1) {
        t.off <- c(T.off)
        rm.pos3 <- which(is.na(t.off))
        eff.v.use2 <- eff.v
        t.off.use <- t.off
        if (NA %in% eff.v | NA %in% t.off) {
            eff.v.use2 <- eff.v[-c(rm.pos1, rm.pos3)]
            t.off.use <- t.off[-c(rm.pos1, rm.pos3)]
        }

        off.pos <- which(t.off.use > 0)
        eff.off <- cbind(eff.v.use2[off.pos], t.off.use[off.pos], n.on.use[off.pos])
        colnames(eff.off) <- c("eff", "period", "unit")

        if (binary == FALSE && boot == FALSE) {
            eff.off.equiv <- cbind(eff.equiv.v[off.pos], t.off.use[off.pos], n.on.use[off.pos])
            colnames(eff.off.equiv) <- c("off.equiv", "period", "unit")

            off.sd <- tapply(eff.off.equiv[, 1], eff.off.equiv[, 2], sd)
            off.sd <- cbind(off.sd, sort(unique(eff.off.equiv[, 2])), table(eff.off.equiv[, 2]))
            colnames(off.sd) <- c("sd", "period", "count")
        }

        time.off <- sort(unique(t.off.use))

        att.off <- as.numeric(tapply(eff.v.use2, t.off.use, mean)) ## NA already removed
        count.off <- as.numeric(table(t.off.use))

        if (!is.null(time.off.seq)) {
            count.off.med <- att.off.med <- rep(NA, length(time.off.seq))
            att.off.med[which(time.off.seq %in% time.off)] <- att.off
            count.off.med[which(time.off.seq %in% time.off)] <- count.off
            att.off <- att.off.med
            count.off <- count.off.med
            time.off <- time.off.seq
        }

        if (!is.null(W)) {
            if (NA %in% eff.v | NA %in% t.off | NA %in% W.v) {
                eff.v.use2.W <- eff.v[-c(rm.pos1, rm.pos3, rm.pos.W)]
                W.v.use2 <- W.v[-c(rm.pos1, rm.pos3, rm.pos.W)]
                t.off.use.W <- t.off[-c(rm.pos1, rm.pos3, rm.pos.W)]
            } else {
                eff.v.use2.W <- eff.v.use2
                t.off.use.W <- t.off.use
                W.v.use2 <- W.v
            }

            time.off.W <- sort(unique(t.off.use.W))
            att.off.sum.W <- as.numeric(tapply(eff.v.use2.W * W.v.use2, t.off.use.W, sum))
            W.off.sum <- as.numeric(tapply(W.v.use2, t.off.use.W, sum))
            att.off.W <- att.off.sum.W / W.off.sum ## NA already removed
            count.off.W <- as.numeric(table(t.off.use.W))

            if (!is.null(time.off.seq.W)) {
                att.off.sum.med.W <- W.off.sum.med <- count.off.med.W <- att.off.med.W <- rep(NA, length(time.off.seq.W))
                att.off.sum.med.W[which(time.off.seq.W %in% time.off.W)] <- att.off.sum.W
                att.off.med.W[which(time.off.seq.W %in% time.off.W)] <- att.off.W
                count.off.med.W[which(time.off.seq.W %in% time.off.W)] <- count.off.W
                W.off.sum.med[which(time.off.seq.W %in% time.off.W)] <- W.off.sum
                att.off.sum.W <- att.off.sum.med.W
                att.off.W <- att.off.med.W
                count.off.W <- count.off.med.W
                time.off.W <- time.off.seq.W
                W.off.sum <- W.off.sum.med
            }
        } else {
            W.off.sum.med <- W.off.sum <- att.off.sum.W <- att.off.sum.med.W <- count.off.med.W <- att.off.med.W <- count.off.med.W <- att.off.W <- count.off.W <- time.off.W <- NULL
        }
    }

    ## 7. carryover effects
    if (!is.null(carryover.period) && carryoverTest == 1 && hasRevs == 1) {
        ## construct att.carryover
        ## eff is derived from eff.v
        ## period and Num.Units are derived from T.off
        if (length(carryover.period) == 1) {
            carryover.pos <- which(time.off == carryover.period)
            att.carryover <- att.off[carryover.pos]
        } else {
            carryover.pos <- which(time.off >= carryover.period[1] & time.off <= carryover.period[2])
            att.carryover <- .range_average(att.off[carryover.pos], count.off[carryover.pos])
        }
        if (!is.null(W)) {
            in.window <- which(time.off.W >= min(carryover.period) & time.off.W <= max(carryover.period))
            att.carryover.W <- .range_ratio(att.off.sum.W[in.window], W.off.sum[in.window])
        }
    }

    ## 9. loess HTE by time
    D.missing <- D
    D.missing[which(D == 0)] <- NA
    eff.calendar <- apply(eff * D.missing, 1, mean, na.rm = TRUE)
    N.calendar <- apply(!is.na(eff * D.missing), 1, sum)
    T.calendar <- c(1:TT)
    if (sum(!is.na(eff.calendar)) > 1) {
        # loess fit
        if (!is.null(calendar.enp.seq)) {
            if (length(calendar.enp.seq) == 1 & is.na(calendar.enp.seq)) {
                calendar.enp.seq <- NULL
            }
        }
        if (is.null(calendar.enp.seq)) {
            loess.fit <- suppressWarnings(try(loess(eff.calendar ~ T.calendar, weights = N.calendar), silent = TRUE))
        } else {
            loess.fit <- suppressWarnings(try(loess(eff.calendar ~ T.calendar, weights = N.calendar, enp.target = calendar.enp.seq), silent = TRUE))
        }
        if ("try-error" %in% class(loess.fit)) {
            eff.calendar.fit <- eff.calendar
            calendar.enp <- NULL
        } else {
            eff.calendar.fit <- eff.calendar
            eff.calendar.fit[which(!is.na(eff.calendar))] <- loess.fit$fit
            calendar.enp <- loess.fit$enp
        }
    } else {
        eff.calendar.fit <- eff.calendar
        calendar.enp <- NULL
    }


    ## 8. cohort effects
    if (!is.null(group)) {
        cohort <- cbind(c(group), c(D), c(eff.v))
        rm.pos <- unique(c(rm.pos1, which(cohort[, 2] == 0)))
        cohort <- cohort[-rm.pos, ]

        g.level <- sort(unique(cohort[, 1]))
        raw.group.att <- as.numeric(tapply(cohort[, 3], cohort[, 1], mean))

        group.att <- rep(NA, length(group.level))
        group.att[which(group.level %in% g.level)] <- raw.group.att

        # by-group dynamic effects
        group.level.name <- names(group.level)

        group.output <- list()
        for (i in c(1:length(group.level))) {
            sub.group <- group.level[i]
            sub.group.name <- group.level.name[i]

            ## by-group dynamic effects
            t.on.sub <- c(T.on[which(group == sub.group)])
            eff.v.sub <- c(eff[which(group == sub.group)]) ## a vector
            rm.pos1.sub <- which(is.na(eff.v.sub))
            rm.pos2.sub <- which(is.na(t.on.sub))
            eff.v.use1.sub <- eff.v.sub
            t.on.use.sub <- t.on.sub
            if (NA %in% eff.v.sub | NA %in% t.on.sub) {
                eff.v.use1.sub <- eff.v.sub[-c(rm.pos1.sub, rm.pos2.sub)]
                t.on.use.sub <- t.on.sub[-c(rm.pos1.sub, rm.pos2.sub)]
            }
            if (length(t.on.use.sub) > 0) {
                time.on.sub <- sort(unique(t.on.use.sub))
                att.on.sub <- as.numeric(tapply(
                    eff.v.use1.sub,
                    t.on.use.sub,
                    mean
                )) ## NA already removed
                count.on.sub <- as.numeric(table(t.on.use.sub))
            } else {
                time.on.sub <- att.on.sub <- count.on.sub <- NULL
            }

            if (!is.null(time.on.seq.group)) {
                count.on.med.sub <- att.on.med.sub <- rep(NA, length(time.on.seq.group[[sub.group.name]]))
                time.on.seq.sub <- time.on.seq.group[[sub.group.name]]
                att.on.med.sub[which(time.on.seq.sub %in% time.on.sub)] <- att.on.sub
                count.on.med.sub[which(time.on.seq.sub %in% time.on.sub)] <- count.on.sub
                att.on.sub <- att.on.med.sub
                count.on.sub <- count.on.med.sub
                time.on.sub <- time.on.seq.sub
            }
            if (length(att.on.sub) == 0) {
                att.on.sub <- NULL
            }
            if (length(time.on.sub) == 0) {
                time.on.sub <- NULL
            }
            if (length(count.on.sub) == 0) {
                count.on.sub <- NULL
            }
            suboutput <- list(
                att.on = att.on.sub,
                time.on = time.on.sub,
                count.on = count.on.sub
            )

            ## placebo effect, if placeboTest == 1
            if (!is.null(placebo.period) && placeboTest == 1) {
                if (length(placebo.period) == 1) {
                    placebo.pos.sub <- which(time.on.sub == placebo.period)
                    if (length(placebo.pos.sub) > 0) {
                        att.placebo.sub <- att.on.sub[placebo.pos.sub]
                    } else {
                        att.placebo.sub <- NULL
                    }
                } else {
                    placebo.pos.sub <- which(time.on.sub >= placebo.period[1] & time.on.sub <= placebo.period[2])
                    if (length(placebo.pos.sub) > 0) {
                        att.placebo.sub <- .range_average(att.on.sub[placebo.pos.sub], count.on.sub[placebo.pos.sub])
                    } else {
                        att.placebo.sub <- NULL
                    }
                }
                if (length(att.placebo.sub) == 0) {
                    att.placebo.sub <- NULL
                }
                suboutput <- c(suboutput, list(att.placebo = att.placebo.sub))
            }

            ## T.off
            if (hasRevs == 1) {
                t.off.sub <- c(T.off[which(group == sub.group)])
                rm.pos3.sub <- which(is.na(t.off.sub))
                eff.v.use2.sub <- eff.v.sub
                t.off.use.sub <- t.off.sub
                if (NA %in% eff.v.sub | NA %in% t.off.sub) {
                    eff.v.use2.sub <- eff.v.sub[-c(rm.pos1.sub, rm.pos3.sub)]
                    t.off.use.sub <- t.off.sub[-c(rm.pos1.sub, rm.pos3.sub)]
                }
                if (length(t.off.use.sub) > 0) {
                    time.off.sub <- sort(unique(t.off.use.sub))
                    att.off.sub <- as.numeric(tapply(eff.v.use2.sub, t.off.use.sub, mean)) ## NA already removed
                    count.off.sub <- as.numeric(table(t.off.use.sub))
                } else {
                    time.off.sub <- att.off.sub <- count.off.sub <- NULL
                }

                if (!is.null(time.off.seq.group)) {
                    count.off.med.sub <- att.off.med.sub <- rep(NA, length(time.off.seq.group[[sub.group.name]]))
                    time.off.seq.sub <- time.off.seq.group[[sub.group.name]]
                    att.off.med.sub[which(time.off.seq.sub %in% time.off.sub)] <- att.off.sub
                    count.off.med.sub[which(time.off.seq.sub %in% time.off.sub)] <- count.off.sub
                    att.off.sub <- att.off.med.sub
                    count.off.sub <- count.off.med.sub
                    time.off.sub <- time.off.seq.sub
                }
                if (length(att.off.sub) == 0) {
                    att.off.sub <- NULL
                }
                if (length(time.off.sub) == 0) {
                    time.off.sub <- NULL
                }
                if (length(count.off.sub) == 0) {
                    count.off.sub <- NULL
                }
                suboutput <- c(suboutput, list(
                    att.off = att.off.sub,
                    count.off = count.off.sub,
                    time.off = time.off.sub
                ))

                if (!is.null(carryover.period) && carryoverTest == 1) {
                    if (length(carryover.period) == 1) {
                        carryover.pos.sub <- which(time.off.sub == carryover.period)
                        if (length(carryover.pos.sub) > 0) {
                            att.carryover.sub <- att.off.sub[carryover.pos.sub]
                        } else {
                            att.carryover.sub <- NULL
                        }
                    } else {
                        carryover.pos.sub <- which(time.off.sub >= carryover.period[1] & time.off.sub <= carryover.period[2])
                        if (length(carryover.pos.sub) > 0) {
                            att.carryover.sub <- .range_average(att.off.sub[carryover.pos.sub], count.off.sub[carryover.pos.sub])
                        } else {
                            att.carryover.sub <- NULL
                        }
                    }
                    if (length(att.carryover.sub) == 0) {
                        att.carryover.sub <- NULL
                    }
                    suboutput <- c(suboutput, list(att.carryover = att.carryover.sub))
                }
            }
            group.output[[sub.group.name]] <- suboutput
        }
    }

    ## Preserve method regardless of r.cv: the bootstrap dispatcher in fect_boot
    ## has branches for gsynth/ife/mc/cfe but not for "fe", so relabelling to
    ## "fe" when r.cv == 0 caused stop("Unsupported bootstrap method: fe") whenever
    ## CV selected the two-way FE model. The gsynth/cfe branches already handle
    ## r = 0 correctly on the estimation side (inside fect_nevertreated itself).
    if (method == "cfe") {
        method <- "cfe"
    } else {
        method <- "gsynth"
    }

    ## -------------------------------##
    ##            Storage            ##
    ## -------------------------------##
    out <- list(
        ## main results
        method = method,
        Y.ct = Y.ct,
        Y.tr.cnt = Y.ct.tr,
        Y.ct.cnt = Y.ct.co,
        Y.ct.full = Y.ct.full,
        Y = Y,
        D = D,
        X = X, ## the covariate values, as the other estimators return them
        tr = tr,
        co = co,
        eff = eff,
        eff.tr = eff[, tr],
        I = I,
        II = II,
        att.avg = att.avg,
        att.avg.unit = att.avg.unit,
        ## supporting
        force = force,
        T = TT,
        N = N,
        Ntr = Ntr,
        Nco = Nco,
        p = p,
        r.cv = r.cv,
        IC = IC,
        beta = beta,
        est = est.co.best,
        mu = est.co.best$mu,
        niter = est.co.best$niter,
        validX = validX,
        validF = validF,
        time = time.on,
        att = att.on,
        count = count.on,
        eff.calendar = eff.calendar,
        N.calendar = N.calendar,
        eff.calendar.fit = eff.calendar.fit,
        eff.pre = eff.pre,
        eff.pre.equiv = eff.pre.equiv,
        pre.sd = pre.sd,
        gamma = est.co.best$gamma,
        kappa = est.co.best$kappa
    )


    out <- c(out, list(
        PC = PC,
        sigma2 = sigma2,
        sigma2.fect = est.co.fect$sigma2,
        res = est.co.best$residuals,
        res.full = res.full,
        rmse = rmse
    ))


    if (hasRevs == 1) {
        out <- c(out, list(
            time.off = time.off,
            att.off = att.off,
            count.off = count.off,
            eff.off = eff.off,
            eff.off.equiv = eff.off.equiv,
            off.sd = off.sd
        ))
    }
    ## Include CV.out in the return list when cross-validation was performed,
    ## with the fold standard errors the cv.rule used (CV.out.se; #167).
    if (exists("CV.out", inherits = FALSE)) {
        out <- c(out, list(CV.out = CV.out))
        if (exists("CV.out.se", inherits = FALSE)) {
            out <- c(out, list(CV.out.se = .fect_cv_se_table(CV.out.se)))
        }
    }

    if (r.cv > 0) {
        lambda.co <- as.matrix(est.co.best$lambda)
        rownames(lambda.co) <- co
        rownames(lambda.tr) <- tr
        out <- c(out, list(
            factor = as.matrix(est.co.best$factor),
            lambda.co = as.matrix(lambda.co),
            lambda.tr = as.matrix(lambda.tr)
        ))
        ## included only when the weights could be computed
        if (boot == 0 && !is.null(wgt.implied)) {
            out <- c(out, list(wgt.implied = wgt.implied))
        }
        if (exists("use_bounded", inherits = FALSE) && isTRUE(use_bounded)) {
            out <- c(out, list(
                loading.bound       = "simplex",
                gamma.loading       = gamma_use,
                loading.proj.resid  = loading.proj.resid
            ))
        } else {
            out <- c(out, list(loading.bound = loading.bound))
        }
    }

    if (force == 1) {
        out <- c(out, list(
            alpha.tr = alpha.tr,
            alpha.co = est.co.best$alpha
        ))
    } else if (force == 2) {
        out <- c(out, list(xi = est.co.best$xi))
    } else if (force == 3) {
        out <- c(out, list(
            alpha.tr = alpha.tr,
            alpha.co = est.co.best$alpha,
            xi = est.co.best$xi
        ))
    }

    if (!is.null(placebo.period) && placeboTest == 1) {
        out <- c(out, list(att.placebo = att.placebo))
    }

    if (!is.null(W)) {
        out <- c(out, list(
            W = W,
            att.avg.W = att.avg.W,
            att.on.sum.W = att.on.sum.W,
            att.on.W = att.on.W,
            count.on.W = count.on.W,
            time.on.W = time.on.W,
            W.on.sum = W.on.sum
        ))
        if (hasRevs == 1) {
            out <- c(out, list(
                att.off.sum.W = att.off.sum.W,
                att.off.W = att.off.W,
                count.off.W = count.off.W,
                time.off.W = time.off.W,
                W.off.sum = W.off.sum
            ))
        }
        if (!is.null(placebo.period) && placeboTest == 1) {
            out <- c(out, list(att.placebo.W = att.placebo.W))
        }
        if (!is.null(carryover.period) && carryoverTest == 1 && hasRevs == 1) {
            out <- c(out, list(att.carryover.W = att.carryover.W))
        }
    }

    if (!is.null(balance.period)) {
        out <- c(out, list(balance.att = balance.att, balance.time = balance.time, balance.count = balance.count, balance.avg.att = att.avg.balance))
        if (!is.null(placebo.period) && placeboTest == 1) {
            out <- c(out, list(balance.att.placebo = balance.att.placebo))
        }
    }

    if (!is.null(carryover.period) && carryoverTest == 1) {
        out <- c(out, list(att.carryover = att.carryover))
    }

    if (!is.null(group)) {
        out <- c(out, list(
            group.att = group.att,
            group.output = group.output
        ))
    }
    return(out)
}


## ====================================================================
## Cross-validation range helpers (IFE and CFE never-treated blocks)
## ====================================================================

## Largest number of factors the never-treated units can identify: the
## factors are estimated from the Nco control units alone, so at most Nco - 1
## (the rule fect.default() applies to a fixed r: at least r + 1 never-treated
## units).
.fect_nt_r_max <- function(Nco) {
    max(as.integer(Nco) - 1L, 0L)
}

## Message for a cross-validation range cut down to r.max.co. With a single
## never-treated unit (r.max.co = 0) cross-validation is skipped instead, and
## the caller says so.
.fect_nt_cap_message <- function(Nco, r.start, r.max.co) {
    if (r.max.co > 0) {
        message(sprintf(
            "With %d never-treated units at most %d factor(s) can be estimated; cross-validation searches r = %d to %d.",
            Nco, r.max.co, r.start, r.max.co
        ))
    }
    invisible(NULL)
}

## Implied weights of the control units (Xu 2017). The factor part of
## treated unit i's counterfactual, F lambda_i, equals the controls' factor
## parts weighted by w_i = Lco (Lco'Lco)^{-1} lambda_i. So
## W = ginv(t(Lco)) %*% t(Ltr) is Nco x Ntr (column i = treated unit i) and
## satisfies t(Lco) %*% W = t(Ltr). Before 2.4.7 the code used the treated
## units' Gram matrix, Lco (Ltr'Ltr)^{-1} Ltr', which does not rebuild the
## counterfactual. Returns NULL if the pseudo-inverse fails.
.fect_nt_implied_weights <- function(lambda.co, lambda.tr) {
    w <- try(
        MASS::ginv(t(as.matrix(lambda.co))) %*% t(as.matrix(lambda.tr)),
        silent = TRUE
    )
    if (inherits(w, "try-error")) NULL else w
}

## Why cross-validation is skipped when the searched range is r = 0 only.
## Before 2.4.7 every case got the "too few pre-treatment records" message,
## including r = 0 with CV = TRUE.
.fect_nt_no_cv_message <- function(r.end, Nco, capped) {
    if (r.end == 0) {
        "Only one candidate number of factors (r = 0) was given, so cross-validation is skipped and r.cv = 0."
    } else if (isTRUE(capped)) {
        sprintf(
            "With %d never-treated unit%s no factor can be estimated, so cross-validation is skipped and r.cv = 0.",
            Nco, if (Nco == 1) "" else "s"
        )
    } else {
        "Cross validation cannot be performed since available pre-treatment records of treated units are too few. So set r.cv = 0."
    }
}


## ====================================================================
## Helper functions for CFE nevertreated path
## ====================================================================

## Least squares for the treated units' own terms, all at once, on their untreated
## outcomes. (Before 2.5.4 the terms were estimated in turns, each trend as if the
## others were not there, for at most 100 rounds.)
## U: TT x Ntr residuals from the control units' fit
## pre: TT x Ntr, TRUE at the untreated cells to use
## own: TT x m, the regressors with one coefficient per unit (factors, constant), or NULL
## trends: list(group = each unit's kappa group, Q = TT x q)
## labels: TT x Ntr matrices; the cells with the same label share an effect
## Returns fit (TT x Ntr; NA for a unit without untreated outcomes when `own` is
## given), lambda (Ntr x m, the coefficients on `own`), and ok (FALSE when `own`
## is collinear over a unit's untreated periods). With `check` (TT x Ntr, TRUE at
## held-out cells) also `known`, TRUE at those whose fit the cells in `pre`
## determine: another period says nothing about a region's effect in this one.
.fect_treated_fit <- function(U, pre, own, trends, labels, check = NULL) {
    TT <- nrow(U)
    Ntr <- ncol(U)
    known <- check
    m <- NCOL(own) * !is.null(own)
    constant <- m > 0 && all(own[, m] == 1)

    ## alone[[i]]: regressors whose coefficients are unit i's alone; joint[[i]]:
    ## those shared with other units, whose coefficients are number at[[i]]
    alone <- rep(list(if (m > 0) own else matrix(0, TT, 0)), Ntr)
    joint <- rep(list(matrix(0, TT, 0)), Ntr)
    at <- rep(list(integer(0)), Ntr)
    back <- list() ## each unit's trends, to put the constant back that centering moves
    n <- 0L
    for (k in trends) {
        ## a basis of the trends, around their mean when the units' constant, or
        ## labels that lie within the kappa groups, absorb what this moves (also at
        ## the cells to predict: a treated cell can share its label with units of
        ## another kappa group)
        absorb <- constant || any(vapply(labels, function(lab) {
            has <- which(!is.na(lab))
            !anyNA(lab[pre]) &&
                !anyDuplicated(unique(cbind(lab[has], k$group[col(lab)[has]]))[, 1])
        }, logical(1)))
        center <- if (absorb) colMeans(k$Q) else numeric(ncol(k$Q))
        Q <- sweep(k$Q, 2, center)
        size <- sqrt(colSums(Q^2))
        some <- size > 1e-9 * sqrt(colSums(k$Q^2))
        dec <- svd(sweep(Q[, some, drop = FALSE], 2, size[some], "/"))
        keep <- dec$d > 1e-10
        Q <- dec$u[, keep, drop = FALSE]
        mean.of <- drop((center[some] / size[some]) %*% dec$v[, keep, drop = FALSE] %*%
                        diag(1 / dec$d[keep], sum(keep)))
        for (g in split(seq_len(Ntr), k$group)) {
            ## too few outcomes for a loading: none, as for the units of the fit
            if (ncol(Q) == 0 || sum(pre[, g]) <= ncol(k$Q)) {
                ## (a loading that only the held-out cells allow for is not known)
                if (!is.null(check) && sum((pre | check)[, g]) > ncol(k$Q)) known[, g] <- FALSE
                next
            }
            for (i in g) {
                if (length(g) == 1) {
                    cols <- ncol(alone[[i]]) + seq_len(ncol(Q))
                    alone[[i]] <- cbind(alone[[i]], Q)
                    back[[length(back) + 1L]] <- list(i = i, alone = TRUE, cols = cols, mean = mean.of)
                } else {
                    joint[[i]] <- cbind(joint[[i]], Q)
                    at[[i]] <- c(at[[i]], n + seq_len(ncol(Q)))
                    back[[length(back) + 1L]] <- list(i = i, alone = FALSE, cols = n + seq_len(ncol(Q)), mean = mean.of)
                }
            }
            if (length(g) > 1) n <- n + ncol(Q)
        }
    }
    for (lab in labels) {
        level <- unique(stats::na.omit(lab[pre]))
        if (!is.null(check)) known <- known & (is.na(lab) | lab %in% level)
        for (i in seq_len(Ntr)) {
            l <- match(lab[, i], level)
            use <- unique(l[!is.na(l)])
            joint[[i]] <- cbind(joint[[i]], outer(l, use, function(a, b) as.numeric(!is.na(a) & a == b)))
            at[[i]] <- c(at[[i]], n + use)
        }
        n <- n + length(level)
    }

    rows <- lapply(seq_len(Ntr), function(i) which(pre[, i]))
    dec <- lapply(seq_len(Ntr), function(i)
        if (ncol(alone[[i]]) > 0 && length(rows[[i]]) > 0) qr(alone[[i]][rows[[i]], , drop = FALSE]))
    ok <- m == 0 || all(vapply(which(lengths(rows) > 0), function(i)
        qr(own[rows[[i]], , drop = FALSE])$rank == m, logical(1)))

    ## The shared coefficients: least squares on what a unit's own regressors
    ## leave, for one set of units that share coefficients after the other.
    shared <- numeric(n)
    left <- function(i, x) if (is.null(dec[[i]]) || length(x) == 0) x else qr.resid(dec[[i]], x)
    ## spans(x)(z): is each row of z a combination of the rows of x? (`size`: the length of the
    ## columns before anything was taken out of them, so what is left can be
    ## rounding error)
    spans <- function(x, size) {
        size[size == 0] <- 1
        s <- svd(sweep(x, 2, size, "/"), nu = 0)
        v <- s$v[, s$d > 1e-7, drop = FALSE]
        function(z) {
            z <- sweep(z, 2, size, "/")
            rowSums((z - tcrossprod(z %*% v, v))^2) <= 1e-12 * pmax(rowSums(z^2), 1)
        }
    }
    ## what a unit's own regressors leave of its shared ones at its held-out cells
    if (!is.null(check)) {
        rest <- vector("list", Ntr)
        for (i in which(colSums(known) > 0)) {
            at.i <- which(known[, i])
            rest[[i]] <- joint[[i]][at.i, , drop = FALSE]
            if (ncol(alone[[i]]) == 0) next
            if (is.null(dec[[i]])) {
                known[, i] <- FALSE
                next
            }
            a <- alone[[i]][at.i, , drop = FALSE]
            x <- alone[[i]][rows[[i]], , drop = FALSE]
            if (ncol(rest[[i]]) > 0) {
                b <- qr.coef(dec[[i]], joint[[i]][rows[[i]], , drop = FALSE])
                b[is.na(b)] <- 0
                rest[[i]] <- rest[[i]] - a %*% b
            }
            known[at.i, i] <- spans(x, sqrt(colSums(x^2)))(a)
            rest[[i]] <- rest[[i]][known[at.i, i], , drop = FALSE]
        }
    }
    set <- seq_len(Ntr)
    repeat {
        low <- rep(Inf, n)
        for (i in seq_len(Ntr)) low[at[[i]]] <- pmin(low[at[[i]]], set[i])
        new <- vapply(seq_len(Ntr), function(i) min(set[i], low[at[[i]]]), numeric(1))
        if (identical(new, as.numeric(set))) break
        set <- new
    }
    for (g in split(seq_len(Ntr), set)) {
        cols <- unique(unlist(at[g]))
        if (length(cols) == 0) next
        ## A unit has values in few of the columns. The rows of units with the same
        ## ones are first turned into at most one row per column (by QR, which
        ## keeps the least-squares problem), so many units cost little.
        full <- numeric(length(cols))
        x <- y <- list()
        key <- vapply(at[g], function(a) paste(sort(a), collapse = " "), "")
        for (same in split(g, key)) {
            its <- sort(at[[same[1]]])
            z <- lapply(same, function(i) joint[[i]][rows[[i]], order(at[[i]]), drop = FALSE])
            to <- match(its, cols)
            for (v in z) full[to] <- full[to] + colSums(v^2)
            z <- do.call(rbind, Map(left, same, z))
            v <- unlist(lapply(same, function(i) left(i, U[rows[[i]], i])))
            if (nrow(z) > ncol(z)) {
                d <- qr(z, LAPACK = TRUE)
                v <- qr.qty(d, v)[seq_len(ncol(z))]
                z <- qr.R(d)[, order(d$pivot), drop = FALSE]
            }
            wide <- matrix(0, nrow(z), length(cols))
            wide[, to] <- z
            x[[length(x) + 1L]] <- wide
            y[[length(y) + 1L]] <- v
        }
        full <- sqrt(full)
        x <- do.call(rbind, x)
        y <- unlist(y)
        if (!is.null(check)) {
            ask <- g[vapply(rest[g], NROW, integer(1)) > 0]
            if (length(ask) > 0) spanned <- spans(x, full)
            for (i in ask) {
                z <- matrix(0, nrow(rest[[i]]), length(cols))
                z[, match(at[[i]], cols)] <- rest[[i]]
                known[which(known[, i]), i] <- spanned(z)
            }
        }
        size <- sqrt(colSums(x^2))
        use <- which(size > 1e-7 * full) ## the others are absorbed by `alone`
        if (length(use) == 0) next
        b <- qr.coef(qr(sweep(x[, use, drop = FALSE], 2, size[use], "/")), y) / size[use]
        shared[cols[use]] <- ifelse(is.na(b), 0, b)
    }

    fit <- matrix(0, TT, Ntr)
    lambda <- matrix(NA_real_, Ntr, m)
    coefs <- vector("list", Ntr)
    for (i in seq_len(Ntr)) {
        fit[, i] <- joint[[i]] %*% shared[at[[i]]]
        if (ncol(alone[[i]]) == 0) next
        if (is.null(dec[[i]])) {
            fit[, i] <- NA
            next
        }
        b <- qr.coef(dec[[i]], (U[, i] - fit[, i])[rows[[i]]])
        b[is.na(b)] <- 0
        coefs[[i]] <- b
        fit[, i] <- fit[, i] + alone[[i]] %*% b
        if (m > 0) lambda[i, ] <- b[seq_len(m)]
    }
    if (constant) {
        for (b in back) {
            v <- if (b$alone) coefs[[b$i]][b$cols] else shared[b$cols]
            if (length(v) > 0) lambda[b$i, m] <- lambda[b$i, m] - sum(b$mean * v)
        }
    }
    list(fit = fit, lambda = lambda, ok = ok, known = known)
}

## Reconstruct gamma fitted values from the co-estimated gamma
## gamma_coef: TT x n_z_per_gamma matrix from C++ gamma_part(): one row per
## period, equal within a block of periods. (Before 2.5.4 the rows were read as
## one per block, so each block got the coefficients of an early period.)
## X.Z: TT x N x n_z array, the same in every period
## z_cols: integer vector of which Z columns belong to this gamma
## Returns: TT x N matrix
.reconstruct_gamma_fit <- function(gamma_coef, X.Z, z_cols) {
    as.matrix(gamma_coef) %*% matrix(X.Z[1, , z_cols], nrow = length(z_cols), byrow = TRUE)
}

## Reconstruct kappa fitted values
## kappa_coef: coefficient matrix from C++ Kappa()
## X.Q: TT x N x n_q array
## kappa_groups_mat: from X.kappa[,,k] -- unit-level grouping
## q_cols: integer vector
## Returns: TT x N matrix
.reconstruct_kappa_fit <- function(kappa_coef, X.Q, kappa_groups_mat, q_cols, TT, N) {
    ## kappa_coef: q x N matrix from C++ Kappa().t() — each column is a unit's
    ## kappa coefficients (q basis dimensions); units in the same group share
    ## identical columns.
    ## kappa_groups_mat may be a TT x N x 1 array (from X.kappa[,,k,drop=FALSE])
    ## extract the TT x N matrix
    if (length(dim(kappa_groups_mat)) == 3) {
        kappa_groups_mat <- kappa_groups_mat[, , 1, drop = FALSE]
        dim(kappa_groups_mat) <- dim(kappa_groups_mat)[1:2]
    }
    if (is.null(dim(kappa_groups_mat))) {
        kappa_groups_mat <- matrix(kappa_groups_mat, nrow = TT, ncol = N)
    }
    kappa_groups <- kappa_groups_mat[1, ]  ## N-length, unit grouping
    unique_groups <- sort(unique(kappa_groups))

    ## Ensure kappa_coef is a matrix (handles q=1 case)
    kappa_coef <- as.matrix(kappa_coef)

    fit <- matrix(0, TT, N)
    for (g_idx in seq_along(unique_groups)) {
        g <- unique_groups[g_idx]
        units_in_group <- which(kappa_groups == g)
        ## Extract kappa coefficients for this group from any unit in the group
        ## kappa_coef is q x N; column = unit's coefficients
        rep_unit <- units_in_group[1]
        if (rep_unit <= ncol(kappa_coef)) {
            kappa_g <- kappa_coef[, rep_unit, drop = FALSE]  ## q x 1
            ## Q basis values (time-varying)
            Q.basis <- matrix(0, TT, length(q_cols))
            for (j in seq_along(q_cols)) {
                Q.basis[, j] <- X.Q[, units_in_group[1], q_cols[j]]
            }
            contribution <- Q.basis %*% kappa_g  ## TT x 1
            for (ii in units_in_group) {
                fit[, ii] <- c(contribution)
            }
        }
    }
    return(fit)
}

## Extract Type-B FE from co estimation and apply to treated
## Returns: TT x Ntr matrix of Type-B FE fitted values for treated
.extract_and_apply_typeB_fe <- function(est.co, X.co, X.extra.FE.co.fit,
                                         X.extra.FE.tr, co_sets, typeB_idx,
                                         X.Z.co, X.gamma.co, X.Q.co, X.kappa.co,
                                         Zgamma.id, kappaQ.id,
                                         TT, Nco, Ntr, p, r, force) {
    ## Reconstruct non-FE fit for co
    beta <- est.co$beta
    if (!is.null(beta) && any(is.nan(beta))) beta[is.nan(beta)] <- 0

    fit_no_fe.co <- matrix(est.co$mu, TT, Nco)
    if (force %in% c(1, 3))
        fit_no_fe.co <- fit_no_fe.co + matrix(c(est.co$alpha), TT, Nco, byrow = TRUE)
    if (force %in% c(2, 3))
        fit_no_fe.co <- fit_no_fe.co + matrix(c(est.co$xi), TT, Nco, byrow = FALSE)
    if (p > 0 && !is.null(beta)) {
        for (j in 1:p) fit_no_fe.co <- fit_no_fe.co + X.co[, , j] * beta[j]
    }
    ## Add gamma for co
    if (!is.null(est.co$gamma) && length(est.co$gamma) > 0) {
        for (k_g in seq_along(est.co$gamma)) {
            gamma.fit.co.k <- .reconstruct_gamma_fit(
                est.co$gamma[[k_g]], X.Z.co, Zgamma.id[[k_g]])
            fit_no_fe.co <- fit_no_fe.co + gamma.fit.co.k
        }
    }
    ## Add kappa for co
    if (!is.null(est.co$kappa) && length(est.co$kappa) > 0) {
        for (k_k in seq_along(est.co$kappa)) {
            kappa.fit.co.k <- .reconstruct_kappa_fit(
                est.co$kappa[[k_k]], X.Q.co,
                X.kappa.co[, , k_k, drop = FALSE],
                kappaQ.id[[k_k]], TT, Nco)
            fit_no_fe.co <- fit_no_fe.co + kappa.fit.co.k
        }
    }
    ## Add factors for co
    if (r > 0 && !is.null(est.co$factor)) {
        fit_no_fe.co <- fit_no_fe.co + est.co$factor %*% t(est.co$lambda)
    }

    fe_fit.co <- est.co$fit - fit_no_fe.co  ## TT x Nco: extra FE contribution

    ## Split the contribution into one effect per level of each dimension in the
    ## fit (`co_sets`), and apply those of the Type-B dimensions to the treated
    ## cells with that label (NA at absent cells; #171). With one dimension the
    ## effect is the mean of the control cells with the label. With several, the contribution is the sum
    ## of their effects, so the means are taken again on what is left until
    ## nothing is.
    K <- length(co_sets)
    at.co <- at.tr <- effects <- vector("list", K)
    for (k in seq_len(K)) {
        labels.co <- c(X.extra.FE.co.fit[, , k])
        levels.k  <- sort(unique(stats::na.omit(labels.co)))
        at.co[[k]] <- match(labels.co, levels.k)
        at.tr[[k]] <- match(c(X.extra.FE.tr[, , co_sets[k]]), levels.k)
        effects[[k]] <- numeric(length(levels.k))
    }
    ## only cells with a label in every set: at an absent cell one set can have a
    ## label and another none, and the contribution is not their sum there
    ok <- Reduce(`&`, lapply(at.co, function(a) !is.na(a)))
    left  <- c(fe_fit.co)
    small <- 1e-10 * max(abs(left), 1e-300)
    for (pass in seq_len(if (K == 1L) 1L else 10000L)) {
        largest <- 0
        for (k in seq_len(K)) {
            n <- tabulate(at.co[[k]][ok], length(effects[[k]]))
            m <- numeric(length(n))
            m[n > 0] <- rowsum(left[ok], at.co[[k]][ok])[, 1] / n[n > 0]
            effects[[k]] <- effects[[k]] + m
            left[ok] <- left[ok] - m[at.co[[k]][ok]]
            largest <- max(largest, abs(m))
        }
        if (largest <= small) break
    }
    typeB.fit.tr <- matrix(0, TT, Ntr)
    for (k in which(co_sets %in% typeB_idx)) {
        add <- effects[[k]][at.tr[[k]]]
        add[is.na(add)] <- 0
        typeB.fit.tr <- typeB.fit.tr + add
    }
    return(typeB.fit.tr)
}
