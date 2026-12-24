###################################################################
## Complex FE Model Function
###################################################################
fect_cfe <- function(
    Y, # Outcome variable, (T*N) matrix
    X, # Explanatory variables:  (T*N*p) array
    D, # Indicator for treated unit (tr==1)
    W,
    X.extra.FE = NULL,
    X.Z = NULL,
    X.Q = NULL,
    X.gamma = NULL,
    X.kappa = NULL,
    gamma = NULL,
    kappa = NULL,
    Zgamma.id = NULL,
    kappaQ.id = NULL,
    I,
    II,
    cm=FALSE,
    II.cm=NULL,
    T.on,
    T.off = NULL,
    T.on.carry = NULL,
    T.on.balance = NULL,
    balance.period = NULL,
    r.cv = 0, # initial number of factors considered if CV==1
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
    time.on.seq = NULL,
    time.off.seq = NULL,
    time.on.carry.seq = NULL,
    time.on.balance.seq = NULL,
    time.on.seq.W = NULL,
    time.off.seq.W = NULL,
    calendar.enp.seq = NULL,
    group.level = NULL,
    group = NULL,
    time.on.seq.group = NULL,
    time.off.seq.group = NULL,
    W.in.fit = TRUE,
    fit.init = NULL ## warm-start matrix for complex_fe_ub (v2.4.3+)
) {
    ## -------------------------------##
    ## Parsing data
    ## -------------------------------##
    carryover.pos <- placebo.pos <- na.pos <- NULL
    res.sd1 <- res.sd2 <- NULL

    ## unit id and time
    TT <- dim(Y)[1]
    N <- dim(Y)[2]

    ## Input validation
    if (is.null(dim(Y)) || length(dim(Y)) != 2) {
        stop("Y must be a T x N matrix.")
    }
    if (!all(dim(D) == c(TT, N))) {
        stop("Dimensions of D (", paste(dim(D), collapse = " x "),
             ") do not match Y (", TT, " x ", N, ").")
    }
    if (!all(dim(I) == c(TT, N))) {
        stop("Dimensions of I do not match Y.")
    }
    if (!all(dim(II) == c(TT, N))) {
        stop("Dimensions of II do not match Y.")
    }
    ## D must be binary (0/1/NA only)
    D.vals <- unique(c(D[!is.na(D)]))
    if (!all(D.vals %in% c(0, 1))) {
        stop("Treatment indicator D must contain only 0 and 1 (and NA).")
    }

    r.cv <- min(r.cv, TT, N)
    if (is.null(X) == FALSE) {
        p <- dim(X)[3]
    } else {
        p <- 0
        X <- array(0, dim = c(1, 1, 0))
    }

    ## replicate data
    YY <- Y
    YY[which(II == 0)] <- 0 ## reset to 0

    D.c <- apply(D, 2, function(vec) {
        cumsum(vec)
    })
    D.c <- ifelse(D.c > 0, 1, 0)
    D.sum <- colSums(D.c)
    tr <- which(D.sum >= 1)
    Ntr <- length(tr)
    co <- which(D.sum == 0)
    Nco <- length(co)

    if (Ntr < 1) {
        stop("No treated units found. At least one unit must be treated (D == 1).")
    }
    if (Nco < 1) {
        stop("No control units found. At least one unit must be untreated (D == 0 for all periods).")
    }
    ## Check for pre-treatment observations among treated units
    has.pretreat <- any(sapply(tr, function(j) {
        any(D[, j] == 0 & II[, j] == 1)
    }))
    if (!has.pretreat) {
        warning("No pre-treatment observations found for treated units. Counterfactual estimation may be unreliable.")
    }

    ## -------------------------------##
    ## ----------- Main Algorithm ----------- ##
    ## -------------------------------##

    data.ini <- matrix(NA, (TT * N), (2 + 1 + p))
    data.ini[, 2] <- rep(1:N, each = TT) ## unit fe
    data.ini[, 3] <- rep(1:TT, N) ## time fe
    data.ini[, 1] <- c(Y) ## outcome
    if (p > 0) {
        ## covar
        for (i in 1:p) {
            data.ini[, (3 + i)] <- c(X[,, i])
        }
    }
    ## observed Y0 indicator:
    initialOut <- Y0 <- beta0 <- NULL
    oci <- which(c(II) == 1)
    if (!is.null(W) && isTRUE(W.in.fit)) {
        initialOut <- initialFit(
            data = data.ini,
            force = force,
            w = c(W),
            oci = oci
        )
    } else {
        initialOut <- initialFit(
            data = data.ini,
            force = force,
            w = NULL,
            oci = oci
        )
    }
    Y0 <- initialOut$Y0
    beta0 <- initialOut$beta0
    if (p > 0 && sum(is.na(beta0)) > 0) {
        beta0[which(is.na(beta0))] <- 0
    }

    if (is.null(W) || !W.in.fit) {
        W.use <- as.matrix(0)
    } else {
        W.use <- W
        W.use[which(II == 0)] <- 0
    }

    ## Q identification (#173): once, before iterating, and not in the
    ## bootstrap replicates. When a Q column is nearly unobserved in a
    ## kappa group's untreated periods, the answer is an extrapolation
    ## (and, without unit effects, the EM crawls along that direction);
    ## say so now.
    q.ident <- NULL
    if (!boot) {
        q.ident <- .cfe_q_identification(X.Q, X.kappa, kappaQ.id, II, force)
        if (!is.null(q.ident) && q.ident$rate > 0.9 &&
            (q.ident$imputed || any(q.ident$observed < 0.1))) {
            warning(.cfe_q_identification_message(q.ident, tol), call. = FALSE)
        } else {
            q.ident <- NULL
        }
    }

    est.best <- complex_fe_ub(
        YY,
        Y0,
        X,
        X.extra.FE,
        X.Z,
        X.Q,
        X.gamma,
        X.kappa,
        Zgamma.id,
        kappaQ.id,
        II,
        W.use,
        beta0,
        r.cv,
        force = force,
        tol,
        max.iteration,
        fit_init = fit.init
    )

    ## Convergence check for est.best
    if (!is.null(est.best$niter) && est.best$niter >= max.iteration) {
        if (is.null(q.ident) || !q.ident$imputed) {
            advice <- "Consider increasing max.iteration or checking data quality."
        } else {
            advice <- paste0(
                "The loading on Q column",
                if (length(q.ident$flagged) > 1) "s " else " ",
                paste0("\"", q.ident$flagged, "\"", collapse = ", "),
                " is nearly unidentified from the observed untreated periods",
                " (EM rate ", sprintf("%.4f", q.ident$rate),
                " per iteration; see the warning above). Use a trend",
                " identified from the pre-treatment periods rather than",
                " raising max.iteration."
            )
        }
        warning(paste0(
            "CFE optimization did not converge within ", max.iteration,
            " iterations. Results may be unreliable. ", advice
        ))
    }

    # est.fect <- est.best
    est.fect <- NULL
    if (boot == FALSE) {
        if (r.cv == 0) {
            est.fect <- est.best
        } else {
            est.fect <- complex_fe_ub(
                YY,
                Y0,
                X,
                X.extra.FE,
                X.Z,
                X.Q,
                X.gamma,
                X.kappa,
                Zgamma.id,
                kappaQ.id,
                II,
                W.use,
                beta0,
                0,
                force = force,
                tol,
                max.iteration
            )
        }
    }

    ## Convergence check for est.fect
    if (!is.null(est.fect) && !is.null(est.fect$niter) &&
        est.fect$niter >= max.iteration) {
        warning(paste0(
            "FE-only (r=0) optimization did not converge within ",
            max.iteration, " iterations."
        ))
    }

    validX <- est.best$validX
    validF <- ifelse(r.cv > 0, 1, 0)

    ## ------------------------------##
    ## ----------- Summarize -------------- ##
    ## ------------------------------##

    ## -------------------------------##
    ##   ATT and Counterfactuals     ##
    ## -------------------------------##

    ## we first adjustment for normalization
    if (!is.null(norm.para) && binary == FALSE) {
        Y <- Y * norm.para[1]
        ## variance of the error term
        sigma2 <- est.best$sigma2 * (norm.para[1]^2)
        IC <- est.best$IC - log(est.best$sigma2) + log(sigma2)
        PC <- est.best$PC * (norm.para[1]^2)
        est.best$sigma2 <- sigma2
        est.best$IC <- IC
        est.best$PC <- PC

        ## output of estimates
        est.best$mu <- est.best$mu * norm.para[1]
        if (r.cv > 0) {
            est.best$lambda <- est.best$lambda * norm.para[1]
            ## singular values of E E' / (N T): the square of the scale
            ## (before 2.4.7 multiplied by sd(Y) once)
            est.best$VNT <- est.best$VNT * (norm.para[1]^2)
        }
        if (force %in% c(1, 3)) {
            est.best$alpha <- est.best$alpha * norm.para[1]
        }
        if (force %in% c(2, 3)) {
            est.best$xi <- est.best$xi * norm.para[1]
        }
        # if (p>0) {
        #    est.best$beta <- est.best$beta * norm.para[1]
        # }
        est.best$residuals <- est.best$residuals * norm.para[1]
        est.best$fit <- est.best$fit * norm.para[1]
        ## ini.res <- ini.res * norm.para[1]
        ## gamma (coefficients on Z) and kappa (loadings on Q): Z and Q are
        ## not divided by sd(Y), so the fit returns them on the Y / sd(Y)
        ## scale
        if (length(est.best$gamma) > 0) {
            est.best$gamma <- lapply(est.best$gamma, function(g) g * norm.para[1])
        }
        if (length(est.best$kappa) > 0) {
            est.best$kappa <- lapply(est.best$kappa, function(k) k * norm.para[1])
        }
        if (boot == FALSE) {
            est.fect$fit <- est.fect$fit * norm.para[1]
            est.fect$sigma2 <- est.fect$sigma2 * (norm.para[1]^2)
        }
    }

    ## 0. relevant parameters
    IC <- est.best$IC
    if (binary == FALSE) {
        sigma2 <- est.best$sigma2
        PC <- est.best$PC
    } else {
        loglikelihood <- est.best$loglikelihood
    }

    if (p > 0) {
        na.pos <- is.nan(est.best$beta)
        beta <- est.best$beta
        if (sum(na.pos) > 0) {
            beta[na.pos] <- NA
        }
    } else {
        beta <- NA
    }

    ## 1. estimated att and counterfactuals
    Y.ct.equiv <- Y.ct <- NULL
    if (binary == FALSE) {
        Y.ct <- est.best$fit
        if (boot == FALSE) {
            Y.ct.equiv <- est.fect$fit
        }
    } else {
        Y.ct <- pnorm(est.best$fit)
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
    complete.index <- which(!is.na(eff))
    denom <- sum(D[complete.index])
    att.avg <- if (denom > 0) {
        sum(eff[complete.index] * D[complete.index]) / denom
    } else {
        NA
    }

    # balance effect
    att.avg.balance <- NA
    if (!is.null(balance.period)) {
        complete.index2 <- which(!is.na(T.on.balance) & !is.na(eff))
        denom.balance <- sum(D[complete.index2])
        att.avg.balance <- if (denom.balance > 0) {
            sum(eff[complete.index2] * D[complete.index2]) / denom.balance
        } else {
            NA
        }
    }

    # weighted effect
    att.avg.W <- NA
    if (!is.null(W)) {
        denom.W <- sum(D[complete.index] * W[complete.index])
        att.avg.W <- if (denom.W > 0) {
            sum(eff[complete.index] * D[complete.index] * W[complete.index]) /
                denom.W
        } else {
            NA
        }
    }

    ## average marginal effect
    marginal <- NULL
    if (binary == TRUE) {
        if (p > 0) {
            dense <- dnorm(c(est.best$fit[which(II == 1)]))
            marginal <- as.matrix(sapply(1:p, function(vec) {
                mean(beta[vec] * dense)
            }))
        }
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
    if (binary == FALSE && boot == FALSE) {
        eff.equiv <- Y - Y.ct.equiv
        if (0 %in% I) {
            eff.equiv[which(I == 0)] <- NA
        }
        complete.index <- which(!is.na(eff.equiv))
        denom.equiv <- sum(D[complete.index])
        equiv.att.avg <- if (denom.equiv > 0) {
            sum(eff.equiv[complete.index] * D[complete.index]) / denom.equiv
        } else {
            NA
        }
    }

    ## 2. rmse for treated units' observations under control
    if (binary == 0) {
        tr <- which(apply(D, 2, sum) > 0)
        tr.co <- which((as.matrix(1 - D[, tr]) * as.matrix(II[, tr])) == 1)
        eff.tr <- as.matrix(eff[, tr])
        v.eff.tr <- eff.tr[tr.co]
        rmse <- sqrt(mean(v.eff.tr^2, na.rm = TRUE))
    }

    ## 3. unbalanced output
    Y.ct.full <- Y.ct
    res.full <- est.best$residuals
    if (0 %in% I) {
        eff[which(I == 0)] <- NA
        Y.ct[which(I == 0)] <- NA
        est.best$fit[which(I == 0)] <- NA
    }
    if (binary == FALSE) {
        est.best$residuals[which(II == 0)] <- NA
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

    # for equivalence test
    pre.sd <- eff.pre.equiv <- NULL
    if (binary == FALSE && boot == FALSE) {
        eff.pre.equiv <- cbind(
            eff.equiv.v[pre.pos],
            t.on.use[pre.pos],
            n.on.use[pre.pos]
        )
        colnames(eff.pre.equiv) <- c("eff.equiv", "period", "unit")
        pre.sd <- tapply(eff.pre.equiv[, 1], eff.pre.equiv[, 2], sd)
        pre.sd <- cbind(
            pre.sd,
            sort(unique(eff.pre.equiv[, 2])),
            table(eff.pre.equiv[, 2])
        )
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

    ## weighted treatment effect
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
        att.on.sum.W <- as.numeric(tapply(
            eff.v.use.W * W.v.use,
            t.on.use.W,
            sum
        )) ## NA already removed
        W.on.sum <- as.numeric(tapply(W.v.use, t.on.use.W, sum))
        att.on.W <- att.on.sum.W / W.on.sum
        count.on.W <- as.numeric(table(t.on.use.W))

        if (!is.null(time.on.seq.W)) {
            att.on.sum.med.W <- W.on.sum.med <- count.on.med.W <- att.on.med.W <- rep(
                NA,
                length(time.on.seq.W)
            )
            att.on.sum.med.W[which(
                time.on.seq.W %in% time.on.W
            )] <- att.on.sum.W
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

    ## 4.1 carryover effect
    carry.att <- NULL
    if (!is.null(T.on.carry)) {
        t.on.carry <- c(T.on.carry)
        rm.pos4 <- which(is.na(t.on.carry))
        t.on.carry.use <- t.on.carry

        if (NA %in% eff.v | NA %in% t.on.carry) {
            eff.v.use3 <- eff.v[-c(rm.pos1, rm.pos4)]
            t.on.carry.use <- t.on.carry[-c(rm.pos1, rm.pos4)]
        }

        carry.time <- sort(unique(t.on.carry.use))
        carry.att <- as.numeric(tapply(eff.v.use3, t.on.carry.use, mean)) ## NA already removed

        if (!is.null(time.on.carry.seq)) {
            carry.att.med <- rep(NA, length(time.on.carry.seq))
            carry.att.med[which(time.on.carry.seq %in% carry.time)] <- carry.att
            carry.att <- carry.att.med
            carry.time <- time.on.carry.seq
        }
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
            balance.att.med[which(
                time.on.balance.seq %in% balance.time
            )] <- balance.att
            if (length(balance.count) > 0) {
                balance.count.med[which(
                    time.on.balance.seq %in% balance.time
                )] <- balance.count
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
                balance.placebo.pos <- which(
                    balance.time >= placebo.period[1] &
                        balance.time <= placebo.period[2]
                )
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
            placebo.pos <- which(
                time.on >= placebo.period[1] & time.on <= placebo.period[2]
            )
            att.placebo <- .range_average(att.on[placebo.pos], count.on[placebo.pos])
        }

        if (!is.null(W)) {
            if (length(placebo.period) == 1) {
                placebo.pos.W <- which(time.on.W == placebo.period)
                att.placebo.W <- att.on.W[placebo.pos.W]
            } else {
                placebo.pos.W <- which(
                    time.on.W >= placebo.period[1] &
                        time.on.W <= placebo.period[2]
                )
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
        n.off.use <- rep(1:N, each = TT)
        if (NA %in% eff.v | NA %in% t.off) {
            eff.v.use2 <- eff.v[-c(rm.pos1, rm.pos3)]
            t.off.use <- t.off[-c(rm.pos1, rm.pos3)]
            n.off.use <- n.off.use[-c(rm.pos1, rm.pos3)]
        }

        off.pos <- which(t.off.use > 0)
        eff.off <- cbind(
            eff.v.use2[off.pos],
            t.off.use[off.pos],
            n.off.use[off.pos]
        )
        colnames(eff.off) <- c("eff", "period", "unit")

        if (binary == FALSE && boot == FALSE) {
            eff.off.equiv <- cbind(
                eff.equiv.v[off.pos],
                t.off.use[off.pos],
                n.off.use[off.pos]
            )
            colnames(eff.off.equiv) <- c("off.equiv", "period", "unit")
            off.sd <- tapply(eff.off.equiv[, 1], eff.off.equiv[, 2], sd)
            off.sd <- cbind(
                off.sd,
                sort(unique(eff.off.equiv[, 2])),
                table(eff.off.equiv[, 2])
            )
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
            att.off.sum.W <- as.numeric(tapply(
                eff.v.use2.W * W.v.use2,
                t.off.use.W,
                sum
            ))
            W.off.sum <- as.numeric(tapply(W.v.use2, t.off.use.W, sum))
            att.off.W <- att.off.sum.W / W.off.sum ## NA already removed
            count.off.W <- as.numeric(table(t.off.use.W))

            if (!is.null(time.off.seq.W)) {
                att.off.sum.med.W <- W.off.sum.med <- count.off.med.W <- att.off.med.W <- rep(
                    NA,
                    length(time.off.seq.W)
                )
                att.off.sum.med.W[which(
                    time.off.seq.W %in% time.off.W
                )] <- att.off.sum.W
                att.off.med.W[which(
                    time.off.seq.W %in% time.off.W
                )] <- att.off.W
                count.off.med.W[which(
                    time.off.seq.W %in% time.off.W
                )] <- count.off.W
                W.off.sum.med[which(
                    time.off.seq.W %in% time.off.W
                )] <- W.off.sum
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
            carryover.pos <- which(
                time.off >= carryover.period[1] &
                    time.off <= carryover.period[2]
            )
            att.carryover <- .range_average(att.off[carryover.pos], count.off[carryover.pos])
        }

        if (!is.null(W)) {
            if (length(carryover.period) == 1) {
                carryover.pos.W <- which(time.off.W == carryover.period)
                att.carryover.W <- att.off.W[carryover.pos.W]
            } else {
                carryover.pos.W <- which(
                    time.off.W >= carryover.period[1] &
                        time.off.W <= carryover.period[2]
                )
                att.carryover.W <- .range_ratio(att.off.sum.W[carryover.pos.W], W.off.sum[carryover.pos.W])
            }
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
            loess.fit <- suppressWarnings(try(
                loess(eff.calendar ~ T.calendar, weights = N.calendar),
                silent = TRUE
            ))
        } else {
            loess.fit <- suppressWarnings(try(
                loess(
                    eff.calendar ~ T.calendar,
                    weights = N.calendar,
                    enp.target = calendar.enp.seq
                ),
                silent = TRUE
            ))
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
                count.on.med.sub <- att.on.med.sub <- rep(
                    NA,
                    length(time.on.seq.group[[sub.group.name]])
                )
                time.on.seq.sub <- time.on.seq.group[[sub.group.name]]
                att.on.med.sub[which(
                    time.on.seq.sub %in% time.on.sub
                )] <- att.on.sub
                count.on.med.sub[which(
                    time.on.seq.sub %in% time.on.sub
                )] <- count.on.sub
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
                    placebo.pos.sub <- which(
                        time.on.sub >= placebo.period[1] &
                            time.on.sub <= placebo.period[2]
                    )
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
                    att.off.sub <- as.numeric(tapply(
                        eff.v.use2.sub,
                        t.off.use.sub,
                        mean
                    )) ## NA already removed
                    count.off.sub <- as.numeric(table(t.off.use.sub))
                } else {
                    time.off.sub <- att.off.sub <- count.off.sub <- NULL
                }

                if (!is.null(time.off.seq.group)) {
                    count.off.med.sub <- att.off.med.sub <- rep(
                        NA,
                        length(time.off.seq.group[[sub.group.name]])
                    )
                    time.off.seq.sub <- time.off.seq.group[[sub.group.name]]
                    att.off.med.sub[which(
                        time.off.seq.sub %in% time.off.sub
                    )] <- att.off.sub
                    count.off.med.sub[which(
                        time.off.seq.sub %in% time.off.sub
                    )] <- count.off.sub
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
                suboutput <- c(
                    suboutput,
                    list(
                        att.off = att.off.sub,
                        count.off = count.off.sub,
                        time.off = time.off.sub
                    )
                )

                if (!is.null(carryover.period) && carryoverTest == 1) {
                    if (length(carryover.period) == 1) {
                        carryover.pos.sub <- which(
                            time.off.sub == carryover.period
                        )
                        if (length(carryover.pos.sub) > 0) {
                            att.carryover.sub <- att.off.sub[carryover.pos.sub]
                        } else {
                            att.carryover.sub <- NULL
                        }
                    } else {
                        carryover.pos.sub <- which(
                            time.off.sub >= carryover.period[1] &
                                time.off.sub <= carryover.period[2]
                        )
                        if (length(carryover.pos.sub) > 0) {
                            att.carryover.sub <- .range_average(att.off.sub[carryover.pos.sub], count.off.sub[carryover.pos.sub])
                        } else {
                            att.carryover.sub <- NULL
                        }
                    }
                    if (length(att.carryover.sub) == 0) {
                        att.carryover.sub <- NULL
                    }
                    suboutput <- c(
                        suboutput,
                        list(att.carryover = att.carryover.sub)
                    )
                }
            }
            group.output[[sub.group.name]] <- suboutput
        }
    }

    method <- ifelse(r.cv > 0, "ife", "fe")

    ## -------------------------------##
    ##            Storage            ##
    ## -------------------------------##
    out <- list(
        ## main results
        method = method,
        Y.ct = Y.ct,
        Y.ct.full = Y.ct.full,
        D = D,
        Y = Y,
        X = X,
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
        tr = tr,
        co = co,
        p = p,
        r.cv = r.cv,
        IC = IC,
        beta = beta,
        est = est.best,
        mu = est.best$mu,
        niter = est.best$niter,
        validX = validX,
        validF = validF,
        time = time.on,
        att = att.on,
        count = count.on,
        eff.calendar = eff.calendar,
        N.calendar = N.calendar,
        eff.calendar.fit = eff.calendar.fit,
        calendar.enp = calendar.enp,
        eff.pre = eff.pre,
        eff.pre.equiv = eff.pre.equiv,
        pre.sd = pre.sd,
        gamma = est.best$gamma,
        kappa = est.best$kappa
    )

    if (binary == 0) {
        out <- c(
            out,
            list(
                PC = PC,
                sigma2 = sigma2,
                sigma2.fect = est.fect$sigma2,
                res = est.best$residuals,
                res.full = res.full,
                rmse = rmse
            )
        )
        # if (boot == FALSE) {
        #    out <- c(out, list(equiv.att.avg = equiv.att.avg))
        # }
    } else {
        out <- c(out, list(loglikelihood = loglikelihood, marginal = marginal))
    }

    if (!is.null(T.on.carry)) {
        out <- c(out, list(carry.att = carry.att, carry.time = carry.time))
        if (!is.null(W)) {
            out$carry.att.W <- .weighted_by_time(eff, T.on.carry, W, carry.time)
        }
    }

    if (!is.null(balance.period)) {
        out <- c(
            out,
            list(
                balance.att = balance.att,
                balance.time = balance.time,
                balance.count = balance.count,
                balance.avg.att = att.avg.balance
            )
        )
        if (!is.null(placebo.period) && placeboTest == 1) {
            out <- c(out, list(balance.att.placebo = balance.att.placebo))
        }
    }

    if (hasRevs == 1) {
        out <- c(
            out,
            list(
                time.off = time.off,
                att.off = att.off,
                count.off = count.off,
                eff.off = eff.off,
                eff.off.equiv = eff.off.equiv,
                off.sd = off.sd
            )
        )
    }
    if (r.cv > 0) {
        out <- c(
            out,
            list(
                factor = as.matrix(est.best$factor),
                lambda = as.matrix(est.best$lambda),
                lambda.tr = matrix(est.best$lambda[tr, ], ncol = r.cv),
                lambda.co = as.matrix(est.best$lambda[co, ])
            )
        )
    }

    if (force == 1) {
        out <- c(
            out,
            list(
                alpha = est.best$alpha,
                alpha.tr = as.matrix(est.best$alpha[tr, ]),
                alpha.co = as.matrix(est.best$alpha[co, ])
            )
        )
    } else if (force == 2) {
        out <- c(out, list(xi = est.best$xi))
    } else if (force == 3) {
        out <- c(
            out,
            list(
                alpha = est.best$alpha,
                xi = est.best$xi,
                alpha.tr = as.matrix(est.best$alpha[tr, ]),
                alpha.co = as.matrix(est.best$alpha[co, ])
            )
        )
    }

    if (!is.null(placebo.period) && placeboTest == 1) {
        out <- c(out, list(att.placebo = att.placebo))
    }

    if (!is.null(carryover.period) && carryoverTest == 1) {
        out <- c(out, list(att.carryover = att.carryover))
    }

    if (!is.null(W)) {
        out <- c(
            out,
            list(
                W = W,
                att.avg.W = att.avg.W,
                att.on.sum.W = att.on.sum.W,
                att.on.W = att.on.W,
                count.on.W = count.on.W,
                time.on.W = time.on.W,
                W.on.sum = W.on.sum
            )
        )
        if (hasRevs == 1) {
            out <- c(
                out,
                list(
                    att.off.sum.W = att.off.sum.W,
                    att.off.W = att.off.W,
                    count.off.W = count.off.W,
                    time.off.W = time.off.W,
                    W.off.sum = W.off.sum
                )
            )
        }
        if (!is.null(placebo.period) && placeboTest == 1) {
            out <- c(out, list(att.placebo.W = att.placebo.W))
        }

        if (!is.null(carryover.period) && carryoverTest == 1) {
            out <- c(out, list(att.carryover.W = att.carryover.W))
        }
    }

    if (!is.null(group)) {
        out <- c(
            out,
            list(
                group.att = group.att,
                group.output = group.output
            )
        )
    }
    return(out)
} ## fe functions ends.


## ---------------------------------------------------------------- ##
## Q identification diagnostic (#173)
## ---------------------------------------------------------------- ##
## In the kappa step (Kappa() in src/cfe_sub.cpp) each kappa group's
## mean residual is regressed on Q over all T periods, with the cells
## fect does not observe (II == 0: treated, missing, placebo) filled by
## the current fit. A Q column whose mass lies almost entirely in a
## group's unobserved periods leaves that group's loading identified
## only from imputed cells. The EM then contracts along that direction
## at the missing-information rate, the largest eigenvalue of
##   I - (Q'Q)^{-1} Qobs'Qobs,
## where Qobs'Qobs is averaged over the group's units on their observed
## periods (the largest eigenvalue of (Q'Q)^{-1} Qmis'Qmis). A rate r
## needs about log(tol) / log(r) iterations to reach tol, and the
## converged counterfactual is an extrapolation from the few observed
## values. When force has unit effects the unit intercept, also fit per
## unit, is added to Q for the rate; it is never reported as a column.
## With unit effects the loop now fits the trends to the observed cells
## alone (TrendStep in src/cfe_sub.cpp), so it is not slow (`imputed` is
## FALSE), but the counterfactual is an extrapolation all the same.
##
## X.Q: T x N x p_q (the same for every unit, #168); X.kappa: T x N x
## p_kappa group labels (the same in every period); kappaQ.id: the Q
## columns each kappa loads on; II: T x N, 1 at observed untreated
## cells; force: 0 none, 1 unit, 2 time, 3 two-way. Cost: N x p_q^2 x T.
##
## Returns NULL without Q, else the worst group: rate, imputed, kappa (index
## and name), units, observed (each Q column's share of squared mass that
## falls in the group's observed periods, averaged over its units), and
## flagged (the columns with under 10% observed, or the least observed).
.cfe_q_identification <- function(X.Q, X.kappa, kappaQ.id, II, force) {
    if (is.null(X.Q) || is.null(X.kappa) || length(dim(X.Q)) != 3 ||
        length(dim(X.kappa)) != 3) {
        return(NULL)
    }
    p.q <- dim(X.Q)[3]
    p.kappa <- dim(X.kappa)[3]
    if (p.q == 0 || p.kappa == 0) {
        return(NULL)
    }
    TT <- dim(X.Q)[1]
    N <- dim(X.Q)[2]
    Q <- matrix(X.Q[, 1, ], TT, p.q)
    q.names <- dimnames(X.Q)[[3]]
    if (is.null(q.names)) {
        q.names <- paste0("Q", seq_len(p.q))
    }
    unit.names <- dimnames(X.kappa)[[2]]
    if (is.null(unit.names)) {
        unit.names <- as.character(seq_len(N))
    }
    kappa.names <- dimnames(X.kappa)[[3]]
    if (is.null(kappa.names)) {
        kappa.names <- paste0("kappa", seq_len(p.kappa))
    }
    obs <- matrix(as.numeric(II == 1), TT, N)
    has.intercept <- force %in% c(1, 3)

    worst <- NULL
    for (k in seq_len(p.kappa)) {
        cols <- kappaQ.id[[k]]
        if (length(cols) == 0) {
            next
        }
        Qk <- Q[, cols, drop = FALSE]
        share.of <- colSums(Qk^2)
        raw <- Qk
        ## the rate does not depend on the basis; around the mean and with
        ## columns of length one, trends in calendar years can be inverted
        if (has.intercept) {
            Qk <- sweep(Qk, 2, colMeans(Qk))
        }
        Qk <- sweep(Qk, 2, pmax(sqrt(colSums(Qk^2)), 1e-9 * sqrt(share.of)), "/")
        dec <- svd(Qk)
        Qk <- dec$u[, dec$d > 1e-10, drop = FALSE]
        if (ncol(Qk) == 0) {
            next
        }
        if (has.intercept) {
            Qk <- cbind(Qk, 1)
        }
        p <- ncol(Qk)
        QtQ <- crossprod(Qk)
        QtQ.inv <- tryCatch(solve(QtQ), error = function(e) NULL)
        if (is.null(QtQ.inv)) {
            return(NULL)
        }
        ## Qobs'Qobs for every unit at once: row i of A is the p x p
        ## matrix sum_t II[t, i] Qk[t, ] Qk[t, ]', stored column-major
        QQ <- Qk[, rep(seq_len(p), times = p), drop = FALSE] *
            Qk[, rep(seq_len(p), each = p), drop = FALSE]
        A <- crossprod(obs, QQ)
        groups <- split(seq_len(N), X.kappa[1, , k])
        for (g in groups) {
            Ag <- matrix(colMeans(A[g, , drop = FALSE]), p, p)
            M <- diag(p) - QtQ.inv %*% Ag
            rate <- max(Re(eigen(M, only.values = TRUE)$values))
            if (is.null(worst) || rate > worst$rate) {
                share <- drop(rowMeans(obs[, g, drop = FALSE]) %*% raw^2) / share.of
                names(share) <- q.names[cols]
                worst <- list(rate = rate, imputed = !has.intercept, kappa = k,
                              kappa.name = kappa.names[k],
                              units = unit.names[g], observed = share)
            }
        }
    }
    if (is.null(worst)) {
        return(NULL)
    }
    flagged <- names(worst$observed)[worst$observed < 0.1]
    if (length(flagged) == 0) {
        flagged <- names(worst$observed)[which.min(worst$observed)]
    }
    worst$flagged <- flagged
    worst
}

## The warning for .cfe_q_identification()'s result at tolerance tol.
.cfe_q_identification_message <- function(diag, tol) {
    ## the loop stops when the relative change per iteration, about
    ## (1 - rate) times the distance to the fixed point, is below tol
    gap <- 1 - diag$rate
    iters <- if (gap > 0 && tol < gap) log(tol / gap) / log(diag$rate) else if (gap > 0) 0 else Inf
    iter.txt <- if (is.finite(iters) && iters > 0) {
        paste0("about ", format(signif(iters, 2), big.mark = ",",
                                scientific = FALSE), " iterations")
    } else if (is.finite(iters)) {
        paste0("no iterations at all: the change per iteration is already ",
               "below tol, so the loop stops far from the fixed point")
    } else {
        "an unbounded number of iterations"
    }
    n.flag <- length(diag$flagged)
    col.txt <- paste0("\"", diag$flagged, "\"", collapse = ", ")
    share.txt <- paste0(sprintf("%.1f%%", 100 * diag$observed[diag$flagged]),
                        collapse = ", ")
    n.u <- length(diag$units)
    unit.txt <- if (n.u == 1) {
        paste0("unit ", diag$units)
    } else {
        paste0("the ", diag$kappa.name, " group of units ",
               paste(diag$units[seq_len(min(3L, n.u))], collapse = ", "),
               if (n.u > 3) sprintf(" (and %d more)", n.u - 3) else "")
    }
    paste0(
        "CFE: the loading (kappa) on Q column", if (n.flag > 1) "s " else " ",
        col.txt, " is nearly unidentified for ", unit.txt, ": only ",
        share.txt, " of the column's squared mass falls in ",
        if (n.u == 1) "its" else "their", " observed untreated periods, ",
        if (diag$imputed) {
            paste0("so the loading is fit from imputed cells. The EM contracts by ",
                   sprintf("%.4f", diag$rate), " per iteration along that direction; ",
                   "tol = ", format(tol), " needs ", iter.txt, ", and the ")
        } else {
            "so the "
        },
        "counterfactual for the other periods is an extrapolation from a few ",
        "observed values. ",
        if (diag$imputed) {
            paste0("Use a trend identified from the pre-treatment ",
                   "periods, e.g. Q.type = c(\"linear\", \"quadratic\"), or supply Q.")
        } else {
            "Use fewer trend terms (Q.type), or leave out units with few untreated periods."
        }
    )
}
