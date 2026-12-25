#################################
## support function
#################################
get_term <- function(d,
                     ii,
                     type = "on") {
    dd <- d
    iii <- ii
    ## dd <- dd[which(iii == 1)]
    first.pos <- min(which(iii == 1))
    if (first.pos != 1) {
        dd <- dd[-(1:(first.pos - 1))]
        iii <- iii[-(1:(first.pos - 1))]
    }
    T <- length(dd)
    if (0 %in% iii) {
        if (T > 1) {
            for (i in 1:(T - 1)) {
                if (iii[i + 1] == 0) {
                    dd[i + 1] <- dd[i]
                }
            }
        }
    }

    if (type == "off") {
        dd <- abs(dd - 1)
    }
    d1 <- dd[1:(T - 1)]
    d2 <- dd[2:T]

    if (T == 1) {
        term <- rep(NA, 1)
    } else if (sum(d1 == d2) == (T - 1)) {
        term <- rep(NA, T)
    } else {
        change.pos <- which(d1 != d2) + 1
        change.length <- length(change.pos)
        term <- NULL
        if (dd[1] == 0) {
            for (i in 1:(change.length)) {
                if (i == 1) {
                    part.term <- (2 - change.pos[i]):0
                } else {
                    if (i %% 2 == 0) {
                        part.term <- 1:(change.pos[i] - change.pos[i - 1])
                    } else {
                        part.term <- (change.pos[i - 1] - change.pos[i] + 1):0
                    }
                }
                term <- c(term, part.term)
            }
        } else if (dd[1] == 1) {
            for (i in 1:(change.length)) {
                if (i == 1) {
                    # if (type == "on") {
                    #    part.term <- 1:(change.pos[i] - 1)
                    # } else if (type == "off") {
                    part.term <- rep(NA, change.pos[i] - 1)
                    # }
                } else {
                    if (i %% 2 == 0) {
                        part.term <- (change.pos[i - 1] - change.pos[i] + 1):0
                    } else {
                        part.term <- 1:(change.pos[i] - change.pos[i - 1])
                    }
                }
                term <- c(term, part.term)
            }
        }
        if (dd[change.pos[change.length]] == 0) {
            term <- c(term, rep(NA, (T - change.pos[change.length] + 1)))
        } else {
            term <- c(term, 1:(T - change.pos[change.length] + 1))
        }
    }
    ## term.all <- rep(NA, length(d))
    if (first.pos != 1) {
        term <- c(rep(NA, (first.pos - 1)), term)
    }
    return(term)
}

###################################
## regressions for initial values
###################################

align_beta0 <- function(beta_raw, p) {
    if (p <= 0) {
        return(matrix(0, 1, 0))
    }

    ## Read the names before as.numeric(), which drops them. Without the
    ## names the coefficients were placed by position, so when feols()
    ## dropped a collinear covariate every later coefficient moved one slot
    ## left (2.4.8 and earlier): the starting value put, e.g., a per-capita
    ## coefficient on a total, and the solver could stop at max.iteration far
    ## from the solution (one such parametric-bootstrap draw inflated the
    ## whole error covariance; Carter 2025, gsynth-revisit).
    beta_names <- names(beta_raw)
    beta_raw <- as.numeric(beta_raw)
    beta_full <- rep(0, p)
    filled <- rep(FALSE, p)
    used_raw <- rep(FALSE, length(beta_raw))

    if (!is.null(beta_names)) {
        for (j in seq_along(beta_raw)) {
            nm <- beta_names[j]
            idx <- suppressWarnings(as.integer(sub(".*?(\\d+)$", "\\1", nm)))
            if (!is.na(idx) && idx >= 1 && idx <= p && !used_raw[j]) {
                beta_full[idx] <- beta_raw[j]
                filled[idx] <- TRUE
                used_raw[j] <- TRUE
            }
        }
    }

    remaining_pos <- which(!filled)
    remaining_raw <- which(!used_raw)
    if (length(remaining_pos) > 0 && length(remaining_raw) > 0) {
        nfill <- min(length(remaining_pos), length(remaining_raw))
        beta_full[remaining_pos[seq_len(nfill)]] <- beta_raw[remaining_raw[seq_len(nfill)]]
    }

    beta_full[which(is.na(beta_full))] <- 0
    return(as.matrix(beta_full))
}

## Tolerances of feols(), demean() and the checks of the covariates are absolute
## for values below 1, and normalize = TRUE divides the covariates by a large
## sd(Y). One factor per column of x that brings such a column into a unit where
## its largest value is between 1 and 2; a power of two, so no digit changes.
.fect_small_unit <- function(x) {
    top <- apply(abs(x), 2, max)
    ifelse(is.finite(top) & top > 0 & top < 1, 2^ceiling(-log2(top)), 1)
}

initialFit <- function(data, ## long form data
                       force,
                       w = NULL,
                       oci) { ## indicator

    N <- length(unique(data[, 2]))
    T <- length(unique(data[, 3]))
    p <- dim(data)[2] - 3

    x <- x.sub <- NULL
    if (p > 0) {
        x <- as.matrix(data[, 4:(dim(data)[2])])
        ## feols() drops a covariate whose values are all very small
        unit <- .fect_small_unit(x[oci, , drop = FALSE])
        x <- sweep(x, 2, unit, "*")
        x.sub <- as.matrix(x[oci, ])
    }
    y <- as.matrix(data[, 1])
    y.sub <- as.matrix(y[oci, ])
    beta0 <- matrix(0, 1, 1)

    if (!is.null(w)) {
        use_weight <- 1
        w <- as.matrix(w)
        w.sub <- as.matrix(w[oci, ])
    } else {
        use_weight <- 0
    }

    ind <- NULL
    if (force == 0) {
        ind <- NULL
    } else if (force == 1) {
        ind <- as.matrix(data[, 2])
    } else if (force == 2) {
        ind <- as.matrix(data[, 3])
    } else if (force == 3) {
        ind <- as.matrix(data[, c(2, 3)])
    }

    if (force == 0) {
        if (p == 0) {
            if (use_weight == 1) {
                mu <- sum(y.sub * w.sub) / sum(w.sub)
                Y0 <- matrix(mu, T, N)
            } else {
                mu <- mean(c(y)[oci])
                Y0 <- matrix(mu, T, N)
            }
            ## res <- as.matrix(c(y) - mu)
        } else {
            if (use_weight == 1) {
                lm.fit <- lm(as.matrix(c(y)[oci]) ~ x.sub, weights = w.sub)
            } else {
                lm.fit <- lm(as.matrix(c(y)[oci]) ~ x.sub)
            }
            coef <- lm.fit$coefficients
            mu <- coef[1]
            beta0 <- align_beta0(coef[2:length(coef)], p)
            y0 <- mu + x %*% beta0
            Y0 <- matrix(y0, T, N)
            ## res <- as.matrix(lm.fit$residuals)
        }
    } else {
        colnames(y) <- y.name <- "y"
        colnames(ind) <- ind.name <- paste0("id.", c(1:dim(ind)[2]))
        if (p > 0) {
            colnames(x) <- x.name <- paste0("x.", c(1:dim(x)[2]))
            data.reg <- cbind.data.frame(y, x, ind)
            formula.reg <- paste0("y~", paste(x.name, collapse = "+"), "|", paste(ind.name, collapse = "+"))
        } else {
            data.reg <- cbind.data.frame(y, ind)
            formula.reg <- paste0("y~1|", paste(ind.name, collapse = "+"))
        }
        formula.reg <- as.formula(formula.reg)

        lm.fit <- feols(fml = formula.reg, data = data.reg[oci, ], fixef.rm = "none")

        y0 <- predict(lm.fit, newdata = data.reg)

        Y0 <- matrix(y0, T, N)
        if (p > 0) {
            beta0 <- align_beta0(lm.fit$coefficients, p)
        }
    }

    bad.Y0 <- !is.finite(Y0)
    if (sum(bad.Y0) > 0) {
        mu.fill <- mean(as.numeric(y.sub), na.rm = TRUE)
        if (!is.finite(mu.fill)) {
            mu.fill <- 0
        }
        Y0[bad.Y0] <- mu.fill
    }

    if (p > 0) {
        beta0 <- beta0 * unit
    }

    result <- list(Y0 = Y0, beta0 = beta0)
    return(result)
}

################################################
##  regressions for initial values, probit model  ##
################################################

## if we do QR : the fixed effects term doesn't contain mu, and we need Y0, FE0, xi0, factor0
## if we do SVD : the fixed effects term contains mu, and we need Y0, FE0

BiInitialFit <- function(data, ## long form data
                         QR = 0,
                         force,
                         r,
                         oci) { ## indicator

    N <- length(unique(data[,2]))
    T <- length(unique(data[,3]))
    p <- dim(data)[2] - 3

    x <- x.sub <- NULL
    if (p > 0) {
        x <- as.matrix(data[,4:(dim(data)[2])])
        ## regard as missing
        x[setdiff(1:(N*T), oci),] <- 0
        x.sub <- as.matrix(x[oci,])
    }
    y <- as.matrix(data[,1])
    beta0 <- matrix(0, 1, 1)

    ind <- NULL
    if (force == 1) {
        ind <- as.matrix(data[,2])
    } else if (force == 2) {
        ind <- as.matrix(data[,3])
    } else if (force == 3) {
        ind <- as.matrix(data[,c(2,3)])
    }

    xi <- matrix(0, T, 1)
    alpha <- matrix(0, N, 1)
    factor <- matrix(0, T, r)
    loadings <- matrix(0, N, r)
    Y0 <- FE <- matrix(0, T, N)

    if (force == 0) { ## no additive fixed effects
        if (p == 0) {
            mu <- mean(c(y)[oci])
            y0 <- as.matrix(rep(mu, T*N))
            Y0 <- matrix(mu, T, N)
        } else {
            lm.fit <- lm(as.matrix(c(y)[oci])~x.sub)
            coef <- lm.fit$coefficients
            mu <- coef[1]
            beta0 <- as.matrix(coef[2:length(coef)])
            if (sum(is.na(beta0)) > 0) {
                beta0[which(is.na(beta0))] <- 0
            }
            y0 <- mu + x %*% beta0
            Y0 <- matrix(y0, T, N)
        }
        #if (QR == 0) {
        #    FE <- mu
        #}

    } else {
        mu <- 0
        ## with additive fixed effects
        colnames(y) <- y.name <- 'y'
        colnames(ind) <- ind.name <- paste0("id.",c(1:dim(ind)[2]))

        if (p > 0) {
            colnames(x) <- x.name <- paste0("x.",c(1:dim(x)[2]))
            data.reg <- cbind.data.frame(y,x,ind)
            formula.reg <- paste0("y ~ ",paste(x.name,collapse=" + "), "|", paste(ind.name, collapse = "+"))
        } else {
            data.reg <- cbind.data.frame(y,ind)
            formula.reg <- paste0("y~1|",paste(ind.name,collapse="+"))
        }

        formula.reg <- as.formula(formula.reg)
        lm.fit <- suppressWarnings(invisible(feols(fml = formula.reg,
                                                   data = data.reg[oci,],
                                                   fixef.rm = "none")))
        y0 <- suppressWarnings(predict(lm.fit, newdata = data.reg))

        #lm.fit <- suppressWarnings(invisible(fastplm(y = as.matrix(c(y)[oci]), x = x.sub,
        #                   ind = as.matrix(ind[oci,]),drop.singletons = FALSE)))
        #y0 <- suppressWarnings(predict(lm.fit, x = x, ind = ind))

        Y0 <- matrix(y0, T, N)
        if (p > 0) {
            beta0 <- lm.fit$coefficients
            names(beta0) <- NULL
            beta0 <- as.matrix(beta0)
        }

        fe_est <- fixest::fixef(lm.fit)

        if (force == 1) {
            alpha <- as.numeric(fe_est$id.1)
            mu <- mu + mean(alpha)
            alpha <- as.matrix(alpha - mu) ## demeaning
        }
        else if (force == 2) {
            xi <- as.numeric(fe_est$id.1)
            mu <- mu + mean(xi)
            xi <- as.matrix(xi - mu) ## demeaning
        }
        else if (force == 3) {
            alpha <- as.numeric(fe_est$id.1)
            mu <- mu + mean(alpha)
            alpha <- as.matrix(alpha - mu) ## demeaning

            xi <- as.numeric(fe_est$id.2)
            mxi <- mean(xi)
            xi <- as.matrix(xi - mxi) ## demeaning

            mu <- mu + mxi
        }
    }

    ## pca
    if (r > 0) { ## factor analysis of residuals

        res <- y - y0
        res[setdiff(1:(N*T), oci),] <- 0
        res <- matrix(res, T, N)

        ife_pca <- panel_factor(res, r)
        ife <- ife_pca$FE
        factor <- ife_pca$factor
        loadings <- ife_pca$lambda

        Y0 <- Y0 + ife

        if (QR == 1) {

            ## initial value: need time fixed effects xi and factor f
            if (force == 0) {

                ## factor <- qr_factor(factor, loadings)$factor
                FE <- mu + ife

            } else if (force == 1) {

                FE <- mu + ife + matrix(rep(alpha, each = T), T, N)

                ## restrctions: alpha_1 = 0, f_1 = 0
                alpha <- alpha - alpha[1] + (loadings - matrix(rep(loadings[1, ], N), N, r, byrow = TRUE)) %*% as.matrix(factor[1, ])
                factor <- factor - matrix(rep(factor[1, ], T), T, r, byrow = TRUE)
                ife_qr <- qr_factor(factor, loadings)
                factor <- ife_qr$factor


            } else if (force == 2) {

                FE <- mu + ife + matrix(rep(xi, N), T, N)

                ## modify initial Y0

                ## restrctions: xi_1 = 0, l_1 = 0
                xi <- xi - xi[1] + (factor - matrix(rep(factor[1, ], T), T, r, byrow = TRUE)) %*% as.matrix(loadings[1, ])
                loadings <- loadings - matrix(rep(loadings[1, ], N), N, r, byrow = TRUE)
                ife_qr <- qr_factor(factor, loadings)
                factor <- ife_qr$factor


            } else if (force == 3) {

                FE <- mu + ife + matrix(rep(alpha, each = T), T, N) + matrix(rep(xi, N), T, N)


                ## restrctions: xi_1 = 0 , f_1 = 0
                alpha <- alpha - alpha[1] + (loadings - matrix(rep(loadings[1, ], N), N, r, byrow = TRUE)) %*% as.matrix(factor[1, ])
                xi <- xi - xi[1] + (factor - matrix(rep(factor[1, ], T), T, r, byrow = TRUE)) %*% as.matrix(loadings[1, ])

                factor <- factor - matrix(rep(factor[1, ], T), T, r, byrow = TRUE)
                loadings <- loadings - matrix(rep(loadings[1, ], N), N, r, byrow = TRUE)

                ife_qr <- qr_factor(factor, loadings)
                factor <- ife_qr$factor

            }
        } else {
            FE <- mu + matrix(rep(alpha, each = T), T, N) + matrix(rep(xi, N), T, N) + ife
        }

    } else { ## only adjust additive fixed effects
        if (QR == 1) {
            if (force == 1) {

                FE <- mu + matrix(rep(alpha, each = T), T, N)

                ## restrctions: alpha_1 = 0
                alpha <- alpha - alpha[1]

            }
            else if (force == 2) {

                FE <- mu + matrix(rep(xi, N), T, N)

                ## restrctions: xi_1 = 0
                xi <- xi - xi[1]

            }
            else if (force == 3) {

                FE <- mu + matrix(rep(alpha, each = T), T, N) + matrix(rep(xi, N), T, N)

                ## restrctions: xi_1 = 0 , alpha_1 = 0
                alpha <- alpha - alpha[1]
                xi <- xi - xi[1]

            }
        } else {
            FE <- mu + matrix(rep(alpha, each = T), T, N) + matrix(rep(xi, N), T, N)
        }

    }

    if (r == 0 && force == 0) FE <- matrix(mu, T, N)
    if (any(!is.finite(Y0)) || any(!is.finite(FE))) {
        stop("Binary initialization requires observed training data for every fixed-effect level.")
    }
    result <- list(Y0 = Y0, FE0 = FE, xi0 = xi, factor0 = factor, loadings = loadings)
    return(result)
}

## cross validation sampling
cv.sample2 <- function(I, count) {
    N <- dim(I)[2]
    TT <- dim(I)[1]
    cv.id <- NULL
    oci <- which(c(I) == 1)
    if (count <= 3) {
        cv.id <- sample(oci, count, replace = FALSE)
    } else {
        ## remove boundary observation
        oci2 <- setdiff(oci, c((1:N) * TT, (TT * (0:(N - 1)) + 1)))
        ## randomly select 1/3
        subcount <- floor(count / 3)
        rm.id <- sample(oci2, subcount, replace = FALSE)
        rm.id.upper <- rm.id - 1
        rm.id.lower <- rm.id + 1

        cv.id1 <- unique(c(rm.id, rm.id.upper, rm.id.lower))
        pos <- sapply(1:length(cv.id1), function(i) cv.id1[i] %in% oci)
        cv.id1 <- cv.id1[pos]
        if (length(cv.id1) >= count) {
            cv.id1 <- cv.id1[1:count]
            cv.id2 <- NULL
        } else {
            cv.id2 <- sample(setdiff(oci, cv.id1), (count - length(cv.id1)), replace = FALSE)
        }
        cv.id <- sort(c(cv.id1, cv.id2))
    }
    return(cv.id)
}




## cross validation sampling
cv.sample <- function(I, D, count,
                      cv.count = 3,
                      cv.treat = FALSE,
                      cv.donut = 1) {
    ## prop <- sum(c(I))
    N <- dim(I)[2]
    TT <- dim(I)[1]
    tr.pos <- which(apply(D, 2, sum) >= 1) ## treated units
    D.fake <- matrix(0, TT, N)

    prop <- (TT * N) / sum(c(I))

    cv.id <- NULL
    if (cv.treat == FALSE) {
        oci <- which(c(I) == 1)
    } else {
        D.fake[, tr.pos] <- 1
        oci <- which(c(I) == 1 & c(D.fake) == 1)
        if (length(oci) <= count) {
            stop("Too few observations are valid for cross-validation. Try to set the option cv.treat to FALSE or set a smaller cv.prop.\n")
        }
    }

    if (cv.count == 1 || count <= 2) { ## randomly missing
        cv.id <- sample(oci, count, replace = FALSE)
        rm.id.use <- cv.id
    } else {
        res <- TT %% cv.count
        int <- floor(TT / cv.count)
        rm.pos <- c()

        ## randomly select 1/cv.count
        subcount <- floor(count / cv.count * prop)

        if (subcount == 0) {
            subcount <- 1
        }

        if (cv.treat == FALSE) {
            for (i in 1:N) {
                rm.pos <- c(rm.pos, (TT * (i - 1) + res) + seq(from = 1, by = cv.count, length.out = int))
            }
        } else {
            for (i in tr.pos) {
                rm.pos <- c(rm.pos, (TT * (i - 1) + res) + seq(from = 1, by = cv.count, length.out = int))
            }
        }

        ## the positions in a block that are scored
        scored <- if (cv.count == 2) 0:1 else cv.donut:(cv.count - cv.donut - 1)
        rm.id <- sample(rm.pos, subcount, replace = FALSE)
        ## Blocks start anywhere in the panel, so all of them can fall on cells
        ## without an untreated outcome. Then nothing would be scored: draw
        ## again, among the blocks with an outcome to score.
        has.score <- function(start) any((start + scored) %in% oci)
        if (!any(vapply(rm.id, has.score, NA))) {
            rm.pos <- rm.pos[vapply(rm.pos, has.score, NA)]
            if (length(rm.pos) > 0L) {
                rm.id <- rm.pos[sample.int(length(rm.pos), min(subcount, length(rm.pos)))]
            }
        }
        rm.id.all <- c(outer(rm.id, 0:(cv.count - 1), "+"))
        rm.id.use <- c(outer(rm.id, scored, "+"))

        rm.id.all <- intersect(rm.id.all, oci) ## remove missing values
        rm.id.all <- sort(rm.id.all)

        rm.id.use <- intersect(rm.id.use, oci)
        rm.id.use <- sort(rm.id.use)

        cv.id2 <- NULL
        if (length(rm.id.all) >= count) {
            cv.id <- rm.id.all[1:count]
            pos.cv <- which(rm.id.use >= min(cv.id) & rm.id.use <= max(cv.id))
            rm.id.use <- rm.id.use[pos.cv]
            # if (length(rm.id.use) >= count) {
            #    rm.id.use <- rm.id.use[1:count]
            # }
        } else {
            cv.id2 <- sample(setdiff(oci, rm.id.all), (count - length(rm.id.all)), replace = FALSE)
            cv.id <- sort(c(rm.id.all, cv.id2))
            ## rm.id.use <- sort(c(rm.id.use, cv.id2))
        }

    }

    return(list(
        cv.id = cv.id, ## marked id
        est.id = rm.id.use
    )) ## id used for mspe
}

res.vcov <- function(res, ## TT*Nboots
                     cov.ar = 1) {
    T <- dim(res)[1]
    I <- is.na(res)
    count <- matrix(NA, T, T)

    res[is.na(res)] <- 0
    vcov <- res %*% t(res)


    for (i in 1:T) {
        for (j in 1:T) {
            if (i > j) {
                count[i, j] <- count[j, i]
            } else {
                if ((j - i) <= cov.ar) {
                    II <- I[i, ] + I[j, ]
                    count[i, j] <- min(1 / sum(II == 0), 1)
                } else {
                    count[i, j] <- 0
                }
            }
        }
    }
    vcov <- vcov * count
    return(vcov)
}


## ---------------------------------------------------------------------------
## Rolling (forward-only) cross-validation fold construction.
##
## For each unit (column of II), masks the LAST `cv.count` observed positions
## (in time order). Training uses everything else: the unit's earlier
## observations + all other units' full data. This closes the forward-leakage
## channel that the random-anchor cv.sample() leaves open at cv.donut = 0/1
## under serially correlated residuals.
##
## Arguments
##   II         TT x N integer matrix; II[t, i] = 1 if unit i is observed at t.
##   D          TT x N treatment indicator (0/1). When cv.treat = FALSE
##              (default for rolling on controls), D is ignored.
##   cv.count   integer; number of observations to mask per unit (default 3).
##   cv.treat   logical; if TRUE restrict masking to treated units only.
##              Default FALSE (mask control units).
##
## Returns a list with the same shape as cv.sample():
##   cv.id      integer vector of masked positions (1-indexed into vec(II))
##   rm.id.use  identical to cv.id (no donut shaving — every masked position
##              is scored, since rolling already prevents forward leakage).
##
## Deterministic: no random sampling. The same II + cv.count always produces
## the same cv.id. Callers therefore typically use k = 1 fold.
## ---------------------------------------------------------------------------
cv.sample.rolling <- function(II, D = NULL,
                              cv.count = 3,
                              cv.treat = FALSE,
                              min.T0 = 5L) {
    TT <- dim(II)[1]
    N  <- dim(II)[2]
    cv.id <- integer(0)

    ## Identify units to mask.
    if (isTRUE(cv.treat) && !is.null(D)) {
        ever_treat <- apply(D, 2, function(v) any(!is.na(v) & v >= 1))
        unit_idx   <- which(ever_treat)
    } else {
        unit_idx   <- seq_len(N)
    }

    ## Only mask units that retain >= min.T0 observations after masking.
    ## (Otherwise the downstream con2 check restores them and the rolling
    ## fold collapses to a tiny set of effective masks.)
    threshold <- min.T0 + cv.count
    for (j in unit_idx) {
        obs_t <- which(II[, j] == 1L)
        if (length(obs_t) >= threshold) {
            mask_t <- utils::tail(obs_t, cv.count)
            ## Convert (t, j) to a 1-indexed position into vec(II).
            cv.id <- c(cv.id, (j - 1L) * TT + mask_t)
        }
    }
    list(cv.id = cv.id, rm.id.use = cv.id)
}


## The treatment over every period in the data, one column per unit the fit
## keeps, for counting event times. fect() drops the periods without an
## untreated outcome, but time passes in them all the same.
##   D, I.D, I   treatment, is it known, is the outcome observed: matrices
##               over the periods `time.uni`
##   time.all    every period in the data
##   use         which of `time.uni` the fit keeps
##   gone        rows of the data for the periods in `time.all` but not in
##               `time.uni` (no unit has an outcome), or NULL; `cols` names
##               its unit, period and treatment columns, `ids` the units
## Returns the same matrices over `time.all`, with I = 0 in every dropped
## period, and `kept`, the rows the fit keeps.
.full_period_panel <- function(D, I.D, I, time.uni, time.all, use, gone, ids,
                               cols) {
    if (all(use) && length(time.all) == length(time.uni)) {
        return(list(D = D, I.D = I.D, I = I, kept = seq_along(time.uni)))
    }
    pos <- match(time.uni, time.all)
    blank <- matrix(0, length(time.all), length(ids))
    out <- list(D = blank, I.D = blank, I = blank, kept = pos[use])
    out$D[pos, ] <- D
    out$I.D[pos, ] <- I.D
    out$I[out$kept, ] <- I[use, ]
    if (!is.null(gone)) {
        cell <- cbind(match(gone[, cols[2]], time.all),
                      match(gone[, cols[1]], ids))
        ok <- !is.na(cell[, 2])
        out$D[cell[ok, , drop = FALSE]] <- gone[ok, cols[3]]
        out$I.D[cell[ok, , drop = FALSE]] <- 1
    }
    out
}

## carryover.rm: 1 for the cells that are treated or in the `k` periods after a
## treated one, 0 for the others, NaN before the first cell with a known
## treatment. D has one row per period in the data and one column per unit (NaN:
## row absent). As in the event times, an absent row keeps the last known
## treatment.
.carryover_path <- function(D, k) {
    for (i in seq_len(ncol(D))) {
        known <- D[, i]
        for (s in seq_along(known)[-1]) {
            if (is.na(known[s])) known[s] <- known[s - 1]
        }
        after <- outer(which(known == 1), seq_len(k), "+")
        known[which(known == 0 & seq_along(known) %in% after)] <- 1
        D[, i] <- known
    }
    D
}

## carryover.rm: code as 2 the untreated cells in the `k` periods after a
## treated one.
.mark_carryover <- function(D, k) {
    D[which(D == 0 & .carryover_path(D, k) == 1)] <- 2
    D
}

v_replace <- function(needle, haystack) {
    sieved <- which(haystack == needle[1L])
    for (i in seq.int(1L, length(needle) - 1L)) {
        sieved <- sieved[haystack[sieved + i] == needle[i + 1L]]
    }
    out <- rep(NA, length(haystack))
    if (length(sieved) == 0) {
        return(out)
    }
    for (index in sieved) {
        if (!is.na(index)) {
            out[c(index:(index + length(needle) - 1))] <- needle
        }
    }
    return(out)
}

## Internal: the average over a range of event times (placebo or carryover
## window) from the averages `att` and the numbers of cells `count` of its event
## times. An event time without a cell (NA: a refit can lack one that the fit
## has) adds nothing; without any cell the average is missing.
.range_average <- function(att, count) .range_ratio(att * count, count)

## The same from the weighted sums `num` and the sums of weights `den`
.range_ratio <- function(num, den) {
    ok <- !is.na(num) & !is.na(den)
    if (!any(ok)) return(NA_real_)
    sum(num[ok]) / sum(den[ok])
}

## Internal: the weighted average of `eff` at each of `times`, where `at` has the
## event time of each cell
.weighted_by_time <- function(eff, at, W, times) {
    vapply(times, function(t) {
        k <- which(at == t & !is.na(eff) & !is.na(W))
        if (length(k) == 0L) NA_real_ else sum(eff[k] * W[k]) / sum(W[k])
    }, numeric(1))
}
