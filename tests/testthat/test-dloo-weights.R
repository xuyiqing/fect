## dloo with weights (W, W.est, W.agg). The placebo is the weighted average of
## its valid 2x2 DiDs (Li & Strezhnev, Appendix, "Weighted imputation"):
##
##   ATT^dloo_g(t) = (1/S) sum_{h > g} sum_{s != t} V_hs DiD_g,t(h, s),
##
## with V_hs the comparison group's total fit weight at s, applied with every
## unit as its own group (the level of fect's fixed effects): each 2x2 compares
## the same units at the same weights in both periods. When every unit's share
## of its cohort's weight is constant over time (unit weights, w_i * l_s,
## w_i * l_gs) this is the paper's cohort-level formula. These tests check the
## overlay against both forms, against the literal weighted re-fit on each
## restricted pool (equal whenever the weights factor as w_i * l_s), and the
## closed-form rescalings.

skip_on_cran()

## balanced, staggered, no-reversal panel; `wtype` sets the weight column w:
## "unit" w_i, "factor" w_i * l_t, "gfactor" w_i * l_gt (cohort-specific
## period factors), "free" w_it, "const" 3
make_wpanel <- function(wtype = "unit", TT = 8, cohorts = c(4, 6, Inf),
                        n_per = 20, seed = 7, covariates = FALSE) {
    set.seed(seed)
    lt <- runif(TT, 0.5, 2)
    if (wtype == "gfactor")
        lgt <- matrix(runif(length(cohorts) * TT, 0.5, 2), length(cohorts))
    rows <- list(); id <- 0
    for (g in cohorts) for (u in seq_len(n_per)) {
        id <- id + 1
        tr <- is.finite(g)
        ## a cohort-specific trend, so the placebos are not all ~0
        y  <- rnorm(1) + 0.1 * (1:TT) + (if (tr) 0.3 / g else 0) * (1:TT)^1.5 +
              rnorm(TT, 0, 0.4)
        x1 <- rnorm(TT) + (if (tr) 0.9 / g else 0.05) * (1:TT)
        x2 <- rnorm(TT, sd = 0.5)
        if (covariates) y <- y + 0.8 * x1 - 0.5 * x2
        d  <- as.integer(tr & (1:TT) >= g)
        y  <- y + 2 * d
        wi <- runif(1, 0.3, 3)
        w  <- switch(wtype, unit = rep(wi, TT), factor = wi * lt,
                     gfactor = wi * lgt[match(g, cohorts), ],
                     free = runif(TT, 0.3, 3), const = rep(3, TT))
        rows[[length(rows) + 1]] <- data.frame(id = id, time = 1:TT, Y = y,
                                               D = d, X1 = x1, X2 = x2, w = w)
    }
    do.call(rbind, rows)
}

first_treat <- function(dat) {
    ft <- tapply(seq_len(nrow(dat)), dat$id, function(ix) {
        w <- which(dat$D[ix] == 1); if (length(w) == 0) Inf else min(dat$time[ix][w])
    })
    ft[as.character(dat$id)]
}

## The definition, from cell means of `yvar`. `wf` weights the comparison
## cohorts and the 2x2 terms, `wa` the tested cohort and the aggregation.
bf_def <- function(dat, wf, wa, correct = FALSE, yvar = "Y") {
    dat$g <- first_treat(dat)
    wm <- function(w) tapply(w * dat[[yvar]], list(dat$g, dat$time), sum) /
                      tapply(w, list(dat$g, dat$time), sum)
    Cf <- wm(wf); Ca <- wm(wa)
    Vf <- tapply(wf, list(dat$g, dat$time), sum)
    Wa <- tapply(wa, list(dat$g, dat$time), sum)
    allg <- sort(unique(dat$g)); gs <- allg[is.finite(allg)]
    cell <- list()
    for (g in gs) {
        pre <- 1:(g - 1); if (length(pre) < 2) next
        L <- as.character(allg[allg > g]); G <- as.character(g)
        for (t in pre) {
            B <- if (correct) pre else setdiff(pre, t)
            num <- 0; S <- 0
            for (h in L) for (s in B) {
                did <- Ca[G, t] - Ca[G, s] - Cf[h, t] + Cf[h, s]
                num <- num + Vf[h, s] * did; S <- S + Vf[h, s]
            }
            cell[[length(cell) + 1]] <- data.frame(
                g = g, t = t, event.time = t - g + 1, val = num / S,
                wagg = Wa[G, t])
        }
    }
    cell <- do.call(rbind, cell)
    agg <- sapply(split(cell, cell$event.time),
                  function(d) sum(d$wagg * d$val) / sum(d$wagg))
    list(cell = cell, agg = agg)
}

## The definition with every unit as its own group: for each tested unit i,
## the V-weighted average over later-adopting units j and baselines s of
## (Z_it - Z_is) - (Z_jt - Z_js), with V = w_js (fit weights); the tested units
## are then averaged with their aggregation weights at t, and the cells over
## cohorts with the cohort's aggregation weight at t. `zfun(g, t)`, if given,
## returns the outcome column to use for cell (g, t).
bf_unit <- function(dat, wf, wa, correct = FALSE, yvar = "Y", zfun = NULL) {
    dat$g <- first_treat(dat)
    ids <- sort(unique(dat$id)); TT <- max(dat$time)
    wide <- function(v) {
        m <- matrix(NA_real_, TT, length(ids))
        m[cbind(dat$time, match(dat$id, ids))] <- v
        m
    }
    WF <- wide(wf); WA <- wide(wa)
    gu <- tapply(dat$g, dat$id, function(v) v[1])[as.character(ids)]
    allg <- sort(unique(dat$g)); gs <- allg[is.finite(allg)]
    cell <- list()
    for (g in gs) {
        pre <- 1:(g - 1); if (length(pre) < 2) next
        Gi <- which(gu == g); Lj <- which(gu > g)
        for (t in pre) {
            Z <- wide(if (is.null(zfun)) dat[[yvar]] else zfun(g, t))
            B <- if (correct) pre else setdiff(pre, t)
            vi <- vapply(Gi, function(i) {
                num <- 0; S <- 0
                for (j in Lj) for (s in B) {
                    num <- num + WF[s, j] *
                        ((Z[t, i] - Z[s, i]) - (Z[t, j] - Z[s, j]))
                    S <- S + WF[s, j]
                }
                num / S
            }, numeric(1))
            cell[[length(cell) + 1]] <- data.frame(
                g = g, t = t, event.time = t - g + 1,
                val = sum(WA[t, Gi] * vi) / sum(WA[t, Gi]),
                wagg = sum(WA[t, Gi]))
        }
    }
    cell <- do.call(rbind, cell)
    agg <- sapply(split(cell, cell$event.time),
                  function(d) sum(d$wagg * d$val) / sum(d$wagg))
    list(cell = cell, agg = agg)
}

## The literal weighted re-fit: for each (g, t), WLS of Y on unit and time
## dummies (and covariates) over cohort g's other pre-periods and the later
## adopters' periods before g; the placebo is cohort g's weighted mean
## residual at t, aggregated over cohorts with the cohort's weight at t.
bf_refit <- function(dat, covars = NULL) {
    dat$g <- first_treat(dat)
    allg <- sort(unique(dat$g)); gs <- allg[is.finite(allg)]
    f <- stats::as.formula(paste("Y ~", paste(c(covars, "factor(id)",
                                                "factor(time)"), collapse = "+")))
    cell <- list()
    for (g in gs) {
        pre <- 1:(g - 1); if (length(pre) < 2) next
        for (t in pre) {
            pool <- dat[dat$time < g & dat$g >= g & !(dat$g == g & dat$time == t), ]
            m    <- stats::lm(f, data = pool, weights = pool$w)
            tgt  <- dat[dat$g == g & dat$time == t, ]
            r    <- tgt$Y - stats::predict(m, newdata = tgt)
            cell[[length(cell) + 1]] <- data.frame(
                event.time = t - g + 1, val = sum(tgt$w * r) / sum(tgt$w),
                wagg = sum(tgt$w))
        }
    }
    cell <- do.call(rbind, cell)
    sapply(split(cell, cell$event.time),
           function(d) sum(d$wagg * d$val) / sum(d$wagg))
}

fit_w <- function(dat, f = Y ~ D, ...) {
    suppressMessages(suppressWarnings(
        fect(f, data = dat, index = c("id", "time"), method = "fe",
             force = "two-way", se = TRUE, nboots = 20, parallel = FALSE,
             seed = 1, dloo = TRUE, ...)))
}
pre_att <- function(fit) {
    a <- fit$pre.est.att[, "ATT"]; names(a) <- rownames(fit$pre.est.att); a
}
same <- function(fit, ref, tol = 1e-8) {
    a <- pre_att(fit)
    expect_equal(unname(a[names(ref)]), unname(ref), tolerance = tol)
}

## ---- the definition ------------------------------------------------------

test_that("weighted dloo reproduces the weighted 2x2 definition", {
    for (wt in c("unit", "factor")) {
        dat <- make_wpanel(wt)
        same(fit_w(dat, W = "w"), bf_def(dat, dat$w, dat$w)$agg)
        same(fit_w(dat, W = "w", dloo.adjust = TRUE),
             bf_def(dat, dat$w, dat$w, correct = TRUE)$agg)
    }
})

test_that("with weights that vary within units, dloo is the definition applied unit by unit", {
    dat <- make_wpanel("free")
    fit <- fit_w(dat, W = "w")
    same(fit, bf_unit(dat, dat$w, dat$w)$agg)
    same(fit_w(dat, W = "w", dloo.adjust = TRUE),
         bf_unit(dat, dat$w, dat$w, correct = TRUE)$agg)
    ## the same from the in-sample residuals: the paper's construction from
    ## the single fit (each unit's fixed effect cancels within the unit)
    ids <- sort(unique(dat$id)); tt <- sort(unique(dat$time))
    dat$eff <- fit$eff[cbind(match(dat$time, tt), match(dat$id, ids))]
    same(fit, bf_unit(dat, dat$w, dat$w, yvar = "eff")$agg)
    ## and not the cohort-level formula, which mixes in composition changes
    expect_gt(max(abs(pre_att(fit)[names(bf_def(dat, dat$w, dat$w)$agg)] -
                      bf_def(dat, dat$w, dat$w)$agg)), 1e-3)
    ## the two roles separately
    one <- rep(1, nrow(dat))
    same(fit_w(dat, W.est = "w"), bf_unit(dat, dat$w, one)$agg)
    same(fit_w(dat, W.agg = "w"), bf_unit(dat, one, dat$w)$agg)
})

test_that("when within-cohort weight shares are constant, the unit and cohort forms agree", {
    for (wt in c("unit", "factor", "gfactor")) {
        dat <- make_wpanel(wt)
        u <- bf_unit(dat, dat$w, dat$w)
        expect_equal(u$cell$val, bf_def(dat, dat$w, dat$w)$cell$val,
                     tolerance = 1e-10)
        same(fit_w(dat, W = "w"), u$agg)
    }
})

test_that("weights that drift toward high-level units do not create placebo trends", {
    ## Unit-level parallel trends hold exactly; within the treated cohorts the
    ## weights move toward units with high fixed effects over time. fect's
    ## unit-FE imputation is unaffected (each unit is compared with itself),
    ## and so is the placebo; the cohort-level formula is not.
    set.seed(11)
    TT <- 8; rows <- list(); id <- 0
    for (g in c(4, 6, Inf)) for (u in 1:40) {
        id <- id + 1; a <- rnorm(1, 0, 2)
        d  <- as.integer(is.finite(g) & (1:TT) >= g)
        w  <- if (is.finite(g)) exp(2.5 * (a / 2) * ((1:TT) - 4.5) / TT) else rep(1, TT)
        rows[[id]] <- data.frame(id = id, time = 1:TT, D = d, w = w,
                                 Y = a + 0.3 * (1:TT) + rnorm(TT, 0, 0.3) + 2 * d)
    }
    dat <- do.call(rbind, rows)
    fit <- fit_w(dat, W = "w")
    same(fit, bf_unit(dat, dat$w, dat$w)$agg)
    expect_lt(max(abs(pre_att(fit))), 0.3)
    expect_gt(max(abs(bf_def(dat, dat$w, dat$w)$agg)), 1)
})

test_that("the tested cell enters its own placebo only as the observed outcome", {
    ## +1 on every unit of cohort g at the tested period t moves the (g, t)
    ## placebo by exactly 1: none of it leaks into the counterfactual
    dat <- make_wpanel("free")
    dat$g <- first_treat(dat)
    cellval <- function(d) {
        fit <- fit_w(d, W = "w")
        ids <- sort(unique(d$id))
        Wm  <- matrix(NA_real_, max(d$time), length(ids))
        Wm[cbind(d$time, match(d$id, ids))] <- d$w
        prep <- .dloo_prepare(fit, "not-yet-treated", W = Wm,
                              W.in.fit = TRUE, W.in.agg = TRUE)
        ev <- .dloo_eval(prep, FALSE)
        ev$cell.att[prep$cell_cohort == match(6, prep$cohorts) &
                    prep$cell_tcol == 3]
    }
    d1 <- dat; hit <- d1$g == 6 & d1$time == 3; d1$Y[hit] <- d1$Y[hit] + 1
    expect_equal(cellval(d1) - cellval(dat), 1, tolerance = 1e-8)
})

test_that("covariates with weights that vary within units, dloo.beta = \"common\"", {
    dat <- make_wpanel("free", covariates = TRUE)
    ## the fit's own beta; the unit-level definition on Y - X beta
    fit <- fit_w(dat, Y ~ D + X1 + X2, W = "w")
    b <- c(fit$beta)
    dat$Yadj <- dat$Y - dat$X1 * b[1] - dat$X2 * b[2]
    same(fit, bf_unit(dat, dat$w, dat$w, yvar = "Yadj")$agg, tol = 1e-7)
})

test_that("dloo.beta = \"cohort\" stops with unequal fit weights and runs otherwise", {
    dat <- make_wpanel("unit", covariates = TRUE)
    f <- Y ~ D + X1 + X2
    expect_error(fit_w(dat, f, W = "w", dloo.beta = "cohort"),
                 "does not support fit weights")
    expect_error(fit_w(dat, f, W.est = "w", dloo.beta = "cohort"),
                 "does not support fit weights")
    ## aggregation weights alone: beta_(g,t) unweighted, as the fit
    dat$g <- first_treat(dat)
    zfun <- function(g, t) {
        pool <- dat[dat$time < g & dat$g >= g & !(dat$g == g & dat$time == t), ]
        bb <- stats::coef(stats::lm(Y ~ X1 + X2 + factor(id) + factor(time),
                                    data = pool))[c("X1", "X2")]
        dat$Y - dat$X1 * bb[1] - dat$X2 * bb[2]
    }
    one <- rep(1, nrow(dat))
    same(fit_w(dat, f, W.agg = "w", dloo.beta = "cohort"),
         bf_unit(dat, one, dat$w, zfun = zfun)$agg, tol = 1e-7)
    ## equal weights are the unweighted fit
    dat$w3 <- 3
    expect_equal(pre_att(fit_w(dat, f, W = "w3", dloo.beta = "cohort")),
                 pre_att(fit_w(dat, f, dloo.beta = "cohort")), tolerance = 1e-8)
    ## no covariates: no per-cell coefficients, so no stop
    expect_no_error(fit_w(dat, W = "w", dloo.beta = "cohort"))
})

test_that("a message says when the fit weights do not split into unit x period", {
    msgs <- function(...) {
        m <- character()
        withCallingHandlers(
            suppressWarnings(fect(Y ~ D, index = c("id", "time"), method = "fe",
                                  force = "two-way", se = TRUE, nboots = 10,
                                  parallel = FALSE, seed = 1, dloo = TRUE, ...)),
            message = function(c) {
                m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage")
            })
        sum(grepl("do not split into a unit weight", m))
    }
    for (wt in c("unit", "factor", "const")) {
        dat <- make_wpanel(wt)
        expect_identical(msgs(data = dat, W = "w"), 0L)
    }
    for (wt in c("gfactor", "free")) {
        dat <- make_wpanel(wt)
        expect_identical(msgs(data = dat, W = "w"), 1L)       # once, not per replicate
        expect_identical(msgs(data = dat, W.est = "w"), 1L)
        ## aggregation weights never break the re-fit equality
        expect_identical(msgs(data = dat, W.agg = "w"), 0L)
    }
})

test_that("aggregation weights of any form keep the re-fit equality", {
    dat <- make_wpanel("free")
    dat$g <- first_treat(dat)
    refit_agg <- function(dat) {
        allg <- sort(unique(dat$g)); gs <- allg[is.finite(allg)]; cell <- list()
        for (g in gs) for (t in seq_len(g - 1)) {
            if (g - 1 < 2) next
            pool <- dat[dat$time < g & dat$g >= g & !(dat$g == g & dat$time == t), ]
            m    <- stats::lm(Y ~ factor(id) + factor(time), data = pool)
            tgt  <- dat[dat$g == g & dat$time == t, ]
            r    <- tgt$Y - stats::predict(m, newdata = tgt)
            cell[[length(cell) + 1]] <- data.frame(
                event.time = t - g + 1, val = sum(tgt$w * r) / sum(tgt$w),
                wagg = sum(tgt$w))
        }
        cell <- do.call(rbind, cell)
        sapply(split(cell, cell$event.time),
               function(d) sum(d$wagg * d$val) / sum(d$wagg))
    }
    same(fit_w(dat, W.agg = "w"), refit_agg(dat))
})

test_that(".dloo_weights_factor detects unit x period weights", {
    ctrl <- matrix(TRUE, 5, 4); ctrl[4:5, 1] <- FALSE; ctrl[5, 2] <- FALSE
    a <- c(1, 2, 0.5, 3); b <- c(1, 1.5, 0.7, 2, 1.1)
    W <- outer(b, a)
    expect_true(.dloo_weights_factor(W, ctrl))
    W2 <- W; W2[2, 3] <- W2[2, 3] * 1.1
    expect_false(.dloo_weights_factor(W2, ctrl))
    W3 <- W; W3[5, 1] <- 99                    # off the control cells: ignored
    expect_true(.dloo_weights_factor(W3, ctrl))
})

test_that("W.est alone weights the comparisons; W.agg alone the tested cohort and aggregation", {
    dat <- make_wpanel("unit")
    one <- rep(1, nrow(dat))
    fe  <- fit_w(dat, W.est = "w")
    same(fe, bf_def(dat, dat$w, one)$agg)
    fa  <- fit_w(dat, W.agg = "w")
    same(fa, bf_def(dat, one, dat$w)$agg)
})

test_that("constant weights give the unweighted dloo", {
    dat <- make_wpanel("const")
    expect_equal(pre_att(fit_w(dat, W = "w")), pre_att(fit_w(dat)),
                 tolerance = 1e-10)
})

test_that("weights change the dloo placebos", {
    dat <- make_wpanel("unit")
    expect_gt(max(abs(pre_att(fit_w(dat, W = "w")) - pre_att(fit_w(dat)))), 1e-3)
})

## ---- the re-fit and the closed forms ---------------------------------------

test_that("with unit or factored weights, dloo equals the literal weighted re-fit", {
    for (wt in c("unit", "factor")) {
        dat <- make_wpanel(wt)
        same(fit_w(dat, W = "w"), bf_refit(dat))
    }
})

test_that("with covariates and factored weights, dloo (common beta) equals the re-fit on Y - X beta-hat", {
    dat <- make_wpanel("factor", covariates = TRUE)
    fit <- fit_w(dat, Y ~ D + X1 + X2, W = "w")
    b <- c(fit$beta)
    dat$Y <- dat$Y - dat$X1 * b[1] - dat$X2 * b[2]
    same(fit, bf_refit(dat), tol = 1e-7)
})

test_that("factored weights: dloo is the paper's closed form in the in-sample placebos", {
    ## The closed form uses the fit's first-order conditions (residuals sum to
    ## zero over each margin), so the fit must be converged tightly; the
    ## overlay itself is exact at any tolerance (the FE cancel in each 2x2).
    dat <- make_wpanel("factor", cohorts = c(3, 5, 7, Inf))
    fit <- fit_w(dat, W = "w", tol = 1e-12, max.iteration = 1e5)
    dat$g <- first_treat(dat)
    ids <- sort(unique(dat$id)); tt <- sort(unique(dat$time))
    dat$eff <- fit$eff[cbind(match(dat$time, tt), match(dat$id, ids))]
    ## w_it = w_i * l_t: recover l_t (up to scale) from any one unit
    l   <- dat$w[dat$id == 1] / dat$w[dat$id == 1][1]
    Wg  <- tapply(dat$w / l[dat$time], dat$g, function(x) sum(x) / length(l))
    A   <- tapply(dat$w * dat$eff, list(dat$g, dat$time), sum) /
           tapply(dat$w, list(dat$g, dat$time), sum)
    cl  <- bf_def(dat, dat$w, dat$w)$cell
    allg <- as.numeric(names(Wg))
    for (k in seq_len(nrow(cl))) {
        g <- cl$g[k]; t <- cl$t[k]; G <- as.character(g)
        Lg <- sum(l[1:(g - 1)])
        Wt <- sum(Wg[allg > t]); Wl <- sum(Wg[allg > g])
        early <- allg[allg > t & allg < g]
        contam <- sum(vapply(early, function(h)
            Wg[as.character(h)] * (A[G, t] - A[as.character(h), t]), numeric(1))) / Wt
        closed <- Lg * Wt / ((Lg - l[t]) * Wl) * (A[G, t] - contam)
        expect_equal(unname(closed), cl$val[k], tolerance = 1e-8)
    }
})

test_that("dloo.adjust rescales dloo by (L_g - l_t) / L_g under factored weights", {
    dat <- make_wpanel("factor", cohorts = c(5, Inf))   # one cohort: no pooling
    l   <- dat$w[dat$id == 1] / dat$w[dat$id == 1][1]
    a0  <- pre_att(fit_w(dat, W = "w"))
    a1  <- pre_att(fit_w(dat, W = "w", dloo.adjust = TRUE))
    t   <- as.numeric(names(a0)) + 5 - 1                # calendar period
    expect_equal(unname(a1), unname(a0 * (sum(l[1:4]) - l[t]) / sum(l[1:4])),
                 tolerance = 1e-8)
})

## ---- groups and inference ----------------------------------------------------

test_that("group partitions the pooled weighted dloo exactly", {
  for (wt in c("unit", "free")) {
    dat <- make_wpanel(wt)
    dat$grp <- ifelse(dat$id %% 2 == 0, "a", "b")
    fit <- fit_w(dat, W = "w", group = "grp")
    dat$g <- first_treat(dat)
    pooled <- pre_att(fit)
    gout <- fit$pre.est.group.output
    for (et in names(pooled)) {
        num <- 0; den <- 0
        for (gl in names(gout)) {
            ge <- gout[[gl]]$pre.est.att
            if (!et %in% rownames(ge)) next
            ## the subgroup's aggregation weight at this event time
            wk <- sum(dat$w[dat$grp == gl & is.finite(dat$g) &
                            dat$time - dat$g + 1 == as.numeric(et) &
                            dat$g - 1 >= 2])
            num <- num + wk * ge[et, "ATT"]; den <- den + wk
        }
        expect_equal(num / den, unname(pooled[et]), tolerance = 1e-8)
    }
  }
})

test_that("weighted dloo inference runs (bootstrap and jackknife)", {
    dat <- make_wpanel("unit")
    for (vt in c("bootstrap", "jackknife")) {
        fit <- fit_w(dat, W = "w", vartype = vt)
        expect_true(all(is.finite(fit$pre.est.att[, "S.E."])))
        expect_true(all(fit$pre.est.att[, "S.E."] > 0))
        expect_false(is.null(fit$dloo.test.out))
    }
})

test_that("with weights that do not factor, the re-fit no longer equals the definition", {
    ## the paper's caveat: only factored weights make the two coincide
    dat <- make_wpanel("free")
    expect_gt(max(abs(pre_att(fit_w(dat, W = "w"))[names(bf_refit(dat))] -
                      bf_refit(dat))), 1e-6)
})
