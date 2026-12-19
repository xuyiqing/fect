## Tests for the double leave-one-out (dloo) pre-trend placebo flags on fect().
##
## dloo is a closed-form overlay on the in-sample fit (R/dloo.R): it fills the
## same pre.est.att / pre.att.bound / pre.att.boot slots as `loo`, but without
## re-fitting. These tests verify the overlay reproduces the DEFINITION of the
## estimator (2x2 DiDs of cohort means) to machine precision, that
## `dloo.adjust = TRUE` yields Liu's pre-treatment-average baseline
## ((g-2)/(g-1) rescaling), and that the balanced/staggered guards fire.

skip_on_cran()

## ---- helpers ---------------------------------------------------------------

## balanced, staggered, no-reversal panel
make_panel <- function(TT = 8, cohorts = c(4, 6, Inf), n_per = 25, sd = 0.4,
                       seed = 42) {
    set.seed(seed)
    rows <- list(); id <- 0
    for (g in cohorts) for (u in seq_len(n_per)) {
        id <- id + 1
        y <- rnorm(1) + 0.1 * (1:TT) + rnorm(TT, 0, sd)
        d <- as.integer(!is.infinite(g) & (1:TT) >= g)
        if (!is.infinite(g)) y <- y + d * 2.0
        rows[[length(rows) + 1]] <- data.frame(id = id, time = 1:TT, Y = y, D = d)
    }
    do.call(rbind, rows)
}

## brute-force dloo / average baseline straight from the definition:
## size-weighted aggregate over cohorts of the 2x2-DiD-of-means estimator.
bruteforce_agg <- function(dat, correct = FALSE) {
    firsttreat <- tapply(seq_len(nrow(dat)), dat$id, function(ix) {
        w <- which(dat$D[ix] == 1); if (length(w) == 0) Inf else min(dat$time[ix][w])
    })
    dat$g <- firsttreat[as.character(dat$id)]
    Ybar  <- tapply(dat$Y, list(dat$g, dat$time), mean)
    Nsize <- tapply(dat$id, dat$g, function(x) length(unique(x)))
    gs   <- sort(unique(dat$g[is.finite(dat$g)]))
    allg <- sort(unique(dat$g))
    cell <- list()
    for (g in gs) {
        pre    <- 1:(g - 1)
        later  <- allg[allg > g]
        Nlater <- sum(Nsize[as.character(later)])
        for (t in pre) {
            tp_set <- if (correct) pre else setdiff(pre, t)
            num <- 0
            for (gp in later) for (tp in tp_set) {
                did <- Ybar[as.character(g), as.character(t)] -
                       Ybar[as.character(g), as.character(tp)] -
                       Ybar[as.character(gp), as.character(t)] +
                       Ybar[as.character(gp), as.character(tp)]
                num <- num + Nsize[as.character(gp)] * did
            }
            denom <- (if (correct) (g - 1) else (g - 2)) * Nlater
            cell[[length(cell) + 1]] <- data.frame(
                event.time = t - g + 1, val = num / denom,
                Nsize_g = as.numeric(Nsize[as.character(g)]))
        }
    }
    cell <- do.call(rbind, cell)
    ag <- tapply(seq_len(nrow(cell)), cell$event.time, function(ix)
        sum(cell$val[ix] * cell$Nsize_g[ix]) / sum(cell$Nsize_g[ix]))
    data.frame(event.time = as.numeric(names(ag)), ATT = as.numeric(ag))
}

fit_dloo <- function(dat, correct = FALSE, ...) {
    suppressMessages(fect(
        Y ~ D, data = dat, index = c("id", "time"),
        method = "fe", force = "two-way",
        dloo = TRUE, dloo.adjust = correct,
        parallel = FALSE, nboots = 50, seed = 1, ...))
}

## balanced staggered panel with a subgroup label MIXED within each cohort
make_panel_grp <- function(TT = 8, cohorts = c(4, 6, Inf), n_per = 30,
                           sd = 0.4, seed = 42) {
    set.seed(seed); rows <- list(); id <- 0
    for (g in cohorts) for (u in seq_len(n_per)) {
        id  <- id + 1
        grp <- if (u %% 2 == 0) "A" else "B"
        y   <- rnorm(1) + 0.1 * (1:TT) + (grp == "A") * 0.3 + rnorm(TT, 0, sd)
        d   <- as.integer(!is.infinite(g) & (1:TT) >= g)
        if (!is.infinite(g)) y <- y + d * 2.0
        rows[[length(rows) + 1]] <-
            data.frame(id = id, time = 1:TT, Y = y, D = d, grp = grp)
    }
    do.call(rbind, rows)
}

## Independent brute force of the subgroup-wise dloo: the per-unit raw-Y placebo
## val_j(t) = D_t^j - mean_{t' in B}(D_{t'}^j), D_s^j = Y[s,j] - Ybar_later_g(s),
## averaged within each subgroup. (The FEs cancel in the DiD, so this equals the
## overlay's per-unit contribution; shared later-adopter controls.)
bruteforce_group <- function(dat, correct = FALSE) {
    ft <- tapply(seq_len(nrow(dat)), dat$id, function(ix) {
        w <- which(dat$D[ix] == 1); if (length(w) == 0) Inf else min(dat$time[ix][w])
    })
    dat$g <- ft[as.character(dat$id)]
    Ybar  <- tapply(dat$Y, list(dat$g, dat$time), mean)
    Nsize <- tapply(dat$id, dat$g, function(x) length(unique(x)))
    allg  <- sort(unique(dat$g)); gs <- sort(unique(dat$g[is.finite(dat$g)]))
    ug    <- unique(dat[, c("id", "g", "grp")])
    out <- list()
    for (g in gs) {
        pre <- 1:(g - 1); later <- allg[allg > g]
        if (length(later) == 0) next
        Nl <- sum(Nsize[as.character(later)])
        Ylater <- sapply(pre, function(s)
            sum(Nsize[as.character(later)] *
                Ybar[as.character(later), as.character(s)]) / Nl)
        names(Ylater) <- pre
        for (j in ug$id[ug$g == g]) {
            grp <- ug$grp[ug$id == j]
            Yj  <- dat$Y[dat$id == j & dat$time %in% pre]
            names(Yj) <- dat$time[dat$id == j & dat$time %in% pre]
            Dj  <- Yj[as.character(pre)] - Ylater[as.character(pre)]
            names(Dj) <- pre
            for (t in pre) {
                B <- if (correct) pre else setdiff(pre, t)
                out[[length(out) + 1]] <- data.frame(
                    event.time = t - g + 1, grp = grp,
                    val = as.numeric(Dj[as.character(t)] - mean(Dj[as.character(B)])))
            }
        }
    }
    aggregate(val ~ event.time + grp, do.call(rbind, out), mean)
}

## ---- tests -----------------------------------------------------------------

test_that("dloo overlay reproduces the definition (2x2 DiDs) to machine precision", {
    dat <- make_panel()
    fit <- fit_dloo(dat)
    ref <- bruteforce_agg(dat, correct = FALSE)
    got <- data.frame(event.time = as.numeric(rownames(fit$pre.est.att)),
                      ATT = fit$pre.est.att[, "ATT"])
    m <- merge(got, ref, by = "event.time", suffixes = c(".overlay", ".ref"))
    expect_equal(m$ATT.overlay, m$ATT.ref, tolerance = 1e-10)
})

test_that("dloo.adjust reproduces the pre-treatment-average baseline", {
    dat  <- make_panel()
    fitc <- fit_dloo(dat, correct = TRUE)
    refc <- bruteforce_agg(dat, correct = TRUE)
    got  <- data.frame(event.time = as.numeric(rownames(fitc$pre.est.att)),
                       ATT = fitc$pre.est.att[, "ATT"])
    m <- merge(got, refc, by = "event.time", suffixes = c(".overlay", ".ref"))
    expect_equal(m$ATT.overlay, m$ATT.ref, tolerance = 1e-10)
})

test_that("dloo.adjust == (g-2)/(g-1) rescaling of dloo, cohort by cohort", {
    ## Single-cohort-of-interest panel so the event-time aggregate is one cohort
    ## and the (g-2)/(g-1) factor is unambiguous.
    dat <- make_panel(TT = 8, cohorts = c(5, Inf), n_per = 30)
    fit  <- fit_dloo(dat, correct = FALSE)
    fitc <- fit_dloo(dat, correct = TRUE)
    g <- 5
    a  <- fit$pre.est.att[, "ATT"]
    ac <- fitc$pre.est.att[, "ATT"]
    expect_equal(ac, a * (g - 2) / (g - 1), tolerance = 1e-10)
})

test_that("dloo fills the loo-compatible pre.* slots and inference", {
    dat <- make_panel()
    fit <- fit_dloo(dat)
    expect_true(isTRUE(fit$dloo))
    expect_false(isTRUE(fit$dloo.adjust))
    expect_true(all(c("ATT", "S.E.", "CI.lower", "CI.upper", "p.value",
                      "count.on") %in% colnames(fit$pre.est.att)))
    expect_equal(ncol(fit$pre.att.boot), 50)
    expect_true(all(is.finite(fit$pre.est.att[, "S.E."])))
    expect_false(is.null(fit$dloo.test.out))
    ## rows aligned to the object's own pre-treatment event times (ascending)
    expect_equal(as.numeric(rownames(fit$pre.est.att)),
                 sort(fit$time[fit$time <= 0]))
})

test_that("dloo results plot through the loo view, with the by-design notice", {
    dat <- make_panel()
    fit <- fit_dloo(dat)
    ## a dloo fit has no plain-LOO results: plot(loo = TRUE) draws the double-LOO
    ## values and warns so the user knows. Assert the warning rather than let it
    ## leak into the suite; expect_warning also fails on an error.
    expect_warning(plot(fit, loo = TRUE), "Double-leave-one-out")
})

test_that("dloo inference is the overlay applied inside fect's own bootstrap", {
    ## keep.sims retains the native replicates ONLY for this cross-check; dloo
    ## itself does not need it (the overlay is computed in-loop, no retention).
    dat <- fit_dat <- make_panel()
    fit <- fit_dloo(dat, keep.sims = TRUE)     # nboots = 50
    ## the pre-trend draws are one-per-native-replicate
    expect_false(is.null(fit$eff.boot))
    expect_equal(ncol(fit$pre.att.boot), dim(fit$eff.boot)[3])
    ## each in-loop draw EQUALS the overlay applied post-hoc to that same
    ## case-resampled replicate -- confirms the plumbing feeds the right panel
    b   <- 4
    pseudo <- list(eff = fit$eff.boot[, , b], D.dat = fit$D.boot[, , b],
                   I.dat = fit$I.boot[, , b], rawtime = fit$rawtime,
                   group = fit$group, G = NULL)
    prep <- .dloo_prepare(pseudo, "not-yet-treated")
    ev   <- .dloo_eval(prep, FALSE)
    pre.term <- sort(fit$time[fit$time <= 0])
    manual   <- ev$att[match(pre.term, ev$event.time)]
    expect_equal(unname(manual), unname(fit$pre.att.boot[, b]), tolerance = 1e-10)
})

test_that("dloo does not force keep.sims (no retained per-replicate panels)", {
    dat <- make_panel()
    fit <- fit_dloo(dat)                        # keep.sims left at default FALSE
    expect_true(is.null(fit$eff.boot))
    expect_true(all(is.finite(fit$pre.est.att[, "S.E."])))
})

test_that("dloo with group reproduces the per-subgroup definition", {
    dat <- make_panel_grp()
    fit <- fit_dloo(dat, group = "grp")
    expect_false(is.null(fit$pre.est.group.output))
    expect_setequal(names(fit$pre.est.group.output), c("A", "B"))
    ref <- bruteforce_group(dat, correct = FALSE)
    for (gname in c("A", "B")) {
        got <- fit$pre.est.group.output[[gname]]$pre.est.att
        gv  <- data.frame(event.time = as.numeric(rownames(got)),
                          ATT = got[, "ATT"])
        m   <- merge(gv, ref[ref$grp == gname, c("event.time", "val")],
                     by = "event.time")
        expect_equal(m$ATT, m$val, tolerance = 1e-10)
    }
})

test_that("dloo.adjust with group reproduces the per-subgroup definition", {
    dat <- make_panel_grp()
    fit <- fit_dloo(dat, correct = TRUE, group = "grp")
    ref <- bruteforce_group(dat, correct = TRUE)
    for (gname in c("A", "B")) {
        got <- fit$pre.est.group.output[[gname]]$pre.est.att
        gv  <- data.frame(event.time = as.numeric(rownames(got)),
                          ATT = got[, "ATT"])
        m   <- merge(gv, ref[ref$grp == gname, c("event.time", "val")],
                     by = "event.time")
        expect_equal(m$ATT, m$val, tolerance = 1e-10)
    }
})

test_that("group leaves the pooled dloo unchanged and partitions it exactly", {
    dat  <- make_panel_grp()
    fitg <- fit_dloo(dat, group = "grp")
    fit0 <- fit_dloo(dat)
    ## pooled point estimate identical with vs without the group breakdown
    expect_equal(fitg$pre.est.att[, "ATT"], fit0$pre.est.att[, "ATT"],
                 tolerance = 1e-12)
    ## count-weighted subgroup ATTs reconstruct the pooled series
    et <- as.numeric(rownames(fitg$pre.est.att))
    recon <- vapply(et, function(e) {
        num <- 0; den <- 0
        for (gname in names(fitg$pre.est.group.output)) {
            go <- fitg$pre.est.group.output[[gname]]$pre.est.att
            r  <- match(e, as.numeric(rownames(go)))
            if (!is.na(r) && !is.na(go[r, "ATT"])) {
                num <- num + go[r, "count.on"] * go[r, "ATT"]
                den <- den + go[r, "count.on"]
            }
        }
        num / den
    }, numeric(1))
    expect_equal(recon, unname(fitg$pre.est.att[, "ATT"]), tolerance = 1e-12)
})

test_that("dloo group slots plot through the loo view per subgroup", {
    dat <- make_panel_grp()
    fit <- fit_dloo(dat, group = "grp")
    expect_warning(plot(fit, loo = TRUE, show.group = "A"), "Double-leave-one-out")
    expect_warning(plot(fit, loo = TRUE, show.group = "B"), "Double-leave-one-out")
})

test_that("dloo requires staggered adoption (no reversal)", {
    dat <- make_panel()
    dat$D[dat$id == 1 & dat$time == 7] <- 0   # induce a reversal
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "fe", dloo = TRUE, parallel = FALSE)),
        "staggered")
})

test_that("dloo requires a balanced pre-treatment panel", {
    dat <- make_panel()
    ## drop a pre-treatment cell of a treated (cohort g = 4) unit
    treated4 <- min(dat$id[dat$D == 1 & dat$time == 4])
    dat <- dat[!(dat$id == treated4 & dat$time == 2), ]
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "fe", dloo = TRUE, parallel = FALSE,
                              na.rm = TRUE)),
        "balanced")
})

test_that("post-treatment missingness is allowed under dloo", {
    dat <- make_panel()
    ## drop a POST-treatment cell of a cohort g = 4 unit (period 8 > 4)
    treated4 <- min(dat$id[dat$D == 1 & dat$time == 4])
    dat <- dat[!(dat$id == treated4 & dat$time == 8), ]
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "fe", dloo = TRUE, parallel = FALSE,
                              na.rm = TRUE)),
        NA)
})

test_that("dloo.adjust requires dloo, and incompatible options error", {
    dat <- make_panel()
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "fe", dloo.adjust = TRUE, parallel = FALSE)),
        "dloo.adjust")
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "fe", dloo = TRUE, loo = TRUE, parallel = FALSE)),
        "simultaneously")
})

test_that("dloo hard-stops on non-fe methods (ife / mc)", {
    dat <- make_panel()
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "ife", dloo = TRUE, parallel = FALSE)),
        "two-way fixed-effects")
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "mc", dloo = TRUE, parallel = FALSE)),
        "two-way fixed-effects")
})

test_that("dloo runs for ife with no factors and matches fe (issue #216)", {
    dat <- make_panel()
    for (adj in c(FALSE, TRUE)) {
        fe <- fit_dloo(dat, correct = adj, min.T0 = 1)
        ## r = 0 with CV off, and no r with CV = FALSE (falls back to r = 0)
        for (rr in list(0, NULL)) {
            fi <- suppressMessages(fect(
                Y ~ D, data = dat, index = c("id", "time"),
                method = "ife", r = rr, CV = FALSE, force = "two-way",
                dloo = TRUE, dloo.adjust = adj, min.T0 = 1,
                parallel = FALSE, nboots = 50, seed = 1))
            expect_equal(fi$pre.est.att, fe$pre.est.att, tolerance = 1e-10)
            expect_equal(fi$est.avg, fe$est.avg, tolerance = 1e-10)
        }
    }
})

test_that("dloo still stops for ife with factors or with CV", {
    dat <- make_panel()
    for (args in list(list(r = 1, CV = FALSE), list(r = 0, CV = TRUE),
                      list(r = c(0, 2)))) {
        expect_error(
            suppressMessages(do.call(fect, c(list(
                Y ~ D, data = dat, index = c("id", "time"),
                method = "ife", dloo = TRUE, parallel = FALSE), args))),
            "two-way fixed-effects")
    }
})

test_that("dloo CIs follow ci.method, matching fect's own machinery", {
    dat <- make_panel()
    fn <- fit_dloo(dat)                                   # normal (default)
    fb <- suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
              method = "fe", force = "two-way", dloo = TRUE, parallel = FALSE,
              nboots = 200, seed = 1, ci.method = "basic"))
    att <- fn$pre.est.att[, "ATT"]
    ## normal CIs are symmetric about ATT; basic CIs come from .basic_ci_shifted
    expect_equal((fn$pre.est.att[, "CI.lower"] + fn$pre.est.att[, "CI.upper"]) / 2,
                 att, tolerance = 1e-9)
    cm <- .basic_ci_shifted(fb$pre.est.att[, "ATT"], fb$pre.att.boot, 0.05, FALSE)
    expect_equal(unname(fb$pre.est.att[, "CI.lower"]), unname(cm[, 1]), tolerance = 1e-10)
    expect_equal(unname(fb$pre.est.att[, "CI.upper"]), unname(cm[, 2]), tolerance = 1e-10)
    ## point estimates are identical regardless of CI method
    expect_equal(fb$pre.est.att[, "ATT"], att, tolerance = 1e-12)
})

test_that("plot(fit, dloo = TRUE) renders (distinct dloo view)", {
    dat <- make_panel()
    fit <- fit_dloo(dat)
    expect_error(plot(fit, dloo = TRUE), NA)
})

## balanced staggered panel where the subgroup PREDICTS adoption timing, so the
## subgroups span DIFFERENT pre-windows (A reaches -6, B only -4). This is the
## normal case whenever the group is a region / sector / state; make_panel_grp
## deliberately mixes the label within cohort, so it never exercises this.
make_panel_grp_staggered <- function(TT = 10, n_per = 15, sd = 0.4, seed = 11) {
    set.seed(seed); rows <- list(); id <- 0
    spec <- list(list(grp = "A", g = 8), list(grp = "A", g = Inf),
                 list(grp = "B", g = 6), list(grp = "B", g = Inf))
    for (s in spec) for (u in seq_len(n_per)) {
        id <- id + 1
        y <- rnorm(1) + 0.1 * (1:TT) + rnorm(TT, 0, sd)
        d <- as.integer(!is.infinite(s$g) & (1:TT) >= s$g)
        if (!is.infinite(s$g)) y <- y + d * 2
        rows[[length(rows) + 1]] <-
            data.frame(id = id, time = 1:TT, Y = y, D = d, grp = s$grp)
    }
    do.call(rbind, rows)
}

test_that("each dloo subgroup is built on its own event-time axis, like loo", {
    dat <- make_panel_grp_staggered()
    fit <- fit_dloo(dat, group = "grp")

    ## pooled reaches back to the earliest cohort (6 -> -6 via cohort 8's window)
    pooled.et <- as.numeric(rownames(fit$pre.est.att))

    for (g in c("A", "B")) {
        pre <- as.numeric(rownames(fit$pre.est.group.output[[g]]$pre.est.att))
        on  <- as.numeric(rownames(fit$est.group.output[[g]]$att.on))
        ## the subgroup's pre-window must start where its own att.on window does
        expect_equal(min(pre), min(on))
        ## contiguous and ending at 0
        expect_equal(pre, seq(min(pre), 0))
        ## no all-NA padding rows survive
        expect_true(all(is.finite(fit$pre.est.group.output[[g]]$pre.est.att[, "ATT"])))
        ## boot rows track the same axis
        expect_equal(nrow(fit$pre.est.group.output[[g]]$pre.att.boot), length(pre))
    }

    ## B adopts at 6 and so spans a strictly shorter pre-window than the pool
    etB <- as.numeric(rownames(fit$pre.est.group.output[["B"]]$pre.est.att))
    expect_true(min(etB) > min(pooled.et))

    ## the failure this guards: plot errored with "argument of length 0"
    for (g in c("A", "B")) {
        expect_error(plot(fit, dloo = TRUE, show.group = g), NA)
    }
})

test_that("dloo rejects vartype it has no overlay hook for", {
    ## Only the case-resampling / jackknife worker carries the .dloo_boot_draw
    ## hook. method = "fe" is rewritten to "ife" internally, which used to route
    ## vartype = "parametric" into a worker returning no dloo.pre -- failing with
    ## "number of items to replace..." only after the whole bootstrap had run.
    dat <- make_panel()
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "fe", force = "two-way", dloo = TRUE,
                              se = TRUE, vartype = "parametric",
                              time.component.from = "nevertreated",
                              nboots = 10, parallel = FALSE)),
        "vartype")
    ## jackknife IS supported and must keep working
    expect_error(
        suppressMessages(fect(Y ~ D, data = dat, index = c("id", "time"),
                              method = "fe", force = "two-way", dloo = TRUE,
                              se = TRUE, vartype = "jackknife",
                              parallel = FALSE)),
        NA)
})

test_that("dloo is invariant to how the time index is typed", {
    ## .dloo_prepare ranks the time axis rather than reading calendar values.
    ## Before that, a Date index silently produced all-NA point estimates with a
    ## fully populated S.E. column (the bootstrap path already ranked).
    dat <- make_panel()
    ref <- fit_dloo(dat)$pre.est.att[, "ATT"]
    expect_true(all(is.finite(ref)))

    ## Date index
    dd <- dat; dd$time <- as.Date("2000-01-01") + (dd$time - 1L) * 365L
    got <- fit_dloo(dd)$pre.est.att[, "ATT"]
    expect_true(all(is.finite(got)))
    expect_equal(unname(got), unname(ref), tolerance = 1e-10)

    ## irregular (gappy) numeric calendar -- event time is a row-index difference,
    ## so the estimates must not move
    dg <- dat; map <- c(1, 2, 3, 4, 9, 10, 25, 26)
    dg$time <- map[dg$time]
    got2 <- fit_dloo(dg)$pre.est.att[, "ATT"]
    expect_equal(unname(got2), unname(ref), tolerance = 1e-10)
})

## ---- covariates -------------------------------------------------------------
## With covariates the unit and time effects still cancel in the DiD, but
## X beta does not. dloo.beta = "common" (default since 2.5.2) takes the DiD of
## Y - X beta-hat with the fit's own beta; "cohort" (the only behavior in 2.4.6
## to 2.5.1) re-estimates beta for each (cohort, tested period) on the pool the
## re-fit uses (R/dloo.R, issue #204).

## balanced staggered panel with two time-varying covariates whose paths
## differ by cohort, so X beta does not cancel in the DiD
make_panel_x <- function(TT = 8, cohorts = c(4, 6, Inf), n_per = 25, sd = 0.4,
                         seed = 42) {
    set.seed(seed)
    rows <- list(); id <- 0
    for (g in cohorts) for (u in seq_len(n_per)) {
        id <- id + 1
        tr <- !is.infinite(g)
        x1 <- rnorm(TT) + (if (tr) 0.9 / g else 0.05) * (1:TT) * 3
        x2 <- rnorm(TT, sd = 0.5) + (if (tr) 0.2 else 0) * (1:TT)
        y  <- rnorm(1) + 0.1 * (1:TT) + 0.8 * x1 - 0.5 * x2 + rnorm(TT, 0, sd)
        d  <- as.integer(tr & (1:TT) >= g)
        if (tr) y <- y + d * 2.0
        rows[[length(rows) + 1]] <- data.frame(id = id, time = 1:TT, Y = y,
                                               D = d, X1 = x1, X2 = x2)
    }
    do.call(rbind, rows)
}

fit_dloo_x <- function(dat, correct = FALSE, beta = "cohort", ...) {
    suppressMessages(fect(
        Y ~ D + X1 + X2, data = dat, index = c("id", "time"),
        method = "fe", force = "two-way",
        dloo = TRUE, dloo.adjust = correct, dloo.beta = beta,
        parallel = FALSE, nboots = 50, seed = 1, ...))
}

## The literal definition: for each cohort g and tested period t, fit Y on X
## with unit and time dummies (lm) over cohort g's pre-periods other than t and
## the later-adopting / never-treated units' periods before g; the placebo is
## cohort g's mean residual at t. dloo.adjust is (g-2)/(g-1) times it.
bruteforce_refit_x <- function(dat, correct = FALSE, xvars = c("X1", "X2")) {
    ft <- tapply(seq_len(nrow(dat)), dat$id, function(ix) {
        w <- which(dat$D[ix] == 1); if (length(w) == 0) Inf else min(dat$time[ix][w])
    })
    dat$g <- as.numeric(ft[as.character(dat$id)])
    gs    <- sort(unique(dat$g[is.finite(dat$g)]))
    allg  <- sort(unique(dat$g))
    Nsize <- tapply(dat$id, dat$g, function(x) length(unique(x)))
    f     <- stats::reformulate(c(xvars, "factor(id)", "factor(time)"), "Y")
    cell  <- list()
    for (g in gs) {
        pre   <- seq_len(g - 1)
        later <- allg[allg > g]
        if (length(pre) < 2 || length(later) == 0) next
        for (t in pre) {
            pool <- dat[(dat$g == g & dat$time %in% setdiff(pre, t)) |
                        (dat$g %in% later & dat$time %in% pre), ]
            m    <- stats::lm(f, data = pool)
            test <- dat[dat$g == g & dat$time == t, ]
            val  <- mean(test$Y - stats::predict(m, newdata = test))
            if (correct) val <- val * (g - 2) / (g - 1)
            cell[[length(cell) + 1]] <- data.frame(
                event.time = t - g + 1, val = val,
                Nsize_g = as.numeric(Nsize[as.character(g)]))
        }
    }
    cell <- do.call(rbind, cell)
    ag <- tapply(seq_len(nrow(cell)), cell$event.time, function(ix)
        sum(cell$val[ix] * cell$Nsize_g[ix]) / sum(cell$Nsize_g[ix]))
    data.frame(event.time = as.numeric(names(ag)), ATT = as.numeric(ag))
}

test_that("with covariates and dloo.beta = \"cohort\", dloo equals the literal re-fit on each restricted pool", {
    dat <- make_panel_x()
    for (correct in c(FALSE, TRUE)) {
        fit <- fit_dloo_x(dat, correct = correct)
        ref <- bruteforce_refit_x(dat, correct = correct)
        got <- data.frame(event.time = as.numeric(rownames(fit$pre.est.att)),
                          ATT = fit$pre.est.att[, "ATT"])
        m <- merge(got, ref, by = "event.time", suffixes = c(".overlay", ".ref"))
        expect_equal(nrow(m), nrow(ref))
        expect_equal(m$ATT.overlay, m$ATT.ref, tolerance = 1e-8,
                     info = paste("correct =", correct))
    }
})

test_that("with covariates and dloo.beta = \"cohort\", a late control cell does not move the dloo placebos", {
    dat  <- make_panel_x()
    ## one never-treated unit's last period: after every cohort has adopted,
    ## so it is in no cohort's pool
    nt   <- min(dat$id[ave(dat$D, dat$id, FUN = max) == 0])
    last <- dat$id == nt & dat$time == max(dat$time)
    dat2 <- dat
    dat2$Y[last] <- dat2$Y[last] + 50
    f1 <- fit_dloo_x(dat)
    f2 <- fit_dloo_x(dat2)
    expect_equal(f2$pre.est.att[, "ATT"], f1$pre.est.att[, "ATT"], tolerance = 1e-8)
    expect_equal(f2$pre.att.boot, f1$pre.att.boot, tolerance = 1e-8)
    ## the imputation fit itself does use that cell
    expect_false(isTRUE(all.equal(f2$att.avg, f1$att.avg)))
})

test_that("with covariates and dloo.beta = \"cohort\", dloo.adjust is (g-2)/(g-1) times dloo", {
    dat <- make_panel_x(TT = 8, cohorts = c(5, Inf), n_per = 30)
    a   <- fit_dloo_x(dat)$pre.est.att[, "ATT"]
    ac  <- fit_dloo_x(dat, correct = TRUE)$pre.est.att[, "ATT"]
    expect_equal(ac, a * (5 - 2) / (5 - 1), tolerance = 1e-10)
})

test_that("with covariates and dloo.beta = \"cohort\", dloo does not depend on normalize", {
    dat <- make_panel_x()
    f1  <- fit_dloo_x(dat)
    f2  <- fit_dloo_x(dat, normalize = TRUE)
    expect_equal(f2$pre.est.att[, "ATT"], f1$pre.est.att[, "ATT"], tolerance = 1e-8)
    expect_equal(f2$pre.att.boot, f1$pre.att.boot, tolerance = 1e-8)
})

test_that("with covariates and dloo.beta = \"cohort\", group partitions the pooled dloo exactly", {
    dat <- make_panel_x(n_per = 30)
    dat$grp <- ifelse(dat$id %% 2 == 0, "A", "B")
    fitg <- fit_dloo_x(dat, group = "grp")
    fit0 <- fit_dloo_x(dat)
    expect_equal(fitg$pre.est.att[, "ATT"], fit0$pre.est.att[, "ATT"],
                 tolerance = 1e-12)
    et <- as.numeric(rownames(fitg$pre.est.att))
    recon <- vapply(et, function(e) {
        num <- 0; den <- 0
        for (gname in names(fitg$pre.est.group.output)) {
            go <- fitg$pre.est.group.output[[gname]]$pre.est.att
            r  <- match(e, as.numeric(rownames(go)))
            if (!is.na(r) && !is.na(go[r, "ATT"])) {
                num <- num + go[r, "count.on"] * go[r, "ATT"]
                den <- den + go[r, "count.on"]
            }
        }
        num / den
    }, numeric(1))
    expect_equal(recon, unname(fitg$pre.est.att[, "ATT"]), tolerance = 1e-10)
})

## ---- covariates, dloo.beta = "common" -----------------------------------------
## The default: the DiD of Y - X beta-hat with the fit's own beta, i.e. the
## no-covariate overlay on the fit's eff.

test_that("dloo.beta defaults to \"common\" and is validated", {
    dat <- make_panel_x()
    f0  <- suppressMessages(fect(Y ~ D + X1 + X2, data = dat,
              index = c("id", "time"), method = "fe", force = "two-way",
              dloo = TRUE, parallel = FALSE, nboots = 50, seed = 1))
    f1  <- fit_dloo_x(dat, beta = "common")
    expect_identical(f0$dloo.beta, "common")
    expect_equal(f0$pre.est.att, f1$pre.est.att)
    expect_error(fit_dloo_x(dat, beta = "pooled"), "must be \"common\" or \"cohort\"")
    expect_error(suppressMessages(fect(Y ~ D + X1 + X2, data = dat,
                     index = c("id", "time"), method = "fe", force = "two-way",
                     dloo.beta = "cohort", se = FALSE)),
                 "requires \"dloo = TRUE\"")
})

test_that("with covariates and dloo.beta = \"common\", dloo equals the literal re-fit on Y - X beta-hat", {
    dat <- make_panel_x()
    for (correct in c(FALSE, TRUE)) {
        fit <- fit_dloo_x(dat, correct = correct, beta = "common")
        b   <- fit$beta[, 1]
        dt  <- dat
        dt$Y <- dat$Y - b[1] * dat$X1 - b[2] * dat$X2
        ref <- bruteforce_refit_x(dt, correct = correct, xvars = character(0))
        got <- data.frame(event.time = as.numeric(rownames(fit$pre.est.att)),
                          ATT = fit$pre.est.att[, "ATT"])
        m <- merge(got, ref, by = "event.time", suffixes = c(".overlay", ".ref"))
        expect_equal(nrow(m), nrow(ref))
        expect_equal(m$ATT.overlay, m$ATT.ref, tolerance = 1e-8,
                     info = paste("correct =", correct))
    }
})

test_that("with covariates and dloo.beta = \"common\", the point estimate equals dloo without covariates on Y - X beta-hat", {
    dat <- make_panel_x()
    fit <- fit_dloo_x(dat, beta = "common")
    b   <- fit$beta[, 1]
    dt  <- dat
    dt$Yt <- dat$Y - b[1] * dat$X1 - b[2] * dat$X2
    f2  <- suppressMessages(fect(Yt ~ D, data = dt, index = c("id", "time"),
              method = "fe", force = "two-way", dloo = TRUE,
              parallel = FALSE, nboots = 50, seed = 1))
    expect_equal(f2$pre.est.att[, "ATT"], fit$pre.est.att[, "ATT"], tolerance = 1e-8)
    ## the bootstrap re-fits beta in each replicate, so the SEs differ from a
    ## run that holds beta-hat fixed
    expect_false(isTRUE(all.equal(f2$pre.est.att[, "S.E."], fit$pre.est.att[, "S.E."])))
})

test_that("with covariates and dloo.beta = \"common\", dloo.adjust is (g-2)/(g-1) times dloo", {
    dat <- make_panel_x(TT = 8, cohorts = c(5, Inf), n_per = 30)
    a   <- fit_dloo_x(dat, beta = "common")$pre.est.att[, "ATT"]
    ac  <- fit_dloo_x(dat, correct = TRUE, beta = "common")$pre.est.att[, "ATT"]
    expect_equal(ac, a * (5 - 2) / (5 - 1), tolerance = 1e-10)
})

test_that("with covariates and dloo.beta = \"common\", dloo does not depend on normalize", {
    dat <- make_panel_x()
    f1  <- fit_dloo_x(dat, beta = "common")
    f2  <- fit_dloo_x(dat, beta = "common", normalize = TRUE)
    ## beta-hat comes from fect's iterative fit, whose stopping point moves in
    ## the 8th digit with the scale; the closed-form "cohort" betas do not
    expect_equal(f2$pre.est.att[, "ATT"], f1$pre.est.att[, "ATT"], tolerance = 1e-6)
    expect_equal(f2$pre.att.boot, f1$pre.att.boot, tolerance = 1e-6)
})

test_that("issue #204: common-beta placebos flag a covariate model the cohort-beta placebos miss", {
    ## Strezhnev's example: the effect of X on Y(0) doubles from period 6 on,
    ## so the imputation model's common beta is wrong and the ATT is biased.
    set.seed(1)
    TT <- 8; cohorts <- c(4, 6, Inf); n_per <- 200
    dat <- expand.grid(time = 1:TT, id = 1:(3 * n_per))
    dat$g <- cohorts[ceiling(dat$id / n_per)]
    a <- rnorm(3 * n_per)
    dat$X <- rnorm(nrow(dat)) + ifelse(is.finite(dat$g), 0.9 / dat$g, 0.05) * dat$time * 3
    dat$D <- as.integer(dat$time >= dat$g)
    dat$Y <- a[dat$id] + 0.1 * dat$time + ifelse(dat$time >= 6, 1.6, 0.8) * dat$X +
        2 * dat$D + rnorm(nrow(dat), 0, 0.4)
    run <- function(beta) suppressWarnings(suppressMessages(fect(
        Y ~ D + X, data = dat, index = c("id", "time"), method = "fe",
        force = "two-way", dloo = TRUE, dloo.beta = beta,
        parallel = FALSE, nboots = 100, seed = 1)))
    fc <- run("common")
    fh <- run("cohort")
    ## the point estimates in the issue's table (truth: ATT 2, placebos 0)
    expect_equal(fc$att.avg, 3.477, tolerance = 1e-3)
    expect_equal(unname(fh$pre.est.att[, "ATT"]),
                 c(0.072, -0.076, 0.036, 0.025, -0.058), tolerance = 0.01)
    expect_equal(unname(fc$pre.est.att[, "ATT"]),
                 c(0.172, 0.001, 0.066, 0.003, -0.156), tolerance = 0.01)
    expect_lt(fc$dloo.test.out$f.p, 0.01)     # common beta rejects
})
