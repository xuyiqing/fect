## ---------------------------------------------------------
## #173: with method = "cfe", a Q column whose mass lies almost
## entirely in a unit's treated periods leaves that unit's loading
## (kappa) to a few observed values. On sim_trend with the default
## B-spline basis (knots at the tertiles of the long time vector, 17 and
## 34) the fifth basis function is supported on periods 35-50, and
## treatment starts in 41: the counterfactual is an extrapolation.
##
## fect says so once, before the fit, and names the column. The
## diagnostic is, for each kappa group, the largest eigenvalue of
## I - (Q'Q)^{-1} Q_obs' Q_obs, where Q_obs' Q_obs is averaged over the
## group's units on their observed untreated periods. fect warns above
## 0.9, for a column that has less than a tenth of its squared mass in
## these periods. The warning is the same for every `force`: it speaks of
## the extrapolation, not of the number of iterations.
##
## The trends (and the unit effects, if any) are fitted to the untreated
## observations in one step, so the fit takes about a dozen rounds and
## equals the regression on the untreated observations.
## ---------------------------------------------------------

cfe_fit <- function(data, ...) {
    fect::fect(Y ~ D, data = data, index = c("id", "time"), method = "cfe",
               force = "two-way", se = FALSE, parallel = FALSE, ...)
}

## every warning a call raises, as a character vector
collect_warnings <- function(expr) {
    msgs <- character(0)
    val <- withCallingHandlers(expr, warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = val, warnings = msgs)
}

## sim_trend as the arrays fect_cfe() receives: 50 periods x 200 units,
## Q the default B-spline basis (df = 5, degree = 3, built on the long
## time vector as fect() does, so the knots are 17 and 34), one kappa
## group per unit, II = 1 on untreated cells
sim_trend_arrays <- function() {
    data("sim_trend", package = "fect")
    d <- sim_trend[order(sim_trend$id, sim_trend$time), ]
    TT <- length(unique(d$time))
    N <- length(unique(d$id))
    Q <- unique(splines::bs(d$time, df = 5, degree = 3, intercept = FALSE))
    X.Q <- array(0, c(TT, N, ncol(Q)),
                 dimnames = list(NULL, NULL, paste0("time.bs", 1:5)))
    for (j in seq_len(ncol(Q))) X.Q[, , j] <- Q[, j]
    X.kappa <- array(rep(seq_len(N), each = TT), c(TT, N, 1),
                     dimnames = list(NULL, sort(unique(d$id)), "id"))
    II <- 1 - matrix(d$D, TT, N)
    list(X.Q = X.Q, X.kappa = X.kappa, kappaQ.id = list(1:5), II = II)
}

## The regression on the untreated observations, for a panel sorted by unit and
## period: unit and period effects and the columns of `X`. Returns every cell's
## outcome minus its prediction (periods x units).
ls_dummies <- function(x) outer(as.character(x), as.character(sort(unique(x))), "==") + 0
ls_gap <- function(d, X) {
    M <- cbind(ls_dummies(d$id), ls_dummies(d$time)[, -1], X)
    use <- d$D == 0
    b <- lm.fit(M[use, ], d$Y[use], tol = 1e-9)$coefficients
    b[is.na(b)] <- 0
    matrix(d$Y - M %*% b, length(unique(d$time)))
}
## a trend of each unit
ls_trends <- function(d, Q) {
    Q <- as.matrix(Q)
    do.call(cbind, lapply(seq_len(ncol(Q)), function(k) ls_dummies(d$id) * Q[, k]))
}
## the ATT of sim_trend with the B-spline by unit; computed once
ls_spline_att <- local({
    att <- NULL
    function() {
        if (is.null(att)) {
            data("sim_trend", package = "fect", envir = environment())
            d <- sim_trend[order(sim_trend$id, sim_trend$time), ]
            gap <- ls_gap(d, ls_trends(d, splines::bs(d$time, df = 5, degree = 3)))
            att <<- mean(gap[matrix(d$D, 50) == 1])
        }
        att
    }
})

## The ATT of sim_trend with the B-spline by unit and no unit effects. The
## trends of a unit are taken out of its outcome and of the common columns (a
## constant or the period effects), unit by unit; what is left gives the
## common coefficients, and these give the unit's own.
ls_spline_att_no_unit <- function(force) {
    data("sim_trend", package = "fect", envir = environment())
    d <- sim_trend[order(sim_trend$id, sim_trend$time), ]
    Q <- splines::bs(d$time, df = 5, degree = 3)
    common <- if (force == "none") matrix(1, nrow(d)) else ls_dummies(d$time)
    use <- d$D == 0
    own <- lapply(split(seq_len(nrow(d)), d$id), function(k) list(all = k, use = k[use[k]]))
    rest <- do.call(rbind, lapply(own, function(k) qr.resid(qr(Q[k$use, ]), cbind(d$Y, common)[k$use, ])))
    ## the trends span five combinations of the period effects; singular values
    ## find these, where the pivoting in lm.fit() counts one too few
    s <- svd(rest[, -1, drop = FALSE])
    keep <- s$d > 1e-8 * s$d[1]
    b <- s$v[, keep, drop = FALSE] %*% (crossprod(s$u[, keep, drop = FALSE], rest[, 1]) / s$d[keep])
    y <- d$Y - drop(common %*% b)
    gap <- unlist(lapply(own, function(k) y[k$all] - drop(Q[k$all, ] %*% qr.coef(qr(Q[k$use, ]), y[k$use]))))
    mean(gap[d$D == 1])
}

test_that(".cfe_q_identification(): a fully observed unit has rate 0, an unobserved column rate 1", {

  skip_on_cran()

    q.id <- fect:::.cfe_q_identification
    ## one column, five periods; unit 1 observed everywhere, unit 2 misses
    ## periods 4-5, where the column has all its mass
    Q <- c(0, 0, 0, 1, 1)
    X.Q <- array(Q, c(5, 2, 1), dimnames = list(NULL, NULL, "step"))
    X.kappa <- array(rep(1:2, each = 5), c(5, 2, 1),
                     dimnames = list(NULL, c("a", "b"), "id"))
    II.full <- matrix(1, 5, 2)
    d0 <- q.id(X.Q, X.kappa, list(1L), II.full, force = 0)
    expect_equal(d0$rate, 0, tolerance = 1e-12)

    II.miss <- II.full
    II.miss[4:5, 2] <- 0
    d1 <- q.id(X.Q, X.kappa, list(1L), II.miss, force = 0)
    expect_equal(d1$rate, 1, tolerance = 1e-12)
    expect_equal(d1$units, "b")
    expect_equal(unname(d1$observed["step"]), 0)
    expect_equal(d1$flagged, "step")

    ## pooling the two units in one kappa group halves the missing mass
    X.kappa1 <- array(1, c(5, 2, 1), dimnames = list(NULL, c("a", "b"), "id"))
    d2 <- q.id(X.Q, X.kappa1, list(1L), II.miss, force = 0)
    expect_equal(d2$rate, 0.5, tolerance = 1e-12)
    expect_equal(d2$units, c("a", "b"))

    ## no Q: nothing to report
    expect_null(q.id(array(0, c(5, 2, 0)), array(0, c(5, 2, 0)), list(),
                     II.full, force = 3))
})

test_that(".cfe_q_identification(): sim_trend with the default B-spline has rate 0.9996 on time.bs5", {

  skip_on_cran()

    a <- sim_trend_arrays()
    d <- fect:::.cfe_q_identification(a$X.Q, a$X.kappa, a$kappaQ.id, a$II,
                                      force = 3)
    ## 0.999595 with the unit intercept (0.99952 with knots at 17.33 and
    ## 33.67, the basis of the diagnosis in #173, built on the 50 unique
    ## times)
    expect_equal(d$rate, 0.999595, tolerance = 1e-5)
    expect_equal(d$flagged, "time.bs5")
    expect_lt(d$observed["time.bs5"], 0.01)
    expect_gt(d$observed["time.bs1"], 0.99)
    ## the worst group is a treated unit (1-80 are treated in 41-50)
    expect_true(all(as.integer(d$units) %in% 1:80))

    ## without unit effects the rate is a little lower; same column, same units
    d0 <- fect:::.cfe_q_identification(a$X.Q, a$X.kappa, a$kappaQ.id, a$II,
                                       force = 0)
    expect_equal(d0$rate, 0.99959, tolerance = 1e-5)
    expect_equal(d0$flagged, "time.bs5")
    expect_true(all(as.integer(d0$units) %in% 1:80))

    ## one text for every `force`: the extrapolation, no rate or iterations
    expect_length(formals(fect:::.cfe_q_identification_message), 1L)
    for (x in list(d, d0)) {
        expect_false("imputed" %in% names(x))
        msg <- fect:::.cfe_q_identification_message(x)
        expect_match(msg, "nearly unidentified")
        expect_match(msg, "time.bs5")
        expect_match(msg, "extrapolation")
        expect_match(msg, "Use fewer trend terms \\(Q.type\\), or leave out units with few untreated periods\\.$")
        expect_false(grepl("0.9996|iteration|imputed", msg))
    }
})

test_that("sim_trend, Q.type = 'bspline': the fit takes about a dozen rounds and equals the regression", {

  skip_on_cran()

    ## the regression on the untreated observations gives an ATT of 0.18; the
    ## answer does not depend on tol
    data("sim_trend", package = "fect")
    for (tol in c(1e-3, 1e-5, 1e-8)) {
        f <- suppressWarnings(cfe_fit(sim_trend, Q.type = "bspline", tol = tol))
        expect_lt(f$niter, 50)
        expect_lt(abs(f$att.avg - ls_spline_att()), 1e-3)
    }
})

test_that("sim_trend, Q.type = 'bspline': fect warns once before the fit, and max.iteration = 50 is enough", {

  skip_on_cran()

    data("sim_trend", package = "fect")
    r <- collect_warnings(cfe_fit(sim_trend, Q.type = "bspline",
                                  max.iteration = 50))
    w <- r$warnings
    ## one warning: the counterfactual is an extrapolation. Nothing about a
    ## rate, a number of iterations or a fit that did not converge
    expect_length(w, 1L)
    expect_match(w, "nearly unidentified")
    expect_match(w, "time.bs5")
    expect_match(w, "extrapolation")
    expect_false(any(grepl("0.9996|iteration|converge", w)))
    expect_lt(r$value$niter, 50)
    expect_lt(abs(r$value$att.avg - ls_spline_att()), 1e-3)
})

test_that("sim_trend, Q.type = 'bspline', no unit effects: one warning, and the fit equals the regression", {

  skip_on_cran()

    data("sim_trend", package = "fect")
    for (force in c("none", "time")) {
        r <- collect_warnings(
            fect::fect(Y ~ D, data = sim_trend, index = c("id", "time"),
                       method = "cfe", force = force, Q.type = "bspline",
                       max.iteration = 50, se = FALSE, parallel = FALSE))
        w <- r$warnings
        expect_length(w, 1L)
        expect_match(w, "nearly unidentified")
        expect_match(w, "time.bs5")
        expect_match(w, "extrapolation")
        expect_false(any(grepl("0.9996|iteration|imputed|converge", w)))
        expect_lt(r$value$niter, 50)
        expect_lt(abs(r$value$att.avg - ls_spline_att_no_unit(force)), 1e-3)
    }
})

test_that("a fit that stops at max.iteration says so and suggests raising it or checking the data", {

  skip_on_cran()

    data("sim_trend", package = "fect")
    for (force in c("time", "two-way")) {
        r <- collect_warnings(
            fect::fect(Y ~ D, data = sim_trend, index = c("id", "time"),
                       method = "cfe", force = force, Q.type = "bspline",
                       max.iteration = 3, se = FALSE, parallel = FALSE))
        w <- gsub("\\s+", " ", r$warnings)
        ## the warning about the extrapolation still comes first, unchanged
        expect_equal(grep("nearly unidentified", w), 1L)
        expect_false(grepl("iteration", w[1]))
        cap <- grep("did not converge within 3 iterations", w, value = TRUE)
        expect_true(any(grepl("increasing max.iteration or checking data", cap)))
        expect_true(any(grepl("EM did not converge within max.iteration = 3 .*raising max.iteration", w)))
        expect_false(any(grepl("nearly unidentified|0.9996|imputed", w[-1])))
        expect_equal(r$value$niter, 4)
    }
})

test_that("the warning names a unit with a weak column, also when another unit has the larger eigenvalue", {

  skip_on_cran()

    ## Unit 1 is treated in periods 9-15 and untreated again in 16, unit 2 is
    ## treated from 11 on. Unit 1 keeps more than a tenth of both columns, but
    ## its untreated periods hardly tell them apart. Unit 2 keeps 8.9% of
    ## `growth`.
    d <- expand.grid(time = 1:16, id = 1:12)
    d$growth <- exp(d$time / 5)
    d$step <- as.numeric(d$time > 8)
    d$D <- as.numeric((d$id == 1 & d$time %in% 9:15) | (d$id == 2 & d$time > 10))
    set.seed(1)
    d$Y <- rnorm(12)[d$id] + d$D + rnorm(nrow(d), sd = 0.3)

    Q <- as.matrix(d[d$id == 1, c("growth", "step")])
    by_unit <- lapply(1:2, function(i) {
        q <- Q[d$D[d$id == i] == 0, ]
        list(share = colSums(q^2) / colSums(Q^2),
             largest = max(Re(eigen(diag(2) - solve(crossprod(Q), crossprod(q)))$values)))
    })
    expect_true(all(by_unit[[1]]$share > 0.1))
    expect_equal(unname(by_unit[[2]]$share < 0.1), c(TRUE, FALSE))
    expect_gt(by_unit[[1]]$largest, by_unit[[2]]$largest)

    for (force in c("none", "time", "two-way")) {
        r <- collect_warnings(
            fect::fect(Y ~ D, data = d, index = c("id", "time"), method = "cfe",
                       force = force, Q = c("growth", "step"), se = FALSE, parallel = FALSE))
        w <- grep("nearly unidentified", gsub("\\s+", " ", r$warnings), value = TRUE)
        expect_length(w, 1L)
        expect_match(paste(w, collapse = " "), "\"growth\" is nearly unidentified for unit 2:")
        expect_false(any(grepl("\"step\"", w)))
    }
})

test_that("trends the data identify: no warning, and the fit is least squares on the untreated observations", {

  skip_on_cran()

    data("sim_trend", package = "fect")
    data("sim_linear", package = "fect")
    ## c("linear", "quadratic") is the book's replacement example (cfe.Rmd)
    for (case in list(list(sim_trend, "linear"), list(sim_trend, c("linear", "quadratic")),
                      list(sim_linear, "linear"))) {
        d <- case[[1]][order(case[[1]]$id, case[[1]]$time), ]
        gap <- ls_gap(d, ls_trends(d, outer(d$time / 50, seq_along(case[[2]]), "^")))
        att <- mean(gap[matrix(d$D, 50) == 1])
        r <- collect_warnings(cfe_fit(d, Q.type = case[[2]]))
        expect_length(r$warnings, 0L)
        expect_lt(r$value$niter, 1000)
        expect_lt(abs(r$value$att.avg - att), 2e-4)
        expect_lt(max(abs(r$value$eff - gap)), 1e-3)
        f <- cfe_fit(d, Q.type = case[[2]], tol = 1e-10, max.iteration = 20000)
        expect_equal(f$att.avg, att, tolerance = 1e-7)
        expect_lt(max(abs(f$eff - gap)), 1e-6)
    }
})

test_that("simdata with Z: no warning, and the fit is least squares on the untreated observations", {

  skip_on_cran()

    data("simdata", package = "fect")
    s <- simdata[order(simdata$id, simdata$time), ]
    gap <- ls_gap(s, cbind(s$X1, s$X2, s$L1 * ls_dummies(s$time)))
    r <- collect_warnings(
        fect::fect(Y ~ D + X1 + X2, data = s, index = c("id", "time"),
                   method = "cfe", force = "two-way", Z = "L1",
                   se = FALSE, parallel = FALSE))
    expect_length(r$warnings, 0L)
    expect_lt(r$value$niter, 1000)
    expect_lt(abs(r$value$att.avg - mean(gap[matrix(s$D, 35) == 1])), 1e-3)
    expect_lt(max(abs(r$value$eff - gap)), 0.01)
})
