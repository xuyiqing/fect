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
## 0.9; with unit effects, only for a column that has less than a tenth
## of its squared mass in these periods.
##
## With unit effects, the trends and the unit effects are fitted together
## to the untreated observations, so the fit takes about a dozen rounds
## and equals the regression. Without unit effects (force = "none" or
## "time") the loading is fit from imputed cells and the EM contracts at
## the rate above, 0.9996 here: tol = 1e-5 needs about 9,100 iterations.
## Only then does the warning also name the rate and the number of
## iterations, and the max.iteration warning repeats the cause.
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

    ## with unit effects the message speaks of the extrapolation only, at any tol
    for (tol in c(1e-5, 1e-3)) {
        msg <- fect:::.cfe_q_identification_message(d, tol = tol)
        expect_match(msg, "time.bs5")
        expect_match(msg, "extrapolation")
        expect_match(msg, "Use fewer trend terms \\(Q.type\\), or leave out units with few untreated periods\\.$")
        expect_false(grepl("0.9996|iteration", msg))
    }

    ## without unit effects it also gives the rate and the number of iterations
    d0 <- fect:::.cfe_q_identification(a$X.Q, a$X.kappa, a$kappaQ.id, a$II,
                                       force = 0)
    expect_equal(d0$rate, 0.99959, tolerance = 1e-5)
    expect_equal(d0$flagged, "time.bs5")
    msg <- fect:::.cfe_q_identification_message(d0, tol = 1e-5)
    expect_match(msg, "time.bs5")
    expect_match(msg, "extrapolation")
    expect_match(msg, "0.9996")
    expect_match(msg, "9,100 iterations")
    expect_match(msg, "Q.type = c\\(\"linear\", \"quadratic\"\\)")
    ## tol at or above 1 - rate: the loop stops at once
    msg3 <- fect:::.cfe_q_identification_message(d0, tol = 1e-3)
    expect_match(msg3, "no iterations at all")
    expect_false(grepl("about [0-9,]+ iterations", msg3))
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

test_that("sim_trend, Q.type = 'bspline', no unit effects: the warnings name the rate and the cause", {

  skip_on_cran()

    data("sim_trend", package = "fect")
    for (force in c("none", "time")) {
        r <- collect_warnings(
            fect::fect(Y ~ D, data = sim_trend, index = c("id", "time"),
                       method = "cfe", force = force, Q.type = "bspline",
                       max.iteration = 50, se = FALSE, parallel = FALSE))
        w <- r$warnings
        pre <- grepl("nearly unidentified", w) & grepl("time.bs5", w) &
            grepl("0.9996", w) & grepl("9,100 iterations", w)
        ## the diagnostic comes before the convergence warnings
        expect_equal(which(pre), 1L)
        mi <- grepl("CFE optimization did not converge within 50", w)
        expect_equal(sum(mi), 1L)
        expect_match(w[mi], "time.bs5")
        expect_match(w[mi], "identified from the pre-treatment periods")
        expect_true(any(grepl("EM did not converge", w)))
        expect_equal(r$value$niter, 51)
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
