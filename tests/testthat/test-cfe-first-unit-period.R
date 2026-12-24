## ---------------------------------------------------------
## #168: method = "cfe" read Q and the gamma groups from the first
## unit, and Z and the kappa groups from the first period, of the
## periods x units arrays that fect() fills from the panel. An absent
## row held 0 there, so one missing row of the first unit, or in the
## first period, changed the model: with Q.type = "linear" the trend
## was 0 in that period for every unit; a unit missing period 1 had
## Z = 0; units missing period 1 shared one kappa group; periods the
## first unit missed shared one gamma group.
##
## The fix builds Z and kappa once per unit, and Q and gamma once per
## period, from the long data before the panel is filled, and stops
## when they vary within a unit or a period.
## ---------------------------------------------------------

drop_rows <- function(data, unit, t) {
    data[!(data$id %in% unit & data$time %in% t), ]
}

cfe_fit <- function(data, ...) {
    fect::fect(Y ~ D, data = data, index = c("id", "time"), method = "cfe",
               force = "two-way", se = FALSE, parallel = FALSE, ...)
}

## simdata: units 101-300, periods 1-35; Z = "L1" with a period-level gamma
cfe_fit_Z <- function(data, ...) {
    fect::fect(Y ~ D + X1 + X2, data = data, index = c("id", "time"),
               method = "cfe", force = "two-way", Z = "L1", gamma = "gamma_t",
               se = FALSE, parallel = FALSE, ...)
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

test_that("Q.type = 'linear': relabeling units 1 and 2 of an unbalanced panel does not change the fit", {

  skip_on_cran()

    data("sim_linear", package = "fect")
    d1 <- drop_rows(sim_linear, 1, 20)          # unit 1 loses pre-treatment period 20
    d.swap <- d1
    d.swap$id <- ifelse(d1$id == 1, 2L, ifelse(d1$id == 2, 1L, d1$id))

    f1 <- cfe_fit(d1, Q.type = "linear")
    fs <- cfe_fit(d.swap, Q.type = "linear")

    expect_equal(fs$att.avg, f1$att.avg, tolerance = 1e-6)
    ## the swapped fit stores unit 2 first
    eff.swap <- fs$eff[, c(2L, 1L, seq_len(ncol(fs$eff))[-(1:2)])]
    expect_equal(unname(eff.swap), unname(f1$eff), tolerance = 1e-6)
})

test_that("Q.type = 'linear': dropping a pre-treatment row of unit 1 moves the ATT as little as dropping it from unit 2", {

  skip_on_cran()

    data("sim_linear", package = "fect")
    f.full <- cfe_fit(sim_linear, Q.type = "linear")
    f.drop1 <- cfe_fit(drop_rows(sim_linear, 1, 20), Q.type = "linear")
    f.drop2 <- cfe_fit(drop_rows(sim_linear, 2, 20), Q.type = "linear")

    ## fad9f72: full 1.006357, drop unit 1 1.095926, drop unit 2 1.006344
    expect_lt(abs(f.drop1$att.avg - f.full$att.avg), 1e-3)
    expect_lt(abs(f.drop2$att.avg - f.full$att.avg), 1e-3)
    expect_lt(abs(f.drop1$att.avg - f.drop2$att.avg), 1e-3)

    ## and it is no longer the fit whose trend is 0 in period 20 for every unit
    d.q <- drop_rows(sim_linear, 1, 20)
    d.q$trend <- d.q$time
    d.q$trend[d.q$time == 20] <- 0
    f.zero <- cfe_fit(d.q, Q = "trend")
    expect_gt(abs(f.drop1$att.avg - f.zero$att.avg), 1e-3)
})

test_that("Z: a unit missing period 1 keeps its Z", {

  skip_on_cran()

    data("simdata", package = "fect")
    s <- simdata
    s$gamma_t <- s$time
    ## unit 101 is the first unit, treated from period 19
    z.t1 <- cfe_fit_Z(drop_rows(s, 101, 1))
    z.t2 <- cfe_fit_Z(drop_rows(s, 101, 2))

    ## fad9f72: full 3.075861, drop period 1 3.132223, drop period 2 3.076764
    expect_lt(abs(z.t1$att.avg - z.t2$att.avg), 5e-3)

    u <- which(z.t1$id == 101)
    post <- which(z.t1$D.dat[, u] == 1)
    expect_lt(max(abs(z.t1$eff[post, u] - z.t2$eff[post, u])), 0.5)

    ## and it is no longer the fit with L1 = 0 for unit 101
    s0 <- drop_rows(s, 101, 1)
    s0$L1[s0$id == 101] <- 0
    z.zero <- cfe_fit_Z(s0)
    expect_gt(abs(z.t1$att.avg - z.zero$att.avg), 1e-3)
})

test_that("kappa groups: two units missing their first-period row keep separate trend loadings", {

  skip_on_cran()

    data("sim_linear", package = "fect")
    dk <- drop_rows(sim_linear, c(1, 2), 1)
    fk <- cfe_fit(dk, Q.type = "linear")

    ## kappa[[1]] is q x N, one column per unit; units in one group share a column
    K <- fk$kappa[[1]]
    expect_equal(dim(K), c(1L, 200L))
    expect_gt(max(abs(K[, 1] - K[, 2])), 1e-8)

    ## an explicit kappa that puts units 1 and 2 in one group is a different model
    dkc <- dk
    dkc$kap <- dkc$id
    dkc$kap[dkc$id == 2] <- 1
    fkc <- cfe_fit(dkc, Q.type = "linear", kappa = "kap")
    expect_equal(max(abs(fkc$kappa[[1]][, 1] - fkc$kappa[[1]][, 2])), 0)
    ## (att.avg is the same in both: the shared loading is the mean of the
    ## two, and the two units have the same post-treatment periods)
    expect_gt(max(abs(fk$eff - fkc$eff), na.rm = TRUE), 1e-3)
})

test_that("gamma groups: the first unit missing periods 5 and 10 does not merge those periods' Z coefficients", {

  skip_on_cran()

    data("simdata", package = "fect")
    s <- simdata
    s$gamma_t <- s$time
    zg1 <- cfe_fit_Z(drop_rows(s, 101, c(5, 10)))

    ## gamma[[1]] is T x n_z, one row per period; periods in one group share a row
    G <- zg1$gamma[[1]]
    expect_equal(dim(G), c(35L, 1L))
    expect_gt(max(abs(G[5, ] - G[10, ])), 1e-8)

    ## an explicit gamma that puts periods 5 and 10 in one group is a different model
    g1c <- drop_rows(s, 101, c(5, 10))
    g1c$gamma_t[g1c$time == 10] <- 5
    zg1c <- cfe_fit_Z(g1c)
    expect_equal(max(abs(zg1c$gamma[[1]][5, ] - zg1c$gamma[[1]][10, ])), 0)
    expect_gt(abs(zg1$att.avg - zg1c$att.avg), 1e-8)

    ## relabeling units 101 and 102 does not change the fit (on fad9f72 it
    ## did: the first unit's missing periods set the gamma groups)
    g1s <- g1 <- drop_rows(s, 101, c(5, 10))
    g1s$id <- ifelse(g1$id == 101, 102L, ifelse(g1$id == 102, 101L, g1$id))
    zg1s <- cfe_fit_Z(g1s)
    expect_equal(zg1s$att.avg, zg1$att.avg, tolerance = 1e-6)
    eff.s <- zg1s$eff[, c(2L, 1L, seq_len(ncol(zg1s$eff))[-(1:2)])]
    expect_equal(unname(eff.s), unname(zg1$eff), tolerance = 1e-6)
})

test_that("Z, Q, gamma and kappa that vary within a unit or a period stop with a message", {

  skip_on_cran()

    data("sim_linear", package = "fect")
    data("simdata", package = "fect")
    s <- simdata
    s$gamma_t <- s$time

    ## Z varies within unit 105
    s.z <- s
    s.z$L1[s.z$id == 105 & s.z$time == 3] <- s.z$L1[s.z$id == 105 & s.z$time == 3] + 1
    expect_error(cfe_fit_Z(s.z), "L1.*unit 105")

    ## Q varies within period 7
    d.q <- sim_linear
    d.q$trend <- d.q$time
    d.q$trend[d.q$id == 3 & d.q$time == 7] <- 0
    expect_error(cfe_fit(d.q, Q = "trend"), "trend.*period 7")

    ## gamma varies within period 6
    s.g <- s
    s.g$gamma_t[s.g$id == 110 & s.g$time == 6] <- 7
    expect_error(cfe_fit_Z(s.g), "gamma_t.*period 6")

    ## kappa varies within unit 4
    d.k <- sim_linear
    d.k$kap <- d.k$id
    d.k$kap[d.k$id == 4 & d.k$time == 2] <- 5
    expect_error(cfe_fit(d.k, Q.type = "linear", kappa = "kap"), "kap.*unit 4")

    ## Z missing in every row of a unit. Through fect() the rows with a
    ## missing Z are dropped by na.omit() first (with either na.rm), so
    ## such a unit leaves the panel before this check; the helper stops.
    long <- data.frame(id = rep(1:3, each = 2), time = rep(1:2, 3),
                       z = c(1, 1, NA, NA, 3, 3))
    expect_error(fect:::.cfe_by_level(long, "z", "id", 1:3, "Z", "unit"),
                 "z.*unit 2")
    ## and takes a unit's value from the rows that have one
    long$z[3] <- 2
    expect_equal(fect:::.cfe_by_level(long, "z", "id", 1:3, "Z", "unit"),
                 matrix(c(1, 2, 3), 3, 1))

    ## through fect(), a unit with Z missing in some rows loses those rows
    ## and keeps its Z: the same fit as with the rows removed
    s.some <- s
    s.some$L1[s.some$id == 107 & s.some$time %in% c(1, 2)] <- NA
    f.some <- cfe_fit_Z(s.some, na.rm = TRUE)
    f.drop <- cfe_fit_Z(drop_rows(s, 107, c(1, 2)))
    expect_equal(f.some$att.avg, f.drop$att.avg, tolerance = 1e-8)
})

test_that("fect_mspe() with CFE: a hidden cell in unit 1 scores like a hidden cell in unit 2", {

  skip_on_cran()

    data("sim_linear", package = "fect")
    d.na1 <- sim_linear
    d.na1$Y[d.na1$id == 1 & d.na1$time == 20] <- NA
    d.na2 <- sim_linear
    d.na2$Y[d.na2$id == 2 & d.na2$time == 20] <- NA
    f.na1 <- cfe_fit(d.na1, Q.type = "linear")
    f.na2 <- cfe_fit(d.na2, Q.type = "linear")

    ## the same folds (same seed and dimensions) for both fits; the refits
    ## drop the hidden cells, which on fad9f72 zeroed the trend in period 20
    ## whenever a hidden cell was in unit 1 (MSPE 1.4205 vs 1.3735). The
    ## suppressed warnings are the rolling-fold refits reaching
    ## max.iteration = 5000, as they do on fad9f72.
    m1 <- suppressWarnings(fect::fect_mspe(f.na1, seed = 168, cv.method = "rolling", k = 5))
    m2 <- suppressWarnings(fect::fect_mspe(f.na2, seed = 168, cv.method = "rolling", k = 5))
    mspe1 <- m1$scores[["MSPE"]]
    mspe2 <- m2$scores[["MSPE"]]
    expect_lt(abs(mspe1 - mspe2) / mspe2, 0.01)
})

test_that("balanced panels: CFE fits equal least squares on the untreated observations", {

  skip_on_cran()

    ## The constant, the unit effects and the loadings can be split in more than
    ## one way when the model has Z or Q, so their sum is checked, not each part.
    check_ls <- function(d, gap, form, x, parts, ...) {
        fit <- function(...) fect::fect(form, data = d, index = c("id", "time"), method = "cfe",
                                        force = "two-way", se = FALSE, parallel = FALSE, ...)
        D <- matrix(d$D, nrow(gap))
        f <- fit(..., tol = 1e-10, max.iteration = 20000)
        expect_lt(max(abs(f$eff - gap)), 1e-6)
        expect_equal(f$att.avg, mean(gap[D == 1]), tolerance = 1e-8)
        expect_equal(f$sigma2, sum(gap[D == 0]^2) / (sum(D == 0) - sum(dim(D)) + 1 - length(x)),
                     tolerance = 1e-8)
        whole <- c(f$mu) + outer(c(f$xi), c(f$alpha), "+") + parts(f)
        for (k in seq_along(x)) whole <- whole + f$beta[k] * matrix(d[[x[k]]], nrow(gap))
        expect_lt(max(abs(f$Y.ct - whole)), 1e-8)
        ## the default tolerance stops a little earlier
        g <- fit(...)
        expect_lt(max(abs(g$eff - gap)), 0.01)
        expect_lt(abs(g$att.avg - mean(gap[D == 1])), 1e-3)
        f
    }

    data("sim_linear", package = "fect")
    d <- sim_linear[order(sim_linear$id, sim_linear$time), ]
    trend <- function(f) outer(sort(unique(d$time)), f$kappa[[1]][1, ])
    f.lin <- check_ls(d, ls_gap(d, ls_trends(d, d$time / 50)), Y ~ D, NULL, trend, Q.type = "linear")
    expect_equal(dim(f.lin$kappa[[1]]), c(1L, 200L))

    ## simdata, Z = "L1" (gamma = period)
    data("simdata", package = "fect")
    s <- simdata[order(simdata$id, simdata$time), ]
    Z <- s$L1[!duplicated(s$id)]
    f.z <- check_ls(s, ls_gap(s, cbind(s$X1, s$X2, s$L1 * ls_dummies(s$time))), Y ~ D + X1 + X2,
                    c("X1", "X2"), function(f) outer(f$gamma[[1]][, 1], Z), Z = "L1")
    expect_equal(dim(f.z$gamma[[1]]), c(35L, 1L))

    ## sim_trend, Q.type = "bspline" (kappa = unit). The fifth B-spline
    ## column is supported only on periods 35-50 and treatment starts in
    ## 41, so each treated unit's loading on it is identified only from
    ## imputed cells and the EM contracts at 0.9996 per iteration (#173).
    ## The fit stops at max.iteration = 5000; the suppressed warnings are the
    ## #173 diagnostic and the max.iteration notes (asserted in
    ## test-cfe-q-identification.R). The never-treated units are fitted by then.
    data("sim_trend", package = "fect")
    d <- sim_trend[order(sim_trend$id, sim_trend$time), ]
    gap <- ls_gap(d, ls_trends(d, splines::bs(d$time, df = 5, degree = 3)))
    f.bs <- suppressWarnings(cfe_fit(sim_trend, Q.type = "bspline"))
    expect_equal(dim(f.bs$kappa[[1]]), c(5L, 200L))
    never <- colSums(matrix(d$D, 50)) == 0
    expect_lt(max(abs(f.bs$eff - gap)[, never]), 0.01)
    expect_lt(max(abs(f.bs$eff - gap)[1:40, !never]), 0.25)
    expect_lt(abs(f.bs$att.avg - mean(gap[matrix(d$D, 50) == 1])), 0.15)
})
