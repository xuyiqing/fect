## Method "cfe" without factors and with trends by unit (`Q.type`) or by group of
## units (`kappa`) is a linear model. Its counterfactual is the prediction of a
## regression on the untreated observations: the fixed effects that `force` asks
## for (a constant with "none"), the trends, and the covariates, weights and
## further fixed effects of the call. The regression is computed here from the
## raw data. Fits run at the default `tol` unless a call says otherwise.
##
## With unit effects the model does not depend on how the periods are numbered,
## so 1-20 and 2001-2020 must give the same answer. Without them it does: a trend
## b * t starts at zero in period 0. Each numbering has its own regression.

## 30 units, 20 periods. Units 1-10 are treated from period `start` on, half of
## them one period later. Three groups and five regions; each has treated and
## untreated units. The weight `w` is constant within units.
.tl_panel <- function(seed, missing = 0, start = 15) {
  set.seed(seed)
  N <- 30; TT <- 20
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$id <= 10 & d$time >= start + d$id %% 2)
  d$grp <- 1 + d$id %% 3
  d$region <- 1 + d$id %% 5
  d$ry <- 100 * d$region + d$time
  d$z <- cos(d$id)
  d$x <- rnorm(nrow(d))
  d$w <- runif(N, 0.3, 3)[d$id]
  s <- d$time / 10
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(N)[d$id] * s + rnorm(N)[d$id] * s^2 +
    rnorm(600)[d$ry] + rnorm(N)[d$id] * rnorm(TT)[d$time] + d$x + d$D + rnorm(nrow(d), sd = 0.4)
  if (missing > 0) d <- d[-sample(which(d$D == 0), missing), ]
  d
}

.tl_orders <- c("linear", "quadratic", "cubic")

.tl_dummies <- function(v) outer(v, sort(unique(v)), "==") + 0

## Columns with the same span as t, t^2, ..., t^p. The powers themselves are
## almost collinear in calendar years; these are orthonormal.
.tl_powers <- function(t, p) {
  periods <- sort(unique(t))
  shape <- if (p > 1) cbind(1, poly(periods, p - 1)) else matrix(1, length(periods))
  qr.Q(qr(periods / max(periods) * shape))[match(t, periods), , drop = FALSE]
}

## The regression on the untreated observations, with trends up to order `p` for
## each value of `by`. $effect: outcome minus prediction, for every row of `d`.
## $known: the untreated observations determine that prediction.
.tl_regression <- function(d, p, by = "id", force = "two-way", x = FALSE, ry = FALSE, W = FALSE,
                           region = FALSE, z = FALSE) {
  ## beside unit effects, centered powers give the same model
  powers <- if (force %in% c("unit", "two-way")) poly(d$time, p) else .tl_powers(d$time, p)
  M <- cbind(if (force == "none") rep(1, nrow(d)),
             if (force %in% c("unit", "two-way")) .tl_dummies(d$id),
             if (force %in% c("time", "two-way")) .tl_dummies(d$time),
             if (region) .tl_dummies(d$region)[, -1],
             do.call(cbind, lapply(1:p, function(k) .tl_dummies(d[[by]]) * powers[, k])),
             if (ry) .tl_dummies(d$ry), if (z) .tl_dummies(d$time) * d$z, if (x) d$x)
  use <- d$D == 0
  w <- if (W) sqrt(d$w) else rep(1, nrow(d))
  b <- lm.fit(M[use, ] * w[use], d$Y[use] * w[use], tol = 1e-10)$coefficients
  b[is.na(b)] <- 0
  rows <- qr(t(M[use, ]), tol = 1e-10)
  basis <- qr.Q(rows)[, seq_len(rows$rank)]
  rest <- M - M %*% basis %*% t(basis)
  list(effect = d$Y - drop(M %*% b), known = sqrt(rowSums(rest^2)) < 1e-6, beta = b[[ncol(M)]])
}

## A fit; $said holds its warnings, $told its messages.
.tl_fit <- function(d, ...) {
  said <- told <- character(0)
  a <- utils::modifyList(list(formula = Y ~ D, data = d, index = c("id", "time"), method = "cfe",
                              r = 0, CV = FALSE, parallel = FALSE), list(...))
  f <- withCallingHandlers(
    do.call(fect::fect, a),
    warning = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      told <<- c(told, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  f$said <- said
  f$told <- told
  f
}

## The effects of a fit, in the order of the rows of `d`
.tl_effects <- function(f, d) f$eff[cbind(match(d$time, rownames(f$eff)), match(d$id, colnames(f$eff)))]

## The fit equals the regression: the effect of each treated observation, their
## (weighted) average and the coefficient of x. `...` goes to fect().
.tl_equal <- function(d, p, by = "id", force = "two-way", x = FALSE, ry = FALSE, W = FALSE,
                      region = FALSE, z = FALSE, cells = 1e-3, ...) {
  a <- list(d, Q.type = .tl_orders[1:p], force = force, ...)
  if (by != "id") a$kappa <- by
  if (x) a$formula <- Y ~ D + x
  a$index <- c("id", "time", if (region) "region", if (ry) "ry")
  if (z) a$Z <- "z"
  if (W) a$W <- "w"
  f <- do.call(.tl_fit, a)
  reg <- .tl_regression(d, p, by, force, x, ry, W, region, z)
  treated <- d$D == 1
  known <- treated & reg$known
  effect <- .tl_effects(f, d)
  expect_gt(sum(known), 0.9 * sum(treated))
  expect_false(anyNA(effect[known]))
  expect_lt(max(abs(effect - reg$effect)[known]), cells)
  if (all(reg$known[treated])) {
    w <- if (W) d$w[treated] else rep(1, sum(treated))
    expect_lt(abs(f$att.avg - weighted.mean(reg$effect[treated], w)), 1e-3)
  }
  if (x) expect_lt(abs(c(f$beta) - reg$beta), 1e-3)
  expect_lt(f$niter, 200)
  ## no warning, unless a unit's untreated periods hardly show one of its trends
  expect_length(f$said, as.integer(by == "id" && .tl_share(d, p) < 0.1))
  invisible(f)
}

## The share of a trend's squared values that lies in the untreated observations
## of a unit: the smallest over the units and the orders up to `p`
.tl_share <- function(d, p) {
  all_periods <- unique(d$time)
  use <- d$D == 0
  min(vapply(1:p, function(k) min(tapply(d$time[use]^(2 * k), d$id[use], sum)) / sum(all_periods^(2 * k)), 0))
}

.tl_years <- function(d) {
  d$time <- d$time + 2000
  d
}

test_that("trends by unit: every effect equals the regression on the untreated observations", {
  skip_on_cran()
  for (missing in c(0, 30)) for (p in 1:3) for (force in c("two-way", "unit")) {
    d <- .tl_panel(1, missing)
    a <- .tl_equal(d, p, force = force)
    b <- .tl_equal(.tl_years(d), p, force = force)
    expect_equal(b$att.avg, a$att.avg, tolerance = 1e-6)
  }
})

test_that("trends by group of units: every effect equals the regression on the untreated observations", {
  skip_on_cran()
  for (missing in c(0, 30)) for (p in 1:3) for (force in c("two-way", "unit")) {
    d <- .tl_panel(2, missing)
    a <- .tl_equal(d, p, by = "grp", force = force)
    b <- .tl_equal(.tl_years(d), p, by = "grp", force = force)
    expect_equal(b$att.avg, a$att.avg, tolerance = 1e-6)
  }
})

test_that("trends with weights, a covariate and region-by-period effects equal the regression", {
  skip_on_cran()
  for (missing in c(0, 30)) for (by in c("id", "grp")) for (p in 1:3) {
    d <- .tl_years(.tl_panel(3, missing))
    .tl_equal(d, p, by, W = TRUE)
    .tl_equal(d, p, by, x = TRUE)
    .tl_equal(d, p, by, ry = TRUE)
    .tl_equal(d, p, by, x = TRUE, W = TRUE, force = "unit")
    .tl_equal(d, p, by, x = TRUE, ry = TRUE)
  }
})

test_that("trends with weights and region-by-period effects equal the regression", {
  skip_on_cran()
  for (seed in 1:3) for (by in c("id", "grp")) for (p in 1:2) {
    .tl_equal(.tl_years(.tl_panel(seed)), p, by, ry = TRUE, W = TRUE)
    ## With missing rows, some region-by-period effects rest on one or two
    ## observations. At the default `tol` the average is as close as elsewhere,
    ## and a single effect can be 0.01 away; a smaller `tol` closes the gap.
    d <- .tl_years(.tl_panel(seed, 30))
    .tl_equal(d, p, by, ry = TRUE, W = TRUE, cells = 0.03)
    .tl_equal(d, p, by, ry = TRUE, W = TRUE, tol = 1e-7)
  }
})

## Without unit effects. Treatment from period 12 or 13 of 20 on: the trends of the
## treated units are carried far beyond their untreated periods.
test_that("no unit effects, trends by unit: every effect equals the regression", {
  skip_on_cran()
  for (force in c("none", "time")) for (missing in c(0, 30)) for (p in 1:3) for (seed in 1:2) {
    .tl_equal(.tl_panel(seed, missing, start = 12), p, force = force)
  }
})

test_that("no unit effects, trends by group of units: every effect equals the regression", {
  skip_on_cran()
  for (force in c("none", "time")) for (missing in c(0, 30)) for (p in 1:3) {
    .tl_equal(.tl_panel(2, missing, start = 12), p, by = "grp", force = force)
    .tl_equal(.tl_panel(2, missing, start = 12), p, by = "region", force = force)
  }
})

test_that("no unit effects, trends in calendar years: every effect equals the regression in years", {
  skip_on_cran()
  for (force in c("none", "time")) for (missing in c(0, 30)) for (by in c("id", "grp")) for (p in 1:2) {
    d <- .tl_panel(1, missing)
    a <- .tl_equal(d, p, by, force = force)
    b <- .tl_equal(.tl_years(d), p, by, force = force)
    ## trends that start at zero in period 0 or in year 0 are different models
    if (by == "id") expect_gt(abs(a$att.avg - b$att.avg), 0.01)
  }
  for (force in c("none", "time")) for (missing in c(0, 30)) {
    .tl_equal(.tl_years(.tl_panel(1, missing)), 3, force = force)
  }
})

## With 12 to 16 periods the constant, or the effect of a unit's region, is almost
## a sum of t, t^2 and t^3 in calendar years. It still belongs to the model: the
## ATT without it is another number.
test_that("no unit effects, cubic trends in a short panel in calendar years equal the regression", {
  skip_on_cran()
  for (first in c(5, 7, 9)) {
    d <- .tl_panel(1, start = 14)
    d <- .tl_years(d[d$time >= first, ])
    .tl_equal(d, 3, force = "none")
    .tl_equal(d, 3, force = "time")
    .tl_equal(d, 3, force = "time", region = TRUE)
  }
})

test_that("no unit effects: weights, a covariate, region effects and Z equal the regression", {
  skip_on_cran()
  for (force in c("none", "time")) for (by in c("id", "grp")) for (p in 1:2) {
    d <- .tl_panel(3, missing = if (p == 1) 30 else 0, start = 13)
    .tl_equal(d, p, by, force, W = TRUE)
    .tl_equal(d, p, by, force, x = TRUE)
    .tl_equal(d, p, by, force, region = TRUE)
    .tl_equal(d, p, by, force, ry = TRUE)
    .tl_equal(d, p, by, force, z = TRUE)
    .tl_equal(d, p, by, force, x = TRUE, W = TRUE, region = TRUE)
  }
  for (force in c("none", "time")) {
    .tl_equal(.tl_panel(3, start = 13), 3, force = force, x = TRUE, region = TRUE)
  }
})

test_that("no unit effects: trends given as columns (Q) equal those built by Q.type", {
  skip_on_cran()
  d <- .tl_panel(5, 30)
  d$t1 <- d$time
  d$t2 <- d$time^2
  for (force in c("none", "time")) for (by in c("id", "grp")) {
    a <- .tl_equal(d, 2, by, force)
    b <- .tl_fit(d, Q = c("t1", "t2"), kappa = by, force = force)
    expect_equal(b$att.avg, a$att.avg, tolerance = 1e-6)
    expect_equal(b$eff, a$eff, tolerance = 1e-6)
  }
})

test_that("no unit effects, never-treated units as the comparison group: two regressions by hand", {
  skip_on_cran()
  for (force in c("none", "time")) for (missing in c(0, 30)) for (p in 1:3) for (x in c(FALSE, TRUE)) {
    d <- .tl_panel(4, missing, start = 13)
    if (p < 3) d <- .tl_years(d)
    powers <- .tl_powers(d$time, p)
    ## 1. the never-treated units give the constant or the period effects, and
    ##    the coefficient of x
    common <- cbind(if (force == "none") rep(1, nrow(d)) else .tl_dummies(d$time), if (x) d$x)
    trends <- do.call(cbind, lapply(1:p, function(k) .tl_dummies(d$id)[, 11:30] * powers[, k]))
    never <- d$id > 10
    b <- lm.fit(cbind(trends, common)[never, ], d$Y[never], tol = 1e-10)$coefficients[-seq_len(ncol(trends))]
    b[is.na(b)] <- 0
    effect <- d$Y - drop(common %*% b)
    ## 2. the untreated periods of a treated unit give its own trends
    for (i in 1:10) {
      k <- d$id == i
      own <- lm.fit(powers[k & d$D == 0, , drop = FALSE], effect[k & d$D == 0], tol = 1e-10)$coefficients
      effect[k] <- effect[k] - drop(powers[k, , drop = FALSE] %*% own)
    }
    f <- .tl_fit(d, formula = if (x) Y ~ D + x else Y ~ D, Q.type = .tl_orders[1:p], force = force,
                 time.component.from = "nevertreated")
    expect_lt(max(abs(.tl_effects(f, d) - effect)[d$D == 1]), 1e-3)
    expect_lt(abs(f$att.avg - mean(effect[d$D == 1])), 1e-3)
    expect_lt(f$niter, 200)
    expect_length(f$said, 0)
  }
})

## A trend column that is 1 in every period in use and 0 later. On the cells in
## use it equals the constant, so the data cannot tell the two apart. fect() does
## not pass such a column on; the call here is to the function that fits the model.
test_that("no unit effects: a trend equal to the constant on the cells in use gives a finite fit", {
  skip_on_cran()
  used <- 13
  I <- matrix(as.numeric(rep(1:20, 20) <= used), 20, 20)
  none <- array(0, c(20, 20, 0))
  unit <- array(rep(1:20, each = 20), c(20, 20, 1))
  for (seed in 1:3) for (weighted in c(FALSE, TRUE)) {
    set.seed(seed)
    Y <- matrix(5 + rep(rnorm(20), each = 20) + rnorm(400, sd = 0.3), 20) * I
    w <- if (weighted) matrix(exp(rnorm(400)), 20) * I else I
    level <- sum(Y) / sum(I)
    z <- fect:::complex_fe_ub(
      Y = Y, Y0 = matrix(level, 20, 20), X_covariates = none, X_extra_FE = none, X_Z = none,
      X_Q = array(I, c(20, 20, 1)), X_gamma = none, X_kappa = unit, Zgamma_id = list(),
      kappaQ_id = list(1L), I = I, W_in = if (weighted) w else matrix(0, 1, 1),
      beta0 = matrix(0, 1, 1), r = 0, force = 0, tol = 1e-5, max_iter = 5000)
    expect_true(all(is.finite(z$fit)))
    ## in use: the (weighted) mean of the unit
    unit_mean <- colSums(w * Y) / colSums(w)
    expect_lt(max(abs(z$fit[1:used, ] - rep(unit_mean, each = used))), 1e-3)
    ## not in use: the level of the outcome
    expect_lt(max(abs(z$fit[-(1:used), ] - level)), 0.5)
  }
})

test_that("a warning before the fit says when the untreated periods hardly show a trend", {
  skip_on_cran()
  for (force in c("two-way", "none", "time")) for (start in c(8, 11, 13, 15, 17)) for (p in 1:3) {
    d <- .tl_panel(1, start = start)
    f <- .tl_fit(d, Q.type = .tl_orders[1:p], force = force)
    warned <- .tl_share(d, p) < 0.1
    expect_length(f$said, as.integer(warned))
    if (warned) {
      expect_match(f$said, "nearly unidentified.*extrapolation")
      expect_match(f$said, "Use fewer trend terms (Q.type), or leave out units with few untreated periods.",
                   fixed = TRUE)
      expect_false(grepl("iteration|imputed|rate", f$said))
    }
    ## the fit equals the regression, with or without the warning
    reg <- .tl_regression(d, p, force = force)$effect[d$D == 1]
    expect_lt(abs(f$att.avg - mean(reg)), 1e-5 * max(abs(reg), 100))
  }
})

## 12 units and 120 periods, unit effects only. Units 1-4 enter in period
## `enter`, are untreated for eight periods and treated from then on. The effect
## of each is a matter of its own eight untreated observations.
.tl_long <- function(seed, enter) {
  set.seed(seed)
  N <- 12
  d <- expand.grid(time = 1:120, id = 1:N)
  d <- d[d$id > 4 | d$time >= enter, ]
  d$D <- as.integer(d$id <= 4 & d$time >= enter + 8)
  s <- d$time / 10
  d$Y <- rnorm(N)[d$id] + rnorm(N)[d$id] * s + rnorm(N)[d$id] * s^2 / 10 + d$D + rnorm(nrow(d), sd = 0.4)
  d$one <- 1
  d$w <- ifelse(d$id == 12, 10000, 1)
  d
}

test_that("few untreated periods in a long panel: each unit's effect equals its own regression", {
  skip_on_cran()
  weights <- list(list(), list(W = "one"), list(W = "w"), list(W.est = "w"))
  for (enter in c(1, 101)) for (p in 1:3) for (years in c(FALSE, TRUE)) {
    d <- .tl_long(1, enter)
    treated <- d$D == 1
    own <- rep(NA_real_, nrow(d))
    for (i in 1:4) {
      k <- which(d$id == i)
      X <- outer((d$time[k] - enter - 3.5) / 10, 0:p, "^")
      own[k] <- d$Y[k] - drop(X %*% qr.coef(qr(X[1:8, ], tol = 1e-12), d$Y[k[1:8]]))
    }
    if (years) d <- .tl_years(d)
    for (w in weights) {
      ## the weight of a control unit changes nothing
      f <- do.call(.tl_fit, c(list(d, Q.type = .tl_orders[1:p], force = "unit"), w))
      effect <- .tl_effects(f, d)
      ## an extrapolation over 112 periods is large: compare with its size
      expect_lt(max(abs(effect - own)[treated] / pmax(1, abs(own[treated]))), 1e-4)
      expect_equal(f$att.avg, mean(own[treated]), tolerance = 1e-4)
      expect_lt(f$niter, 200)
      expect_length(grep("extrapolation", f$said, invert = TRUE), 0)
    }
  }
})

test_that("one factor and linear trends: years and periods 1-20 give the same answer", {
  skip_on_cran()
  for (missing in c(0, 30)) for (a in list(list(), list(W = "w"), list(formula = Y ~ D + x),
                                           list(index = c("id", "time", "ry")),
                                           list(time.component.from = "nevertreated"))) {
    d <- .tl_panel(4, missing)
    a <- c(a, list(r = 1, Q.type = "linear"))
    f <- do.call(.tl_fit, c(list(d), a))
    g <- do.call(.tl_fit, c(list(.tl_years(d)), a))
    strict <- do.call(.tl_fit, c(list(d), a, list(tol = 1e-9, max.iteration = 50000)))
    expect_length(c(f$said, g$said), 0)
    expect_equal(g$att.avg, f$att.avg, tolerance = 1e-6)
    expect_equal(unname(g$eff), unname(f$eff), tolerance = 1e-6)
    expect_lt(abs(f$att.avg - strict$att.avg), 1e-3)
  }
})

.tl_cv <- list(CV = TRUE, r = c(0, 1), k = 4, seed = 1, Q.type = "linear", cv.method = "rolling",
               time.component.from = "nevertreated")
.tl_stopped <- "trial fits of the cross-validation stopped at max.iteration"

test_that("rolling folds with linear trends: years and periods 1-20 give the same scores and choice", {
  skip_on_cran()
  for (missing in c(0, 30)) for (seed in 1:2) {
    d <- .tl_panel(seed, missing)
    f <- do.call(.tl_fit, c(list(d), .tl_cv))
    g <- do.call(.tl_fit, c(list(.tl_years(d)), .tl_cv))
    expect_true(all(is.finite(f$CV.out[, "MSPE"])))
    expect_equal(g$CV.out, f$CV.out, tolerance = 1e-5)
    expect_equal(g$r.cv, f$r.cv)
    expect_equal(g$att.avg, f$att.avg, tolerance = 1e-6)
    expect_length(grep(.tl_stopped, c(f$told, f$said, g$told, g$said)), 0)
  }
})

test_that("a message says how many trial fits of the cross-validation stopped at max.iteration", {
  skip_on_cran()
  for (method in c("rolling", "block")) {
    a <- utils::modifyList(.tl_cv, list(cv.method = method, max.iteration = 3))
    f <- do.call(.tl_fit, c(list(.tl_panel(1, 30)), a))
    note <- grep(.tl_stopped, gsub("\\s+", " ", c(f$told, f$said)), value = TRUE)
    expect_length(note, 1)
    expect_match(note, "max.iteration = 3 ")
    n <- as.numeric(regmatches(note, gregexpr("[0-9]+", sub("trial fits.*", "", note)))[[1]])
    expect_length(n, 2)
    expect_gt(n[1], 0)
    expect_lte(n[1], n[2])
  }
})
