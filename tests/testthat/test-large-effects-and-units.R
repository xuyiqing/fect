## Estimates must not depend on numbers the model absorbs or on units of
## measurement. In every block the answer is known from the model:
## - numbers added to the unit, period or group effects are absorbed: nothing moves;
## - Y + k * x moves the coefficient of x by k and nothing else;
## - a covariate multiplied by k has its coefficient divided by k;
## - trends of all orders up to p by unit do not depend on how periods are numbered.
## Fits run at the default tolerance unless a call says otherwise.

## 30 units in 10 regions, 14 periods, units 1-10 treated from period 11 on; one
## treated and two control units per region. Some control units change school.
.lu_panel <- function(seed, missing = 0) {
  set.seed(seed)
  N <- 30; TT <- 14
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$id <= 10 & d$time >= 11)
  region <- 1 + (d$id - 1) %% 10
  moves <- sample(4:10, N, TRUE)
  other <- sample(10, N, TRUE)
  d$ry <- region * 100 + d$time
  d$sch <- ifelse(d$id > 10 & d$id %% 4 == 0 & d$time >= moves[d$id], other[d$id], region)
  d$x <- rnorm(nrow(d))
  d$x2 <- 0.5 * d$x + rnorm(nrow(d))
  d$w <- runif(nrow(d), 0.5, 2)
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(1100)[d$ry] + rnorm(N)[d$id] * rnorm(TT)[d$time] +
    0.5 * rnorm(N)[d$id] * rnorm(TT)[d$time] + d$x - 0.5 * d$x2 + d$D + rnorm(nrow(d), sd = 0.4)
  ## numbers to add to effects
  d$a_unit <- rnorm(N)[d$id]
  d$a_period <- rnorm(TT)[d$time]
  d$a_ry <- rnorm(1100)[d$ry]
  d$a_sch <- rnorm(10)[d$sch]
  if (missing > 0) d <- d[-sample(which(d$D == 0), missing), ]
  d
}

## A fit; $notes holds its messages and warnings.
.lu_fit <- function(data, ...) {
  notes <- character(0)
  a <- utils::modifyList(list(formula = Y ~ D + x + x2, data = data, index = c("id", "time"),
                              CV = FALSE, parallel = FALSE), list(...))
  keep <- function(restart) function(m) {
    notes <<- c(notes, gsub("\\s+", " ", conditionMessage(m)))
    invokeRestart(restart)
  }
  f <- withCallingHandlers(do.call(fect::fect, a), message = keep("muffleMessage"),
                           warning = keep("muffleWarning"))
  f$notes <- notes
  f
}

.lu_call <- function(data, args) do.call(.lu_fit, c(list(data), args))

## `b` equals `a` up to `limit` (absolute), with the coefficients moved by `move`
.lu_same <- function(b, a, limit, move = 0) {
  expect_lt(abs(b$att.avg - a$att.avg), limit)
  expect_lt(max(abs(b$att - a$att)), 2 * limit)
  if (length(a$beta)) expect_lt(max(abs(b$beta - move - a$beta)), limit)
  expect_length(grep("converge", b$notes), 0)
}

## The effects of region by year (and of schools) in a model with factors
.lu_groups <- function(args, seeds, limit) {
  for (r in 1:2) for (seed in seeds) {
    d <- .lu_panel(seed)
    a <- c(args, list(method = "cfe", r = r))
    base <- .lu_call(d, a)
    .lu_same(base, .lu_call(d, c(a, list(tol = 1e-9, max.iteration = 50000))), max(limit, 1e-3))
    for (sd in c(10, 100, 1000)) {
      e <- d
      e$Y <- e$Y + sd * e$a_ry
      if ("sch" %in% a$index) e$Y <- e$Y + sd * e$a_sch
      .lu_same(.lu_call(e, a), base, limit)
    }
  }
}

test_that("cfe with factors: large region-by-year effects change nothing", {
  skip_on_cran()
  .lu_groups(list(index = c("id", "time", "ry")), 1:2, 1e-4)
})

test_that("cfe with factors: large effects of two sets of groups change nothing", {
  skip_on_cran()
  .lu_groups(list(index = c("id", "time", "ry", "sch")), 1:2, 1e-4)
})

test_that("cfe with factors and weights: large region-by-year effects change nothing", {
  skip_on_cran()
  .lu_groups(list(index = c("id", "time", "ry"), W = "w"), 1:2, 1e-3)
})

test_that("cfe with factors of never-treated units: large region-by-year effects change nothing", {
  skip_on_cran()
  .lu_groups(list(index = c("id", "time", "ry"), time.component.from = "nevertreated"), 1:2, 1e-4)
})

## Large unit effects, period effects and coefficient of x
.lu_large <- function(d, args, limit) {
  base <- .lu_call(d, args)
  for (sd in c(100, 1000)) for (v in c("a_unit", "a_period", "x")) {
    e <- d
    e$Y <- e$Y + sd * e[[v]]
    .lu_same(.lu_call(e, args), base, limit, if (v == "x") c(sd, 0) else 0)
  }
  invisible(base)
}

test_that("cfe: large unit effects, period effects and coefficients change nothing else", {
  skip_on_cran()
  for (missing in c(0, 25)) {
    d <- .lu_panel(4, missing)
    .lu_large(d, list(method = "cfe", r = 1), 1e-4)
    .lu_large(d, list(method = "cfe", r = 2), 1e-4)
    .lu_large(d, list(method = "cfe", r = 1, index = c("id", "time", "ry")), 1e-4)
    .lu_large(d, list(method = "cfe", r = 1, W = "w"), 1e-3)
  }
})

test_that("mc: large unit effects, period effects and coefficients change nothing else", {
  skip_on_cran()
  for (missing in c(0, 25)) for (seed in 1:2) {
    d <- .lu_panel(seed, missing)
    .lu_large(d, list(method = "mc", lambda = 0.005), 1e-4)
    .lu_large(d, list(method = "mc", lambda = 0.005, W = "w"), 1e-3)
    ## no low-rank part is left: unit and period effects only
    big <- .lu_large(d, list(method = "mc", lambda = 10), 1e-4)
    ols <- lm(Y ~ x + x2 + factor(id) + factor(time), d[d$D == 0, ])
    att <- mean(d$Y[d$D == 1] - predict(ols, d[d$D == 1, ]))
    expect_lt(abs(big$att.avg - att), 1e-4)
    expect_lt(max(abs(big$beta - coef(ols)[c("x", "x2")])), 1e-4)
    .lu_same(big, .lu_call(d, list(method = "fe")), 1e-4)
  }
})

test_that("cfe CV with never-treated units: large region-by-year effects do not move the scores", {
  skip_on_cran()
  a <- list(method = "cfe", index = c("id", "time", "ry"), time.component.from = "nevertreated",
            CV = TRUE, r = c(0, 2), k = 5, seed = 1)
  for (seed in 1:2) {
    d <- .lu_panel(seed)
    base <- .lu_call(d, a)
    for (sd in c(10, 100)) {
      e <- d
      e$Y <- e$Y + sd * e$a_ry
      f <- .lu_call(e, a)
      ratio <- f$CV.out / base$CV.out
      expect_equal(f$r.cv, base$r.cv)
      expect_lt(max(abs(ratio[, c("MSPE", "WMSPE", "RMSE")] - 1)), 0.02)
      ## the median and the geometric mean of the errors move a little more
      expect_lt(max(abs(ratio[, c("GMSPE", "WGMSPE", "MAD")] - 1)), 0.1)
      .lu_same(f, base, 1e-4)
    }
  }
})

.lu_interfe <- function(d, r, formula = Y ~ x + x2) {
  f <- suppressWarnings(suppressMessages(
    fect::interFE(formula, data = d[d$id > 10, ], index = c("id", "time"), r = r, force = "two-way")))
  as.numeric(f$beta)
}

test_that("gsynth and interFE(): the units of the covariates do not matter", {
  skip_on_cran()
  for (missing in c(0, 25)) {
    d <- .lu_panel(5, missing)
    base <- .lu_call(d, list(method = "gsynth", r = 1))
    direct <- lapply(0:1, function(r) .lu_interfe(d, r))
    ols <- coef(lm(Y ~ x + x2 + factor(id) + factor(time), d[d$id > 10, ]))[c("x", "x2")]
    expect_equal(direct[[1]], unname(ols), tolerance = 1e-5)
    for (k in c(1e-3, 1e3, 1e4, 1e5, 1e6)) for (k2 in c(1, k)) {
      e <- d
      e$x <- e$x * k
      e$x2 <- e$x2 * k2
      f <- .lu_call(e, list(method = "gsynth", r = 1))
      expect_equal(f$att.avg, base$att.avg, tolerance = 1e-6)
      expect_equal(c(f$beta) * c(k, k2), c(base$beta), tolerance = 1e-6)
      for (r in 0:1) expect_equal(.lu_interfe(e, r) * c(k, k2), direct[[r + 1]], tolerance = 1e-6)
    }
  }
})

test_that("interFE(): the mean of a covariate does not matter, however large", {
  skip_on_cran()
  for (missing in c(0, 25)) for (seed in 1:2) {
    d <- .lu_panel(seed, missing)
    e <- d
    ## rounding: 1e10 leaves about six digits of x
    e$x <- e$x + 1e10
    expect_equal(.lu_interfe(e, 1), .lu_interfe(d, 1), tolerance = 1e-5)
  }
})

.lu_methods <- list(fe = list(method = "fe"), ife = list(method = "ife", r = 1), cfe = list(method = "cfe", r = 1),
                    mc = list(method = "mc", lambda = 0.01), gsynth = list(method = "gsynth", r = 1))

test_that("the mean of a covariate does not matter, however large", {
  skip_on_cran()
  for (missing in c(0, 25)) for (seed in 1:2) {
    d <- .lu_panel(seed, missing)
    e <- d
    e$x <- e$x + 1e10
    for (a in .lu_methods) {
      f <- .lu_call(e, a)
      .lu_same(f, .lu_call(d, a), 1e-5)
      expect_length(grep("Dropped", f$notes), 0)
    }
  }
})

test_that("normalize = TRUE keeps the covariates of outcomes in the trillions", {
  skip_on_cran()
  for (missing in c(0, 25)) {
    d <- .lu_panel(6, missing)
    for (a in .lu_methods) {
      base <- .lu_call(d, a)
      expect_false(anyNA(base$beta))
      for (k in c(1e13, 1e15)) for (normalize in c(FALSE, TRUE)) {
        e <- d
        e$Y <- e$Y * k
        b <- a
        if (!is.null(a$lambda)) b$lambda <- a$lambda * k
        f <- .lu_call(e, c(b, list(normalize = normalize)))
        expect_equal(c(f$att.avg, f$beta) / k, c(base$att.avg, base$beta), tolerance = 1e-5)
        expect_length(grep("Dropped|converge", f$notes), 0)
      }
    }
  }
})

test_that("a covariate without variation is dropped, others are kept in any unit", {
  skip_on_cran()
  for (missing in c(0, 25)) {
    d <- .lu_panel(7, missing)
    for (a in .lu_methods) {
      base <- .lu_call(d, a)
      without <- .lu_call(d, c(a, list(formula = Y ~ D + x)))
      for (k in c(1e-6, 1, 1e13)) {
        e <- d
        e$x <- e$x * k
        f <- .lu_call(e, a)
        expect_equal(c(f$att.avg, f$beta * c(k, 1)), c(base$att.avg, base$beta), tolerance = 1e-5)
        expect_length(grep("Dropped", f$notes), 0)
        ## no variation at all, or none within units
        for (v in list(rep(3.7, nrow(d)), d$a_unit)) {
          e$flat <- v * k
          f <- .lu_call(e, c(a, list(formula = Y ~ D + x + flat)))
          expect_true(is.na(f$beta[2]))
          expect_length(grep("Dropped 1 covariate", f$notes), 1)
          expect_equal(c(f$att.avg, f$beta[1] * k), c(without$att.avg, without$beta[1]), tolerance = 1e-6)
        }
      }
    }
  }
})

test_that("a covariate that is nothing but rounding error is dropped", {
  skip_on_cran()
  for (missing in c(0, 25)) {
    d <- .lu_panel(7, missing)
    for (size in c(1, 10, 100)) {
      ## the residuals of a regression that explains its outcome exactly
      d$z <- residuals(lm(I(size * (a_unit + a_period)) ~ factor(id) + factor(time), d))
      expect_lt(sd(d$z), 1e-10)
      for (a in .lu_methods) for (normalize in c(FALSE, TRUE)) {
        a$normalize <- normalize
        f <- .lu_call(d, c(a, list(formula = Y ~ D + x + x2 + z)))
        without <- .lu_call(d, a)
        expect_true(is.na(f$beta[3]))
        expect_length(grep("Dropped 1 covariate.*no variation", f$notes), 1)
        expect_equal(c(f$att.avg, f$beta[1:2]), c(without$att.avg, without$beta), tolerance = 1e-6)
      }
    }
  }
})

test_that("fits without factors: large effects and coefficients change nothing else", {
  skip_on_cran()
  ry <- c("id", "time", "ry")
  fits <- list(list(method = "fe", W = "w"), list(method = "cfe", r = 0, W = "w"),
               list(method = "cfe", r = 0, index = ry), list(method = "cfe", r = 0, index = ry, W = "w"))
  for (missing in c(0, 25)) for (seed in 1:2) for (a in fits) {
    d <- .lu_panel(seed, missing)
    base <- .lu_call(d, a)
    ## the regression on the untreated observations
    region <- identical(a$index, ry)
    use <- d[d$D == 0, ]
    use$v <- if (is.null(a$W)) 1 else use$w
    ols <- lm(if (region) Y ~ x + x2 + factor(id) + factor(ry) else Y ~ x + x2 + factor(id) + factor(time),
              use, weights = v)
    expect_lt(max(abs(base$beta - coef(ols)[c("x", "x2")])), 1e-3)
    for (v in c("a_unit", "a_period", if (region) "a_ry", "x")) {
      e <- d
      e$Y <- e$Y + 1000 * e[[v]]
      .lu_same(.lu_call(e, a), base, 1e-4, if (v == "x") c(1000, 0) else 0)
    }
  }
})

## 30 units, 20 periods, units 1-10 treated from period 16 on; trends by unit
.lu_trends <- function(seed, missing = 0) {
  set.seed(seed)
  N <- 30; TT <- 20
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$id <= 10 & d$time >= 16)
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(N)[d$id] * d$time / 5 + rnorm(N)[d$id] * (d$time / 10)^2 +
    rnorm(N)[d$id] * rnorm(TT)[d$time] + d$D + rnorm(nrow(d), sd = 0.4)
  if (missing > 0) d <- d[-sample(which(d$D == 0), missing), ]
  d
}

.lu_orders <- list("linear", c("linear", "quadratic"), c("linear", "quadratic", "cubic"))

.lu_renumber <- function(d, ...) {
  a <- list(formula = Y ~ D, method = "cfe", time.component.from = "nevertreated", CV = TRUE, seed = 1, ...)
  e <- d
  e$time <- e$time + 2000
  f <- .lu_call(d, a)
  g <- .lu_call(e, a)
  expect_true(all(is.finite(f$CV.out[, "MSPE"])))
  expect_equal(g$CV.out, f$CV.out, tolerance = 1e-5)
  expect_equal(g$r.cv, f$r.cv)
  expect_equal(g$att.avg, f$att.avg, tolerance = 1e-6)
  expect_length(grep("converge", c(f$notes, g$notes)), 0)
  invisible(g)
}

test_that("cfe CV with trends, leave-one-out: periods 2001-2020 and 1-20 give the same scores", {
  skip_on_cran()
  for (p in 1:3) for (seed in 1:2) {
    d <- .lu_trends(seed)
    g <- .lu_renumber(d, Q.type = .lu_orders[[p]], r = c(0, 2), cv.method = "loo")
    ## By hand for r = 0: every outcome before treatment, predicted from the
    ## unit's other outcomes net of the control units' period means
    Y <- matrix(d$Y, 20)
    rest <- (Y - rowMeans(Y[, 11:30]))[1:15, 1:10]
    X <- cbind(1, poly(1:20, p)[1:15, ])
    e <- sapply(1:15, function(t) rest[t, ] - drop(X[t, ] %*% qr.coef(qr(X[-t, ]), rest[-t, ])))
    expect_equal(unname(g$CV.out[1, "MSPE"]), mean(e^2), tolerance = 1e-6)
    .lu_renumber(.lu_trends(seed, 30), Q.type = .lu_orders[[p]], r = c(0, 2), cv.method = "loo")
  }
})

test_that("cfe CV with trends, block folds: periods 2001-2020 and 1-20 give the same scores", {
  skip_on_cran()
  for (missing in c(0, 30)) for (p in 1:3) {
    .lu_renumber(.lu_trends(1, missing), Q.type = .lu_orders[[p]], r = c(0, 1), cv.method = "block", k = 2)
  }
})

test_that("cfe CV with trends, rolling folds: periods 2001-2020 and 1-20 give the same scores", {
  skip_on_cran()
  ## few units and one fold, to save time
  d <- .lu_trends(1)
  .lu_renumber(d[d$id %in% c(1:5, 11:22), ], Q.type = "linear", r = c(0, 1), cv.method = "rolling", k = 1)
  .lu_renumber(.lu_trends(1, 30), Q.type = "linear", r = c(0, 1), cv.method = "rolling", k = 1)
})
