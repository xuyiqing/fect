## Cross-validation with method = "cfe" and time.component.from =
## "nevertreated": a held-out outcome is scored only if the outcomes left in the
## fold determine all terms of the model there jointly, and every number of
## factors is scored on the same outcomes.
##
## Two kinds of reference are used. (1) Numbers added to the effects of the
## groups (or to the period coefficients of Z) are absorbed by the model, so
## they must not move a score, the choice of r or the ATT. (2) With
## cv.method = "loo", the scores are recomputed in base R (lm / qr / svd).

.so_said <- character(0)

.so_fit <- function(data, ...) {
  .so_said <<- character(0)
  a <- utils::modifyList(list(formula = Y ~ D, data = data, index = c("id", "time"),
                              method = "cfe", force = "two-way", CV = TRUE, seed = 1,
                              time.component.from = "nevertreated", parallel = FALSE), list(...))
  withCallingHandlers(suppressWarnings(do.call(fect::fect, a)), message = function(m) {
    .so_said <<- c(.so_said, gsub("\\s+", " ", conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
}

.so_mspe <- function(fit) unname(as.numeric(fit$CV.out[, "MSPE"]))
.so_compared <- function() grep("^Cross-validation compares up to", trimws(.so_said), value = TRUE)

## 30 units, 10 of them treated from period 11 on. Region-by-year groups, and
## schools: the school of a region, but every fourth unit (from unit `from` on)
## changes to another one.
.so_schools <- function(seed, from = 1) {
  set.seed(seed)
  N <- 30; TT <- 14; R <- 10
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$id <= 10 & d$time >= 11)
  reg <- 1 + (1:N) %% R
  other <- sample(R, N, TRUE)
  moves <- sample(4:10, N, TRUE)
  d$ry <- reg[d$id] * 100 + d$time
  d$sch <- ifelse(d$id >= from & d$id %% 4 == 0 & d$time >= moves[d$id], other[d$id], reg[d$id])
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(1100)[d$ry] + rnorm(R)[d$sch] +
    rnorm(N)[d$id] * rnorm(TT)[d$time] + d$D + rnorm(nrow(d), sd = 0.4)
  d$all <- 1
  d
}

## 40 units, treated from period 10 or 12 on. Z is 1 for four treated units and
## for the first `nz` control units; its effect differs by period.
.so_zpanel <- function(seed, nz) {
  set.seed(seed)
  N <- 40; TT <- 14
  start <- c(rep(c(10, 12), 6), rep(99, 28))
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$time >= start[d$id])
  d$Z <- as.integer(d$id %in% c(1:4, 12 + seq_len(nz)))
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(TT)[d$time] * d$Z +
    rnorm(N)[d$id] * rnorm(TT)[d$time] + d$D + rnorm(nrow(d), sd = 0.4)
  d
}

## 50 units, 16 treated with starts `start`; each treated unit has season groups
## of its own (4 seasons), the control units share theirs.
.so_seasons <- function(seed, start) {
  set.seed(seed)
  N <- 50; TT <- 20; ntr <- length(start)
  start <- c(start, rep(99, N - ntr))
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$time >= start[d$id])
  d$g <- ifelse(d$id <= ntr, 1000 + d$id * 100, 0) + d$time %% 4
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(N)[d$id] * rnorm(TT)[d$time] +
    rnorm(5000)[d$g + 1] + d$D + rnorm(nrow(d), sd = 0.7)
  d
}

## Squared errors of the leave-one-period-out predictions of .so_seasons():
## rows = untreated outcomes of the treated units, columns = r; NA where the
## unit's other outcomes do not determine the prediction. The seasons of the
## control units are functions of the period, so their fit is a two-way
## demeaning and the singular vectors of the remainder.
.so_seasons_hand <- function(d, start, R) {
  TT <- max(d$time); ntr <- length(start)
  Y <- matrix(d$Y, TT)
  C <- Y[, -seq_len(ntr)]
  xi <- rowMeans(C)
  U <- svd(C - outer(xi, colMeans(C) - mean(C), "+"))$u
  season <- outer(seq_len(TT) %% 4, 0:3, "==") + 0
  sapply(R, function(r) {
    X <- cbind(season, U[, seq_len(r)])
    unlist(lapply(seq_len(ntr), function(i) sapply(seq_len(start[i] - 1), function(t) {
      k <- setdiff(seq_len(start[i] - 1), t)
      if (qr(X[k, , drop = FALSE])$rank < qr(X[c(k, t), , drop = FALSE])$rank) return(NA)
      b <- qr.coef(qr(X[k, , drop = FALSE]), Y[k, i] - xi[k])
      b[is.na(b)] <- 0
      (Y[t, i] - xi[t] - sum(X[t, ] * b))^2
    })))
  })
}

test_that("cfe CV: effects of two sets of groups do not move the scores", {
  skip_on_cran()
  index <- c("id", "time", "ry", "sch")
  for (seed in c(1, 2, 4)) {
    d <- .so_schools(seed)
    set.seed(99)
    e <- d
    e$Y <- e$Y + 10 * rnorm(10)[e$sch]
    a <- .so_fit(d, index = index, r = c(0, 1), k = 10)
    b <- .so_fit(e, index = index, r = c(0, 1), k = 10)
    ## the folds stop at a loose tolerance, hence the wide limit
    expect_equal(.so_mspe(b) / .so_mspe(a), c(1, 1), tolerance = 0.3)
    expect_equal(b$r.cv, a$r.cv)
    expect_equal(b$att.avg, a$att.avg, tolerance = 1e-3)
  }
})

test_that("cfe CV: the scores agree closely when the folds run at a strict tolerance", {
  skip_on_cran()
  ## The common trend adds nothing to region-by-year effects, but with a trend
  ## the folds use `tol` itself.
  args <- list(index = c("id", "time", "ry", "sch"), Q = "time", kappa = "all", r = c(0, 1),
               k = 5, tol = 1e-6, max.iteration = 3000)
  for (seed in c(1, 19)) {
    d <- .so_schools(seed)
    set.seed(99)
    add <- list(2 * rnorm(1100)[d$ry], 2 * rnorm(10)[d$sch])
    a <- do.call(.so_fit, c(list(d), args))
    for (v in add) {
      e <- d
      e$Y <- e$Y + v
      b <- do.call(.so_fit, c(list(e), args))
      expect_equal(.so_mspe(b), .so_mspe(a), tolerance = 1e-3)
      expect_equal(b$r.cv, a$r.cv)
      expect_equal(b$att.avg, a$att.avg, tolerance = 1e-4)
    }
  }
})

test_that("cfe CV: leave-one-out scores with two sets of groups equal the hand calculation", {
  skip_on_cran()
  for (own in c(FALSE, TRUE)) for (seed in 1:2) {
    d <- .so_schools(seed, from = 11)
    ## schools without a control unit: those outcomes have no counterfactual and
    ## are left out, both as held-out outcomes and for the unit's constant
    if (own) {
      d$sch[d$id == 1 & d$time == 3] <- 11
      d$sch[d$id %in% 2:3 & d$time == 5] <- 12
    }
    b <- coef(lm(Y ~ factor(id) + factor(time) + factor(ry) + factor(sch), d[d$id > 10, ]))
    at <- function(set, v) {
      z <- b[paste0("factor(", set, ")", v)]
      ifelse(is.na(z), 0, z)
    }
    pre <- d[d$id <= 10 & d$D == 0 & d$sch <= 10, ]
    expect_equal(nrow(pre), if (own) 97 else 100)
    pre$rest <- pre$Y - at("time", pre$time) - at("ry", pre$ry) - at("sch", pre$sch)
    err <- sapply(seq_len(nrow(pre)), function(i) {
      pre$rest[i] - mean(pre$rest[pre$id == pre$id[i] & pre$time != pre$time[i]])
    })
    fit <- .so_fit(d, index = c("id", "time", "ry", "sch"), r = c(0, 1), cv.method = "loo",
                   tol = 1e-8, max.iteration = 20000)
    expect_equal(.so_mspe(fit)[1], mean(err^2), tolerance = 1e-5)
  }
})

test_that("cfe CV: the period effects of a Z that one control unit has do not move the scores", {
  skip_on_cran()
  for (cv in c("rolling", "block")) for (seed in 1:2) {
    d <- .so_zpanel(seed, 1)
    e <- d
    e$Y <- e$Y + 5 * sin(e$time) * e$Z
    a <- .so_fit(d, Z = "Z", r = c(0, 2), k = 10, cv.method = cv, tol = 1e-8, max.iteration = 20000)
    b <- .so_fit(e, Z = "Z", r = c(0, 2), k = 10, cv.method = cv, tol = 1e-8, max.iteration = 20000)
    expect_equal(.so_mspe(b) / .so_mspe(a), rep(1, 3), tolerance = 0.03)
    expect_equal(b$r.cv, a$r.cv)
    expect_equal(b$att.avg, a$att.avg, tolerance = 1e-5)
  }
})

test_that("cfe CV: leave-one-out scores do not depend on the upper limit of r", {
  skip_on_cran()
  ## 1 treated unit with 14 periods before treatment, 15 with 8: with four
  ## seasons, 4 or more factors can be scored for the first unit only
  start <- c(15, rep(9, 15))
  for (seed in 1:3) {
    d <- .so_seasons(seed, start)
    e <- .so_seasons_hand(d, start, 0:6)
    expect_equal(colSums(!is.na(e)), rep(c(134, 14), c(4, 3)))
    low <- .so_fit(d, index = c("id", "time", "g"), cv.method = "loo", r = c(0, 3), min.T0 = 5)
    expect_length(.so_compared(), 0)
    high <- .so_fit(d, index = c("id", "time", "g"), cv.method = "loo", r = c(0, 6), min.T0 = 5)
    expect_match(.so_compared(), "compares up to 3 factor", all = TRUE)
    expect_length(.so_compared(), 1)
    expect_equal(.so_mspe(low), colMeans(e)[1:4], tolerance = 1e-5)
    expect_equal(.so_mspe(high)[1:4], .so_mspe(low), tolerance = 1e-8)
    expect_equal(.so_mspe(high)[5:7], rep(Inf, 3))
    expect_equal(high$r.cv, low$r.cv)
    expect_equal(high$att.avg, low$att.avg, tolerance = 1e-8)
  }
})

test_that("cfe CV: all numbers of factors are scored on the same outcomes", {
  skip_on_cran()
  ## 9 treated units with 14 periods before treatment, 7 with 8: with 4 to 6
  ## factors more than half of the outcomes are left, those of the first 9 units
  start <- rep(c(15, 9), c(9, 7))
  for (seed in 1:2) {
    d <- .so_seasons(seed, start)
    e <- .so_seasons_hand(d, start, 0:6)
    expect_equal(colSums(!is.na(e)), rep(c(182, 126), c(4, 3)))
    low <- .so_fit(d, index = c("id", "time", "g"), cv.method = "loo", r = c(0, 3), min.T0 = 5)
    expect_equal(.so_mspe(low), colMeans(e)[1:4], tolerance = 1e-5)
    high <- .so_fit(d, index = c("id", "time", "g"), cv.method = "loo", r = c(0, 6), min.T0 = 5)
    expect_length(.so_compared(), 0)
    expect_equal(.so_mspe(high), colMeans(e[stats::complete.cases(e), ]), tolerance = 1e-5)
  }
})

test_that("cfe CV: treated_units keeps its choice when the upper limit of r rises", {
  skip_on_cran()
  start <- c(15, rep(9, 15))
  for (seed in c(2, 5, 9, 16)) {
    d <- .so_seasons(seed, start)
    low <- .so_fit(d, index = c("id", "time", "g"), cv.method = "treated_units", r = c(0, 3), min.T0 = 5)
    high <- .so_fit(d, index = c("id", "time", "g"), cv.method = "treated_units", r = c(0, 6), min.T0 = 5)
    expect_length(.so_compared(), 1)
    expect_equal(.so_mspe(high)[1:4], .so_mspe(low), tolerance = 1e-8)
    expect_equal(.so_mspe(high)[5:7], rep(Inf, 3))
    expect_equal(high$r.cv, low$r.cv)
    expect_equal(high$att.avg, low$att.avg, tolerance = 1e-8)
  }
})

test_that("cfe CV: stops when no held-out outcome can be scored", {
  skip_on_cran()
  set.seed(1)
  N <- 30; TT <- 16
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$id <= 8 & d$time >= 11)
  ## each control unit is alone in its region in every period; the treated units
  ## share two regions, whose effects differ by block of periods
  block <- findInterval(d$time, c(1, 5, 9))
  d$g <- ifelse(d$id <= 8, 10 * (d$id %% 2) + block, 100 * d$id + d$time)
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(N)[d$id] * rnorm(TT)[d$time] +
    rnorm(max(d$g))[d$g + 1] + d$D + rnorm(nrow(d), sd = 0.4)
  for (cv in c("rolling", "block")) {
    expect_error(.so_fit(d, index = c("id", "time", "g"), r = c(0, 2), cv.method = cv),
                 "Cross-validation cannot score any held-out outcome")
  }
  for (r in 0:1) {
    fit <- .so_fit(d, index = c("id", "time", "g"), r = r, CV = FALSE)
    expect_true(is.finite(fit$att.avg))
    expect_equal(fit$r.cv, r)
  }
})
