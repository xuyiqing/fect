## method = "cfe": equal weights, sets of groups that vary over time together with trends by unit,
## missing rows, and panels whose controls do not differ. Every expected number comes from lm().

## fect() with the settings of this file; the warnings are kept as an attribute
.gt_fit <- function(d, form = Y ~ D, ...) {
  a <- list(...); warned <- character(0)
  b <- list(index = c("id", "time"), method = "cfe", force = "two-way", r = 0, CV = FALSE, min.T0 = 1,
            parallel = FALSE)
  f <- withCallingHandlers(
    suppressMessages(do.call("fect", c(list(form, data = d), a, b[setdiff(names(b), names(a))]))),
    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  attr(f, "warned") <- warned
  f
}
.gt_at <- function(m, f, d) m[cbind(match(d$time, f$rawtime), match(d$id, f$id))]
.gt_ever <- function(d) d$id %in% d$id[d$D == 1]
## The untreated outcomes of the treated observations by least squares. never = FALSE: one lm() on
## all untreated observations. never = TRUE: lm() on the never-treated units for the parts in
## `common` (character: the terms), then lm() on each treated unit's outcomes before treatment for
## the parts in `own`.
.gt_hand <- function(d, common, own, never) {
  tr <- d$D == 1; ever <- .gt_ever(d); f <- function(y, v) as.formula(paste(y, "~", paste(v, collapse = " + ")))
  if (!never) return(suppressWarnings(predict(lm(f("Y", c(own, common)), d[!tr, ]), d[tr, ])))
  ## every control enters with its own constant and trend, a treated unit with those of a control
  m <- lm(f("Y", c(own, common)), d[!ever, ])
  q <- d; q$id[ever] <- d$id[!ever][1]
  d$base <- suppressWarnings(predict(m, q)); d$rest <- d$Y - d$base
  d$base[tr] + suppressWarnings(predict(lm(f("rest", own), d[ever & !tr, ]), d[tr, ]))
}
.gt_same <- function(f, d, hand, tol, label) {
  tr <- d$D == 1
  expect_lt(abs(f$att.avg - mean(d$Y[tr] - hand)), tol, label = paste(label, "ATT gap"))
  expect_lt(max(abs(.gt_at(f$Y.ct, f, d)[tr] - hand)), 10 * tol, label = paste(label, "largest gap"))
}
## it converged, in far fewer rounds than max.iteration
.gt_quick <- function(f, rounds, label) {
  expect_length(attr(f, "warned"), 0)
  expect_lt(f$niter, rounds, label = paste(label, "rounds"))
}

test_that("equal weights give the unweighted fit", {
  skip_on_cran()
  for (s in 1:2) for (gaps in c(FALSE, TRUE)) {
    set.seed(s); N <- 24; TT <- 12
    d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N))
    start <- c(8, 8, 9, 10, 10, 11, rep(Inf, N - 6)); d$D <- as.integer(d$time >= start[d$id])
    d$X1 <- rnorm(nrow(d)); l <- rnorm(N)
    d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + 3 * l[d$id] * sin(d$time) + d$X1 + 2 * d$D +
      rnorm(nrow(d), sd = 0.5)
    if (gaps) d <- d[-sample(which(d$D == 0), 18), ]
    d$one <- 1; d$three <- 3
    for (from in c("notyettreated", "nevertreated")) for (r in 0:1) for (x in c(FALSE, TRUE)) {
      if (r == 0 && !x) next
      fit <- function(...) {
        .gt_fit(d, if (x) Y ~ D + X1 else Y ~ D, r = r, time.component.from = from, tol = 1e-8, ...)
      }
      f <- fit(); if (r > 0) expect_equal(ncol(f$factor), 1)
      expect_gt(f$sigma2, 0.1)
      for (w in c("one", "three")) {
        h <- fit(W = w); lab <- paste("seed", s, if (gaps) "gaps", from, "r =", r, if (x) "X1", "weight", w)
        ## with missing rows the two fits need not stop in the same round
        tol <- if (gaps) 1e-6 else 1e-9
        expect_equal(h$att.avg, f$att.avg, tolerance = tol, label = paste(lab, "ATT"))
        expect_equal(h$sigma2, f$sigma2, tolerance = tol, label = paste(lab, "sigma2"))
        expect_lt(max(abs(h$res - f$res), na.rm = TRUE), 10 * tol, label = paste(lab, "residuals"))
        if (x) expect_equal(c(h$beta), c(f$beta), tolerance = tol, label = paste(lab, "beta"))
        if (r > 0) expect_equal(ncol(h$factor), 1, label = paste(lab, "factors"))
      }
    }
  }
})

test_that("region-by-quarter groups with trends by unit in calendar years equal one regression", {
  skip_on_cran()
  for (s in 1:2) for (gaps in c(FALSE, TRUE)) for (x in c(FALSE, TRUE)) {
    set.seed(s); N <- 30; TT <- 16
    d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N))
    start <- c(rep(c(11, 12, 14), 3), rep(Inf, N - 9)); d$D <- as.integer(d$time >= start[d$id])
    d$quarter <- 10 * (d$id %% 3) + (d$time - 1) %/% 4; d$unit <- d$id
    d$X1 <- rnorm(nrow(d)); d$year <- 2000 + d$time; d$centred <- d$time - 8
    d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(24)[d$quarter + 1] + 0.3 * rnorm(N)[d$id] * d$time +
      x * d$X1 + 2 * d$D + rnorm(nrow(d), sd = 0.3)
    if (gaps) d <- d[-sample(which(d$D == 0), 25), ]
    h <- .gt_hand(d, c("factor(time)", "factor(quarter)", if (x) "X1"),
                  c("factor(id)", "factor(id):centred"), never = FALSE)
    lab <- paste("seed", s, if (gaps) "missing rows", if (x) "X1")
    for (kappa in list(NULL, "unit")) {
      a <- list(d, if (x) Y ~ D + X1 else Y ~ D, index = c("id", "time", "quarter"), Q = "year",
                tol = 1e-8, max.iteration = 3000)
      a$kappa <- kappa; f <- do.call(.gt_fit, a)
      .gt_same(f, d, h, 1e-5, lab)
      .gt_quick(f, 1000, lab)
    }
  }
})

test_that("two sets of groups, trends by unit and missing rows: the year of origin does not matter", {
  skip_on_cran()
  ## the group sets, all shared by treated and control units
  sets <- list(
    "region by block, units" = function(d) list(10 * (d$id %% 3) + (d$time - 1) %/% 4, d$id %% 4),
    "region by period, blocks" = function(d) list(100 * (d$id %% 3) + d$time, 10 * (d$id %% 4) + (d$time - 1) %/% 5),
    "two sets of blocks" = function(d) list(10 * (d$id %% 3) + (d$time - 1) %/% 4, 10 * (d$id %% 2) + (d$time > 6)))
  for (n in names(sets)) for (x in c(FALSE, TRUE)) {
    set.seed(1); N <- 30; TT <- 14
    d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N))
    start <- c(rep(c(9, 10, 11), 3), rep(Inf, N - 9)); d$D <- as.integer(d$time >= start[d$id])
    g <- sets[[n]](d); d$g1 <- g[[1]]; d$g2 <- g[[2]]
    d$X1 <- rnorm(nrow(d)); d$from0 <- d$time - 1; d$from2000 <- 1999 + d$time; d$centred <- d$time - 7
    d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + rnorm(300)[d$g1 + 1] + rnorm(100)[d$g2 + 1] +
      0.3 * rnorm(N)[d$id] * d$time + x * d$X1 + d$D + rnorm(nrow(d), sd = 0.3)
    d <- d[-sample(which(d$id > 9), 15), ]
    h <- .gt_hand(d, c("factor(time)", "factor(g1)", "factor(g2)", if (x) "X1"),
                  c("factor(id)", "factor(id):centred"), never = TRUE)
    att <- c()
    for (Q in c("from0", "from2000")) {
      f <- .gt_fit(d, if (x) Y ~ D + X1 else Y ~ D, index = c("id", "time", "g1", "g2"), Q = Q,
                   time.component.from = "nevertreated", tol = 1e-8, max.iteration = 3000)
      .gt_same(f, d, h, 1e-5, paste(n, if (x) "X1", Q)); att[Q] <- f$att.avg
      .gt_quick(f, 1000, paste(n, if (x) "X1", Q))
    }
    expect_lt(abs(diff(att)), 1e-6, label = paste(n, if (x) "X1", "ATT, from 0 against from 2000"))
  }
})

## The controls all have the same outcomes, so their constants, and the coefficients on anything
## that differs between them, are zero or close to it.
.gt_alike <- function(seed, N, missing) {
  set.seed(seed); TT <- 12
  d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N))
  d$D <- as.integer(d$id <= 3 & d$time >= 10); d$Y <- rnorm(TT)[d$time] + 2 * d$D
  d$block <- (d$time - 1) %/% 4; d$Z1 <- rnorm(N)[d$id]
  if (missing) d <- d[-sample(which(d$D == 0), 5), ]
  d
}

test_that("controls with the same outcomes: no false warning with force = \"unit\"", {
  skip_on_cran()
  for (s in 1:2) for (N in c(8, 16)) for (missing in c(FALSE, TRUE)) {
    d <- .gt_alike(s, N, missing); lab <- paste("seed", s, N, "units", if (missing) "missing rows")
    f <- .gt_fit(d, force = "unit", time.component.from = "nevertreated")
    .gt_same(f, d, .gt_hand(d, NULL, "factor(id)", never = FALSE), 1e-8, lab)
    .gt_quick(f, 50, lab)
  }
})

test_that("controls with the same outcomes: no false warning with Z and groups by block", {
  skip_on_cran()
  for (s in 1:3) for (missing in c(FALSE, TRUE)) {
    d <- .gt_alike(s, 16, missing); lab <- paste("seed", s, if (missing) "missing rows")
    f <- .gt_fit(d, force = "unit", time.component.from = "nevertreated", Z = "Z1", gamma = "block",
                 index = c("id", "time", "block"))
    .gt_same(f, d, .gt_hand(d, c("Z1:factor(block)", "factor(block)"), "factor(id)", never = TRUE), 1e-5, lab)
    .gt_quick(f, 50, lab)
  }
})
