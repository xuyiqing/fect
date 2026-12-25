## ---------------------------------------------------------------
## estimand(fit, "aptt", "event.time") divides the average effect by the
## average untreated outcome. It stops when, at some event time, that average is
## less than 5 of its own standard errors from zero. The averages and their
## standard errors are computed here from the data, the effects and the draws,
## and compared with the error object, which holds them at full precision.
## ---------------------------------------------------------------

## A panel of N units and 10 periods with treatment dates `start` for the first
## units, spells of `len` periods and an average untreated outcome near `level`.
.as_panel <- function(level, start = c(6, 6, 6, 6, 8, 8), N = 20, len = Inf, seed = 1) {
  set.seed(seed)
  d <- expand.grid(time = 1:10, id = seq_len(N))
  s <- c(start, rep(Inf, N - length(start)))[d$id]
  d$on <- ifelse(is.finite(s), d$time - s + 1, NA)
  d$off <- ifelse(is.finite(s) & d$on > len, d$on - len, NA)
  d$D <- as.integer(!is.na(d$on) & d$on >= 1 & d$on <= len)
  d$Y <- level + rnorm(N)[d$id] + rnorm(10, sd = 0.3)[d$time] + 2 * d$D +
    rnorm(nrow(d), sd = 0.3)
  d$w <- runif(N, 0.2, 3)[d$id]
  d
}

.as_fit <- function(d, vartype = "bootstrap", ...) {
  suppressWarnings(suppressMessages(fect::fect(
    Y ~ D, data = d, index = c("id", "time"), r = 0, CV = FALSE,
    method = if (vartype == "parametric") "gsynth" else "fe", se = TRUE,
    vartype = vartype, nboots = 40, keep.sims = TRUE, parallel = FALSE, seed = 1, ...)))
}

.as_mean <- function(v, w) if (length(v)) sum(v * w) / sum(w) else NA_real_

## One row per event time in `at`: the average untreated outcome, its distance z
## from zero in standard errors, and the APTT with its standard error.
.as_hand <- function(fit, d, at, event = "on", w = rep(1, nrow(d))) {
  k <- cbind(match(d$time, fit$rawtime), match(d$id, fit$id))
  wide <- function(v) {
    m <- matrix(NA_real_, length(fit$rawtime), length(fit$id))
    m[k] <- v
    m
  }
  Y <- wide(d$Y)
  W <- wide(w)
  E <- wide(d[[event]])
  n <- length(fit$id)
  se <- function(x, xb) {
    xb <- xb[is.finite(xb)]
    if (length(xb) < 2) return(NA_real_)
    if (fit$vartype != "jackknife") return(stats::sd(xb))
    sqrt(stats::var(n * x - (n - 1) * xb) / length(xb))
  }
  rows <- lapply(at, function(e) {
    cells <- E %in% e & !is.na(Y)
    dim(cells) <- dim(Y)
    both <- function(eff, u) {
      m <- cells[, u, drop = FALSE]
      wt <- W[, u, drop = FALSE][m]
      c(.as_mean(eff[m], wt), .as_mean((Y[, u, drop = FALSE] - eff)[m], wt))
    }
    est <- both(fit$eff, seq_len(n))
    draws <- vapply(seq_along(fit$colnames.boot), function(b) {
      u <- as.integer(fit$colnames.boot[[b]])
      eff <- matrix(fit$eff.boot[, seq_along(u), b], nrow = nrow(Y))
      if (fit$vartype != "parametric") return(both(eff, u))
      ## the draws have no effect: add the estimate; treated units come first
      k <- seq_len(dim(fit$Y.boot.tr)[2])
      m <- cells[, u[k], drop = FALSE]
      wt <- W[, u[k], drop = FALSE][m]
      c(.as_mean((fit$eff[, u[k], drop = FALSE] + eff[, k, drop = FALSE])[m], wt),
        .as_mean((fit$Y.boot.tr[, , b] - eff[, k, drop = FALSE])[m], wt))
    }, numeric(2))
    data.frame(event.time = e, mean0 = est[2], z = abs(est[2]) / se(est[2], draws[2, ]),
               aptt = est[1] / est[2], se = se(est[1] / est[2], draws[1, ] / draws[2, ]))
  })
  do.call(rbind, rows)
}

## The table of the call, or its error.
.as_call <- function(fit, ...) {
  suppressWarnings(tryCatch(fect::estimand(fit, "aptt", "event.time", ...), error = identity))
}

.as_text <- function(out) if (inherits(out, "error")) conditionMessage(out) else "no error"

## The event time that the message gives as its example, with its average and
## its distance as printed.
.as_named <- function(out) {
  p <- "\\(event time (-?[0-9]+): average ([-+.e0-9]+), ([.0-9]+) standard errors\\)"
  x <- regmatches(.as_text(out), regexec(p, .as_text(out)))[[1]]
  list(event.time = as.numeric(x[2]), mean0 = as.numeric(x[3]), z = x[4])
}

## The call stops at the event times of `hand` with z < 5, and no others. The
## error holds the average and the distance of each. The message names them all
## and shows the one closest to zero, with its distance rounded down.
.as_expect_stop <- function(out, hand, info = NULL, what = "bootstrap") {
  expect_s3_class(out, "fect_aptt_error")
  if (!inherits(out, "fect_aptt_error")) return(invisible())
  bad <- hand[hand$z < 5, ]
  expect_equal(out$event.time, bad$event.time, info = info)
  expect_equal(out$average, bad$mean0, tolerance = 1e-10, info = info)
  expect_equal(out$distance, bad$z, tolerance = 1e-8, info = info)
  head <- sprintf("The APTT %s is unreliable at event time%s %s.\n", what,
                  if (nrow(bad) > 1) "s" else "", paste(bad$event.time, collapse = ", "))
  expect_identical(substr(.as_text(out), 1, nchar(head)), head, info = info)
  got <- .as_named(out)
  top <- bad[which.min(bad$z), ]
  expect_equal(got$event.time, top$event.time, info = info)
  expect_lt(abs(got$mean0 / top$mean0 - 1), 0.0051)
  expect_identical(got$z, sprintf("%.1f", floor(10 * top$z) / 10), info = info)
}

## A fit built by hand: one treated unit, a single treated period, outcome 7 and
## effect 2, so an untreated outcome of 5 in the estimate and `y0` in the draws.
.as_built <- function(y0, sign = 1) {
  structure(list(
    Y.dat = sign * cbind(c(1, 7), c(1, 1)), D.dat = cbind(c(0, 1), 0),
    I.dat = matrix(1, 2, 2), T.on = cbind(c(0, 1), NA), eff = sign * cbind(c(0, 2), 0),
    id = c("a", "b"), rawtime = 1:2, hasRevs = 0, vartype = "bootstrap",
    eff.boot = sign * array(vapply(y0, function(v) c(0, 7 - v, 0, 0), numeric(4)),
                            c(2, 2, length(y0))),
    colnames.boot = rep(list(1:2), length(y0))), class = "fect")
}


test_that("aptt stops below 5 standard errors and returns the table at 5", {
  for (sign in c(1, -1)) {
    ## draws 4, 5, 6 have a standard deviation of 1, so the average is 5 of them away
    tab <- .as_call(.as_built(c(4, 5, 6), sign = sign), ci.method = "normal")
    expect_s3_class(tab, "data.frame")
    expect_equal(tab$estimate, 2 / 5)
    expect_equal(tab$se, stats::sd(c(3 / 4, 2 / 5, 1 / 6)))
    ## a distance just below 5 is not printed as 5.0
    out <- .as_call(.as_built(c(3.999, 5, 6.001), sign = sign), ci.method = "normal")
    expect_match(.as_text(out), "^The APTT bootstrap is unreliable at event time 1\\.")
    expect_equal(out$average, 5 * sign)
    expect_equal(out$distance, 5 / 1.001)
    expect_equal(.as_named(out)$mean0, 5 * sign)
    expect_identical(.as_named(out)$z, "4.9")
  }
})

test_that("aptt names the event times below 5 standard errors, and no others", {
  skip_on_cran()
  ## at each level some event times are below 5 and some are not
  level <- c(bootstrap = 2.4, jackknife = 2.8, parametric = 0.4)
  for (vt in names(level)) {
    d <- .as_panel(level[[vt]])
    fit <- .as_fit(d, vt)
    hand <- .as_hand(fit, d, 1:5)
    expect_true(any(hand$z < 5) && any(hand$z >= 5), info = vt)
    out <- .as_call(fit, ci.method = "normal")
    .as_expect_stop(out, hand, vt, if (vt == "jackknife") "jackknife" else "bootstrap")
  }
})

test_that("aptt gives the ratio and its standard error when every average is far from zero", {
  skip_on_cran()
  for (vt in c("bootstrap", "jackknife", "parametric")) for (level in c(9, -9)) {
    d <- .as_panel(level)
    fit <- .as_fit(d, vt)
    hand <- .as_hand(fit, d, 1:5)
    expect_true(all(hand$z >= 5), info = vt)
    tab <- .as_call(fit, ci.method = "normal")
    expect_s3_class(tab, "data.frame")
    expect_equal(tab$event.time, 1:5)
    expect_equal(tab$estimate, hand$aptt, tolerance = 1e-10, info = vt)
    expect_equal(tab$se, hand$se, tolerance = 1e-8, info = vt)
    expect_equal(tab$ci.hi, hand$aptt + stats::qnorm(0.975) * hand$se, tolerance = 1e-8)
  }
})

test_that("a weighted fit is judged by its weighted averages", {
  skip_on_cran()
  for (vt in c("bootstrap", "jackknife")) {
    d <- .as_panel(2, seed = 6)
    fit <- .as_fit(d, vt, W = "w")
    hand <- .as_hand(fit, d, 1:5, w = d$w)
    plain <- .as_hand(fit, d, 1:5)
    expect_true(any((hand$z < 5) != (plain$z < 5)), info = vt)
    .as_expect_stop(.as_call(fit, ci.method = "normal"), hand, vt, vt)
  }
})

test_that("treated rows without an outcome do not enter the average", {
  skip_on_cran()
  for (vt in c("bootstrap", "jackknife")) {
    d <- .as_panel(2.4)
    ## no outcome at event time 2, and for two units at event time 4
    d$Y[d$on %in% 2 | (d$on %in% 4 & d$id %in% 1:2)] <- NA
    fit <- .as_fit(d, vt)
    hand <- .as_hand(fit, d, c(1, 3:5))
    expect_true(any(hand$z < 5), info = vt)
    .as_expect_stop(.as_call(fit, ci.method = "normal"), hand, vt, vt)
    ## the same with 20 added: event time 2 keeps its row, without an estimate
    d$Y <- d$Y + 20
    fit <- .as_fit(d, vt)
    hand <- .as_hand(fit, d, c(1, 3:5))
    tab <- .as_call(fit, ci.method = "normal")
    expect_s3_class(tab, "data.frame")
    expect_equal(tab$event.time, 1:5)
    expect_true(is.na(tab$estimate[2]) && is.na(tab$se[2]))
    expect_equal(tab$estimate[-2], hand$aptt, tolerance = 1e-10, info = vt)
    expect_equal(tab$se[-2], hand$se, tolerance = 1e-8, info = vt)
  }
})

test_that("the rule holds for placebo and carryover tests, and the suggested calls run", {
  skip_on_cran()
  set <- list(placebo = list(at = -2:0, event = "on", len = Inf,
                             args = list(placeboTest = TRUE, placebo.period = c(-2, 0))),
              carryover = list(at = 1:2, event = "off", len = 2,
                               args = list(carryoverTest = TRUE, carryover.period = c(1, 2))))
  for (test in names(set)) for (level in c(2, 9)) {
    a <- set[[test]]
    info <- paste(test, level)
    d <- .as_panel(level, len = a$len)
    fit <- do.call(.as_fit, c(list(d), a$args))
    hand <- .as_hand(fit, d, a$at, a$event)
    out <- .as_call(fit, test = test, ci.method = "normal")
    if (level == 9) {
      expect_true(all(hand$z >= 5), info = info)
      expect_s3_class(out, "data.frame")
      expect_equal(out$estimate, hand$aptt, tolerance = 1e-10, info = info)
      expect_equal(out$se, hand$se, tolerance = 1e-8, info = info)
      next
    }
    expect_true(any(hand$z < 5), info = info)
    .as_expect_stop(out, hand, info)
    calls <- regmatches(.as_text(out), gregexpr("estimand\\(fit,[^()]*\\)", .as_text(out)))[[1]]
    expect_length(calls, 2L)
    if (length(calls) != 2L) next
    expect_match(calls, paste0("test = \"", test, "\""), fixed = TRUE)
    att <- eval(parse(text = calls[1]))
    none <- eval(parse(text = calls[2]))
    expect_equal(att$event.time, a$at, info = info)
    expect_true(all(is.finite(att$se)), info = info)
    expect_equal(none$estimate, hand$aptt, tolerance = 1e-10, info = info)
  }
})

test_that("the stop does not depend on the kind of interval", {
  skip_on_cran()
  fit <- .as_fit(.as_panel(2.4))
  ## everything the error holds, except the call it came from
  held <- function(...) {
    out <- .as_call(fit, ...)
    expect_s3_class(out, "fect_aptt_error")
    out <- unclass(out)
    out[names(out) != "call"]
  }
  first <- held(ci.method = "normal")
  expect_match(first$message, "^The APTT bootstrap is unreliable")
  for (ci in c("basic", "percentile", "bc", "bca")) {
    expect_identical(held(ci.method = ci), first, info = ci)
  }
  expect_identical(held(), first)
  expect_identical(held(conf.level = 0.5), first)
})

test_that("vartype = \"none\" gives the point estimates where the call stops", {
  skip_on_cran()
  for (vt in c("bootstrap", "jackknife")) {
    d <- .as_panel(0.5)
    fit <- .as_fit(d, vt)
    out <- .as_call(fit, ci.method = "normal")
    expect_match(.as_text(out), "is unreliable at event times 1, 2, 3, 4, 5.", fixed = TRUE)
    expect_equal(out$event.time, 1:5)
    tab <- .as_call(fit, vartype = "none")
    expect_s3_class(tab, "data.frame")
    expect_equal(tab$estimate, .as_hand(fit, d, 1:5)$aptt, tolerance = 1e-10)
    expect_true(all(is.na(tab$se)) && all(is.na(tab$ci.lo)) && all(is.na(tab$ci.hi)))
  }
})

## Units 1 to 3 are treated in period 2, with an average effect of `size` and the
## untreated outcome `y0`, the same in the estimate and in every draw.
.as_constant <- function(y0, vartype, size = 6) {
  units <- if (vartype == "jackknife") lapply(1:4, function(b) (1:4)[-b]) else rep(list(1:4), 3)
  eff <- rbind(0, c(5, 6, 7, 0) / 6 * size)
  draw <- function(u) if (vartype == "parametric") 0 * eff else eff[, u]
  structure(list(
    Y.dat = eff + y0, D.dat = 1 * (eff > 0), I.dat = matrix(1, 2, 4),
    T.on = rbind(c(0, 0, 0, NA), c(1, 1, 1, NA)), eff = eff, id = letters[1:4], rawtime = 1:2,
    hasRevs = 0, vartype = vartype, eff.boot = vapply(units, draw, eff[, units[[1]]]),
    Y.boot.tr = if (vartype == "parametric") array(y0, c(2, 3, 3)),
    colnames.boot = units), class = "fect")
}

test_that("aptt stops when the average untreated outcome is zero up to rounding", {
  for (vt in c("bootstrap", "parametric", "jackknife")) for (y0 in c(0, 1e-14, -1e-14, 5e-11)) {
    info <- paste(vt, y0)
    out <- .as_call(.as_constant(y0, vt), ci.method = "normal")
    expect_match(.as_text(out), "is unreliable at event time 1.", fixed = TRUE, info = info)
    expect_equal(out$event.time, 1, info = info)
    expect_lt(abs(out$average), 1e-10)
    expect_identical(out$distance, 0, info = info)
    expect_lt(abs(.as_named(out)$mean0), 1e-10)
    expect_identical(.as_named(out)$z, "0.0", info = info)
  }
  ## an average that never changes and is not zero is no problem
  for (vt in c("bootstrap", "parametric", "jackknife")) {
    tab <- .as_call(.as_constant(0.01, vt), ci.method = "normal")
    expect_s3_class(tab, "data.frame")
    expect_equal(tab$estimate, 600, tolerance = 1e-8, info = vt)
    ## the average is also compared with the effect: 1e-5 is rounding next to 6e6
    out <- .as_call(.as_constant(1e-5, vt, size = 6e6), ci.method = "normal")
    expect_match(.as_text(out), "is unreliable at event time 1.", fixed = TRUE, info = vt)
    expect_s3_class(.as_call(.as_constant(0.01, vt, size = 6e6), ci.method = "normal"), "data.frame")
  }
})

test_that("a real fit whose average is zero up to rounding stops", {
  skip_on_cran()
  ## treated units are at 0 until treated, the other units never change
  d <- expand.grid(time = 1:8, id = 1:14)
  level <- c(0, c(3.1, 17.9, 24.7, 38.2, 41.3, 8.6, 12.4, 29.5, 33.8, 46.1, 5.7, 21.9, 15.2) * 1000 / 3)
  d$D <- as.integer(d$id == 1 & d$time >= 6)
  d$Y <- level[d$id] + 6 * d$D
  for (vt in c("bootstrap", "jackknife")) {
    fit <- expect_one_treated(suppressMessages(fect::fect(
      Y ~ D, data = d, index = c("id", "time"), method = "gsynth", r = 0, CV = FALSE,
      force = "two-way", se = TRUE, vartype = vt, nboots = 20, keep.sims = TRUE,
      parallel = FALSE, seed = 1)))
    expect_lt(max(abs(fit$Y.ct[6:8, 1])), 1e-10)
    out <- .as_call(fit, ci.method = "normal")
    expect_match(.as_text(out), "is unreliable at event times 1, 2, 3.", fixed = TRUE, info = vt)
    expect_equal(out$event.time, 1:3, info = vt)
    expect_identical(out$distance, rep(0, 3), info = vt)
    expect_identical(.as_named(out)$z, "0.0", info = vt)
  }
})

test_that("with many event times the printed error still shows every option", {
  ## an average of 0.5 with a standard error of 1 at each of `n` event times
  for (n in c(25, 100)) for (test in c("none", "placebo")) {
    info <- paste(n, test)
    at <- if (test == "none") seq_len(n) else (1 - n):0
    on <- if (test == "none") c(0, at) else c(at, 1)
    k <- n + 1
    fit <- structure(list(
      Y.dat = matrix(rep(c(2.5, 1), each = k), k), D.dat = cbind(1 * (on > 0), 0),
      I.dat = matrix(1, k, 2), T.on = cbind(on, NA), eff = matrix(rep(c(2, 0), each = k), k),
      id = c("a", "b"), rawtime = seq_len(k), hasRevs = 0, vartype = "bootstrap",
      eff.boot = array(rep(c(3, 0, 2, 0, 1, 0), each = k), c(k, 2, 3)),
      colnames.boot = rep(list(1:2), 3), placeboTest = test == "placebo",
      placebo.period = c(1 - n, 0)), class = "fect")
    err <- try(fect::estimand(fit, "aptt", "event.time", ci.method = "normal", test = test),
               silent = TRUE)
    expect_s3_class(err, "try-error")
    cond <- attr(err, "condition")
    msg <- conditionMessage(cond)
    ## the error holds every event time; the first line names at most 20
    expect_equal(cond$event.time, at, info = info)
    expect_equal(cond$average, rep(0.5, n), info = info)
    expect_equal(cond$distance, rep(0.5, n), info = info)
    expect_identical(sub("\n.*", "", msg),
                     sprintf("The APTT bootstrap is unreliable at event times %s and %d more.",
                             paste(at[1:20], collapse = ", "), n - 20))
    expect_true(.as_named(cond)$event.time %in% at)
    ## R prints 1000 characters of an uncaught error; line breaks do not matter here
    expect_lt(nchar(msg), 1000)
    shown <- gsub("[[:space:]]+", " ", substr(as.character(err), 1, 1000))
    with <- if (test == "none") "" else ", test = \"placebo\""
    options <- c(
      sprintf("which has no denominator: estimand(fit, \"att\", \"event.time\"%s)", with),
      sprintf("point estimates alone: estimand(fit, \"aptt\", \"event.time\"%s, vartype = \"none\")", with))
    for (o in options) expect_match(shown, o, fixed = TRUE, info = info)
    ## one treated unit: nothing is left to compare after dropping it
    expect_match(shown, "No treatment dates were found whose units could be dropped to solve this.",
                 fixed = TRUE)
    expect_null(cond$units)
  }
})

test_that("an event time in fewer than two draws has no interval and does not stop the call", {
  ## unit 1 alone reaches event time 2, where its untreated outcome is 0.01
  build <- function(units) {
    eff <- cbind(c(0, 2, 7.99), c(0, 0, 2))
    on <- cbind(0:2, -1:1)
    draws <- vapply(1:3, function(b) {
      e <- eff[, units[[b]]]
      e + c(-0.1, 0, 0.1)[b] * (on[, units[[b]]] >= 1)
    }, eff)
    structure(list(
      Y.dat = cbind(c(1, 7, 8), c(1, 1, 9)), D.dat = 1 * (on >= 1), I.dat = matrix(1, 3, 2),
      T.on = on, eff = eff, id = c("a", "b"), rawtime = 1:3, hasRevs = 0,
      vartype = "bootstrap", eff.boot = draws, colnames.boot = units), class = "fect")
  }
  for (units in list(list(c(2, 2), c(2, 2), c(2, 2)), list(c(2, 2), c(1, 2), c(2, 2)))) {
    for (ci in c("normal", "bca")) {
      tab <- .as_call(build(units), ci.method = ci)
      expect_s3_class(tab, "data.frame")
      expect_equal(tab$estimate, c(2 / 6, 7.99 / 0.01), tolerance = 1e-8)
      expect_identical(is.na(tab$se), c(FALSE, TRUE))
      expect_identical(is.na(tab$ci.lo), c(FALSE, TRUE))
    }
  }
  ## with unit 1 in two draws the average can be judged, and the call stops
  out <- .as_call(build(list(c(1, 2), c(1, 2), c(2, 2))), ci.method = "normal")
  expect_match(.as_text(out), "^The APTT bootstrap is unreliable at event time 2\\.")
  expect_equal(out$event.time, 2)
  expect_equal(out$average, 0.01)
  expect_equal(out$distance, 0.01 / stats::sd(c(0.11, 0.01)))
})

test_that("an event time without an estimate does not stop the call", {
  fit <- .as_built(c(4.9, 5, 5.1))
  fit$eff[2, 1] <- NA
  fit$eff.boot[2, 1, ] <- NA
  tab <- .as_call(fit, ci.method = "normal")
  expect_s3_class(tab, "data.frame")
  expect_true(all(is.na(tab$estimate)) && all(is.na(tab$se)))
})

test_that("an event time that one treated unit reaches is judged by the draws with that unit", {
  skip_on_cran()
  for (vt in c("bootstrap", "jackknife")) {
    d <- .as_panel(6, start = c(6, 8, 8), seed = 2)
    ## the untreated outcome of unit 1, alone at event times 4 and 5, is near zero
    d$Y[d$id == 1] <- d$Y[d$id == 1] - mean(d$Y[d$id == 1 & d$D == 0]) + 0.02
    fit <- .as_fit(d, vt)
    expect_lt(sum(vapply(fit$colnames.boot, function(u) 1 %in% u, NA)), length(fit$colnames.boot))
    hand <- .as_hand(fit, d, 1:5)
    expect_true(any(hand$z[4:5] < 5), info = vt)
    .as_expect_stop(.as_call(fit, ci.method = "normal"), hand, vt, vt)
  }
})

test_that("the other estimands do not stop where aptt does", {
  skip_on_cran()
  d <- .as_panel(0)
  ## positive outcomes that differ much between units: one in ten is large
  d$Y <- exp(d$Y - 2 * d$D) + ifelse(d$id %% 10 == 1, 40, 0) + 2 * d$D
  fit <- .as_fit(d, force = "unit")
  expect_match(.as_text(.as_call(fit)), "^The APTT bootstrap is unreliable")
  for (type in c("att", "att.cumu", "log.att")) {
    tab <- suppressWarnings(fect::estimand(fit, type, "event.time"))
    expect_true(all(is.finite(tab$se[tab$event.time %in% 1:5])), info = type)
  }
})
