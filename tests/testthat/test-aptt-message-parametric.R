## ---------------------------------------------------------------
## 1. When estimand(fit, "aptt", "event.time") stops, its message names the
##    treatment dates behind the unreliable event times, and proposes dropping
##    the units first treated at some dates only if that is enough.
## 2. Parametric standard errors of the APTT and of the log ATT when the effect
##    is large relative to the untreated outcome.
## The expected answers are computed here from the effects and the draws.
## ---------------------------------------------------------------

## A panel in calendar years. Units with start year start[k] have an average
## untreated outcome near level[k]. The never-treated units are near 10.
.am_panel <- function(start, n, level, never = 20, years = 1991:2004, len = Inf, seed = 3) {
  set.seed(seed)
  g <- c(rep(start, n), rep(Inf, never))
  l <- c(rep(level, n), rep(10, never))
  d <- expand.grid(time = years, id = seq_along(g))
  d$D <- as.integer(d$time >= g[d$id] & d$time < g[d$id] + len)
  d$Y <- l[d$id] + rnorm(length(g), sd = 0.3)[d$id] +
    rnorm(length(years), sd = 0.3)[match(d$time, years)] + 2 * d$D + rnorm(nrow(d), sd = 0.5)
  d$w <- runif(length(g), 0.5, 2)[d$id]
  d
}

.am_fit <- function(d, vartype = "bootstrap", nboots = 60, seed = 1, ...) {
  suppressWarnings(suppressMessages(fect::fect(
    Y ~ D, data = d, index = c("id", "time"), r = 0, CV = FALSE,
    method = if (vartype == "parametric") "gsynth" else "fe", se = TRUE, vartype = vartype,
    nboots = nboots, keep.sims = TRUE, parallel = FALSE, seed = seed, ...)))
}

.am_call <- function(fit, type = "aptt", ...) {
  suppressWarnings(suppressMessages(fect::estimand(fit, type, "event.time", ...)))
}

.am_error <- function(fit, ...) {
  tryCatch({
    .am_call(fit, ...)
    simpleError("no stop")
  }, error = identity)
}

.am_message <- function(fit, ...) conditionMessage(.am_error(fit, ...))

.am_first <- function(fit) {
  fit$rawtime[apply(fit$D.dat, 2, function(x) match(1, x))]
}

## The cells behind the APTT and their event times.
.am_cells <- function(fit, test = "none", direction = "on") {
  E <- unname(as.matrix(if (test == "carryover" || direction == "off") fit$T.off else fit$T.on))
  span <- switch(test, none = c(-Inf, Inf), placebo = fit$placebo.period, carryover = fit$carryover.period)
  use <- fit$I.dat == 1 & !is.na(E) & E >= span[1] & E <= span[2]
  if (test == "none") use <- use & fit$D.dat == 1
  list(E = E, use = unname(use))
}

## Distance of the average untreated outcome from zero, in standard errors, at
## each event time, without the units first treated in the years `drop`.
.am_z <- function(fit, drop = NULL, ...) {
  Y <- unname(as.matrix(fit$Y.dat))
  E <- .am_cells(fit, ...)$E
  cells <- .am_cells(fit, ...)$use
  cells[, .am_first(fit) %in% drop] <- FALSE
  treated <- which(colSums(fit$D.dat) > 0)
  W <- if (is.null(fit[["W.agg"]])) 1 + 0 * E else unname(as.matrix(fit[["W.agg"]]))
  at <- sort(unique(E[cells]))
  average <- function(eff, u, y = Y[, u, drop = FALSE]) vapply(at, function(e) {
    m <- cells[, u, drop = FALSE] & E[, u, drop = FALSE] %in% e
    stats::weighted.mean((y - eff)[m], W[, u, drop = FALSE][m])
  }, 0)
  est <- average(unname(as.matrix(fit$eff)), seq_len(ncol(Y)))
  B <- length(fit$colnames.boot)
  draws <- vapply(seq_len(B), function(b) {
    u <- as.integer(fit$colnames.boot[[b]])
    y <- Y[, u, drop = FALSE]
    # parametric fits: the simulated outcomes of the treated units, which come first
    if (!is.null(fit$Y.boot.tr)) y[, seq_along(treated)] <- fit$Y.boot.tr[, , b]
    average(matrix(fit$eff.boot[, seq_along(u), b], nrow(Y)), u, y)
  }, est)
  draws <- matrix(draws, length(at))
  z <- vapply(seq_along(at), function(k) {
    x <- draws[k, is.finite(draws[k, ])]
    s <- if (fit$vartype == "jackknife") {
      sqrt(stats::var(B * est[k] - (B - 1) * x) / length(x))
    } else {
      stats::sd(x)
    }
    abs(est[k]) / s
  }, 0)
  stats::setNames(z, at)
}

## The smallest sets of years whose units have to go before every event time
## that is left is at 5 or more. An empty list: no choice of years is enough.
.am_sets <- function(fit, ...) {
  years <- sort(unique(stats::na.omit(.am_first(fit))))
  for (k in seq_len(length(years) - 1)) {
    sets <- utils::combn(years, k, simplify = FALSE)
    ok <- vapply(sets, function(s) all(.am_z(fit, s, ...) >= 5), NA)
    if (any(ok)) return(sets[ok])
  }
  list()
}

## The set to propose among several smallest ones: of those that leave every
## distance at 6 or more, the one that keeps the most units; if there is none,
## the one with the largest smallest distance.
.am_pick <- function(fit, sets, ...) {
  room <- vapply(sets, function(s) min(.am_z(fit, s, ...)), 0)
  kept <- vapply(sets, function(s) sum(!.am_first(fit) %in% c(NA, s)), 0)
  if (any(room >= 6)) sets[room >= 6 & kept == max(kept[room >= 6])] else sets[room == max(room)]
}

.am_numbers <- function(x) as.numeric(unlist(regmatches(x, gregexpr("-?[0-9]+([.][0-9]+)?", x))))

## The line of the message that holds `pattern`, without spaces around it.
.am_line <- function(msg, pattern) {
  trimws(grep(pattern, strsplit(msg, "\n")[[1]], value = TRUE, fixed = TRUE))
}

## What every message holds: the unreliable event times, the two options that
## always work, and fewer than 1,000 characters.
.am_expect_message <- function(fit, msg, ...) {
  z <- .am_z(fit, ...)
  bad <- as.numeric(names(z)[z < 5])
  expect_gt(length(bad), 0)
  first <- strsplit(msg, "\n")[[1]][1]
  if (length(bad) <= 20) expect_equal(.am_numbers(first), bad)
  expect_match(msg, "\"att\"|est[.]att[.]off")
  expect_match(msg, "vartype = \"none\"", fixed = TRUE)
  expect_lt(nchar(msg), 1000)
}

## The message proposes one of the smallest sets of years, with the right number
## of units. Its line of code, run as printed, leaves out those units and no
## other, and a new fit without them has a table for the event times it names.
.am_expect_drop <- function(d, size, vartype = "bootstrap", call = list(), ...) {
  fit <- .am_fit(d, vartype, ...)
  sets <- do.call(.am_sets, c(list(fit), call))
  expect_equal(unique(lengths(sets)), size)
  err <- do.call(.am_error, c(list(fit), call))
  msg <- conditionMessage(err)
  do.call(.am_expect_message, c(list(fit, msg), call))
  cause <- .am_line(msg, "The cause is")
  expect_length(cause, 1)
  if (length(cause) != 1) return(invisible())
  said <- .am_numbers(cause)
  years <- said[said %in% fit$rawtime]
  best <- do.call(.am_pick, c(list(fit, sets), call))
  expect_true(list(years) %in% lapply(best, as.numeric))
  expect_match(cause, if (size == 1) "first treated in period [0-9]" else "first treated in periods [0-9]")
  units <- fit$id[.am_first(fit) %in% years]
  expect_equal(said[1], length(units))
  expect_equal(as.numeric(err[["first.treated"]]), years)
  expect_setequal(as.character(err[["units"]]), as.character(units))
  .am_expect_code(d, msg, units)
  left <- d[!d$id %in% units, ]
  after <- .am_numbers(.am_line(msg, "treated units left"))
  expect_equal(after[1], length(unique(left$id[left$D == 1])))
  again <- .am_fit(left, vartype, ...)
  tab <- tryCatch(do.call(.am_call, c(list(again), call)), error = conditionMessage)
  expect_s3_class(tab, "data.frame")
  # a list of more than ten event times ends in "and N more"
  k <- if (length(after) > 11) 10 else length(after) - 1
  if (is.data.frame(tab)) expect_equal(head(tab$event.time, if (k == 10) 10 else Inf), after[1 + seq_len(k)])
}

.am_expect_code <- function(data, msg, units, id = "id") {
  code <- .am_line(msg, "data[!data")
  kept <- tryCatch(eval(parse(text = code)), error = conditionMessage)
  expect_equal(kept, data[!data[[id]] %in% units, ])
}

.am_none <- "No treatment dates were found whose units could be dropped to solve this."

.am_expect_no_drop <- function(fit) {
  err <- .am_error(fit)
  msg <- conditionMessage(err)
  expect_null(err[["units"]])
  .am_expect_message(fit, msg)
  expect_match(gsub("[[:space:]]+", " ", msg), .am_none, fixed = TRUE)
  expect_no_match(msg, "The cause is", fixed = TRUE)
}

## The proposed set of years is enough, and no year of it can stay. Returns it.
.am_expect_works <- function(d, fit) {
  err <- .am_error(fit)
  msg <- conditionMessage(err)
  .am_expect_message(fit, msg)
  expect_no_match(gsub("[[:space:]]+", " ", msg), .am_none, fixed = TRUE)
  years <- as.numeric(err[["first.treated"]])
  expect_gt(length(years), 0)
  if (!length(years)) return(years)
  expect_true(all(.am_z(fit, years) >= 5))
  for (y in years) expect_true(any(.am_z(fit, setdiff(years, y)) < 5), info = y)
  units <- fit$id[.am_first(fit) %in% years]
  expect_setequal(err[["units"]], units)
  expect_s3_class(.am_call(.am_fit(d[!d$id %in% units, ], nboots = 40)), "data.frame")
  years
}

test_that("one treatment date behind the stop: the message proposes dropping its units", {
  .am_expect_drop(.am_panel(c(1996, 2000), c(6, 10), c(0, 10)), 1)
})

test_that("two treatment dates behind the stop: the message proposes both and no other", {
  .am_expect_drop(.am_panel(c(1995, 1998, 2001), c(6, 6, 8), c(0, 0, 10), seed = 4), 2)
})

test_that("every treatment date is near zero: the message says that no dates were found", {
  .am_expect_no_drop(.am_fit(.am_panel(c(1996, 2000), c(6, 6), c(0, 0), seed = 6)))
})

test_that("only one treatment date: dropping it would leave no treated unit", {
  .am_expect_no_drop(.am_fit(.am_panel(1997, 8, 0, seed = 8)))
})

test_that("units near zero at every date, next to units far below it: dates do not separate them", {
  d <- .am_panel(c(1996, 2000), c(8, 8), c(10, 10), seed = 7)
  low <- d$id %in% c(1:6, 9:14)
  d$Y[low] <- d$Y[low] - 13
  .am_expect_no_drop(.am_fit(d))
})

test_that("jackknife, weights and text ids: the same proposal", {
  d <- .am_panel(c(1996, 2000), c(6, 10), c(0, 10))
  .am_expect_drop(d, 1, vartype = "jackknife")
  .am_expect_drop(d, 1, W = "w")
  d$id <- sprintf("county %03d", 7 * d$id + 100)
  .am_expect_drop(d, 1)
})

test_that("parametric draws: the same proposal", {
  .am_expect_drop(.am_panel(c(1997, 2000), c(6, 10), c(0, 10)), 1, vartype = "parametric")
})

test_that("placebo periods: the proposal rests on the placebo cells", {
  .am_expect_drop(.am_panel(c(1997, 2001), c(10, 6), c(0, 10)), 1, call = list(test = "placebo"),
                  placeboTest = TRUE, placebo.period = c(-1, 0))
})

test_that("treatment that switches off: units are named by their first treated year", {
  d <- .am_panel(c(1994, 1997), c(10, 6), c(0, 10), len = 5)
  .am_expect_drop(d, 1)
  .am_expect_drop(d, 1, call = list(direction = "off"))
  .am_expect_drop(d, 1, call = list(test = "carryover"), carryoverTest = TRUE,
                  carryover.period = c(1, 2))
})

test_that("many treatment dates: the message is complete below 1,000 characters", {
  span <- 1991:2035
  none <- .am_panel(1996:2030, rep(2, 35), rep(0, 35), never = 15, years = span, seed = 10)
  .am_expect_no_drop(.am_fit(none, nboots = 30))
  one <- .am_panel(1996:2030, rep(2, 35), c(0, rep(10, 34)), never = 15, years = span, seed = 11)
  .am_expect_drop(one, 1, nboots = 30)
})

test_that("many treatment dates, most of them near zero: the proposed set is enough", {
  level <- replace(rep(0, 16), c(3, 9, 15), 10)
  d <- .am_panel(1996:2011, rep(3, 16), level, years = 1991:2016, seed = 21)
  fit <- .am_fit(d, nboots = 40)
  ## a set exists: all the years near zero
  expect_true(all(.am_z(fit, (1996:2011)[level == 0]) >= 5))
  .am_expect_works(d, fit)
})

test_that("30 treatment dates, the first four far below zero: exactly these four are proposed", {
  d <- .am_panel(1996:2025, rep(4, 30), rep(c(-20, 20), c(4, 26)), years = 1991:2030, seed = 30)
  fit <- .am_fit(d, nboots = 40)
  expect_equal(.am_expect_works(d, fit), 1996:1999)
  expect_length(.am_error(fit)[["units"]], 16)
})

test_that("23 treatment dates, 15 of them near zero in no order: a set is proposed and works", {
  low <- c(1:5, 7, 8, 12, 15:20, 23)
  set.seed(8017)
  n <- sample(2:4, 1)
  g <- c(rep(1995 + 1:23, each = n), rep(Inf, 20))
  d <- expand.grid(time = 1991:2023, id = seq_along(g))
  d$D <- as.integer(d$time >= g[d$id])
  level <- c(rep(ifelse(1:23 %in% low, 0, 10), each = n), rep(10, 20))
  d$Y <- level[d$id] + rnorm(length(g), sd = 0.3)[d$id] + rnorm(33, sd = 0.3)[d$time - 1990] +
    2 * d$D + rnorm(nrow(d))
  d$Y <- d$Y + rnorm(length(g), sd = sample(c(0.5, 1, 3), 1))[d$id]
  set.seed(1)
  fit <- .am_fit(d, nboots = 40, seed = NULL)
  ## dropping seven of the years is enough
  expect_lte(length(.am_expect_works(d, fit)), 7)
})

## Units first treated in 1996 are above zero and those of 2000 below it, so
## dropping either year is enough.
.am_two_ways <- function(level, spread, seed) {
  n <- c(10, 6)
  d <- .am_panel(c(1996, 2000), n, level, seed = seed)
  set.seed(seed)
  u <- c(rnorm(n[1], sd = spread[1]), rnorm(n[2], sd = spread[2]), rep(0, 20))
  d$Y <- d$Y + u[d$id]
  d
}

test_that("two years would do: the message takes the one that keeps more units if there is room", {
  d <- .am_two_ways(c(8, -13), c(2.5, 0.5), seed = 3)
  fit <- .am_fit(d)
  room <- c(min(.am_z(fit, 1996)), min(.am_z(fit, 2000)))
  ## dropping 1996 leaves the larger distance, dropping 2000 leaves more units
  expect_true(all(room >= 6) && room[1] > room[2])
  expect_equal(as.numeric(.am_error(fit)[["first.treated"]]), 2000)
  .am_expect_drop(d, 1)
})

test_that("two years would do, with little room: the message takes the larger distance", {
  d <- .am_two_ways(c(4.9, -3.6), c(3, 1.6), seed = 5)
  fit <- .am_fit(d)
  room <- c(min(.am_z(fit, 1996)), min(.am_z(fit, 2000)))
  expect_true(all(room >= 5 & room < 6) && room[1] > room[2])
  expect_equal(as.numeric(.am_error(fit)[["first.treated"]]), 1996)
})

test_that("many units to drop: they are in the error itself", {
  d <- .am_panel(c(1996, 2000), c(150, 200), c(0, 10), never = 60)
  fit <- .am_fit(d, nboots = 30)
  msg <- .am_message(fit)
  .am_expect_message(fit, msg)
  expect_equal(sort(as.numeric(.am_error(fit)[["units"]])), 1:150)
  ## the message shows how to get them; the reader puts in the call
  call <- "fect::estimand(fit, \"aptt\", \"event.time\")"
  get <- sub("<this call>", call, .am_line(msg, "units <-"), fixed = TRUE)
  units <- NULL
  suppressWarnings(eval(parse(text = get)))
  data <- d
  kept <- eval(parse(text = sub(", with units from", "", .am_line(msg, "data[!data"), fixed = TRUE)))
  expect_equal(kept, d[d$id > 150, ])
})

test_that("the line of code runs for any id and any column name", {
  d <- .am_panel(c(1996, 2000), c(6, 10), c(0, 10))
  check <- function(d, id = "id") {
    names(d)[names(d) == "id"] <- id
    fit <- suppressWarnings(suppressMessages(fect::fect(
      Y ~ D, data = d, index = c(id, "time"), method = "fe", CV = FALSE, se = TRUE,
      nboots = 40, keep.sims = TRUE, parallel = FALSE, seed = 1)))
    .am_expect_code(d, .am_message(fit), unique(d[[id]])[1:6], id)
  }
  check(d, "county name")
  check(d, "if")
  check(transform(d, id = paste0("St. \"", id, "\" \\")))
  check(transform(d, id = id + 1 / 3))
})

## Untreated outcome m = 20 with independent errors of standard deviation 1; n1
## units treated after T0 periods; N0 never treated. With effect share * m, the
## variance has a part from the treated outcomes (a) and one from the untreated
## prediction (b). Relative to the standard error of the ATT:
##   APTT:    sqrt((a + (1 + share)^2 * b) / (a + b)) / m
##   log ATT: sqrt((a / (1 + share)^2 + b) / (a + b)) / m
.am_parametric <- function(share, n1 = 8, N0 = 8, T0 = 5, T1 = 4) {
  set.seed(12)
  d <- expand.grid(time = seq_len(T0 + T1), id = seq_len(n1 + N0))
  d$D <- as.integer(d$id <= n1 & d$time > T0)
  d$Y <- 20 * (1 + share * d$D) + rnorm(nrow(d))
  fit <- .am_fit(d, "parametric", nboots = 300)
  a <- 1 / n1
  b <- 1 / (n1 * T0) + 1 / N0 + 1 / (N0 * T0)
  att <- fit$est.att[as.character(seq_len(T1)), "S.E."]
  list(aptt = .am_call(fit)$se / (att * sqrt((a + (1 + share)^2 * b) / (a + b)) / 20),
       log.att = .am_call(fit, "log.att")$se / (att * sqrt((a / (1 + share)^2 + b) / (a + b)) / 20))
}

test_that("parametric standard errors of the APTT hold for large effects", {
  expect_equal(mean(.am_parametric(0)$aptt), 1, tolerance = 0.15)
  expect_equal(mean(.am_parametric(0.3)$aptt), 1, tolerance = 0.15)
  expect_equal(mean(.am_parametric(0.9)$aptt), 1, tolerance = 0.15)
})

test_that("parametric standard errors of the log ATT hold for large effects", {
  expect_equal(mean(.am_parametric(0)$log.att), 1, tolerance = 0.15)
  expect_equal(mean(.am_parametric(0.3)$log.att), 1, tolerance = 0.15)
  expect_equal(mean(.am_parametric(0.9)$log.att), 1, tolerance = 0.15)
})
