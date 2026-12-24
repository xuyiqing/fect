## Effects that rest on one untreated unit have an estimate but no standard error,
## interval or p-value.
##
## A period effect rests on one untreated unit when only one unit has an untreated outcome
## in that period (only one never-treated unit, when never-treated units are the
## comparison group; only one untreated unit of the region, with region-by-period effects).
## With a cluster bootstrap, "unit" means "cluster". The error of that unit cannot be told
## from the period effect, so nothing in the data measures the uncertainty of the effect.
##
## Expected values are worked out here: effects by lm() on the untreated cells, refits by
## an explicit loop over the units of each replicate, and the cells that rest on one unit
## by counting the untreated outcomes.

.lc_nt <- "nevertreated"

## -- data -----------------------------------------------------------------------

## Event times of one unit: `on` counts from the start of a spell (1 is its first
## period), `off` from its end (1 is the first period after it).
.lc_times <- function(D) {
  on <- off <- rep(NA_real_, length(D))
  runs <- rle(D)
  end <- cumsum(runs$lengths)
  for (j in seq_along(end)) {
    p <- seq(end[j] - runs$lengths[j] + 1, end[j])
    up <- seq_along(p)
    down <- 1 - rev(up)
    if (j > 1) if (runs$values[j] == 1) on[p] <- up else off[p] <- up
    if (j < length(end)) if (runs$values[j] == 1) off[p] <- down else on[p] <- down
  }
  cbind(on, off)
}

## `spells` holds the treated periods of the first units; the others are never treated.
.lc_panel <- function(spells, N, TT, seed = 1) {
  set.seed(seed)
  spells <- c(spells, rep(list(integer(0)), N - length(spells)))
  d <- data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N))
  d$D <- as.integer(unlist(lapply(spells, function(s) seq_len(TT) %in% s)))
  d[c("on", "off")] <- do.call(rbind, lapply(split(d$D, d$id), .lc_times))
  d$g <- 1 + d$id %% 2
  d$w <- stats::runif(N, 0.5, 2)[d$id]
  d$Y <- 20 + stats::rnorm(N)[d$id] + stats::rnorm(TT)[d$time] + 2 * d$D +
    stats::rnorm(nrow(d), sd = 0.3)
  d
}
.lc_ever <- function(d) d$id %in% d$id[d$D == 1]

## In `periods`, only the units `keep` have an untreated (never-treated) outcome.
.lc_lone <- function(d, periods, keep, never = FALSE) {
  control <- if (never) !.lc_ever(d) else d$D == 0
  d$Y[d$time %in% periods & control & !d$id %in% keep] <- NA
  d
}

## Eight treated units, four from period 6 on and four from period 8 on.
.lc_stay <- .lc_panel(c(rep(list(6:10), 4), rep(list(8:10), 4)), N = 16, TT = 10)
## The same with treatment that ends.
.lc_leave <- .lc_panel(c(rep(list(5:6), 4), rep(list(7:8), 4)), N = 16, TT = 10)

## -- fits -----------------------------------------------------------------------

.lc_said <- function(expr) {
  said <- warned <- character(0)
  value <- withCallingHandlers(expr,
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, said = said, warned = warned)
}
.lc_fit <- function(d, ..., method = "fe", index = c("id", "time"), tol = 1e-9) {
  r <- .lc_said(fect(Y ~ D, data = d, index = index, method = method, CV = FALSE, tol = tol,
                     max.iteration = 20000, min.T0 = 1, parallel = FALSE, ...))
  attr(r$value, "said") <- r$said
  attr(r$value, "warned") <- r$warned
  r$value
}
.lc_jack <- function(d, ...) .lc_fit(d, se = TRUE, vartype = "jackknife", keep.sims = TRUE, ...)
.lc_boot <- function(d, ..., nboots = 15) {
  .lc_fit(d, se = TRUE, vartype = "bootstrap", nboots = nboots, seed = 1, keep.sims = TRUE, ...)
}

## The messages about effects that rest on one unit.
.lc_notes <- function(f) grep("[Oo]nly one (untreated|never-treated)", attr(f, "said"), value = TRUE)

## -- expected values ------------------------------------------------------------

## Cell effects by regression; NA where a cell's period or unit effect has no data.
## `held` marks held-out cells, `by` names the column of the period effects.
.lc_ols <- function(d, never = FALSE, held = rep(FALSE, nrow(d)), by = "time") {
  seen <- !is.na(d$Y)
  use <- seen & !held & if (never) !.lc_ever(d) else d$D == 0
  z <- data.frame(y = d$Y, u = factor(d$id), p = factor(d[[by]]))
  used <- droplevels(z[use, ])
  one <- nlevels(used$u) == 1
  r <- stats::lm(if (one) y ~ p else y ~ p + u, data = used)
  if (one) r$xlevels$u <- levels(used$u)
  e <- rep(NA_real_, nrow(d))
  if (!never) {
    k <- which(seen & z$p %in% r$xlevels$p & z$u %in% r$xlevels$u)
    e[k] <- d$Y[k] - suppressWarnings(stats::predict(r, droplevels(z[k, ])))
    return(e)
  }
  k <- which(seen & z$p %in% r$xlevels$p)
  gap <- rep(NA_real_, nrow(d))
  gap[k] <- d$Y[k] - suppressWarnings(stats::predict(r, data.frame(p = z$p[k], u = r$xlevels$u[1])))
  first <- tapply(ifelse(d$D == 1, d$time, Inf), d$id, min)[as.character(d$id)]
  own <- tapply(ifelse(d$time < first & !held, gap, NA), d$id, mean, na.rm = TRUE)
  e <- as.numeric(gap - own[as.character(d$id)])
  ifelse(is.finite(e), e, NA)
}

## Cells whose period effect rests on one untreated unit (or one cluster).
.lc_rests_on_one <- function(d, never = FALSE, held = rep(FALSE, nrow(d)), by = "time", cl = "id") {
  use <- !is.na(d$Y) & !held & if (never) !.lc_ever(d) else d$D == 0
  n <- tapply(d[[cl]][use], d[[by]][use], function(u) length(unique(u)))
  d[[by]] %in% names(n)[n == 1]
}

## Effects in the data and in the units of each replicate, where a unit drawn twice counts
## as two units.
.lc_expect <- function(d, f = NULL, ..., never = FALSE, held = rep(FALSE, nrow(d)), by = "time",
                       cl = "id") {
  units <- if (is.null(f)) list() else lapply(f$colnames.boot, function(u) f$id[u])
  list(d = d, jack = is.null(f) || identical(f$vartype, "jackknife"),
       full = .lc_ols(d, never, held, by), lone = .lc_rests_on_one(d, never, held, by, cl),
       reps = lapply(units, function(u) {
         rows <- unlist(lapply(u, function(i) which(d$id == i)))
         z <- d[rows, ]
         z$id <- rep(seq_along(u), each = sum(d$id == u[1]))
         list(rows = rows, copy = z$id, e = .lc_ols(z, never, held[rows], by))
       }))
}

## The average over the cells `rows`: its estimate, one value per replicate, and whether it
## includes a cell that rests on one unit.
.lc_mean <- function(x, rows, w = rep(1, nrow(x$d))) {
  rows <- rows & !is.na(x$d$Y)
  avg <- function(e, w) if (length(e)) sum(e * w) / sum(w) else NA_real_
  list(est = avg(x$full[rows], w[rows]), lone = any(x$lone[rows]),
       reps = vapply(x$reps, function(r) {
         k <- rows[r$rows]
         avg(r$e[k], w[r$rows][k])
       }, 0))
}
## The average over units of each unit's mean effect.
.lc_unit_mean <- function(x) {
  rows <- x$d$D == 1 & !is.na(x$d$Y)
  list(est = mean(tapply(x$full[rows], x$d$id[rows], mean)), lone = any(x$lone[rows]),
       reps = vapply(x$reps, function(r) {
         k <- rows[r$rows]
         mean(tapply(r$e[k], r$copy[k], mean))
       }, 0))
}

.lc_se <- function(m, jack = TRUE) {
  if (m$lone) return(NA_real_)
  r <- m$reps[!is.na(m$reps)]
  if (!jack) return(stats::sd(r))
  N <- length(m$reps)
  sqrt(stats::var(N * m$est - (N - 1) * r) / length(r))
}

## -- comparisons ----------------------------------------------------------------

## A table with one row per element of `means`: the estimates, the standard errors, and
## nothing but the estimate (and the count) where an average rests on one unit.
.lc_table <- function(got, means, jack = TRUE, info = NULL, tol = 1e-5) {
  got <- as.matrix(got)
  lone <- vapply(means, `[[`, NA, "lone")
  expect_identical(nrow(got), length(means), info = info)
  expect_equal(unname(got[, 1]), vapply(means, `[[`, 0, "est"), tolerance = tol, info = info,
               ignore_attr = TRUE)
  expect_equal(unname(got[, "S.E."]), vapply(means, .lc_se, 0, jack), tolerance = tol, info = info,
               ignore_attr = TRUE)
  .lc_blank(got[, !colnames(got) %in% c("count", "count.on", "count.off"), drop = FALSE][, -1, drop = FALSE],
            lone, info)
}
## All of the row where `lone`, nothing of it elsewhere.
.lc_blank <- function(m, lone, info = NULL) {
  expect_identical(unname(is.na(as.matrix(m))), matrix(lone, length(lone), NCOL(m)), info = info)
}

.lc_by <- function(x, column, values, rows = .lc_ever(x$d), w = rep(1, nrow(x$d))) {
  lapply(values, function(s) .lc_mean(x, rows & x$d[[column]] %in% s, w))
}

## Every table of a fit without a test.
.lc_all <- function(f, x, info = NULL, tol = 1e-5) {
  d <- x$d
  .lc_table(f$est.avg, list(.lc_mean(x, d$D == 1)), x$jack, info, tol)
  .lc_table(cbind(est = f$att.avg.unit, f$est.avg.unit[, c("S.E.", "CI.lower", "CI.upper", "p.value"), drop = FALSE]),
            list(.lc_unit_mean(x)), x$jack, info, tol)
  on <- .lc_by(x, "on", f$time)
  .lc_table(f$est.att, on, x$jack, info, tol)
  .lc_table(f$est.att90, on, x$jack, info, tol)
  lone <- vapply(on, `[[`, NA, "lone")
  .lc_blank(f$att.bound, lone, info)
  expect_identical(unname(is.na(f$att.vcov)), outer(lone, lone, `|`), info = info)
  expect_equal(unname(sqrt(diag(as.matrix(f$att.vcov)))), vapply(on, .lc_se, 0, x$jack), tolerance = tol, info = info)
  if (length(f$time.off)) {
    off <- .lc_by(x, "off", f$time.off)
    .lc_table(f$est.att.off, off, x$jack, info, tol)
    .lc_blank(f$att.off.bound, vapply(off, `[[`, NA, "lone"), info)
  }
  k <- f$rawtime %in% d$time[d$D == 1 & !is.na(d$Y)]
  .lc_table(f$est.eff.calendar[k, , drop = FALSE], .lc_by(x, "time", f$rawtime[k], d$D == 1), x$jack, info, tol)
  invisible(lone)
}

## The F test that the effects at the pre-treatment event times `s` are zero, for `n` treated
## units. The first event time is left out, because the pre-treatment effects of a unit add
## up to zero.
.lc_f <- function(x, s, n) {
  m <- .lc_by(x, "on", s[-1])
  b <- vapply(m, `[[`, 0, "est")
  r <- vapply(m, `[[`, numeric(length(x$reps)), "reps")
  J <- nrow(r)
  V <- if (x$jack) stats::cov(r) * (J - 1)^2 / J else stats::cov(r)
  q <- length(b)
  stat <- drop(b %*% solve(V, b)) * (n - q) / ((n - 1) * q)
  c(stat, stats::pf(stat, q, n - q, lower.tail = FALSE))
}

## -- averages -------------------------------------------------------------------

test_that("jackknife and bootstrap: no standard error for effects that rest on one untreated unit", {
  d <- .lc_lone(.lc_stay, 9, keep = 16)
  for (m in list(list(method = "fe"), list(method = "cfe", r = 0))) {
    for (fit in list(.lc_jack, .lc_boot)) {
      f <- do.call(fit, c(list(d), m))
      info <- paste(m$method, f$vartype)
      lone <- .lc_all(f, .lc_expect(d, f), info)
      ## period 9 is event time 4 of the early starters and 2 of the late ones
      expect_equal(f$time[lone], c(2, 4), info = info)
    }
  }
})

test_that("the rule holds when one treated unit has the only effect in the period", {
  ## unit 6 alone is treated in period 9; draws without it have every other effect
  for (spells in list(c(rep(list(6:7), 5), list(8:9)), c(rep(list(6:10), 5), list(8:9)))) {
    d <- .lc_lone(.lc_panel(spells, N = 15, TT = 10), 9, keep = 15)
    if (length(spells[[1]]) == 5) d$Y[d$time == 9 & d$id < 6] <- NA
    for (fit in list(.lc_jack, .lc_boot)) {
      f <- fit(d)
      expect_equal(f$time[.lc_all(f, .lc_expect(d, f), info = f$vartype)], 2)
      expect_length(.lc_notes(f), 1)
    }
  }
})

test_that("the other tables follow the rule too when one treated unit has the only effect in the period", {
  quiet <- function(expr) .lc_said(expr)$value
  d <- .lc_panel(c(rep(list(6:7), 5), list(8:9)), N = 15, TT = 10)
  d$g <- 1 + d$id %in% c(1, 2, 6)
  d$cl <- ceiling(d$id / 3)
  a <- .lc_lone(d, 9, keep = 15)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(a, group = "g")
    x <- .lc_expect(a, f)
    .lc_table(f$est.group.att, lapply(1:2, function(g) .lc_mean(x, a$D == 1 & a$g == g)), x$jack, f$vartype)
    f <- fit(a, W.agg = "w")
    .lc_table(f$est.avg, list(.lc_mean(.lc_expect(a, f), a$D == 1, a$w)), x$jack, f$vartype)
    f <- fit(a, balance.period = c(-2, 2))
    .lc_table(f$est.balance.att, .lc_by(x, "on", -2:2), x$jack, f$vartype)
    .lc_table(f$est.balance.avg, list(.lc_mean(x, a$D == 1)), x$jack, f$vartype)
    f <- fit(a)
    t <- quiet(estimand(f, "att", "overall"))
    expect_equal(t$estimate, .lc_mean(x, a$D == 1)$est, tolerance = 1e-5)
    .lc_blank(t[c("se", "ci.lo", "ci.hi")], TRUE, f$vartype)
    t <- quiet(estimand(f, "att", "cohort"))
    .lc_blank(t[c("se", "ci.lo", "ci.hi")], c(FALSE, TRUE), f$vartype)
    t <- quiet(estimand(f, "att", "event.time"))
    .lc_blank(t[c("se", "ci.lo", "ci.hi")], t$event.time == 2, f$vartype)
    t <- quiet(att.cumu(f, c(1, 2)))
    .lc_blank(t[, c("S.E.", "CI.lower", "CI.upper", "p.value")], c(FALSE, TRUE), f$vartype)
    ## held-out cells: event times 0 and -1 are periods 7 and 6 for unit 6
    b <- .lc_lone(d, 7, keep = c(6, 15))
    held <- .lc_ever(b) & b$on %in% -1:0
    f <- fit(b, placeboTest = TRUE, placebo.period = c(-1, 0))
    .lc_table(f$est.placebo, list(.lc_mean(.lc_expect(b, f, held = held), held)), x$jack, f$vartype)
    expect_true(is.na(f$test.out$placebo.p), info = f$vartype)
    b <- .lc_lone(d, 10, keep = c(6, 15))
    held <- .lc_ever(b) & b$off %in% 1
    f <- fit(b, carryoverTest = TRUE, carryover.period = c(1, 1))
    .lc_table(f$est.carryover, list(.lc_mean(.lc_expect(b, f, held = held), held)), x$jack, f$vartype)
    expect_true(is.na(f$test.out$carryover.p), info = f$vartype)
  }
  ## leave one period out: unit 6 is held out in period 7, where unit 15 is left
  b <- .lc_lone(d, 7, keep = c(6, 15))
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(b, loo = TRUE)
    s <- f$pre.est.att[, "S.E."]
    expect_true(is.na(s[["0"]]), info = f$vartype)
    expect_false(anyNA(s[c("-1", "-2")]), info = f$vartype)
  }
  ## the parametric bootstrap
  b <- .lc_lone(.lc_panel(c(rep(list(6:10), 5), list(8:10)), N = 15, TT = 10), 9, keep = 15, never = TRUE)
  b$Y[b$time == 9 & b$id < 6] <- NA
  f <- .lc_fit(b, method = "gsynth", r = 0, se = TRUE, vartype = "parametric", nboots = 20, seed = 1)
  expect_equal(f$time[is.na(f$est.att[, "S.E."])], 2)
  expect_true(is.na(f$est.avg[1, "S.E."]))
})

test_that("only a period with one unit counts: with two, every number is that of the replicates", {
  d <- .lc_lone(.lc_stay, 9, keep = c(15, 16))
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d)
    expect_false(any(.lc_all(f, .lc_expect(d, f), f$vartype)))
    expect_length(.lc_notes(f), 0)
  }
})

test_that("a period without treated cells makes nothing missing", {
  ## period 2: the units that are treated later have no outcome either
  d <- .lc_stay
  d$Y[d$time == 2 & d$id != 16] <- NA
  f <- .lc_jack(d)
  expect_false(any(.lc_all(f, .lc_expect(d, f))))
})

test_that("with never-treated units, one of them in a period is enough, before treatment too", {
  d <- .lc_lone(.lc_stay, c(4, 9), keep = 16, never = TRUE)
  for (m in list(list(method = "gsynth", r = 0), list(method = "ife", r = 0, time.component.from = .lc_nt),
                 list(method = "cfe", r = 0, time.component.from = .lc_nt))) {
    fits <- if (m$method == "ife") list(.lc_jack, .lc_boot) else list(.lc_jack)
    for (fit in fits) {
      f <- do.call(fit, c(list(d), m))
      info <- paste(m$method, f$vartype)
      lone <- .lc_all(f, .lc_expect(d, f, never = TRUE), info)
      expect_equal(f$time[lone], c(-3, -1, 2, 4), info = info)
    }
  }
})

test_that("effects after treatment ends follow the rule, and overall averages without them do not", {
  ## period 9: the first period after the late spells, the third after the early ones
  d <- .lc_leave
  d$Y[d$time == 9 & !d$id %in% c(1:8, 16)] <- NA
  a <- .lc_jack(d, method = "ife", r = 0, time.component.from = .lc_nt)
  .lc_all(a, .lc_expect(d, a, never = TRUE))
  expect_identical(unname(is.na(a$est.att.off[, "S.E."])), a$time.off %in% c(1, 3))
  expect_false(anyNA(a$est.avg))
  ## period 8 is treated for the late units, and one untreated outcome is left
  d <- .lc_lone(.lc_leave, 8, keep = 16)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d)
    .lc_all(f, .lc_expect(d, f), f$vartype)
    expect_true(all(is.na(f$est.avg[1, -1])))
  }
})

test_that("one never-treated unit in the whole panel: estimates only", {
  d <- .lc_panel(rep(list(4:6), 4), N = 5, TT = 6)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d, method = "gsynth", r = 0)
    expect_true(all(.lc_all(f, .lc_expect(d, f, never = TRUE), f$vartype)))
  }
})

test_that("parametric bootstrap: the fit runs and follows the same rule", {
  d <- .lc_lone(.lc_stay, 9, keep = 16, never = TRUE)
  x <- .lc_expect(d, never = TRUE)
  for (m in list(list(method = "gsynth"), list(method = "ife", time.component.from = .lc_nt))) {
    f <- do.call(.lc_fit, c(list(d, r = 0, se = TRUE, vartype = "parametric", nboots = 15, seed = 1), m))
    expect_length(attr(f, "warned"), 0)
    expect_length(.lc_notes(f), 1)
    expect_true(all(is.na(f$est.avg[1, -1])))
    expect_true(all(is.na(f$est.avg.unit[1, c("S.E.", "CI.lower", "CI.upper", "p.value")])))
    lone <- f$time %in% c(2, 4)
    .lc_blank(f$est.att[, 2:5], lone, m$method)
    .lc_blank(f$est.eff.calendar[6:10, 2:5], 6:10 == 9, m$method)
    expect_equal(unname(f$est.att[, 1]), vapply(.lc_by(x, "on", f$time), `[[`, 0, "est"), tolerance = 1e-5)
    expect_equal(f$est.avg[[1]], .lc_mean(x, d$D == 1)$est, tolerance = 1e-5)
  }
})

test_that("models with factors and matrix completion follow the rule", {
  a <- .lc_lone(.lc_stay, 9, keep = 16)
  n <- .lc_lone(.lc_stay, 9, keep = 16, never = TRUE)
  for (m in list(list(a, method = "ife", r = 1), list(a, method = "cfe", r = 1),
                 list(a, method = "mc", lambda = 0.05), list(n, method = "gsynth", r = 1))) {
    m$tol <- 1e-5
    f <- do.call(.lc_jack, m)
    g <- do.call(.lc_fit, m)
    expect_true(all(is.na(f$est.avg[1, -1])), info = m$method)
    .lc_blank(f$est.att[, 2:5], f$time %in% c(2, 4), m$method)
    .lc_blank(f$est.eff.calendar[6:10, 2:5], 6:10 == 9, m$method)
    expect_equal(unname(c(f$est.avg[[1]], f$est.att[, 1])), unname(c(g$att.avg, g$att)), info = m$method)
  }
})

test_that("weighted averages follow the rule", {
  d <- .lc_lone(.lc_stay, 9, keep = 16)
  f <- .lc_jack(d, W.agg = "w")
  x <- .lc_expect(d, f)
  .lc_table(f$est.avg, list(.lc_mean(x, d$D == 1, d$w)))
  .lc_table(f$est.att, .lc_by(x, "on", f$time, w = d$w))
})

test_that("tables by group: only the group with such a cell is affected", {
  ## the units of group 2 start in period 6, those of group 1 in period 8
  d <- .lc_panel(rep(list(8:10, 6:10), 4), N = 16, TT = 10)
  d$g <- 2 - d$id %% 2
  d <- .lc_lone(d, 7, keep = 16)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d, group = "g")
    x <- .lc_expect(d, f)
    .lc_table(f$est.group.att, lapply(1:2, function(g) .lc_mean(x, d$D == 1 & d$g == g)), x$jack, f$vartype)
    expect_identical(unname(is.na(f$est.group.att[, "S.E."])), c(FALSE, TRUE))
    for (g in 1:2) {
      t <- f$est.group.output[[g]]$att.on
      s <- as.numeric(rownames(t))
      .lc_table(t, .lc_by(x, "on", s, .lc_ever(d) & d$g == g), x$jack, paste(f$vartype, "group", g))
    }
  }
})

## -- clusters -------------------------------------------------------------------

test_that("cluster bootstrap: one cluster with untreated outcomes in a period is like one unit", {
  d <- .lc_stay
  d$cl <- ceiling(d$id / 2)
  one <- .lc_lone(d, 9, keep = 15:16)
  f <- .lc_boot(one, cl = "cl", nboots = 30)
  lone <- .lc_all(f, .lc_expect(one, f, cl = "cl"))
  expect_equal(f$time[lone], c(2, 4))
  expect_length(.lc_notes(f), 1)
})

test_that("cluster bootstrap: a draw without an untreated outcome in a period has no effect there", {
  d <- .lc_stay
  d$cl <- ceiling(d$id / 2)
  two <- .lc_lone(d, 9, keep = 13:16)
  f <- .lc_boot(two, cl = "cl", nboots = 30)
  without <- vapply(f$colnames.boot, function(u) !any(f$id[u] %in% 13:16), NA)
  expect_gt(sum(without), 0)
  for (j in which(without)) {
    u <- f$id[f$colnames.boot[[j]]]
    e <- f$eff.boot[, seq_along(u), j]
    expect_true(all(is.na(e[9, u <= 8])))
    expect_false(anyNA(e[c(6:8, 10), u <= 4]))
  }
  expect_false(any(.lc_all(f, .lc_expect(two, f, cl = "cl"))))
  expect_length(.lc_notes(f), 0)
})

## -- regions --------------------------------------------------------------------

test_that("region-by-period effects: the rule holds within the region", {
  d <- .lc_panel(rep(list(5:8), 6), N = 16, TT = 8)
  d$g <- 1 + d$id %% 2
  d$gt <- d$g * 100 + d$time
  ## period 6: one untreated unit of region 1, five of region 2
  d$Y[d$time == 6 & d$D == 0 & d$g == 1 & d$id != 16] <- NA
  f <- .lc_jack(d, method = "cfe", r = 0, force = "unit", index = c("id", "time", "gt"), group = "g")
  x <- .lc_expect(d, f, by = "gt")
  expect_length(.lc_notes(f), 1)
  expect_match(.lc_notes(f), "period 6")
  expect_true(all(is.na(f$est.avg[1, -1])))
  .lc_blank(f$est.att[, 2:5], f$time == 2)
  .lc_blank(f$est.eff.calendar[5:8, 2:5], 5:8 == 6)
  .lc_blank(f$est.group.att[, -1], c(TRUE, FALSE))
  ## region 2 has no missing outcome and does not depend on region 1
  .lc_table(f$est.group.att[2, , drop = FALSE], list(.lc_mean(x, d$D == 1 & d$g == 2)))
  .lc_table(f$est.group.output[[2]]$att.on, .lc_by(x, "on", f$time, .lc_ever(d) & d$g == 2))
  ## the refit without the last unit of region 1 in period 6
  u <- f$id[f$colnames.boot[[which(f$id == 16)]]]
  e <- f$eff.boot[, , which(f$id == 16)]
  region1 <- u <= 6 & u %% 2 == 0
  expect_true(all(is.na(e[6, region1])))
  expect_false(anyNA(e[6, u <= 6 & !region1]))
  expect_false(anyNA(e[-6, u <= 6]))
})

## -- tests ----------------------------------------------------------------------

test_that("F and equivalence tests: missing when a tested effect has no standard error, else as before", {
  d <- .lc_panel(c(rep(list(5:7), 5), rep(list(6:7), 5)), N = 18, TT = 7)
  p <- c("f.stat", "f.p", "f.equiv.p", "tost.equiv.p")
  ## one unit after treatment: the pre-treatment effects do not use it
  a <- .lc_lone(d, 7, keep = 18)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(a, nboots = 40)
    x <- .lc_expect(a, f)
    expect_equal(c(f$test.out$f.stat, f$test.out$f.p), .lc_f(x, f$pre.periods, 10), tolerance = 1e-5,
                 info = f$vartype)
    expect_false(anyNA(unlist(f$test.out[p])))
    m <- .lc_by(x, "on", f$pre.periods[-1])
    z <- (f$test.out$tost.threshold - abs(vapply(m, `[[`, 0, "est"))) / vapply(m, .lc_se, 0, x$jack)
    expect_equal(f$test.out$tost.equiv.p, max(stats::pnorm(-z)), tolerance = 1e-5, info = f$vartype)
  }
  ## one never-treated unit in period 3: event times -1 and -2 rest on it
  b <- .lc_lone(d, 3, keep = 18, never = TRUE)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(b, method = "gsynth", r = 0, nboots = 40)
    expect_true(all(is.na(unlist(f$test.out[p]))), info = f$vartype)
  }
  ## in period 1: event times -3 and -4, which the test uses unless told otherwise
  b <- .lc_lone(d, 1, keep = 18, never = TRUE)
  expect_true(all(is.na(unlist(.lc_jack(b, method = "gsynth", r = 0)$test.out[p]))))
  expect_false(anyNA(unlist(.lc_jack(b, method = "gsynth", r = 0, pre.periods = c(-2, 0))$test.out[p])))
})

test_that("placebo test: missing when a held-out period rests on one unit, else as before", {
  d <- .lc_panel(rep(list(6:9), 6), N = 16, TT = 9)
  held <- .lc_ever(d) & d$on %in% -1:0
  p <- c("placebo.p", "placebo.equiv.p")
  ## held-out outcomes are not used, so one never-treated outcome is all there is
  a <- .lc_lone(d, 5, keep = 16, never = TRUE)
  b <- .lc_lone(d, 8, keep = 16)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(a, placeboTest = TRUE, placebo.period = c(-1, 0))
    x <- .lc_expect(a, f, held = held)
    .lc_table(f$est.placebo, list(.lc_mean(x, held)), x$jack, f$vartype)
    expect_true(all(is.na(f$est.placebo[1, -1])), info = f$vartype)
    expect_true(all(is.na(unlist(f$test.out[p]))), info = f$vartype)
    .lc_table(f$est.avg, list(.lc_mean(x, a$D == 1)), x$jack, f$vartype)
    expect_false(anyNA(f$est.avg))
    ## the lone unit is in a period that the test does not use
    f <- fit(b, placeboTest = TRUE, placebo.period = c(-1, 0))
    x <- .lc_expect(b, f, held = held)
    .lc_table(f$est.placebo, list(.lc_mean(x, held)), x$jack, f$vartype)
    expect_false(anyNA(f$est.placebo))
    expect_equal(f$test.out$placebo.p, 2 * stats::pnorm(-abs(f$est.placebo[[1]] / f$est.placebo[[2]])), tolerance = 1e-5)
    expect_true(all(is.na(f$est.avg[1, -1])), info = f$vartype)
  }
})

test_that("carryover test: missing when a held-out period rests on one unit, else as before", {
  d <- .lc_panel(rep(list(4:6), 6), N = 16, TT = 9)
  held <- .lc_ever(d) & d$off %in% 1:2
  p <- c("carryover.p", "carryover.equiv.p")
  a <- .lc_lone(d, 7, keep = 16, never = TRUE)
  b <- .lc_lone(d, 5, keep = 16)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(a, carryoverTest = TRUE, carryover.period = c(1, 2))
    x <- .lc_expect(a, f, held = held)
    .lc_table(f$est.carryover, list(.lc_mean(x, held)), x$jack, f$vartype)
    expect_true(all(is.na(f$est.carryover[1, -1])), info = f$vartype)
    expect_true(all(is.na(unlist(f$test.out[p]))), info = f$vartype)
    expect_false(anyNA(f$est.avg))
    f <- fit(b, carryoverTest = TRUE, carryover.period = c(1, 2))
    .lc_table(f$est.carryover, list(.lc_mean(.lc_expect(b, f, held = held), held)), x$jack, f$vartype)
    expect_false(anyNA(f$est.carryover))
    expect_true(all(is.na(f$est.avg[1, -1])), info = f$vartype)
  }
})

test_that("cells removed by carryover.rm follow the rule", {
  d <- .lc_panel(rep(list(4:6), 6), N = 16, TT = 9)
  a <- .lc_lone(d, 8, keep = 16, never = TRUE)
  held <- .lc_ever(d) & d$off %in% 1:2
  f <- .lc_jack(a, carryover.rm = 2)
  x <- .lc_expect(a, f, held = held)
  .lc_table(f$est.carry.att, .lc_by(x, "off", 1:2))
  expect_identical(unname(is.na(f$est.carry.att[, "S.E."])), c(FALSE, TRUE))
  .lc_table(f$est.avg, list(.lc_mean(x, a$D == 1)))
  expect_false(anyNA(f$est.avg))
})

test_that("the balanced sample follows the rule", {
  d <- .lc_lone(.lc_stay, 9, keep = 16)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d, balance.period = c(-2, 3))
    x <- .lc_expect(d, f)
    ## every treated unit has event times -2 to 3; period 9 is event time 2 of the late ones
    m <- .lc_by(x, "on", -2:3)
    .lc_table(f$est.balance.att, m, x$jack, f$vartype)
    .lc_table(f$est.balance.avg, list(.lc_mean(x, d$D == 1 & d$on <= 3)), x$jack, f$vartype)
    lone <- vapply(m, `[[`, NA, "lone")
    .lc_blank(f$balance.att.bound, lone, f$vartype)
    expect_identical(unname(is.na(f$balance.att.vcov)), outer(lone, lone, `|`), info = f$vartype)
    expect_true(all(is.na(f$est.balance.avg[1, -1])), info = f$vartype)
    ## a window that does not reach the lone period
    f <- fit(d, balance.period = c(-2, 1))
    expect_false(anyNA(f$est.balance.avg), info = f$vartype)
    .lc_table(f$est.balance.avg, list(.lc_mean(.lc_expect(d, f), d$on %in% 1)), x$jack, f$vartype)
  }
})

test_that("leave-one-period-out estimates follow the rule, each with its own held-out period", {
  ## all start in period 6; in period 5 the treated units and unit 14 have the only
  ## untreated outcomes, so the estimate that holds out event time 0 rests on unit 14
  d <- .lc_lone(.lc_panel(rep(list(6:8), 6), N = 14, TT = 8), 5, keep = 14, never = TRUE)
  f <- .lc_jack(d, loo = TRUE)
  s <- as.numeric(rownames(f$pre.est.att))
  m <- lapply(s, function(s) {
    held <- .lc_ever(d) & d$on %in% s
    .lc_mean(.lc_expect(d, f, held = held), held)
  })
  .lc_table(f$pre.est.att, m)
  expect_identical(unname(is.na(f$pre.est.att[, "S.E."])), s == 0)
  .lc_blank(f$pre.att.bound, s == 0)
  expect_true(all(is.na(unlist(f$loo.test.out[c("f.p", "f.equiv.p", "tost.equiv.p")]))))
  ## the effects of the fit itself do not rest on it
  expect_false(anyNA(f$est.att))
  expect_false(anyNA(unlist(f$test.out)))
})

## Leave-one-period-out by cohort: a cohort's outcomes at event time s are predicted from the
## periods before it is treated and the units that are not treated before it.
.lc_dloo <- function(d, s) {
  start <- tapply(ifelse(d$D == 1, d$time, Inf), d$id, min)[as.character(d$id)]
  total <- cells <- 0
  lone <- FALSE
  for (g in sort(unique(start[is.finite(start)]))) {
    use <- d$time < g & start >= g
    held <- start == g & d$time == g - 1 + s
    if (!any(held)) next
    z <- d[use, ]
    if (length(unique(z$id[start[use] > g])) < 1) return(list(value = NA_real_, lone = NA))
    lone <- lone || length(unique(z$id[start[use] > g])) == 1
    e <- .lc_ols(transform(z, D = 0), held = held[use])
    total <- total + sum(e[held[use]])
    cells <- cells + sum(held)
  }
  list(value = if (cells) total / cells else NA_real_, lone = lone)
}
.lc_dloo_mean <- function(d, s, units) {
  full <- .lc_dloo(d, s)
  list(est = full$value, lone = full$lone, reps = vapply(units, function(u) {
    z <- do.call(rbind, lapply(seq_along(u), function(i) transform(d[d$id == u[i], ], id = i)))
    .lc_dloo(z, s)$value
  }, 0))
}

test_that("leave-one-period-out by cohort: the comparison group of a cohort can be one unit", {
  for (N in 7:8) {
    d <- .lc_panel(c(rep(list(4:6), 3), rep(list(6), 3)), N = N, TT = 6)
    f <- .lc_jack(d, dloo = TRUE)
    s <- as.numeric(rownames(f$pre.est.att))
    m <- lapply(s, function(s) .lc_dloo_mean(d, s, lapply(f$colnames.boot, function(u) f$id[u])))
    .lc_table(f$pre.est.att, m, info = paste(N, "units"))
    ## the units that start in period 6 are compared with the never-treated units only
    expect_identical(all(is.na(f$pre.est.att[, "S.E."])), N == 7)
    expect_identical(all(is.na(f$pre.att.bound)), N == 7)
    expect_identical(is.na(f$dloo.test.out$f.p), N == 7)
  }
})

## -- other tables and displays ---------------------------------------------------

test_that("estimand(), effect() and att.cumu() leave out the same standard errors", {
  d <- .lc_lone(.lc_stay, 9, keep = 16)
  quiet <- function(expr) .lc_said(expr)$value
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d)
    x <- .lc_expect(d, f)
    check <- function(t, means) {
      lone <- vapply(means, `[[`, NA, "lone")
      expect_equal(t$estimate, vapply(means, `[[`, 0, "est"), tolerance = 1e-5, info = f$vartype)
      expect_equal(t$se, vapply(means, .lc_se, 0, x$jack), tolerance = 1e-5, info = f$vartype)
      .lc_blank(t[c("se", "ci.lo", "ci.hi")], lone, f$vartype)
    }
    check(quiet(estimand(f, "att", "overall")), list(.lc_mean(x, d$D == 1)))
    check(quiet(estimand(f, "att", "overall", window = c(3, 3))), list(.lc_mean(x, d$on %in% 3)))
    check(quiet(estimand(f, "att", "event.time")), .lc_by(x, "on", f$time))
    check(quiet(estimand(f, "att", "calendar.time")), .lc_by(x, "time", 6:10, d$D == 1))
    check(quiet(estimand(f, "att", "cohort")), lapply(list(1:4, 5:8), function(u) .lc_mean(x, d$D == 1 & d$id %in% u)))
    for (type in c("aptt", "log.att")) {
      t <- quiet(estimand(f, type, "event.time"))
      .lc_blank(t[c("se", "ci.lo", "ci.hi")], t$event.time %in% c(2, 4), paste(f$vartype, type))
      expect_false(anyNA(t$estimate))
    }
    ## running sums from event time 1: from event time 2 on they include period 9
    each <- .lc_by(x, "on", 1:5)
    sums <- lapply(1:5, function(k) list(est = sum(vapply(each[1:k], `[[`, 0, "est")), lone = k >= 2,
                                         reps = Reduce(`+`, lapply(each[1:k], `[[`, "reps"))))
    t <- quiet(att.cumu(f, c(1, 5)))
    expect_equal(unname(t[, "catt"]), vapply(sums, `[[`, 0, "est"), tolerance = 1e-5)
    expect_equal(unname(t[, "S.E."]), vapply(sums, .lc_se, 0, x$jack), tolerance = 1e-5, info = f$vartype)
    .lc_blank(t[, c("S.E.", "CI.lower", "CI.upper", "p.value")], 1:5 >= 2, f$vartype)
    t <- quiet(effect(f, plot = FALSE))$effect.est.att
    .lc_blank(t[, c("S.E.", "CI.lower", "CI.upper", "p.value")], 1:5 >= 2, f$vartype)
    expect_true(is.na(quiet(estimand(f, "att.cumu", "overall", window = c(1, 5)))$se))
    ## a window without period 9
    expect_equal(unname(quiet(att.cumu(f, c(3, 3)))[1, "S.E."]), .lc_se(each[[3]], x$jack), tolerance = 1e-5)
  }
})

test_that("Y.avg: no interval for a mean prediction that rests on one unit; the observed mean keeps its own", {
  d <- .lc_lone(.lc_stay, 9, keep = 16)
  g <- .lc_ols(d)
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d)
    y <- f$Y.avg[match(-6:5, f$Y.avg$period), ]
    .lc_blank(y[c("lower.ct", "upper.ct", "lower90.ct", "upper90.ct")], y$period %in% c(2, 4), f$vartype)
    expect_false(anyNA(y[c("lower.tr", "upper.tr", "lower90.tr", "upper90.tr")]), info = f$vartype)
    ## the two means are averages over the replicates, close to those of the data
    if (f$vartype == "jackknife") {
      now <- function(v) vapply(-6:5, function(s) mean(v[.lc_ever(d) & d$on %in% s], na.rm = TRUE), 0)
      expect_equal(y$treated, now(d$Y), tolerance = 1e-3)
      expect_equal(y$counterfactual, now(d$Y - g), tolerance = 1e-3)
    }
    expect_false(anyNA(y[c("treated", "counterfactual")]), info = f$vartype)
  }
})

test_that("one message names the periods", {
  said <- function(d, fit = .lc_jack, ...) .lc_notes(fit(d, ...))
  one <- .lc_lone(.lc_stay, 9, keep = 16)
  for (fit in list(.lc_jack, .lc_boot)) {
    m <- said(one, fit)
    expect_length(m, 1)
    expect_match(m, "period 9\\b")
    m <- said(.lc_lone(.lc_stay, c(7, 9), keep = 16), fit)
    expect_length(m, 1)
    expect_match(m, "periods 7(,| and) 9\\b")
    expect_length(said(.lc_stay, fit), 0)
  }
  expect_length(.lc_notes(.lc_fit(one)), 0)
  ## periods with labels
  one$year <- 2000 + one$time
  m <- .lc_notes(.lc_jack(one, index = c("id", "year")))
  expect_match(m, "period 2009\\b")
})

test_that("print() and the plots run, and an effect without an interval is drawn as a point", {
  skip_if_not_installed("ggplot2")
  d <- .lc_lone(.lc_panel(rep(list(5:8), 5), N = 12, TT = 8), 6, keep = 12)
  f <- .lc_said(fect(Y ~ D, data = d, index = c("id", "time"), method = "fe", se = TRUE,
                     vartype = "jackknife", parallel = FALSE))$value
  expect_output(print(f), "NA")
  layers <- function(p) {
    if (!inherits(p, "ggplot")) p <- p[[1]]
    b <- .lc_said(ggplot2::ggplot_build(p))$value
    b$data
  }
  points <- function(p) {
    z <- lapply(layers(p), function(l) if (all(c("x", "y", "ymin", "ymax") %in% names(l)) && "shape" %in% names(l))
      data.frame(x = as.numeric(l$x), y = l$y, lo = l$ymin, hi = l$ymax))
    do.call(rbind, z)
  }
  for (fit in list(.lc_jack, .lc_boot)) {
    f <- fit(d)
    for (type in c("gap", "equiv", "calendar", "box", "counterfactual", "status")) {
      expect_no_error(layers(.lc_said(plot(f, type = type))$value))
    }
    for (p in list(.lc_said(plot(f))$value, .lc_said(esplot(f))$value)) {
      q <- points(p)
      at <- which(q$x == 2)
      expect_true(length(at) >= 1, info = f$vartype)
      expect_equal(q$y[at], rep(f$est.att["2", "ATT"], length(at)), ignore_attr = TRUE)
      drawn <- !is.na(q$lo[at]) & !is.na(q$hi[at]) & q$hi[at] > q$lo[at]
      expect_false(any(drawn), info = f$vartype)
      expect_true(all(q$hi[q$x %in% c(1, 3, 4)] > q$lo[q$x %in% c(1, 3, 4)]))
    }
  }
})

## -- moderator tools -------------------------------------------------------------

## Mean gap of the treated cells by moderator group, each group with its own period effects.
.lc_mod <- .lc_panel(c(rep(list(5:8), 4), rep(list(7:8), 4)), N = 20, TT = 8)
.lc_mod$M <- .lc_mod$id %% 2
.lc_mod$Mt <- .lc_mod$M * 100 + .lc_mod$time

test_that("fect_moderate(): the rule holds within each moderator group", {
  ## period 7: one untreated unit of group 1 (unit 19), six of group 0
  d <- .lc_mod
  d$Y[d$time == 7 & d$D == 0 & d$M == 1 & d$id != 19] <- NA
  f <- .lc_fit(d, moderator = "M")
  zero <- d[d$M == 0, ]
  for (v in c("jackknife", "bootstrap")) {
    r <- .lc_said(fect_moderate(f, vartype = v, nboots = 20, seed = 1))
    t <- r$value$estimates
    ## all but the mean of group 0 use period 7 of group 1
    .lc_blank(t[c("se", "ci.lower", "ci.upper")], t$term != "EM level: 0", v)
    expect_false(anyNA(t$estimate), info = v)
    b <- r$value$by.time
    ## period 7 is event time 3 of the early starters and 1 of the late ones
    .lc_blank(b[c("se", "ci.lower", "ci.upper")], b$event.time %in% c(1, 3) & b$term != "0", v)
    expect_false(anyNA(b$estimate), info = v)
    e <- .lc_ols(zero)
    expect_equal(t$estimate[t$term == "EM level: 0"], mean(e[zero$D == 1]), tolerance = 1e-5)
    if (v == "jackknife") {
      ## leaving out a unit of group 1 does not move the mean of group 0
      reps <- vapply(unique(d$id), function(u) mean(.lc_ols(zero[zero$id != u, ])[zero$D[zero$id != u] == 1]), 0)
      n <- length(reps)
      expect_equal(t$se[t$term == "EM level: 0"], sqrt((n - 1) / n * sum((reps - mean(reps))^2)), tolerance = 1e-5)
    }
  }
})

test_that("fect_moderate() says which periods are concerned when the fit had no standard errors", {
  d <- .lc_mod
  d$Y[d$time == 7 & d$D == 0 & d$M == 1 & d$id != 19] <- NA
  f <- .lc_fit(d, moderator = "M")
  r <- .lc_said(fect_moderate(f, vartype = "jackknife"))
  expect_match(paste(r$said, collapse = " "), "period 7\\b")
})

test_that("fect_pb(): held-out gaps and tests follow the rule within each group", {
  after <- before <- .lc_mod
  after$Y[after$time == 7 & after$D == 0 & after$M == 1 & after$id != 19] <- NA
  ## period 4: of group 1 only the never-treated unit 19 and the treated units, held out for
  ## the early starters at event time -1 and used for the late ones
  before$Y[before$time == 4 & before$M == 1 & !before$id %in% c(1, 3, 19)] <- NA
  a <- .lc_said(fect_pb(.lc_fit(after, moderator = "M"), vartype = "jackknife", k = 2))$value
  t <- a$estimates
  .lc_blank(t[c("se", "ci.lower", "ci.upper")], t$event.time %in% c(1, 3))
  ## the tests use the two held-out periods only
  expect_false(is.na(a$wald[["p"]]))
  expect_false(is.na(a$equiv$p))
  expect_true(is.na(a$equiv$post.se))
  b <- .lc_said(fect_pb(.lc_fit(before, moderator = "M"), vartype = "jackknife", k = 2))$value
  t <- b$estimates
  expect_true(is.na(t$se[t$event.time == -1]))
  expect_false(anyNA(t$estimate))
  expect_true(is.na(b$wald[["p"]]))
  expect_true(is.na(b$equiv$p))
})

test_that("without such a period in a group, the moderator tools give every number", {
  f <- .lc_fit(.lc_mod, moderator = "M")
  t <- .lc_said(fect_moderate(f, vartype = "jackknife"))$value
  expect_false(anyNA(t$estimates[c("estimate", "se", "ci.lower", "ci.upper")]))
  expect_false(anyNA(t$by.time[c("estimate", "se", "ci.lower", "ci.upper")]))
})
