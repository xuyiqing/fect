## fect() in panels with missing outcomes. A period in which no untreated unit has
## an outcome cannot be used, and fect() drops it. Event times still count it: they
## count every period in the data, so that event time 1 is the first treated period
## and 0 the last one before it. The same goes for the periods that carryover.rm
## removes after a treated one.
##
## Every expected value is worked out here from the data: event times by counting
## periods, effects with lm() on the untreated cells (method "fe" is a regression on
## unit and period effects), or effects that are known because they were planted.

skip_on_cran()

## -- data -----------------------------------------------------------------------

## Calendar years with gaps: only the years in the data count.
.dp_years <- c(1990, 1991, 1993, 1994, 1996, 1999, 2000, 2003, 2004, 2006, 2007, 2010)

## Event times of one unit from its treatment, 0 or 1 in each period. `on` counts
## from the start of a spell (1, 2, ... in it, 0, -1, ... before it), `off` from its
## end (1, 2, ... after it, 0, -1, ... in it). There is no start for a unit already
## treated in its first period, and no end for one still treated in its last.
.dp_count <- function(D) {
  on <- off <- rep(NA_real_, length(D))
  runs <- rle(D)
  end <- cumsum(runs$lengths)
  for (j in seq_along(end)) {
    p <- seq(end[j] - runs$lengths[j] + 1, end[j])
    up <- seq_along(p)
    down <- 1 - rev(up)
    first <- j == 1
    last <- j == length(end)
    if (runs$values[j] == 1) {
      if (!first) on[p] <- up
      if (!last) off[p] <- down
    } else {
      if (!last) on[p] <- down
      if (!first) off[p] <- up
    }
  }
  cbind(on = on, off = off)
}

## A panel with one row per unit and period. `treated` gives the treated periods of
## the first units; the others are never treated. The effect in the s-th period of a
## spell is s, plus noise.
.dp_panel <- function(treated, N = 30, TT = 12, noise = 0.4, seed = 1) {
  set.seed(seed)
  treated <- c(treated, rep(list(integer(0)), N - length(treated)))
  d <- data.frame(i = rep(seq_len(N), each = TT), t = rep(seq_len(TT), N))
  d$id <- sample(100:999, N)[d$i]
  d$time <- .dp_years[d$t]
  d$D <- as.integer(unlist(lapply(treated, function(a) seq_len(TT) %in% a)))
  s <- unlist(lapply(split(d$D, d$i), function(D) .dp_count(D)[, "on"]))
  d$Y <- stats::rnorm(N)[d$i] + stats::rnorm(TT)[d$t] + stats::rnorm(nrow(d), sd = noise) +
    ifelse(d$D == 1 & !is.na(s), s, 0)
  d
}

## The panel without outcomes in the periods `gone`: of the untreated units, of all
## units, or without the rows of the untreated units.
.dp_lose <- function(d, gone, how = "untreated") {
  rows <- d$t %in% gone & (how == "all" | d$D == 0)
  if (how == "rows") return(d[!rows, ])
  d$Y[rows] <- NA
  d
}

## -- expected values ------------------------------------------------------------

## Adds to a panel: `kept`, the row is in the fit; `on` and `off`, its event times.
## Where a unit has no row, it keeps the treatment of its last row. With
## na.rm = TRUE a row without an outcome is not there. A unit without a treated row
## in the periods kept is a control and has no event times, and a unit without an
## untreated outcome there is not in the fit.
.dp_expect <- function(d, na.rm = FALSE) {
  periods <- sort(unique(d$time))
  there <- !na.rm | !is.na(d$Y)
  d$kept <- there & d$time %in% d$time[!is.na(d$Y) & d$D == 0]
  d$on <- d$off <- NA_real_
  for (k in split(which(there), d$id[there])) {
    if (!any(d$D[k] == 1 & d$kept[k])) next
    if (!any(d$D[k] == 0 & d$kept[k] & !is.na(d$Y[k]))) next
    D <- d$D[k][match(periods, d$time[k])]
    for (p in seq_along(D)[-1]) if (is.na(D[p])) D[p] <- D[p - 1]
    known <- !is.na(D)
    s <- .dp_count(D[known])[match(d$time[k], periods[known]), , drop = FALSE]
    d$on[k] <- ifelse(d$kept[k], s[, "on"], NA)
    d$off[k] <- ifelse(d$kept[k], s[, "off"], NA)
  }
  d
}

## Outcome minus unit and period effects (and, with `x`, a covariate X), estimated on
## the untreated rows in `fit`.
.dp_gap <- function(d, fit = TRUE, x = FALSE) {
  use <- d$kept & !is.na(d$Y)
  fit <- which(use & d$D == 0 & fit)
  z <- data.frame(y = d$Y, u = factor(d$id, unique(d$id[fit])),
                  p = factor(d$time, unique(d$time[fit])))
  if (x) z$x <- d$X
  r <- stats::lm(if (x) y ~ u + p + x else y ~ u + p, data = z[fit, ])
  stopifnot(r$rank == nlevels(z$u) + nlevels(z$p) - 1 + x)
  k <- which(use & !is.na(z$u) & !is.na(z$p))
  g <- rep(NA_real_, nrow(d))
  g[k] <- d$Y[k] - stats::predict(r, z[k, ])
  g
}

## Mean and number of the gaps at each event time.
.dp_by <- function(gap, s, rows = TRUE) {
  k <- which(rows & !is.na(gap) & !is.na(s))
  a <- tapply(gap[k], s[k], mean)
  data.frame(s = as.numeric(names(a)), att = as.numeric(a),
             n = as.numeric(tapply(gap[k], s[k], length)))
}

## -- fits -----------------------------------------------------------------------

.dp_fit <- function(d, ..., method = "fe", formula = Y ~ D) {
  set.seed(99)
  suppressMessages(fect(formula, data = d[sample(nrow(d)), ], index = c("id", "time"),
                        method = method, force = "two-way", CV = FALSE, tol = 1e-8,
                        parallel = FALSE, ...))
}
.dp_boot <- function(d, ..., nboots = 10) {
  .dp_fit(d, se = TRUE, nboots = nboots, seed = 1, keep.sims = TRUE, ...)
}

## A periods-by-units matrix of a fit, at the rows of the panel.
.dp_cell <- function(f, name, d) {
  if (is.null(f[[name]])) return(rep(NA_real_, nrow(d)))
  as.numeric(f[[name]][cbind(match(d$time, f$rawtime), match(d$id, f$id))])
}

## An event-time table of a fit against the expected one.
.dp_table <- function(got, want, info = NULL) {
  expect_equal(as.numeric(rownames(got)), want$s, info = info)
  expect_equal(unname(got[, 1]), want$att, tolerance = 1e-6, info = info)
  n <- grep("^count", colnames(got))
  if (length(n)) expect_equal(unname(got[, n]), want$n, info = info)
}

## Everything the point fit says about event times.
.dp_agrees <- function(f, d, info = NULL) {
  periods <- sort(unique(d$time))
  kept <- sort(unique(d$time[d$kept]))
  expect_equal(f$rawtime, kept, info = info)
  if (length(kept) < length(periods)) {
    expect_equal(f$periods.all, periods, info = info)
  } else {
    expect_null(f$periods.all, info = info)
  }
  for (v in c("on", "off")) {
    expect_equal(.dp_cell(f, paste0("T.", v), d)[d$kept], d[[v]][d$kept], info = paste(info, v))
  }
  g <- .dp_gap(d)
  want <- .dp_by(g, d$on)
  expect_equal(as.numeric(f$time), want$s, info = info)
  expect_equal(as.numeric(f$att), want$att, tolerance = 1e-6, info = info)
  expect_equal(as.numeric(f$count), want$n, info = info)
  if (!all(is.na(d$off))) {
    want <- .dp_by(g, d$off)
    expect_equal(as.numeric(f$time.off), want$s, info = info)
    expect_equal(as.numeric(f$att.off), want$att, tolerance = 1e-6, info = info)
    expect_equal(as.numeric(f$count.off), want$n, info = info)
  }
}

## -- panels used below ----------------------------------------------------------

## treatment that stays on, starting in periods 5 to 8
.dp_starts <- rep(list(5:12, 6:12, 7:12, 8:12), c(4, 2, 3, 3))
## several spells, spells that end, units treated from the start, one treated period
.dp_spells <- list(5:12, 6:12, 7:12, 8:12, 11:12, 12, c(4:6, 9:10), c(6:7, 11:12),
                   c(3, 6:12), c(2, 4:5), 6:8, 1:3, 1:6, 6, c(5, 9:10))

## -- 1. event times -------------------------------------------------------------

test_that("the effect planted at event time s is found at event time s", {
  d <- .dp_panel(.dp_starts, noise = 0)
  s <- d$t - rep(5:8, c(4, 2, 3, 3))[d$i] + 1
  ## before every start, at a start, after the starts, first, last, several
  for (gone in list(3, 6, 10, 1, 12, 6:7, c(4, 8), c(1, 6, 12))) {
    for (how in c("untreated", "all")) {
      info <- paste(how, "without outcomes in", paste(gone, collapse = ", "))
      f <- .dp_fit(.dp_lose(d, gone, how))
      post <- f$time > 0
      expect_equal(as.numeric(f$att), ifelse(post, f$time, 0), tolerance = 1e-6, info = info)
      ## the treated cells in the periods that are left
      left <- table(s[d$D == 1 & !d$t %in% gone])
      expect_equal(as.numeric(f$time[post]), as.numeric(names(left)), info = info)
      expect_equal(as.numeric(f$count[post]), as.numeric(left), info = info)
    }
  }
})

test_that("event times of single units, written out", {
  d <- .dp_panel(list(5:12, 6:12, 7:12, c(4:6, 9:10), 6, 1:6, c(6:7, 11:12)))
  f <- .dp_fit(.dp_lose(d, 6))
  expect_equal(f$rawtime, .dp_years[-6])
  expect_equal(f$periods.all, .dp_years)
  at <- function(name, i) unname(f[[name]][, match(d$id[d$i == i][1], f$id)])
  ##                              1   2   3   4   5   7   8   9  10  11  12
  expect_equal(at("T.on", 1),  c(-3, -2, -1,  0,  1,  3,  4,  5,  6,  7,  8))
  ## treatment starts in the dropped period, and right after it
  expect_equal(at("T.on", 2),  c(-4, -3, -2, -1,  0,  2,  3,  4,  5,  6,  7))
  expect_equal(at("T.on", 3),  c(-5, -4, -3, -2, -1,  1,  2,  3,  4,  5,  6))
  ## two spells, the first ends in the dropped period
  expect_equal(at("T.on", 4),  c(-2, -1,  0,  1,  2, -1,  0,  1,  2, NA, NA))
  expect_equal(at("T.off", 4), c(NA, NA, NA, -2, -1,  1,  2, -1,  0,  1,  2))
  ## treated in the dropped period only: a control
  expect_true(all(is.na(c(at("T.on", 5), at("T.off", 5)))))
  expect_false(match(d$id[d$i == 5][1], f$id) %in% f$tr)
  ## treated from the first period: no start, but an end
  expect_true(all(is.na(at("T.on", 6))))
  expect_equal(at("T.off", 6), c(-5, -4, -3, -2, -1,  1,  2,  3,  4,  5,  6))
  expect_equal(at("T.on", 7),  c(-4, -3, -2, -1,  0,  2, -2, -1,  0,  1,  2))
  expect_equal(at("T.off", 7), c(NA, NA, NA, NA, NA,  0,  1,  2,  3, NA, NA))
})

test_that("event times count every period in the data", {
  d <- .dp_panel(.dp_spells, N = 34)
  for (gone in list(6, 1, 12, c(3, 9), 6:7, c(1, 5, 11, 12))) {
    for (how in c("untreated", "all", "rows")) {
      e <- .dp_lose(d, gone, how)
      if (length(unique(e$t)) < 12) next
      info <- paste(how, "gone in", paste(gone, collapse = ", "))
      .dp_agrees(.dp_fit(e), .dp_expect(e), info)
      if (how == "rows") next
      .dp_agrees(.dp_fit(e, na.rm = TRUE), .dp_expect(e, na.rm = TRUE), paste(info, "na.rm"))
    }
  }
})

test_that("dropped periods with other outcomes missing and other rows absent", {
  d <- .dp_panel(.dp_spells, N = 34, seed = 2)
  for (seed in 1:3) {
    set.seed(seed)
    e <- .dp_lose(d, 6)
    e$Y[sample(nrow(e), 30)] <- NA
    e <- e[-sample(nrow(e), 30), ]
    .dp_agrees(.dp_fit(e), .dp_expect(e), paste("seed", seed))
    .dp_agrees(.dp_fit(e, na.rm = TRUE), .dp_expect(e, na.rm = TRUE), paste("na.rm, seed", seed))
  }
})

test_that("a factor as time index counts the same periods", {
  d <- .dp_panel(.dp_spells, N = 34)
  e <- .dp_lose(d, 6:7)
  f <- .dp_fit(e)
  e$time <- factor(letters[c(3, 1, 9, 4, 12, 6, 2, 8, 10, 5, 7, 11)][e$t],
                   levels = letters[c(3, 1, 9, 4, 12, 6, 2, 8, 10, 5, 7, 11)])
  g <- .dp_fit(e)
  expect_equal(as.character(g$periods.all), levels(e$time))
  expect_equal(as.character(g$rawtime), levels(e$time)[-(6:7)])
  for (v in c("T.on", "T.off", "att", "att.off")) {
    expect_equal(unname(g[[v]]), unname(f[[v]]), tolerance = 1e-10, info = v)
  }
  expect_equal(g$time, f$time)
})

test_that("every method has the same event times", {
  settings <- list(ife = list(r = 1), mc = list(lambda = 0.1), cfe = list(r = 1),
                   gsynth = list(r = 1))
  for (reversals in c(FALSE, TRUE)) {
    d <- if (reversals) list(8:9, 7:8, 9:10, 7:12, 8, 9:12) else list(9:12, 8:12, 10:12, 7:12)
    d <- .dp_expect(.dp_lose(.dp_panel(d, N = 20), 8))
    for (m in names(settings)) {
      ## gsynth is for a treatment that stays on
      if (reversals && m == "gsynth") next
      info <- paste(m, "reversals", reversals)
      f <- suppressMessages(do.call(fect, c(
        list(Y ~ D, data = d, index = c("id", "time"), method = m, force = "two-way",
             CV = FALSE, parallel = FALSE), settings[[m]])))
      expect_equal(f$periods.all, .dp_years, info = info)
      expect_equal(.dp_cell(f, "T.on", d), d$on, info = info)
      expect_equal(.dp_cell(f, "T.off", d), d$off, info = info)
      want <- .dp_by(.dp_cell(f, "eff", d), d$on)
      expect_equal(as.numeric(f$time), want$s, info = info)
      expect_equal(as.numeric(f$att), want$att, tolerance = 1e-8, info = info)
    }
  }
})

## -- 2. what does not depend on event times -------------------------------------

test_that("cell effects, the average effect and the calendar table equal lm()", {
  d <- .dp_panel(.dp_spells, N = 34)
  for (gone in list(NULL, 6, c(3, 9), c(1, 12))) {
    e <- .dp_expect(.dp_lose(d, gone))
    info <- paste("gone:", paste(gone, collapse = ", "))
    f <- .dp_fit(e)
    g <- .dp_gap(e)
    k <- !is.na(g)
    expect_equal(.dp_cell(f, "eff", e)[k], g[k], tolerance = 1e-6, info = info)
    expect_equal(f$att.avg, mean(g[k & e$D == 1]), tolerance = 1e-6, info = info)
    want <- .dp_by(g, match(e$time, f$rawtime), e$D == 1)
    cal <- match(want$s, seq_along(f$rawtime))
    expect_equal(as.numeric(f$eff.calendar)[cal], want$att, tolerance = 1e-6, info = info)
    expect_equal(as.numeric(f$N.calendar)[cal], want$n, info = info)
  }
})

test_that("periods.all is there only when a period was dropped", {
  d <- .dp_panel(.dp_spells, N = 34)
  expect_null(.dp_fit(d)$periods.all)
  ## missing outcomes and absent rows, but no period without untreated outcomes
  set.seed(4)
  e <- d
  e$Y[sample(nrow(e), 40)] <- NA
  e <- e[-sample(nrow(e), 20), ]
  .dp_agrees(.dp_fit(e), .dp_expect(e))
  expect_null(.dp_fit(e, na.rm = TRUE)$periods.all)
  expect_equal(.dp_fit(.dp_lose(d, c(2, 6), "all"), na.rm = TRUE)$periods.all, .dp_years)
})

## -- 3. standard errors ---------------------------------------------------------

test_that("the bootstrap averages each draw by the same event times", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_spells, N = 34), 6))
  f <- .dp_boot(e, nboots = 12)
  g <- .dp_gap(e)
  .dp_table(f$est.att, .dp_by(g, e$on))
  .dp_table(f$est.att.off, .dp_by(g, e$off))
  seen <- !is.na(g)
  row <- matrix(NA_integer_, length(f$rawtime), length(f$id))
  row[cbind(match(e$time, f$rawtime), match(e$id, f$id))[seen, ]] <- which(seen)
  for (v in c("on", "off")) {
    draws <- vapply(seq_len(12), function(b) {
      k <- row[, as.integer(f$colnames.boot[[b]]), drop = FALSE]
      eff <- f$eff.boot[, seq_len(ncol(k)), b]
      s <- factor(e[[v]][k], sort(unique(e[[v]][seen])))
      as.numeric(tapply(as.numeric(eff), s, mean, na.rm = TRUE))
    }, numeric(length(unique(stats::na.omit(e[[v]][seen])))))
    se <- apply(draws, 1, stats::sd, na.rm = TRUE)
    tab <- if (v == "on") f$est.att else f$est.att.off
    expect_equal(unname(tab[, "S.E."]), se, tolerance = 1e-6, info = v)
  }
})

test_that("the jackknife leaves out units and keeps the event times", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_starts, N = 18), 6))
  f <- .dp_fit(e, se = TRUE, vartype = "jackknife", keep.sims = TRUE)
  want <- .dp_by(.dp_gap(e), e$on)
  .dp_table(f$est.att, want)
  out <- vapply(unique(e$id), function(u) {
    w <- .dp_by(.dp_gap(e, e$id != u), e$on, e$id != u)
    w$att[match(want$s, w$s)]
  }, numeric(nrow(want)))
  n <- ncol(out)
  se <- apply(out, 1, function(v) sqrt((n - 1) / n * sum((v - mean(v))^2)))
  expect_equal(unname(f$est.att[, "S.E."]), se, tolerance = 1e-6)
})

## -- 4. tests that hold periods out ---------------------------------------------

test_that("placebo periods are the event times asked for", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_spells, N = 34), 6))
  for (p in list(c(-2, 0), c(-1, 0), 0, c(-3, -1))) {
    held <- e$on %in% seq(p[1], p[length(p)])
    f <- .dp_boot(e, placeboTest = TRUE, placebo.period = p, nboots = 5)
    info <- paste("placebo", paste(p, collapse = ", "))
    g <- .dp_gap(e, !held)
    expect_equal(as.numeric(f$est.placebo[1, 1]), mean(g[held], na.rm = TRUE),
                 tolerance = 1e-6, info = info)
    ## a unit with all its untreated periods held out leaves the fit
    expect_equal(sum(f$obs.missing == 5), sum(held & !is.na(g)), info = info)
    .dp_table(f$est.att, .dp_by(g, e$on), info)
  }
})

test_that("carryover periods are counted from the end of treatment", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_spells, N = 34), 6))
  for (p in list(c(1, 2), 1, c(2, 3))) {
    held <- e$off %in% seq(p[1], p[length(p)])
    f <- .dp_boot(e, carryoverTest = TRUE, carryover.period = p, nboots = 5)
    info <- paste("carryover", paste(p, collapse = ", "))
    g <- .dp_gap(e, !held)
    expect_equal(as.numeric(f$est.carryover[1, 1]), mean(g[held], na.rm = TRUE),
                 tolerance = 1e-6, info = info)
    expect_equal(sum(f$obs.missing == 5), sum(held & !is.na(g)), info = info)
    .dp_table(f$est.att.off, .dp_by(g, e$off), info)
  }
})

test_that("a test of one period without an outcome stops and names the period", {
  d <- .dp_panel(rep(list(6:8), 6), N = 24, noise = 0.3)
  treated <- d$D == 1 | d$i <= 6
  for (how in c("untreated", "all", "treated units")) {
    lose <- function(t) {
      if (how != "treated units") return(.dp_lose(d, t, how))
      d$Y[d$t == t & treated] <- NA
      d
    }
    for (s in c(0, -2)) {
      expect_error(.dp_boot(lose(5 + s), placeboTest = TRUE, placebo.period = s, nboots = 5),
                   paste0("no outcome is observed at event time ", s, "\\."), info = how)
    }
    for (s in 1:2) {
      expect_error(.dp_boot(lose(8 + s), carryoverTest = TRUE, carryover.period = s, nboots = 5),
                   paste("no outcome is observed in period", s, "after treatment"), info = how)
    }
    ## the next period works
    e <- .dp_expect(lose(5))
    held <- e$on %in% -1
    f <- .dp_boot(e, placeboTest = TRUE, placebo.period = -1, nboots = 5)
    expect_equal(as.numeric(f$est.placebo[1, 1]), mean(.dp_gap(e, !held)[held]),
                 tolerance = 1e-6, info = how)
  }
})

test_that("leaving out one pre-treatment period at a time", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_starts), 6))
  f <- .dp_boot(e, loo = TRUE, nboots = 5)
  pre <- .dp_by(.dp_gap(e), e$on, e$on <= 0)
  pre$att <- vapply(pre$s, function(s) {
    mean(.dp_gap(e, !e$on %in% s)[e$on %in% s], na.rm = TRUE)
  }, 0)
  .dp_table(f$pre.est.att, pre)
})

test_that("double leave-one-out estimates sit at the right event times", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_starts, N = 24), 6))
  z <- e[e$kept, ]
  start <- vapply(split(e, e$i), function(u) c(u$t[u$D == 1], Inf)[1], 0)
  y <- tapply(z$Y, list(z$i, z$t), mean)
  t <- as.numeric(colnames(y))
  for (adjust in c(FALSE, TRUE)) {
    ## a cohort against the units that start later or never: the difference in one
    ## pre-treatment period, minus its mean over the other ones (or over all)
    parts <- lapply(5:8, function(g) {
      pre <- t < g
      a <- colMeans(y[start == g, pre]) - colMeans(y[start > g, pre])
      v <- a - if (adjust) mean(a) else (sum(a) - a) / (length(a) - 1)
      data.frame(s = t[pre] - g + 1, v = v, n = sum(start == g))
    })
    p <- do.call(rbind, parts)
    want <- data.frame(s = sort(unique(p$s)),
                       att = as.numeric(tapply(p$v * p$n, p$s, sum) / tapply(p$n, p$s, sum)),
                       n = as.numeric(tapply(p$n, p$s, sum)))
    f <- .dp_boot(e, dloo = TRUE, dloo.adjust = adjust, nboots = 5)
    .dp_table(f$pre.est.att, want, paste("dloo.adjust", adjust))
  }
})

## -- 5. a balanced window -------------------------------------------------------

test_that("balance.period takes the units whose event times cover the window", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_starts), 6))
  g <- .dp_gap(e)
  start <- vapply(split(e, e$i), function(u) c(u$t[u$D == 1], NA)[1], 0)
  for (w in list(c(0, 3), c(-3, 1), c(0, 1))) {
    in.window <- e$on %in% seq(w[1], w[2])
    first <- start + w[1] - 1
    last <- start + w[2] - 1
    covered <- which(first >= 1 & last <= 12)
    seen <- which(first >= 1 & last <= 12 & !(first <= 6 & last >= 6))
    expect_gt(length(covered), length(seen))
    for (fill in c(FALSE, TRUE)) {
      info <- paste(w[1], "to", w[2], "fill.missing", fill)
      want <- .dp_by(g, e$on, in.window & e$i %in% if (fill) covered else seen)
      f <- .dp_boot(e, balance.period = w, fill.missing = fill, nboots = 5)
      expect_equal(as.numeric(f$balance.time), want$s, info = info)
      expect_equal(as.numeric(f$balance.att), want$att, tolerance = 1e-6, info = info)
      expect_equal(as.numeric(f$balance.count), want$n, info = info)
      .dp_table(f$est.balance.att, want, info)
      post <- want$s > 0
      expect_equal(f$balance.avg.att, stats::weighted.mean(want$att[post], want$n[post]),
                   tolerance = 1e-6, info = info)
    }
  }
  ## every unit's window from -1 to 2 has the dropped period in it
  expect_error(.dp_boot(e, balance.period = c(-1, 2)), "No Balanced Sample")
})

## -- 6. estimands ---------------------------------------------------------------

test_that("estimand(), effect() and imputed_outcomes() use the event times of the fit", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_starts), 6))
  g <- .dp_gap(e)
  f <- .dp_boot(e)
  by.time <- .dp_by(g, e$on)
  post <- by.time[by.time$s > 0, ]
  expect_equal(post$s, 1:8)

  a <- estimand(f, "att", "event.time")
  expect_equal(a$event.time, by.time$s)
  expect_equal(a$estimate, by.time$att, tolerance = 1e-6)
  expect_equal(a$n_cells, by.time$n)

  cum <- suppressWarnings(estimand(f, "att.cumu", "event.time"))
  expect_equal(cum$event.time, 1:8)
  expect_equal(cum$estimate, cumsum(post$att), tolerance = 1e-6)
  for (cumu in c(TRUE, FALSE)) {
    x <- suppressMessages(effect(f, cumu = cumu))$effect.est.att
    expect_equal(as.numeric(rownames(x)), post$s)
    expect_equal(unname(x[, 1]), if (cumu) cumsum(post$att) else post$att, tolerance = 1e-6)
  }

  io <- imputed_outcomes(f)
  row <- match(paste(io$id, io$time), paste(e$id, e$time))
  expect_setequal(row, which(e$D == 1 & e$kept))
  expect_equal(io$event.time, e$on[row], ignore_attr = TRUE)
  expect_equal(io$eff, g[row], tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("a unit's cohort is the period its treatment starts, also a dropped one", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_starts), 6))
  g <- .dp_gap(e)
  f <- .dp_boot(e)
  cohort <- .dp_years[rep(5:8, c(4, 2, 3, 3))[e$i]]
  want <- .dp_by(g, cohort, e$D == 1)
  expect_equal(want$s, .dp_years[5:8])
  a <- estimand(f, "att", "cohort")
  expect_equal(a$cohort, want$s)
  expect_equal(a$estimate, want$att, tolerance = 1e-6)
  expect_equal(a$n_cells, want$n)
  io <- imputed_outcomes(f)
  expect_equal(io$cohort, cohort[match(paste(io$id, io$time), paste(e$id, e$time))])
})

test_that("imputed_outcomes() gives cohorts as numbers when no period is dropped", {
  d <- .dp_panel(.dp_starts)
  cohort <- .dp_years[rep(5:8, c(4, 2, 3, 3))]
  for (type in c("double", "integer", "character")) {
    e <- d
    e$time <- as.vector(e$time, type)
    for (se in c(FALSE, TRUE)) {
      f <- if (se) .dp_boot(e, nboots = 3) else .dp_fit(e, keep.sims = TRUE)
      expect_null(f$periods.all)
      io <- imputed_outcomes(f)
      expect_identical(typeof(io$cohort), "double", info = type)
      expect_null(attributes(io$cohort), info = type)
      expect_identical(io$cohort, cohort[match(io$id, unique(d$id))], info = type)
    }
  }
})

test_that("group tables use the event times of the fit", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_spells, N = 34), 6))
  e$g <- ifelse(e$i %% 2 == 0, "a", "b")
  g <- .dp_gap(e)
  f <- .dp_boot(e, group = "g", nboots = 5)
  for (v in c("a", "b")) {
    on <- .dp_by(g, e$on, e$g == v)
    off <- .dp_by(g, e$off, e$g == v)
    got <- f$group.output[[v]]
    expect_equal(as.numeric(got$time.on), on$s, info = v)
    expect_equal(as.numeric(got$att.on), on$att, tolerance = 1e-6, info = v)
    expect_equal(as.numeric(got$count.on), on$n, info = v)
    expect_equal(as.numeric(got$time.off), off$s, info = v)
    expect_equal(as.numeric(got$att.off), off$att, tolerance = 1e-6, info = v)
    .dp_table(f$est.group.output[[v]]$att.on, on, v)
  }
})

test_that("fect_moderate() on such a fit has the same event times", {
  e <- .dp_expect(.dp_lose(.dp_panel(.dp_starts), 6))
  e$M <- as.integer(e$i %% 2 == 0)
  ## period effects of each moderator group: a fit for each group
  g <- rep(NA_real_, nrow(e))
  for (m in 0:1) g[e$M == m] <- .dp_gap(e[e$M == m, ])
  f <- .dp_fit(e, moderator = "M")
  expect_equal(.dp_cell(f, "T.on", e), e$on)
  all <- .dp_by(g, e$on)
  expect_equal(as.numeric(f$time), all$s)
  expect_equal(as.numeric(f$att), all$att, tolerance = 1e-6)
  r <- suppressMessages(fect_moderate(f, nboots = 0, heldout = FALSE))$by.time
  r <- r[r$term == "contrast", ]
  one <- .dp_by(g, e$on, e$M == 1 & e$D == 1)
  two <- .dp_by(g, e$on, e$M == 0 & e$D == 1)
  both <- intersect(one$s, two$s)
  expect_true(all(1:7 %in% both))
  expect_equal(r$estimate[match(both, r$event.time)],
               one$att[match(both, one$s)] - two$att[match(both, two$s)], tolerance = 1e-6)
})

## -- 7. cumulative effects ------------------------------------------------------

## The panels of this section, with event times up to 5: `gap` has no estimate. Either
## all treated units start in period 6 and one period is dropped, or no treated unit has
## an outcome at that event time, and no period is dropped.
.dp_gap_at <- function(gap, reason = "dropped") {
  starts <- if (reason == "dropped") rep(list(6:10), 6) else rep(list(6:10, 7:10), c(4, 2))
  d <- .dp_panel(starts, N = 24, TT = 10, noise = 0.3, seed = 3)
  if (reason == "dropped") return(.dp_lose(d, gap + 5))
  s <- .dp_expect(d)$on
  d$Y[which(s == gap | (d$i == 1 & s == gap + 1) | (d$i == 5 & s == 2))] <- NA
  d
}

## The running sum of the effects by event time from the first one in the window, or the
## count-weighted version; NA from the first event time without an estimate on.
.dp_cumulate <- function(by, window, weighted = FALSE) {
  by <- by[match(seq(window[1], window[2]), by$s), ]
  a <- cumsum(by$att)
  if (weighted) a <- seq_along(a) * cumsum(by$n * by$att) / cumsum(by$n)
  a
}

.dp_quiet <- function(x) suppressWarnings(suppressMessages(x))

## att.cumu() and estimand(, "att.cumu", "overall") against the table by event time.
.dp_check_cumu <- function(f, by, gap, windows, type = "on", info = NULL) {
  names.gap <- paste0("no estimate at event time ", gap)
  for (w in windows) for (weighted in c(FALSE, TRUE)) {
    tag <- paste(info, "window", w[1], "to", w[2], "weighted", weighted)
    want <- .dp_cumulate(by, w, weighted)
    said <- capture_messages(a <- att.cumu(f, period = w, weighted = weighted, type = type))
    holds <- gap >= w[1] && gap <= w[2]
    expect_identical(any(grepl(names.gap, said)), holds, info = tag)
    expect_equal(unname(a[, "end"]), seq(w[1], w[2]), info = tag)
    expect_true(all(a[, "start"] == w[1]), info = tag)
    expect_equal(unname(a[, "catt"]), want, tolerance = 1e-6, info = tag)
    for (v in intersect(c("S.E.", "CI.lower", "CI.upper", "p.value"), colnames(a))) {
      expect_equal(unname(is.na(a[, v])), is.na(want), info = paste(tag, v))
    }
    if (weighted || type == "off") next
    r <- .dp_quiet(estimand(f, "att.cumu", "overall", window = w))
    expect_equal(r$estimate, want[length(want)], tolerance = 1e-6, info = tag)
    if ("S.E." %in% colnames(a)) {
      expect_equal(c(r$se, r$ci.lo, r$ci.hi),
                   unname(a[nrow(a), c("S.E.", "CI.lower", "CI.upper")]), info = tag)
    } else {
      expect_true(all(is.na(c(r$se, r$ci.lo, r$ci.hi))), info = tag)
    }
  }
}

test_that("cumulative effects are NA from the first event time without an estimate on", {
  windows <- list(c(1, 5), c(1, 2), c(2, 4), c(4, 5), c(3, 3), c(-1, 4), c(1, 1))
  for (reason in c("dropped", "treated outcomes missing")) {
    for (gap in c(3, 1)) {
      e <- .dp_expect(.dp_gap_at(gap, reason))
      by <- .dp_by(.dp_gap(e), e$on)
      expect_equal(setdiff(1:5, by$s), gap)
      info <- paste(reason, "gap", gap)
      .dp_check_cumu(.dp_fit(e), by, gap, windows, info = paste(info, "no SE"))
      f <- .dp_boot(e, nboots = 8)
      .dp_check_cumu(f, by, gap, windows, info = paste(info, "bootstrap"))
      ## the default window runs over all event times
      expect_equal(unname(.dp_quiet(att.cumu(f))[, "catt"]), .dp_cumulate(by, c(1, 5)),
                   tolerance = 1e-6, info = info)
    }
  }
  expect_true(is.na(.dp_quiet(estimand(.dp_boot(.dp_gap_at(3), nboots = 5), "att.cumu",
                                       "overall"))$estimate))
})

test_that("without a window the overall cumulative effect starts at event time 1", {
  for (reason in c("dropped", "treated outcomes missing")) {
    f <- .dp_boot(.dp_gap_at(1, reason), nboots = 5)
    expect_true(all(is.na(.dp_quiet(estimand(f, "att.cumu", "event.time"))$estimate)))
    r <- .dp_quiet(estimand(f, "att.cumu", "overall"))
    expect_true(all(is.na(r[, c("estimate", "se", "ci.lo", "ci.hi")])), info = reason)
  }
})

test_that("a window past the event times of the fit is cut, with a message", {
  ## treated in periods 6 to 10: event times -4 to 5, or to 4 without period 10
  for (last in 4:5) {
    d <- if (last == 4) .dp_gap_at(5) else .dp_panel(rep(list(6:10), 6), N = 24, TT = 10)
    e <- .dp_expect(d)
    by <- .dp_by(.dp_gap(e), e$on)
    expect_equal(range(by$s), c(-4, last))
    cut <- function(from, to) {
      paste0("The fit has event times from -4 to ", last,
             ", so the cumulative ATT is summed from ", from, " to ", to, ".")
    }
    for (f in list(.dp_fit(e), .dp_boot(e, nboots = 5))) {
      ## a window, and the range that is summed
      for (w in list(list(c(1, last + 1), c(1, last)), list(c(2, 9), c(2, last)),
                     list(c(-7, 2), c(-4, 2)), list(c(-7, 9), c(-4, last)),
                     list(c(1, last), NULL), list(c(1, 2), NULL), list(c(-4, last), NULL),
                     list(NULL, NULL))) {
        asked <- w[[1]]
        info <- paste("last", last, "window", paste(asked, collapse = " to "))
        used <- if (!is.null(w[[2]])) w[[2]] else if (is.null(asked)) c(1, last) else asked
        want <- .dp_cumulate(by, used)
        said <- list(
          capture_messages(a <- att.cumu(f, period = asked)),
          capture_messages(r <- suppressWarnings(
            estimand(f, "att.cumu", "overall", window = asked)))
        )
        expect_equal(unname(a[, "end"]), seq(used[1], used[2]), info = info)
        expect_equal(unname(a[, "catt"]), want, tolerance = 1e-6, info = info)
        expect_equal(r$estimate, want[length(want)], tolerance = 1e-6, info = info)
        for (m in said) {
          if (is.null(w[[2]])) {
            expect_false(any(grepl("The fit has event times", m)), info = info)
          } else {
            expect_equal(sum(grepl(cut(used[1], used[2]), m, fixed = TRUE)), 1L, info = info)
          }
        }
      }
    }
  }
})

test_that("a window without an event time of the fit stops", {
  stops <- function(f, w, range, ...) {
    m <- paste("The window from", w[1], "to", w[2],
               "holds no event time of the fit, which has", range)
    info <- paste("window", w[1], "to", w[2])
    for (weighted in c(FALSE, TRUE)) {
      expect_error(.dp_quiet(att.cumu(f, period = w, weighted = weighted, ...)), m,
                   fixed = TRUE, info = info)
    }
    if (!length(list(...))) {
      expect_error(.dp_quiet(estimand(f, "att.cumu", "overall", window = w)), m,
                   fixed = TRUE, info = info)
    }
  }
  on <- .dp_panel(rep(list(6:10), 6), N = 24, TT = 10)
  off <- .dp_panel(rep(list(3:5), 6), N = 24, TT = 10)
  for (fit in list(.dp_fit, function(d) .dp_boot(d, nboots = 5))) {
    f <- fit(on)
    for (w in list(c(6, 9), c(6, 6), c(-9, -6), c(-5, -5))) stops(f, w, "-4 to 5.")
    ## without the last period, event time 5 is gone too
    f <- fit(.dp_lose(on, 10))
    for (w in list(c(5, 5), c(5, 9), c(-9, -5))) stops(f, w, "-4 to 4.")
    f <- fit(off)
    for (w in list(c(6, 9), c(-9, -3))) stops(f, w, "-2 to 5.", type = "off")
  }
})

test_that("cumulative effects agree with effect() and with the table by event time", {
  for (gap in c(3, 1)) {
    e <- .dp_expect(.dp_gap_at(gap))
    by <- .dp_by(.dp_gap(e), e$on)
    fits <- list(bootstrap = .dp_boot(e, nboots = 8),
                 jackknife = .dp_fit(e, se = TRUE, vartype = "jackknife", keep.sims = TRUE),
                 parametric = .dp_fit(e, method = "gsynth", r = 0, se = TRUE, nboots = 20,
                                      vartype = "parametric", keep.sims = TRUE, seed = 1))
    for (nm in names(fits)) {
      f <- fits[[nm]]
      info <- paste(nm, "gap", gap)
      for (w in list(c(1, 5), c(2, 5), c(4, 5))) {
        a <- .dp_quiet(att.cumu(f, period = w))[, c("catt", "S.E.", "CI.lower", "CI.upper")]
        x <- .dp_quiet(effect(f, period = w))$effect.est.att
        expect_equal(as.numeric(rownames(x)), seq(w[1], w[2]), info = info)
        expect_equal(unname(x[, 1:4]), unname(a), tolerance = 1e-8, info = info)
        if (nm != "parametric") {
          expect_equal(unname(a[, 1]), .dp_cumulate(by, w), tolerance = 1e-6, info = info)
        }
      }
      a <- .dp_quiet(att.cumu(f))
      x <- .dp_quiet(estimand(f, "att.cumu", "event.time", vartype = nm))
      expect_equal(x$event.time, 1:5, info = info)
      expect_equal(x$estimate, unname(a[, "catt"]), tolerance = 1e-8, info = info)
      expect_equal(x$se, unname(a[, "S.E."]), tolerance = 1e-8, info = info)
      ## one period at a time, only the gap is missing
      x <- .dp_quiet(effect(f, cumu = FALSE))$effect.est.att
      expect_equal(unname(which(is.na(x[, 1]))), gap, info = info)
      expect_equal(unname(x[-gap, 1]), unname(f$att[f$time > 0]), tolerance = 1e-8, info = info)
    }
  }
})

test_that("cumulative effects after treatment ends", {
  d <- .dp_panel(rep(list(3:5, 4:5), c(4, 2)), N = 24, TT = 10, noise = 0.3, seed = 3)
  for (gap in c(3, 1)) {
    e <- .dp_expect(.dp_lose(d, gap + 5, "all"))
    by <- .dp_by(.dp_gap(e), e$off)
    windows <- list(c(1, 5), c(1, 2), c(2, 4), c(4, 5), c(3, 3))
    .dp_check_cumu(.dp_fit(e), by, gap, windows, "off", paste("off, gap", gap))
    .dp_check_cumu(.dp_boot(e, nboots = 8), by, gap, windows, "off", paste("off, SE, gap", gap))
  }
})

## -- 8. the counterfactual plot -------------------------------------------------

## The two lines of the plot (observed and predicted), the vertical line and the band
## in the color of the predicted line.
.dp_drawn <- function(f, ...) {
  b <- ggplot2::ggplot_build(.dp_quiet(plot(f, type = "counterfactual", ...)))
  geom <- vapply(b$plot$layers, function(l) class(l$geom)[1], "")
  z <- b$data[[which(geom == "GeomLine")[1]]]
  y <- z[z$linetype == "solid", ]
  ct <- z[z$linetype != "solid", ]
  band <- Filter(function(r) r$fill[1] == ct$colour[1], b$data[geom == "GeomRibbon"])
  list(x = y$x, y = y$y, ct = ct$y[match(y$x, ct$x)], gap = y$y - ct$y[match(y$x, ct$x)],
       at = b$data[[which(geom == "GeomVline")[1]]]$xintercept,
       band = if (length(band)) band[[1]])
}

test_that("with several treatment dates the plot shows est.att at each event time", {
  dates <- list("one date in the dropped period" = .dp_starts,
                "two dates, one of them dropped" = rep(list(6:12, 7:12), c(3, 3)),
                "no date in the dropped period" = rep(list(7:12, 9:12), c(3, 3)))
  for (nm in names(dates)) {
    e <- .dp_expect(.dp_lose(.dp_panel(dates[[nm]]), 6))
    fits <- list(plain = .dp_fit(e), bootstrap = .dp_boot(e, nboots = 6),
                 parametric = .dp_fit(e, method = "gsynth", r = 0, se = TRUE, nboots = 20,
                                      vartype = "parametric", seed = 1))
    for (type in names(fits)) {
      f <- fits[[type]]
      info <- paste(nm, type)
      a <- .dp_drawn(f, proportion = 0)
      g <- if (type == "parametric") .dp_cell(f, "eff", e) else .dp_gap(e)
      want <- .dp_by(g, e$on)
      expect_equal(a$x, want$s, info = info)
      expect_equal(a$gap, want$att, tolerance = 1e-6, info = info)
      expect_equal(a$gap, as.numeric(f$att), tolerance = 1e-6, info = info)
      if (type != "plain") {
        expect_equal(a$gap, unname(f$est.att[, "ATT"]), tolerance = 1e-6, info = info)
      }
      seen <- .dp_by(ifelse(is.na(g), NA, e$Y), e$on)
      expect_equal(a$y, seen$att, tolerance = 1e-6, info = info)
      ## treatment starts between event times 0 and 1
      expect_true(a$at > 0 && a$at < 1, info = info)
    }
  }
})

test_that("with one treatment date the vertical line is before the dropped first period", {
  for (start in 4:9) {
    d <- .dp_panel(rep(list(start:10), 6), N = 24, TT = 10, noise = 0.3, seed = 3)
    info <- paste("start", start)
    f <- .dp_fit(.dp_lose(d, start))
    a <- .dp_drawn(f)
    expect_equal(a$x, .dp_years[setdiff(1:10, start)], info = info)
    expect_equal(a$gap, as.numeric(f$att), tolerance = 1e-6, info = info)
    ## after the last period before treatment, before the first one of treatment
    expect_true(a$at > .dp_years[start - 1] && a$at < .dp_years[start], info = info)
    ## as in the panel with that period
    expect_equal(a$at, .dp_drawn(.dp_fit(d))$at, info = info)
  }
})

test_that("with a Date or factor index the plot counts the fitted periods", {
  d <- .dp_panel(rep(list(6:12), 3), N = 20)
  labels <- letters[c(3, 1, 9, 4, 12, 6, 2, 8, 10, 5, 7, 11)]
  index <- list(Date = as.Date(paste0(d$time, "-03-01")),
                factor = factor(labels[d$t], levels = labels))
  ## no period dropped; before, right before, at and after the start; several
  for (gone in list(NULL, 3, 1, 5, 6, 9, c(3, 6), 5:6, c(2, 9))) {
    kept <- setdiff(1:12, gone)
    e <- .dp_expect(.dp_lose(d, gone))
    g <- .dp_gap(e)
    for (type in names(index)) {
      z <- .dp_lose(d, gone)
      z$time <- index[[type]]
      f <- .dp_fit(z)
      for (units in list(1:3, 2)) {
        info <- paste(type, "gone", paste(gone, collapse = ", "), "units", length(units))
        a <- if (length(units) > 1) .dp_drawn(f) else .dp_drawn(f, id = d$id[d$i == units][1])
        own <- e$i %in% units & e$kept
        expect_equal(as.numeric(a$x), as.numeric(seq_along(kept)), info = info)
        expect_equal(a$y, .dp_by(e$Y, e$t, own)$att, tolerance = 1e-6, info = info)
        expect_equal(a$gap, .dp_by(g, e$t, own)$att, tolerance = 1e-6, info = info)
        ## half a step before the first treated period that is left
        expect_equal(as.numeric(a$at), match(TRUE, kept >= 6) - 0.5, info = info)
      }
    }
  }
})

test_that("with one treatment date the bands are drawn at their own periods", {
  for (treated in c(1, 3)) {
    d <- .dp_panel(rep(list(6:12), treated), N = 20)
    for (years in c(FALSE, TRUE)) {
      if (!years) d$time <- d$t else d$time <- .dp_years[d$t]
      for (gone in list(3, 6, c(2, 9))) {
        info <- paste(treated, "treated, years", years, "gone", paste(gone, collapse = ", "))
        e <- .dp_expect(.dp_lose(d, gone))
        f <- if (treated == 1) expect_one_treated(.dp_boot(e, nboots = 30)) else .dp_boot(e, nboots = 30)
        periods <- sort(unique(e$time[e$kept]))
        own <- e$i <= treated & e$kept
        seen <- .dp_by(e$Y, e$time, own)$att
        predicted <- .dp_by(e$Y - .dp_gap(e), e$time, own)$att
        expect_equal(as.numeric(f$Y.avg$period), periods, info = info)
        ## these are averages over the draws: near the values of the same period
        expect_lt(max(abs(f$Y.avg$treated - seen)), 0.2)
        expect_lt(max(abs(f$Y.avg$counterfactual - predicted)), 0.2)
        a <- .dp_drawn(f)
        expect_equal(as.numeric(a$x), periods, info = info)
        expect_equal(a$ct, predicted, tolerance = 1e-6, info = info)
        expect_equal(as.numeric(a$band$x), periods, info = info)
        expect_true(all(a$band$ymin < predicted & predicted < a$band$ymax), info = info)
      }
    }
  }
})

## -- 9. conformal intervals -----------------------------------------------------

## The tables by unit and by event time against the panel and against each other.
.dp_conformal <- function(f, e, info) {
  u <- f$conformal$unit
  row <- match(paste(u$unit, u$time), paste(e$id, e$time))
  expect_setequal(row, which(e$D == 1 & e$kept & !is.na(e$Y)))
  expect_equal(as.numeric(u$event.time), e$on[row], info = info)
  expect_equal(.dp_cell(f, "T.on", e), e$on, info = info)
  want <- .dp_by(.dp_cell(f, "eff", e), e$on, !is.na(e$Y))
  expect_equal(as.numeric(rownames(f$est.att)), want$s, info = info)
  post <- want$s > 0
  .dp_table(f$est.att[post, , drop = FALSE], want[post, ], info)
}

test_that("conformal intervals sit at the right event times", {
  d <- .dp_panel(list(7:10, 8:10, 6:10), N = 23, TT = 10, noise = 0.3, seed = 3)
  e <- .dp_expect(.dp_lose(d, 8))
  for (m in c("fe", "ife", "gsynth")) {
    f <- .dp_fit(e, method = m, r = 0, se = TRUE, vartype = "conformal", conformal.diag = 2,
                 seed = 1)
    .dp_conformal(f, e, m)
    ## the diagnostic dates: the last two periods of the fit before treatment
    q <- f$conformal$diag$unit
    row <- match(paste(q$unit, q$time), paste(e$id, e$time))
    expect_equal(as.numeric(q$event.time), e$on[row], info = m)
    before <- which(e$D == 0 & e$kept & e$i <= 3)
    expect_setequal(row, unlist(lapply(split(before, e$i[before]), utils::tail, 2)))
    if (m == "fe") next
    ## est.att shows the held-out effects on these dates
    by <- .dp_by(as.numeric(q$eff), as.numeric(q$event.time))
    expect_equal(unname(f$est.att[as.character(by$s), "ATT"]), by$att, tolerance = 1e-6,
                 info = m)
    a <- f$conformal$att
    k <- a$event.time > 0
    expect_equal(as.numeric(a$event.time), as.numeric(rownames(f$est.att)), info = m)
    expect_true(all(is.finite(f$est.att[k, "p.value"])), info = m)
  }
})

test_that("one treated unit: est.att has the effect and interval of each date", {
  d <- .dp_panel(list(6:10), N = 22, TT = 10, noise = 0.3, seed = 4)
  e <- .dp_expect(.dp_lose(d, 8))
  for (m in c("fe", "ife", "gsynth")) {
    f <- .dp_fit(e, method = m, r = 0, se = TRUE, vartype = "conformal", seed = 1)
    .dp_conformal(f, e, m)
    u <- f$conformal$unit
    expect_equal(as.numeric(u$event.time), c(1, 2, 4, 5), info = m)
    a <- f$est.att[as.character(c(1, 2, 4, 5)), ]
    for (v in c("CI.lower", "CI.upper", "p.value")) {
      expect_equal(unname(a[, v]), as.numeric(u[[v]]), info = paste(m, v))
    }
  }
})

test_that("the relabeling test is reported by the same event times", {
  d <- .dp_panel(list(7:10, 8:10, 6:10), N = 23, TT = 10, noise = 0.3, seed = 3)
  e <- .dp_expect(.dp_lose(d, 8))
  for (m in c("ife", "gsynth")) {
    f <- .dp_fit(e, method = m, r = 0, se = TRUE, vartype = "conformal",
                 conformal.relabel = 10, seed = 1)
    want <- .dp_by(.dp_cell(f, "eff", e), e$on, e$D == 1)
    r <- f$conformal$relabel
    expect_equal(as.numeric(r$att$event.time), want$s, info = m)
    expect_equal(as.numeric(r$att$ATT), want$att, tolerance = 1e-6, info = m)
    expect_equal(dim(r$paths), c(nrow(want), 10L), info = m)
    expect_equal(as.numeric(rownames(r$paths)), want$s, info = m)
  }
})

test_that("full conformal intervals when the first treated outcomes are missing", {
  d <- .dp_panel(list(6:10), N = 22, TT = 10, noise = 0.3, seed = 4)
  full <- .dp_fit(d, se = TRUE, vartype = "conformal")
  for (first in list(6, 6:7)) {
    e <- d
    e$Y[e$i == 1 & e$t %in% first] <- NA
    e <- .dp_expect(e)
    info <- paste("missing:", length(first))
    f <- .dp_fit(e, se = TRUE, vartype = "conformal")
    expect_null(f$periods.all)
    .dp_conformal(f, e, info)
    ## the untreated cells are the same, so are the later effects and intervals
    s <- as.character(setdiff(1:5, first - 5))
    expect_equal(f$est.att[s, ], full$est.att[s, ], tolerance = 1e-6, info = info)
    expect_false(any(as.character(first - 5) %in% rownames(f$est.att)), info = info)
  }
  ## several treated units, one of them without its first outcome
  d <- .dp_panel(list(7:10, 8:10, 6:10), N = 23, TT = 10, noise = 0.3, seed = 3)
  d$Y[(d$i == 1 & d$t %in% 7:8) | (d$i == 2 & d$t == 8)] <- NA
  e <- .dp_expect(d)
  .dp_conformal(.dp_fit(e, se = TRUE, vartype = "conformal", conformal.diag = 1), e, "several")
})

## -- 10. sensitivity analysis ----------------------------------------------------

## All treated units start in period 7, so a dropped period p leaves no estimate at
## event time p - 6.
.dp_sens_fit <- function(gone, placebo = c(-4, 0)) {
  d <- .dp_panel(rep(list(7:11), 6), N = 24, TT = 11, noise = 0.3, seed = 3)
  .dp_boot(.dp_lose(d, gone), placeboTest = TRUE, placebo.period = placebo, nboots = 30)
}
.dp_sens <- function(f, ...) {
  fect_sens(f, Mbarvec = c(0, 0.5), Mvec = NULL, periodMbarvec = NULL, periodMvec = NULL,
            parallel = FALSE, ...)
}
.dp_sens_works <- function(f, ..., info = NULL) {
  a <- .dp_sens(f, ...)$sensitivity.rm$results
  expect_equal(nrow(a), 2L, info = info)
  expect_true(all(is.finite(a$lb) & is.finite(a$ub) & a$lb < a$ub), info = info)
}
## The error of fect_sens(), and the values it suggests for an argument (NULL if none).
.dp_sens_stops <- function(f, ...) tryCatch({
  .dp_sens(f, ...)
  "no error"
}, error = conditionMessage)
.dp_advice <- function(m, argument) {
  x <- regmatches(m, regexpr(paste0(argument, " = [-c0-9:(), ]*[0-9)]"), m))
  if (length(x)) eval(parse(text = sub(".* = ", "", x)))
}

test_that("fect_sens() stops at a gap after treatment, and its advice works", {
  skip_unless_honest_solvers()
  for (gap in 2:4) {
    f <- .dp_sens_fit(gap + 6)
    expect_equal(as.numeric(rownames(f$est.att)), setdiff(-5:5, gap))
    ## the default uses all event times
    for (post in list(NA, seq_len(gap), 1:5)) {
      m <- .dp_sens_stops(f, post.periods = post)
      expect_match(m, paste0("est.att has none at ", gap, "\\."))
      expect_equal(as.numeric(.dp_advice(m, "post.periods")), seq_len(gap - 1), info = m)
      expect_null(.dp_advice(m, "placebo.period"), info = m)
    }
    .dp_sens_works(f, post.periods = .dp_advice(m, "post.periods"), info = m)
  }
  expect_match(.dp_sens_stops(f, post.periods = 1:7), "est.att has none at 4, 6, 7\\.")
  ## nothing at 1: no event time to suggest
  m <- .dp_sens_stops(.dp_sens_fit(7))
  expect_match(m, "est.att has none at 1\\.")
  expect_null(.dp_advice(m, "post.periods"))
})

test_that("fect_sens() stops at a gap before treatment, and its advice works", {
  skip_unless_honest_solvers()
  ## the periods dropped, the event times without an estimate, the first one after them
  cases <- list(list(4, "-2", -1), list(3, "-3", -2), list(2, "-4", -3),
                list(c(2, 4), "-4, -2", -1), list(3:4, "-3, -2", -1))
  for (a in cases) {
    m <- .dp_sens_stops(.dp_sens_fit(a[[1]]))
    expect_match(m, paste0("est.att has none at ", a[[2]], "\\."))
    expect_equal(.dp_advice(m, "placebo.period"), c(a[[3]], 0), info = m)
    expect_null(.dp_advice(m, "post.periods"), info = m)
    .dp_sens_works(.dp_sens_fit(a[[1]], .dp_advice(m, "placebo.period")), info = m)
  }
  ## a gap on each side: one piece of advice after the other
  m <- .dp_sens_stops(.dp_sens_fit(c(4, 9)))
  expect_match(m, "est.att has none at -2, 3\\.")
  f <- .dp_sens_fit(c(4, 9), .dp_advice(m, "placebo.period"))
  .dp_sens_works(f, post.periods = .dp_advice(.dp_sens_stops(f), "post.periods"))
})

test_that("fect_sens() cannot do without the last two periods before treatment", {
  skip_unless_honest_solvers()
  for (a in list(list(6, "0"), list(5, "-1"), list(5:6, "-1, 0"), list(c(3, 5), "-3, -1"))) {
    f <- .dp_sens_fit(a[[1]])
    for (post in list(NA, 1:2)) {
      m <- .dp_sens_stops(f, post.periods = post)
      expect_match(m, paste0("est.att has none at ", a[[2]], "\\."))
      expect_match(m, "cannot use this fit.*last two periods before treatment")
      expect_no_match(m, "placebo.period|post.periods")
    }
  }
})

## -- 11. carryover.rm -----------------------------------------------------------

## Periods of the data since the unit was last treated, at its untreated rows (NA before
## its first treated period). Where a unit has no row, it keeps the treatment of its
## last row.
.dp_since <- function(e) {
  periods <- sort(unique(e$time))
  since <- rep(NA_real_, nrow(e))
  for (rows in split(seq_len(nrow(e)), e$id)) {
    D <- e$D[rows][match(periods, e$time[rows])]
    for (p in seq_along(D)[-1]) if (is.na(D[p])) D[p] <- D[p - 1]
    treated <- which(D == 1)
    for (j in rows[e$D[rows] == 0]) {
      before <- treated[treated < match(e$time[j], periods)]
      if (length(before)) since[j] <- match(e$time[j], periods) - max(before)
    }
  }
  since
}

## T.off of a fit with carryover.rm = k: it counts from the end of the k periods, so that
## a spell and its window are one stretch. An absent row right after the window is
## outside it.
.dp_off_after <- function(e, k) {
  periods <- sort(unique(e$time))
  off <- rep(NA_real_, nrow(e))
  for (rows in split(which(!is.na(e$on) | !is.na(e$off)), e$id[!is.na(e$on) | !is.na(e$off)])) {
    unit <- which(e$id == e$id[rows[1]])
    D <- e$D[unit][match(periods, e$time[unit])]
    for (p in seq_along(D)[-1]) if (is.na(D[p])) D[p] <- D[p - 1]
    for (p in which(D == 1)) D[intersect(p + seq_len(k), seq_along(D))] <- 1
    known <- which(!is.na(D))
    off[unit] <- .dp_count(D[known])[match(e$time[unit], periods[known]), "off"]
  }
  ifelse(e$kept, off, NA)
}

## carryover.rm = k against the calculation by hand: the cells removed, the average
## effect and the effects by event time without them in the fit, and the mean gap of
## all cells removed (carry.att) by period since treatment ended. `data` is what fect()
## gets: `e`, or the same panel with a covariate that is missing where `e` has no outcome.
.dp_removed <- function(e, k, info = NULL, data = e, formula = Y ~ D) {
  since <- .dp_since(e)
  out <- since %in% seq_len(k)
  f <- .dp_fit(data, carryover.rm = k, formula = formula)
  mark <- f$obs.missing[cbind(match(as.character(e$time), rownames(f$obs.missing)),
                              match(as.character(e$id), colnames(f$obs.missing)))]
  g <- .dp_gap(e, !out, x = "X" %in% all.vars(formula))
  ## a unit without an untreated outcome outside the window leaves the fit
  e$on[!e$id %in% e$id[!is.na(g)]] <- NA
  e$off[!e$id %in% e$id[!is.na(g)]] <- NA
  off <- .dp_off_after(e, k)
  expect_equal(.dp_cell(f, "T.off", e)[e$kept], off[e$kept], info = info)
  want <- .dp_by(g, off)
  expect_equal(as.numeric(f$time.off), want$s, info = info)
  expect_equal(as.numeric(f$att.off), want$att, tolerance = 1e-6, info = info)
  expect_equal(which(mark %in% 6), unname(which(out & !is.na(g))), info = info)
  expect_equal(f$att.avg, mean(g[e$D == 1], na.rm = TRUE), tolerance = 1e-6, info = info)
  expect_equal(.dp_cell(f, "T.on", e)[e$D == 1], e$on[e$D == 1], info = info)
  ## no event times at all for a unit without a treated row in the periods kept
  none <- !e$id %in% e$id[e$D == 1 & e$kept]
  expect_true(all(is.na(c(.dp_cell(f, "T.on", e)[none], .dp_cell(f, "T.off", e)[none]))),
              info = info)
  want <- .dp_by(g, e$on, e$D == 1)
  post <- f$time > 0
  expect_equal(as.numeric(f$time[post]), want$s, info = info)
  expect_equal(as.numeric(f$att[post]), want$att, tolerance = 1e-6, info = info)
  want <- .dp_by(g, since, out)
  expect_equal(as.numeric(f$carry.time), want$s, info = info)
  expect_equal(as.numeric(f$carry.att), want$att, tolerance = 1e-6, info = info)
  invisible(f)
}

test_that("carryover.rm removes the k periods after treatment from the fit", {
  d <- .dp_panel(.dp_spells, N = 34)
  set.seed(6)
  holes <- d
  holes$Y[sample(nrow(d), 40)] <- NA
  both <- .dp_lose(d, 7)
  both$Y[sample(nrow(d), 30)] <- NA
  panels <- list("complete" = d, "outcomes missing" = holes,
                 "period 6 dropped" = .dp_lose(d, 6), "period 6 empty" = .dp_lose(d, 6, "all"),
                 "periods 7 and 8 dropped" = .dp_lose(d, 7:8),
                 "last period dropped" = .dp_lose(d, 12), "dropped and missing" = both)
  for (nm in names(panels)) {
    for (k in 1:3) .dp_removed(.dp_expect(panels[[nm]]), k, paste(nm, "- k =", k))
  }
})

test_that("carryover.rm: a unit treated in a dropped period only", {
  d <- .dp_panel(list(4:6, 5:7, 6, 3:4, 6:7), N = 20)
  e <- .dp_lose(d, 6)
  unit <- as.character(d$id[d$i == 3][1])
  for (k in 1:2) {
    f <- .dp_removed(.dp_expect(e), k, paste("k =", k))
    expect_true(all(is.na(c(f$T.on[, match(unit, f$id)], f$T.off[, match(unit, f$id)]))))
    expect_false(match(unit, f$id) %in% f$tr)
    ## its cells after period 6 may carry the effect over, and stay out of the fit
    mark <- f$obs.missing[match(.dp_years[-6], rownames(f$obs.missing)), unit]
    expect_equal(unname(mark), c(2, 2, 2, 2, 2, rep(6, k), rep(2, 6 - k)))
  }
})

test_that("carryover.rm: a row that is absent right after a spell", {
  ## treated in periods 5 to 7, no row in period 8: period 8 counts as treated
  d <- .dp_panel(list(5:7, 4:6, 6:12, 7:8), N = 20)
  unit <- as.character(d$id[1])
  ##                 1   2   3   4   5   6   7   8   9  10  11  12
  window <- list(c(  2,  2,  2,  2,  1,  1,  1,  3,  6,  2,  2,  2),
                 c(  2,  2,  2,  2,  1,  1,  1,  3,  6,  6,  2,  2))
  e <- d[!(d$i == 1 & d$t == 8), ]
  for (k in 1:2) {
    f <- .dp_removed(.dp_expect(e), k, paste("k =", k))
    expect_equal(unname(f$obs.missing[, unit]), window[[k]], info = paste("k =", k))
    expect_equal(as.numeric(f$carry.time), seq_len(k), info = paste("k =", k))
  }
  ## two rows absent, and a row absent at the end of the window
  e <- .dp_expect(d[!(d$i == 1 & d$t %in% 8:9), ])
  expect_equal(unname(which(.dp_removed(e, 2)$obs.missing[, unit] == 6)), 10:11)
  e <- .dp_expect(d[!(d$i == 1 & d$t == 9), ])
  expect_equal(unname(which(.dp_removed(e, 2)$obs.missing[, unit] == 6)), 8L)
})

test_that("carryover.rm: a row that is absent right after the window", {
  ## treated in periods 4 and 5, k = 1: period 6 is removed, 7 is the first one after it
  d <- .dp_panel(list(4:5, 5:7, 4:5, 4:6, 6:8), N = 20)
  at <- function(e, k) {
    f <- .dp_removed(.dp_expect(e), k)
    unname(f$T.off[, match(d$id[1], f$id)])
  }
  ##                                                    1   2   3   4   5  6  7  8  9 10 11 12
  expect_equal(at(d, 1),                             c(NA, NA, NA, -2, -1, 0, 1, 2, 3, 4, 5, 6))
  expect_equal(at(d[!(d$i == 1 & d$t == 7), ], 1)[-7],  c(NA, NA, NA, -2, -1, 0, 2, 3, 4, 5, 6))
  expect_equal(at(d[!(d$i == 1 & d$t == 8), ], 2)[-8],
               c(NA, NA, NA, -3, -2, -1, 0, 2, 3, 4, 5))
  ## the carryover test counts the same periods
  e <- .dp_expect(d[!(d$i == 1 & d$t == 7), ])
  held <- .dp_off_after(e, 1) %in% 1:2
  g <- .dp_gap(e, !held & !.dp_since(e) %in% 1)
  f <- .dp_boot(e, carryover.rm = 1, carryoverTest = TRUE, carryover.period = c(1, 2), nboots = 5)
  expect_equal(sum(f$obs.missing == 5), sum(held))
  expect_equal(as.numeric(f$est.carryover[1, 1]), mean(g[held]), tolerance = 1e-6)
})

test_that("carryover.rm when only a covariate is missing", {
  d <- .dp_panel(.dp_spells, N = 34)
  set.seed(8)
  d$X <- stats::rnorm(nrow(d))
  d$Y <- d$Y + d$X
  scattered <- d
  scattered$X[sample(nrow(d), 30)] <- NA
  dropped <- scattered
  dropped$X[d$t == 6 & d$D == 0] <- NA
  for (x in list(scattered, dropped)) {
    ## a cell without the covariate cannot be used, like one without the outcome
    e <- x
    e$Y[is.na(x$X)] <- NA
    e <- .dp_expect(e)
    for (k in 1:3) .dp_removed(e, k, paste("k =", k), data = x, formula = Y ~ D + X)
  }
})

test_that("carryover.rm with absent rows", {
  d <- .dp_panel(.dp_spells, N = 34)
  ## rows of never treated units, of a unit before its treatment, inside its first
  ## spell and three or more periods after its last one
  e <- d[!(d$i > 25 & (d$i + d$t) %% 4 == 0) & !(d$i == 1 & d$t == 2) &
           !(d$i == 7 & d$t == 5) & !(d$i == 11 & d$t == 12), ]
  for (k in 1:3) {
    .dp_removed(.dp_expect(e), k, paste("k =", k))
    .dp_removed(.dp_expect(.dp_lose(e, 6)), k, paste("and period 6 dropped, k =", k))
  }
})

test_that("carryover.rm in random panels with rows absent right after a spell", {
  for (seed in 1:12) {
    set.seed(seed)
    spells <- lapply(1:14, function(i) {
      which(cumsum(stats::runif(12) < 0.25) %% 2 == sample(0:1, 1, prob = c(1, 3)))
    })
    d <- .dp_panel(spells, N = 30, seed = seed)
    ## of the first rows after a spell, about half are absent, some with the next one
    after <- which(d$D == 0 & c(0, d$D[-nrow(d)]) == 1 & d$t > 1)
    gone <- after[stats::runif(length(after)) < 0.5]
    more <- gone[stats::runif(length(gone)) < 0.3 & d$t[gone] < 12] + 1
    other <- sample(nrow(d), 15)
    e <- d[-unique(c(gone, more, other)), ]
    e$Y[sample(nrow(e), 15)] <- NA
    if (seed %% 2 == 0) e <- .dp_lose(e, sample(2:11, 1))
    expect_gt(length(gone), 3)
    expect_equal(length(unique(e$t)), 12L)
    for (k in 1:3) .dp_removed(.dp_expect(e), k, paste("seed", seed, "k =", k))
  }
})
