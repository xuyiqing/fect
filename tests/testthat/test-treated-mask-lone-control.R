## 1. Fits with never-treated units as the comparison group, when treatment switches
##    off: the averages cover the treated cells, not every period after the first one.
## 2. The jackknife when a period has only one untreated (or never-treated) unit with
##    an outcome: the effects of the period, and the averages that include one of them,
##    keep their estimate and have no standard error, interval, p-value or draws. The
##    refits have every other cell.
## 3. Never-treated units as the comparison group, and a treated unit without a usable
##    outcome before its first treatment: it has no effects, and everything else is as
##    in the data without it.
##
## Expected values come from the data: regressions on the untreated cells, or, with a
## factor, fect() on the data without the unit and the period.

.tm_nt <- "nevertreated"

## -- data -----------------------------------------------------------------------

## Event times of one unit: `on` counts from the start of a spell (1 is its first
## period), `off` from its end (1 is the first period after it).
.tm_times <- function(D) {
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
.tm_panel <- function(spells, N = 22, TT = 10, seed = 1, noise = 0.3, factor = 0) {
  set.seed(seed)
  spells <- c(spells, rep(list(integer(0)), N - length(spells)))
  d <- data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N))
  d$D <- as.integer(unlist(lapply(spells, function(s) seq_len(TT) %in% s)))
  d[c("on", "off")] <- do.call(rbind, lapply(split(d$D, d$id), .tm_times))
  d$g <- 1 + d$id %% 2
  d$w <- stats::runif(N, 0.5, 2)[d$id]
  d$X <- stats::rnorm(nrow(d))
  d$effect <- ifelse(d$D == 1, 1 + 0.5 * ifelse(is.na(d$on), 1, d$on), 0)
  d$Y <- 20 + stats::rnorm(N)[d$id] + stats::rnorm(TT)[d$time] + d$effect +
    factor * stats::rnorm(N)[d$id] * stats::rnorm(TT)[d$time] +
    stats::rnorm(nrow(d), sd = noise)
  d
}

.tm_stay <- c(rep(list(6:10), 4), rep(list(8:10), 4))
.tm_leave <- c(rep(list(6:8), 4), rep(list(8:10), 3), rep(list(5:7), 3))

## Units that are treated in some period.
.tm_ever <- function(d) d$id %in% d$id[d$D == 1]

## In `periods`, only the units `keep` have an untreated (never-treated) outcome.
.tm_lone <- function(d, periods, keep, never = FALSE) {
  control <- if (never) !.tm_ever(d) else d$D == 0
  d$Y[d$time %in% periods & control & !d$id %in% keep] <- NA
  d
}

## -- fits -----------------------------------------------------------------------

.tm_fit <- function(d, ..., formula = Y ~ D, method = "fe", tol = 1e-9, CV = FALSE) {
  said <- warned <- character(0)
  f <- withCallingHandlers(
    fect(formula, data = d, index = c("id", "time"), method = method, CV = CV, tol = tol,
         max.iteration = 20000, min.T0 = 1, parallel = FALSE, ...),
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  attr(f, "said") <- paste(said, collapse = " ")
  attr(f, "warned") <- warned
  f
}
.tm_jack <- function(d, ..., keep.sims = TRUE) {
  .tm_fit(d, se = TRUE, vartype = "jackknife", keep.sims = keep.sims, ...)
}
.tm_boot <- function(d, ...) {
  .tm_fit(d, se = TRUE, nboots = 15, seed = 1, keep.sims = TRUE, ...)
}

## A periods-by-units matrix of a fit, at the rows of the data.
.tm_cells <- function(f, d, m = f$eff) {
  as.numeric(m[cbind(match(d$time, f$rawtime), match(d$id, f$id))])
}

## -- expected values ------------------------------------------------------------

## Cell effects without a factor, by regression. NA where the period or the unit has no
## outcome that can be used. `held` marks cells that are held out, `w` names the weights.
.tm_ols <- function(d, never = FALSE, held = FALSE, w = NULL) {
  seen <- !is.na(d$Y)
  held <- rep_len(held, nrow(d))
  use <- seen & !held & if (never) !.tm_ever(d) else d$D == 0
  z <- data.frame(y = d$Y, u = factor(d$id), p = factor(d$time, unique(d$time[use])),
                  w = if (is.null(w)) 1 else d[[w]])
  if (never) {
    b <- stats::coef(stats::lm(y ~ 0 + p + u, data = droplevels(z[use, ])))
    gap <- d$Y - b[paste0("p", d$time)]
    first <- tapply(ifelse(d$D == 1, d$time, Inf), d$id, min)[as.character(d$id)]
    own <- tapply(ifelse(d$time < first & !held, gap, NA), d$id, mean, na.rm = TRUE)
    e <- as.numeric(gap - own[as.character(d$id)])
  } else {
    r <- stats::lm(y ~ p + u, data = droplevels(z[use, ]), weights = w)
    k <- which(seen & !is.na(z$p) & z$u %in% r$xlevels$u)
    e <- rep(NA_real_, nrow(d))
    e[k] <- d$Y[k] - suppressWarnings(stats::predict(r, droplevels(z[k, ])))
  }
  ifelse(is.finite(e), e, NA)
}

## Cell effects from fect() on the periods that have an untreated outcome.
.tm_refit <- function(...) {
  function(d, never = FALSE) {
    use <- !is.na(d$Y) & if (never) !.tm_ever(d) else d$D == 0
    .tm_cells(.tm_fit(d[d$time %in% d$time[use], ], ...), d)
  }
}

## Cells in a period where only one unit has an untreated (never-treated) outcome that is
## not held out.
.tm_rests <- function(d, never = FALSE, held = FALSE) {
  use <- !is.na(d$Y) & !held & if (never) !.tm_ever(d) else d$D == 0
  d$time %in% as.numeric(names(which(table(d$time[use]) == 1)))
}

## Cell effects of the full data, and of the data without each unit (one column each). The
## refits have no value for cells that rest on one unit. `held` marks cells that `effects`
## holds out; without `by_period` the model has no effects by period, so none rest on one.
.tm_expect <- function(d, effects = .tm_ols, ..., held = FALSE, by_period = TRUE) {
  units <- unique(d$id)
  lone <- by_period & .tm_rests(d, isTRUE(list(...)$never), held)
  list(d = d, seen = !is.na(d$Y), units = units, full = effects(d, ...), lone = lone,
       reps = sapply(units, function(u) {
         e <- rep(NA_real_, nrow(d))
         e[d$id != u] <- effects(d[d$id != u, ], ...)
         replace(e, lone, NA)
       }))
}

## An average over the cells `rows`: the estimate, and one value per refit, NA when the
## refit has no such cell or cannot estimate one of them, and in every refit when one of
## the cells rests on one unit.
.tm_mean <- function(x, rows, w = rep(1, nrow(x$d))) {
  k <- which(rows & x$seen)
  avg <- function(e, k) if (length(k)) sum(e[k] * w[k]) / sum(w[k]) else NA_real_
  list(est = avg(x$full, k), reps = vapply(seq_along(x$units), function(j) {
    if (any(x$lone[k])) NA_real_ else avg(x$reps[, j], k[x$d$id[k] != x$units[j]])
  }, 0))
}

## The jackknife standard error over the refits that have a value.
.tm_se <- function(m) {
  N <- length(m$reps)
  r <- m$reps[!is.na(m$reps)]
  if (length(r) < 2) return(NA_real_)
  sqrt(stats::var(N * m$est - (N - 1) * r) / length(r))
}

## Estimate and standard error of a table, one row per element of `means`. Where there is
## no standard error there is no interval and no p-value.
.tm_table <- function(got, means, info = NULL, tol = 1e-5) {
  got <- as.matrix(got)
  want <- cbind(vapply(means, `[[`, 0, "est"), vapply(means, .tm_se, 0))
  expect_equal(unname(got[, 1:2, drop = FALSE]), unname(want), tolerance = tol, info = info)
  for (k in intersect(colnames(got), c("CI.lower", "CI.upper", "p.value"))) {
    expect_identical(unname(is.na(got[, k])), unname(is.na(want[, 2])), info = paste(c(info, k), collapse = " "))
  }
}
.tm_draws <- function(got, means, info = NULL, tol = 1e-5) {
  want <- unname(do.call(rbind, lapply(means, `[[`, "reps")))
  expect_identical(is.na(c(got)), is.na(c(want)), info = info)
  expect_equal(c(got), c(want), tolerance = tol, info = info, ignore_attr = TRUE)
}

## The averages of each unit's mean effect.
.tm_unit_mean <- function(x) {
  one <- function(e, k) mean(tapply(e[k], as.character(x$d$id[k]), mean))
  k <- which(x$d$D == 1 & x$seen)
  list(est = one(x$full, k),
       reps = vapply(seq_along(x$units), function(j) {
         if (any(x$lone[k])) NA_real_ else one(x$reps[, j], k[x$d$id[k] != x$units[j]])
       }, 0))
}

## Every average of a jackknife fit against the expected cells.
.tm_all <- function(f, x, w = NULL, info = NULL, tol = 1e-5) {
  d <- x$d
  ever <- .tm_ever(d)
  wt <- if (is.null(w)) rep(1, nrow(d)) else d[[w]]
  for (j in seq_along(x$units)) {
    u <- f$id[f$colnames.boot[[j]]]
    k <- cbind(match(d$time, f$rawtime), match(d$id, u), j)
    s <- x$seen & d$id != x$units[j] & d$time %in% f$rawtime
    expect_identical(is.na(f$eff.boot[k])[s], is.na(x$reps[s, j]), info = info)
    expect_equal(f$eff.boot[k][s], x$reps[s, j], tolerance = tol, info = info)
    expect_true(all(f$I.boot[k][s] == 1), info = info)
  }
  all <- .tm_mean(x, d$D == 1, wt)
  .tm_table(f$est.avg, list(all), info, tol)
  .tm_draws(f$att.avg.boot, list(all), info, tol)
  if (is.null(w)) {
    unit <- .tm_unit_mean(x)
    .tm_table(f$est.avg.unit, list(unit), info, tol)
    .tm_draws(f$att.avg.unit.boot, list(unit), info, tol)
  }
  on <- lapply(f$time, function(s) .tm_mean(x, ever & d$on %in% s, wt))
  .tm_table(f$est.att, on, info, tol)
  .tm_draws(f$att.boot, on, info, tol)
  if (is.null(w)) expect_true(isSymmetric(unname(f$att.vcov)), info = info)
  expect_equal(unname(diag(f$att.vcov)), unname(f$est.att[, 2]^2), tolerance = 1e-8, info = info)
  if (length(f$time.off)) {
    off <- lapply(f$time.off, function(s) .tm_mean(x, ever & d$off %in% s, wt))
    .tm_table(f$est.att.off, off, info, tol)
    .tm_draws(f$att.off.boot, off, info, tol)
  }
  ## averages by calendar period take no weights
  by_period <- lapply(f$rawtime, function(p) .tm_mean(x, d$D == 1 & d$time %in% p))
  .tm_table(f$est.eff.calendar, by_period, info, tol)
}

.tm_says <- function(f) {
  s <- attr(f, "said")
  if (grepl("Only one", s)) sub("\\..*", "", sub(".*(Only one)", "\\1", s)) else ""
}

## No warning, no refit reported as failed, one refit per unit.
.tm_quiet <- function(f, N, info = NULL) {
  expect_length(attr(f, "warned"), 0)
  expect_false(grepl("failed", attr(f, "said")), info = info)
  expect_length(f$att.avg.boot, N)
}

## == 1. Averages over the treated cells ============================================

.tm_models <- list(list(method = "ife", r = 0), list(method = "ife", r = 1),
                   list(method = "cfe", r = 0))

## Two spells for some units, a missing outcome here and there.
.tm_gaps <- .tm_panel(c(rep(list(c(4:5, 8:9)), 4), rep(list(6:8), 4), list(c(5, 10))), seed = 3)
.tm_gaps$Y[c(8, 37, 46, 77, 100, 153, 201)] <- NA

## The average of the treated cells of each draw, from the stored cell effects.
.tm_draw_means <- function(f, d, rows = d$D == 1, w = rep(1, nrow(d)), by_unit = FALSE) {
  W <- matrix(0, length(f$rawtime), length(f$id))
  k <- which(rows & !is.na(d$Y))
  W[cbind(match(d$time[k], f$rawtime), match(d$id[k], f$id))] <- w[k]
  vapply(seq_along(f$colnames.boot), function(b) {
    u <- f$colnames.boot[[b]]
    e <- f$eff.boot[, seq_along(u), b]
    v <- W[, u] * !is.na(e)
    e[is.na(e)] <- 0
    if (by_unit) mean((colSums(e * v) / colSums(v))[colSums(v) > 0]) else sum(e * v) / sum(v)
  }, 0)
}

test_that("with never-treated units, the overall averages cover the treated cells only", {
  d <- .tm_gaps
  tr <- d$D == 1 & !is.na(d$Y)
  for (m in .tm_models) {
    info <- paste(m, collapse = " ")
    f <- do.call(.tm_fit, c(list(d, time.component.from = .tm_nt), m))
    e <- .tm_cells(f, d)
    expect_equal(f$att.avg, mean(e[tr]), tolerance = 1e-10, info = info)
    expect_equal(f$att.avg.unit, mean(tapply(e[tr], d$id[tr], mean)), tolerance = 1e-10, info = info)
    count <- tabulate(d$time[tr], 10)
    expect_equal(unname(f$eff.calendar[, 2]), count, info = info)
    expect_equal(unname(f$eff.calendar[count > 0, 1]), as.numeric(tapply(e[tr], d$time[tr], mean)),
                 tolerance = 1e-10, info = info)
  }
})

test_that("planted effects are recovered when treatment switches off", {
  d <- .tm_panel(.tm_leave, noise = 0)
  tr <- d$D == 1
  for (m in .tm_models[c(1, 3)]) {
    f <- do.call(.tm_fit, c(list(d, time.component.from = .tm_nt, group = "g"), m))
    expect_equal(f$att.avg, mean(d$effect[tr]), tolerance = 1e-6)
    expect_equal(f$att.avg.unit, mean(tapply(d$effect[tr], d$id[tr], mean)), tolerance = 1e-6)
    expect_equal(as.numeric(f$group.att), as.numeric(tapply(d$effect[tr], d$g[tr], mean)), tolerance = 1e-6)
  }
})

test_that("the draws of these averages, and their standard errors, use the treated cells", {
  d <- .tm_gaps
  for (m in .tm_models) for (jack in c(FALSE, TRUE)) {
    info <- paste(c(m, jack), collapse = " ")
    f <- do.call(if (jack) .tm_jack else .tm_boot, c(list(d, time.component.from = .tm_nt), m))
    a <- .tm_draw_means(f, d)
    u <- .tm_draw_means(f, d, by_unit = TRUE)
    se <- function(est, r) if (jack) .tm_se(list(est = est, reps = r)) else stats::sd(r)
    expect_equal(as.numeric(f$att.avg.boot), a, tolerance = 1e-10, info = info)
    expect_equal(as.numeric(f$att.avg.unit.boot), u, tolerance = 1e-10, info = info)
    expect_equal(unname(f$est.avg[1, 1:2]), c(f$att.avg, se(f$att.avg, a)), tolerance = 1e-10, info = info)
    expect_equal(unname(f$est.avg.unit[1, 2]), se(f$att.avg.unit, u), tolerance = 1e-10, info = info)
  }
})

test_that("weighted averages and group averages cover the treated cells", {
  d <- .tm_gaps
  d$w <- stats::runif(nrow(d), 0.3, 3)
  tr <- d$D == 1 & !is.na(d$Y)
  for (m in .tm_models[c(1, 3)]) {
    f <- do.call(.tm_boot, c(list(d, W = "w", time.component.from = .tm_nt), m))
    expect_equal(f$att.avg, stats::weighted.mean(.tm_cells(f, d)[tr], d$w[tr]), tolerance = 1e-10)
    expect_equal(as.numeric(f$att.avg.boot), .tm_draw_means(f, d, w = d$w), tolerance = 1e-10)
  }
  ## averages by group
  d <- .tm_gaps
  tr <- d$D == 1 & !is.na(d$Y)
  for (m in .tm_models[c(1, 3)]) {
    f <- do.call(.tm_boot, c(list(d, group = "g", time.component.from = .tm_nt), m))
    e <- .tm_cells(f, d)
    expect_equal(as.numeric(f$group.att), as.numeric(tapply(e[tr], d$g[tr], mean)), tolerance = 1e-10)
    for (g in 1:2) {
      expect_equal(unname(f$est.group.att[g, 2]), stats::sd(.tm_draw_means(f, d, d$D == 1 & d$g == g)),
                   tolerance = 1e-10)
    }
  }
})

test_that("estimand(\"att\", \"overall\") agrees with att.avg and est.avg", {
  for (m in .tm_models[c(1, 3)]) for (fit in list(.tm_boot, .tm_jack)) {
    f <- do.call(fit, c(list(.tm_gaps, time.component.from = .tm_nt), m))
    r <- suppressMessages(estimand(f, "att", "overall"))
    expect_equal(c(r$estimate, r$se), unname(f$est.avg[1, 1:2]), tolerance = 1e-10)
  }
})

test_that("cell effects and effects by event time are those of the regression", {
  d <- .tm_panel(.tm_leave)
  e <- .tm_ols(d, never = TRUE)
  ever <- .tm_ever(d)
  for (m in .tm_models[c(1, 3)]) {
    f <- do.call(.tm_fit, c(list(d, time.component.from = .tm_nt), m))
    expect_equal(.tm_cells(f, d), e, tolerance = 1e-6)
    expect_equal(as.numeric(f$att), vapply(f$time, function(s) mean(e[ever & d$on %in% s]), 0), tolerance = 1e-6)
    expect_equal(as.numeric(f$att.off), vapply(f$time.off, function(s) mean(e[ever & d$off %in% s]), 0),
                 tolerance = 1e-6)
  }
})

test_that("cells removed by carryover.rm are not counted as treated", {
  d <- .tm_panel(.tm_leave)
  gone <- d$off %in% 1 & .tm_ever(d)
  x <- .tm_expect(d, function(z) {
    k <- !(z$off %in% 1 & .tm_ever(z))
    replace(rep(NA_real_, nrow(z)), k, .tm_ols(z[k, ]))
  })
  f <- .tm_jack(d, carryover.rm = 1)
  .tm_table(f$est.avg, list(.tm_mean(x, d$D == 1 & !gone)))
  expect_equal(unname(f$eff.calendar[, 2]), tabulate(d$time[d$D == 1], 10))
})

test_that("nothing changes when treatment never switches off", {
  ## estimate and standard error of version 2.5.4 before the change, rounded to 6 digits
  d <- .tm_panel(.tm_stay, factor = 1)
  old <- rbind("ife 0" = c(2.195846, 0.137953, 2.114203, 0.144509), "ife 1" = c(2.220261, 0.131157, 2.142530, 0.137087),
               "cfe 0" = c(2.195846, 0.137953, 2.114203, 0.144509), "gsynth 1" = c(2.220261, 0.131157, 2.142530, 0.137087))
  for (k in rownames(old)) {
    m <- list(method = sub(" .*", "", k), r = as.integer(sub(".* ", "", k)), time.component.from = .tm_nt)
    f <- do.call(.tm_jack, c(list(d), m))
    expect_equal(unname(c(f$est.avg[1, 1:2], f$est.avg.unit[1, 1:2])), unname(old[k, ]), tolerance = 1e-5, info = k)
    expect_equal(.tm_says(f), "")
  }
})

## == 2. A period that rests on one untreated unit ==================================

.tm_one <- "Only one untreated unit has an outcome in"
.tm_one_never <- "Only one never-treated unit has an outcome in"

test_that("methods fe and cfe: the refits have no effects in the period of the lone unit, and all others", {
  for (spells in list(.tm_stay, .tm_leave)) {
    d <- .tm_lone(.tm_lone(.tm_panel(spells), 9, 20), 7, 15)
    f <- .tm_jack(d)
    x <- .tm_expect(d)
    for (j in c(1, 20)) {
      expect_equal(which(is.na(x$reps[, j]) & x$seen & d$id != j), which(d$time %in% c(7, 9) & x$seen & d$id != j))
    }
    .tm_all(f, x)
    .tm_quiet(f, 22)
    expect_equal(.tm_says(f), paste(.tm_one, "each of the periods 7, 9"))
  }
  ## the same model as method cfe
  d <- .tm_lone(.tm_panel(.tm_leave), 9, 20)
  f <- .tm_jack(d, method = "cfe", r = 0)
  .tm_all(f, .tm_expect(d))
  .tm_quiet(f, 22)
})

test_that("method ife with a factor follows the same rule", {
  d <- .tm_lone(.tm_panel(.tm_stay, N = 18, factor = 2), 9, 15)
  f <- .tm_jack(d, method = "ife", r = 1, tol = 1e-8)
  .tm_all(f, .tm_expect(d, .tm_refit(method = "ife", r = 1, tol = 1e-8)), tol = 1e-4)
  .tm_quiet(f, 18)
  expect_equal(.tm_says(f), paste(.tm_one, "period 9"))
})

test_that("method mc: averages and standard errors follow from the cells the refits have", {
  d <- .tm_lone(.tm_panel(.tm_leave), 9, 20)
  f <- .tm_jack(d, method = "mc", lambda = 0.05, tol = 1e-7)
  x <- .tm_expect(d)
  lost <- is.na(x$reps)
  x$full <- .tm_cells(f, d)
  x$reps <- sapply(1:22, function(j) .tm_cells(list(rawtime = f$rawtime, id = f$id[f$colnames.boot[[j]]]), d,
                                             f$eff.boot[, , j]))
  expect_identical(is.na(x$reps), lost)
  .tm_all(f, x)
  .tm_quiet(f, 22)
})

test_that("with never-treated units, only they count, also in a period before treatment", {
  stay <- .tm_lone(.tm_lone(.tm_panel(.tm_stay), 9, 20, never = TRUE), 3, 15, never = TRUE)
  leave <- .tm_lone(.tm_lone(.tm_panel(.tm_leave), 9, 20, never = TRUE), 3, 15, never = TRUE)
  fits <- list(gsynth = .tm_jack(stay, method = "gsynth", r = 0),
               ife = .tm_jack(leave, method = "ife", r = 0, time.component.from = .tm_nt),
               cfe = .tm_jack(leave, method = "cfe", r = 0, time.component.from = .tm_nt))
  for (k in names(fits)) {
    .tm_all(fits[[k]], .tm_expect(if (k == "gsynth") stay else leave, never = TRUE), info = k)
    .tm_quiet(fits[[k]], 22, info = k)
    expect_equal(.tm_says(fits[[k]]), paste(.tm_one_never, "each of the periods 3, 9"), info = k)
  }
})

test_that("with never-treated units and a factor, the rule is the same", {
  for (spells in list(.tm_stay, .tm_leave)) {
    d <- .tm_lone(.tm_panel(spells, factor = 2), 4, 20, never = TRUE)
    f <- .tm_jack(d, method = "ife", r = 1, time.component.from = .tm_nt)
    .tm_all(f, .tm_expect(d, .tm_refit(method = "ife", r = 1, time.component.from = .tm_nt), never = TRUE))
    .tm_quiet(f, 22)
  }
})

test_that("the lone unit can be treated itself, or be alone in several periods, the first and the last too", {
  d <- .tm_panel(.tm_stay)
  later <- .tm_lone(d, 7, 6)                                 # unit 6 starts in period 8
  after <- .tm_lone(.tm_panel(.tm_leave), 9, 2)              # unit 2 has left treatment
  twice <- .tm_lone(d, c(6, 9), 20)
  for (z in list(later, after, twice)) .tm_all(.tm_jack(z), .tm_expect(z))
  expect_equal(.tm_says(.tm_jack(twice)), paste(.tm_one, "each of the periods 6, 9"))
  ## the first and the last period
  first <- .tm_lone(.tm_panel(c(rep(list(1:3), 3), rep(list(6:10), 5))), 1, 20)
  last <- .tm_lone(.tm_panel(.tm_stay), 10, 20)
  for (z in list(first, last)) .tm_all(.tm_jack(z), .tm_expect(z))
  z <- .tm_lone(.tm_panel(.tm_stay), 1, 20, never = TRUE)
  .tm_all(.tm_jack(z, method = "gsynth", r = 0), .tm_expect(z, never = TRUE))
})

test_that("one never-treated unit in a complete staggered panel is enough to trigger the rule", {
  d <- .tm_panel(c(rep(list(4:10), 5), rep(list(6:10), 6), rep(list(8:10), 6)), N = 18)
  f <- .tm_jack(d)
  .tm_all(f, .tm_expect(d))
  expect_equal(.tm_says(f), paste(.tm_one, "each of the periods 8, 9, 10"))
})

test_that("every treated cell can rest on the lone unit, and event times can have no cell in a refit", {
  d <- .tm_lone(.tm_panel(rep(list(9:10), 7)), 9:10, 20)
  f <- .tm_jack(d)
  .tm_all(f, .tm_expect(d))
  expect_true(all(is.na(f$att.avg.boot)))
  expect_true(all(is.na(f$eff.boot[9:10, 1:7, ])))
  expect_true(all(is.na(f$eff.boot[9:10, , 20])))
  d <- .tm_lone(.tm_panel(c(list(3:10), rep(list(8:10), 5))), 9, 20)
  .tm_all(.tm_jack(d), .tm_expect(d))                        # only unit 1 has event times 4 to 8
})

test_that("the tables of estimand() have no standard error where a cell rests on the lone unit", {
  lone <- .tm_lone(.tm_panel(.tm_stay), 9, 20)
  for (m in list(list(method = "fe"), list(method = "gsynth", r = 0))) for (d in list(lone, .tm_panel(.tm_stay))) {
    f <- do.call(.tm_jack, c(list(d), m))
    x <- .tm_expect(d, never = m$method == "gsynth")
    tab <- function(...) suppressMessages(estimand(f, ...))[, c("estimate", "se")]
    tr <- d$D == 1
    .tm_table(tab("att", "overall"), list(.tm_mean(x, tr)))
    .tm_table(tab("att", "overall", window = c(1, 1)), list(.tm_mean(x, tr & d$on == 1)))
    .tm_table(tab("att", "calendar.time"), lapply(6:10, function(p) .tm_mean(x, tr & d$time == p)))
    .tm_table(tab("att", "cohort"), list(.tm_mean(x, tr & d$id <= 4), .tm_mean(x, tr & d$id > 4)))
    .tm_table(tab("att", "event.time")[f$time > 0, ], lapply(1:5, function(s) .tm_mean(x, tr & d$on == s)))
    ratio <- function(fun) lapply(1:5, function(s) {
      k <- which(tr & d$on == s)
      list(est = fun(x$full[k], d$Y[k]),
           reps = vapply(1:22, function(j) {
             if (any(x$lone[k])) NA_real_ else fun(x$reps[k[d$id[k] != j], j], d$Y[k[d$id[k] != j]])
           }, 0))
    })
    .tm_table(tab("aptt", "event.time"), ratio(function(e, y) sum(e) / sum(y - e)))
    .tm_table(tab("log.att", "event.time"), ratio(function(e, y) mean(log(y) - log(y - e))))
  }
})

test_that("effect() and att.cumu() have no standard error from the first event time that rests on the lone unit", {
  for (d in list(.tm_lone(.tm_panel(.tm_stay), 9, 20), .tm_panel(.tm_stay))) {
    f <- .tm_jack(d)
    x <- .tm_expect(d)
    by <- lapply(1:5, function(s) .tm_mean(x, d$D == 1 & d$on == s))
    upto <- function(k, w) {
      n <- vapply(1:22, function(j) vapply(1:k, function(s) sum(d$D == 1 & d$on %in% s & d$id != j), 0), numeric(k))
      r <- do.call(rbind, lapply(by[1:k], `[[`, "reps"))
      e <- vapply(by[1:k], `[[`, 0, "est")
      n0 <- vapply(1:k, function(s) sum(d$D == 1 & d$on %in% s), 0)
      if (!w) list(est = sum(e), reps = colSums(r))
      else list(est = k * stats::weighted.mean(e, n0), reps = k * colSums(matrix(n, k) * r) / colSums(matrix(n, k)))
    }
    quiet <- suppressMessages
    .tm_table(quiet(effect(f, cumu = FALSE, plot = FALSE))$effect.est.att, by)
    .tm_table(quiet(effect(f, cumu = TRUE, plot = FALSE))$effect.est.att, lapply(1:5, upto, w = FALSE))
    for (w in c(FALSE, TRUE)) {
      r <- quiet(att.cumu(f, period = c(1, 5), weighted = w))
      .tm_table(r[, c("catt", "S.E.")], lapply(1:5, upto, w = w))
    }
  }
})

test_that("weighted averages and group averages follow the rule", {
  d <- .tm_lone(.tm_panel(.tm_leave), 9, 20)
  f <- .tm_jack(d, W.agg = "w")
  x <- .tm_expect(d)
  .tm_all(f, x, w = "w")
  ## only group 2, the units treated from period 8 on, has effects in period 9
  d$g <- 1 + d$id %in% 5:7
  f <- .tm_jack(d, group = "g")
  .tm_table(f$est.group.att, lapply(1:2, function(g) .tm_mean(x, d$D == 1 & d$g == g)))
  expect_equal(unname(is.na(f$est.group.att[, "S.E."])), c(FALSE, TRUE))
  for (g in 1:2) {
    by <- lapply(f$group.output[[g]]$time.on, function(s) .tm_mean(x, .tm_ever(d) & d$g == g & d$on %in% s))
    .tm_table(f$est.group.output[[g]]$att.on, by)
    .tm_draws(f$est.group.output[[g]]$att.on.boot, by)
  }
})

test_that("placebo and carryover tests follow the rule, and held-out cells are no untreated outcomes", {
  d <- .tm_panel(.tm_stay)
  held <- .tm_ever(d) & d$on %in% -1:0
  ## period 7: unit 20 alone, or unit 20 and untreated cells that the test holds out
  alone <- .tm_lone(d, 7, 20)
  mixed <- .tm_lone(d, 7, c(5:8, 20))
  for (z in list(alone, mixed)) {
    f <- .tm_jack(z, placeboTest = TRUE, placebo.period = c(-1, 0))
    p <- .tm_mean(.tm_expect(z, function(q) .tm_ols(q, held = .tm_ever(q) & q$on %in% -1:0), held = held), held)
    expect_equal(sum(is.na(p$reps)), if (identical(z, mixed)) 22 else 0)
    .tm_table(f$est.placebo, list(p))
    .tm_draws(f$att.placebo.boot, list(p))
    expect_equal(.tm_says(f), paste(.tm_one, "period 7"))
  }
  z <- .tm_lone(.tm_panel(.tm_leave), 9, 20)
  f <- .tm_jack(z, carryoverTest = TRUE, carryover.period = c(1, 2))
  held <- .tm_ever(z) & z$off %in% 1:2
  p <- .tm_mean(.tm_expect(z, function(q) .tm_ols(q, held = .tm_ever(q) & q$off %in% 1:2), held = held), held)
  .tm_table(f$est.carryover, list(p))
  .tm_draws(f$att.carryover.boot, list(p))
})

test_that("method cfe gives the tables of method fe with a balanced sample, weights and carryover.rm", {
  ## unit 13 is alone in period 9; units 1 to 3 have left, and carryover.rm = 1 removes their cells there
  p <- .tm_panel(c(rep(list(6:8), 3), rep(list(8:10), 2), rep(list(5:7), 2)), N = 14)
  set.seed(7)
  p$v <- stats::runif(nrow(p), 0.5, 2)
  for (o in list(list(balance.period = c(-2, 2)), list(W = "v"), list(W.agg = "v"), list(carryover.rm = 1))) {
    info <- names(o)
    rm <- info == "carryover.rm"
    w <- if (info %in% c("W", "W.agg")) "v"
    d <- .tm_lone(p, 9, if (rm) c(1:3, 13) else 13)
    removed <- function(q) rm & q$D == 0 & q$off %in% 1
    x <- .tm_expect(d, function(q) .tm_ols(q, held = removed(q), w = if (info == "W") "v"), held = removed(d))
    if (rm) x$d$off <- d$off - 1                               # the removed period counts as part of the spell
    fits <- lapply(c("fe", "cfe"), function(m) do.call(.tm_jack, c(list(d, method = m, r = 0), o)))
    for (f in fits) {
      .tm_all(f, x, w = w, info = info)
      .tm_quiet(f, 14, info)
      expect_equal(.tm_says(f), paste(.tm_one, "period 9"), info = info)
      if (info == "balance.period") {
        full <- d$id %in% d$id[d$on %in% -2] & d$id %in% d$id[d$on %in% 2]
        .tm_table(f$est.balance.att, lapply(-2:2, function(s) .tm_mean(x, full & d$on %in% s)), info)
        .tm_table(f$est.balance.avg, list(.tm_mean(x, full & d$on %in% 1:2)), info)
      }
      if (rm) {
        carry <- .tm_mean(x, removed(d))
        expect_true(all(is.na(carry$reps)))
        .tm_table(f$est.carry.att, list(carry), info)
      }
    }
    tables <- grep("^est[.]", names(fits[[1]]), value = TRUE)
    expect_equal(fits[[2]][tables], fits[[1]][tables], tolerance = 1e-5, info = info)
  }
})

test_that("with weights too, the covariance matrices of the effects are symmetric", {
  d <- .tm_lone(.tm_lone(.tm_panel(.tm_leave), 9, 20), 7, 15)
  for (o in list(list(W = "w"), list(W.agg = "w"), list(W.agg = "w", method = "cfe", r = 0))) {
    f <- do.call(.tm_jack, c(list(d, tol = 1e-7), o))
    expect_gt(length(unique(rowSums(is.na(f$att.boot)))), 1)   # refits lost different event times
    for (v in list(list(f$att.vcov, f$est.att), list(f$att.off.vcov, f$est.att.off))) {
      m <- unname(v[[1]])
      expect_equal(m, t(m), tolerance = 1e-10, info = names(o)[1])
      expect_equal(diag(m), unname(v[[2]][, 2]^2), tolerance = 1e-8, info = names(o)[1])
    }
  }
})

test_that("a bootstrap draw without one of the event times is kept", {
  ## only unit 1 has the event times 5 and 6
  d <- .tm_panel(c(list(5:10), rep(list(7:10), 4), rep(list(8:10), 3)))
  f <- .tm_boot(d, method = "cfe", r = 0, W.agg = "w")
  lacks <- vapply(f$colnames.boot, function(u) !1 %in% f$id[u], NA)
  expect_true(any(lacks) && !all(lacks))
  expect_length(f$att.avg.boot, 15)
  expect_false(grepl("failed", attr(f, "said")))
  expect_equal(is.na(f$att.boot[match(6, f$time), ]), lacks, ignore_attr = TRUE)
  draws <- .tm_draw_means(f, d, w = d$w)
  expect_equal(as.numeric(f$att.avg.boot), draws, tolerance = 1e-10)
  expect_equal(unname(f$est.avg[1, 2]), stats::sd(draws), tolerance = 1e-10)
})

test_that("the balanced sample and leave-one-period-out estimates follow the rule", {
  d <- .tm_lone(.tm_panel(.tm_stay), 9, 20)
  f <- .tm_jack(d, balance.period = c(-2, 3))
  x <- .tm_expect(d)
  by <- lapply(f$balance.time, function(s) .tm_mean(x, .tm_ever(d) & d$on %in% s))
  .tm_table(f$est.balance.att, by)
  .tm_draws(f$balance.att.boot, by)
  .tm_table(f$est.balance.avg, list(.tm_mean(x, d$on %in% 1:3)))
  ## when only cells before treatment rest on the lone unit, the average over treatment has a standard error
  d <- .tm_lone(.tm_panel(.tm_stay), 4, 20, never = TRUE)
  x <- .tm_expect(d, never = TRUE)
  avg <- .tm_mean(x, d$on %in% 1:3)
  by <- lapply(-2:3, function(s) .tm_mean(x, .tm_ever(d) & d$on %in% s))
  expect_equal(vapply(by, function(m) sum(is.na(m$reps)), 0), c(0, 22, 0, 0, 0, 0))
  expect_false(anyNA(avg$reps))
  for (m in c("gsynth", "cfe")) {
    f <- .tm_jack(d, method = m, r = 0, time.component.from = .tm_nt, balance.period = c(-2, 3))
    .tm_table(f$est.balance.att, by, info = m)
    .tm_table(f$est.balance.avg, list(avg), info = m)
  }
  ## leave one period out
  ## in period 5 the treated units, held out in turn, and unit 20 have an outcome
  d <- .tm_panel(rep(list(6:10), 7), N = 20)
  d$Y[d$time == 5 & d$id > 7 & d$id != 20] <- NA
  f <- .tm_jack(d, loo = TRUE)
  by <- lapply(-4:0, function(s) {
    held <- d$on %in% s & .tm_ever(d)
    .tm_mean(.tm_expect(d, function(q) .tm_ols(q, held = .tm_ever(q) & q$on %in% s), held = held), held)
  })
  expect_equal(vapply(by, function(m) sum(is.na(m$reps)), 0), c(0, 0, 0, 0, 20))
  .tm_table(f$pre.est.att, by)
  .tm_draws(f$pre.att.boot, by)
  said <- "In the leave-one-period-out fits (loo), only one"
  expect_length(gregexpr(said, attr(f, "said"), fixed = TRUE)[[1]], 1)
  expect_match(attr(f, "said"), said, fixed = TRUE)
  expect_equal(.tm_says(f), "")
})

test_that("covariates, absent rows, labels, row order and keep.sims make no difference", {
  d <- .tm_lone(.tm_panel(.tm_leave), 9, 20)
  z <- d[!is.na(d$Y) | .tm_ever(d), ]                         # never-treated units without a row there
  years <- c(1990, 1992, 1993, 1995, 1998, 2000, 2001, 2004, 2007, 2008)
  labels <- paste0("wave", LETTERS[1:10])
  f0 <- .tm_jack(d)
  set.seed(5)
  for (time in list(years, factor(labels, levels = labels))) {
    q <- z[sample(nrow(z)), ]
    q$time <- time[q$time]
    q$id <- paste0("u", 100 + q$id)
    f <- .tm_jack(q)
    expect_equal(.tm_says(f), paste(.tm_one, "period", time[9]))
    for (s in c("est.avg", "est.avg.unit", "est.att", "est.att.off")) {
      expect_equal(f[[s]], f0[[s]], tolerance = 1e-6, info = s)
    }
    expect_equal(unname(f$est.eff.calendar), unname(f0$est.eff.calendar), tolerance = 1e-6)
  }
  f <- .tm_jack(d, formula = Y ~ D + X)
  .tm_all(f, .tm_expect(d, .tm_refit(formula = Y ~ D + X)))
  gone <- .tm_panel(.tm_leave)
  gone$X[is.na(d$Y)] <- NA                                    # the covariate is missing instead of the outcome
  expect_equal(.tm_jack(gone, formula = Y ~ D + X)$est.att, f$est.att, tolerance = 1e-6)
  ## without the stored cell effects
  d <- .tm_lone(.tm_panel(.tm_leave), 9, 20)
  a <- .tm_jack(d)
  b <- .tm_jack(d, keep.sims = FALSE)
  for (s in c("est.avg", "est.avg.unit", "est.att", "est.att.off", "est.eff.calendar", "att.avg.boot", "att.boot")) {
    expect_equal(b[[s]], a[[s]], info = s)
  }
  .tm_table(b$est.avg, list(.tm_mean(.tm_expect(d), d$D == 1)))
})

test_that("estimates do not move, the bootstrap follows the rule, and other fits say and change nothing", {
  d <- .tm_lone(.tm_panel(.tm_leave), 9, 20)
  e <- .tm_ols(d)
  att <- mean(e[d$D == 1])
  plain <- .tm_fit(d)
  boot <- .tm_boot(d)
  two <- .tm_jack(.tm_lone(.tm_panel(.tm_leave), 9, c(20, 21)))
  for (f in list(plain, boot, .tm_jack(d))) expect_equal(f$att.avg, att, tolerance = 1e-6)
  for (f in list(plain, two)) expect_equal(.tm_says(f), "")
  expect_equal(.tm_says(boot), paste(.tm_one, "period 9"))
  expect_true(all(is.na(boot$att.avg.boot)) && all(is.na(boot$est.avg[1, -1])))
  z <- .tm_lone(.tm_panel(.tm_leave), 9, c(20, 21))
  .tm_all(two, .tm_expect(z))
  boot <- .tm_boot(z)
  expect_equal(.tm_says(boot), "")
  expect_equal(as.numeric(boot$att.avg.boot), .tm_draw_means(boot, z), tolerance = 1e-10)
  ## nobody but unit 20 has an outcome in period 9: no effect rests on it
  d$Y[d$time == 9 & d$id != 20] <- NA
  f <- .tm_jack(d)
  expect_equal(.tm_says(f), "")
  expect_false(anyNA(f$att.avg.boot))
})

test_that("without a lone unit, the jackknife gives the numbers of the version before", {
  ## estimate and standard error in version 2.5.4 before the change
  d <- .tm_panel(.tm_leave, factor = 1)
  old <- rbind(fe = c(1.971919, 0.093641, 1.346817, 0.202088), ife = c(2.032900, 0.088143, 1.614232, 0.111397),
               mc = c(1.986489, 0.089290, 1.406715, 0.169585), cfe = c(1.971919, 0.093641, 1.346817, 0.202088))
  for (k in rownames(old)) {
    m <- switch(k, fe = list(), ife = list(method = "ife", r = 1, tol = 1e-7),
                mc = list(method = "mc", lambda = 0.05, tol = 1e-7), cfe = list(method = "cfe", r = 0))
    f <- do.call(.tm_jack, c(list(d), m))
    expect_equal(unname(c(f$est.avg[1, 1:2], f$est.att["1", 1:2])), unname(old[k, ]), tolerance = 1e-5, info = k)
  }
})

test_that("a model with nothing estimated by period loses nothing, matrix completion does", {
  d <- .tm_lone(.tm_panel(.tm_stay), 9, 20)
  by_unit <- function(z) z$Y - tapply(ifelse(z$D == 0, z$Y, NA), z$id, mean, na.rm = TRUE)[as.character(z$id)]
  x <- .tm_expect(d, by_unit, by_period = FALSE)
  for (m in list(list(method = "fe"), list(method = "ife", r = 0), list(method = "gsynth", r = 0),
                 list(method = "cfe", r = 0), list(method = "cfe", r = 0, time.component.from = .tm_nt))) {
    f <- do.call(.tm_jack, c(list(d, force = "unit"), m))
    .tm_all(f, x, info = m$method)
    expect_equal(.tm_says(f), "", info = m$method)
  }
  f <- .tm_jack(d, method = "cfe", r = 0, force = "none")
  expect_equal(.tm_says(f), "")
  expect_false(anyNA(f$att.avg.boot))
  for (force in c("unit", "none")) {
    f <- .tm_jack(d, method = "mc", lambda = 0.05, force = force, tol = 1e-7)
    expect_equal(.tm_says(f), paste(.tm_one, "period 9"), info = force)
    expect_true(all(is.na(f$att.avg.boot)), info = force)
  }
})

test_that("Y.avg: the lone unit matters for the mean prediction, not for the mean outcome", {
  d <- .tm_lone(.tm_panel(.tm_stay), 9, 20)
  f <- .tm_jack(d)
  x <- .tm_expect(d)
  y <- f$Y.avg[match(1:3, f$Y.avg$period), ]
  half <- function(m) stats::qnorm(0.975) * vapply(m, .tm_se, 0)
  over <- function(x) lapply(1:3, function(s) .tm_mean(x, d$D == 1 & d$on == s))
  outcome <- x
  outcome$lone[] <- FALSE
  outcome$full <- d$Y
  outcome$reps <- sapply(1:22, function(j) ifelse(d$id == j, NA, d$Y))
  prediction <- x
  prediction$full <- d$Y - x$full
  prediction$reps <- d$Y - x$reps
  m <- over(outcome)
  expect_equal(y$treated, vapply(m, `[[`, 0, "est"), tolerance = 1e-8)
  expect_equal((y$upper.tr - y$lower.tr) / 2, half(m), tolerance = 1e-6)
  m <- over(prediction)
  expect_equal(lapply(m, function(a) which(is.na(a$reps))), list(integer(0), 1:22, integer(0)))
  expect_equal((y$upper.ct - y$lower.ct) / 2, half(m), tolerance = 1e-5)
})

test_that("with a binary outcome the refit without the lone unit is left out as a whole", {
  d <- .tm_panel(.tm_stay, N = 30, seed = 4)
  set.seed(4)
  d$Y <- as.integer(stats::rnorm(30, sd = 0.5)[d$id] + stats::rnorm(10, sd = 0.5)[d$time] + d$D +
                      stats::rnorm(nrow(d)) > 0)
  d <- .tm_lone(d, 9, 20)
  f <- .tm_jack(d, method = "ife", r = 0, binary = TRUE, tol = 1e-5)
  expect_equal(.tm_says(f), paste(.tm_one, "period 9"))
  expect_match(attr(f, "said"), "1 of 30 jackknife replicates failed")
  expect_length(attr(f, "warned"), 0)
  expect_length(f$att.avg.boot, 29)
  expect_true(all(is.na(f$att.avg.boot)) && all(is.na(f$est.avg[1, -1])))
  expect_false(is.na(f$est.avg[1, 1]))
})

## == 3. Treated units without an outcome before their first treatment ==============

## Unit 1 is treated from the first period and leaves; unit 2 has no outcome before its
## treatment and leaves too.
.tm_late <- .tm_panel(c(list(1:3, 5:7), .tm_leave), factor = 1)
.tm_late$Y[.tm_late$id == 2 & .tm_late$time < 5] <- NA
.tm_rest <- .tm_late[.tm_late$id > 2, ]

## How many units the message names; "" without a message.
.tm_names <- function(f) {
  s <- regmatches(attr(f, "said"), gregexpr("[0-9]+ treated units? ha(s|ve) no outcome before", attr(f, "said")))[[1]]
  paste(sub(" .*", "", s), collapse = " ")
}

## Expected cells, where a cell without an effect in the full data is in no average.
.tm_usable <- function(x) {
  x$seen <- x$seen & !is.na(x$full)
  x
}

test_that("such a unit has no effects, except in a model without unit effects and factors", {
  d <- .tm_late
  e <- .tm_ols(d, never = TRUE)
  use <- !is.na(e)
  tr <- d$D == 1 & use
  expect_equal(unique(d$id[!is.na(d$Y) & !use]), 1:2)
  for (m in c("ife", "cfe")) {
    f <- .tm_fit(d, method = m, r = 0, time.component.from = .tm_nt)
    expect_equal(.tm_cells(f, d)[!is.na(d$Y)], e[!is.na(d$Y)], tolerance = 1e-6, info = m)
    expect_equal(f$att.avg, mean(e[tr]), tolerance = 1e-6, info = m)
    expect_equal(f$att.avg.unit, mean(tapply(e[tr], d$id[tr], mean)), tolerance = 1e-6, info = m)
    for (s in list(list("time", "att", "count", "on"), list("time.off", "att.off", "count.off", "off"))) {
      k <- use & .tm_ever(d) & !is.na(d[[s[[4]]]])
      expect_equal(as.numeric(f[[s[[2]]]]), as.numeric(tapply(e[k], d[[s[[4]]]][k], mean)), tolerance = 1e-6, info = m)
      expect_equal(as.numeric(f[[s[[3]]]]), as.numeric(table(d[[s[[4]]]][k])), info = m)
    }
    expect_equal(unname(f$eff.calendar[, 2]), tabulate(d$time[tr], 10), info = m)
    expect_equal(.tm_names(f), "2", info = m)
    expect_length(attr(f, "warned"), 0)
  }
})

test_that("every result is that of the data without such units", {
  slots <- c("att.avg", "att.avg.unit", "att", "time", "count", "att.off", "time.off", "count.off", "eff.calendar",
             "group.att", "beta", "att.placebo", "att.carryover", "sigma2", "factor")
  options <- list(list(), list(force = "unit"), list(W = "w"), list(formula = Y ~ D + X), list(group = "g"),
                  list(placeboTest = TRUE, placebo.period = c(-1, 0)),
                  list(carryoverTest = TRUE, carryover.period = c(1, 1)))
  for (m in c("ife", "cfe")) for (r in 0:1) for (o in options) {
    info <- paste(c(m, r, names(o)), collapse = " ")
    a <- c(list(method = m, r = r, time.component.from = .tm_nt), o)
    f <- do.call(.tm_fit, c(list(.tm_late), a))
    g <- do.call(.tm_fit, c(list(.tm_rest), a))
    for (s in slots) expect_equal(f[[s]], g[[s]], tolerance = 1e-6, info = paste(info, s), ignore_attr = TRUE)
    expect_equal(unname(f$eff[, match(g$id, f$id)]), unname(g$eff), tolerance = 1e-6, info = info)
    expect_true(all(is.na(f$eff[, f$id %in% 1:2])), info = info)
    expect_equal(c(.tm_names(f), .tm_names(g)), c("2", ""), info = info)
  }
  ## a placebo test that holds out every period before the treatment of unit 1
  d <- .tm_panel(c(list(3:5), .tm_leave))
  held <- .tm_ever(d) & d$on %in% -1:0
  e <- .tm_ols(d, never = TRUE, held = held)
  f <- .tm_fit(d, method = "ife", r = 0, time.component.from = .tm_nt, placeboTest = TRUE, placebo.period = c(-1, 0))
  expect_equal(.tm_cells(f, d), e, tolerance = 1e-6)
  expect_equal(f$att.avg, mean(e[d$D == 1], na.rm = TRUE), tolerance = 1e-6)
  expect_equal(f$att.placebo, mean(e[held], na.rm = TRUE), tolerance = 1e-6)
  expect_equal(.tm_names(f), "1")
  ## period effects only, or an intercept only: the unit keeps its effects
  d <- .tm_late
  never <- !.tm_ever(d)
  k <- d$D == 1 & !is.na(d$Y)
  by_period <- d$Y - tapply(d$Y[never], d$time[never], mean)[d$time]
  fits <- list(.tm_fit(d, method = "ife", r = 0, force = "time", time.component.from = .tm_nt),
               .tm_fit(d, method = "cfe", r = 0, force = "time", time.component.from = .tm_nt),
               .tm_fit(d, method = "ife", r = 0, force = "none", time.component.from = .tm_nt))
  for (j in 1:3) {
    e <- if (j < 3) by_period else d$Y - mean(d$Y[never])
    expect_equal(.tm_cells(fits[[j]], d)[k], as.numeric(e[k]), tolerance = 1e-6)
    expect_equal(fits[[j]]$att.avg, mean(e[k]), tolerance = 1e-6)
    expect_equal(.tm_names(fits[[j]]), "")
  }
})

test_that("jackknife and bootstrap draws leave such units out", {
  d <- .tm_late
  x <- .tm_usable(.tm_expect(d, never = TRUE))
  factor <- .tm_refit(method = "ife", r = 1, time.component.from = .tm_nt)
  rest <- function(q, ...) replace(rep(NA_real_, nrow(q)), q$id > 2, factor(q[q$id > 2, ], never = TRUE))
  for (m in list(list(method = "ife", r = 0), list(method = "cfe", r = 0), list(method = "ife", r = 1))) {
    info <- paste(m, collapse = " ")
    f <- do.call(.tm_jack, c(list(d, time.component.from = .tm_nt), m))
    .tm_all(f, if (m$r == 0) x else .tm_usable(.tm_expect(d, rest)), info = info)
    .tm_quiet(f, 22, info)
    for (j in 1:22) expect_true(all(is.na(f$eff.boot[, f$id[f$colnames.boot[[j]]] %in% 1:2, j])), info = info)
    expect_equal(.tm_names(f), "2", info = info)
  }
  f <- .tm_boot(d, method = "ife", r = 0, time.component.from = .tm_nt)
  draws <- vapply(f$colnames.boot, function(u) {
    z <- do.call(rbind, lapply(seq_along(u), function(i) transform(d[d$id == f$id[u[i]], ], id = i)))
    mean(.tm_ols(z, never = TRUE)[z$D == 1], na.rm = TRUE)
  }, 0)
  expect_equal(as.numeric(f$att.avg.boot), as.numeric(draws), tolerance = 1e-6)
  expect_equal(unname(f$est.avg[1, 1:2]), c(mean(x$full[d$D == 1], na.rm = TRUE), stats::sd(draws)), tolerance = 1e-6)
})

## Unit 1 has an outcome before treatment in period 4 only, where unit 20 is alone.
.tm_only <- .tm_lone(.tm_panel(.tm_stay), 4, 20, never = TRUE)
.tm_only$Y[.tm_only$id == 1 & .tm_only$time %in% c(1:3, 5)] <- NA

test_that("the effects of a unit rest on the one unit that its only pre-treatment outcome needs", {
  ## unit 1's only outcome before treatment is in period 4, where unit 20 is the only
  ## never-treated unit, so no refit without unit 20 has an effect of unit 1
  d <- .tm_only
  x <- .tm_expect(d, never = TRUE)
  one <- d$id == 1
  tr <- d$D == 1 & x$seen
  expect_true(all(is.na(x$reps[one, 20])))
  expect_false(anyNA(x$reps[tr & !one, 20]))
  x$lone <- x$lone | one
  x$reps[one, ] <- NA
  for (m in c("gsynth", "cfe")) {
    f <- .tm_jack(d, method = m, r = 0, time.component.from = .tm_nt)
    expect_identical(which(.tm_cells(f, d, f$lone.cells) == 1 & tr), which(one & tr), info = m)
    .tm_all(f, x, info = m)
    .tm_quiet(f, 22, info = m)
    ## the averages with unit 1 have no standard error, those without it have the usual one
    by_period <- lapply(6:10, function(p) .tm_mean(x, d$D == 1 & d$time == p))
    expect_identical(is.na(vapply(by_period, .tm_se, 0)), 6:10 %in% d$time[one & tr], info = m)
    .tm_table(estimand(f, "att", "calendar.time")[, c("estimate", "se")], by_period, info = m)
  }
})

test_that("in the jackknife, the cells of a unit without effects make no average missing", {
  ## the untreated cell of unit 1 in period 7 is lost in the refit without unit 20
  lost <- .tm_lone(.tm_panel(c(list(1:3), rep(list(5:6), 4), rep(list(6:8), 4))), 7, 20, never = TRUE)
  ## only unit 1 leaves treatment
  leaves <- .tm_panel(c(list(1:3), .tm_stay))
  for (d in list(lost, leaves)) for (m in c("ife", "cfe")) {
    f <- .tm_jack(d, method = m, r = 0, time.component.from = .tm_nt)
    .tm_all(f, .tm_usable(.tm_expect(d, never = TRUE)), info = m)
    .tm_quiet(f, 22, m)
  }
})

test_that("cross-validation and the forward rule choose the rank of the data without such units", {
  d <- .tm_panel(c(list(1:3), rep(list(10:14), 4), rep(list(12:14), 3)), N = 30, TT = 14, factor = 1.5)
  for (cv in c("rolling", "block", "loo", "all_units", "forward")) {
    f <- lapply(list(d, d[d$id > 1, ]), .tm_fit, method = "ife", CV = TRUE, r = c(0, 2), cv.method = cv, k = 5,
                seed = 1, tol = 1e-6, time.component.from = .tm_nt)
    expect_equal(c(f[[1]]$r.cv, f[[2]]$r.cv), c(1, 1), info = cv, ignore_attr = TRUE)
    expect_equal(f[[1]]$att.avg, f[[2]]$att.avg, tolerance = 1e-5, info = cv)
    expect_equal(.tm_names(f[[1]]), "1", info = cv)
  }
})

test_that("the periods after the treatment of such a unit do not limit the ranks tried", {
  ## unit 1 has one untreated period after its treatment
  d <- .tm_panel(c(list(10:13), rep(list(10:14), 7)), N = 30, TT = 14, factor = 1.5)
  d$Y[d$id == 1 & d$time < 10] <- NA
  for (cv in c("rolling", "block", "loo", "all_units")) {
    f <- lapply(list(d, d[d$id > 1, ]), .tm_fit, method = "ife", CV = TRUE, r = c(0, 2), cv.method = cv, k = 5,
                seed = 1, tol = 1e-6, time.component.from = .tm_nt)
    expect_equal(c(f[[1]]$r.cv, f[[2]]$r.cv), c(1, 1), info = cv, ignore_attr = TRUE)
    expect_equal(f[[1]]$CV.out[, 1], 0:2, info = cv, ignore_attr = TRUE)
  }
})

test_that("fect() stops when no treated unit has an outcome before its first treatment", {
  leave <- .tm_panel(list(1:3, 1:4, 4:6))
  leave$Y[leave$id == 3 & leave$time < 4] <- NA
  stop <- "No treated unit has an outcome before its first treatment"
  for (m in c("ife", "cfe")) for (r in 0:1) for (fit in list(.tm_fit, .tm_boot, .tm_jack)) {
    expect_error(fit(leave, method = m, r = r, time.component.from = .tm_nt), stop, info = paste(m, r))
  }
  ## a placebo test that holds out every outcome before treatment
  d <- .tm_panel(rep(list(3:6), 4))
  for (m in c("ife", "cfe")) for (fit in list(.tm_fit, .tm_boot, .tm_jack)) {
    expect_error(fit(d, method = m, r = 0, time.component.from = .tm_nt, placeboTest = TRUE, placebo.period = c(-1, 0)),
                 paste(stop, "outside the placebo periods"), info = m)
  }
  ## factors need such an outcome too; period effects alone do not
  said <- tryCatch(.tm_fit(leave, method = "ife", r = 1, force = "time", time.component.from = .tm_nt),
                   error = conditionMessage)
  expect_match(said, stop)
  expect_no_match(said, "placebo")
  f <- .tm_fit(leave, method = "ife", r = 0, force = "time", time.component.from = .tm_nt)
  k <- leave$D == 1
  gap <- leave$Y - tapply(leave$Y[leave$id > 3], leave$time[leave$id > 3], mean)[leave$time]
  expect_equal(f$att.avg, mean(gap[k]), tolerance = 1e-6)
})
