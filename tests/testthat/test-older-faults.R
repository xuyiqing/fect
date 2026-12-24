## Results that were wrong, missing or not available in version 2.5.4, one block for each.
##
## Expected values are worked out here from the data: effects by lm() on the untreated
## cells, standard errors by an explicit loop over the units left out.

.of_nt <- "nevertreated"

## -- data -----------------------------------------------------------------------

## Event times of one unit: `on` counts from the start of a spell (1 is its first
## period), `off` from its end (1 is the first period after it).
.of_times <- function(D) {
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
## `factor` is the size of a common factor with unit loadings.
.of_panel <- function(spells, N, TT, seed = 1, factor = 0) {
  set.seed(seed)
  spells <- c(spells, rep(list(integer(0)), N - length(spells)))
  d <- data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N))
  d$D <- as.integer(unlist(lapply(spells, function(s) seq_len(TT) %in% s)))
  d[c("on", "off")] <- do.call(rbind, lapply(split(d$D, d$id), .of_times))
  d$X <- stats::rnorm(nrow(d))
  d$w <- rep(c(1, 2, 1, 5, 1, 3), length.out = N)[d$id]
  d$Y <- 20 + stats::rnorm(N)[d$id] + stats::rnorm(TT)[d$time] + 2 * d$D + 0.5 * d$X +
    factor * stats::rnorm(N)[d$id] * stats::rnorm(TT)[d$time] + stats::rnorm(nrow(d), sd = 0.3)
  d
}
.of_ever <- function(d) d$id %in% d$id[d$D == 1]
.of_blank <- function(d, rows) {
  d$Y[rows] <- NA
  d
}

## -- fits -----------------------------------------------------------------------

.of_said <- function(expr) {
  said <- character(0)
  value <- withCallingHandlers(expr,
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) invokeRestart("muffleWarning"))
  list(value = value, said = paste(said, collapse = " "))
}
.of_fit <- function(d, ..., formula = Y ~ D, index = c("id", "time"), method = "fe", CV = FALSE,
                    tol = 1e-9) {
  r <- .of_said(fect(formula, data = d, index = index, method = method, CV = CV, tol = tol,
                     max.iteration = 20000, min.T0 = 1, parallel = FALSE, ...))
  attr(r$value, "said") <- r$said
  r$value
}
.of_jack <- function(d, ...) .of_fit(d, se = TRUE, vartype = "jackknife", keep.sims = TRUE, ...)
.of_boot <- function(d, ..., nboots = 30) {
  .of_fit(d, se = TRUE, vartype = "bootstrap", nboots = nboots, seed = 1, keep.sims = TRUE, ...)
}
## The value of `expr`, or a failed check that shows its error.
.of_runs <- function(expr, info = NULL) {
  f <- tryCatch(expr, error = function(e) trimws(conditionMessage(e)))
  if (!is.character(f)) return(f)
  fail(paste(c(info, "stopped:", f), collapse = " "))
  NULL
}
## The effect of each row of the data.
.of_cells <- function(f, d) f$eff[cbind(match(d$time, f$rawtime), match(d$id, f$id))]

## -- expected values ------------------------------------------------------------

## A regression on the rows `use`, and for every row of the data its design (rows with a
## level that the regression has not seen have none).
.of_regress <- function(d, formula, use, w = NULL) {
  d$.w <- if (is.null(w)) 1 else d[[w]]
  environment(formula) <- environment()
  r <- stats::lm(formula, d[use & !is.na(d$Y), ], weights = .w)
  known <- !is.na(d$Y)
  for (v in names(r$xlevels)) known <- known & eval(str2lang(v), d) %in% r$xlevels[[v]]
  b <- stats::coef(r)
  list(b = ifelse(is.na(b), 0, b), rows = which(known), space = qr(t(stats::model.matrix(r))),
       X = stats::model.matrix(stats::delete.response(stats::terms(r)), d[known, ], xlev = r$xlevels))
}
## X b, and NA where the data of the regression do not identify it.
.of_predict <- function(r, X) {
  identified <- colSums(qr.resid(r$space, t(X))^2) < 1e-12
  ifelse(identified, drop(X %*% r$b), NA_real_)
}

## Outcome minus the prediction of a regression on the untreated cells that are not held out.
.of_lm <- function(d, formula = Y ~ factor(id) + factor(time), held = rep(FALSE, nrow(d)), w = NULL) {
  r <- .of_regress(d, formula, d$D == 0 & !held, w)
  e <- rep(NA_real_, nrow(d))
  e[r$rows] <- d$Y[r$rows] - .of_predict(r, r$X)
  e
}

## The same with never-treated units only: the regression is on their cells, and a unit
## is compared with its own mean before its first treatment.
.of_never <- function(d, formula = Y ~ factor(id) + factor(time), w = NULL) {
  never <- !.of_ever(d)
  z <- d
  z$id[!never] <- z$id[never & !is.na(z$Y)][1]
  r <- .of_regress(z, formula, never, w)
  v <- if (is.null(w)) rep(1, nrow(d)) else d[[w]]
  first <- tapply(ifelse(d$D == 1, d$time, Inf), d$id, min)[as.character(d$id)]
  e <- rep(NA_real_, nrow(d))
  for (u in unique(d$id)) {
    k <- which(d$id[r$rows] == u)
    all <- r$rows[k]
    own <- d$time[all] < first[all]
    if (!any(own)) next
    share <- v[all] * own / sum((v[all] * own))
    X <- r$X[k, , drop = FALSE]
    X <- X - rep(drop(share %*% X), each = length(k))
    e[all] <- d$Y[all] - sum(share * d$Y[all]) - .of_predict(r, X)
  }
  e
}

## The average over `rows` that have an effect in the full data, with its value in each
## jackknife refit.
.of_mean <- function(d, effects, rows, w = NULL) {
  v <- if (is.null(w)) rep(1, nrow(d)) else d[[w]]
  rows <- rows & !is.na(effects(d, rep(TRUE, nrow(d))))
  avg <- function(k) {
    e <- effects(d[k, ], k)
    use <- rows[k] & !is.na(d$Y[k])
    if (any(use)) sum((e * v[k])[use]) / sum(v[k][use]) else NA_real_
  }
  list(est = avg(rep(TRUE, nrow(d))), reps = vapply(unique(d$id), function(j) avg(d$id != j), 0))
}
.of_se <- function(m) {
  r <- m$reps[!is.na(m$reps)]
  N <- length(m$reps)
  sqrt(stats::var(N * m$est - (N - 1) * r) / length(r))
}
## A one-row table: its estimate and standard error.
.of_row <- function(got, m, info = NULL, tol = 1e-5) {
  got <- as.matrix(got)
  expect_equal(unname(got[1, 1:2]), c(m$est, .of_se(m)), tolerance = tol, info = info)
}

## -- figures --------------------------------------------------------------------

## What the layers of a figure draw, without its reference lines.
.of_drawn <- function(p) {
  if (inherits(p, "fect_plot_return")) p <- p[[1]]
  b <- ggplot2::ggplot_build(p)
  kind <- vapply(p$layers, function(l) class(l$geom)[1], "")
  list(kind = kind, data = b$data)
}
.of_ribbon <- function(f, ...) {
  p <- .of_said(plot(f, type = "counterfactual", ...))$value
  a <- .of_drawn(p)
  k <- which(a$kind == "GeomRibbon")
  if (!length(k)) return(NULL)
  as.matrix(do.call(rbind, a$data[k])[c("ymin", "ymax")])
}

## == Fits =======================================================================

test_that("cfe with region-by-period effects and missing outcomes is the regression on the untreated cells", {
  d <- .of_panel(list(4:5, 4:5), N = 8, TT = 5)
  region <- ifelse(d$id %in% c(1, 3, 4, 5), 1, 2)
  d$rt <- region * 100 + d$time
  d$season <- d$time %% 2
  big <- .of_panel(c(rep(list(6:10), 3), rep(list(8:10), 3)), N = 20, TT = 10)
  big$rt <- (big$id %% 2) * 100 + big$time
  set.seed(5)
  big <- .of_blank(big, sample(which(big$D == 0 & big$id > 6), 8))
  k <- d$id == 3 & d$time == 2
  cases <- list(list(d, "rt"), list(.of_blank(d, k), "rt"), list(.of_blank(d, k), "season"), list(big, "rt"))
  for (i in seq_along(cases)) {
    z <- cases[[i]][[1]]
    extra <- cases[[i]][[2]]
    tr <- z$D == 1
    for (force in c("unit", "two-way")) for (from in c("notyettreated", .of_nt)) {
      info <- paste("case", i, force, from)
      f <- .of_fit(z, method = "cfe", r = 0, force = force, index = c("id", "time", extra),
                   time.component.from = from, tol = 1e-11)
      form <- if (extra == "rt") Y ~ factor(id) + factor(rt)
              else if (force == "unit") Y ~ factor(id) + factor(season)
              else Y ~ factor(id) + factor(time)
      e <- if (from == .of_nt) .of_never(z, form) else .of_lm(z, form)
      expect_equal(f$att.avg, mean(e[tr]), tolerance = 1e-5, info = info)
      expect_equal(.of_cells(f, z)[tr], e[tr], tolerance = 1e-4, info = info)
    }
  }
  ## its standard error
  f <- .of_jack(big, method = "cfe", r = 0, index = c("id", "time", "rt"), tol = 1e-10)
  m <- .of_mean(big, function(z, k) .of_lm(z, Y ~ factor(id) + factor(rt)), big$D == 1)
  .of_row(f$est.avg, m, tol = 1e-4)
})

## Regions and industries that units change, some of them without ever being treated.
.of_movers <- function() {
  d <- .of_panel(c(rep(list(6:8), 3), rep(list(7:8), 3)), N = 18, TT = 8)
  set.seed(7)
  moves <- d$id %in% c(2, 5, 8, 9, 12, 13, 16) & d$time >= sample(3:7, 18, TRUE)[d$id]
  d$region <- 1 + (d$id + moves) %% 2
  d$industry <- 1 + (d$id + (d$time >= sample(2:7, 18, TRUE)[d$id])) %% 3
  d$rt <- d$region * 100 + d$time
  shock <- stats::rnorm(16, sd = 0.5)
  d$Y <- d$Y + 1.5 * d$region + c(0, 1, -2)[d$industry] + shock[(d$region - 1) * 8 + d$time]
  d
}
## cfe fits with the extra effects `extra` against the regression with the same effects.
.of_same <- function(d, extra, forces = c("two-way", "unit")) {
  for (force in forces) for (from in c("notyettreated", .of_nt)) {
    info <- paste(c(force, from, extra), collapse = " ")
    form <- stats::reformulate(c("factor(id)", if (force == "two-way") "factor(time)", paste0("factor(", extra, ")")), "Y")
    e <- if (from == .of_nt) .of_never(d, form) else .of_lm(d, form)
    f <- .of_fit(d, method = "cfe", r = 0, force = force, index = c("id", "time", extra),
                 time.component.from = from, tol = 1e-11)
    k <- .of_ever(d)
    expect_false(anyNA(e[k & !is.na(d$Y)]), info = info)
    expect_equal(.of_cells(f, d)[k], e[k], tolerance = 1e-5, info = info)
    expect_equal(f$att.avg, mean(e[d$D == 1]), tolerance = 1e-6, info = info)
  }
}

test_that("cfe with units that change groups is the regression on the untreated cells", {
  d <- .of_movers()
  changes <- tapply(ifelse(d$D == 0, d$region, NA), d$id, function(g) length(unique(g[!is.na(g)])))
  expect_gte(sum(changes == 2), 5)
  .of_same(d, "region", c("two-way", "unit"))
  .of_same(d, "rt", c("two-way", "unit"))
  ## its standard errors
  form <- Y ~ factor(id) + factor(time) + factor(region)
  for (from in c("notyettreated", .of_nt)) {
    f <- .of_jack(d, method = "cfe", r = 0, index = c("id", "time", "region"), time.component.from = from, tol = 1e-10)
    m <- .of_mean(d, function(z, k) if (from == .of_nt) .of_never(z, form) else .of_lm(z, form), d$D == 1)
    .of_row(f$est.avg, m, from)
  }
})

test_that("cfe with two sets of extra effects is the regression with both", {
  d <- .of_movers()
  .of_same(d, c("region", "industry"))
  .of_same(d, c("rt", "industry"))
  set.seed(9)
  .of_same(.of_blank(d, sample(which(d$D == 0 & d$id > 6), 5)), c("region", "industry"), "two-way")
})

test_that("a region without an untreated outcome in a period has no effects there", {
  d <- .of_panel(c(rep(list(6:8), 4), rep(list(7:8), 4)), N = 20, TT = 8, seed = 3)
  d$region <- 1 + d$id %% 2
  d$rt <- d$region * 100 + d$time
  form <- Y ~ factor(id) + factor(rt)
  one <- d$region == 1
  cases <- list(list(d$D == 0 & one & d$time == 7, "notyettreated", 7),
                list(!.of_ever(d) & one & d$time == 7, .of_nt, 7),
                list(!.of_ever(d) & one & d$time == 3, .of_nt, 3))
  for (a in cases) {
    z <- .of_blank(d, a[[1]])
    from <- a[[2]]
    p <- a[[3]]
    effects <- function(q, k) if (from == .of_nt) .of_never(q, form) else .of_lm(q, form)
    e <- effects(z)
    ever <- .of_ever(z)
    expect_identical(which(ever & !is.na(z$Y) & is.na(e)), which(ever & one & z$time == p))
    m <- .of_mean(z, effects, z$D == 1)
    for (fit in list(.of_fit, .of_jack)) {
      f <- .of_runs(fit(z, method = "cfe", r = 0, index = c("id", "time", "rt"), time.component.from = from), paste(from, p))
      if (is.null(f)) next
      info <- paste(from, p, if (is.null(f$est.avg)) "without se" else "with se")
      expect_equal(.of_cells(f, z)[ever], e[ever], tolerance = 1e-5, info = info)
      expect_equal(f$att.avg, m$est, tolerance = 1e-6, info = info)
      by <- vapply(f$time, function(s) mean(e[ever & z$on %in% s], na.rm = TRUE), 0)
      expect_equal(unname(f$att), by, tolerance = 1e-5, info = info)
      expect_match(attr(f, "said"), paste0("period ", p, "\\b"), info = info)
      if (!is.null(f$est.avg)) .of_row(f$est.avg, m, info)
    }
  }
  ## a draw without such an outcome has no effects there either
  z <- .of_blank(d, d$D == 0 & one & d$time == 7 & d$id <= 16)
  f <- .of_boot(z, method = "cfe", r = 0, index = c("id", "time", "rt"), nboots = 20)
  without <- vapply(f$colnames.boot, function(u) !any(f$id[u] %in% c(18, 20)), NA)
  expect_true(any(without) && !all(without))
  for (j in seq_along(without)) {
    u <- f$id[f$colnames.boot[[j]]]
    e <- f$eff.boot[7, seq_along(u), j]
    expect_identical(all(is.na(e[u %in% seq(2, 8, 2)])), without[j] || !any(u %in% seq(2, 8, 2)))
    expect_false(anyNA(e[u %in% seq(1, 7, 2)]))
  }
})

test_that("fect() with a moderator has period effects by its groups", {
  form <- Y ~ factor(id) + factor(paste(time, M))
  d <- .of_panel(c(rep(list(5:8), 4), rep(list(7:8), 4)), N = 20, TT = 8, seed = 3)
  set.seed(11)
  shock <- stats::rnorm(16)
  own <- d$Y
  d$M <- d$id %% 2
  moves <- transform(d, M = (id + (id %% 3 == 0 & time >= 4)) %% 2)
  d$Y <- own + shock[d$M * 8 + d$time]
  moves$Y <- own + shock[moves$M * 8 + moves$time]
  some <- sample(which(d$D == 0), 12)
  none <- function(d) .of_blank(d, d$M == 1 & d$time == 8 & d$D == 0)
  cases <- list("missing outcomes" = list(.of_blank(d, some), TRUE),
                "groups that change" = list(moves, FALSE),
                "groups that change, missing outcomes" = list(.of_blank(moves, some), FALSE),
                "no untreated outcome" = list(none(d), TRUE),
                "groups that change, no untreated outcome" = list(none(moves), FALSE))
  for (n in names(cases)) {
    z <- cases[[n]][[1]]
    lost <- grepl("no untreated", n)
    e <- .of_lm(z, form)
    tr <- z$D == 1 & !is.na(z$Y)
    expect_identical(which(tr & is.na(e)), which(lost & tr & z$M == 1 & z$time == 8))
    ## one set of period effects gives other numbers
    expect_gt(max(abs(.of_lm(z) - e)[tr], na.rm = TRUE), 0.2)
    f <- .of_fit(z, moderator = "M", moderator.fix = cases[[n]][[2]])
    expect_equal(f$att.avg, mean(e[tr], na.rm = TRUE), tolerance = 1e-6, info = n)
    expect_equal(.of_cells(f, z)[tr], e[tr], tolerance = 1e-5, info = n)
    if (lost) expect_match(attr(f, "said"), "period 8\\b", info = n)
    else expect_no_match(attr(f, "said"), "counterfactual", info = n)
  }
  ## by default a unit keeps its group from the last period before treatment
  last <- tapply(ifelse(moves$D == 0, moves$time, 0), moves$id, max)
  fixed <- transform(moves, M = M[match(paste(id, last[id]), paste(id, time))])
  expect_false(identical(fixed$M, moves$M))
  f <- .of_fit(.of_blank(moves, some), moderator = "M")
  z <- .of_blank(fixed, some)
  expect_equal(f$att.avg, mean(.of_lm(z, form)[z$D == 1]), tolerance = 1e-6)
  ## standard errors of the refits with the same period effects
  for (n in c("missing outcomes", "no untreated outcome")) {
    z <- cases[[n]][[1]]
    f <- .of_jack(z, moderator = "M")
    .of_row(f$est.avg, .of_mean(z, function(q, k) .of_lm(q, form), z$D == 1), n)
  }
})

test_that("cfe without unit and period effects and without factors keeps its intercept", {
  d <- .of_panel(list(4:5, 4:5), N = 7, TT = 5)
  d$grp <- ifelse(d$id %in% c(1, 3, 4), 1, 2)
  d$rt <- d$grp * 10 + d$time
  tr <- d$D == 1
  cfe <- function(...) .of_fit(d, method = "cfe", r = 0, force = "none", ...)
  expect_equal(cfe()$att.avg, mean(d$Y[tr]) - mean(d$Y[!tr]), tolerance = 1e-6)
  expect_equal(cfe(time.component.from = .of_nt)$att.avg, mean(d$Y[tr]) - mean(d$Y[!.of_ever(d)]), tolerance = 1e-6)
  expect_equal(.of_cells(cfe(), d)[tr], d$Y[tr] - mean(d$Y[!tr]), tolerance = 1e-6)
  expect_equal(cfe(index = c("id", "time", "grp"))$att.avg, mean(.of_lm(d, Y ~ factor(grp))[tr]), tolerance = 1e-6)
  expect_equal(cfe(index = c("id", "time", "rt"))$att.avg, mean(.of_lm(d, Y ~ factor(rt))[tr]), tolerance = 1e-6)
  expect_equal(cfe(formula = Y ~ D + X)$att.avg, mean(.of_lm(d, Y ~ X)[tr]), tolerance = 1e-6)
  f <- .of_jack(d, method = "cfe", r = 0, force = "none")
  .of_row(f$est.avg, .of_mean(d, function(z, k) .of_lm(z, Y ~ 1), tr))
})

test_that("with never-treated units, a period without their outcomes has no effects", {
  before <- .of_panel(rep(list(5:6), 3), N = 8, TT = 6)
  before <- .of_blank(before, before$time == 3 & before$id > 3)
  ## in period 5 units 3 and 4 are not yet treated, but no never-treated unit has an outcome
  during <- .of_panel(c(rep(list(4:6), 2), rep(list(6), 2)), N = 9, TT = 6)
  during <- .of_blank(during, during$time == 5 & during$id > 4)
  models <- list(list(method = "fe", r = 0), list(method = "ife", r = 0), list(method = "cfe", r = 0),
                 list(method = "gsynth", r = 0),
                 list(method = "ife", r = 1), list(method = "gsynth", r = 1))
  for (n in c("before", "during")) for (m in models) {
    d <- get(n)
    p <- if (n == "before") 3 else 5
    info <- paste(n, m$method, m$r)
    a <- c(m, list(time.component.from = .of_nt))
    f <- do.call(.of_fit, c(list(d), a))
    ever <- .of_ever(d)
    e <- .of_cells(f, d)
    expect_false(any(is.finite(e[ever & d$time == p])), info = info)
    ## the other cells are those of the data without that period
    rest <- d[d$time != p, ]
    g <- do.call(.of_fit, c(list(rest), a))
    want <- if (m$r == 0) .of_never(rest) else .of_cells(g, rest)
    k <- .of_ever(rest)
    expect_equal(e[ever & d$time != p], want[k], tolerance = if (m$r == 0) 1e-6 else 1e-4, info = info)
    expect_equal(f$att.avg, mean(want[rest$D == 1]), tolerance = 1e-4, info = info)
    ## effects by event time leave the cells out
    if (m$r == 0) {
      s <- f$time[is.finite(f$att)]
      by <- vapply(s, function(s) mean(want[k & rest$on %in% s], na.rm = TRUE), 0)
      expect_equal(unname(f$att[match(s, f$time)]), by, tolerance = 1e-6, info = info)
      expect_setequal(s, rest$on[k & !is.na(want)])
    }
    expect_match(attr(f, "said"), paste0("\\b", p, "\\b"), info = info)
  }
  ## standard errors: those of the data without that period
  for (n in c("before", "during")) {
    d <- get(n)
    p <- if (n == "before") 3 else 5
    for (m in c("gsynth", "fe", "ife", "cfe")) {
      f <- .of_jack(d, method = m, r = 0, time.component.from = .of_nt)
      g <- .of_jack(d[d$time != p, ], method = m, r = 0, time.component.from = .of_nt)
      expect_false(anyNA(g$est.avg), info = paste(n, m))
      expect_equal(f$est.avg, g$est.avg, tolerance = 1e-6, info = paste(n, m))
    }
  }
  ## a unit whose only outcome before treatment is in such a period has no effects at all
  d <- .of_blank(before, before$id == 1 & before$time %in% c(1, 2, 4))
  want <- .of_never(d)
  expect_true(all(is.na(want[d$id == 1])))
  for (m in c("fe", "ife", "cfe", "gsynth")) {
    f <- .of_fit(d, method = m, r = 0, time.component.from = .of_nt)
    expect_equal(.of_cells(f, d)[.of_ever(d)], want[.of_ever(d)], tolerance = 1e-6, info = m)
    expect_equal(f$att.avg, mean(want[d$D == 1], na.rm = TRUE), tolerance = 1e-6, info = m)
  }
})

test_that("never-treated cfe runs with one control unit", {
  d <- .of_panel(rep(list(4:6), 3), N = 4, TT = 6)
  gap <- d$Y - d$Y[d$id == 4][d$time]
  want <- vapply(1:3, function(i) mean(gap[d$id == i & d$time > 3]) - mean(gap[d$id == i & d$time < 4]), 0)
  for (m in c("ife", "gsynth", "cfe")) for (fit in list(.of_fit, .of_jack)) {
    f <- .of_runs(fit(d, method = m, r = 0, time.component.from = .of_nt), m)
    if (is.null(f)) next
    expect_equal(f$att.avg, mean(want), tolerance = 1e-6, info = m)
    expect_equal(unname(colMeans(f$eff[4:6, 1:3])), want, tolerance = 1e-6, info = m)
  }
})

test_that("with never-treated units, the coefficients on Z by blocks of periods enter the effects", {
  ## both covariates are larger for the treated units, and their coefficients differ by block
  d <- .of_panel(list(6:9, 6:9, 7:9, 8:9, 6:9), N = 16, TT = 9, seed = 11)
  d$Z1 <- stats::rnorm(16)[d$id] + .of_ever(d)
  d$Z2 <- stats::runif(16)[d$id] + .of_ever(d)
  d$block <- (d$time + 2) %/% 3
  d$period <- d$time
  d$Y <- d$Y + d$Z1 * c(0, 1.5, -1)[d$block] + d$Z2 * c(0, 2, 1)[d$block]
  tr <- d$D == 1
  fit <- function(...) .of_jack(d, method = "cfe", r = 0, Z = c("Z1", "Z2"), time.component.from = .of_nt, tol = 1e-8, ...)
  forms <- list("two-way" = Y ~ factor(id) + factor(time) + Z1:factor(g) + Z2:factor(g),
                unit = Y ~ factor(id) + Z1:factor(g) + Z2:factor(g))
  for (force in names(forms)) for (g in c("block", "period")) {
    if (force == "unit" && g == "period") next
    info <- paste(force, g)
    d$g <- d[[g]]
    effects <- function(d, k) .of_never(d, forms[[force]])
    e <- effects(d)
    expect_false(anyNA(e[tr]))
    f <- fit(force = force, gamma = g)
    expect_equal(.of_cells(f, d)[tr], e[tr], tolerance = 1e-5, info = info)
    expect_equal(f$att.avg, mean(e[tr]), tolerance = 1e-5, info = info)
    .of_row(f$est.avg, .of_mean(d, effects, tr), info)
    for (s in 1:4) .of_row(f$est.att[match(s, f$time), , drop = FALSE], .of_mean(d, effects, tr & d$on == s), paste(info, s))
    ## one block for each period is the default
    if (g == "period") expect_equal(f$est.avg, fit(force = force)$est.avg, tolerance = 1e-8)
  }
})

## == Averages ===================================================================

test_that("the average after carryover.rm uses the weights", {
  d <- .of_panel(rep(list(3:4), 4), N = 10, TT = 7)
  removed <- d$off %in% 1 & .of_ever(d)
  for (w in list(NULL, "W", "W.agg")) {
    a <- list(d, carryover.rm = 1)
    if (length(w)) a[[w]] <- "w"
    f <- do.call(.of_jack, a)
    m <- .of_mean(d, function(z, k) .of_lm(z, held = removed[k], w = if (identical(w, "W")) "w"),
                  removed, if (length(w)) "w")
    .of_row(f$est.carry.att, m, info = w)
  }
})

test_that("never-treated fits run a carryover test with weights, and the average uses them", {
  d <- .of_panel(c(rep(list(3:4), 3), rep(list(5:6), 3)), N = 14, TT = 8)
  after <- .of_ever(d) & d$off %in% 1:2
  for (o in list("none", "W", "W.est", "W.agg")) for (method in c("ife", "cfe")) {
    info <- paste(method, o)
    a <- list(d, method = method, r = 0, time.component.from = .of_nt, carryoverTest = TRUE,
              carryover.period = c(1, 2))
    if (o != "none") a[[o]] <- "w"
    fit.w <- if (o %in% c("W", "W.est")) "w"
    mean.w <- if (o %in% c("W", "W.agg")) "w"
    average <- function(rows) .of_mean(d, function(z, k) .of_never(z, w = fit.w), rows, mean.w)
    carry <- average(after)
    f <- .of_runs(do.call(.of_fit, a), info)
    if (!is.null(f)) expect_equal(f$att.carryover, carry$est, tolerance = 1e-6, info = info)
    f <- .of_runs(do.call(.of_jack, a), info)
    if (is.null(f)) next
    .of_row(f$est.carryover, carry, info)
    .of_row(f$est.avg, average(d$D == 1), info)
  }
})

test_that("a refit without treated cells in one held-out period averages the cells it has", {
  ## only unit 1 has an outcome at event time -1
  d <- .of_panel(c(list(5:6), rep(list(4:6), 2)), N = 9, TT = 6)
  d <- .of_blank(d, d$id %in% 2:3 & d$on %in% -1)
  held <- .of_ever(d) & d$on %in% -1:0
  m <- .of_mean(d, function(z, k) .of_lm(z, held = held[k]), held)
  expect_false(anyNA(m$reps))
  f <- .of_jack(d, placeboTest = TRUE, placebo.period = c(-1, 0))
  .of_row(f$est.placebo, m)
  expect_equal(as.numeric(f$att.placebo.boot), m$reps, tolerance = 1e-6)
  ## only unit 1 has an outcome in the second period after treatment
  d <- .of_panel(c(list(3:4), rep(list(3:5), 2)), N = 9, TT = 7)
  d <- .of_blank(d, d$id %in% 2:3 & d$off %in% 2)
  after <- .of_ever(d) & d$off %in% 1:2
  m <- .of_mean(d, function(z, k) .of_lm(z, held = after[k]), after)
  expect_false(anyNA(m$reps))
  f <- .of_jack(d, carryoverTest = TRUE, carryover.period = c(1, 2))
  .of_row(f$est.carryover, m)
  expect_equal(as.numeric(f$att.carryover.boot), m$reps, tolerance = 1e-6)
})

test_that("est.balance.avg with fill.missing averages the balanced cells that have an outcome", {
  d <- .of_panel(c(rep(list(4:6), 4), list(6)), N = 11, TT = 6)
  d <- .of_blank(d, d$id == 2 & d$time == 5)
  inside <- d$id <= 4 & d$on %in% 1:3                          # unit 5 has one treated period
  m <- .of_mean(d, function(z, k) .of_lm(z), inside)
  f <- .of_jack(d, balance.period = c(-1, 3), fill.missing = TRUE)
  .of_row(f$est.balance.avg, m)
  expect_equal(f$balance.avg.att, m$est, tolerance = 1e-6)
  for (s in -1:3) {
    by <- .of_mean(d, function(z, k) .of_lm(z), d$id <= 4 & d$on %in% s)
    .of_row(f$est.balance.att[f$balance.time == s, , drop = FALSE], by, info = s)
  }
  f <- .of_boot(d, balance.period = c(-1, 3), fill.missing = TRUE)
  expect_equal(f$est.balance.avg[[1]], m$est, tolerance = 1e-6)
  expect_false(anyNA(f$est.balance.avg))
})

test_that("att.cumu(type = \"off\") covers every period after treatment by default", {
  for (spells in list(rep(list(3:4), 3), rep(list(4:7), 3))) {
    d <- .of_panel(spells, N = 9, TT = 8)
    f <- .of_jack(d)
    last <- max(d$off[.of_ever(d)], na.rm = TRUE)
    by <- lapply(seq_len(last), function(s) .of_mean(d, function(z, k) .of_lm(z), .of_ever(d) & d$off %in% s))
    r <- .of_said(att.cumu(f, type = "off", weighted = FALSE))$value
    expect_equal(nrow(r), last)
    for (s in seq_len(min(last, nrow(r)))) {
      total <- list(est = sum(vapply(by[1:s], `[[`, 0, "est")),
                    reps = Reduce(`+`, lapply(by[1:s], `[[`, "reps")))
      .of_row(r[s, c("catt", "S.E."), drop = FALSE], total, info = paste(last, s))
    }
    asked <- .of_said(att.cumu(f, type = "off", weighted = FALSE, period = c(1, last)))$value
    expect_equal(r, asked)
  }
})

## == Leave-one-period-out estimates by cohort ====================================

## The held-out effects at the event times `s`, cohort by cohort: the cells of a cohort one
## period before treatment ends up at `s`, against the units treated later or never. No
## value where a cohort of the data has no comparison in the period.
.of_dloo <- function(d, s) {
  start <- tapply(ifelse(d$D == 1, d$time, Inf), d$id, min)[as.character(d$id)]
  vapply(s, function(s) {
    gaps <- numeric(0)
    for (g in setdiff(sort(unique(start)), Inf)) {
      z <- d[d$time < g & start >= g, ]
      z$held <- start[d$time < g & start >= g] == g & z$time == g - 1 + s
      if (!any(z$held)) next
      compared <- all(z$time[z$held] %in% z$time[!z$held])
      gaps <- c(gaps, if (compared) .of_lm(z, held = z$held)[z$held] else NA)
    }
    if (length(gaps)) mean(gaps) else NA_real_
  }, 0)
}

test_that("a dloo refit that cannot test a cohort gives no value for the averages with it", {
  ## A jackknife refit leaves out one unit, so a cohort loses its comparison only when that
  ## unit was all of it. Then the full data have no standard error either, and no draws:
  ## here unit 5 is the comparison for the units treated in period 6.
  d <- .of_panel(c(rep(list(4:6), 2), rep(list(6), 2)), N = 5, TT = 6)
  f <- .of_jack(d, dloo = TRUE)
  s <- as.numeric(rownames(f$pre.est.att))
  expect_equal(unname(f$pre.est.att[, 1]), .of_dloo(d, s), tolerance = 1e-6)
  expect_true(all(is.na(f$pre.est.att[, "S.E."])))
  expect_true(all(is.na(f$pre.att.boot)))
  ## clusters of two units: some draws have no never-treated unit
  d <- .of_panel(c(rep(list(4:6), 4), rep(list(6), 4)), N = 12, TT = 6)
  d$cl <- (d$id + 1) %/% 2
  f <- .of_boot(d, dloo = TRUE, cl = "cl", nboots = 40)
  s <- as.numeric(rownames(f$pre.est.att))
  want <- vapply(f$colnames.boot, function(u) {
    z <- do.call(rbind, lapply(seq_along(u), function(i) transform(d[d$id == f$id[u[i]], ], id = i)))
    .of_dloo(z, s)
  }, s)
  expect_true(any(colSums(!is.na(want)) == 0))
  expect_equal(unname(f$pre.att.boot), unname(want), tolerance = 1e-6)
  expect_equal(unname(f$pre.est.att[, "S.E."]), unname(apply(want, 1, stats::sd, na.rm = TRUE)), tolerance = 1e-6)
})

## == Choosing the number of factors =============================================

test_that("the leave-one-period-out scores by period exist when treatment starts at different times", {
  scores <- c("MSPE", "WMSPE", "GMSPE", "WGMSPE", "MAD", "Moment", "GMoment")
  pick <- function(d, r, ...) {
    .of_fit(d, method = "ife", CV = TRUE, r = r, cv.method = "loo", criterion = "moment",
            time.component.from = .of_nt, tol = 1e-7, ...)
  }
  ## four units start in period 7 and one in period 8: event time -6 has one unit and no
  ## weight, the others have all five
  d <- .of_panel(c(rep(list(7:9), 4), list(8:9)), N = 14, TT = 9, factor = 1.5)
  f <- pick(d, c(0, 1))
  never <- matrix(d$Y[!.of_ever(d)], 9)
  common <- rowMeans(never)
  shape <- svd(sweep(never - common, 2, colMeans(never)) + mean(never))$u[, 1]
  k <- .of_ever(d) & d$D == 0
  z <- data.frame(id = d$id[k], on = d$on[k], q = d$Y[k] - common[d$time[k]], f = shape[d$time[k]])
  ## each period of a unit, predicted from its other periods
  left <- function(formula) {
    e <- vapply(seq_len(nrow(z)), function(j) {
      z$q[j] - unname(stats::predict(stats::lm(formula, z[z$id == z$id[j] & seq_len(nrow(z)) != j, ]), z[j, ]))
    }, 0)
    split(e[z$on >= -5], z$on[z$on >= -5])
  }
  e <- list(left(q ~ 1), left(q ~ f))
  by <- function(fun) vapply(e, function(e) mean(vapply(e, fun, 0)), 0)
  expect_equal(unname(f$CV.out[, "Moment"]), by(function(e) abs(mean(e))), tolerance = 1e-5)
  expect_equal(unname(f$CV.out[, "GMoment"]), by(function(e) exp(mean(log(abs(e))))), tolerance = 1e-5)
  ## the weights of WMSPE add up to the same constant for every number of factors
  squares <- by(function(e) mean(e^2))
  expect_equal(f$CV.out[[2, "WMSPE"]] / f$CV.out[[1, "WMSPE"]], squares[2] / squares[1], tolerance = 1e-5)
  expect_equal(unname(f$r.cv), unname(f$CV.out[which.min(f$CV.out[, "Moment"]), "r"]))
  ## every score is a number, whatever the starts
  for (starts in list(c(7, 7, 7, 8, 8), c(6, 6, 8, 8, 8), c(5, 6, 8, 8, 8), c(7, 8, 8, 8, 8))) {
    d <- .of_panel(lapply(starts, function(s) s:9), N = 14, TT = 9, factor = 1.5)
    f <- pick(d, c(0, 2))
    expect_true(all(is.finite(f$CV.out[, scores])), info = paste(starts, collapse = " "))
    expect_equal(nrow(f$CV.out), 3)
  }
})

test_that("cross-validation over treated units finds residuals to score in a short panel", {
  d <- .of_panel(rep(list(7:8), 5), N = 12, TT = 8, factor = 1.5)
  for (m in list(list(method = "ife", time.component.from = .of_nt), list(method = "gsynth"),
                 list(method = "ife"), list(method = "mc"))) for (seed in 1:3) {
    info <- paste(m$method, m$time.component.from, seed)
    a <- c(list(d, CV = TRUE, cv.method = "treated_units", k = 5, seed = seed, tol = 1e-5), m)
    if (m$method != "mc") a$r <- c(0, 2)
    f <- .of_runs(do.call(.of_fit, a), info)
    if (!is.null(f)) expect_true(is.finite(f$att.avg), info = info)
  }
})

test_that("the same seed gives the same penalty on the loadings and the same estimate", {
  d <- .of_panel(c(rep(list(9:12), 5), rep(list(11:12), 3)), N = 24, TT = 12, factor = 1.5)
  one <- function(noise) {
    set.seed(noise)
    f <- .of_fit(d, method = "ife", r = 1, loading.bound = "simplex", seed = 1,
                 time.component.from = .of_nt, tol = 1e-6)
    c(unlist(f$gamma.loading), f$att.avg)
  }
  first <- one(1)
  for (noise in 2:5) expect_identical(one(noise), first)
})

## == Tests of one period ========================================================

test_that("a period range without outcomes stops as the single period does", {
  d <- .of_panel(rep(list(4:6), 3), N = 8, TT = 6)
  left <- .of_panel(rep(list(3:4), 3), N = 8, TT = 6)
  for (s in 0:-1) {
    z <- .of_blank(d, .of_ever(d) & d$on %in% s)
    for (p in list(s, c(s, s))) for (m in list(list(method = "fe"), list(method = "gsynth", r = 0))) {
      expect_error(do.call(.of_jack, c(list(z, placeboTest = TRUE, placebo.period = p), m)),
                   "no outcome is observed", info = paste(deparse(p), m$method))
    }
  }
  z <- .of_blank(left, .of_ever(left) & left$off %in% 1)
  for (p in list(1, c(1, 1))) {
    expect_error(.of_jack(z, carryoverTest = TRUE, carryover.period = p), "no outcome is observed", info = deparse(p))
  }
  ## without standard errors: no value rather than one that is not a number
  f <- .of_fit(z, carryoverTest = TRUE, carryover.period = 1)
  g <- tryCatch(.of_fit(z, carryoverTest = TRUE, carryover.period = c(1, 1)), error = function(e) f)
  expect_equal(g$att.carryover, f$att.carryover)
  ## a range with outcomes in one of its periods, and a period with outcomes
  z <- .of_blank(d, .of_ever(d) & d$on %in% 0)
  held <- .of_ever(z) & z$on %in% -1:0
  f <- .of_jack(z, placeboTest = TRUE, placebo.period = c(-1, 0))
  .of_row(f$est.placebo, .of_mean(z, function(q, k) .of_lm(q, held = held[k]), held))
  one <- .of_jack(d, placeboTest = TRUE, placebo.period = 0)
  two <- .of_jack(d, placeboTest = TRUE, placebo.period = c(0, 0))
  expect_equal(two$est.placebo, one$est.placebo)
})

## A window that takes the last untreated outcome of a period. The cells of the window are
## compared with a regression that does not use them.
.of_window <- function(d, held, kind, period, form = Y ~ factor(id) + factor(time), p, ...) {
  effects <- function(z, k) .of_lm(z, form, held = held[k])
  e <- effects(d, rep(TRUE, nrow(d)))
  lost <- held & !is.na(d$Y) & is.na(e)
  expect_true(any(lost) && any(held & !is.na(e)))
  m <- .of_mean(d, effects, held)
  test <- if (kind == "placebo") list(placeboTest = TRUE, placebo.period = period)
          else list(carryoverTest = TRUE, carryover.period = period)
  for (fit in list(.of_fit, .of_jack)) {
    f <- .of_runs(do.call(fit, c(list(d, ...), test)), kind)
    if (is.null(f)) next
    expect_equal(f[[paste0("att.", kind)]], m$est, tolerance = 1e-6, info = kind)
    expect_true(all(is.na(.of_cells(f, d)[lost])), info = kind)
    expect_equal(.of_cells(f, d)[held & !lost], e[held & !lost], tolerance = 1e-5, info = kind)
    expect_equal(f$att.avg, mean(e[d$D == 1], na.rm = TRUE), tolerance = 1e-6, info = kind)
    expect_match(attr(f, "said"), paste0("period ", p, "\\b"), info = kind)
    if (is.null(f$est.avg)) next
    .of_row(f[[paste0("est.", kind)]], m, kind)
    expect_equal(f$test.out[[paste0(kind, ".p")]], 2 * stats::pnorm(-abs(m$est / .of_se(m))), tolerance = 1e-4, info = kind)
  }
}

test_that("a test window that takes the last untreated outcome of a region and period leaves those cells out", {
  form <- Y ~ factor(id) + factor(rt)
  regions <- function(d) {
    d$region <- 1 + d$id %% 2
    d$rt <- d$region * 100 + d$time
    d
  }
  d <- regions(.of_panel(rep(list(6:8), 5), N = 14, TT = 8, seed = 3))
  .of_window(.of_blank(d, d$time == 5 & d$id > 5 & d$region == 1), .of_ever(d) & d$on %in% -1:0, "placebo", c(-1, 0),
             form, p = 5, method = "cfe", r = 0, index = c("id", "time", "rt"))
  d <- regions(.of_panel(rep(list(4:5), 5), N = 14, TT = 8, seed = 3))
  .of_window(.of_blank(d, d$time == 6 & d$id > 5 & d$region == 1), .of_ever(d) & d$off %in% 1:2, "carryover", c(1, 2),
             form, p = 6, method = "cfe", r = 0, index = c("id", "time", "rt"))
})

test_that("a test window that takes every untreated outcome of a period stops and names the period", {
  ## without the window, only treated cells have an outcome in the period: one start of
  ## treatment, and two starts with the window of one in the treated periods of the other
  before <- list(.of_blank(.of_panel(rep(list(6:8), 5), N = 14, TT = 8), rep(1:14, each = 8) > 5 & rep(1:8, 14) == 5),
                 .of_blank(.of_panel(c(rep(list(6:8), 4), rep(list(7:8), 4)), N = 16, TT = 8),
                           rep(1:16, each = 8) > 8 & rep(1:8, 16) == 6))
  after <- list(.of_blank(.of_panel(rep(list(4:5), 5), N = 14, TT = 8), rep(1:14, each = 8) > 5 & rep(1:8, 14) == 6),
                .of_blank(.of_panel(c(rep(list(4:5), 4), rep(list(4:6), 4)), N = 16, TT = 8),
                          rep(1:16, each = 8) > 8 & rep(1:8, 16) == 6))
  empty <- function(d, held) {
    p <- setdiff(d$time, d$time[d$D == 0 & !held & !is.na(d$Y)])
    expect_true(all(p %in% d$time[held & !is.na(d$Y)]))
    p
  }
  says <- function(p, kind) {
    paste0("No untreated outcome is left in period ", p, " without the window of the ", kind, " test. Choose a smaller \"",
           kind, ".period\"")
  }
  for (m in c("fe", "cfe")) for (fit in list(.of_fit, .of_jack)) for (k in 1:2) {
    d <- before[[k]]
    p <- empty(d, .of_ever(d) & d$on %in% -1:0)
    expect_equal(p, 4 + k)
    expect_error(fit(d, method = m, r = 0, placeboTest = TRUE, placebo.period = c(-1, 0)),
                 says(p, "placebo"), fixed = TRUE, info = paste(m, k))
    d <- after[[k]]
    p <- empty(d, .of_ever(d) & d$off %in% 1:2)
    expect_equal(p, 6)
    expect_error(fit(d, method = m, r = 0, carryoverTest = TRUE, carryover.period = c(1, 2)),
                 says(p, "carryover"), fixed = TRUE, info = paste(m, k))
  }
  ## a window that leaves an untreated outcome in each period does not stop
  d <- before[[1]]
  held <- .of_ever(d) & d$on %in% -2:-1
  d <- .of_blank(d, held & d$time == 4 & d$id > 1)
  f <- .of_fit(d, placeboTest = TRUE, placebo.period = c(-2, -1))
  expect_equal(f$att.placebo, mean(.of_lm(d, held = held)[held], na.rm = TRUE), tolerance = 1e-6)
})

## == Figures and printing =======================================================

test_that("esplot() draws nothing at an event time without an estimate", {
  skip_if_not_installed("ggplot2")
  d <- .of_panel(rep(list(4:7), 3), N = 8, TT = 7)
  d <- .of_blank(d, .of_ever(d) & d$on %in% 2)
  f <- .of_jack(d)
  drawn <- function(p) {
    a <- .of_drawn(p)
    k <- which(a$kind %in% c("GeomPointrange", "GeomPoint", "GeomErrorbar", "GeomLinerange"))
    z <- do.call(rbind, lapply(a$data[k], function(q) data.frame(x = as.numeric(q$x), y = q$y)))
    z[is.finite(z$y), ]
  }
  event <- c(-2:1, 3:4)
  want <- vapply(event, function(s) mean(.of_lm(d)[.of_ever(d) & d$on %in% s]), 0)
  table <- as.data.frame(f$est.att)
  table$time <- f$time
  gap <- rbind(table[table$time != 2, ], within(table[1, ], {
    time <- 2
    ATT <- S.E. <- CI.lower <- CI.upper <- NA
  }))
  for (p in list(esplot(f), esplot(f, fill.gap = FALSE), plot(f), esplot(gap, Period = "time"))) {
    z <- drawn(p)
    expect_equal(sort(unique(z$x)), event)
    expect_equal(z$y[match(event, z$x)], want, tolerance = 1e-5)
  }
})

test_that("the counterfactual figure of one treated unit shows its interval for any kind of period", {
  skip_if_not_installed("ggplot2")
  one <- .of_panel(list(5:8), N = 12, TT = 8)
  three <- .of_panel(rep(list(5:8), 3), N = 12, TT = 8)
  one$year <- 2000 + one$time
  one$date <- as.Date(paste0(one$year, "-01-01"))
  three$date <- as.Date(paste0(2000 + three$time, "-01-01"))
  jack <- function(v) .of_jack(one, index = c("id", v))
  boot <- function(v) .of_boot(one, index = c("id", v))
  draws <- function(d, v) {
    .of_fit(d, index = c("id", v), method = "gsynth", r = 0, se = TRUE, vartype = "parametric", nboots = 30,
            seed = 1, keep.sims = TRUE)
  }
  fits <- list(jackknife = lapply(c("time", "year", "date"), jack), bootstrap = lapply(c("time", "year", "date"), boot),
               parametric = lapply(c("time", "year", "date"), function(v) draws(one, v)))
  for (n in names(fits)) {
    want <- .of_ribbon(fits[[n]][[1]])
    expect_gt(sum(want[, "ymax"] - want[, "ymin"] > 0, na.rm = TRUE), 3)
    for (k in 2:3) expect_equal(.of_ribbon(fits[[n]][[k]]), want, info = paste(n, c("", "year", "date")[k]))
  }
  expect_equal(.of_ribbon(draws(three, "date"), id = 1), .of_ribbon(draws(three, "time"), id = 1))
})

test_that("Y.avg gives no interval for the mean outcome of one treated unit", {
  ## one unit has event time 4, another one event time -3
  d <- .of_panel(c(list(3:6), rep(list(4:6), 3), list(5:6)), N = 11, TT = 6)
  bands <- c("lower.tr", "upper.tr", "lower90.tr", "upper90.tr")
  for (f in list(.of_jack(d), .of_boot(d))) {
    y <- f$Y.avg[match(-3:4, f$Y.avg$period), ]
    alone <- c(TRUE, rep(FALSE, 6), TRUE)
    for (b in bands) expect_identical(is.na(y[[b]]), alone, info = paste(f$vartype, b))
    expect_equal(y$treated[c(1, 8)], c(d$Y[d$id == 5 & d$time == 1], d$Y[d$id == 1 & d$time == 6]), tolerance = 1e-6)
  }
  y <- .of_jack(.of_panel(list(4:6), N = 8, TT = 6))$Y.avg
  expect_true(all(is.na(y[bands])))
  expect_false(anyNA(y$treated))
})

test_that("print() works when the names of the columns came in a variable", {
  d <- .of_panel(rep(list(4:6), 3), N = 8, TT = 6)
  names(d)[1:2] <- c("firm", "wave")
  inside <- function(data, columns, ...) {
    fect(Y ~ D, data = data, index = columns, method = "fe", parallel = FALSE, ...)
  }
  ## what is printed after the call
  shown <- function(f) {
    out <- utils::capture.output(print(f))
    out[seq(grep("^Estimator", out)[1], length(out))]
  }
  for (se in c(FALSE, TRUE)) {
    want <- .of_said(fect(Y ~ D, data = d, index = c("firm", "wave"), method = "fe", parallel = FALSE, se = se,
                          vartype = "jackknife"))$value
    f <- .of_said(inside(d, c("firm", "wave"), se = se, vartype = "jackknife"))$value
    expect_match(paste(shown(want), collapse = " "), "firm.*wave")
    expect_identical(shown(f), shown(want))
    ## another variable of that name does not matter
    columns <- c("other", "names")
    expect_identical(shown(f), shown(want))
    rm(columns)
  }
})

test_that("leave-one-period-out: a held-out period that takes the last untreated outcome gives no number", {
  pre <- function(f, s) f$pre.est.att[match(s, as.numeric(rownames(f$pre.est.att))), 1]
  want <- function(d, s, form = Y ~ factor(id) + factor(time)) {
    held <- .of_ever(d) & d$on %in% s
    e <- .of_lm(d, form, held = held)[held & !is.na(d$Y)]
    if (all(is.na(e))) NA_real_ else mean(e, na.rm = TRUE)
  }
  ## in period 5 only the units treated from period 6 on have an outcome
  b <- .of_panel(rep(list(6:8), 5), N = 14, TT = 8, seed = 3)
  d <- .of_blank(b, b$time == 5 & b$id > 5)
  f <- .of_jack(d, loo = TRUE)
  expect_equal(want(d, 0), NA_real_)
  expect_equal(as.numeric(pre(f, -1)), want(d, -1), tolerance = 1e-6)
  expect_true(is.na(pre(f, 0)))
  ## in period 6 only the units treated from period 7 on have an untreated outcome
  b <- .of_panel(c(rep(list(6:8), 4), rep(list(7:8), 4)), N = 16, TT = 8, seed = 3)
  d <- .of_blank(b, b$time == 6 & b$id > 8)
  f <- .of_jack(d, loo = TRUE)
  ## the value is near zero, so the gap is measured in units of the outcome
  expect_lt(abs(as.numeric(pre(f, 0)) - want(d, 0)), 1e-6)
  ## the same in one of two regions
  b <- .of_panel(rep(list(6:8), 5), N = 14, TT = 8, seed = 3)
  b$rt <- (1 + b$id %% 2) * 100 + b$time
  d <- .of_blank(b, b$time == 5 & b$id > 5 & b$id %% 2 == 0)
  f <- .of_jack(d, loo = TRUE, method = "cfe", r = 0, index = c("id", "time", "rt"))
  expect_equal(as.numeric(pre(f, 0)), want(d, 0, Y ~ factor(id) + factor(rt)), tolerance = 1e-6)
})

test_that("a period whose comparison units have no other untreated outcome has no effects", {
  b <- .of_panel(rep(list(6:8), 5), N = 14, TT = 8, seed = 3)
  for (only in list(14, 13:14)) {
    d <- .of_blank(b, b$id > 5 & (b$time == 7) != (b$id %in% only))
    for (from in c("notyettreated", .of_nt)) for (m in c("fe", "cfe")) {
      info <- paste(length(only), from, m)
      e <- if (from == .of_nt) .of_never(d) else .of_lm(d)
      k <- d$D == 1
      expect_equal(which(k & is.na(e)), which(k & d$time == 7), info = info)
      f <- .of_fit(d, method = m, r = 0, time.component.from = from)
      expect_equal(.of_cells(f, d)[k], e[k], tolerance = 1e-6, info = info)
      expect_equal(f$att.avg, mean(e[k], na.rm = TRUE), tolerance = 1e-6, info = info)
    }
  }
})
