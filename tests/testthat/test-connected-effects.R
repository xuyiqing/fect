## An effect has a counterfactual when untreated outcomes connect its period to the periods in
## which its unit is untreated, directly or through other units and periods. Without such a
## connection the observation is left out; when one untreated unit makes the connection, the
## effect has no standard error.
##
## Expected values are worked out here from the data: effects by a regression on dummies of
## units and periods over the untreated outcomes, where the rank of its design says which
## effects they identify, and standard errors by an explicit loop over the units left out.

.cn_nt <- "nevertreated"

## -- data -----------------------------------------------------------------------

## The first units are treated from the periods `start` on, the others never. `on` counts
## from the start of treatment (1 is the first treated period).
.cn_panel <- function(start, N, TT, seed = 1) {
  set.seed(seed)
  start <- c(start, rep(Inf, N - length(start)))
  d <- data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N))
  d$D <- as.integer(d$time >= start[d$id])
  d$on <- ifelse(is.finite(start[d$id]), d$time - start[d$id] + 1, NA)
  d$Y <- 20 + stats::rnorm(N)[d$id] + stats::rnorm(TT)[d$time] + 2 * d$D + stats::rnorm(nrow(d), sd = 0.3)
  d
}
.cn_ever <- function(d) d$id %in% d$id[d$D == 1]
## Unit `id` has untreated outcomes in `periods` only.
.cn_only <- function(d, id, periods) {
  d$Y[d$id %in% id & d$D == 0 & !d$time %in% periods] <- NA
  d
}

## -- fits -----------------------------------------------------------------------

.cn_said <- function(expr) {
  said <- character(0)
  value <- withCallingHandlers(expr, message = function(m) {
    said <<- c(said, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, said = paste(said, collapse = " "))
}
.cn_fit <- function(d, ..., index = c("id", "time"), method = "fe", tol = 1e-9, min.T0 = 1) {
  r <- .cn_said(fect(Y ~ D, data = d, index = index, method = method, CV = FALSE, tol = tol,
                     max.iteration = 5000, min.T0 = min.T0, parallel = FALSE, ...))
  attr(r$value, "said") <- r$said
  r$value
}
.cn_jack <- function(d, ...) .cn_fit(d, se = TRUE, vartype = "jackknife", keep.sims = TRUE, ...)
.cn_boot <- function(d, ..., nboots = 25) {
  .cn_fit(d, se = TRUE, vartype = "bootstrap", nboots = nboots, seed = 1, keep.sims = TRUE, ...)
}
## A T-by-N matrix of the fit, read off for each row of the data.
.cn_at <- function(m, f, d) m[cbind(match(d$time, f$rawtime), match(d$id, f$id))]
.cn_cells <- function(f, d) .cn_at(f$eff, f, d)

## -- expected values ------------------------------------------------------------

## Dummies of the units and of `by`, and what a regression on the rows `use` identifies.
.cn_regress <- function(d, use, by) {
  X <- cbind(outer(d$id, unique(d$id), "=="), outer(by, unique(by), "==")) + 0
  A <- X[use, , drop = FALSE]
  b <- qr.coef(qr(A), d$Y[use])
  list(X = X, b = ifelse(is.na(b), 0, b), space = qr(t(A)))
}
.cn_identified <- function(r, X) colSums(qr.resid(r$space, t(X))^2) < 1e-12

## Outcome minus the prediction of a regression on the untreated outcomes, where the data
## identify it.
.cn_ols <- function(d, by = d$time, held = rep(FALSE, nrow(d))) {
  r <- .cn_regress(d, d$D == 0 & !held & !is.na(d$Y), by)
  ifelse(.cn_identified(r, r$X), d$Y - drop(r$X %*% r$b), NA_real_)
}

## The same with never-treated units only: period effects from their outcomes, and the unit
## effect from the outcomes before the first treatment in the largest set of connected periods.
.cn_never <- function(d, by = d$time, held = rep(FALSE, nrow(d))) {
  r <- .cn_regress(d, !.cn_ever(d) & !is.na(d$Y), by)
  e <- ifelse(.cn_ever(d), NA_real_, ifelse(.cn_identified(r, r$X), d$Y - drop(r$X %*% r$b), NA_real_))
  n <- length(unique(d$id))
  P <- r$X
  P[, seq_len(n)] <- 0
  for (u in unique(d$id[.cn_ever(d)])) {
    k <- which(d$id == u & !is.na(d$Y))
    own <- k[d$time[k] < min(d$time[d$id == u & d$D == 1]) & !held[k] & by[k] %in% by[!.cn_ever(d) & !is.na(d$Y)]]
    if (!length(own)) next
    links <- vapply(own, function(i) .cn_identified(r, sweep(P[own, , drop = FALSE], 2, P[i, ])), logical(length(own)))
    links <- matrix(links, length(own))
    set <- own[links[, which.max(colSums(links))]]
    if (!any(links)) next
    C <- sweep(P[k, , drop = FALSE], 2, colMeans(P[set, , drop = FALSE]))
    e[k] <- ifelse(.cn_identified(r, C), d$Y[k] - mean(d$Y[set]) - drop(C %*% r$b), NA_real_)
  }
  e
}

## The effects by hand and in the refit without each unit (or cluster) in `cl`. An effect is
## lone when the data without some other unit do not identify it. `effects(k)` gives the
## effects from the rows `k`; units without an untreated outcome are not in the fit.
.cn_hand <- function(d, effects = NULL, by = d$time, held = rep(FALSE, nrow(d)), never = FALSE, cl = d$id) {
  if (is.null(effects)) effects <- function(k) (if (never) .cn_never else .cn_ols)(d[k, ], by[k], held[k])
  full <- effects(rep(TRUE, nrow(d)))
  units <- unique(cl[d$D == 0 & !is.na(d$Y)])
  own <- outer(cl, units, "==")
  reps <- vapply(units, function(j) {
    e <- rep(NA_real_, nrow(d))
    e[cl != j] <- effects(cl != j)
    e
  }, full)
  list(d = d, full = full, reps = reps, own = own, lone = !is.na(full) & rowSums(is.na(reps) & !own) > 0)
}
## The average effect over the cells `rows` that have one, and its jackknife standard error.
.cn_mean <- function(h, rows) {
  use <- rows & !is.na(h$full)
  est <- if (any(use)) mean(h$full[use]) else NA_real_
  if (!any(use) || any(h$lone[use])) return(c(est, NA))
  N <- ncol(h$reps)
  r <- vapply(seq_len(N), function(j) mean(h$reps[use & !h$own[, j], j]), 0)
  r <- r[!is.na(r)]
  c(est, sqrt(stats::var(N * est - (N - 1) * r) / length(r)))
}

## Estimate and standard error of the rows of a table. Without a standard error there is no
## interval and no p-value.
.cn_table <- function(got, want, info = NULL, se = TRUE, tol = 1e-5) {
  got <- as.matrix(got)
  want <- matrix(want, ncol = 2, byrow = TRUE)
  expect_equal(unname(got[, 1]), want[, 1], tolerance = tol, info = info)
  if (se) expect_equal(unname(got[, 2]), want[, 2], tolerance = tol, info = info)
  for (k in intersect(colnames(got), c("S.E.", "CI.lower", "CI.upper", "p.value"))) {
    expect_identical(unname(is.na(got[, k])), is.na(want[, 2]), info = paste(info, k))
  }
}
## A fit against the calculation: effects, cells without one, lone cells, the averages by
## event time and the overall ATT. `se` says whether the standard errors are the jackknife's.
.cn_check <- function(f, h, info = NULL, se = TRUE, tol = 1e-5) {
  d <- h$d
  k <- .cn_ever(d) & !is.na(d$Y)
  tr <- k & d$D == 1
  expect_equal(.cn_cells(f, d)[k], h$full[k], tolerance = tol, info = info)
  expect_equal(f$att.avg, mean(h$full[tr], na.rm = TRUE), tolerance = tol, info = info)
  s <- sort(unique(d$on[tr & !is.na(h$full)]))
  expect_equal(as.numeric(f$time[f$time > 0 & !is.na(f$att)]), s, info = info)
  if (is.null(f$est.avg)) return(invisible())
  lone <- if (is.null(f$lone.cells)) rep(FALSE, nrow(d)) else .cn_at(f$lone.cells, f, d) %in% TRUE
  expect_identical(which(lone & tr), which(h$lone & tr), info = info)
  .cn_table(f$est.att[match(s, f$time), , drop = FALSE], vapply(s, function(s) .cn_mean(h, tr & d$on == s), c(0, 0)),
            paste(info, "event time"), se, tol)
  .cn_table(f$est.avg, .cn_mean(h, tr), paste(info, "ATT"), se, tol)
  if (any(h$lone & tr)) expect_true(all(is.na(f$att.avg.boot)), info = info)
}

## == Which effects have a counterfactual =======================================

.cn_both <- "has an outcome both there and in the periods in which these units are untreated"

test_that("in sparse panels the effects are those of the regression, where it identifies them", {
  lost <- 0
  for (s in 1:12) {
    d <- .cn_panel(c(5, 5, 6, 7, 7), N = 14, TT = 9, seed = s)
    if (s > 8) d$D[d$id %in% c(1, 3) & d$time > 7] <- 0   # treatment ends
    d$Y[d$D == 0 & stats::runif(nrow(d)) < 0.7] <- NA
    d$rt <- (d$id %% 2) * 100 + d$time
    tr <- d$D == 1
    fits <- list(list("notyettreated", "fe"), list("notyettreated", "cfe"), list("notyettreated", "region"))
    if (s <= 8) fits <- c(fits, list(list(.cn_nt, "fe"), list(.cn_nt, "cfe"), list(.cn_nt, "gsynth")))
    for (a in fits) {
      info <- paste(s, a[[1]], a[[2]])
      by <- if (a[[2]] == "region") d$rt else d$time
      e <- if (a[[1]] == .cn_nt) .cn_never(d) else .cn_ols(d, by)
      f <- if (a[[2]] == "region") .cn_fit(d, method = "cfe", r = 0, index = c("id", "time", "rt"))
           else .cn_fit(d, method = a[[2]], r = 0, time.component.from = a[[1]])
      expect_equal(.cn_cells(f, d)[tr], e[tr], tolerance = 1e-4, info = info)
      expect_equal(f$att.avg, mean(e[tr], na.rm = TRUE), tolerance = 1e-4, info = info)
      ## effects without a connection, in periods that have an untreated outcome
      use <- !is.na(d$Y) & if (a[[1]] == .cn_nt) !.cn_ever(d) else d$D == 0
      out <- tr & is.na(e) & by %in% by[use] & d$id %in% d$id[d$D == 0 & !is.na(d$Y)]
      lost <- lost + any(out)
      if (any(out)) expect_match(attr(f, "said"), .cn_both, fixed = TRUE, info = info)
    }
  }
  expect_gte(lost, 10)
})

test_that("a period that no unit connects to the periods before treatment has no effects", {
  b <- .cn_panel(rep(6, 5), N = 14, TT = 8, seed = 3)
  panels <- list(one = .cn_only(.cn_only(b, 6:13, c(1:6, 8)), 14, 7),        # unit 14 has period 7 only
                 two = .cn_only(.cn_only(b, 6:12, c(1:6, 8)), 13:14, 7),     # units 13 and 14
                 set = .cn_only(.cn_only(b, 6:10, 1:6), 11:14, 7:8))         # 7 and 8 connected to each other only
  for (n in names(panels)) for (from in c("notyettreated", .cn_nt)) for (m in c("fe", "ife", "cfe", "gsynth")) {
    if (m == "gsynth" && from != .cn_nt || m == "ife" && n != "one") next
    d <- panels[[n]]
    info <- paste(n, from, m)
    h <- .cn_hand(d, never = from == .cn_nt)
    out <- d$D == 1 & d$time %in% if (n == "set") 7:8 else 7
    expect_identical(which(d$D == 1 & is.na(h$full)), which(out))
    f <- .cn_jack(d, method = m, r = 0, time.component.from = from)
    .cn_check(f, h, info)
    expect_match(attr(f, "said"), paste(if (from == .cn_nt) "no never-treated unit" else "no untreated unit", .cn_both),
                 fixed = TRUE, info = info)
    expect_match(attr(f, "said"), paste(sum(out), "observations have no counterfactual"), info = info)
    if (m != "fe") next
    ## as if the outcome were missing
    z <- d
    z$Y[out] <- NA
    g <- .cn_jack(z, time.component.from = from)
    expect_equal(f$est.avg, g$est.avg, tolerance = 1e-6, info = info)
    expect_equal(f$est.att, g$est.att, tolerance = 1e-6, info = info)
  }
  ## without unit effects or without period effects nothing needs a connection
  d <- panels$one
  tr <- d$D == 1
  own <- tapply(ifelse(d$D == 0, d$Y, NA), d$id, mean, na.rm = TRUE)[d$id]
  common <- tapply(ifelse(d$D == 0, d$Y, NA), d$time, mean, na.rm = TRUE)[d$time]
  for (force in c("unit", "time")) for (m in c("fe", "cfe")) {
    f <- .cn_fit(d, method = m, r = 0, force = force)
    e <- d$Y - as.numeric(if (force == "unit") own else common)
    expect_equal(.cn_cells(f, d)[tr], e[tr], tolerance = 1e-6, info = paste(force, m))
    expect_no_match(attr(f, "said"), "counterfactual", info = paste(force, m))
  }
})

test_that("connections run through other units and periods", {
  ## the treated units have period 1 only; units 5, 6 have periods 1 and 3, units 7, 8 have
  ## periods 3 and 7, and the others all but these
  b <- .cn_panel(rep(5, 4), N = 14, TT = 8, seed = 4)
  d <- .cn_only(.cn_only(.cn_only(.cn_only(b, 1:4, 1), 5:6, c(1, 3)), 7:8, c(3, 7)), 9:14, c(1, 2, 4:6, 8))
  for (from in c("notyettreated", .cn_nt)) for (m in c("fe", "cfe")) {
    info <- paste(from, m)
    never <- from == .cn_nt
    h <- .cn_hand(d, never = never)
    expect_false(anyNA(h$full[d$D == 1]) || any(h$lone))
    f <- .cn_jack(d, method = m, r = 0, time.component.from = from)
    .cn_check(f, h, info)
    expect_null(f$lone.cells, info = info)
    expect_no_match(attr(f, "said"), "counterfactual|Only one", info = info)
    ## without the link from 1 to 3 period 7 has no effects, though two units have it
    z <- .cn_only(d, 5:6, 1)
    h <- .cn_hand(z, never = never)
    expect_identical(which(z$D == 1 & is.na(h$full)), which(z$D == 1 & z$time == 7))
    f <- .cn_jack(z, method = m, r = 0, time.component.from = from)
    .cn_check(f, h, info)
    expect_match(attr(f, "said"), "period 7: ", info = info)
  }
})

test_that("with region-by-period effects the connection is one within the region", {
  b <- .cn_panel(rep(5, 6), N = 20, TT = 7, seed = 5)
  region <- b$id %% 2
  b$rt <- region * 100 + b$time
  ## in region 1 the units with period 6 have no period before treatment
  d <- .cn_only(.cn_only(b, c(7, 9, 11, 13, 15), c(1:5, 7)), c(17, 19), 6)
  h <- .cn_hand(d, by = d$rt)
  expect_identical(which(d$D == 1 & is.na(h$full)), which(d$D == 1 & region == 1 & d$time == 6))
  expect_false(anyNA(.cn_ols(d)[d$D == 1]))
  for (fit in list(.cn_fit, .cn_jack)) {
    f <- fit(d, method = "cfe", r = 0, index = c("id", "time", "rt"))
    .cn_check(f, h)
    expect_match(attr(f, "said"), "3 observations have no counterfactual \\(3 of them treated\\), in period 6: no untreated unit of the same group")
    expect_match(attr(f, "said"), .cn_both, fixed = TRUE)
  }
})

test_that("with never-treated units only their outcomes connect, and the largest connected set counts", {
  ## periods 1, 2, 3, 7, 9 and periods 4, 5, 6, 8 are not connected by never-treated units
  b <- .cn_panel(rep(6, 4), N = 12, TT = 9, seed = 2)
  b <- .cn_only(.cn_only(b, 5:8, c(1:3, 7, 9)), 9:12, c(4:6, 8))
  own <- list(c(1, 2, 4), c(1, 4, 5), 1:3, 4:5)
  d <- b
  for (i in 1:4) d <- .cn_only(d, i, own[[i]])
  left <- list(c(7, 9), c(6, 8), c(7, 9), c(6, 8))
  gap <- function(i) {   # by hand: the outcome minus the never-treated change since the unit's set
    set <- intersect(own[[i]], if (7 %in% left[[i]]) 1:3 else 4:5)
    never <- tapply(d$Y[d$id > 4], d$time[d$id > 4], mean, na.rm = TRUE)
    y <- d$Y[d$id == i]
    y[left[[i]]] - mean(y[set]) - (never[left[[i]]] - mean(never[set]))
  }
  for (m in c("fe", "ife", "cfe", "gsynth")) {
    f <- .cn_jack(d, method = m, r = 0, time.component.from = .cn_nt)
    .cn_check(f, .cn_hand(d, never = TRUE), m)
    for (i in 1:4) {
      e <- .cn_cells(f, d)[d$id == i & d$D == 1]
      expect_equal(6:9 %in% left[[i]], !is.na(e), info = paste(m, i))
      expect_equal(e[!is.na(e)], as.numeric(gap(i)), tolerance = 1e-6, info = paste(m, i))
    }
  }
  ## the outcomes of not-yet-treated units connect the two sets when they are used
  f <- .cn_jack(d)
  h <- .cn_hand(d)
  expect_false(anyNA(h$full[d$D == 1]))
  .cn_check(f, h, "not yet treated")
})

test_that("with never-treated units, a unit's outcomes after its treatment do not choose its connected set", {
  ## no never-treated unit connects periods 1-3, 6 and 8 to periods 4-5, 7, 9 and 10
  d <- .cn_panel(rep(6, 4), N = 14, TT = 10, seed = 2)
  d$D[d$time > 7] <- 0
  d <- .cn_only(.cn_only(d, 5:9, c(1:3, 6, 8)), 10:14, c(4:5, 7, 9:10))
  ## untreated outcomes of the treated units: most of them lie in the other set for units 1 and 3
  own <- list(c(1:2, 4, 9:10), c(1, 4:5, 8), c(3, 9:10), 1:10)
  for (i in 1:4) d <- .cn_only(d, i, own[[i]])
  h <- .cn_hand(d, never = TRUE)
  first <- list(1:2, 4:5, 3, 1:3)      # the outcomes that make the unit effect
  period <- c(6, 7, 6, 6)              # the treated period connected to them
  at <- function(i, t) d$Y[d$id %in% i & d$time %in% t]
  for (i in 1:4) {
    group <- if (i == 2) 10:14 else 5:9
    common <- vapply(first[[i]], function(t) mean(at(group, t)), 0)
    e <- at(i, period[i]) - mean(at(group, period[i])) - mean(at(i, first[[i]]) - common)
    expect_equal(h$full[d$id == i & d$D == 1], if (i == 2) c(NA, e) else c(e, NA), tolerance = 1e-10, info = i)
  }
  for (m in c("fe", "ife", "cfe")) .cn_check(.cn_jack(d, method = m, r = 0, time.component.from = .cn_nt), h, m)
})

test_that("when only blocks of periods have effects, the blocks must be connected and not the periods", {
  ## the never-treated units have outcomes in the second block only, the treated units have
  ## untreated outcomes in both
  d <- .cn_panel(rep(7, 5), N = 14, TT = 8, seed = 6)
  d$block <- ifelse(d$time <= 4, 1, 2)
  d$Z <- stats::rnorm(14)[d$id]
  d$Y <- d$Y + d$Z * d$block
  d <- .cn_only(d, 6:14, 5:8)
  effects <- function(k) {
    z <- d[k, ]
    r <- stats::lm(Y ~ factor(id) + Z:factor(block), data = z[z$D == 0, ])
    z$Y - unname(suppressWarnings(stats::predict(r, z)))
  }
  h <- .cn_hand(d, effects)
  expect_false(anyNA(h$full[d$D == 1]))
  f <- .cn_jack(d, method = "cfe", r = 0, force = "unit", Z = "Z", gamma = "block", tol = 1e-7)
  .cn_check(f, h)
  expect_no_match(attr(f, "said"), "counterfactual|Only one")
})

test_that("fect() stops when no treated unit it keeps has an outcome while it is treated", {
  b <- .cn_panel(c(1, 1, 5, 5), N = 12, TT = 7, seed = 8)
  b$Y[b$id %in% 3:4 & b$D == 1] <- NA    # units 1 and 2 have no untreated outcome
  z <- .cn_panel(c(3, 5, 5), N = 12, TT = 7, seed = 8)
  z$Y[z$id %in% 2:3 & z$D == 1] <- NA    # unit 1 has two untreated outcomes
  for (se in c(FALSE, TRUE)) for (from in c("notyettreated", .cn_nt)) for (m in c("fe", "ife", "cfe", "gsynth")) {
    if (m == "gsynth" && from != .cn_nt) next
    stops <- function(d, ...) {
      expect_error(.cn_fit(d, method = m, r = 0, time.component.from = from, se = se, vartype = "jackknife", ...),
                   "^No treated observation is left", info = paste(se, from, m))
    }
    stops(b)
    stops(z, min.T0 = 3)
  }
})

test_that("fect() stops when no treated observation has a counterfactual", {
  b <- .cn_panel(rep(4, 4), N = 12, TT = 6, seed = 4)
  d <- .cn_only(.cn_only(b, 5:8, 1:3), 9:12, 4:6)
  d$rt <- (d$id %% 2) * 100 + d$time
  expect_true(all(is.na(.cn_ols(d)[d$D == 1])))
  text <- "No treated observation in the data has a counterfactual"
  for (from in c("notyettreated", .cn_nt)) for (m in c("fe", "ife", "cfe", "gsynth")) {
    if (m == "gsynth" && from != .cn_nt) next
    for (fit in list(.cn_fit, .cn_jack, .cn_boot)) {
      expect_error(fit(d, method = m, r = 0, time.component.from = from), text, info = paste(from, m))
    }
  }
  expect_error(.cn_fit(d, method = "mc", lambda = 0.1), text)
  expect_error(.cn_fit(d, method = "cfe", r = 0, index = c("id", "time", "rt")), text)
  ## one connecting unit is enough for the estimates
  d <- .cn_only(b, 5:8, 1:3)
  d <- .cn_only(d, 9:11, 4:6)
  expect_equal(.cn_fit(d)$att.avg, mean(.cn_ols(d)[d$D == 1]), tolerance = 1e-6)
})

## == Effects that rest on one connecting unit ==================================

## Units 13 and 14 have an outcome in period 7, but only unit 14 has periods before treatment.
.cn_bridge <- function() {
  b <- .cn_panel(rep(5, 4), N = 14, TT = 8, seed = 4)
  .cn_only(.cn_only(.cn_only(b, 5:12, c(1:6, 8)), 13, 7), 14, c(1:4, 7))
}

test_that("when one untreated unit makes the connection, the effect has no standard error", {
  d <- .cn_bridge()
  for (from in c("notyettreated", .cn_nt)) for (m in c("fe", "cfe", "gsynth")) {
    if (m == "gsynth" && from != .cn_nt) next
    h <- .cn_hand(d, never = from == .cn_nt)
    expect_identical(which(h$lone & d$D == 1), which(d$D == 1 & d$time == 7))
    text <- paste("Only one", if (from == .cn_nt) "never-treated" else "untreated",
                  "unit connects period 7 to the periods before treatment (no other has outcomes in both)")
    for (fit in list(.cn_jack, .cn_boot)) {
      f <- fit(d, method = m, r = 0, time.component.from = from)
      info <- paste(from, m, f$vartype)
      .cn_check(f, h, info, se = identical(f$vartype, "jackknife"))
      expect_match(attr(f, "said"), text, fixed = TRUE, info = info)
      ## the draws are blank there and nowhere else
      blank <- function(p) mean(is.na(f$eff.boot[p, 1:3, ]))
      expect_equal(c(blank(7), blank(c(5, 6, 8))), 1:0, info = info)
    }
  }
  ## without standard errors nothing is said
  f <- .cn_fit(d)
  expect_equal(f$att.avg, mean(.cn_ols(d)[d$D == 1]), tolerance = 1e-6)
  expect_no_match(attr(f, "said"), "Only one")
  ## the tables of the fit follow
  f <- .cn_jack(d)
  tab <- estimand(f, "att", "calendar.time")
  expect_identical(is.na(tab$se), tab$calendar.time == 7)
  expect_identical(is.na(estimand(f, "att.cumu", "event.time")$se), c(FALSE, FALSE, TRUE, TRUE))
  ## a second connecting unit, and everything has a standard error
  z <- .cn_bridge()
  z$Y[z$id == 13 & z$time == 2] <- 20
  h <- .cn_hand(z)
  expect_false(any(h$lone))
  f <- .cn_jack(z)
  .cn_check(f, h, "two units")
  expect_null(f$lone.cells)
  expect_no_match(attr(f, "said"), "Only one")
})

test_that("a chain rests on each unit that is a link of its own", {
  ## unit 5 alone links periods 1 and 3; units 6, 7 link 3 and 7
  b <- .cn_panel(rep(5, 4), N = 14, TT = 8, seed = 4)
  d <- .cn_only(.cn_only(.cn_only(.cn_only(b, 1:4, 1), 5, c(1, 3)), 6:7, c(3, 7)), 8:14, c(1, 2, 4:6, 8))
  for (from in c("notyettreated", .cn_nt)) {
    h <- .cn_hand(d, never = from == .cn_nt)
    expect_identical(which(h$lone & d$D == 1), which(d$D == 1 & d$time == 7))
    f <- .cn_jack(d, time.component.from = from)
    .cn_check(f, h, from)
    expect_match(attr(f, "said"), "connects period 7", info = from)
  }
})

test_that("one treated unit can depend on a connection that the others do not need", {
  ## unit 1 has period 2 only before treatment, and of the untreated units only unit 12 has it
  b <- .cn_panel(rep(4, 4), N = 12, TT = 6, seed = 4)
  d <- .cn_only(.cn_only(b, 1, 2), 2:11, c(1, 3:6))
  for (from in c("notyettreated", .cn_nt)) for (m in c("fe", "cfe")) {
    h <- .cn_hand(d, never = from == .cn_nt)
    expect_identical(which(h$lone & d$D == 1), which(d$D == 1 & d$id == 1))
    f <- .cn_jack(d, method = m, r = 0, time.component.from = from)
    .cn_check(f, h, paste(from, m))
  }
})

test_that("in sparse panels the jackknife is an explicit loop over the units, blank where one unit connects", {
  lone <- 0
  for (s in 1:3) {
    d <- .cn_panel(c(4, 4, 5, 6, 6), N = 13, TT = 7, seed = 100 + s)
    d$Y[d$D == 0 & stats::runif(nrow(d)) < 0.5] <- NA
    d$rt <- (d$id %% 2) * 100 + d$time
    for (a in c("fe", "region", "never")) {
      h <- .cn_hand(d, by = if (a == "region") d$rt else d$time, never = a == "never")
      f <- if (a == "fe") .cn_jack(d) else if (a == "never") .cn_jack(d, method = "cfe", r = 0, time.component.from = .cn_nt)
           else .cn_jack(d, method = "cfe", r = 0, index = c("id", "time", "rt"), tol = 1e-7)
      .cn_check(f, h, paste(s, a), tol = 1e-4)
      lone <- lone + any(h$lone & d$D == 1)
    }
  }
  expect_gte(lone, 3)
})

test_that("with clusters the connection can rest on one cluster", {
  ## units 13 and 14 both connect period 7; unit 12 has period 7 only
  b <- .cn_panel(rep(5, 4), N = 14, TT = 8, seed = 4)
  d <- .cn_only(.cn_only(.cn_only(b, 5:11, c(1:6, 8)), 12, 7), 13:14, c(1:4, 7))
  d$cl <- (d$id + 1) %/% 2
  h <- .cn_hand(d, cl = d$cl)
  expect_identical(which(h$lone & d$D == 1), which(d$D == 1 & d$time == 7))
  f <- .cn_boot(d, cl = "cl")
  .cn_check(f, h, "cl", se = FALSE)
  expect_match(attr(f, "said"), "Only one untreated cluster connects period 7 to the periods before treatment", fixed = TRUE)
  ## without clusters two units connect it
  h <- .cn_hand(d)
  expect_false(any(h$lone & d$D == 1))
  f <- .cn_boot(d)
  .cn_check(f, h, "no cl", se = FALSE)
  expect_null(f$lone.cells)
})

test_that("a bootstrap draw has the effects that its own units connect", {
  ## units 12 and 13 connect period 7, unit 14 has period 7 only
  b <- .cn_panel(rep(5, 4), N = 14, TT = 8, seed = 4)
  d <- .cn_only(.cn_only(.cn_only(.cn_only(b, 5:11, c(1:6, 8)), 12, c(1:4, 7)), 13, c(3, 7)), 14, 7)
  f <- .cn_boot(d, nboots = 40)
  lost <- 0
  avg <- vapply(seq_along(f$colnames.boot), function(j) {
    u <- f$id[f$colnames.boot[[j]]]
    z <- do.call(rbind, lapply(seq_along(u), function(i) transform(d[d$id == u[i], ], id = i)))
    e <- .cn_ols(z)
    tr <- z$D == 1
    expect_equal(f$eff.boot[cbind(z$time, z$id, j)][tr], e[tr], tolerance = 1e-5, info = j)
    lost <<- lost + (anyNA(e[tr & z$time == 7]) && !all(is.na(z$Y[z$D == 0 & z$time == 7])))
    mean(e[tr])
  }, 0)
  expect_gt(lost, 0)
  expect_equal(as.numeric(f$att.avg.boot), avg, tolerance = 1e-5)
  expect_equal(unname(f$est.avg[1, 2]), stats::sd(avg, na.rm = TRUE), tolerance = 1e-5)
})

test_that("pairs with pair-by-period effects have a standard error when pairs are drawn", {
  K <- 6
  d <- .cn_panel(rep(c(4, 5), K / 2), N = 2 * K, TT = 6, seed = 6)
  d$pair <- (d$id - 1) %% K + 1
  d$pt <- d$pair * 100 + d$time
  d$Y <- d$Y + stats::rnorm(max(d$pt), sd = 0.5)[d$pt]
  one <- lapply(1:K, function(p) {
    gap <- d$Y[d$id == p] - d$Y[d$id == p + K]
    treated <- d$D[d$id == p] == 1
    gap[treated] - mean(gap[!treated])
  })
  fit <- function(...) .cn_fit(d, method = "cfe", r = 0, index = c("id", "time", "pt"), se = TRUE, keep.sims = TRUE,
                              tol = 1e-7, ...)
  f <- fit(vartype = "bootstrap", cl = "pair", nboots = 25, seed = 1)
  draws <- vapply(f$colnames.boot, function(u) mean(unlist(one[f$id[u][f$id[u] <= K]])), 0)
  .cn_table(f$est.avg, c(mean(unlist(one)), stats::sd(draws)))
  expect_equal(as.numeric(f$att.avg.boot), draws, tolerance = 1e-5)
  expect_false(anyNA(f$est.att[f$time > 0, "S.E."]))
  expect_null(f$lone.cells)
  expect_no_match(attr(f, "said"), "Only one")
  ## without `cl` each effect rests on the other unit of the pair, and the message says what to do
  for (v in c("bootstrap", "jackknife")) {
    f <- fit(vartype = v, nboots = 10, seed = 1)
    .cn_table(f$est.avg, c(mean(unlist(one)), NA), v)
    expect_match(attr(f, "said"), "Only one untreated unit has an outcome in some group of units", info = v)
    expect_match(attr(f, "said"), "matched sets.*vartype = \"bootstrap\" with `cl` set to the matched sets", info = v)
  }
})

## == Leave-one-period-out ======================================================

## The table of the leave-one-period-out estimates against the fit without each event time.
.cn_loo <- function(f, d, by = d$time, never = FALSE, info = NULL) {
  s <- as.numeric(rownames(f$pre.est.att))
  want <- vapply(s, function(s) {
    held <- .cn_ever(d) & d$on == s
    .cn_mean(.cn_hand(d, by = by, held = held, never = never), held & !is.na(d$Y))
  }, c(0, 0))
  .cn_table(f$pre.est.att, want, info)
  colnames(want) <- s
  want
}

test_that("leave-one-period-out: an event time averages the observations that keep a counterfactual", {
  b <- .cn_panel(rep(6, 5), N = 13, TT = 8, seed = 3)
  ## only treated units have an outcome in period 5
  d <- .cn_only(b, 6:13, c(1:4, 6:8))
  f <- .cn_jack(d, loo = TRUE)
  want <- .cn_loo(f, d, info = "none left")
  expect_identical(unname(is.na(want[1, ])), colnames(want) == "0")
  expect_match(attr(f, "said"), "Without event time 0, 5 observations have no counterfactual, in period 5", fixed = TRUE)
  ## in period 6 only the units treated from period 7 on have an untreated outcome
  q <- .cn_panel(c(6, 6, 6, 7, 7, 7), N = 13, TT = 8, seed = 3)
  d <- .cn_only(q, 7:13, c(1:5, 7:8))
  f <- .cn_jack(d, loo = TRUE)
  want <- .cn_loo(f, d, info = "two starts")
  expect_false(anyNA(want))
  expect_equal(sum(is.na(.cn_ols(d, held = .cn_ever(d) & d$on == 0)[d$on %in% 0])), 3)
  expect_match(attr(f, "said"), "Without event time 0, ", fixed = TRUE)
  ## the same in one of two regions
  d <- b
  d$rt <- (d$id %% 2) * 100 + d$time
  d$Y[d$time == 5 & d$id > 5 & d$id %% 2 == 1] <- NA
  f <- .cn_jack(d, loo = TRUE, method = "cfe", r = 0, index = c("id", "time", "rt"), tol = 1e-7)
  expect_false(anyNA(.cn_loo(f, d, by = d$rt, info = "region")))
  expect_match(attr(f, "said"), "Without event time 0, 3 observations have no counterfactual", fixed = TRUE)
  ## the held-out period takes the connection: units 1 and 2 keep period 1 only, and no unit
  ## has an outcome both there and later
  d <- .cn_only(.cn_only(.cn_only(b, 1:2, c(1, 5)), 3:5, 2:5), 6:9, 1)
  d <- .cn_only(d, 10:13, 2:8)
  f <- .cn_jack(d, loo = TRUE)
  .cn_loo(f, d, info = "connection")
  expect_equal(which(is.na(.cn_ols(d, held = d$on %in% 0)) & d$on %in% 0), c(5, 13))
  expect_match(attr(f, "said"), paste("Without event time 0, 8 observations have no counterfactual .*no untreated unit", .cn_both))
})

test_that("leave-one-period-out: the F test leaves the first period out", {
  ## of the untreated units only unit 16 has an outcome in period 1
  b <- .cn_panel(rep(6, 6), N = 16, TT = 8, seed = 5)
  d <- .cn_only(b, 7:15, 2:8)
  f <- .cn_jack(d, loo = TRUE, proportion = 0)
  want <- .cn_loo(f, d)
  expect_identical(unname(is.na(want[2, ])), colnames(want) == "-4")
  ## by hand from the refits of the other four event times
  s <- -3:0
  pseudo <- vapply(s, function(s) {
    held <- d$on %in% s
    h <- .cn_hand(d, held = held)
    16 * mean(h$full[held]) - 15 * vapply(1:16, function(j) mean(h$reps[held & d$id != j, j]), 0)
  }, numeric(16))
  e <- want[1, as.character(s)]
  F <- (6 - 4) / ((6 - 1) * 4) * drop(e %*% solve(stats::cov(pseudo) / 16) %*% e)
  expect_equal(f$loo.test.out$f.stat, F, tolerance = 1e-4)
  expect_equal(f$loo.test.out$f.p, stats::pf(F, 4, 2, lower.tail = FALSE), tolerance = 1e-4)
  expect_equal(c(f$loo.test.out$df1, f$loo.test.out$df2), c(4, 2))
})

## == Tools for moderators =======================================================

## Two groups, M = 0 and 1, each with four treated units (from period 5 or 7 on) and six
## others. Of the untreated units among `ids`, all but two have no outcome in period `p`; the
## last two have only `p` ("none"), or the last one connects it ("one"). "empty": nobody has it.
.cn_groups <- function(kind, ids, p, start = c(5, 5, 5, 5, 7, 7, 7, 7), effect = 0.5) {
  d <- .cn_panel(start, N = 20, TT = 8, seed = 11)
  d$M <- d$id %% 2
  d$H <- as.integer(d$id %% 4 < 2)
  d$mt <- d$M * 100 + d$time
  d$Y <- d$Y + effect * stats::rnorm(16)[d$M * 8 + d$time]
  n <- length(ids)
  d$Y[d$id %in% ids & d$time == p] <- NA
  if (kind == "empty") return(d)
  y <- .cn_panel(start, N = 20, TT = 8, seed = 12)$Y
  last <- d$id %in% ids[n - 1:0]
  d$Y[last & d$time == p] <- y[last & d$time == p]
  if (kind == "one") .cn_only(d, ids[n - 1], p) else .cn_only(d, ids[n - 1:0], p)
}
.cn_odd <- seq(9, 19, 2)

## The mean gap of the cells `rows`, or with `split` that of M = 1 minus that of M = 0, and the
## jackknife standard error of these tools.
.cn_gap <- function(h, rows, split = FALSE) {
  use <- rows & !is.na(h$full)
  of <- function(e, k) if (split) mean(e[k & h$d$M == 1]) - mean(e[k & h$d$M == 0]) else mean(e[k])
  est <- of(h$full, use)
  if (is.nan(est)) return(c(NA, NA))
  if (any(h$lone[use])) return(c(est, NA))
  r <- vapply(seq_len(ncol(h$reps)), function(j) of(h$reps[, j], use & !h$own[, j]), 0)
  c(est, sqrt((length(r) - 1) / length(r) * sum((r - mean(r))^2)))
}
.cn_tool <- function(got, want, info) {
  want <- matrix(want, ncol = 2, byrow = TRUE)
  est <- got$estimate
  est[is.nan(est)] <- NA
  expect_equal(est, want[, 1], tolerance = 1e-5, info = info)
  expect_equal(got$se, want[, 2], tolerance = 1e-5, info = info)
  expect_identical(is.na(got$ci.lower) & is.na(got$ci.upper), is.na(want[, 2]), info = info)
}
.cn_one <- "Only one untreated unit connects period"
.cn_none <- "or none that connect the period to the unit's untreated periods"

test_that("fect_moderate() and fect_cm() follow the rules within the groups", {
  for (kind in c("none", "one", "empty")) {
    d <- .cn_groups(kind, .cn_odd, 7)
    h <- .cn_hand(d, by = d$mt)
    tr <- d$D == 1
    expect_identical(which(tr & if (kind == "one") h$lone else is.na(h$full)), which(tr & d$M == 1 & d$time == 7))
    lost <- if (kind == "one") 0 else 4
    f <- .cn_fit(d, moderator = "M")
    r <- .cn_said(fect_moderate(f, vartype = "jackknife", heldout = FALSE))
    e <- r$value$estimates
    want <- cbind(.cn_gap(h, tr & d$M == 0), .cn_gap(h, tr & d$M == 1), .cn_gap(h, tr, split = TRUE))
    .cn_tool(e[match(c("EM level: 0", "EM level: 1", "EM contrast: 1 - 0"), e$term), ], want, kind)
    e <- r$value$by.time
    want <- vapply(seq_len(nrow(e)), function(j) {
      k <- tr & d$on == e$event.time[j]
      if (e$term[j] == "contrast") .cn_gap(h, k, split = TRUE) else .cn_gap(h, k & d$M == as.numeric(e$term[j]))
    }, c(0, 0))
    .cn_tool(e, want, paste(kind, "by event time"))
    expect_equal(r$value$n.unsupported[["treated"]], lost, info = kind)
    q <- .cn_said(fect_cm(f, gps = ~ H, data = d, vartype = "jackknife", k = 2))
    e <- q$value$estimates
    ## H is balanced in the two groups, so its weights change no estimate
    expect_equal(e$estimate[1:3], c(.cn_gap(h, tr & d$M == 0)[1], .cn_gap(h, tr & d$M == 1)[1],
                                    .cn_gap(h, tr, split = TRUE)[1]), tolerance = 1e-5, info = kind)
    expect_identical(is.na(e$se[1:3]), c(FALSE, kind == "one", kind == "one"), info = kind)
    expect_identical(is.na(e$ci.lower[1:3]), is.na(e$se[1:3]), info = kind)
    expect_equal(q$value$n.unsupported[["treated"]], lost, info = kind)
    for (said in c(r$said, q$said)) {
      if (kind == "one") expect_match(said, paste(.cn_one, "7 (M = 1)"), fixed = TRUE)
      else expect_match(said, paste0("4 treated and 0 held-out cells lie in periods whose period effect the first stage cannot ",
                                     "estimate (no untreated cells in the moderator group",
                                     if (kind == "none") paste0(", ", .cn_none), "); they are left out"), fixed = TRUE)
    }
  }
})

test_that("fect_pb() and fect_carryover() follow the rules for the cells they hold out", {
  ## of group 1 only the early starters, whose last period before treatment is held out, and
  ## two never-treated units have an outcome in period 4
  for (kind in c("none", "one")) {
    d <- .cn_groups(kind, c(5, 7, .cn_odd), 4)
    r <- .cn_said(fect_pb(.cn_fit(d, moderator = "M"), vartype = "jackknife", k = 2, n.single = 2))
    e <- r$value$estimates
    want <- vapply(seq_len(nrow(e)), function(j) {
      ## event time -1 of the table is the last period before treatment
      s <- if (e$event.time[j] > 0) e$event.time[j] else e$event.time[j] + 1
      held <- .cn_ever(d) & d$on %in% if (s > 0) 99 else if (grepl("block", e$type[j])) -1:0 else s
      .cn_gap(.cn_hand(d, by = d$mt, held = held), d$on %in% s & !is.na(d$Y), split = TRUE)
    }, c(0, 0))
    .cn_tool(e, want, paste("pb", kind))
    if (kind == "one") {
      expect_true(anyNA(want[2, ]) && !anyNA(want[1, ]))
      expect_true(is.na(r$value$wald[["p"]]))
      expect_match(r$said, paste(.cn_one, "4 (M = 1)"), fixed = TRUE)
    } else {
      expect_false(anyNA(want))
      expect_equal(r$value$n.unsupported[["heldout"]], 2)
      expect_match(r$said, .cn_none, fixed = TRUE)
    }
  }
  ## treatment ends after period 5; of group 1 only the units it has just left, and two
  ## never-treated units, have an untreated outcome in period 6
  for (kind in c("none", "one")) {
    d <- .cn_groups(kind, .cn_odd, 6, start = rep(4, 8))
    d$D[d$time > 5] <- 0
    d$off <- ifelse(d$id <= 8, d$time - 5, NA)
    h <- .cn_hand(d, by = d$mt, held = d$off %in% 1:2)
    r <- .cn_said(fect_carryover(.cn_fit(d, moderator = "M"), L = 2, vartype = "jackknife"))
    e <- r$value$estimates
    want <- vapply(seq_len(nrow(e)), function(j) {
      k <- d$off %in% e$period.after[j]
      if (e$term[j] == "difference") .cn_gap(h, k, split = TRUE) else .cn_gap(h, k & d$M == as.numeric(e$term[j]))
    }, c(0, 0))
    expect_equal(sum(is.na(want[2, ])), 2)
    .cn_tool(e, want, paste("carryover", kind))
    expect_equal(r$value$n.unsupported[["carryover"]], if (kind == "none") 4 else 0)
    expect_match(r$said, if (kind == "none") .cn_none else paste(.cn_one, "6 (M = 1)"), fixed = TRUE)
  }
})

test_that("with common period effects the moderator tools need a connection over all units", {
  for (kind in c("none", "one", "empty")) {
    d <- .cn_groups(kind, 9:20, 7, effect = 0)
    h <- .cn_hand(d)
    tr <- d$D == 1
    f <- .cn_fit(d, moderator = "M", moderator.fe = "common")
    r <- .cn_said(fect_moderate(f, vartype = "jackknife", heldout = FALSE))
    e <- r$value$estimates
    .cn_tool(e[match(c("EM level: 0", "EM level: 1"), e$term), ],
             cbind(.cn_gap(h, tr & d$M == 0), .cn_gap(h, tr & d$M == 1)), kind)
    expect_equal(r$value$n.unsupported[["treated"]], if (kind == "one") 0 else 8, info = kind)
    if (kind == "one") expect_match(r$said, paste(.cn_one, "7 to"), fixed = TRUE)
    else expect_match(r$said, paste0("(no untreated cells", if (kind == "none") paste0(", ", .cn_none), "); they are left out"),
                      fixed = TRUE)
  }
  ## a group without an outcome in period 7 keeps its standard error
  d <- .cn_groups("one", 9:20, 7, start = c(5, 8, 5, 8, 7, 8, 7, 8), effect = 0)
  d$Y[d$id <= 8 & d$M == 0 & d$time == 7] <- NA
  h <- .cn_hand(d)
  r <- .cn_said(fect_moderate(.cn_fit(d, moderator = "M", moderator.fe = "common"), vartype = "jackknife", heldout = FALSE))
  want <- cbind(.cn_gap(h, d$D == 1 & d$M == 0), .cn_gap(h, d$D == 1 & d$M == 1))
  expect_identical(is.na(want[2, ]), c(FALSE, TRUE))
  .cn_tool(r$value$estimates[1:2, ], want, "one group")
})

test_that("a difference between groups in which the common period effect cancels", {
  ## both groups have the same share of their cells in period 7, so its effect, which rests on
  ## one unit, drops out of the difference. The difference has no standard error, or that of
  ## the same difference in every refit.
  d <- .cn_groups("one", 9:20, 7, effect = 0)
  split <- function(k) {
    z <- d[k, ]
    r <- .cn_regress(z, z$D == 0 & !is.na(z$Y), z$time)
    w <- ifelse(z$D == 1, ifelse(z$M == 1, 1 / sum(z$D[z$M == 1]), -1 / sum(z$D[z$M == 0])), 0)
    sum((w * z$Y)[w != 0]) - drop(w %*% r$X %*% r$b)
  }
  want <- split(rep(TRUE, nrow(d)))
  reps <- vapply(1:20, function(j) split(d$id != j), 0)
  expect_equal(reps[20], want, tolerance = 1e-8)   # without unit 20, which connects period 7
  r <- .cn_said(fect_moderate(.cn_fit(d, moderator = "M", moderator.fe = "common"), vartype = "jackknife", heldout = FALSE))
  e <- r$value$estimates
  e <- e[e$term == "EM contrast: 1 - 0", ]
  expect_equal(e$estimate, want, tolerance = 1e-5)
  if (!is.na(e$se)) expect_equal(e$se, sqrt(19 / 20 * sum((reps - mean(reps))^2)), tolerance = 1e-4)
})

## == Units and refits that drop out ============================================

test_that("the balanced sample leaves out a unit that a test window pushes below min.T0", {
  for (test in c("placebo", "carryover")) {
    d <- .cn_panel(if (test == "placebo") c(4, 6, 6, 7, 7) else rep(4, 5), N = 14, TT = 9, seed = 5)
    if (test == "placebo") {
      held <- d$on %in% -1:0
      window <- list(placeboTest = TRUE, placebo.period = c(-1, 0))
    } else {
      d$D[d$time > 6] <- 0
      d$Y[d$id == 1 & d$time %in% c(1, 9)] <- NA
      held <- .cn_ever(d) & d$time %in% 7:8
      window <- list(carryoverTest = TRUE, carryover.period = c(1, 2))
    }
    ## untreated outcomes in all, and without the window
    left <- function(use) sum(d$id == 1 & d$D == 0 & !is.na(d$Y) & use)
    expect_gte(left(TRUE), 3)
    expect_lt(left(!held), 3)
    kept <- d$id > 1
    h <- .cn_hand(d[kept, ], held = held[kept])
    ## the units kept have an outcome at every event time from -1 to 2
    bal <- h$d$on %in% 1:2
    for (m in c("fe", "cfe")) for (se in c(FALSE, TRUE)) {
      info <- paste(test, m, se)
      f <- do.call(.cn_fit, c(list(d, method = m, r = 0, min.T0 = 3, balance.period = c(-1, 2), se = se,
                                   vartype = "jackknife", keep.sims = TRUE), window))
      expect_equal(as.numeric(f$remove.id), 1, info = info)
      expect_equal(f$balance.avg.att, mean(h$full[bal]), tolerance = 1e-5, info = info)
      if (se) .cn_table(f$est.balance.avg, .cn_mean(h, bal), info)
      if (se) .cn_table(f$est.avg, .cn_mean(h, h$d$D == 1), info)
    }
  }
})

test_that("carryover.rm with one event time after treatment and a refit without treated units", {
  for (last in 5:6) {
    d <- .cn_panel(4, N = 12, TT = 7, seed = 7)
    d$D[d$time > last] <- 0
    out <- d$id == 1 & d$time == last + 1    # the period removed from the fit
    h <- .cn_hand(d, held = out)
    ## the refit without unit 1 has no treated unit: it is dropped, and 11 refits are left
    h$reps <- h$reps[, -1]
    h$own <- h$own[, -1]
    for (m in c("fe", "ife", "cfe")) {
      info <- paste(last, m)
      f <- expect_one_treated(.cn_jack(d, method = m, r = 0, carryover.rm = 1))
      expect_match(attr(f, "said"), "1 of 12 jackknife replicates failed", fixed = TRUE, info = info)
      .cn_table(f$est.avg, .cn_mean(h, d$D == 1), info)
      .cn_table(f$est.carry.att, .cn_mean(h, out), info)
    }
  }
})

## == Panels in which every effect has several connections ======================

test_that("complete and unbalanced panels keep their numbers", {
  d <- .cn_panel(c(5, 5, 6, 7), N = 12, TT = 8, seed = 8)
  z <- d
  z$Y[sample(which(d$D == 0), 12)] <- NA
  ## the overall ATT, and its jackknife and bootstrap standard errors, in the version before
  before <- list(c(1.86117983, 0.08113044, 0.06562710),
                 c(1.86395147, 0.08600120, 0.07061287),
                 c(1.83552907, 0.07723718, 0.05918717),
                 c(1.83811629, 0.06731216, 0.05288692))
  k <- 0
  for (q in list(d, z)) for (from in c("notyettreated", .cn_nt)) {
    k <- k + 1
    f <- .cn_jack(q, time.component.from = from)
    .cn_check(f, .cn_hand(q, never = from == .cn_nt), paste(k, from))
    g <- .cn_boot(q, time.component.from = from)
    expect_equal(unname(c(f$est.avg[1, 1:2], g$est.avg[1, 2])), before[[k]], tolerance = 1e-6, info = paste(k, from))
    expect_null(f$lone.cells)
    expect_no_match(paste(attr(f, "said"), attr(g, "said")), "counterfactual|Only one")
  }
})
