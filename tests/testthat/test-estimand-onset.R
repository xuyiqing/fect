## ---------------------------------------------------------------
## estimand(..., onset = ): treated cells without an event time. A unit that is
## already treated when it is first observed, and leaves treatment later, has
## treated cells whose spell has no start in the data (fit$T.on is NA there).
## onset = "observed", the default, leaves them out and says so; "any" takes them.
## Expected values come from slots of the fit that average the same cells
## (est.avg, est.eff.calendar) or are worked out from the stored effects (eff,
## eff.boot) without calling estimand(). Rows are shuffled, ids are in no order
## and periods are not evenly spaced.
## Self-contained: helpers are prefixed .on_.
## ---------------------------------------------------------------

skip_on_cran()

## -- panels ----------

.on_years <- c(1990, 1991, 1993, 1994, 1996, 1999, 2000, 2003, 2004, 2006, 2007,
               2010, 2012, 2013)

## `treated` lists the treated periods of each unit, out of 14.
.on_panel <- function(treated, seed = 1) {
  set.seed(seed)
  N <- length(treated)
  i <- rep(seq_len(N), each = 14)
  t <- rep(1:14, N)
  d <- data.frame(i = i, t = t, id = sample(100:999, N)[i], time = .on_years[t],
                  D = as.integer(unlist(lapply(treated, function(a) 1:14 %in% a))))
  d$w <- stats::runif(nrow(d), 1, 4)
  d$Y <- 30 + 2 * stats::rnorm(N)[i] + stats::rnorm(14)[t] +
    d$D * (1 + 2 * stats::rnorm(N)[i] + 0.3 * t) + stats::rnorm(nrow(d), sd = 0.6)
  d
}

## Units 1 to 5 are treated when first observed: unit 3 has a second spell, unit 4
## has no rows before the 3rd period. Unit 6 is always treated, so fect() drops it.
## Units 7 to 16 start treatment later, unit 7 in the 3rd period like unit 4.
.on_first <- list(1:3, 1:2, c(1:3, 9:11), 3:5, 1:4)
.on_late <- c(list(3:6), rep(list(6:14, 7:14, 8:10), each = 3))
.on_d <- .on_panel(c(.on_first, list(1:14), .on_late, rep(list(integer(0)), 14)))
.on_d <- .on_d[!(.on_d$i == 4 & .on_d$t < 3), ]
## Outcomes are missing for treated cells of both kinds and for untreated ones.
.on_d$Y[with(.on_d, (i == 1 & t == 2) | (i == 3 & t == 10) | (i %in% 8:9 & t == 8) |
               (i == 20 & t %in% 3:4))] <- NA

.on_none <- .on_panel(c(list(1:14), .on_late, rep(list(integer(0)), 14)), seed = 2)

## The comparisons are within a fit, so few draws and a loose tolerance serve.
.on_fit <- function(d, ..., se = TRUE, method = "fe") {
  ife <- method == "ife"
  set.seed(11)
  suppressWarnings(suppressMessages(
    fect(Y ~ D, data = d[sample(nrow(d)), ], index = c("id", "time"), method = method,
         r = if (ife) 1 else NULL, CV = FALSE, se = se, nboots = if (ife) 15 else 30,
         tol = if (ife) 1e-3 else 1e-5, keep.sims = se, parallel = FALSE, seed = 1, ...)))
}

.on_fits <- list(
  boot = .on_fit(.on_d),
  jack = .on_fit(.on_d, vartype = "jackknife"),
  W = .on_fit(.on_d, W = "w"),
  W.jack = .on_fit(.on_d, W = "w", vartype = "jackknife"),
  ife = .on_fit(.on_d, method = "ife"),
  ife.jack = .on_fit(.on_d, method = "ife", vartype = "jackknife"),
  ife.W = .on_fit(.on_d, method = "ife", W = "w"))
.on_point <- .on_fit(.on_d, se = FALSE)
.on_placebo <- .on_fit(.on_d, placeboTest = TRUE, placebo.period = c(-1, 0))
.on_carry <- .on_fit(.on_d, carryoverTest = TRUE, carryover.period = c(1, 2))
.on_plain <- list(boot = .on_fit(.on_none),
                  jack = .on_fit(.on_none, vartype = "jackknife"))

.on_axes <- c("overall", "calendar.time", "cohort")

## Value of a call and the messages it gave. Warnings about few draws are not the
## subject here.
.on_run <- function(expr) {
  msg <- character(0)
  val <- withCallingHandlers(expr, message = function(m) {
    msg <<- c(msg, trimws(conditionMessage(m)))
    invokeRestart("muffleMessage")
  }, warning = function(w) invokeRestart("muffleWarning"))
  list(val = val, msg = msg)
}
.on_att <- function(fit, by = "overall", ...) .on_run(estimand(fit, "att", by, ...))$val
.on_error <- function(expr) {
  tryCatch({
    .on_run(expr)
    NA_character_
  }, error = conditionMessage)
}

## -- the calculation from the stored effects ----------

.on_treated <- function(fit) !is.na(fit$D.dat) & fit$D.dat == 1
## Cells with an outcome in the data.
.on_seen <- function(fit, d = .on_d) {
  m <- array(FALSE, dim(fit$eff))
  d <- d[d$id %in% fit$id & !is.na(d$Y), ]
  m[cbind(match(d$time, fit$rawtime), match(d$id, fit$id))] <- TRUE
  m
}

## Row of each cell: its period or the unit's first treated period.
.on_key <- function(fit, by) {
  D <- .on_treated(fit)
  if (by == "overall") return(array(1L, dim(D)))
  if (by == "calendar.time") return(row(D))
  first <- apply(D, 2, function(v) if (any(v)) which(v)[1] else NA_integer_)
  matrix(first, nrow(D), ncol(D), byrow = TRUE)
}

## The table for the treated cells, with or without those that have no event time.
## `keep` is a matrix of the cells a filter keeps. Column k of eff.boot[, , b] is
## the unit colnames.boot[[b]][k].
.on_hand <- function(fit, by, any, keep = NULL, level = 0.95, d = .on_d) {
  mask <- .on_treated(fit)
  if (!any) mask <- mask & !is.na(fit$T.on)
  if (!is.null(keep)) mask <- mask & keep
  key <- .on_key(fit, by)
  w <- fit[["W.agg", exact = TRUE]]
  if (is.null(w)) w <- array(1, dim(mask))
  rows <- sort(unique(key[mask]))
  means <- function(e, u) {
    m <- mask[, u, drop = FALSE] & !is.na(e)
    vapply(rows, function(r) {
      s <- which(m & key[, u, drop = FALSE] == r)
      if (length(s)) sum(e[s] * w[, u, drop = FALSE][s]) / sum(w[, u, drop = FALSE][s])
      else NA_real_
    }, numeric(1))
  }
  seen <- mask & .on_seen(fit, d)
  out <- data.frame(row = rows, estimate = means(fit$eff, seq_len(ncol(fit$eff))),
                    n_cells = vapply(rows, function(r) sum(seen & key == r), 1L),
                    weight = vapply(rows, function(r) sum(w[seen & key == r]), 1))
  if (is.null(fit$eff.boot)) return(out)
  B <- dim(fit$eff.boot)[3]
  th <- matrix(vapply(seq_len(B), function(b) {
    u <- as.integer(fit$colnames.boot[[b]])
    means(matrix(fit$eff.boot[, seq_along(u), b], nrow(mask)), u)
  }, numeric(length(rows))), length(rows))
  out$n_draws <- rowSums(!is.na(th))
  out$se <- vapply(seq_along(rows), function(r) {
    v <- th[r, !is.na(th[r, ])]
    if (fit$vartype == "bootstrap") return(stats::sd(v))
    sqrt(stats::var(B * out$estimate[r] - (B - 1) * v) / length(v))
  }, numeric(1))
  z <- ifelse(out$n_draws < B / 2, NA, stats::qnorm((1 + level) / 2))
  out$lo <- out$estimate - z * out$se
  out$hi <- out$estimate + z * out$se
  out
}

.on_expect <- function(tab, fit, by, want, info = NULL) {
  expect_equal(nrow(tab), nrow(want), info = info)
  expect_equal(tab$estimate, want$estimate, tolerance = 1e-10, info = info)
  expect_equal(tab$n_cells, want$n_cells, info = info)
  if (by != "overall") {
    expect_equal(tab[[by]], fit$rawtime[want$row], info = info)
    expect_equal(tab$weight, want$weight, tolerance = 1e-10, info = info)
  }
  if (is.null(want$se)) return(invisible())
  if (by != "overall") expect_equal(tab$n_draws, want$n_draws, info = info)
  expect_equal(tab$se, want$se, tolerance = 1e-10, info = info)
  expect_equal(tab$ci.lo, want$lo, tolerance = 1e-10, info = info)
  expect_equal(tab$ci.hi, want$hi, tolerance = 1e-10, info = info)
}

## Average of the rows of a table, weighted by `weight`.
.on_total <- function(tab) sum(tab$weight * tab$estimate) / sum(tab$weight)

test_that("the panel has the cells these tests need", {
  for (nm in names(.on_fits)) {
    f <- .on_fits[[nm]]
    no.time <- .on_treated(f) & is.na(f$T.on)
    unit <- .on_d$i[match(f$id[colSums(no.time) > 0], .on_d$id)]
    expect_setequal(unit, 1:5)
    ## 3 + 2 + 3 + 3 + 4 cells, one of them without an outcome
    expect_equal(sum(no.time), 15L, info = nm)
    expect_equal(sum(no.time & .on_seen(f)), 14L, info = nm)
    expect_false(.on_d$id[.on_d$i == 6][1] %in% f$id)
  }
  for (f in .on_plain) expect_false(any(.on_treated(f) & is.na(f$T.on)))
})

## -- 1. the overall ATT ----------

test_that("onset = \"any\" gives the overall ATT of the fit", {
  for (nm in names(.on_fits)) {
    f <- .on_fits[[nm]]
    r <- .on_att(f, onset = "any")
    expect_equal(unlist(r[c("estimate", "se", "ci.lo", "ci.hi")], use.names = FALSE),
                 unname(f$est.avg[1, c("ATT.avg", "S.E.", "CI.lower", "CI.upper")]),
                 tolerance = 1e-10, info = nm)
    expect_equal(r$n_cells, sum(.on_treated(f) & .on_seen(f)), info = nm)
    .on_expect(r, f, "overall", .on_hand(f, "overall", TRUE), nm)
    ## the cells make a difference
    expect_gt(abs(r$estimate - .on_att(f)$estimate), 0.05)
  }
})

test_that("onset = \"any\" gives point estimates without draws", {
  f <- .on_point
  r <- .on_att(f, vartype = "none", onset = "any")
  expect_equal(r$estimate, f$att.avg, tolerance = 1e-10)
  expect_equal(r$estimate, mean(f$eff[.on_treated(f)], na.rm = TRUE), tolerance = 1e-10)
  expect_equal(r$n_cells, sum(.on_treated(f) & .on_seen(f)))
  expect_true(is.na(r$se))
  for (by in .on_axes[-1]) {
    .on_expect(.on_att(f, by, vartype = "none", onset = "any"), f, by,
               .on_hand(f, by, TRUE), by)
  }
})

test_that("onset = \"any\" takes the other interval settings", {
  f <- .on_fits$boot
  r <- .on_att(f, onset = "any", conf.level = 0.8)
  want <- .on_hand(f, "overall", TRUE, level = 0.8)
  expect_equal(c(r$ci.lo, r$ci.hi), c(want$lo, want$hi), tolerance = 1e-10)
  r <- .on_att(f, onset = "any", ci.method = "percentile")
  expect_equal(c(r$ci.lo, r$ci.hi),
               stats::quantile(c(f$att.avg.boot), c(0.025, 0.975), names = FALSE),
               tolerance = 1e-10)
})

## -- 2. the two tables ----------

test_that("by calendar time, onset = \"any\" gives the fit's calendar table", {
  for (nm in c("boot", "jack", "ife", "ife.jack")) {
    f <- .on_fits[[nm]]
    r <- .on_att(f, "calendar.time", onset = "any")
    ref <- f$est.eff.calendar
    ref <- ref[ref[, "count"] > 0, ]
    expect_equal(as.character(r$calendar.time), rownames(ref), info = nm)
    expect_equal(unname(as.matrix(r[c("estimate", "se", "ci.lo", "ci.hi", "n_est")])),
                 unname(ref[, c("ATT-calendar", "S.E.", "CI.lower", "CI.upper", "count")]),
                 tolerance = 1e-10, info = nm)
    ## the first two periods have no other treated cells
    expect_true(all(.on_years[1:2] %in% r$calendar.time), info = nm)
    expect_false(any(.on_years[1:2] %in% .on_att(f, "calendar.time")$calendar.time),
                 info = nm)
  }
})

test_that("both tables with onset = \"any\" equal the calculation and add up to the ATT", {
  for (nm in names(.on_fits)) {
    f <- .on_fits[[nm]]
    for (by in .on_axes[-1]) {
      info <- paste(nm, by)
      r <- .on_att(f, by, onset = "any")
      .on_expect(r, f, by, .on_hand(f, by, TRUE), info)
      expect_equal(.on_total(r), f$att.avg, tolerance = 1e-10, info = info)
    }
  }
})

test_that("the added cells join the row of the unit's first treated period", {
  f <- .on_fits$boot
  cells <- function(units) {
    d <- .on_d[.on_d$i %in% units & .on_d$D == 1 & !is.na(.on_d$Y), ]
    f$eff[cbind(match(d$time, f$rawtime), match(d$id, f$id))]
  }
  r <- .on_att(f, "cohort", onset = "any")
  expect_equal(r$cohort, .on_years[c(1, 3, 6, 7, 8)])
  ## units 1, 2, 3 and 5; unit 3 with both spells
  one <- r[r$cohort == .on_years[1], ]
  expect_equal(one$n_cells, 13L)
  expect_equal(one$estimate, mean(cells(c(1:3, 5))), tolerance = 1e-10)
  ## unit 4, first observed in the 3rd period, and unit 7, which starts then
  two <- r[r$cohort == .on_years[3], ]
  expect_equal(two$n_cells, 7L)
  expect_equal(two$estimate, mean(cells(c(4, 7))), tolerance = 1e-10)
  ## by default only the second spell of unit 3, in the same row, and unit 7
  r <- .on_att(f, "cohort")
  expect_equal(r$cohort, .on_years[c(1, 3, 6, 7, 8)])
  expect_equal(r$n_cells[1:2], c(2L, 4L))
  expect_equal(r$estimate[2], mean(cells(7)), tolerance = 1e-10)
})

## -- 3. cells ----------

## Filters as a formula, and as the matrix of the cells they keep.
.on_filters <- function(fit) {
  time <- matrix(fit$rawtime, nrow(fit$eff), ncol(fit$eff))
  id <- matrix(fit$id, nrow(fit$eff), ncol(fit$eff), byrow = TRUE)
  s <- fit$T.on
  out <- fit$id[seq(1, length(fit$id), by = 3)]
  list(
    added = list(~ is.na(event.time), is.na(s)),
    early = list(~ time <= 1996, time <= 1996),
    units = list(~ !id %in% out, array(!id %in% out, dim(id))),
    either = list(~ is.na(event.time) | event.time >= 3, is.na(s) | s >= 3),
    late = list(~ event.time >= 3, !is.na(s) & s >= 3))
}

test_that("with onset = \"any\", `cells` chooses among all treated cells", {
  for (nm in c("boot", "jack", "W")) {
    f <- .on_fits[[nm]]
    po <- imputed_outcomes(f)
    expect_equal(nrow(po), sum(.on_treated(f)), info = nm)
    at <- cbind(match(po$time, f$rawtime), match(po$id, f$id))
    filters <- .on_filters(f)
    for (k in names(filters)) {
      for (by in .on_axes) {
        info <- paste(nm, k, by)
        want <- .on_hand(f, by, TRUE, filters[[k]][[2]])
        r <- .on_att(f, by, cells = filters[[k]][[1]], onset = "any")
        .on_expect(r, f, by, want, info)
        ## the same cells as a logical vector, in the row order of imputed_outcomes()
        expect_equal(.on_att(f, by, cells = filters[[k]][[2]][at], onset = "any"), r,
                     info = info)
      }
    }
  }
})

test_that("the added cells and the others average to all of them", {
  f <- .on_fits$boot
  a <- .on_att(f, cells = ~ is.na(event.time), onset = "any")
  b <- .on_att(f)
  all <- .on_att(f, onset = "any")
  expect_equal(a$n_cells, 14L)
  expect_equal(a$n_cells + b$n_cells, all$n_cells)
  expect_equal((a$n_cells * a$estimate + b$n_cells * b$estimate) / all$n_cells,
               all$estimate, tolerance = 1e-10)
})

## -- 4. the default ----------

test_that("the default takes the cells with an event time", {
  for (nm in names(.on_fits)) {
    f <- .on_fits[[nm]]
    for (by in .on_axes) {
      info <- paste(nm, by)
      .on_expect(.on_att(f, by), f, by, .on_hand(f, by, FALSE), info)
      filters <- .on_filters(f)
      for (k in setdiff(names(filters), "added")) {
        .on_expect(.on_att(f, by, cells = filters[[k]][[1]]), f, by,
                   .on_hand(f, by, FALSE, filters[[k]][[2]]), paste(info, k))
      }
      .on_expect(.on_att(f, by, window = c(2, 4)), f, by,
                 .on_hand(f, by, FALSE, f$T.on %in% 2:4), paste(info, "window"))
    }
  }
})

test_that("the default takes every treated cell when all have an event time", {
  for (nm in names(.on_plain)) {
    f <- .on_plain[[nm]]
    for (by in .on_axes) {
      .on_expect(.on_att(f, by), f, by, .on_hand(f, by, TRUE, d = .on_none), paste(nm, by))
    }
    expect_equal(.on_att(f)$estimate, f$att.avg, tolerance = 1e-10, info = nm)
  }
})

test_that("a test and direction = \"off\" keep their results", {
  same <- function(r, est) {
    expect_equal(unlist(r[c("estimate", "se")], use.names = FALSE),
                 unname(est[1, 1:2]), tolerance = 1e-10)
  }
  same(.on_att(.on_placebo, test = "placebo"), .on_placebo$est.placebo)
  same(.on_att(.on_carry, test = "carryover"), .on_carry$est.carryover)
  f <- .on_fits$boot
  ## the treated cells of spells that end in the data
  ends <- .on_treated(f) & !is.na(f$T.off)
  r <- .on_att(f, direction = "off")
  expect_equal(r$estimate, mean(f$eff[ends], na.rm = TRUE), tolerance = 1e-10)
  expect_equal(r$n_cells, sum(ends & .on_seen(f)))
})

test_that("onset = \"observed\" is the default", {
  for (nm in c("boot", "W.jack")) {
    f <- .on_fits[[nm]]
    for (by in .on_axes) {
      expect_identical(.on_run(estimand(f, "att", by, onset = "observed")),
                       .on_run(estimand(f, "att", by)), info = paste(nm, by))
    }
  }
  expect_identical(.on_att(.on_carry, test = "carryover", onset = "observed"),
                   .on_att(.on_carry, test = "carryover"))
  f <- .on_fits$boot
  expect_identical(.on_run(estimand(f, "aptt", "event.time", onset = "observed")),
                   .on_run(estimand(f, "aptt", "event.time")))
})

## The one message, about `cells` treated cells of `units` units.
.on_expect_message <- function(r, cells, units, info = NULL) {
  expect_length(r$msg, 1L)
  expect_match(r$msg, paste0("\\b", cells, " treated ", if (cells == 1) "cell" else "cells",
                             " of ", units, " ", if (units == 1) "unit" else "units", "\\b"),
               info = info)
  expect_match(r$msg, if (cells == 1) "\\bis left out" else "\\bare left out", info = info)
  expect_match(r$msg, "onset = \"any\"", fixed = TRUE, info = info)
}

test_that("a message counts the cells that the default leaves out", {
  for (nm in c("boot", "jack", "W")) {
    for (by in .on_axes) {
      .on_expect_message(.on_run(estimand(.on_fits[[nm]], "att", by)), 14, 5, paste(nm, by))
    }
  }
  .on_expect_message(.on_run(estimand(.on_point, "att", "overall", vartype = "none")), 14, 5)
  .on_expect_message(.on_run(estimand(.on_placebo, "att", "overall")), 14, 5)
  ## only cells that `cells` would keep, in either form
  f <- .on_fits$boot
  id <- function(i) .on_d$id[.on_d$i == i][1]
  po <- imputed_outcomes(f)
  one <- id(1)
  two <- c(id(1), id(4), id(9))
  for (by in .on_axes) {
    ## the 3rd to 5th periods: units 1 and 3 in one, 5 in two, 4 in three
    .on_expect_message(.on_run(estimand(f, "att", by, cells = ~ time >= 1993)), 7, 4, by)
    .on_expect_message(.on_run(estimand(f, "att", by, cells = po$time >= 1993)), 7, 4, by)
    ## unit 1 has an outcome in two of its three cells
    .on_expect_message(.on_run(estimand(f, "att", by, cells = ~ id == one | time >= 1999)),
                       2, 1, by)
    .on_expect_message(.on_run(estimand(f, "att", by, cells = ~ id %in% two)), 5, 2, by)
    ## from the 5th period on only unit 4 is still in such a spell
    .on_expect_message(.on_run(estimand(f, "att", by, cells = ~ time >= 1996)), 1, 1, by)
    ## none of the cells left out would be kept
    expect_length(.on_run(estimand(f, "att", by, cells = ~ time > 1996))$msg, 0L)
    expect_length(.on_run(estimand(f, "att", by, cells = ~ event.time >= 2))$msg, 0L)
  }
})

test_that("there is no message where no cells are left out or event times are needed", {
  f <- .on_fits$boot
  quiet <- function(expr, info = NULL) {
    r <- .on_run(tryCatch(expr, error = conditionMessage))
    expect_false(any(grepl("left out|onset", c(r$msg, if (is.character(r$val)) r$val))),
                 info = info)
  }
  for (by in .on_axes) {
    quiet(estimand(f, "att", by, window = c(1, 3)), by)
    quiet(estimand(f, "att", by, onset = "any"), by)
    quiet(estimand(.on_plain$boot, "att", by), by)
    quiet(estimand(.on_plain$boot, "att", by, onset = "any"), by)
  }
  quiet(estimand(f, "att", "event.time"))
  quiet(estimand(f, "att", "overall", direction = "off"))
  quiet(estimand(.on_placebo, "att", "overall", test = "placebo"))
  quiet(estimand(.on_placebo, "att", "event.time", test = "placebo"))
  quiet(estimand(.on_carry, "att", "overall", test = "carryover"))
  quiet(estimand(f, "aptt", "event.time"))
  quiet(estimand(f, "log.att", "event.time"))
  quiet(estimand(f, "att.cumu", "event.time"))
  quiet(estimand(f, "att.cumu", "overall"))
  ## the cells without an event time have no outcome
  d <- .on_d
  d$Y[d$i <= 5 & d$t <= 5 & d$D == 1] <- NA
  g <- .on_fit(d, se = FALSE)
  expect_gt(sum(.on_treated(g) & is.na(g$T.on)), 0L)
  for (by in .on_axes) quiet(estimand(g, "att", by, vartype = "none"), by)
})

## -- 5. a panel without such cells ----------

test_that("the two values agree when every treated cell has an event time", {
  for (nm in names(.on_plain)) {
    f <- .on_plain[[nm]]
    filters <- .on_filters(f)[c("early", "units", "late")]
    for (by in .on_axes) {
      info <- paste(nm, by)
      r <- .on_run(estimand(f, "att", by))
      expect_identical(.on_run(estimand(f, "att", by, onset = "any")), r, info = info)
      for (k in names(filters)) {
        cells <- filters[[k]][[1]]
        expect_identical(.on_run(estimand(f, "att", by, cells = cells, onset = "any")),
                         .on_run(estimand(f, "att", by, cells = cells)),
                         info = paste(info, k))
      }
    }
  }
})

## -- 6. where onset = "any" stops ----------

test_that("onset = \"any\" stops where event times are needed, and says why", {
  f <- .on_fits$boot
  stops <- function(reason, ...) {
    msg <- .on_error(estimand(..., onset = "any"))
    expect_match(msg, reason, fixed = TRUE)
    msg
  }
  names.it <- function(msg) expect_match(msg, "onset = \"any\"", fixed = TRUE)
  names.it(stops("by = \"event.time\"", f))
  names.it(stops("by = \"event.time\"", f, "att"))
  names.it(stops("by = \"event.time\"", f, "att", "event.time"))
  names.it(stops("by = \"event.time\"", .on_plain$boot, "att", "event.time"))
  for (by in .on_axes) names.it(stops("window", f, "att", by, window = c(1, 3)))
  names.it(stops("test = \"placebo\"", .on_placebo, "att", "overall", test = "placebo"))
  names.it(stops("test = \"carryover\"", .on_carry, "att", "overall", test = "carryover"))
  names.it(stops("direction = \"off\"", f, "att", "overall", direction = "off"))
  for (type in c("att.cumu", "aptt", "log.att")) {
    names.it(stops(type, f, type))
    names.it(stops(type, f, type, "event.time"))
    ## also when there are no such cells
    names.it(stops(type, .on_plain$boot, type))
  }
  ## the two tables take neither a test nor direction = "off", whatever `onset` is
  for (by in .on_axes[-1]) {
    stops("test = \"placebo\"", .on_placebo, "att", by, test = "placebo")
    stops("test = \"carryover\"", .on_carry, "att", by, test = "carryover")
    stops("direction = \"off\"", f, "att", by, direction = "off")
  }
})

test_that("another value of onset stops", {
  f <- .on_fits$boot
  for (v in list("all", "none", "", NA, TRUE, 1, c("any", "observed"))) {
    expect_false(is.na(.on_error(estimand(f, "att", "overall", onset = v))),
                 info = deparse(v))
  }
  msg <- .on_error(estimand(f, "att", "overall", onset = "all"))
  expect_match(msg, "observed")
  expect_match(msg, "any")
})

## -- 7. calls by position ----------

test_that("calls that give the arguments by position keep working", {
  old <- c("fit", "type", "by", "test", "cells", "weights", "window", "direction",
           "vartype", "conf.level", "ci.method")
  expect_identical(utils::head(names(formals(estimand)), 11), old)
  f <- .on_fits$boot
  expect_identical(
    .on_run(estimand(f, "att", "cohort", "none", ~ time > 1996, NULL, NULL, "on",
                     "bootstrap", 0.9, "percentile"))$val,
    .on_run(estimand(f, type = "att", by = "cohort", cells = ~ time > 1996,
                     conf.level = 0.9, ci.method = "percentile"))$val)
  expect_identical(
    .on_run(estimand(f, "att", "overall", "none", NULL, NULL, c(1, 3), "on", "none"))$val,
    .on_run(estimand(f, type = "att", by = "overall", window = c(1, 3),
                     vartype = "none"))$val)
})

test_that("onset is the last argument", {
  expect_identical(names(formals(estimand))[-(1:11)], "onset")
  f <- .on_fits$boot
  expect_identical(
    .on_att(f, "overall", "none", NULL, NULL, NULL, "on", "bootstrap", 0.95, NULL, "any"),
    .on_att(f, "overall", onset = "any"))
})
