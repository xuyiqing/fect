## ---------------------------------------------------------------
## Tests for estimand(type = "att") by calendar time and by cohort.
##
## The rows of the two tables split the treated cells that
## by = "overall" averages. The tests compare them with
##   - fit$est.eff.calendar and fit$est.group.att, where these average
##     the same cells with the same weights;
##   - by = "overall", which the rows add up to;
##   - a calculation from the stored arrays (eff, eff.boot,
##     colnames.boot, D.dat, T.on, W.agg) that calls no fect function.
## The calculation from the arrays is itself checked against slots of
## the fit and by = "overall", so a difference points at the tables.
##
## Two more tests compare the group and moderator routes with each
## other under the assumptions that make them equal.
## ---------------------------------------------------------------

.ax_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

.ax_axes <- c("calendar.time", "cohort")

## The error message of `expr`, or NA when it does not stop.
.ax_msg <- function(expr) {
  tryCatch({
    .ax_quiet(expr)
    NA_character_
  }, error = function(e) conditionMessage(e))
}

.ax_att <- function(fit, by, ...) {
  .ax_quiet(fect::estimand(fit, "att", by, ...))
}


## -- Panels ---------------------------------------------------------

## Calendar labels that are not consecutive.
.ax_years <- c(1990, 1992, 1993, 1997, 1998, 2000, 2003, 2004, 2008, 2009,
               2011, 2015)

## 40 units, 12 periods. Units start treatment in the 5th period (8 units),
## the 7th (8), the 9th (one unit) or the 10th (8); 14 units are never
## treated and one is treated in every period, so fect() drops it and column
## positions differ from the order of the ids. Effects differ by cohort,
## period and unit.
.ax_panel <- function(sizes = c("5" = 8, "7" = 8, "9" = 1, "10" = 8),
                      N = 40, TT = 12, labels = .ax_years, always = TRUE,
                      seed = 1) {
  set.seed(seed)
  start <- c(rep(as.integer(names(sizes)), sizes), rep(NA, N - sum(sizes)))
  start <- start[sample(N)]
  d <- expand.grid(t = seq_len(TT), u = seq_len(N))
  s <- start[d$u]
  d$D <- as.integer(!is.na(s) & d$t >= s)
  since <- ifelse(is.na(s), 0, d$t - s)
  effect <- 1 + 0.2 * since + 0.1 * ifelse(is.na(s), 0, s) +
    stats::rnorm(N, sd = 0.3)[d$u]
  d$Y <- stats::rnorm(N)[d$u] + stats::rnorm(TT)[d$t] + d$D * effect +
    stats::rnorm(nrow(d), sd = 0.5)
  d$w <- stats::runif(nrow(d), 1, 3)
  if (always) {
    d$D[d$u == which(is.na(start))[5]] <- 1L
  }
  d$id <- 100 + 3 * d$u
  d$time <- labels[d$t]
  d$cl <- findInterval(d$u, cumsum(c(1, 1, 2, 3, 4, 5, 1, 2, 3, 4, 5, 1, 2, 3)))
  .ax_label_cohorts(d)
}

## Adds `coh`: the first treated period as text, with a label of their own for
## units that are never treated (a missing group value would drop their rows).
.ax_label_cohorts <- function(d) {
  first <- tapply(ifelse(d$D == 1, d$t, NA), d$u, function(v) {
    if (all(is.na(v))) NA else min(v, na.rm = TRUE)
  })
  lab <- as.character(d$time)[match(first[as.character(d$u)], d$t)]
  d$coh <- ifelse(is.na(lab), "never", lab)
  d
}

## Treatment ends for four units of the first cohort. One unit is treated in
## the first three periods only; another in the first three and again from the
## 9th. Neither has an event time in the first three periods.
.ax_panel_reversal <- function() {
  d <- .ax_panel()
  early <- unique(d$u[d$coh == "1998"])[1:4]
  d$D[d$u %in% early & d$t >= 9] <- 0L
  never <- unique(d$u[d$coh == "never"])
  d$D[d$u == never[1] & d$t <= 3] <- 1L
  d$D[d$u == never[2] & (d$t <= 3 | d$t >= 9)] <- 1L
  attr(d, "again") <- 100 + 3 * never[2]
  .ax_label_cohorts(d)
}

## 60 rows missing at random, and the first treated row of one unit, which
## moves the unit to the cohort of its next period.
.ax_panel_unbalanced <- function() {
  d <- .ax_panel()
  mover <- unique(d$u[d$coh == "2003"])[1]
  set.seed(3)
  out <- sample(which(d$u != mover), 60)
  d <- d[-c(out, which(d$u == mover & d$t == 7)), ]
  .ax_label_cohorts(d)
}

## Outcomes missing for some cells, for every treated cell of the 11th period
## and for every treated cell of the one-unit cohort.
.ax_panel_missing <- function() {
  d <- .ax_panel()
  set.seed(4)
  d$Y[sample(which(d$D == 0), 15)] <- NA
  d$Y[sample(which(d$D == 1 & d$t < 9), 8)] <- NA
  d$Y[d$D == 1 & (d$t == 11 | d$coh == "2008")] <- NA
  d
}


## -- Fits, each made once -------------------------------------------

.ax_fit <- local({
  cache <- list()
  run <- function(d, ..., nboots = 30, keep.sims = TRUE, se = TRUE) {
    .ax_quiet(fect::fect(
      Y ~ D, data = d, index = c("id", "time"), method = "fe",
      force = "two-way", se = se, nboots = nboots, keep.sims = keep.sims,
      CV = FALSE, parallel = FALSE, seed = 1, ...))
  }
  months <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep",
              "Oct", "Nov", "Dec")
  make <- function(name) {
    switch(name,
      boot = run(.ax_panel(), group = "coh"),
      para = run(.ax_panel(), group = "coh", vartype = "parametric",
                 time.component.from = "nevertreated"),
      jack = run(.ax_panel(), group = "coh", vartype = "jackknife"),
      unbalanced = run(.ax_panel_unbalanced(), group = "coh"),
      missing = run(.ax_panel_missing(), group = "coh"),
      W = run(.ax_panel(), W = "w"),
      W.agg = run(.ax_panel(), W.agg = "w"),
      W.est = run(.ax_panel(), W.est = "w"),
      W.jack = run(.ax_panel(), W = "w", vartype = "jackknife"),
      W.para = run(.ax_panel(), W = "w", vartype = "parametric",
                   time.component.from = "nevertreated"),
      reversal = run(.ax_panel_reversal()),
      reversal.jack = run(.ax_panel_reversal(), vartype = "jackknife"),
      cluster = run(.ax_panel(), cl = "cl"),
      months = {
        d <- .ax_panel(labels = months)
        d$time <- factor(d$time, levels = months)
        run(d, group = "coh")
      },
      text = {
        d <- .ax_panel(labels = 1:12)
        d$time <- as.character(d$time)
        run(d, se = FALSE)
      },
      date = {
        d <- .ax_panel(labels = as.Date("2020-01-31") + 45 * (1:12))
        run(d, se = FALSE)
      },
      one.cohort = run(.ax_panel(sizes = c("7" = 12))),
      one.cohort.jack = run(.ax_panel(sizes = c("7" = 12)),
                            vartype = "jackknife"),
      ## outcomes and imputed outcomes above zero, as log.att needs
      positive = {
        d <- .ax_panel()
        d$Y <- d$Y + 20
        run(d, nboots = 20)
      },
      nosims = run(.ax_panel(), nboots = 20, keep.sims = FALSE),
      placebo = run(.ax_panel(), nboots = 20, placeboTest = TRUE,
                    placebo.period = c(-1, 0)),
      carryover = run(.ax_panel_reversal(), nboots = 20, carryoverTest = TRUE,
                      carryover.period = c(1, 2)),
      balance = run(.ax_panel(), nboots = 20, balance.period = c(-2, 1)),
      conformal = run(.ax_panel(sizes = c("5" = 4, "7" = 4), N = 16, TT = 8,
                                always = FALSE), vartype = "conformal")
    )
  }
  function(name) {
    if (is.null(cache[[name]])) cache[[name]] <<- make(name)
    cache[[name]]
  }
})

## Fits with stored draws for which by = "overall" works.
.ax_all <- c("boot", "para", "jack", "unbalanced", "missing", "W", "W.agg",
             "W.est", "W.jack", "W.para", "reversal", "reversal.jack",
             "cluster", "months", "placebo")


## -- The same numbers from the stored arrays ------------------------

## The treated cells with an event time.
.ax_mask <- function(fit) {
  !is.na(fit$D.dat) & fit$D.dat == 1 & !is.na(fit$T.on)
}

## Row of each cell: its period, or the first treated period of its unit,
## as a position in the panel.
.ax_key <- function(fit, by) {
  D1 <- !is.na(fit$D.dat) & fit$D.dat == 1
  if (by == "overall") return(array(1L, dim(D1)))
  if (by == "calendar.time") return(row(D1))
  first <- apply(D1, 2, function(v) if (any(v)) which(v)[1] else NA_integer_)
  matrix(first, nrow(D1), ncol(D1), byrow = TRUE)
}

## The whole table: estimate, counts and weight of each row, its value in
## each draw, and the standard error and intervals these give. `keep` is a
## logical matrix of the cells a filter keeps.
.ax_raw <- function(fit, by, keep = NULL, level = 0.95) {
  mask <- .ax_mask(fit)
  if (!is.null(keep)) mask <- mask & keep
  key <- .ax_key(fit, by)
  W <- fit[["W.agg", exact = TRUE]]
  if (is.null(W)) W <- array(1, dim(mask))
  pos <- sort(unique(key[mask]))
  means <- function(e, k, w) {
    vapply(pos, function(p) {
      s <- k == p & !is.na(e) & !is.na(w)
      if (any(s)) sum(e[s] * w[s]) / sum(w[s]) else NA_real_
    }, numeric(1))
  }
  out <- data.frame(
    pos = pos,
    estimate = means(fit$eff[mask], key[mask], W[mask]),
    ## the cells with an outcome
    n_cells = vapply(pos, function(p) {
      sum(mask & key == p & fit$I.dat == 1)
    }, integer(1)),
    n_est = vapply(pos, function(p) {
      sum(mask & key == p & !is.na(fit$eff))
    }, integer(1)),
    weight = vapply(pos, function(p) {
      sum(W[mask & key == p & !is.na(fit$eff)])
    }, numeric(1))
  )
  if (is.null(fit$eff.boot)) return(out)
  B <- dim(fit$eff.boot)[3]
  draws <- matrix(NA_real_, length(pos), B)
  for (b in seq_len(B)) {
    ## column k of draw b holds unit colnames.boot[[b]][k]
    units <- as.integer(fit$colnames.boot[[b]])
    e <- matrix(fit$eff.boot[, seq_along(units), b], nrow = nrow(mask))
    m <- mask[, units, drop = FALSE]
    draws[, b] <- means(e[m], key[, units, drop = FALSE][m],
                        W[, units, drop = FALSE][m])
  }
  out$n_draws <- rowSums(is.finite(draws))
  jack <- identical(fit$vartype, "jackknife")
  tails <- c((1 - level) / 2, (1 + level) / 2)
  out$se <- out$pct.lo <- out$pct.hi <- NA_real_
  for (i in seq_along(pos)) {
    v <- draws[i, is.finite(draws[i, ])]
    if (length(v) < 2) next
    if (jack) {
      pseudo <- B * out$estimate[i] - (B - 1) * v
      out$se[i] <- sqrt(stats::var(pseudo) / length(v))
    } else {
      out$se[i] <- stats::sd(v)
      ## parametric draws are generated under no effect: move them to the
      ## estimate before reading their quantiles
      if (identical(fit$vartype, "parametric")) {
        v <- v - mean(v) + out$estimate[i]
      }
      q <- stats::quantile(v, tails, names = FALSE)
      out$pct.lo[i] <- q[1]
      out$pct.hi[i] <- q[2]
    }
  }
  out$norm.lo <- out$estimate + stats::qnorm(tails[1]) * out$se
  out$norm.hi <- out$estimate + stats::qnorm(tails[2]) * out$se
  none <- out$n_draws < B / 2
  out[none, c("norm.lo", "norm.hi", "pct.lo", "pct.hi")] <- NA_real_
  out
}

## Equal within `tol`, with missing values in the same places.
.ax_expect_close <- function(x, y, tol = 1e-10, info = NULL) {
  x <- unname(as.numeric(x))
  y <- unname(as.numeric(y))
  testthat::expect_identical(is.na(x), is.na(y), info = info)
  ok <- !is.na(x) & !is.na(y)
  testthat::expect_true(length(x) == length(y) && all(abs(x[ok] - y[ok]) < tol),
                        info = info)
}

## A table against the stored arrays, column by column.
.ax_expect_raw <- function(tab, fit, by, raw, interval = "norm", info = by) {
  testthat::expect_identical(tab[[by]], fit$rawtime[raw$pos], info = info)
  .ax_expect_close(tab$estimate, raw$estimate, info = info)
  testthat::expect_identical(tab$n_cells, raw$n_cells, info = info)
  testthat::expect_identical(tab$n_est, raw$n_est, info = info)
  .ax_expect_close(tab$weight, raw$weight, info = info)
  if (is.null(interval)) return(invisible(NULL))
  testthat::expect_equal(tab$n_draws, raw$n_draws, info = info)
  .ax_expect_close(tab$se, raw$se, info = info)
  .ax_expect_close(tab$ci.lo, raw[[paste0(interval, ".lo")]], info = info)
  .ax_expect_close(tab$ci.hi, raw[[paste0(interval, ".hi")]], info = info)
}

## Rows weighted by `weight`, for the rows that have an estimate.
.ax_recombine <- function(tab) {
  s <- tab$weight > 0
  sum(tab$weight[s] * tab$estimate[s]) / sum(tab$weight[s])
}

## Keep some draws in every slot that has one entry per draw, as fect() does
## when it removes failed draws.
.ax_keep_draws <- function(fit, keep) {
  for (s in c("eff.boot", "D.boot", "I.boot")) {
    fit[[s]] <- fit[[s]][, , keep, drop = FALSE]
  }
  for (s in c("att.avg.boot", "att.avg.unit.boot", "att.boot",
              "att.count.boot")) {
    fit[[s]] <- fit[[s]][, keep, drop = FALSE]
  }
  fit$colnames.boot <- fit$colnames.boot[keep]
  fit
}


## -- The reference values agree with each other ---------------------

test_that("the calculation from the stored arrays reproduces the fit's own tables", {
  skip_on_cran()
  for (nm in c("boot", "para", "jack", "unbalanced", "missing")) {
    fit <- .ax_fit(nm)
    raw <- .ax_raw(fit, "calendar.time")
    ref <- fit$est.eff.calendar[raw$pos, ]
    .ax_expect_close(raw$estimate, ref[, "ATT-calendar"], info = nm)
    .ax_expect_close(raw$se, ref[, "S.E."], info = nm)
    expect_equal(raw$n_est, unname(ref[, "count"]), info = nm)
    raw <- .ax_raw(fit, "cohort")
    ref <- fit$est.group.att[as.character(fit$rawtime[raw$pos]), ]
    .ax_expect_close(raw$estimate, ref[, "ATT"], info = nm)
    .ax_expect_close(raw$se, ref[, "S.E."], info = nm)
  }
})

test_that("the calculation from the stored arrays reproduces by = \"overall\"", {
  skip_on_cran()
  for (nm in .ax_all) {
    fit <- .ax_fit(nm)
    raw <- .ax_raw(fit, "overall")
    all <- .ax_att(fit, "overall")
    .ax_expect_close(all$estimate, raw$estimate, info = nm)
    expect_identical(all$n_cells, raw$n_cells, info = nm)
    ## A jackknife fit takes this standard error from att.avg.boot, which
    ## also averages treated cells without an event time; the reversal panel
    ## has such cells.
    if (nm != "reversal.jack") {
      .ax_expect_close(all$se, raw$se, info = nm)
      .ax_expect_close(all$ci.lo, raw$norm.lo, info = nm)
      .ax_expect_close(all$ci.hi, raw$norm.hi, info = nm)
    }
  }
})


## -- Against the fit's calendar and group tables --------------------

test_that("by = \"calendar.time\" equals fit$est.eff.calendar on unweighted fits", {
  skip_on_cran()
  for (nm in c("boot", "para", "jack", "unbalanced", "missing")) {
    fit <- .ax_fit(nm)
    tab <- .ax_att(fit, "calendar.time")
    ref <- fit$est.eff.calendar
    row <- match(as.character(tab$calendar.time), rownames(ref))
    expect_false(anyNA(row), info = nm)
    .ax_expect_close(tab$estimate, ref[row, "ATT-calendar"], info = nm)
    .ax_expect_close(tab$se, ref[row, "S.E."], info = nm)
    expect_equal(tab$n_est, unname(ref[row, "count"]), info = nm)
    ## periods without a row have no treated cell
    expect_true(all(ref[-row, "count"] == 0), info = nm)
  }
})

test_that("by = \"cohort\" equals fit$est.group.att of the first treated period", {
  skip_on_cran()
  for (nm in c("boot", "para", "jack", "unbalanced", "missing")) {
    fit <- .ax_fit(nm)
    tab <- .ax_att(fit, "cohort")
    ref <- fit$est.group.att
    row <- match(as.character(tab$cohort), rownames(ref))
    expect_false(anyNA(row), info = nm)
    .ax_expect_close(tab$estimate, ref[row, "ATT"], info = nm)
    .ax_expect_close(tab$se, ref[row, "S.E."], info = nm)
    ## only the never-treated units have no row
    expect_identical(rownames(ref)[-row], "never", info = nm)
  }
})


## -- The rows add up to by = "overall" ------------------------------

test_that("the weighted average of the rows is the overall ATT, for every kind of fit", {
  skip_on_cran()
  for (nm in .ax_all) {
    fit <- .ax_fit(nm)
    all <- .ax_att(fit, "overall")
    for (by in .ax_axes) {
      tab <- .ax_att(fit, by)
      .ax_expect_close(.ax_recombine(tab), all$estimate, info = paste(nm, by))
      expect_identical(sum(tab$n_cells), all$n_cells, info = paste(nm, by))
    }
  }
})

test_that("the rows add up to the overall ATT under `cells` and `window`", {
  skip_on_cran()
  for (nm in c("boot", "jack", "W", "reversal", "missing")) {
    fit <- .ax_fit(nm)
    odd <- fect::imputed_outcomes(fit)$id %% 2 == 1
    for (by in .ax_axes) {
      calls <- list(
        list(window = c(2, 4)),
        list(cells = ~ event.time >= 3 & time <= 2011),
        list(cells = odd)
      )
      for (a in calls) {
        tab <- do.call(.ax_att, c(list(fit, by), a))
        all <- do.call(.ax_att, c(list(fit, "overall"), a))
        .ax_expect_close(.ax_recombine(tab), all$estimate, info = paste(nm, by))
        expect_identical(sum(tab$n_cells), all$n_cells, info = paste(nm, by))
      }
    }
  }
})

test_that("with one cohort, the row is the overall ATT", {
  skip_on_cran()
  shared <- c("estimate", "se", "ci.lo", "ci.hi", "n_cells", "vartype")
  for (nm in c("one.cohort", "one.cohort.jack")) {
    fit <- .ax_fit(nm)
    tab <- .ax_att(fit, "cohort")
    expect_identical(tab$cohort, 2003)
    expect_equal(tab[shared], .ax_att(fit, "overall")[shared],
                 tolerance = 1e-10, info = nm)
  }
})


## -- Each row is by = "overall" applied to the row's cells ----------

test_that("each row equals by = \"overall\" with `cells` set to the row, for every ci.method", {
  skip_on_cran()
  shared <- c("estimate", "se", "ci.lo", "ci.hi", "n_cells", "vartype")
  methods <- list(boot = c("normal", "percentile", "basic", "bc", "bca"),
                  para = c("normal", "percentile", "basic", "bc", "bca"),
                  W = c("normal", "percentile", "bca"),
                  jack = "normal")
  for (nm in names(methods)) {
    fit <- .ax_fit(nm)
    half <- dim(fit$eff.boot)[3] / 2
    for (by in .ax_axes) {
      for (ci in methods[[nm]]) {
        level <- if (ci == "normal") 0.90 else 0.95
        tab <- .ax_att(fit, by, ci.method = ci, conf.level = level)
        for (i in which(tab$n_draws >= half)) {
          lab <- tab[[by]][i]
          one <- if (by == "cohort") {
            .ax_att(fit, "overall", cells = ~ cohort == lab, ci.method = ci,
                    conf.level = level)
          } else {
            .ax_att(fit, "overall", cells = ~ time == lab, ci.method = ci,
                    conf.level = level)
          }
          expect_equal(as.list(tab[i, shared]), as.list(one[shared]),
                       tolerance = 1e-10, info = paste(nm, by, ci, lab))
        }
      }
    }
  }
})


## -- Against the stored arrays --------------------------------------

test_that("bootstrap and parametric rows match the stored draws", {
  skip_on_cran()
  for (nm in c("boot", "para", "unbalanced", "missing", "W", "W.agg", "W.est",
               "W.para", "reversal", "cluster")) {
    fit <- .ax_fit(nm)
    for (by in .ax_axes) {
      raw <- .ax_raw(fit, by)
      .ax_expect_raw(.ax_att(fit, by), fit, by, raw, info = paste(nm, by))
      .ax_expect_raw(.ax_att(fit, by, ci.method = "percentile"), fit, by, raw,
                     interval = "pct", info = paste(nm, by, "percentile"))
    }
  }
})

test_that("jackknife rows match the stored draws and the Tukey standard error", {
  skip_on_cran()
  for (nm in c("jack", "W.jack", "reversal.jack")) {
    fit <- .ax_fit(nm)
    expect_identical(dim(fit$eff.boot)[3], ncol(fit$D.dat))
    for (by in .ax_axes) {
      .ax_expect_raw(.ax_att(fit, by), fit, by, .ax_raw(fit, by),
                     info = paste(nm, by))
    }
  }
  ## the one-unit cohort is missing from the draw that leaves its unit out
  fit <- .ax_fit("jack")
  N <- ncol(fit$D.dat)
  tab <- .ax_att(fit, "cohort")
  expect_equal(tab$n_draws, ifelse(tab$cohort == 2008, N - 1, N))
})

test_that("the draws are read through their own units, whatever the column order", {
  skip_on_cran()
  for (nm in c("boot", "para", "W")) {
    fit <- .ax_fit(nm)
    mixed <- fit
    set.seed(7)
    for (b in seq_along(fit$colnames.boot)) {
      o <- sample(length(fit$colnames.boot[[b]]))
      mixed$colnames.boot[[b]] <- fit$colnames.boot[[b]][o]
      for (s in c("eff.boot", "D.boot", "I.boot")) {
        mixed[[s]][, , b] <- fit[[s]][, o, b]
      }
    }
    for (by in .ax_axes) {
      expect_equal(.ax_att(mixed, by), .ax_att(fit, by), tolerance = 1e-10,
                   info = paste(nm, by))
    }
  }
})

test_that("weights enter the estimate, `weight` and the draws; W.est alone does not", {
  skip_on_cran()
  for (by in .ax_axes) {
    for (nm in c("W", "W.agg")) {
      fit <- .ax_fit(nm)
      tab <- .ax_att(fit, by)
      ## the weights are drawn from 1 to 3
      expect_true(all(tab$weight > tab$n_est), info = paste(nm, by))
    }
    ## same first stage as the unweighted fit, other averages
    expect_gt(max(abs(.ax_att(.ax_fit("W.agg"), by)$estimate -
                        .ax_att(.ax_fit("boot"), by)$estimate)), 1e-4)
    for (nm in c("W.est", "boot", "para", "jack")) {
      tab <- .ax_att(.ax_fit(nm), by)
      expect_equal(tab$weight, as.numeric(tab$n_est), tolerance = 1e-12,
                   info = paste(nm, by))
    }
  }
})


## -- Cohorts that are missing from many draws -----------------------

test_that("a cohort in fewer than half of the draws keeps its standard error and has no interval", {
  skip_on_cran()
  fit <- .ax_fit("boot")
  ## the one unit first treated in 2008, and the draws that contain it
  unit <- which(.ax_key(fit, "cohort")[1, ] == match(2008, fit$rawtime))
  expect_length(unit, 1)
  drawn <- vapply(fit$colnames.boot, function(u) unit %in% u, logical(1))
  expect_true(sum(drawn) >= 9 && sum(!drawn) >= 9)
  full <- .ax_att(fit, "cohort")
  expect_equal(full$n_draws[full$cohort == 2008], sum(drawn))

  ## 8 of 17 draws: no interval
  few <- .ax_keep_draws(fit, sort(c(which(drawn)[1:8], which(!drawn)[1:9])))
  for (ci in c("normal", "percentile")) {
    tab <- .ax_att(few, "cohort", ci.method = ci)
    small <- tab$cohort == 2008
    expect_equal(tab$n_draws[small], 8)
    expect_true(is.finite(tab$estimate[small]))
    expect_true(is.finite(tab$se[small]) && tab$se[small] > 0)
    expect_true(is.na(tab$ci.lo[small]) && is.na(tab$ci.hi[small]))
    expect_true(all(is.finite(tab$ci.lo[!small]) & is.finite(tab$ci.hi[!small])))
    .ax_expect_raw(tab, few, "cohort", .ax_raw(few, "cohort"),
                   interval = if (ci == "normal") "norm" else "pct")
  }

  ## 9 of 18 draws: half is enough
  even <- .ax_keep_draws(fit, sort(c(which(drawn)[1:9], which(!drawn)[1:9])))
  tab <- .ax_att(even, "cohort")
  small <- tab$cohort == 2008
  expect_equal(tab$n_draws[small], 9)
  expect_true(is.finite(tab$ci.lo[small]) && is.finite(tab$ci.hi[small]))
  .ax_expect_raw(tab, even, "cohort", .ax_raw(even, "cohort"))
})


## -- Shape of the tables --------------------------------------------

test_that("the tables have the documented columns, in order, with their types", {
  skip_on_cran()
  used <- c(boot = "bootstrap", para = "parametric", jack = "jackknife")
  for (nm in names(used)) {
    fit <- .ax_fit(nm)
    for (by in .ax_axes) {
      expect_no_warning(tab <- suppressMessages(fect::estimand(fit, "att", by)))
      expect_s3_class(tab, "data.frame")
      expect_named(tab, c(by, "estimate", "se", "ci.lo", "ci.hi", "n_cells",
                          "vartype", "n_est", "weight", "n_draws"))
      expect_identical(class(tab[[by]]), class(fit$rawtime))
      for (v in c("estimate", "se", "ci.lo", "ci.hi", "weight")) {
        expect_type(tab[[v]], "double")
      }
      for (v in c("n_cells", "n_est", "n_draws")) {
        expect_type(tab[[v]], "integer")
      }
      expect_identical(tab$vartype, rep(used[[nm]], nrow(tab)))
    }
  }
})

test_that("vartype = \"none\" gives the estimates alone, with or without stored draws", {
  skip_on_cran()
  for (nm in c("boot", "jack", "nosims")) {
    fit <- .ax_fit(nm)
    for (by in .ax_axes) {
      tab <- .ax_att(fit, by, vartype = "none")
      .ax_expect_raw(tab, fit, by, .ax_raw(fit, by), interval = NULL,
                     info = paste(nm, by))
      expect_true(all(is.na(c(tab$se, tab$ci.lo, tab$ci.hi))))
      expect_identical(tab$n_draws, rep(NA_integer_, nrow(tab)))
      expect_identical(tab$vartype, rep("none", nrow(tab)))
      expect_named(tab, c(by, "estimate", "se", "ci.lo", "ci.hi", "n_cells",
                          "vartype", "n_est", "weight", "n_draws"))
    }
  }
})

test_that("rows carry the panel's time labels in panel order", {
  skip_on_cran()
  ## years with gaps, month names from a factor (whose alphabetical order is
  ## another one), numbers stored as text ("10" sorts before "5"), dates
  start <- c(5, 7, 9, 10)
  for (nm in c("boot", "months", "text", "date")) {
    fit <- .ax_fit(nm)
    expect_identical(.ax_att(fit, "calendar.time", vartype = "none")$calendar.time,
                     fit$rawtime[5:12], info = nm)
    expect_identical(.ax_att(fit, "cohort", vartype = "none")$cohort,
                     fit$rawtime[start], info = nm)
  }
  expect_identical(.ax_att(.ax_fit("months"), "cohort")$cohort,
                   c("May", "Jul", "Sep", "Oct"))
  expect_identical(.ax_att(.ax_fit("boot"), "cohort")$cohort,
                   c(1998, 2003, 2008, 2009))
  ## the labels do not change the numbers
  same <- c("estimate", "se", "ci.lo", "ci.hi", "n_cells", "n_est", "n_draws")
  for (by in .ax_axes) {
    expect_equal(.ax_att(.ax_fit("months"), by)[same],
                 .ax_att(.ax_fit("boot"), by)[same], tolerance = 1e-10)
  }
})


## -- Which cells, which cohort --------------------------------------

test_that("the cohort is the first treated period, also when a filter leaves it out", {
  skip_on_cran()
  for (nm in c("boot", "jack", "W")) {
    fit <- .ax_fit(nm)
    time <- matrix(fit$rawtime, nrow(fit$D.dat), ncol(fit$D.dat))
    ## no cell at event time 1, the first treated period, is left
    for (by in .ax_axes) {
      tab <- .ax_att(fit, by, window = c(3, 6))
      keep <- !is.na(fit$T.on) & fit$T.on >= 3 & fit$T.on <= 6
      .ax_expect_raw(tab, fit, by, .ax_raw(fit, by, keep), info = paste(nm, by))
    }
    expect_identical(.ax_att(fit, "cohort", window = c(3, 6))$cohort,
                     c(1998, 2003, 2008, 2009))
    ## calendar filter: the cohorts of 1998 and 2003 keep their names
    tab <- .ax_att(fit, "cohort", cells = ~ time >= 2004 & time < 2009)
    expect_identical(tab$cohort, c(1998, 2003, 2008))
    .ax_expect_raw(tab, fit, "cohort",
                   .ax_raw(fit, "cohort", time >= 2004 & time < 2009), info = nm)
  }
})

test_that("never-treated units are not a row", {
  skip_on_cran()
  for (nm in .ax_all) {
    fit <- .ax_fit(nm)
    tab <- .ax_att(fit, "cohort", vartype = "none")
    first <- .ax_key(fit, "cohort")[1, ]
    expect_true(anyNA(first), info = nm)
    expect_false(anyNA(tab$cohort), info = nm)
    expect_true(all(tab$cohort %in% fit$rawtime[first[!is.na(first)]]), info = nm)
  }
})

test_that("units treated from the first period count only where they have an event time", {
  skip_on_cran()
  again <- attr(.ax_panel_reversal(), "again")
  for (nm in c("reversal", "reversal.jack")) {
    fit <- .ax_fit(nm)
    ## two units are treated in the first three periods
    expect_equal(rowSums(fit$D.dat == 1)[1:3], rep(2, 3), ignore_attr = TRUE)
    cal <- .ax_att(fit, "calendar.time")
    expect_false(any(fit$rawtime[1:3] %in% cal$calendar.time))
    ## their cohort is the first period; one of them is treated again, in the
    ## last four periods
    coh <- .ax_att(fit, "cohort")
    expect_identical(coh$cohort[1], fit$rawtime[1])
    expect_identical(coh$n_cells[1], 4L)
    expect_identical(coh$n_est[1], 4L)
    ## without that unit no cell of this cohort is left, so it has no row
    rest <- .ax_att(fit, "cohort", cells = ~ id != again)
    expect_false(fit$rawtime[1] %in% rest$cohort)
    expect_identical(rest$cohort, coh$cohort[-1])
  }
})

test_that("a unit whose first treated row is missing belongs to its next period", {
  skip_on_cran()
  fit <- .ax_fit("unbalanced")
  tab <- .ax_att(fit, "cohort")
  ## no unit starts in 2004 in the complete panel
  expect_true(2004 %in% tab$cohort)
  expect_false(2004 %in% .ax_att(.ax_fit("boot"), "cohort")$cohort)
})

test_that("a row whose cells have no outcome is kept and empty", {
  skip_on_cran()
  fit <- .ax_fit("missing")
  rows <- list(calendar.time = 2011, cohort = 2008)
  for (by in .ax_axes) {
    tab <- .ax_att(fit, by)
    empty <- tab[tab[[by]] == rows[[by]], ]
    expect_identical(nrow(empty), 1L, info = by)
    expect_identical(empty$n_cells, 0L, info = by)
    expect_identical(empty$n_est, 0L, info = by)
    expect_equal(empty$weight, 0, info = by)
    expect_identical(empty$n_draws, 0L, info = by)
    ## NA, not NaN
    expect_identical(empty$estimate, NA_real_, info = by)
    expect_true(all(is.na(c(empty$se, empty$ci.lo, empty$ci.hi))), info = by)
    ## other rows lose cells, not their estimate
    rest <- tab[tab[[by]] != rows[[by]], ]
    expect_true(all(is.finite(rest$estimate)), info = by)
    expect_identical(rest$n_est, rest$n_cells, info = by)
    treated <- table(fit$rawtime[.ax_key(fit, by)[.ax_mask(fit)]])
    treated <- as.integer(treated[as.character(rest[[by]])])
    expect_true(all(rest$n_cells <= treated), info = by)
    expect_true(any(rest$n_cells < treated), info = by)
  }
})


## -- Calls that stop ------------------------------------------------

test_that("unsupported combinations stop and name `by` and the cause", {
  skip_on_cran()
  for (by in .ax_axes) {
    says <- paste0("by = \"", by, "\"")
    ## `stop_for(message, words)`: the message names `by` and each word
    stop_for <- function(m, words) {
      expect_false(is.na(m), info = paste(by, words[1]))
      for (w in c(says, words)) {
        expect_true(grepl(w, m, fixed = TRUE), info = paste(by, w, "|", m))
      }
    }
    ## with and without treatment exit in the panel
    stop_for(.ax_msg(fect::estimand(.ax_fit("reversal"), "att", by,
                                    direction = "off")), "direction")
    stop_for(.ax_msg(fect::estimand(.ax_fit("boot"), "att", by,
                                    direction = "off")), "direction")
    ## placebo and carryover cells, also on fits made for them
    stop_for(.ax_msg(fect::estimand(.ax_fit("placebo"), "att", by,
                                    test = "placebo")), "placebo")
    stop_for(.ax_msg(fect::estimand(.ax_fit("carryover"), "att", by,
                                    test = "carryover")), "carryover")
    ## a balanced sample
    stop_for(.ax_msg(fect::estimand(.ax_fit("balance"), "att", by)),
             "balance.period")
    stop_for(.ax_msg(fect::estimand(.ax_fit("balance"), "att", by,
                                    vartype = "none")), "balance.period")
    ## a conformal fit, whatever `vartype` says
    for (v in c("bootstrap", "jackknife", "parametric", "none")) {
      stop_for(.ax_msg(fect::estimand(.ax_fit("conformal"), "att", by,
                                      vartype = v)), "conformal")
    }
  }
})

test_that("without stored draws the standard error stops and asks for keep.sims", {
  skip_on_cran()
  for (by in .ax_axes) {
    m <- .ax_msg(fect::estimand(.ax_fit("nosims"), "att", by))
    expect_match(m, "keep.sims = TRUE", fixed = TRUE)
    expect_match(m, paste0("\"", by, "\""), fixed = TRUE)
    m <- .ax_msg(fect::estimand(.ax_fit("text"), "att", by))
    expect_match(m, "keep.sims = TRUE", fixed = TRUE)
  }
})

test_that("jackknife fits take only the normal interval", {
  skip_on_cran()
  for (by in .ax_axes) {
    for (ci in c("basic", "percentile", "bc", "bca")) {
      m <- .ax_msg(fect::estimand(.ax_fit("jack"), "att", by, ci.method = ci))
      expect_match(m, "jackknife")
      expect_match(m, "normal")
    }
  }
})

test_that("a jackknife fit with a draw removed needs the units of the draws that are left", {
  skip_on_cran()
  fit <- .ax_fit("jack")
  short <- .ax_keep_draws(fit, -20)
  N <- ncol(fit$D.dat)
  expect_identical(dim(short$eff.boot)[3], N - 1L)
  ## colnames.boot has one entry per draw that is left: the estimate is that of
  ## the full fit, and the standard error is the jackknife one over the N - 1
  ## draws that are left (.ax_raw() reads each through its own units)
  expect_identical(lapply(short$colnames.boot, as.integer),
                   lapply(seq_len(N)[-20], function(j) seq_len(N)[-j]))
  ## taking the first N - 1 draws for the fits without units 1 to N - 1
  shifted <- short
  shifted$colnames.boot <- fit$colnames.boot[-N]
  for (by in c("overall", .ax_axes)) {
    full <- .ax_att(fit, by)
    tab <- .ax_att(short, by)
    raw <- .ax_raw(short, by)
    expect_identical(tab[[by]], full[[by]], info = by)
    .ax_expect_close(tab$estimate, full$estimate, info = by)
    .ax_expect_close(tab$se, raw$se, info = by)
    .ax_expect_close(tab$ci.lo, raw$norm.lo, info = by)
    .ax_expect_close(tab$ci.hi, raw$norm.hi, info = by)
    expect_true(all(is.finite(raw$se)), info = by)
    expect_gt(max(abs(.ax_raw(shifted, by)$se - raw$se)), 1e-3)
    tab <- .ax_att(short, by, vartype = "none")
    .ax_expect_close(tab$estimate, full$estimate, info = by)
    expect_true(all(is.na(tab$se)), info = by)
  }
  ## without colnames.boot, or with one entry too many, the units of the draws
  ## are not known
  absent <- mismatched <- short
  absent$colnames.boot <- NULL
  mismatched$colnames.boot <- fit$colnames.boot
  for (z in list(absent, mismatched)) {
    for (by in c("overall", .ax_axes)) {
      for (v in c("bootstrap", "none")) {
        expect_match(.ax_msg(fect::estimand(z, "att", by, vartype = v)),
                     "Slot contract (jackknife)", fixed = TRUE)
      }
    }
  }
})

test_that("att.cumu, aptt and log.att still stop by calendar time and by cohort", {
  skip_on_cran()
  fit <- .ax_fit("positive")
  po <- fect::imputed_outcomes(fit)
  expect_true(all(po$Y_obs > 0 & po$Y0_hat > 0))
  for (type in c("att.cumu", "aptt", "log.att")) {
    for (by in .ax_axes) {
      expect_match(.ax_msg(fect::estimand(fit, type, by)),
                   paste0("by = \"", by, "\" is not available in this release. ",
                          "Use by = \"event.time\""), fixed = TRUE)
    }
  }
})


## -- The other `by` values are as before ----------------------------

test_that("by = \"event.time\" is still fit$est.att and by = \"overall\" keeps its six columns", {
  skip_on_cran()
  for (nm in c("boot", "para", "jack", "W", "reversal")) {
    fit <- .ax_fit(nm)
    et <- .ax_att(fit, "event.time")
    expect_named(et, c("event.time", "estimate", "se", "ci.lo", "ci.hi",
                       "n_cells", "vartype"))
    expect_identical(et$event.time, as.numeric(rownames(fit$est.att)))
    from <- c(estimate = "ATT", se = "S.E.", ci.lo = "CI.lower",
              ci.hi = "CI.upper", n_cells = "count")
    for (v in names(from)) {
      expect_identical(et[[v]], unname(fit$est.att[, from[[v]]]),
                       info = paste(nm, v))
    }
    all <- .ax_att(fit, "overall")
    expect_named(all, c("estimate", "se", "ci.lo", "ci.hi", "n_cells",
                        "vartype"))
    expect_identical(nrow(all), 1L)
    ## the fit's own average also counts treated cells without an event time
    if (nm != "reversal") {
      .ax_expect_close(all$estimate, fit$est.avg[1, "ATT.avg"], info = nm)
      .ax_expect_close(all$se, fit$est.avg[1, "S.E."], info = nm)
    }
  }
})


## -- Group and moderator routes under the same assumptions ----------

.ax_mod <- function() {
  e <- new.env()
  utils::data("sim_mod", package = "fect", envir = e)
  e$sim_mod
}

.ax_mod_fit <- function(d, index = c("id", "time"), ...) {
  .ax_quiet(fect::fect(Y ~ D, data = d, index = index, min.T0 = 1,
                       tol = 1e-8, max.iteration = 20000, CV = FALSE,
                       se = FALSE, parallel = FALSE, ...))
}

## The level estimates of fect_moderate(), named by moderator value.
.ax_levels <- function(fit) {
  est <- .ax_quiet(fect::fect_moderate(fit, nboots = 0))$estimates
  row <- grepl("^EM level: ", est$term)
  stats::setNames(est$estimate[row], sub("^EM level: ", "", est$term[row]))
}

test_that("group = and moderator.fe = \"common\" give the same level estimates", {
  skip_on_cran()
  ## unweighted, no covariates, a discrete group that is fixed within units
  d <- .ax_mod()
  g <- .ax_mod_fit(d, group = "M")$group.att
  lev <- .ax_levels(.ax_mod_fit(d, moderator = "M", moderator.fe = "common"))
  expect_identical(names(lev), c("0", "1"))
  .ax_expect_close(lev, g[names(lev)], tol = 1e-6)
})

test_that("moderator = equals each group fitted alone and cfe with group-by-period effects", {
  skip_on_cran()
  d <- .ax_mod()
  lev <- .ax_levels(.ax_mod_fit(d, moderator = "M"))
  expect_identical(names(lev), c("0", "1"))
  alone <- vapply(names(lev), function(g) {
    .ax_mod_fit(d[d$M == as.numeric(g), ], method = "fe")$att.avg
  }, numeric(1))
  .ax_expect_close(lev, alone, tol = 1e-6)
  d$Mt <- as.integer(factor(paste(d$M, d$time)))
  po <- fect::imputed_outcomes(
    .ax_mod_fit(d, index = c("id", "time", "Mt"), method = "cfe", r = 0))
  cfe <- tapply(po$eff, d$M[match(po$id, d$id)], mean)
  .ax_expect_close(lev, cfe[names(lev)], tol = 1e-6)
  ## group-specific period effects matter in these data: the two routes that
  ## share period effects give other numbers
  common <- .ax_levels(.ax_mod_fit(d, moderator = "M", moderator.fe = "common"))
  expect_gt(min(abs(lev - common)), 0.1)
})
