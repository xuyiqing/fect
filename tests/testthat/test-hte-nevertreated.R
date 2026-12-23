## ---------------------------------------------------------------
## The covariate plots, plot(type = "hte") and plot(type = "calendar") with
## covariate.value, of fits whose comparison group is the never-treated units
## (method = "gsynth"; "ife" and "cfe" with time.component.from =
## "nevertreated"; parametric and conformal fits), and of fits with a covariate
## that fect() dropped.
##   - these fits store the covariates' values as their second `X`, on the
##     covariates' own scale; the first `X` stays the names.
##   - the plots draw the treated cells: covariate values from the data, effects
##     from fit$eff.
##   - the interval comes from the draws. For the bootstrap and the jackknife,
##     each draw is estimated again here from the rows of the units in it, so
##     that a draw's effects matched to the wrong units would show.
##   - a fit saved without the values says so.
##   - a dropped covariate does not shift the others.
## Expected values are worked out here from the data and the fit's effects.
## Self-contained: helpers are prefixed .hn_.
## ---------------------------------------------------------------

skip_on_cran()

## 30 units, 12 periods, 14 treated units mixed with the never-treated ones in
## the order of the ids. The ids are four-digit numbers, the periods are 1992,
## 1994, ..., and the rows are shuffled. The unit with the second smallest id
## starts treatment in the fourth period: fits that use never-treated units
## leave it out, so positions in the fit are not positions in the data.
## X1 is continuous around 0, X2 has the values 10, 20 and 30, X3 is around 500.
## C is constant, U is constant within units and T1 is a multiple of X1 plus a
## constant: fect() drops each of them (T1 when it comes after X1).
## `holes` removes rows, treated ones included.
.hn_panel <- function(holes = TRUE, seed = 5, N = 30, TT = 12) {
  set.seed(seed)
  id <- sort(sample(1000:9999, N))
  i <- rep(seq_len(N), each = TT)
  t <- rep(seq_len(TT), N)
  tr <- c(2, sort(sample(3:N, 13)))
  start <- rep(Inf, N)
  start[tr] <- c(4, sample(6:8, 13, replace = TRUE))
  D <- as.integer(t >= start[i])
  x1 <- 0.7 * rnorm(N)[i] + 0.7 * rnorm(N * TT)
  x2 <- sample(c(10, 20, 30), N * TT, replace = TRUE)
  x3 <- 500 + 40 * rnorm(N * TT)
  y <- 5 * rnorm(N)[i] + 2 * rnorm(TT)[t] + x1 + 0.05 * x2 + 0.02 * x3 +
    D * (4 * rnorm(N)[i] + x1 + 0.1 * x2) + rnorm(N * TT)
  d <- data.frame(id = id[i], time = 1990 + 2 * t, Y = y, D = D, X1 = x1,
                  X2 = x2, X3 = x3, C = 7, U = 1000 * (i %% 4),
                  T1 = 100 + 5 * x1, cl = rep(1:15, rep(1:3, 5))[i])
  if (holes) {
    d <- d[-c(sample(which(D == 1 & t > start[i] & i != 2), 8),
              sample(which(t < 5 & is.infinite(start[i])), 8)), ]
  }
  d[sample(nrow(d)), ]
}

.hn_fit <- function(covs = c("X1", "X2", "X3"), ..., data = .hn_d,
                    method = "gsynth", r = 0, CV = FALSE) {
  suppressMessages(fect(Y = "Y", D = "D", X = covs, data = data,
                        index = c("id", "time"), method = method, r = r,
                        force = "two-way", CV = CV, parallel = FALSE, seed = 4,
                        ...))
}

## A fit with a covariate that is dropped, with the warning that says so.
.hn_fit_drop <- function(covs, ...) {
  expect_warning(f <- .hn_fit(covs, ...), "Dropped 1 covariate")
  f
}

.hn_d <- .hn_panel()
.hn_full <- .hn_panel(holes = FALSE)
.hn_nt <- "nevertreated"
.hn_boot <- .hn_fit(se = TRUE, nboots = 20, keep.sims = TRUE)
.hn_clus <- .hn_fit(se = TRUE, nboots = 20, keep.sims = TRUE, cl = "cl")
.hn_jack <- .hn_fit(se = TRUE, vartype = "jackknife", keep.sims = TRUE)
.hn_para <- .hn_fit(se = TRUE, vartype = "parametric", nboots = 20,
                    keep.sims = TRUE)
.hn_cfe <- .hn_fit(method = "cfe", time.component.from = .hn_nt, se = TRUE,
                   nboots = 20, keep.sims = TRUE)
.hn_fits <- list(
  gsynth = .hn_fit(r = 1),
  ife = .hn_fit(method = "ife", time.component.from = .hn_nt),
  cfe = .hn_cfe,
  normalized = .hn_fit(normalize = TRUE),
  cfe.normalized = .hn_fit(method = "cfe", time.component.from = .hn_nt,
                           normalize = TRUE),
  bootstrap = .hn_boot, cluster = .hn_clus, jackknife = .hn_jack,
  parametric = .hn_para,
  conformal = .hn_fit(se = TRUE, vartype = "conformal"))

## The number of factors chosen by cross-validation, and factors with draws;
## on the panel without holes, where fits with factors are fast.
.hn_cv <- .hn_fit(data = .hn_full, r = c(0, 1), CV = TRUE, k = 5)
.hn_boot1 <- .hn_fit(data = .hn_full, r = 1, se = TRUE, nboots = 20,
                     keep.sims = TRUE)

## -- expected values ----------------------------------------------------------

## The covariates' values as the fit stores them.
.hn_array <- function(fit) {
  k <- which(names(fit) == "X")
  if (length(k) < 2L) NULL else fit[[k[2]]]
}

## The rows of the fit's units, and their place in the fit's matrices.
.hn_rows <- function(fit, d) d[d$id %in% fit$id, ]
.hn_at <- function(fit, rows) {
  cbind(match(rows$time, fit$rawtime), match(rows$id, fit$id))
}

## A column of the data as a period-by-unit matrix in the order of the fit.
.hn_mat <- function(fit, v, d = .hn_d) {
  rows <- .hn_rows(fit, d)
  m <- matrix(NA_real_, length(fit$rawtime), length(fit$id))
  m[.hn_at(fit, rows)] <- rows[[v]]
  m
}

.hn_sort <- function(x, y) {
  o <- order(x, y)
  data.frame(x = x[o], y = y[o])
}

## The cells the plot should draw, from the rows of the data: the treated ones,
## or with `pre` the last `pre` ones before treatment. `x` is a column of the
## data or a period-by-unit matrix.
.hn_cells <- function(fit, x, d = .hn_d, ids = fit$id, pre = 0) {
  rows <- .hn_rows(fit, d)
  rows <- rows[rows$id %in% ids, ]
  if (pre > 0) {
    on <- fit$T.on[.hn_at(fit, rows)]
    rows <- rows[!is.na(on) & on <= 0 & on > -pre, ]
  } else {
    rows <- rows[rows$D == 1, ]
  }
  at <- .hn_at(fit, rows)
  .hn_sort(if (is.matrix(x)) x[at] else rows[[x]], fit$eff[at])
}

## Mean effect and number of cells at each value.
.hn_levels <- function(z) {
  data.frame(x = sort(unique(z$x)), mean = as.numeric(tapply(z$y, z$x, mean)),
             count = as.numeric(table(z$x)))
}

## Loess with the default span and degree, or level means, evaluated at `at`.
.hn_curve <- function(z, at, levels) {
  if (levels) return(vapply(at, function(v) mean(z$y[z$x == v]), 0))
  as.numeric(suppressWarnings(stats::predict(stats::loess(y ~ x, data = z),
                                             newdata = data.frame(x = at))))
}

## Estimate and normal interval from the cells of the fit and those of each
## draw: 1.96 standard deviations of the draws' curves; for the jackknife, with
## B units, (B - 1) / sqrt(B) standard deviations of the leave-one-out curves.
.hn_band <- function(est, draws, levels, jackknife = FALSE) {
  at <- if (levels) sort(unique(est$x)) else est$x
  fit <- .hn_curve(est, at, levels)
  M <- vapply(draws, .hn_curve, numeric(length(at)), at = at, levels = levels)
  n <- rowSums(is.finite(M))
  M[!is.finite(M)] <- NA
  s <- apply(M, 1, stats::sd, na.rm = TRUE)
  if (jackknife) s <- (length(draws) - 1) * s / sqrt(n)
  s[n < length(draws) / 2] <- NA
  data.frame(x = at, fit = fit, lower = fit - stats::qnorm(0.975) * s,
             upper = fit + stats::qnorm(0.975) * s, se = s, n = n)
}

## The treated cells of a set of units, estimated again from their rows. A unit
## that is in the set twice enters as two units.
.hn_again <- function(units, v, d, ...) {
  rows <- lapply(seq_along(units), function(k) {
    z <- d[d$id == units[k], ]
    z$id <- k
    z
  })
  rows <- do.call(rbind, rows)
  f <- .hn_fit(data = rows, ...)
  if (length(f$id) != length(units)) stop("the draw lost units")
  lapply(stats::setNames(v, v), function(x) .hn_cells(f, x, rows))
}

## The cells of draw b as the fit stores them.
.hn_stored <- function(fit, x, b, d = .hn_d) {
  X <- .hn_mat(fit, x, d)
  units <- as.integer(fit$colnames.boot[[b]])
  E <- fit$eff.boot[, seq_along(units), b]
  on <- .hn_mat(fit, "D", d)[, units] %in% 1
  .hn_sort(X[, units][on], E[on])
}

## -- reading the plot ---------------------------------------------------------

## A plot call on a null device, with its messages and warnings.
.hn_plot <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  msg <- wrn <- character(0)
  val <- withCallingHandlers(plot(...), message = function(m) {
    msg <<- c(msg, conditionMessage(m))
    invokeRestart("muffleMessage")
  }, warning = function(w) {
    wrn <<- c(wrn, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(val = val, msg = msg, wrn = wrn)
}

## The cells that loess.fit = FALSE draws.
.hn_points <- function(...) {
  r <- .hn_plot(..., type = "hte", loess.fit = FALSE)
  expect_identical(r$wrn, character(0))
  geoms <- vapply(r$val$layers, function(l) class(l$geom)[1], "")
  expect_equal(sum(geoms == "GeomPoint"), 1L)
  z <- ggplot2::layer_data(r$val, which(geoms == "GeomPoint")[1])
  .hn_sort(as.numeric(z$x), as.numeric(z$y))
}

## The table of level means.
.hn_means <- function(...) {
  z <- .hn_plot(..., type = "hte", return.data = TRUE)$val$data$discrete
  if (is.null(z)) stop("the plot has no level means")
  data.frame(x = as.numeric(as.character(z$x)), mean = z$mean, count = z$count)
}

## Table and drawn band agree with the expected values.
.hn_check_band <- function(fit, v, want, levels, info) {
  r <- .hn_plot(fit, type = "hte", covariate = v, return.data = TRUE)
  expect_identical(r$msg, character(0), info = info)
  expect_identical(r$wrn, character(0), info = info)
  z <- r$val$data[[if (levels) "discrete" else "smooth"]]
  z$x <- as.numeric(as.character(z$x))
  if (levels) z$fit <- z$mean
  z <- z[order(z$x, z$fit), ]
  want <- want[order(want$x, want$fit), ]
  expect_equal(nrow(z), nrow(want), info = info)
  if (nrow(z) != nrow(want)) return(invisible(want))
  expect_true(all(z$interval == "bootstrap"), info = info)
  expect_equal(as.numeric(z$n_draws), want$n, info = info)
  shown <- is.finite(want$se)
  expect_gt(sum(shown), if (levels) 2 else 30)
  for (s in c("x", "fit", "lower", "upper")) {
    expect_equal(z[[s]], want[[s]], tolerance = 1e-6, info = paste(info, s))
  }
  expect_equal(z$se[shown], want$se[shown], tolerance = 1e-6, info = info)
  ## the drawn band is the one in the table
  geoms <- vapply(r$val$p$layers, function(l) class(l$geom)[1], "")
  k <- which(geoms == if (levels) "GeomLinerange" else "GeomRibbon")
  expect_length(k, 1L)
  bar <- ggplot2::layer_data(r$val$p, k)
  bar <- bar[order(bar$x), ]
  expect_equal(bar$ymin[is.finite(bar$ymin)], want$lower[shown],
               tolerance = 1e-6, info = info)
  expect_equal(bar$ymax[is.finite(bar$ymax)], want$upper[shown],
               tolerance = 1e-6, info = info)
  invisible(want)
}

## -- the panel and the fits ---------------------------------------------------

test_that("the panel and the draws exercise what the tests need", {
  f <- .hn_boot
  gone <- setdiff(unique(.hn_d$id), f$id)
  expect_identical(match(gone, sort(unique(.hn_d$id))), 2L)
  expect_true(all(f$id > 1000))
  ## treated and never-treated units alternate in the order of the fit
  tr <- colSums(f$D.dat == 1, na.rm = TRUE) > 0
  expect_equal(sum(tr), 13L)
  expect_gt(sum(diff(tr) != 0), 6)
  ## some treated cells are missing
  full <- .hn_full[.hn_full$id %in% f$id & .hn_full$D == 1, ]
  expect_equal(nrow(full) - nrow(.hn_cells(f, "X1")), 8L)
  ## a draw's columns are not the units in order, some units are drawn twice,
  ## and draws of clusters differ in width
  expect_true(all(vapply(f$colnames.boot, is.unsorted, NA)))
  expect_true(any(vapply(f$colnames.boot, anyDuplicated, 0L) > 0))
  expect_gt(length(unique(lengths(.hn_clus$colnames.boot))), 1L)
  expect_equal(length(.hn_jack$colnames.boot), length(f$id))
})

## -- the stored values --------------------------------------------------------

test_that("fits that use never-treated units store the covariates' values", {
  fits <- c(.hn_fits, list(chosen.r = .hn_cv, factors = .hn_boot1))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    d <- if (nm %in% c("chosen.r", "factors")) .hn_full else .hn_d
    expect_identical(f$time.component.from, .hn_nt, info = nm)
    expect_identical(f$X, c("X1", "X2", "X3"), info = nm)
    expect_identical(sum(names(f) == "X"), 2L, info = nm)
    A <- .hn_array(f)
    expect_equal(dim(A), c(length(f$rawtime), length(f$id), 3L), info = nm)
    if (length(dim(A)) != 3L) next
    for (k in 1:3) {
      want <- .hn_mat(f, f$X[k], d)
      seen <- !is.na(want)
      expect_equal(A[, , k][seen], want[seen], tolerance = 1e-10,
                   info = paste(nm, f$X[k]))
    }
  }
})

test_that("the estimates are the two-way model of the never-treated units", {
  ## unit and period effects and coefficients from the never-treated units,
  ## then each treated unit's own level from its untreated periods
  d <- .hn_rows(.hn_boot, .hn_d)
  ever <- unique(d$id[d$D == 1])
  co <- d[!d$id %in% ever, ]
  m <- stats::lm(Y ~ X1 + X2 + X3 + factor(time) + factor(id), data = co)
  b <- stats::coef(m)
  period <- c(0, b[paste0("factor(time)", sort(unique(d$time))[-1])])
  names(period) <- sort(unique(d$time))
  tr <- d[d$id %in% ever, ]
  res <- tr$Y - period[as.character(tr$time)] -
    as.numeric(as.matrix(tr[c("X1", "X2", "X3")]) %*% b[c("X1", "X2", "X3")])
  level <- tapply(res[tr$D == 0], tr$id[tr$D == 0], mean)
  eff <- as.numeric(res) - as.numeric(level[as.character(tr$id)])
  for (nm in c("ife", "cfe", "normalized", "cfe.normalized", "bootstrap",
               "jackknife", "parametric", "conformal")) {
    f <- .hn_fits[[nm]]
    expect_equal(as.numeric(f$beta), unname(b[c("X1", "X2", "X3")]),
                 tolerance = 1e-4, info = nm)
    on <- tr$D == 1
    expect_equal(f$eff[.hn_at(f, tr[on, ])], eff[on], tolerance = 1e-4,
                 info = nm)
    expect_equal(f$att.avg, mean(eff[on]), tolerance = 1e-4, info = nm)
  }
})

## -- the cells drawn ----------------------------------------------------------

test_that("the points are the treated cells' covariate values and effects", {
  for (nm in names(.hn_fits)) {
    f <- .hn_fits[[nm]]
    for (v in c("X1", "X3")) {
      expect_equal(.hn_points(f, covariate = v), .hn_cells(f, v),
                   tolerance = 1e-10, info = paste(nm, v))
    }
    expect_equal(.hn_means(f, covariate = "X2"), .hn_levels(.hn_cells(f, "X2")),
                 tolerance = 1e-10, info = nm)
  }
  for (v in c("X1", "X3")) {
    expect_equal(.hn_points(.hn_cv, covariate = v),
                 .hn_cells(.hn_cv, v, .hn_full), tolerance = 1e-10, info = v)
  }
})

test_that("with one covariate its name can be left out", {
  f <- .hn_fit("X3")
  expect_equal(.hn_points(f), .hn_cells(f, "X3"), tolerance = 1e-10)
  expect_error(.hn_plot(.hn_boot, type = "hte"), "provide a covariate")
})

test_that("a covariate given as a matrix", {
  for (nm in c("gsynth", "cfe", "parametric", "conformal")) {
    f <- .hn_fits[[nm]]
    set.seed(8)
    M <- matrix(rnorm(length(f$eff), 50), nrow(f$eff))
    expect_equal(.hn_points(f, covariate = M), .hn_cells(f, M),
                 tolerance = 1e-10, info = nm)
    L <- matrix(sample(4:7, length(f$eff), replace = TRUE), nrow(f$eff))
    expect_equal(.hn_means(f, covariate = L), .hn_levels(.hn_cells(f, L)),
                 tolerance = 1e-10, info = nm)
  }
})

test_that("id = draws the chosen units, and pretreatment = TRUE earlier cells", {
  for (nm in c("gsynth", "cfe", "parametric", "conformal")) {
    f <- .hn_fits[[nm]]
    ids <- f$id[colSums(f$D.dat == 1, na.rm = TRUE) > 0][c(12, 3, 7, 9)]
    for (v in c("X1", "X3")) {
      info <- paste(nm, v)
      want <- .hn_cells(f, v, ids = ids)
      expect_gt(nrow(want), 10)
      expect_equal(.hn_points(f, covariate = v, id = ids), want,
                   tolerance = 1e-10, info = info)
      want <- .hn_cells(f, v, pre = 3)
      expect_equal(nrow(want), 39L)
      expect_equal(.hn_points(f, covariate = v, pretreatment = TRUE), want,
                   tolerance = 1e-10, info = info)
      want <- .hn_cells(f, v, ids = ids, pre = 3)
      expect_equal(.hn_points(f, covariate = v, pretreatment = TRUE, id = ids),
                   want, tolerance = 1e-10, info = info)
    }
    expect_equal(.hn_means(f, covariate = "X2", id = ids),
                 .hn_levels(.hn_cells(f, "X2", ids = ids)), tolerance = 1e-10,
                 info = nm)
    expect_equal(.hn_means(f, covariate = "X2", pretreatment = TRUE),
                 .hn_levels(.hn_cells(f, "X2", pre = 3)), tolerance = 1e-10,
                 info = nm)
  }
})

## -- the interval from the draws ----------------------------------------------

test_that("bootstrap bands equal those of draws estimated again from the data", {
  cases <- list(
    case = list(fit = .hn_boot, d = .hn_d, args = list()),
    cluster = list(fit = .hn_clus, d = .hn_d, args = list()),
    cfe = list(fit = .hn_cfe, d = .hn_d,
               args = list(method = "cfe", time.component.from = .hn_nt)),
    factors = list(fit = .hn_boot1, d = .hn_full, args = list(r = 1)))
  v <- c("X1", "X2", "X3")
  for (nm in names(cases)) {
    f <- cases[[nm]]$fit
    d <- cases[[nm]]$d
    draws <- lapply(f$colnames.boot, function(k) {
      do.call(.hn_again, c(list(units = f$id[as.integer(k)], v = v, d = d),
                           cases[[nm]]$args))
    })
    expect_length(draws, 20L)
    for (x in v) {
      z <- lapply(draws, `[[`, x)
      ## the stored draws hold the same cells
      for (b in c(1, 11, 20)) {
        expect_equal(.hn_stored(f, x, b, d), z[[b]], tolerance = 1e-6,
                     info = paste(nm, x, b))
      }
      want <- .hn_band(.hn_cells(f, x, d), z, levels = x == "X2")
      .hn_check_band(f, x, want, x == "X2", paste(nm, x))
    }
  }
})

test_that("jackknife bands equal those of leave-one-out fits", {
  f <- .hn_jack
  v <- c("X1", "X2", "X3")
  draws <- lapply(f$id, function(u) .hn_again(setdiff(f$id, u), v, .hn_d))
  for (x in v) {
    want <- .hn_band(.hn_cells(f, x), lapply(draws, `[[`, x), x == "X2",
                     jackknife = TRUE)
    .hn_check_band(f, x, want, x == "X2", paste("jackknife", x))
  }
})

test_that("parametric bands use each draw's effects with that unit's values", {
  f <- .hn_para
  tr <- which(colSums(f$D.dat == 1, na.rm = TRUE) > 0)
  ## These draws hold noise around no effect, so a unit cannot be told by its
  ## effects. Its missing cells and its first treated period tell it.
  mark <- function(eff, D) {
    vapply(seq_len(ncol(eff)), function(k) {
      paste(c(match(1, D[, k]), which(is.na(eff[, k]))), collapse = " ")
    }, "")
  }
  want <- mark(f$eff[, tr], .hn_mat(f, "D")[, tr])
  expect_gt(length(unique(want)), 8L)
  for (b in seq_len(20)) {
    k <- which(as.integer(f$colnames.boot[[b]]) %in% tr)
    expect_length(k, 13L)
    expect_identical(mark(f$eff.boot[, k, b], f$D.boot[, k, b]),
                     want[match(as.integer(f$colnames.boot[[b]])[k], tr)],
                     info = paste("draw", b))
  }
  for (x in c("X1", "X2", "X3")) {
    z <- lapply(seq_len(20), function(b) .hn_stored(f, x, b))
    want <- .hn_band(.hn_cells(f, x), z, x == "X2")
    .hn_check_band(f, x, want, x == "X2", paste("parametric", x))
  }
})

## -- the calendar plot --------------------------------------------------------

## Mean effect and number of cells by period, over the treated cells whose
## covariate value `keep` accepts.
.hn_periods <- function(fit, v, keep, d = .hn_d) {
  rows <- .hn_rows(fit, d)
  rows <- rows[rows$D == 1 & keep(rows[[v]]), ]
  e <- fit$eff[.hn_at(fit, rows)]
  data.frame(time = sort(unique(rows$time)),
             att = as.numeric(tapply(e, rows$time, mean)),
             count = as.numeric(table(rows$time)))
}

## The same from the plot. With few periods its smooth line can give loess
## warnings, which are not the subject here.
.hn_calendar <- function(...) {
  z <- .hn_plot(..., type = "calendar", return.data = TRUE)$val$data$point
  z <- z[z$count > 0 & !is.na(z$count), ]
  ## the effects are in the first column; its name depends on `se`
  data.frame(time = as.numeric(z$time), att = as.numeric(z[[1]]),
             count = as.numeric(z$count))
}

test_that("the calendar plot uses the treated cells with the chosen values", {
  ## with normalize = TRUE the stored values can differ from the data in the
  ## last digit, so those fits are left out here
  for (nm in setdiff(names(.hn_fits), c("normalized", "cfe.normalized"))) {
    f <- .hn_fits[[nm]]
    want <- .hn_periods(f, "X2", function(x) x == 20)
    expect_gt(nrow(want), 4)
    expect_equal(.hn_calendar(f, covariate = "X2", covariate.value = 20), want,
                 tolerance = 1e-10, info = nm)
    want <- .hn_periods(f, "X2", function(x) x %in% c(10, 30))
    expect_equal(.hn_calendar(f, covariate = "X2", covariate.value = c(10, 30)),
                 want, tolerance = 1e-10, info = nm)
    want <- .hn_periods(f, "X3", function(x) x >= 470 & x <= 520)
    expect_equal(.hn_calendar(f, covariate = "X3", covariate.value = c(470, 520),
                              covariate.value.range = TRUE), want,
                 tolerance = 1e-10, info = nm)
  }
})

## -- fits saved without the values --------------------------------------------

## The fit as versions before the values were stored left it.
.hn_old <- function(fit) {
  k <- which(names(fit) == "X")
  cls <- class(fit)
  if (length(k) > 1L) fit <- unclass(fit)[-k[2]]
  class(fit) <- cls
  fit
}

test_that("a fit saved without the values says so, and takes a matrix", {
  for (nm in c("gsynth", "cfe", "bootstrap", "parametric", "conformal")) {
    full <- .hn_fits[[nm]]
    f <- .hn_old(full)
    expect_s3_class(f, "fect")
    expect_null(.hn_array(f))
    for (v in c("X1", "X2")) {
      msg <- tryCatch({
        .hn_plot(f, type = "hte", covariate = v)
        "no error"
      }, error = conditionMessage)
      expect_match(msg, "does not store the values of its covariates", info = nm)
      expect_match(msg, "[Rr]efit", info = nm)
    }
    ## the data's own values as a matrix give the plot of the complete fit
    X <- .hn_mat(f, "X1")
    expect_equal(.hn_points(f, covariate = X), .hn_cells(f, "X1"),
                 tolerance = 1e-10, info = nm)
    a <- .hn_plot(f, type = "hte", covariate = X, return.data = TRUE)$val$data
    b <- .hn_plot(full, type = "hte", covariate = "X1",
                  return.data = TRUE)$val$data
    expect_equal(a$smooth, b$smooth, tolerance = 1e-10, info = nm)
    expect_equal(.hn_means(f, covariate = .hn_mat(f, "X2")),
                 .hn_levels(.hn_cells(f, "X2")), tolerance = 1e-10, info = nm)
  }
})

## -- covariates that fect() dropped -------------------------------------------

## The dropped covariate first, in the middle and last; and the three reasons
## for dropping one.
.hn_orders <- list(first = c("C", "X1", "X3"), middle = c("X1", "C", "X3"),
                   last = c("X1", "X3", "C"), unit = c("U", "X1", "X3"),
                   collinear = c("X1", "T1", "X3"))
.hn_drop <- lapply(c(fe = "fe", gsynth = "gsynth"), function(m) {
  lapply(.hn_orders, function(v) suppressWarnings(.hn_fit(v, method = m)))
})

test_that("a dropped covariate stays in the names and not in the values", {
  expect_warning(.hn_fit(.hn_orders$first), "Dropped 1 covariate")
  for (m in names(.hn_drop)) {
    for (nm in names(.hn_orders)) {
      f <- .hn_drop[[m]][[nm]]
      info <- paste(m, nm)
      v <- .hn_orders[[nm]]
      kept <- v %in% c("X1", "X3")
      expect_identical(f$X, v, info = info)
      expect_identical(unname(is.na(f$beta[, 1])), !kept, info = info)
      A <- .hn_array(f)
      expect_equal(dim(A), c(length(f$rawtime), length(f$id), 2L), info = info)
      if (length(dim(A)) != 3L) next
      for (k in 1:2) {
        want <- .hn_mat(f, v[kept][k])
        expect_equal(A[, , k][!is.na(want)], want[!is.na(want)],
                     tolerance = 1e-10, info = info)
      }
    }
  }
})

test_that("a kept covariate is drawn with its own values", {
  for (m in names(.hn_drop)) {
    for (nm in names(.hn_orders)) {
      f <- .hn_drop[[m]][[nm]]
      for (v in c("X1", "X3")) {
        expect_equal(.hn_points(f, covariate = v), .hn_cells(f, v),
                     tolerance = 1e-10, info = paste(m, nm, v))
      }
      ## the axis carries the requested name
      p <- .hn_plot(f, type = "hte", covariate = "X3")$val
      expect_identical(p$labels$x, "X3", info = paste(m, nm))
    }
  }
})

test_that("a dropped covariate cannot be drawn, and the message says why", {
  for (m in names(.hn_drop)) {
    for (nm in names(.hn_orders)) {
      f <- .hn_drop[[m]][[nm]]
      gone <- setdiff(.hn_orders[[nm]], c("X1", "X3"))
      expect_error(.hn_plot(f, type = "hte", covariate = gone), "was dropped",
                   info = paste(m, nm))
      expect_error(.hn_plot(f, type = "calendar", covariate = gone,
                            covariate.value = 7), "was dropped",
                   info = paste(m, nm))
      ## two covariates are left: one has to be named
      expect_error(.hn_plot(f, type = "hte"), "provide a covariate",
                   info = paste(m, nm))
    }
    ## no covariate is left
    f <- .hn_fit_drop("C", method = m)
    expect_error(.hn_plot(f, type = "hte", covariate = "C"), "was dropped",
                 info = m)
  }
})

test_that("the only kept covariate is the one drawn when none is named", {
  for (m in names(.hn_drop)) {
    for (v in list(c("C", "X3"), c("X3", "C"))) {
      f <- .hn_fit_drop(v, method = m)
      info <- paste(m, paste(v, collapse = " "))
      expect_equal(.hn_points(f), .hn_cells(f, "X3"), tolerance = 1e-10,
                   info = info)
      expect_identical(.hn_plot(f, type = "hte")$val$labels$x, "X3", info = info)
    }
  }
})

test_that("the calendar plot filters on the kept covariate's own values", {
  for (m in names(.hn_drop)) {
    for (nm in names(.hn_orders)) {
      f <- .hn_drop[[m]][[nm]]
      info <- paste(m, nm)
      want <- .hn_periods(f, "X1", function(x) x >= -0.6 & x <= 0.9)
      expect_equal(.hn_calendar(f, covariate = "X1",
                                covariate.value = c(-0.6, 0.9),
                                covariate.value.range = TRUE), want,
                   tolerance = 1e-10, info = info)
      want <- .hn_periods(f, "X3", function(x) x >= 470 & x <= 520)
      expect_equal(.hn_calendar(f, covariate = "X3",
                                covariate.value = c(470, 520),
                                covariate.value.range = TRUE), want,
                   tolerance = 1e-10, info = info)
    }
  }
})

test_that("the band of a kept covariate uses its own values in every draw", {
  for (m in names(.hn_drop)) {
    f <- .hn_fit_drop(c("C", "X2", "X3"), method = m, se = TRUE, nboots = 20,
                      keep.sims = TRUE)
    for (x in c("X2", "X3")) {
      z <- lapply(seq_len(20), function(b) .hn_stored(f, x, b))
      want <- .hn_band(.hn_cells(f, x), z, x == "X2")
      .hn_check_band(f, x, want, x == "X2", paste(m, x))
    }
  }
})

test_that("cm = TRUE draws the kept covariate's own values too", {
  ## leaving the dropped covariate out of the call gives the same estimates
  ref <- .hn_fit(c("X1", "X3"), method = "fe", cm = TRUE)
  for (nm in names(.hn_orders)) {
    f <- suppressWarnings(.hn_fit(.hn_orders[[nm]], method = "fe", cm = TRUE))
    for (v in c("X1", "X3")) {
      got <- .hn_points(f, covariate = v, cm = TRUE)
      expect_equal(got$x, .hn_cells(f, v)$x, tolerance = 1e-10,
                   info = paste(nm, v))
      expect_equal(got, .hn_points(ref, covariate = v, cm = TRUE),
                   tolerance = 1e-8, info = paste(nm, v))
    }
    gone <- setdiff(.hn_orders[[nm]], c("X1", "X3"))
    expect_error(.hn_plot(f, type = "hte", covariate = gone, cm = TRUE),
                 "was dropped", info = nm)
  }
  f <- .hn_fit_drop(c("C", "X3"), method = "fe", cm = TRUE)
  expect_equal(.hn_points(f, cm = TRUE)$x, .hn_cells(f, "X3")$x,
               tolerance = 1e-10)
})

## -- fits without covariates --------------------------------------------------

test_that("a fit without covariates says so, and takes a matrix", {
  for (m in names(.hn_drop)) {
    f <- .hn_fit(NULL, method = m)
    expect_error(.hn_plot(f, type = "hte"), "The fit has no covariates", info = m)
    X <- .hn_mat(f, "X3")
    expect_equal(.hn_points(f, covariate = X), .hn_cells(f, "X3"),
                 tolerance = 1e-10, info = m)
  }
})
