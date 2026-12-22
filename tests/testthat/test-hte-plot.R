## ---------------------------------------------------------------
## plot(type = "hte"), the covariate plot: which cells it draws and what
## return.data = TRUE gives back.
##   - id = ... draws the treated cells of the chosen units and only those;
##     with pretreatment = TRUE, their pre-treatment cells.
##   - return.data = TRUE returns the smooth curve of a continuous covariate
##     and says how each interval was made.
##   - the moderator of a fit made with `moderator =` belongs to
##     fect_moderate().
##   - the means of a discrete covariate are the group ATTs of that variable.
## The expected values are worked out here from the data and fit$eff.
## Self-contained: helpers are prefixed .hp_.
## ---------------------------------------------------------------

## 36 units, 18 periods; 20 treated units that start in periods 6 to 10, three
## of which stop again; some missing rows, treated ones included. X1 is
## continuous and X2 has three values; both vary within units.
.hp_panel <- function(seed = 11, N = 36, TT = 18) {
  set.seed(seed)
  id <- rep(seq_len(N), each = TT)
  time <- rep(seq_len(TT), N)
  start <- rep(Inf, N)
  tr <- sort(sample(N, 20))
  start[tr] <- sample(6:10, 20, replace = TRUE)
  stop.at <- rep(Inf, N)
  stop.at[tr[1:3]] <- start[tr[1:3]] + 6
  D <- as.integer(time >= start[id] & time < stop.at[id])
  x1 <- 0.7 * rnorm(N)[id] + 0.7 * rnorm(N * TT)
  x2 <- sample(0:2, N * TT, replace = TRUE)
  y <- rnorm(N)[id] + rnorm(TT)[time] + 0.5 * x1 + 0.3 * x2 +
    D * (1 + rnorm(N)[id] + 0.5 * x1 + 0.4 * x2) + rnorm(N * TT)
  d <- data.frame(id = 100 + id, time = time, Y = y, D = D, X1 = x1, X2 = x2,
                  G2 = x2)
  gone <- c(sample(which(time < 5), 10),
            sample(which(D == 1 & time > start[id]), 6))
  d[-gone, ]
}

.hp_fit <- function(d, ...) {
  suppressMessages(fect(Y ~ D + X1 + X2, data = d, index = c("id", "time"),
                        method = "fe", force = "two-way", CV = FALSE,
                        se = FALSE, parallel = FALSE, ...))
}

## A plot call on a null device that is closed again. Messages are not the
## subject of this file; warnings are not muffled.
.hp_plot <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  suppressMessages(plot(...))
}

## A column of the data as a period-by-unit matrix in the order of the fit.
.hp_mat <- function(fit, d, v) {
  m <- matrix(NA_real_, length(fit$rawtime), length(fit$id))
  m[cbind(match(d$time, fit$rawtime), match(d$id, fit$id))] <- d[[v]]
  m
}

## The cells the plot should draw: covariate value and effect, in the order
## of the covariate. `X` is a period-by-unit matrix.
.hp_cells <- function(fit, X, ids = fit$id, pre = 0) {
  j <- which(as.character(fit$id) %in% as.character(ids))
  keep <- if (pre > 0) {
    !is.na(fit$T.on[, j]) & fit$T.on[, j] <= 0 & fit$T.on[, j] > -pre
  } else {
    fit$D.dat[, j] == 1
  }
  keep <- keep & !is.na(keep) & is.finite(fit$eff[, j])
  out <- data.frame(x = X[, j][keep], eff = fit$eff[, j][keep])
  out <- out[order(out$x, out$eff), ]
  rownames(out) <- NULL
  out
}

.hp_geoms <- function(p) {
  vapply(p$layers, function(l) class(l$geom)[1], "", USE.NAMES = FALSE)
}

.hp_layer <- function(p, geom, cols) {
  k <- which(.hp_geoms(p) == geom)
  expect_length(k, 1L)
  out <- as.data.frame(ggplot2::layer_data(p, k))[, cols, drop = FALSE]
  rownames(out) <- NULL
  out
}

## The scatter of cells that loess.fit = FALSE draws, sorted as .hp_cells().
.hp_points <- function(p) {
  out <- .hp_layer(p, "GeomPoint", c("x", "y"))
  names(out) <- c("x", "eff")
  out <- out[order(out$x, out$eff), ]
  rownames(out) <- NULL
  out
}

## Height of the dashed line: the second horizontal line.
.hp_dashed <- function(p) {
  k <- which(.hp_geoms(p) == "GeomHline")
  ggplot2::layer_data(p, k[2])$yintercept
}

## Loess curve and its interval when cells are treated as independent.
.hp_loess <- function(cells) {
  lo <- stats::predict(stats::loess(eff ~ x, data = cells),
                       newdata = data.frame(x = cells$x), se = TRUE)
  half <- stats::qt(0.975, lo$df) * lo$se.fit
  data.frame(x = cells$x, fit = as.numeric(lo$fit),
             lower = as.numeric(lo$fit - half),
             upper = as.numeric(lo$fit + half), se = as.numeric(lo$se.fit))
}

## The curve, ribbon, count bars and count label of a continuous covariate
## equal those worked out from `cells`.
.hp_expect_curve <- function(p, cells, info = NULL) {
  ref <- .hp_loess(cells)
  line <- .hp_layer(p, "GeomLine", c("x", "y"))
  rib <- .hp_layer(p, "GeomRibbon", c("x", "ymin", "ymax"))
  expect_equal(nrow(line), nrow(cells), info = info)
  expect_equal(line$x, ref$x, tolerance = 1e-10, info = info)
  expect_equal(line$y, ref$fit, tolerance = 1e-10, info = info)
  expect_equal(rib$ymin, ref$lower, tolerance = 1e-10, info = info)
  expect_equal(rib$ymax, ref$upper, tolerance = 1e-10, info = info)
  h <- graphics::hist(cells$x, breaks = pretty(range(cells$x), n = 50),
                      plot = FALSE)
  bars <- .hp_layer(p, "GeomRect", c("xmin", "xmax", "ymin", "ymax"))
  expect_equal(bars$xmin, h$breaks[-length(h$breaks)], info = info)
  high <- bars$ymax - bars$ymin
  expect_equal(high / max(high), h$counts / max(h$counts), info = info)
  expect_equal(as.numeric(.hp_layer(p, "GeomText", "label")$label),
               max(h$counts), info = info)
}

## Means and counts by level.
.hp_levels <- function(cells) {
  n <- as.numeric(table(cells$x))
  s <- as.numeric(tapply(cells$eff, cells$x, stats::sd))
  m <- as.numeric(tapply(cells$eff, cells$x, mean))
  data.frame(x = as.character(sort(unique(cells$x))), mean = m,
             lower = m - stats::qt(0.975, n - 1) * s / sqrt(n),
             upper = m + stats::qt(0.975, n - 1) * s / sqrt(n),
             count = n, se = s / sqrt(n))
}

.hp_d <- .hp_panel()
.hp_f <- .hp_fit(.hp_d)
.hp_x1 <- .hp_mat(.hp_f, .hp_d, "X1")
.hp_x2 <- .hp_mat(.hp_f, .hp_d, "X2")
.hp_treated <- .hp_f$id[colSums(.hp_f$D.dat == 1, na.rm = TRUE) > 0]
.hp_never <- setdiff(.hp_f$id, .hp_treated)

## Sets of units: one, several, and the same several in another order.
.hp_sets <- list(one = .hp_treated[9], several = .hp_treated[c(2, 7, 12, 19)],
                 reordered = .hp_treated[c(19, 2, 12, 7)])

test_that("the panel exercises what the tests need", {
  cells <- .hp_cells(.hp_f, .hp_x1)
  expect_gt(nrow(cells), 100)
  ## some treated cells are missing and some units stop treatment
  first <- apply(.hp_f$D.dat == 1, 2, function(v) match(TRUE, v))
  expect_gt(sum(row(.hp_f$D.dat) > first[col(.hp_f$D.dat)] &
                  .hp_f$D.dat == 0, na.rm = TRUE), 5)
  ## chosen units are neither all units nor the first ones of the panel
  for (s in .hp_sets) expect_false(min(match(s, .hp_f$id)) == 1)
})

## -- id = -------------------------------------------------------------------

test_that("id: the cells drawn are the treated cells of the chosen units", {
  for (nm in names(.hp_sets)) {
    want <- .hp_cells(.hp_f, .hp_x1, .hp_sets[[nm]])
    p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", id = .hp_sets[[nm]],
                  loess.fit = FALSE)
    got <- .hp_points(p)
    expect_equal(nrow(got), nrow(want), info = nm)
    expect_equal(got, want, tolerance = 1e-10, info = nm)
  }
})

test_that("id: curve, ribbon and bars come from the chosen units' cells", {
  for (nm in names(.hp_sets)) {
    want <- .hp_cells(.hp_f, .hp_x1, .hp_sets[[nm]])
    p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", id = .hp_sets[[nm]])
    .hp_expect_curve(p, want, info = nm)
  }
})

test_that("id: means and counts of a discrete covariate use the chosen units", {
  for (nm in c("several", "reordered")) {
    want <- .hp_levels(.hp_cells(.hp_f, .hp_x2, .hp_sets[[nm]]))
    r <- .hp_plot(.hp_f, type = "hte", covariate = "X2", id = .hp_sets[[nm]],
                  return.data = TRUE)$data$discrete
    expect_equal(as.character(r$x), want$x, info = nm)
    expect_equal(r$mean, want$mean, tolerance = 1e-10, info = nm)
    expect_equal(r$lower, want$lower, tolerance = 1e-10, info = nm)
    expect_equal(r$upper, want$upper, tolerance = 1e-10, info = nm)
    expect_equal(r$count, want$count, info = nm)
  }
})

test_that("id: the order of the units and their type do not matter", {
  draw <- function(ids) {
    p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", id = ids)
    lapply(seq_along(p$layers), function(k) ggplot2::layer_data(p, k))
  }
  a <- draw(.hp_sets$several)
  expect_equal(draw(.hp_sets$reordered), a, tolerance = 1e-10)
  expect_equal(draw(as.character(.hp_sets$several)), a, tolerance = 1e-10)
})

test_that("id: never-treated units add no cells, and all units give the full plot", {
  want <- .hp_cells(.hp_f, .hp_x1, .hp_sets$several)
  p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", loess.fit = FALSE,
                id = c(.hp_never[1:4], .hp_sets$several))
  expect_equal(.hp_points(p), want, tolerance = 1e-10)
  full <- .hp_cells(.hp_f, .hp_x1)
  for (ids in list(.hp_treated, rev(.hp_f$id))) {
    p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", id = ids)
    .hp_expect_curve(p, full)
  }
})

test_that("id with pretreatment = TRUE draws their last pre-treatment cells", {
  for (nm in names(.hp_sets)) {
    want <- .hp_cells(.hp_f, .hp_x1, .hp_sets[[nm]], pre = 5)
    ## event times -4 to 0 of each unit, minus missing rows
    expect_lte(nrow(want), 5 * length(.hp_sets[[nm]]))
    expect_gt(nrow(want), 4)
    p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", id = .hp_sets[[nm]],
                  pretreatment = TRUE, num.pretreatment = 5, loess.fit = FALSE)
    expect_equal(.hp_points(p), want, tolerance = 1e-10, info = nm)
  }
  want <- .hp_cells(.hp_f, .hp_x1, .hp_sets$several, pre = 5)
  p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", id = .hp_sets$several,
                pretreatment = TRUE, num.pretreatment = 5)
  .hp_expect_curve(p, want)
})

test_that("id with a covariate given as a matrix", {
  set.seed(5)
  M <- matrix(rnorm(length(.hp_f$eff)), nrow(.hp_f$eff))
  for (nm in names(.hp_sets)) {
    want <- .hp_cells(.hp_f, M, .hp_sets[[nm]])
    p <- .hp_plot(.hp_f, type = "hte", covariate = M, id = .hp_sets[[nm]],
                  loess.fit = FALSE)
    expect_equal(.hp_points(p), want, tolerance = 1e-10, info = nm)
  }
  ## fixed within units: one bar per value, with the units' cell counts
  U <- matrix(rep(seq_along(.hp_f$id) %% 3, each = nrow(M)), nrow(M))
  want <- .hp_levels(.hp_cells(.hp_f, U, .hp_sets$several))
  r <- .hp_plot(.hp_f, type = "hte", covariate = U, id = .hp_sets$several,
                return.data = TRUE)$data$discrete
  expect_equal(as.character(r$x), want$x)
  expect_equal(r$count, want$count)
  expect_equal(r$mean, want$mean, tolerance = 1e-10)
})

test_that("id with cm = TRUE uses the covariate values of the chosen units", {
  f <- .hp_fit(.hp_d, cm = TRUE)
  p <- .hp_plot(f, type = "hte", covariate = "X1", cm = TRUE,
                id = .hp_sets$several, loess.fit = FALSE)
  expect_equal(.hp_points(p)$x, .hp_cells(f, .hp_x1, .hp_sets$several)$x,
               tolerance = 1e-10)
})

test_that("the dashed line is the overall ATT of the fit, with and without id", {
  for (cv in c("X1", "X2")) {
    p0 <- .hp_plot(.hp_f, type = "hte", covariate = cv)
    p1 <- .hp_plot(.hp_f, type = "hte", covariate = cv, id = .hp_sets$several)
    expect_equal(.hp_dashed(p0), .hp_f$att.avg, tolerance = 1e-10)
    expect_equal(.hp_dashed(p1), .hp_f$att.avg, tolerance = 1e-10)
  }
})

test_that("an unknown unit still stops", {
  expect_error(.hp_plot(.hp_f, type = "hte", covariate = "X1", id = 999),
               "not in the data")
})

test_that("without id the plot is the one of all treated cells", {
  .hp_expect_curve(.hp_plot(.hp_f, type = "hte", covariate = "X1"),
                   .hp_cells(.hp_f, .hp_x1))
  p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", loess.fit = FALSE)
  expect_equal(.hp_points(p), .hp_cells(.hp_f, .hp_x1), tolerance = 1e-10)
  p <- .hp_plot(.hp_f, type = "hte", covariate = "X1", pretreatment = TRUE)
  .hp_expect_curve(p, .hp_cells(.hp_f, .hp_x1, pre = 3))
  want <- .hp_levels(.hp_cells(.hp_f, .hp_x2))
  p <- .hp_plot(.hp_f, type = "hte", covariate = "X2")
  bar <- .hp_layer(p, "GeomLinerange", c("ymin", "ymax"))
  expect_equal(.hp_layer(p, "GeomPoint", "y")$y, want$mean, tolerance = 1e-10)
  expect_equal(bar$ymin, want$lower, tolerance = 1e-10)
  expect_equal(bar$ymax, want$upper, tolerance = 1e-10)
  expect_equal(as.numeric(.hp_layer(p, "GeomText", "label")$label), want$count)
})

## -- return.data = TRUE -------------------------------------------------------

## The table exists, has the documented columns and equals the drawn layers
## and a loess fit made here.
.hp_expect_smooth <- function(r, cells, info = NULL) {
  s <- r$data$smooth
  expect_s3_class(s, "data.frame")
  expect_true(all(c("x", "fit", "lower", "upper", "se", "n_draws", "interval",
                    "plot_type") %in% names(s)), info = info)
  expect_equal(nrow(s), nrow(cells), info = info)
  expect_gt(NROW(s), 0)
  if (!is.data.frame(s) || nrow(s) != nrow(cells)) return(invisible())
  line <- .hp_layer(r$p, "GeomLine", c("x", "y"))
  rib <- .hp_layer(r$p, "GeomRibbon", c("x", "ymin", "ymax"))
  s <- s[order(s$x, s$fit), ]
  expect_equal(s$x, line$x, tolerance = 1e-10, info = info)
  expect_equal(s$fit, line$y, tolerance = 1e-10, info = info)
  expect_equal(s$lower, rib$ymin, tolerance = 1e-10, info = info)
  expect_equal(s$upper, rib$ymax, tolerance = 1e-10, info = info)
  ref <- .hp_loess(cells)
  for (v in c("x", "fit", "lower", "upper", "se")) {
    expect_equal(s[[v]], ref[[v]], tolerance = 1e-10, info = paste(info, v))
  }
  expect_true(all(s$interval == "cell"), info = info)
  expect_true(all(is.na(s$n_draws)), info = info)
  expect_true(all(s$plot_type == "heterogeneous"), info = info)
}

test_that("return.data gives the smooth curve of a continuous covariate", {
  r <- .hp_plot(.hp_f, type = "hte", covariate = "X1", return.data = TRUE)
  .hp_expect_smooth(r, .hp_cells(.hp_f, .hp_x1), "all")
  r <- .hp_plot(.hp_f, type = "hte", covariate = "X1", return.data = TRUE,
                id = .hp_sets$several)
  .hp_expect_smooth(r, .hp_cells(.hp_f, .hp_x1, .hp_sets$several), "id")
  r <- .hp_plot(.hp_f, type = "hte", covariate = "X1", return.data = TRUE,
                pretreatment = TRUE)
  .hp_expect_smooth(r, .hp_cells(.hp_f, .hp_x1, pre = 3), "pretreatment")
})

test_that("return.data keeps the count bars, with and without the curve", {
  h <- graphics::hist(.hp_cells(.hp_f, .hp_x1)$x, plot = FALSE,
                      breaks = pretty(range(.hp_cells(.hp_f, .hp_x1)$x), n = 50))
  for (lo in c(TRUE, FALSE)) {
    r <- .hp_plot(.hp_f, type = "hte", covariate = "X1", return.data = TRUE,
                  loess.fit = lo)
    b <- r$data$hist_rects
    expect_equal(b$xmin, h$breaks[-length(h$breaks)])
    expect_equal((b$ymax - b$ymin) / max(b$ymax - b$ymin),
                 h$counts / max(h$counts))
  }
  ## without a curve there is no table of it
  expect_null(r$data$smooth)
})

test_that("return.data: a discrete covariate keeps its columns and gains three", {
  r <- .hp_plot(.hp_f, type = "hte", covariate = "X2", return.data = TRUE)
  z <- r$data$discrete
  expect_s3_class(z, "data.frame")
  expect_equal(nrow(z), 3L)
  expect_true(all(c("x", "mean", "lower", "upper", "count", "plot_type") %in%
                    names(z)))
  want <- .hp_levels(.hp_cells(.hp_f, .hp_x2))
  expect_equal(as.character(z$x), want$x)
  for (v in c("mean", "lower", "upper", "count")) {
    expect_equal(z[[v]], want[[v]], tolerance = 1e-10, info = v)
  }
  expect_true(all(c("se", "n_draws", "interval") %in% names(z)))
  expect_equal(as.numeric(z[["se"]]), want$se, tolerance = 1e-10)
  expect_true(all(z[["interval"]] == "cell") && length(z[["interval"]]) == 3L)
  expect_true(all(is.na(z[["n_draws"]])) && length(z[["n_draws"]]) == 3L)
  expect_null(r$data$smooth)
})

## -- the moderator of a fit made with `moderator =` ---------------------------

## A moderator fixed within units, and a covariate that is not the moderator.
.hp_mod_panel <- function() {
  set.seed(3)
  N <- 30
  TT <- 9
  id <- rep(seq_len(N), each = TT)
  time <- rep(seq_len(TT), N)
  start <- rep(c(5, 6, Inf), length.out = N)
  D <- as.integer(time >= start[id])
  m <- rbinom(N, 1, 0.5)
  mc <- rnorm(N)
  x <- rnorm(N * TT)
  data.frame(id, time, D, M = m[id], Mc = mc[id], X1 = x,
             Y = rnorm(N)[id] + 0.2 * time * m[id] + 0.4 * x +
               D * (1 + m[id]) + rnorm(N * TT))
}

test_that("the moderator of a moderator fit points to fect_moderate()", {
  d <- .hp_mod_panel()
  for (m in c("M", "Mc")) {
    for (fe in c("specific", "common")) {
      f <- suppressMessages(fect(Y ~ D + X1, data = d, index = c("id", "time"),
                                 moderator = m, moderator.fe = fe, se = FALSE,
                                 parallel = FALSE))
      expect_error(.hp_plot(f, type = "hte", covariate = m), "fect_moderate",
                   info = paste(m, fe))
    }
  }
  f0 <- suppressMessages(fect(Y ~ D, data = d, index = c("id", "time"),
                              moderator = "M", se = FALSE, parallel = FALSE))
  expect_error(.hp_plot(f0, type = "hte", covariate = "M"), "fect_moderate")
})

test_that("a moderator fit still plots another covariate and a matrix", {
  d <- .hp_mod_panel()
  for (m in c("M", "Mc")) {
    f <- suppressMessages(fect(Y ~ D + X1, data = d, index = c("id", "time"),
                               moderator = m, se = FALSE, parallel = FALSE))
    X <- .hp_mat(f, d, "X1")
    p <- .hp_plot(f, type = "hte", covariate = "X1")
    .hp_expect_curve(p, .hp_cells(f, X), info = m)
    Z <- .hp_mat(f, d, "M")
    want <- .hp_levels(.hp_cells(f, Z))
    r <- .hp_plot(f, type = "hte", covariate = Z, return.data = TRUE)$data
    expect_equal(r$discrete$mean, want$mean, tolerance = 1e-10, info = m)
    expect_equal(r$discrete$count, want$count, info = m)
  }
})

test_that("a name that is neither covariate nor moderator stops as before", {
  d <- .hp_mod_panel()
  f <- suppressMessages(fect(Y ~ D + X1, data = d, index = c("id", "time"),
                             moderator = "M", se = FALSE, parallel = FALSE))
  expect_error(.hp_plot(f, type = "hte", covariate = "nope"), "valid covariate")
  expect_error(.hp_plot(.hp_f, type = "hte", covariate = "M"), "valid covariate")
})

## -- the same numbers as the group ATTs ---------------------------------------

test_that("level means equal the group ATTs of the same variable", {
  ## a covariate that varies within units
  f <- .hp_fit(.hp_d, group = "G2")
  r <- .hp_plot(f, type = "hte", covariate = "X2", return.data = TRUE)$data
  expect_equal(as.character(r$discrete$x), names(f$group.att))
  expect_equal(r$discrete$mean, as.numeric(f$group.att), tolerance = 1e-10)
  ## a variable fixed within units
  d <- .hp_d
  d$G <- (d$id %% 4)
  f <- .hp_fit(d, group = "G")
  r <- .hp_plot(f, type = "hte", covariate = .hp_mat(f, transform(d, G = id %% 4), "G"),
                return.data = TRUE)$data
  ga <- f$group.att[is.finite(f$group.att)]
  expect_gte(length(ga), 3L)
  expect_equal(as.character(r$discrete$x), names(ga))
  expect_equal(r$discrete$mean, as.numeric(ga), tolerance = 1e-10)
})
