## ---------------------------------------------------------------
## The interval of the covariate plot, plot(type = "hte"), from the draws the
## fit stored (keep.sims = TRUE), and hte.band = "cell", the interval that
## treats cells as independent.
## Every expected value is worked out here from fit$eff, fit$eff.boot,
## fit$colnames.boot and the data: in draw b, column k of the stored effects
## belongs to unit colnames.boot[[b]][k], whose treated cells carry that
## unit's covariate values. A unit drawn twice counts twice.
## Self-contained: helpers are prefixed .hb_.
## ---------------------------------------------------------------

skip_on_cran()

## Interval of bootstrap and parametric fits: "normal" (estimate +/- 1.96
## standard deviations of the draws) or "percentile" (quantiles of the draws;
## parametric draws are first centred on the estimate). Jackknife fits have
## the normal interval either way.
band.kind <- "normal"

## 30 units, 10 periods, 16 treated units that start in periods 5 to 7. X1 is
## continuous, X2 has three values; both vary within units. `holes` removes
## some rows, treated ones included. Clusters `cl` have 1 to 3 units.
.hb_panel <- function(holes = TRUE, seed = 31, N = 30, TT = 10) {
  set.seed(seed)
  id <- rep(seq_len(N), each = TT)
  time <- rep(seq_len(TT), N)
  start <- rep(Inf, N)
  tr <- sort(sample(N, 16))
  start[tr] <- sample(5:7, 16, replace = TRUE)
  D <- as.integer(time >= start[id])
  x1 <- 0.7 * rnorm(N)[id] + 0.7 * rnorm(N * TT)
  x2 <- sample(0:2, N * TT, replace = TRUE)
  y <- rnorm(N)[id] + rnorm(TT)[time] + 0.5 * x1 + 0.3 * x2 +
    D * (1 + rnorm(N)[id] + 0.5 * x1 + 0.4 * x2) + rnorm(N * TT)
  d <- data.frame(id = 100 + id, time = time, Y = y, D = D, X1 = x1, X2 = x2,
                  G2 = x2, cl = rep(1:15, rep(1:3, 5))[id])
  if (!holes) return(d)
  d[-c(sample(which(time < 4), 8), sample(which(D == 1 & time > start[id]), 5)), ]
}

.hb_fit <- function(d, ..., method = "fe", se = TRUE, keep.sims = TRUE) {
  suppressMessages(fect(Y ~ D + X1 + X2, data = d, index = c("id", "time"),
                        method = method, force = "two-way", CV = FALSE,
                        se = se, keep.sims = keep.sims, parallel = FALSE,
                        seed = 4, ...))
}

## The plot reads the covariate values from the period-by-unit-by-covariate
## array that a fit stores as its second `X`. Fits that take the period
## effects from never-treated units (all parametric and conformal ones) do not
## store it; put it there, so that the plot of such a fit can be tested.
.hb_with_x <- function(fit, d) {
  if (sum(names(fit) == "X") > 1L) return(fit)
  X <- vapply(fit$X, function(v) .hb_mat(fit, v, d), fit$eff)
  cls <- class(fit)
  fit <- c(unclass(fit), list(X = X))
  class(fit) <- cls
  fit
}

## A column of the data as a period-by-unit matrix in the order of the fit.
.hb_mat <- function(fit, v, d = if (is.null(attr(fit, "d"))) .hb_d else attr(fit, "d")) {
  m <- matrix(NA_real_, length(fit$rawtime), length(fit$id))
  d <- d[d$id %in% fit$id, ]
  m[cbind(match(d$time, fit$rawtime), match(d$id, fit$id))] <- d[[v]]
  m
}

.hb_d <- .hb_panel()
.hb_full <- .hb_panel(holes = FALSE)
.hb_case <- .hb_fit(.hb_d, nboots = 20, group = "G2")
.hb_clus <- .hb_fit(.hb_d, nboots = 20, cl = "cl")
.hb_jack <- .hb_fit(.hb_d, vartype = "jackknife", group = "G2")
.hb_para <- .hb_with_x(.hb_fit(.hb_full, vartype = "parametric", nboots = 20,
                               time.component.from = "nevertreated",
                               group = "G2"), .hb_full)
attr(.hb_para, "d") <- .hb_full
.hb_fits <- list(case = .hb_case, cluster = .hb_clus, jackknife = .hb_jack,
                 parametric = .hb_para)

## -- expected values -----------------------------------------------------------

## Loess with the default span and degree, evaluated at `at`.
.hb_smooth <- function(x, y, at) {
  ok <- is.finite(x) & is.finite(y)
  out <- tryCatch(suppressWarnings(as.numeric(stats::predict(
    stats::loess(y[ok] ~ x[ok]), newdata = at))),
    error = function(e) rep(NA_real_, length(at)))
  out
}
.hb_means <- function(x, y, at) {
  vapply(at, function(v) mean(y[x == v & is.finite(y)]), 0)
}

## Covariate values and effects of the treated cells: of the fit (b = 0) or of
## draw b.
.hb_cells <- function(fit, X, b = 0) {
  on <- fit$D.dat == 1 & !is.na(fit$D.dat)
  if (b == 0) return(list(x = X[on], y = fit$eff[on]))
  ids <- as.integer(fit$colnames.boot[[b]])
  x <- y <- numeric(0)
  for (k in seq_along(ids)) {
    t <- which(on[, ids[k]])
    x <- c(x, X[t, ids[k]])
    y <- c(y, fit$eff.boot[t, k, b])
  }
  list(x = x, y = y)
}

## Estimate and interval at every grid point (curve) or level (means).
.hb_expect <- function(fit, X, levels = FALSE, kind = band.kind) {
  est <- .hb_cells(fit, X)
  ok <- is.finite(est$x) & is.finite(est$y)
  at <- if (levels) sort(unique(est$x[ok])) else sort(est$x[ok])
  f <- if (levels) .hb_means else .hb_smooth
  e <- f(est$x, est$y, at)
  B <- dim(fit$eff.boot)[3]
  M <- vapply(seq_len(B), function(b) {
    z <- .hb_cells(fit, X, b)
    f(z$x, z$y, at)
  }, numeric(length(at)))
  M[!is.finite(M)] <- NA
  n <- rowSums(!is.na(M))
  s <- apply(M, 1, stats::sd, na.rm = TRUE)
  ## jackknife: the spread of N * estimate - (N - 1) * replicate
  if (identical(fit$vartype, "jackknife")) s <- (B - 1) * s / sqrt(n)
  if (kind == "normal" || identical(fit$vartype, "jackknife")) {
    lo <- e - stats::qnorm(0.975) * s
    hi <- e + stats::qnorm(0.975) * s
  } else {
    if (identical(fit$vartype, "parametric")) M <- M - rowMeans(M, na.rm = TRUE) + e
    q <- apply(M, 1, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE)
    lo <- q[1, ]
    hi <- q[2, ]
  }
  few <- n < B / 2
  lo[few] <- hi[few] <- NA
  data.frame(x = at, fit = e, lower = lo, upper = hi, se = s, n = n)
}

## The interval that treats cells as independent.
.hb_cell <- function(x, y) {
  o <- order(x)
  x <- x[o]
  y <- y[o]
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(unique(x)) <= 4) {
    m <- as.numeric(tapply(y, x, mean))
    n <- as.numeric(table(x))
    half <- stats::qt(0.975, n - 1) * as.numeric(tapply(y, x, stats::sd)) / sqrt(n)
    return(data.frame(x = sort(unique(x)), fit = m, lower = m - half,
                      upper = m + half))
  }
  p <- stats::predict(stats::loess(y ~ x), newdata = x, se = TRUE)
  half <- stats::qt(0.975, p$df) * p$se.fit
  data.frame(x = x, fit = as.numeric(p$fit), lower = as.numeric(p$fit - half),
             upper = as.numeric(p$fit + half))
}

## -- reading the plot ----------------------------------------------------------

## A plot call, with its messages and warnings.
.hb_plot <- function(...) {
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

.hb_expect_quiet <- function(r, info = NULL) {
  expect_identical(r$msg, character(0), info = info)
  expect_identical(r$wrn, character(0), info = info)
}

## All layers of one kind, as drawn.
.hb_layer <- function(p, geom, cols) {
  k <- which(vapply(p$layers, function(l) class(l$geom)[1], "") == geom)
  expect_length(k, 1L)
  out <- as.data.frame(ggplot2::layer_data(p, k))[, cols, drop = FALSE]
  rownames(out) <- NULL
  out
}

## The table of a plot, one row per grid point or level.
.hb_table <- function(r) {
  z <- r$val$data$smooth
  if (is.null(z)) {
    z <- r$val$data$discrete
    if (is.null(z)) stop("return.data gives no table of the curve or the means")
    z$fit <- z$mean
    z$x <- as.numeric(as.character(z$x))
  }
  z[order(z$x, z$fit), ]
}

## Table and drawing agree with the expected values.
.hb_check <- function(fit, X, info, levels = FALSE, covariate = X, ...) {
  want <- .hb_expect(fit, X, levels)
  want <- want[order(want$x, want$fit), ]
  r <- .hb_plot(fit, type = "hte", covariate = covariate, return.data = TRUE, ...)
  .hb_expect_quiet(r, info)
  z <- .hb_table(r)
  expect_equal(nrow(z), nrow(want), info = info)
  if (nrow(z) != nrow(want)) return(invisible(want))
  for (v in c("x", "fit")) {
    expect_equal(z[[v]], want[[v]], tolerance = 1e-8, info = paste(info, v))
  }
  expect_identical(as.character(unique(z[["interval"]])), "bootstrap", info = info)
  expect_equal(as.numeric(z[["n_draws"]]), want$n, info = info)
  shown <- want$n >= dim(fit$eff.boot)[3] / 2
  expect_equal(as.numeric(z[["se"]])[shown], want$se[shown], tolerance = 1e-8,
               info = paste(info, "se"))
  for (v in c("lower", "upper")) {
    expect_equal(z[[v]], want[[v]], tolerance = 1e-8, info = paste(info, v))
  }
  ## the drawn band is the one in the table
  bar <- .hb_layer(r$val$p, if (levels) "GeomLinerange" else "GeomRibbon",
                   c("x", "ymin", "ymax"))
  bar <- bar[order(bar$x), ]
  expect_equal(bar$ymin[is.finite(bar$ymin)], want$lower[shown],
               tolerance = 1e-8, info = paste(info, "drawn"))
  expect_equal(bar$ymax[is.finite(bar$ymax)], want$upper[shown],
               tolerance = 1e-8, info = paste(info, "drawn"))
  invisible(want)
}

## -- the band from the draws ---------------------------------------------------

test_that("the fits have the draws the tests need", {
  ## units drawn more than once; draws of different width
  expect_true(any(vapply(.hb_case$colnames.boot, anyDuplicated, 0L) > 0))
  expect_gt(length(unique(lengths(.hb_clus$colnames.boot))), 1L)
  expect_equal(dim(.hb_jack$eff.boot), c(10L, 29L, 30L))
  expect_equal(dim(.hb_para$eff.boot)[3], 20L)
})

test_that("the curve's band equals the one worked out draw by draw", {
  for (nm in names(.hb_fits)) {
    f <- .hb_fits[[nm]]
    want <- .hb_check(f, .hb_mat(f, "X1"), nm, covariate = "X1")
    expect_gt(sum(is.finite(want$lower)), 40)
  }
})

test_that("the intervals of level means equal those worked out draw by draw", {
  for (nm in names(.hb_fits)) {
    f <- .hb_fits[[nm]]
    want <- .hb_check(f, .hb_mat(f, "X2"), nm, levels = TRUE, covariate = "X2")
    expect_true(all(is.finite(want$lower)))
  }
})

test_that("a covariate given as a matrix, and chosen units", {
  f <- .hb_case
  set.seed(6)
  M <- matrix(round(rnorm(length(f$eff)), 1), nrow(f$eff))     # with ties
  .hb_check(f, M, "matrix")
  ## chosen units: the draws' cells of those units
  ids <- f$id[colSums(f$D.dat == 1, na.rm = TRUE) > 0][c(14, 2, 5, 9, 11, 3, 8)]
  X <- .hb_mat(f, "X2")
  X[, !f$id %in% ids] <- NA
  g <- f
  g$D.dat[, !f$id %in% ids] <- 0
  want <- .hb_expect(g, X, levels = TRUE)
  r <- .hb_plot(f, type = "hte", covariate = "X2", id = ids, return.data = TRUE)
  z <- .hb_table(r)
  expect_equal(z$fit, want$fit, tolerance = 1e-8)
  expect_equal(as.numeric(z[["n_draws"]]), want$n)
  expect_equal(z$lower, want$lower, tolerance = 1e-8)
  expect_equal(z$upper, want$upper, tolerance = 1e-8)
})

test_that("hte.band = \"bootstrap\" is the default", {
  a <- .hb_plot(.hb_case, type = "hte", covariate = "X1", return.data = TRUE)
  b <- .hb_plot(.hb_case, type = "hte", covariate = "X1", return.data = TRUE,
                hte.band = "bootstrap")
  expect_identical(a$val$data, b$val$data)
  expect_identical(as.character(unique(b$val$data$smooth[["interval"]])),
                   "bootstrap")
  expect_error(.hb_plot(.hb_case, type = "hte", covariate = "X1",
                        hte.band = "both"), "cell")
})

test_that("a point in fewer than half of the draws has no interval", {
  ## Give one treated unit a level of its own and the largest values of a
  ## continuous covariate; then leave it out of all but `keep` of 20 draws by
  ## putting another drawn treated unit in its place.
  f <- .hb_para
  tr <- which(colSums(f$D.dat == 1) > 0)
  u <- tr[4]
  v <- tr[9]
  leave <- function(keep) {
    g <- f
    for (b in seq_len(20 - keep)) {
      ids <- g$colnames.boot[[b]]
      g$eff.boot[, which(ids == u), b] <- g$eff.boot[, which(ids == v)[1], b]
      ids[ids == u] <- v
      g$colnames.boot[[b]] <- ids
    }
    g
  }
  L <- matrix(rep(seq_along(f$id) %% 2, each = nrow(f$eff)), nrow(f$eff))
  L[, u] <- 7
  X <- .hb_mat(f, "X1")
  X[, u] <- 5 + seq_len(nrow(X)) / 10
  for (keep in c(9, 10)) {
    g <- leave(keep)
    want <- .hb_check(g, L, paste(keep, "of 20"), levels = TRUE)
    expect_equal(want$n[want$x == 7], keep)
    expect_equal(is.na(want$lower), c(FALSE, FALSE, keep < 10))
    want <- .hb_check(g, X, paste(keep, "of 20"))
    ## beyond the other units' values only draws with this unit have a curve
    far <- want$x >= 5
    expect_true(all(want$n[far] <= keep))
    expect_true(all(is.finite(want$fit)))
    expect_true(all(is.finite(want$lower[want$x > -1 & want$x < 1])))
    if (keep == 9) expect_true(all(is.na(want$lower[far])))
    if (keep == 10) expect_true(any(is.finite(want$lower[far])))
    ## a plot with missing intervals can be printed
    grDevices::pdf(NULL)
    for (Z in list(L, X)) {
      p <- .hb_plot(g, type = "hte", covariate = Z)$val
      expect_no_error(suppressWarnings(print(p)))
    }
    grDevices::dev.off()
  }
})

test_that("the order of the draws' columns does not matter", {
  for (nm in names(.hb_fits)) {
    f <- g <- .hb_fits[[nm]]
    set.seed(12)
    for (b in seq_len(dim(f$eff.boot)[3])) {
      w <- length(f$colnames.boot[[b]])
      o <- sample(w)
      for (s in c("eff.boot", "D.boot", "I.boot")) {
        g[[s]][, seq_len(w), b] <- f[[s]][, o, b]
      }
      g$colnames.boot[[b]] <- f$colnames.boot[[b]][o]
    }
    for (cv in c("X1", "X2")) {
      a <- .hb_plot(f, type = "hte", covariate = cv, return.data = TRUE)
      z <- .hb_plot(g, type = "hte", covariate = cv, return.data = TRUE)
      expect_equal(.hb_table(z), .hb_table(a), tolerance = 1e-8,
                   info = paste(nm, cv))
      ## and it is the band from the draws that stays
      expect_identical(as.character(unique(.hb_table(z)[["interval"]])),
                       "bootstrap", info = nm)
    }
  }
})

test_that("a jackknife replicate in the middle can be missing", {
  f <- .hb_jack
  j <- which(colSums(f$D.dat == 1, na.rm = TRUE) > 0)[6]
  expect_true(j > 5 && j < 25)
  for (s in c("eff.boot", "D.boot", "I.boot")) f[[s]] <- f[[s]][, , -j]
  f$att.avg.boot <- f$att.avg.boot[, -j, drop = FALSE]
  f$colnames.boot <- f$colnames.boot[-j]
  .hb_check(f, .hb_mat(f, "X1"), "curve", covariate = "X1")
  .hb_check(f, .hb_mat(f, "X2"), "levels", levels = TRUE, covariate = "X2")
})

test_that("level intervals agree with the group ATTs of the same variable", {
  for (nm in c("case", "jackknife", "parametric")) {
    f <- .hb_fits[[nm]]
    z <- .hb_plot(f, type = "hte", covariate = "X2", return.data = TRUE)
    z <- z$val$data$discrete
    g <- f$est.group.att
    expect_equal(as.character(z$x), rownames(g), info = nm)
    expect_equal(z$mean, unname(g[, "ATT"]), tolerance = 1e-10, info = nm)
    expect_equal(as.numeric(z[["se"]]), unname(g[, "S.E."]), tolerance = 1e-10,
                 info = nm)
    if (band.kind == "normal" || nm == "jackknife") {
      expect_equal(z$lower, unname(g[, "CI.lower"]), tolerance = 1e-10, info = nm)
      expect_equal(z$upper, unname(g[, "CI.upper"]), tolerance = 1e-10, info = nm)
    }
  }
})

## -- what the band does not move -------------------------------------------------

test_that("points, curve, bars and counts are those of hte.band = \"cell\"", {
  for (nm in names(.hb_fits)) {
    f <- .hb_fits[[nm]]
    for (cv in c("X1", "X2")) {
      ## fixed limits put the count bars at the same height in both plots
      a <- .hb_plot(f, type = "hte", covariate = cv, ylim = c(-20, 20))$val
      b <- .hb_plot(f, type = "hte", covariate = cv, ylim = c(-20, 20),
                    hte.band = "cell")$val
      band <- if (cv == "X1") "GeomRibbon" else "GeomLinerange"
      geoms <- vapply(a$layers, function(l) class(l$geom)[1], "")
      expect_identical(geoms, vapply(b$layers, function(l) class(l$geom)[1], ""))
      a <- ggplot2::ggplot_build(a)$data
      b <- ggplot2::ggplot_build(b)$data
      for (k in which(geoms != band)) {
        expect_equal(a[[k]], b[[k]], tolerance = 1e-12,
                     info = paste(nm, cv, geoms[k]))
      }
      ## the band itself does move
      k <- which(geoms == band)
      expect_gt(max(abs(a[[k]]$ymax - b[[k]]$ymax), na.rm = TRUE), 1e-3)
    }
  }
})

test_that("the plot leaves the random-number state alone", {
  set.seed(1)
  before <- .Random.seed
  .hb_plot(.hb_case, type = "hte", covariate = "X1")
  expect_identical(.Random.seed, before)
})

## -- hte.band = "cell" and fits without draws ------------------------------------

test_that("hte.band = \"cell\" is the interval of independent cells, and quiet", {
  for (nm in names(.hb_fits)) {
    f <- .hb_fits[[nm]]
    for (cv in c("X1", "X2")) {
      z <- .hb_cells(f, .hb_mat(f, cv))
      want <- .hb_cell(z$x, z$y)
      r <- .hb_plot(f, type = "hte", covariate = cv, hte.band = "cell")
      .hb_expect_quiet(r, paste(nm, cv))
      bar <- .hb_layer(r$val, if (cv == "X1") "GeomRibbon" else "GeomLinerange",
                       c("ymin", "ymax"))
      expect_equal(bar$ymin, want$lower, tolerance = 1e-10, info = paste(nm, cv))
      expect_equal(bar$ymax, want$upper, tolerance = 1e-10, info = paste(nm, cv))
      z <- .hb_plot(f, type = "hte", covariate = cv, hte.band = "cell",
                    return.data = TRUE)
      z <- .hb_table(z)
      expect_identical(as.character(unique(z[["interval"]])), "cell")
      expect_true(length(z[["n_draws"]]) > 0 && all(is.na(z[["n_draws"]])))
    }
  }
})

test_that("a fit without draws keeps that interval and says what it is", {
  fits <- list(no.se = .hb_fit(.hb_d, se = FALSE),
               not.kept = .hb_fit(.hb_d, nboots = 4, keep.sims = FALSE))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    expect_null(f$eff.boot)
    for (cv in c("X1", "X2")) {
      z <- .hb_cells(f, .hb_mat(f, cv))
      want <- .hb_cell(z$x, z$y)
      geom <- if (cv == "X1") "GeomRibbon" else "GeomLinerange"
      r <- .hb_plot(f, type = "hte", covariate = cv)
      bar <- .hb_layer(r$val, geom, c("ymin", "ymax"))
      expect_equal(bar$ymin, want$lower, tolerance = 1e-10, info = paste(nm, cv))
      expect_equal(bar$ymax, want$upper, tolerance = 1e-10, info = paste(nm, cv))
      expect_length(r$msg, 1L)
      expect_match(paste(r$msg, collapse = " "), "descriptive")
      expect_match(paste(r$msg, collapse = " "), "keep.sims = TRUE", fixed = TRUE)
      expect_identical(r$wrn, character(0))
      .hb_expect_quiet(.hb_plot(f, type = "hte", covariate = cv,
                                hte.band = "cell"), paste(nm, cv))
    }
  }
})

## -- the other forms of the plot stay as they are --------------------------------

test_that("pretreatment = TRUE keeps the interval of independent cells, quietly", {
  for (f in list(.hb_case, .hb_fit(.hb_d, se = FALSE))) {
    pre <- !is.na(f$T.on) & f$T.on <= 0 & f$T.on > -3
    want <- .hb_cell(.hb_mat(f, "X1")[pre], f$eff[pre])
    r <- .hb_plot(f, type = "hte", covariate = "X1", pretreatment = TRUE)
    .hb_expect_quiet(r)
    got <- .hb_layer(r$val, "GeomRibbon", c("x", "ymin", "ymax"))
    expect_equal(got$x, want$x, tolerance = 1e-10)
    expect_equal(got$ymin, want$lower, tolerance = 1e-10)
    expect_equal(got$ymax, want$upper, tolerance = 1e-10)
  }
})

test_that("loess.fit = FALSE draws the cells without a band, quietly", {
  for (f in list(.hb_case, .hb_fit(.hb_d, se = FALSE))) {
    z <- .hb_cells(f, .hb_mat(f, "X1"))
    ok <- is.finite(z$y)
    r <- .hb_plot(f, type = "hte", covariate = "X1", loess.fit = FALSE)
    .hb_expect_quiet(r)
    got <- .hb_layer(r$val, "GeomPoint", c("x", "y"))
    o <- order(z$x[ok])
    expect_equal(got$x, z$x[ok][o], tolerance = 1e-10)
    expect_equal(got$y, z$y[ok][o], tolerance = 1e-10)
    expect_false("GeomRibbon" %in% vapply(r$val$layers, function(l) {
      class(l$geom)[1]
    }, ""))
  }
})

test_that("cm = TRUE keeps the interval of independent cells, quietly", {
  f <- .hb_fit(.hb_d, nboots = 4, cm = TRUE)
  expect_false(is.null(f$eff.boot))
  pts <- .hb_plot(f, type = "hte", covariate = "X1", cm = TRUE, loess.fit = FALSE)
  .hb_expect_quiet(pts)
  pts <- .hb_layer(pts$val, "GeomPoint", c("x", "y"))
  want <- .hb_cell(pts$x, pts$y)
  r <- .hb_plot(f, type = "hte", covariate = "X1", cm = TRUE)
  .hb_expect_quiet(r)
  got <- .hb_layer(r$val, "GeomRibbon", c("ymin", "ymax"))
  expect_equal(got$ymin, want$lower, tolerance = 1e-10)
  expect_equal(got$ymax, want$upper, tolerance = 1e-10)
})

test_that("a conformal fit keeps the interval of independent cells, quietly", {
  f <- suppressMessages(fect(Y ~ D + X1 + X2, data = .hb_full,
                             index = c("id", "time"), method = "gsynth",
                             force = "two-way", r = 0, CV = FALSE, se = TRUE,
                             vartype = "conformal", parallel = FALSE))
  f <- .hb_with_x(f, .hb_full)
  for (cv in c("X1", "X2")) {
    z <- .hb_cells(f, .hb_mat(f, cv, .hb_full))
    want <- .hb_cell(z$x, z$y)
    r <- .hb_plot(f, type = "hte", covariate = cv)
    .hb_expect_quiet(r, cv)
    got <- .hb_layer(r$val, if (cv == "X1") "GeomRibbon" else "GeomLinerange",
                     c("ymin", "ymax"))
    expect_equal(got$ymin, want$lower, tolerance = 1e-10, info = cv)
    expect_equal(got$ymax, want$upper, tolerance = 1e-10, info = cv)
  }
})
