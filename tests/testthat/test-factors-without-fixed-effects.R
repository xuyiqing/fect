## Factor models without unit and period effects (`force = "none"`, r >= 1):
##   Y = c + X b + F L' + e
## The constant c, the coefficients b, the factors F and the loadings L are
## fitted together by least squares on the cells the method uses (a probit
## model: by maximum likelihood). Earlier versions took the mean out first and
## fitted the factors to the rest, which is not least squares when factors and
## loadings have means other than zero.
##
## Every expected value is computed here from the simulated data: a singular
## value decomposition with a search over c for complete matrices, and a
## general-purpose minimiser over all parameters otherwise. No number is copied
## from the package. Self-contained: helpers are prefixed .ff_.

## Period-by-unit matrices. The first `treated` units are treated in the last
## 3 to 5 periods, with effect 1. Factors and loadings have mean `mean`.
.ff_panel <- function(seed, N = 24, TT = 14, treated = 5, r = 1, mean = 1, constant = 5,
                      noise = 0.4, missing = 0, x = FALSE, additive = FALSE) {
  set.seed(seed)
  cells <- function(...) matrix(rnorm(TT * N, ...), TT)
  Y <- constant + matrix(rnorm(TT * r, mean), TT) %*% t(matrix(rnorm(N * r, mean), N))
  if (additive) Y <- constant + outer(rnorm(TT), rnorm(N), "+")
  X <- if (x) cells(1)
  if (x) Y <- Y + 0.7 * X
  start <- TT - 5 + rep(1:3, length.out = N)
  D <- outer(1:TT, 1:N, function(t, i) as.numeric(i <= treated & t > start[i]))
  Y <- Y + D + noise * cells()
  if (missing > 0) Y[sample(which(D == 0), missing)] <- NA
  list(Y = Y, D = D, X = X, W = matrix(runif(N, 0.4, 2), TT, N, byrow = TRUE), treated = treated)
}

.ff_data <- function(p) {
  d <- data.frame(id = c(col(p$Y)), time = c(row(p$Y)), Y = c(p$Y), D = c(p$D), w = c(p$W))
  if (!is.null(p$X)) d$x <- c(p$X)
  d[!is.na(d$Y), ]
}

.ff_fect <- function(p, method = "ife", r = 1, tol = 1e-9, force = "none", d = .ff_data(p), ...) {
  fect(data = d, Y = "Y", D = "D", X = if (!is.null(p$X)) "x", index = c("id", "time"),
       method = method, force = force, r = r, tol = tol, CV = FALSE, se = FALSE, parallel = FALSE, ...)
}

## Complete matrix: for a given c the best factors leave the squared singular
## values beyond the r-th. Search over c on a grid, then between its neighbours.
.ff_complete <- function(Y, r) {
  left <- function(c) sum(svd(Y - c, 0, 0)$d[-(1:r)]^2)
  grid <- mean(Y) + sd(Y) * seq(-12, 12, by = 0.25)
  k <- which.min(vapply(grid, left, 0))
  c <- optimize(left, grid[k] + c(-1, 1) * 0.25 * sd(Y), tol = 1e-10)$minimum
  s <- svd(Y - c, r, r)
  list(c = c, ssr = left(c), F = s$u, fit = c + s$u %*% (s$d[1:r] * t(s$v)))
}

## Any set of cells `use`: minimise over c, b, F and L at once with exact
## derivatives, from several values of c; keep the best.
.ff_minimise <- function(Y, use, r, X = NULL, W = 1, probit = FALSE) {
  TT <- nrow(Y); N <- ncol(Y); k <- length(X) > 0
  Y[!use] <- 0
  take <- function(q) list(b = if (k) q[2], F = matrix(q[1 + k + 1:(TT * r)], TT),
                           L = matrix(q[1 + k + TT * r + 1:(N * r)], N))
  index <- function(q) {
    z <- take(q)
    q[1] + (if (k) z$b * X else 0) + z$F %*% t(z$L)
  }
  side <- 2 * Y - 1
  loss <- function(q) {
    e <- index(q)
    if (probit) -sum(pnorm(side * e, log.p = TRUE)[use]) else sum((W * (Y - e)^2)[use]) / 2
  }
  slope <- function(q) {
    e <- index(q); z <- take(q)
    u <- if (probit) side * exp(dnorm(e, log = TRUE) - pnorm(side * e, log.p = TRUE)) else W * (Y - e)
    u <- u * use
    -c(sum(u), if (k) sum(u * X), u %*% z$L, crossprod(u, z$F))
  }
  m <- mean(Y[use]); s <- if (probit) 0.5 else sd(Y[use])
  if (probit) m <- 0
  fits <- lapply(m + s * c(0, -1.5, 1.5), function(c0) {
    v <- svd(ifelse(use, (if (probit) side else Y) - c0, 0), r, r)
    root <- sqrt(v$d[1:r])
    optim(c(c0, if (k) 0, t(t(v$u) * root), t(t(v$v) * root)), loss, slope, method = "BFGS",
          control = list(maxit = 3000, reltol = 1e-15))
  })
  best <- fits[[which.min(vapply(fits, `[[`, 0, "value"))]]
  list(c = best$par[1], b = take(best$par)$b, F = take(best$par)$F, fit = index(best$par),
       value = best$value * (if (probit) 1 else 2))
}

## Treated units with factors from the untreated units: loadings by least
## squares in the unit's own untreated periods, after c and X b are taken out.
.ff_treated <- function(p, ref) {
  rest <- p$Y - ref$c - (if (is.null(p$X)) 0 else ref$b * p$X)
  vapply(seq_len(p$treated), function(i) {
    o <- which(p$D[, i] == 0 & !is.na(p$Y[, i]))
    drop(ref$F %*% qr.coef(qr(ref$F[o, , drop = FALSE]), rest[o, i])) + p$Y[, i] - rest[, i]
  }, numeric(nrow(p$Y)))
}

.ff_att <- function(p, fit) mean((p$Y - fit)[p$D == 1])

test_that("complete untreated units: constant and factors are the least-squares fit", {
  skip_on_cran()
  for (r in 1:2) {
    p <- .ff_panel(10 + r, r = r)
    tr <- seq_len(p$treated)
    ref <- .ff_complete(p$Y[, -tr], r)
    for (method in c("gsynth", "ife")) {
      f <- .ff_fect(p, method, r = r, time.component.from = "nevertreated")
      info <- paste(method, "r =", r)
      expect_equal(c(f$mu), ref$c, tolerance = 1e-6, info = info)
      expect_equal(sum((p$Y - f$Y.ct)[, -tr]^2), ref$ssr, tolerance = 1e-9, info = info)
      expect_equal(f$att.avg, .ff_att(p, cbind(.ff_treated(p, ref), ref$fit)), tolerance = 1e-6, info = info)
    }
  }
})

test_that("treated and missing cells: the fit is the least-squares fit of the other cells", {
  skip_on_cran()
  for (case in list(list(r = 1, missing = 0, x = FALSE), list(r = 1, missing = 25, x = TRUE),
                    list(r = 2, missing = 10, x = FALSE))) {
    p <- do.call(.ff_panel, c(list(seed = 21, N = 30, TT = 18), case))
    use <- p$D == 0 & !is.na(p$Y)
    f <- .ff_fect(p, r = case$r)
    info <- paste("r =", case$r, "missing =", case$missing)
    e <- ifelse(use, p$Y - f$Y.ct.full, 0)
    size <- sd(p$Y[use])
    ## conditions for a minimum
    expect_lt(abs(sum(e)) / sum(use) / size, 1e-7, label = paste("mean residual,", info))
    expect_lt(max(abs(crossprod(e, f$factor))) / sqrt(sum(f$factor^2)) / size, 1e-6,
              label = paste("residuals times factors,", info))
    expect_lt(max(abs(e %*% f$lambda)) / sqrt(sum(f$lambda^2)) / size, 1e-6,
              label = paste("residuals times loadings,", info))
    ref <- .ff_minimise(p$Y, use, case$r, p$X)
    expect_equal(sum(e^2), ref$value, tolerance = 1e-8, info = info)
    expect_equal(c(f$mu), ref$c, tolerance = 1e-4, info = info)
    expect_equal(f$att.avg, .ff_att(p, ref$fit), tolerance = 1e-4, info = info)
    if (case$x) expect_equal(c(f$beta), ref$b, tolerance = 1e-5, info = info)
  }
})

test_that("missing cells and a covariate, factors from the untreated units only", {
  skip_on_cran()
  p <- .ff_panel(31, N = 30, TT = 18, missing = 25, x = TRUE)
  tr <- seq_len(p$treated)
  use <- !is.na(p$Y[, -tr])
  ref <- .ff_minimise(p$Y[, -tr], use, 1, p$X[, -tr])
  f <- .ff_fect(p, "gsynth")
  expect_equal(c(f$mu), ref$c, tolerance = 1e-5)
  expect_equal(c(f$beta), ref$b, tolerance = 1e-6)
  expect_equal(f$att.avg, .ff_att(p, cbind(.ff_treated(p, ref), ref$fit)), tolerance = 1e-5)
})

test_that("weights: the weighted sum of squares is minimised", {
  skip_on_cran()
  p <- .ff_panel(41, missing = 12)
  use <- p$D == 0 & !is.na(p$Y)
  ref <- .ff_minimise(p$Y, use, 1, W = p$W)
  f <- .ff_fect(p, W = "w")
  expect_equal(sum((p$W * (p$Y - f$Y.ct.full)^2)[use]), ref$value, tolerance = 1e-8)
  expect_equal(c(f$mu), ref$c, tolerance = 1e-4)
  expect_equal(p$Y[p$D == 1] - f$Y.ct.full[p$D == 1], (p$Y - ref$fit)[p$D == 1], tolerance = 1e-4)
})

test_that("interFE fits the constant and the factors together", {
  skip_on_cran()
  p <- .ff_panel(51, treated = 0, missing = 20, x = TRUE)
  use <- !is.na(p$Y)
  ref <- .ff_minimise(p$Y, use, 1, p$X)
  f <- interFE(data = .ff_data(p), Y = "Y", X = "x", index = c("id", "time"), r = 1,
               force = "none", se = FALSE, tol = 1e-9)
  fit <- c(f$mu) + c(f$beta) * p$X + f$factor %*% t(f$lambda)
  expect_equal(sum((p$Y - fit)[use]^2), ref$value, tolerance = 1e-8)
  expect_equal(c(f$mu), ref$c, tolerance = 1e-5)
  expect_equal(c(f$beta), ref$b, tolerance = 1e-6)
})

test_that("a probit model with factors reaches the maximum of the likelihood", {
  skip_on_cran()
  ## strong factors and 60 x 60 cells: in many smaller panels the likelihood has
  ## no maximum, because one factor value can fit a whole period perfectly
  set.seed(1)
  n <- 60
  D <- outer(1:n, 1:n, function(t, i) as.numeric(i <= 6 & t > n - 5))
  index <- 0.1 + (0.4 + runif(n, -1.6, 1.6)) %o% (0.4 + runif(n, -1.6, 1.6)) + 0.4 * D
  p <- list(Y = (index + rnorm(n^2) > 0) + 0, D = D, W = matrix(1, n, n))
  ref <- .ff_minimise(p$Y, D == 0, 1, probit = TRUE)
  expect_lt(max(abs(ref$fit)), 20)
  f <- .ff_fect(p, tol = 1e-7, binary = TRUE)
  e <- c(f$mu) + f$factor %*% t(f$lambda)
  got <- -sum(pnorm((2 * p$Y - 1) * e, log.p = TRUE)[D == 0])
  expect_lt(got - ref$value, 0.1)
  expect_lt(abs(c(f$mu) - ref$c), 0.005)
  expect_lt(abs(f$att.avg - .ff_att(p, pnorm(ref$fit))), 0.002)
})

test_that("shift, scale and order of the data", {
  skip_on_cran()
  p <- .ff_panel(71, r = 2, missing = 10)
  d <- .ff_data(p)
  size <- sd(d$Y)
  for (method in c("ife", "gsynth")) {
    f <- .ff_fect(p, method, r = 2)
    for (add in c(1000, -1e6)) {
      g <- .ff_fect(p, method, r = 2, d = transform(d, Y = Y + add))
      expect_lt(max(abs(g$eff - f$eff), na.rm = TRUE) / size, 1e-7, label = paste(method, "add", add))
      expect_lt(abs(g$mu - f$mu - add) / size, 1e-7, label = paste(method, "constant, add", add))
    }
    for (times in c(-1, 1e-6, 1e8)) {
      g <- .ff_fect(p, method, r = 2, d = transform(d, Y = Y * times))
      expect_equal(g$eff / times, f$eff, tolerance = 1e-7, info = paste(method, "times", times))
      expect_equal(c(g$mu) / times, c(f$mu), tolerance = 1e-7, info = paste(method, "times", times))
    }
    g <- .ff_fect(p, method, r = 2, d = transform(d, id = 100 - id)[rev(seq_len(nrow(d))), ])
    expect_equal(g$att.avg, f$att.avg, tolerance = 1e-7, info = method)
  }
})

test_that("with unit and period effects in the data one factor does what two-way effects do", {
  skip_on_cran()
  for (seed in 81:83) {
    p <- .ff_panel(seed, noise = 0, additive = TRUE, missing = 8 * (seed - 81))
    ## the additive prediction, by regression on the untreated cells
    d <- .ff_data(p)
    m <- lm(Y ~ factor(id) + factor(time), d[d$D == 0, ])
    want <- mean((d$Y - predict(m, d))[d$D == 1])
    for (method in c("ife", "gsynth")) {
      expect_no_warning(f <- .ff_fect(p, method, tol = 1e-5))
      expect_lt(abs(f$att.avg - want) / sd(d$Y), 1e-3, label = paste(method, "distance to two-way, seed", seed))
    }
  }
})

test_that("constant, covariate part and factor part add up to the fitted values", {
  skip_on_cran()
  p <- .ff_panel(91, r = 2, x = TRUE)
  tr <- seq_len(p$treated)
  f <- .ff_fect(p, r = 2)
  expect_equal(unname(f$Y.ct.full), c(f$mu) + c(f$beta) * p$X + unname(f$factor %*% t(f$lambda)),
               tolerance = 1e-10)
  for (bound in c("none", "simplex")) {
    f <- .ff_fect(p, "gsynth", r = 2, loading.bound = bound)
    expect_equal(unname(f$Y.ct.full[, tr]),
                 c(f$mu) + c(f$beta) * p$X[, tr] + unname(f$factor %*% t(f$lambda.tr)),
                 tolerance = 1e-10, info = bound)
    expect_equal(unname(f$Y.ct.full[, -tr]),
                 c(f$mu) + c(f$beta) * p$X[, -tr] + unname(f$factor %*% t(f$lambda.co)),
                 tolerance = 1e-10, info = bound)
  }
})

test_that("cross-validation: a constant added to the outcome changes no score", {
  skip_on_cran()
  p <- .ff_panel(101, N = 20, TT = 13, treated = 3, constant = 0)
  d <- .ff_data(p)
  cv <- function(d, method, how) {
    fect(Y ~ D, data = d, index = c("id", "time"), method = method, force = "none",
         time.component.from = "nevertreated", r = c(0, 2), CV = TRUE, cv.method = how,
         se = FALSE, parallel = FALSE, seed = 1)
  }
  for (method in c("gsynth", "cfe")) for (how in c("loo", "treated_units")) {
    a <- suppressMessages(cv(d, method, how))
    b <- suppressMessages(cv(transform(d, Y = Y + 1000), method, how))
    info <- paste(method, how)
    expect_equal(b$CV.out[, "MSPE"], a$CV.out[, "MSPE"], tolerance = 1e-6, info = info)
    expect_equal(b$r.cv, a$r.cv, info = info)
    if (method == "gsynth" && how == "loo") {
      ## leave out one untreated period of a treated unit at a time
      by.hand <- vapply(1:2, function(r) {
        ref <- .ff_complete(p$Y[, -(1:3)], r)
        mean(unlist(lapply(1:3, function(i) {
          o <- which(p$D[, i] == 0)
          y <- p$Y[, i] - ref$c
          vapply(o, function(t) {
            q <- setdiff(o, t)
            y[t] - sum(ref$F[t, ] * qr.coef(qr(ref$F[q, , drop = FALSE]), y[q]))
          }, 0)
        }))^2)
      }, 0)
      expect_equal(unname(a$CV.out[2:3, "MSPE"]), by.hand, tolerance = 5e-3)
    }
  }
})

test_that("inference: the jackknife refits constant and factors; every kind keeps the estimate", {
  skip_on_cran()
  p <- .ff_panel(111, N = 14, TT = 12, treated = 4)
  d <- .ff_data(p)
  f <- suppressMessages(fect(Y ~ D, data = d, index = c("id", "time"), method = "gsynth", force = "none",
                             r = 1, CV = FALSE, se = TRUE, vartype = "jackknife", parallel = FALSE))
  one <- function(out) {
    q <- p
    q$Y <- p$Y[, -out]; q$D <- p$D[, -out]
    q$treated <- p$treated - (out <= p$treated)
    ref <- .ff_complete(q$Y[, -seq_len(q$treated)], 1)
    .ff_att(q, cbind(.ff_treated(q, ref), ref$fit))
  }
  z <- vapply(1:14, one, 0)
  expect_equal(unname(f$est.avg[1, "S.E."]), sqrt(13 / 14 * sum((z - mean(z))^2)), tolerance = 1e-5)
  ## the other kinds of inference report the same estimate
  ref <- .ff_complete(p$Y[, -(1:4)], 1)
  want <- .ff_att(p, cbind(.ff_treated(p, ref), ref$fit))
  for (kind in c("bootstrap", "parametric", "conformal")) {
    f <- suppressMessages(fect(Y ~ D, data = d, index = c("id", "time"), method = "gsynth", force = "none",
                               r = 1, CV = FALSE, se = TRUE, vartype = kind, nboots = 10, seed = 1,
                               parallel = FALSE))
    expect_equal(unname(f$est.avg[1, 1]), want, tolerance = 1e-6, info = kind)
  }
})

test_that("covariate plot with cm = TRUE: both models count with all their parts", {
  skip_on_cran()
  ## the curve at m: treated cells, model of the treated cells minus model of
  ## the untreated cells, each with the covariate set to m
  shown <- function(f) {
    layers <- ggplot2::ggplot_build(plot(f, type = "hte", covariate = "x", cm = TRUE))$data
    layers <- Filter(function(z) all(c("x", "y") %in% names(z)) && nrow(z) > 1, layers)
    z <- unique(data.frame(x = as.numeric(layers[[1]]$x), y = layers[[1]]$y))
    z[order(z$x), ]
  }
  by.hand <- function(f, p, at) {
    on <- p$D == 1
    slope <- c(f$est.cm$beta) - c(f$est$beta)
    vapply(at, function(m) mean((f$est.cm$fit - f$est$fit)[on] + (m - p$X[on]) * slope), 0)
  }
  p <- list(W = matrix(1, 24, 40))
  p$D <- outer(1:24, 1:40, function(t, i) as.numeric(i <= 16 & t > 12))
  set.seed(122)
  base <- 5 + outer(rnorm(24), rnorm(40), "+") + matrix(rnorm(960, sd = 0.1), 24)
  p$X <- matrix(rbinom(960, 1, 0.5), 24)
  p$Y <- base + 0.7 * p$X + (2 + p$X) * p$D
  for (case in list(c("ife", "none"), c("ife", "two-way"), c("fe", "two-way"))) {
    f <- .ff_fect(p, case[1], r = if (case[1] == "fe") 0 else 1, tol = 1e-5, force = case[2], cm = TRUE)
    got <- shown(f)$y
    info <- paste(case, collapse = " ")
    expect_equal(got, by.hand(f, p, 0:1), tolerance = 1e-8, info = info)
    ## true effects: 2 at x = 0 and 3 at x = 1
    expect_lt(max(abs(got - c(2, 3))), 0.12, label = paste("distance to the true effects,", info))
  }
  p$X <- matrix(rnorm(960), 24)
  p$Y <- base + 0.7 * p$X + (2 + p$X) * p$D
  f <- .ff_fect(p, tol = 1e-5, cm = TRUE)
  got <- shown(f)
  expect_gt(nrow(got), 10)
  expect_equal(got$y, by.hand(f, p, got$x), tolerance = 1e-8)
})

test_that("two factors, data with unit and period effects only: the ATT is the true effect", {
  skip_on_cran()
  set.seed(5)
  N <- 20; TT <- 15
  start <- rep(c(11, 12, 13), length.out = N)
  D <- outer(1:TT, 1:N, function(t, i) as.numeric(i <= 3 & t > start[i]))
  Y <- 10 + outer(rnorm(TT), rnorm(N), "+") + D
  d <- data.frame(id = c(col(Y)), time = c(row(Y)), Y = c(Y), D = c(D))
  f <- fect(Y ~ D, data = d, index = c("id", "time"), method = "ife", force = "none", r = 2,
            CV = FALSE, se = FALSE, parallel = FALSE)
  expect_equal(f$att.avg, 1, tolerance = 1e-3)
})

test_that("two factors where one is enough: the fit converges and the ATT is near the true effect", {
  skip_on_cran()
  set.seed(30)
  N <- 40; TT <- 20
  start <- sample(13:16, N, TRUE)
  D <- outer(1:TT, 1:N, function(t, i) as.numeric(i <= 8 & t > start[i]))
  Y <- 5 + rnorm(TT, 1) %o% rnorm(N, 1) + D + matrix(rnorm(N * TT, sd = 0.1), TT)
  use <- D == 0
  ## the mean of the untreated cells first, then two factors by EM
  m <- mean(Y[use]); A <- ifelse(use, Y - m, 0)
  for (k in 1:5000) { s <- svd(A, 2, 2); P <- s$u %*% (s$d[1:2] * t(s$v)); A[!use] <- P[!use] }
  d <- data.frame(id = c(col(Y)), time = c(row(Y)), Y = c(Y), D = c(D))
  expect_no_warning(f <- fect(Y ~ D, data = d, index = c("id", "time"), method = "ife", force = "none",
                              r = 2, CV = FALSE, se = FALSE, parallel = FALSE))
  expect_lt(abs(f$att.avg - 1), 0.1)
})

test_that("weighted fits, two factors, data with unit and period effects: the ATT is the true effect", {
  skip_on_cran()
  N <- 20; TT <- 15
  start <- rep(c(11, 12, 13), length.out = N)
  D <- outer(1:TT, 1:N, function(t, i) as.numeric(i <= 3 & t > start[i]))
  for (seed in c(2, 5, 26, 35, 40)) {
    set.seed(seed)
    Y <- 10 + outer(rnorm(TT), rnorm(N), "+") + D + matrix(rnorm(N * TT, sd = 1e-4), TT)
    d <- data.frame(id = c(col(Y)), time = c(row(Y)), Y = c(Y), D = c(D))
    ## weights between 0.5 and 1, one for each unit or one for each cell
    for (by in c("unit", "cell")) {
      d$w <- if (by == "unit") runif(N, 0.5, 1)[d$id] else runif(N * TT, 0.5, 1)
      f <- fect(Y ~ D, data = d, W = "w", index = c("id", "time"), method = "ife", force = "none", r = 2,
                CV = FALSE, se = FALSE, parallel = FALSE)
      info <- paste("seed", seed, "weights by", by)
      expect_equal(f$att.avg, 1, tolerance = 2e-3, info = info)
      ## and so is the effect in every treated cell
      expect_lt(max(abs((Y - f$Y.ct.full)[D == 1] - 1)), 5e-3, label = paste("largest error of a cell,", info))
    }
  }
})
