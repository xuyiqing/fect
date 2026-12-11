## Regression test: with loo = TRUE, the cells of the tested pre-treatment
## period stay out of the first stage also when holding them out leaves some
## units with fewer than min.T0 untreated periods, so that fect drops those
## units. Before the fix the estimation indicator was rebuilt from the full one
## after the drop, the held-out cells went back into the fit, and the estimate
## for that period was an in-sample residual, pulled toward zero (found
## 2026-12-11 on a replication panel). Each estimate is compared with a refit
## written without fect.

## 12 units adopt in period 6: they have 5 untreated periods, and 4 once one is
## held out, so min.T0 = 5 drops them for event times -4..0 and keeps them
## (nothing of theirs is held out) for earlier ones. 12 more adopt later, 24 never.
loo_panel <- function(adopt.late = rep(12, 12)) {
  set.seed(7)
  TT <- 16
  adopt <- c(rep(6, 12), adopt.late, rep(Inf, 24))
  N <- length(adopt)
  f <- as.numeric(arima.sim(list(ar = 0.5), TT))
  l <- rnorm(N) + 0.8 * is.finite(adopt)
  a <- rnorm(N)
  d <- expand.grid(time = seq_len(TT), id = seq_len(N))
  d$adopt <- adopt[d$id]
  d$D <- as.integer(d$time >= d$adopt)
  d$ton <- ifelse(is.finite(d$adopt), d$time - d$adopt + 1, NA)
  d$state <- (d$id - 1) %/% 2 + 1
  d$Y <- a[d$id] + 0.1 * d$time + l[d$id] * f[d$time] + 2 * d$D +
    ifelse(is.na(d$ton), 0, 0.15 * d$ton) + rnorm(nrow(d), sd = 0.5)
  d
}

## the sample fect should use at event time kk: units with at least min.T0
## untreated periods left, and for the first stage their untreated cells only
loo_sample <- function(d, kk, min.T0 = 5) {
  use <- d$D == 0 & !(d$ton %in% kk)
  n0 <- tapply(use, d$id, sum)
  keep <- d$id %in% as.integer(names(n0)[n0 >= min.T0])
  list(fit = d[keep & use, ], held = d[keep & d$ton %in% kk, ],
       n.dropped = sum(n0 < min.T0))
}

loo_fit <- function(d, ..., tol = 1e-9) {
  suppressMessages(fect(Y ~ D, data = d, force = "two-way", CV = FALSE,
                        se = TRUE, nboots = 5, parallel = FALSE, loo = TRUE,
                        min.T0 = 5, tol = tol, max.iteration = 50000,
                        seed = 1, ...))
}

test_that("loo = TRUE holds the tested cells out when units are dropped (fe)", {
  d <- loo_panel()
  fit <- loo_fit(d, index = c("id", "time"), method = "fe")
  kk <- as.numeric(rownames(fit$pre.est.att))
  expect_equal(kk, -10:0)
  s <- lapply(kk, loo_sample, d = d)
  ## the panel has both kinds of periods
  expect_equal(vapply(s, `[[`, 0, "n.dropped"), ifelse(kk >= -4, 12, 0))
  refit <- vapply(s, function(x) {
    m <- lm(Y ~ factor(id) + factor(time), x$fit)
    mean(x$held$Y - predict(m, x$held))
  }, 0)
  expect_equal(unname(fit$pre.est.att[, "ATT"]), refit, tolerance = 1e-6)
  expect_equal(unname(fit$pre.est.att[, "count.on"]),
               vapply(s, function(x) nrow(x$held), 0L))
})

test_that("loo = TRUE holds the tested cells out when units are dropped (ife)", {
  d <- loo_panel()
  fit <- loo_fit(d, index = c("id", "time"), method = "ife", r = 1,
                 tol = 1e-7)
  ## two-way effects and one factor, missing cells imputed until convergence
  ife1 <- function(kk) {
    s <- loo_sample(d, kk)
    ids <- unique(s$fit$id)
    Y <- matrix(NA_real_, 16, length(ids))
    Y[cbind(s$fit$time, match(s$fit$id, ids))] <- s$fit$Y
    M <- matrix(mean(Y, na.rm = TRUE), nrow(Y), ncol(Y))
    for (it in 1:50000) {
      Z <- ifelse(is.na(Y), M, Y)
      A <- outer(rowMeans(Z), colMeans(Z), "+") - mean(Z)
      u <- svd(Z - A, 1, 1)
      M.new <- A + u$d[1] * u$u %*% t(u$v)
      done <- sqrt(sum((M.new - M)^2) / sum(M^2)) < 1e-10
      M <- M.new
      if (done) break
    }
    mean(s$held$Y - M[cbind(s$held$time, match(s$held$id, ids))])
  }
  ## -8 and -5: nobody dropped; -4, -2 and 0: 12 units dropped
  kk <- c(-8, -5, -4, -2, 0)
  expect_equal(unname(fit$pre.est.att[as.character(kk), "ATT"]),
               vapply(kk, ife1, 0), tolerance = 1e-4)
})

test_that("loo = TRUE with cl runs when units are dropped", {
  ## before the fix: "dim(X) must have a positive length"
  d <- loo_panel()
  fit <- loo_fit(d, index = c("id", "time"), method = "fe")
  fit.cl <- loo_fit(d, index = c("id", "time"), method = "fe", cl = "state")
  expect_equal(fit.cl$pre.est.att[, "ATT"], fit$pre.est.att[, "ATT"],
               tolerance = 1e-8)
  expect_true(all(is.finite(fit.cl$pre.est.att[, "S.E."])))
})

test_that("loo = TRUE keeps each unit's own extra fixed effects when units are dropped (cfe, nevertreated)", {
  ## region-by-time effects; regions are spread unevenly over the cohorts, so a
  ## unit that gets another unit's region gets the wrong counterfactual
  d <- loo_panel(adopt.late = rep(c(10, 13), each = 6))
  region <- c(rep(1:2, c(9, 3)), rep(1:2, c(4, 8)), rep(1:2, 12))
  shock <- matrix(c(sin(1:16), 2 * cos(1:16)), 16)
  d$Y <- d$Y + shock[cbind(d$time, region[d$id])]
  d$regt <- region[d$id] * 100 + d$time
  fit <- loo_fit(d, index = c("id", "time", "regt"), method = "cfe", r = 0,
                 time.component.from = "nevertreated")
  refit <- vapply(-4:0, function(kk) {
    s <- loo_sample(d, kk)
    ## the never-treated units' mean by region and period; then each treated
    ## unit's level from its remaining pre-treatment periods
    co <- s$fit[is.infinite(s$fit$adopt), ]
    m <- tapply(co$Y, co$regt, mean)
    tr <- s$fit[is.finite(s$fit$adopt), ]
    a <- tapply(tr$Y - m[as.character(tr$regt)], tr$id, mean)
    mean(s$held$Y - m[as.character(s$held$regt)] - a[as.character(s$held$id)])
  }, 0)
  expect_equal(unname(fit$pre.est.att[as.character(-4:0), "ATT"]), refit,
               tolerance = 1e-6)
})
