## Never-treated units as the comparison group, with an extra effect of groups: the fit of the
## never-treated units is least squares, whatever groups the treated units are in.

test_that("the control fit is least squares when treated units are in groups of their own", {
  skip_on_cran()
  set.seed(1); N <- 16; TT <- 8
  d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N))
  d$D <- as.integer(d$id <= 6 & d$time >= 7)
  d$X1 <- rnorm(nrow(d)); a <- rnorm(N); x <- rnorm(TT); e <- rnorm(nrow(d), sd = 0.5)
  for (own in c(FALSE, TRUE)) for (covariate in c(FALSE, TRUE)) {
    ## unit 7, never treated, changes group in period 5
    d$grp <- d$id %% 2; d$grp[d$id == 7 & d$time > 4] <- 0
    if (own) d$grp[d$id <= 6] <- 10 + d$grp[d$id <= 6]
    d$Y <- a[d$id] + x[d$time] + 2 * (d$grp %% 10) + 1.5 * d$X1 + 2 * d$D + e
    co <- d$id > 6
    m <- lm(if (covariate) Y ~ factor(time) + factor(id) + factor(grp) + X1 else
      Y ~ factor(time) + factor(id) + factor(grp), d[co, ])
    f <- suppressMessages(fect::fect(
      if (covariate) Y ~ D + X1 else Y ~ D, data = d, index = c("id", "time", "grp"), method = "cfe",
      r = 0, CV = FALSE, min.T0 = 1, time.component.from = "nevertreated", tol = 1e-9,
      max.iteration = 20000, parallel = FALSE))
    fit <- f$Y.ct[cbind(match(d$time, f$rawtime), match(d$id, f$id))]
    lab <- paste(if (own) "own groups" else "shared groups", if (covariate) "with X1")
    expect_equal(fit[co], unname(fitted(m)), tolerance = 1e-6, label = paste(lab, "control fit"))
    ## no treated unit changes group: its own constant takes up its group's effect
    b <- coef(m); p <- b[paste0("factor(time)", d$time)]; p[is.na(p)] <- 0
    rest <- d$Y - p - (if (covariate) b[["X1"]] * d$X1 else 0); k <- !co & d$D == 0
    eff <- (rest - tapply(rest[k], d$id[k], mean)[as.character(d$id)])[d$D == 1]
    expect_equal(f$att.avg, mean(eff), tolerance = 1e-6, label = paste(lab, "ATT"))
  }
})
