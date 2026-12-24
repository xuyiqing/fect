## v2.5.1: the bootstrap redraw loops stop after a fixed number of tries
## instead of running forever on a sparse panel.

test_that("the redraw counter stops with a classed error after max.tries", {
  tick <- fect:::.fect_redraw_guard(max.tries = 3L)
  expect_silent(for (i in 1:3) tick())
  expect_error(tick(), class = "fect_redraw_error")
})

test_that("bootstrap on a panel no resample can cover ends with an error", {
  skip_on_cran()
  ## `windows` holds the periods of each control unit; ten units are treated from
  ## period `start` on.
  panel <- function(windows, start = 21) {
    last <- max(unlist(windows))
    rows <- lapply(seq_along(windows), function(u) data.frame(id = u, time = windows[[u]], D = 0L))
    for (u in length(windows) + 1:10) {
      rows[[u]] <- data.frame(id = u, time = 1:last, D = as.integer(1:last >= start))
    }
    d <- do.call(rbind, rows)
    set.seed(1)
    d$Y <- rnorm(nrow(d)) + d$D
    d
  }
  fit <- function(d, ...) {
    suppressWarnings(suppressMessages(fect(Y ~ D, data = d, index = c("id", "time"),
      method = "fe", se = TRUE, nboots = 20, parallel = FALSE, min.T0 = 1, ...)))
  }
  t0 <- Sys.time()
  ## 36 of 40 control units are observed in 5 of the periods 21-200 and in no other: no
  ## control unit is seen both before and after the start of treatment, so no effect has
  ## a counterfactual.
  d <- panel(lapply(1:40, function(u) ((u - 1) * 5 + 1):(u * 5)))
  expect_error(fit(d), "No treated observation in the data has a counterfactual")
  ## 200 control units in 100 pairs, each pair observed in three periods of which the last
  ## is the first of the next pair: every period is linked by two units, and a resample
  ## has a unit of every pair with probability near 1e-6.
  d <- panel(lapply(1:200, function(u) 2 * ((u + 1) %/% 2) + -1:1))
  expect_error(fit(d), class = "fect_redraw_error")
  ## ten control units, each linked to the next by one period: every effect rests on one
  ## unit, so there are estimates and no standard errors
  d <- panel(lapply(1:10, function(u) ((u - 1) * 5 + 1):min(u * 5 + 1, 50)), start = 11)
  f <- fit(d, tol = 1e-8, max.iteration = 20000)
  r <- lm(Y ~ factor(id) + factor(time), d[d$D == 0, ])
  gap <- d$Y[d$D == 1] - predict(r, d[d$D == 1, ])
  expect_equal(f$att.avg, mean(gap), tolerance = 1e-4)
  expect_equal(unname(f$att[f$time > 0]), as.numeric(tapply(gap, d$time[d$D == 1], mean)),
               tolerance = 1e-4)
  expect_true(all(is.na(f$est.avg[1, -1])))
  expect_true(all(is.na(f$est.att[f$time > 0, "S.E."])))
  expect_lt(as.numeric(Sys.time() - t0, units = "secs"), 60)
})
