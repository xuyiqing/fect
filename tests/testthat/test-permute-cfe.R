## Regression test: permute = TRUE with method = "cfe" stops. one.permu() has
## no cfe estimator. With the default time.component.from a cfe fit reports
## method "fe" or "ife" (R/cfe.R), which passed the check after the fit, and
## the permutation refits fitted plain FE: on a panel with region-by-period
## shocks, the permuted ATTs were identical to those of method = "fe" with the
## same seed, while the p-value compared them with the cfe estimate (found
## 2026-12-11). The never-treated cfe path reports "cfe" and already stopped.

skip_on_cran()

test_that("permute = TRUE stops for method = \"cfe\" (both time.component.from, and group.fe)", {
  d <- get(data("sim_gsynth", package = "fect", envir = environment()))
  d$region <- d$id %% 2
  d$regt <- d$region * 1000 + d$time
  pf <- function(...) {
    suppressWarnings(suppressMessages(
      fect::fect(Y ~ D, data = d, se = FALSE, parallel = FALSE, CV = FALSE,
                 permute = TRUE, nboots = 5, seed = 1, ...)
    ))
  }
  msg <- "permute = TRUE is implemented for method = \"fe\", \"ife\" and \"mc\", not \"cfe\""
  expect_error(pf(index = c("id", "time", "regt"), method = "cfe", r = 0),
               regexp = msg, fixed = TRUE)
  expect_error(pf(index = c("id", "time", "regt"), method = "cfe", r = 1),
               regexp = msg, fixed = TRUE)
  expect_error(pf(index = c("id", "time", "regt"), method = "cfe", r = 0,
                  time.component.from = "nevertreated"),
               regexp = msg, fixed = TRUE)
  ## group.fe routes method = "fe" to "cfe"
  expect_error(pf(index = c("id", "time"), method = "fe", group.fe = "region"),
               regexp = msg, fixed = TRUE)
})
