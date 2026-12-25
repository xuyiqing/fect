## ---------------------------------------------------------------
## Regression test: Y.ct.full populated at control positions on GSC.
##
## Pre-fix (HANDOFF 2026-04-25): On the GSC path
## (method = "ife" + time.component.from = "nevertreated"), Y.ct.full
## at id_co positions was set via `Y.co - residuals`, which leaves NA
## at any position where Y.co is NA. This blocks user-space rolling CV
## from scoring MSPE at masked control observations -- the channel
## that R/cv-rolling.R uses to evaluate held-out positions.
##
## Y.ct.full is the fitted value in every cell: the constant, the unit and
## time effects and the factor part, with the covariates at 0 where the
## outcome is missing (?fect). It used to hold the factor part alone at the
## control units.
##
## Tests:
##   1. fit$Y.ct.full[, fit$co] is the least squares fit of the never-treated
##      units, also at cells whose outcome is missing.
##   2. ATT.avg matches the unmodified-dev baseline (4.639593 on
##      simgsynth, set.seed(11), r=2, CV=FALSE, force="two-way").
## ---------------------------------------------------------------

test_that("GSC: Y.ct.full[, co] is the fitted value in every cell", {

  skip_on_cran()

  data("simgsynth", package = "fect", envir = environment())
  d <- simgsynth[order(simgsynth$id, simgsynth$time), ]
  gsc <- function(d, form = Y ~ D) suppressWarnings(suppressMessages(fect::fect(
    form, data = d, index = c("id", "time"), method = "ife", time.component.from = "nevertreated",
    r = 2, CV = FALSE, force = "two-way", se = FALSE, tol = 1e-9, max.iteration = 20000)))

  ## hide some outcomes of never-treated units
  never <- which(!d$id %in% d$id[d$D == 1])
  set.seed(11)
  hidden <- sample(never, 25)
  gap <- d
  gap$Y[hidden] <- NA

  for (case in c("complete", "gaps", "covariates")) {
    q <- if (case == "complete") d else gap
    x <- case == "covariates"
    fit <- gsc(q, if (x) Y ~ D + X1 + X2 else Y ~ D)
    v <- matrix(q$Y, length(fit$rawtime))[, fit$co]
    X <- lapply(if (x) c("X1", "X2") else character(0),
                function(n) matrix(q[[n]], length(fit$rawtime))[, fit$co])
    full <- fit$Y.ct.full[, fit$co, drop = FALSE]
    expect_equal(dim(full), dim(v))
    expect_false(anyNA(full))
    miss <- is.na(v)
    expect_equal(sum(miss), if (case == "complete") 0L else 25L)

    ## The sum of the reported parts, without covariates where Y is missing
    parts <- c(fit$mu) + outer(c(fit$xi), c(fit$alpha.co), "+") + fit$factor %*% t(fit$lambda.co)
    for (k in seq_along(X)) parts <- parts + fit$beta[k] * X[[k]] * !miss
    expect_equal(full, parts, tolerance = 1e-8, ignore_attr = TRUE, label = case)

    ## Least squares: the residuals of the observed outcomes have no part along
    ## the unit effects, the time effects, the factors, the loadings or X
    e <- ifelse(miss, 0, v - full)
    expect_lt(max(abs(c(rowSums(e), colSums(e)))), 1e-4)
    expect_lt(max(abs(crossprod(e, fit$factor))), 1e-4)
    expect_lt(max(abs(e %*% fit$lambda.co)), 1e-4)
    for (k in seq_along(X)) expect_lt(abs(sum(e * X[[k]])), 1e-4)
  }
})

test_that("GSC ATT.avg unchanged after Stage 2 patch (simgsynth anchor)", {

  skip_on_cran()

  if (!exists("simgsynth", inherits = TRUE)) {
    suppressWarnings(try(utils::data("simgsynth", package = "fect"),
                         silent = TRUE))
  }
  skip_if_not(exists("simgsynth", inherits = TRUE),
              "simgsynth dataset not available")

  set.seed(11)
  fit <- suppressWarnings(suppressMessages(
    fect::fect(
      Y ~ D,
      data      = simgsynth,
      index     = c("id", "time"),
      method    = "ife",
      time.component.from = "nevertreated",
      r         = 2,
      CV        = FALSE,
      force     = "two-way",
      se        = FALSE
    )
  ))

  ## Anchor: 4.639593 on unmodified dev, set.seed(11), simgsynth.
  expect_equal(fit$att.avg, 4.639593, tolerance = 1e-5)
})
