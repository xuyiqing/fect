## fect 2.5.2: two fixes on the never-treated paths (issues #207 and #208,
## both reported by Jiye Shin).
##
## #207. When no never-treated unit had a missing cell, method = "gsynth" and
##       method = "ife" with time.component.from = "nevertreated" sent the
##       control fit to inter_fe(), which has no weight argument. `W` and
##       `W.est` then did not enter the model fit, with no message, while
##       cross-validation (which hides cells) scored the ranks with them.
##       Removing a single control cell switched the weights on.
## #208. With CV = TRUE, fect_cv() did not pass max.iteration to
##       fect_nevertreated(), whose own default is 1000. gsynth and
##       never-treated ife / cfe ignored the user's cap, and under the fect()
##       default of 5000 a fit stopped at 1000 rounds without the
##       convergence warning.

skip_on_cran()

## simgsynth: 5 treated units (treated from period 21), 45 never-treated
## units, 30 periods, no missing cell. Unit weights 1, 2 or 3.
.nt252_panel <- function() {
  data(simgsynth, package = "fect")
  d <- simgsynth
  d$w <- 1 + d$id %% 3
  d
}

.nt252_fit <- function(data, formula = Y ~ D + X1 + X2, ...) {
  args <- utils::modifyList(
    list(formula = formula, data = data, index = c("id", "time"),
         method = "gsynth", r = 2, CV = FALSE, se = FALSE, parallel = FALSE),
    list(...))
  suppressWarnings(suppressMessages(do.call(fect::fect, args)))
}

## fit and keep the warnings
.nt252_warn <- function(...) {
  w <- character(0)
  value <- withCallingHandlers(
    suppressMessages(fect::fect(...)),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    })
  list(value = value, warnings = w)
}

.nt252_controls <- function(d) unique(d$id[stats::ave(d$D, d$id, FUN = max) == 0])

## each control unit copied w times: least squares on these data is the
## weighted least squares on the original ones
.nt252_replicate <- function(d) {
  ctrl <- .nt252_controls(d)
  copies <- do.call(rbind, lapply(ctrl, function(i) {
    z <- d[d$id == i, ]
    do.call(rbind, lapply(seq_len(z$w[1]), function(k) {
      z$id <- 10000 + i * 10 + k
      z
    }))
  }))
  rbind(d[!d$id %in% ctrl, ], copies)
}


## -- #207  fit weights on a balanced control panel ------------------------

test_that("#207: W.est and W enter the gsynth and never-treated ife fits on balanced controls", {
  d <- .nt252_panel()
  expect_true(all(table(d$id) == length(unique(d$time))))  # no missing cell

  for (nt in list(list(method = "gsynth"),
                  list(method = "ife", time.component.from = "nevertreated"))) {
    u <- do.call(.nt252_fit, c(list(d), nt))
    w <- do.call(.nt252_fit, c(list(d, W.est = "w"), nt))
    expect_gt(abs(w$att.avg - u$att.avg), 1e-3)
    expect_gt(max(abs(w$eff - u$eff)), 1e-3)
    expect_gt(max(abs(w$beta - u$beta)), 1e-4)
  }

  u <- .nt252_fit(d)
  w.est <- .nt252_fit(d, W.est = "w")
  ## `W` sets both roles: the same model fit as W.est alone
  expect_identical(.nt252_fit(d, W = "w")$eff, w.est$eff)
  ## W.agg alone stays out of the model fit
  expect_identical(.nt252_fit(d, W.agg = "w")$eff, u$eff)
  ## the two never-treated spellings are one model
  expect_identical(
    .nt252_fit(d, W.est = "w", method = "ife", time.component.from = "nevertreated")$eff,
    w.est$eff)
})

test_that("#207: the weighted fit equals the fit with each control copied w times", {
  d <- .nt252_panel()
  w <- .nt252_fit(d, W.est = "w", tol = 1e-11)
  rep <- .nt252_fit(.nt252_replicate(d), tol = 1e-11)
  expect_equal(w$att.avg, rep$att.avg, tolerance = 1e-8)
  expect_equal(unname(w$att), unname(rep$att), tolerance = 1e-8)
  expect_equal(c(w$beta), c(rep$beta), tolerance = 1e-8)
  expect_equal(unname(w$eff[, w$tr]), unname(rep$eff[, rep$tr]), tolerance = 1e-8)
  ## and not the unweighted fit
  expect_gt(abs(w$att.avg - .nt252_fit(d, tol = 1e-11)$att.avg), 1e-3)
})

test_that("#207: with r = 0 the weighted fit is the weighted difference-in-differences", {
  d <- .nt252_panel()
  ctrl <- .nt252_controls(d)
  T0 <- min(d$time[d$D == 1]) - 1
  tr <- d[!d$id %in% ctrl, ]

  ## ATT from control period effects xi: each treated unit's post-treatment
  ## Y - xi, net of its own pre-treatment mean of Y - xi
  did <- function(xi) {
    tr$xi <- xi[as.character(tr$time)]
    mean(vapply(split(tr, tr$id), function(z) {
      pre <- z$time <= T0
      mean((z$Y - z$xi)[!pre]) - mean((z$Y - z$xi)[pre])
    }, numeric(1)))
  }

  ## unit weights: the period effects are the weighted control means
  co <- d[d$id %in% ctrl, ]
  xi <- tapply(co$Y * co$w, co$time, sum) / tapply(co$w, co$time, sum)
  fit <- .nt252_fit(d, formula = Y ~ D, r = 0, W.est = "w", tol = 1e-12)
  expect_equal(fit$att.avg, did(xi), tolerance = 1e-8)
  expect_gt(abs(fit$att.avg - .nt252_fit(d, formula = Y ~ D, r = 0)$att.avg), 1e-2)

  ## weights that vary within a unit: weighted two-way regression on controls
  set.seed(11)
  d$wt <- stats::runif(nrow(d), 0.5, 3)
  co <- d[d$id %in% ctrl, ]
  m <- stats::lm(Y ~ 0 + factor(time) + factor(id), data = co, weights = wt)
  periods <- sort(unique(co$time))
  xi <- stats::setNames(stats::coef(m)[paste0("factor(time)", periods)], periods)
  fit <- .nt252_fit(d, formula = Y ~ D, r = 0, W.est = "wt", tol = 1e-12)
  expect_equal(fit$att.avg, did(xi), tolerance = 1e-8)
})

test_that("#207: equal weights and W.agg-only fits are unchanged", {
  d <- .nt252_panel()
  d$w2 <- 2
  u <- .nt252_fit(d)
  e <- .nt252_fit(d, W.est = "w2")
  expect_identical(e$eff, u$eff)
  expect_identical(e$att.avg, u$att.avg)
  expect_identical(e$beta, u$beta)
  expect_identical(e$niter, u$niter)
})

test_that("#207: removing one control cell no longer switches the weights on", {
  d <- .nt252_panel()
  ctrl <- .nt252_controls(d)
  d1 <- d[!(d$id == ctrl[length(ctrl)] & d$time == 1), ]
  ## one cell of 1,350: the weighted estimate moves about as little as the
  ## unweighted one (before the fix it moved by 0.010, the unweighted by 0.001)
  move.w <- abs(.nt252_fit(d, W.est = "w")$att.avg - .nt252_fit(d1, W.est = "w")$att.avg)
  move.u <- abs(.nt252_fit(d)$att.avg - .nt252_fit(d1)$att.avg)
  expect_lt(move.w, 0.003)
  expect_lt(move.u, 0.003)
})

test_that("#207: with CV = TRUE the final fit is weighted too", {
  d <- .nt252_panel()
  cv <- .nt252_fit(d, CV = TRUE, r = c(0, 3), k = 3, seed = 1, W.est = "w")
  direct <- .nt252_fit(d, r = unname(cv$r.cv), W.est = "w")
  expect_equal(cv$att.avg, direct$att.avg, tolerance = 1e-10)
  expect_equal(cv$eff, direct$eff, tolerance = 1e-10)
  unweighted <- .nt252_fit(d, r = unname(cv$r.cv))
  expect_gt(abs(cv$att.avg - unweighted$att.avg), 1e-3)
})


## -- #208  max.iteration with CV = TRUE -----------------------------------

test_that("#208: max.iteration is respected with CV = TRUE on the never-treated paths", {
  data(simgsynth, package = "fect")
  base <- list(Y ~ D + X1 + X2, data = simgsynth, index = c("id", "time"),
               se = FALSE, parallel = FALSE, max.iteration = 3)
  paths <- list(
    gsynth = list(method = "gsynth"),
    ife.nt = list(method = "ife", time.component.from = "nevertreated"),
    cfe.nt = list(method = "cfe", time.component.from = "nevertreated")
  )
  for (nm in names(paths)) {
    cv <- do.call(.nt252_warn, c(base, paths[[nm]],
                                 list(CV = TRUE, r = c(0, 3), k = 3, seed = 1)))
    direct <- do.call(.nt252_warn, c(base, paths[[nm]],
                                     list(CV = FALSE, r = unname(cv$value$r.cv))))
    expect_gt(unname(cv$value$r.cv), 0)
    expect_lte(cv$value$niter, 4L)   # the cap, or one round past it (cfe)
    expect_identical(cv$value$niter, direct$value$niter, info = nm)
    expect_equal(cv$value$att.avg, direct$value$att.avg, tolerance = 1e-10, info = nm)
    expect_true(any(grepl("did not converge within max.iteration = 3", cv$warnings,
                          fixed = TRUE)), info = nm)
  }
})

test_that("#208: a cap above 1000 is used, and a fit that reaches it warns", {
  data(simgsynth, package = "fect")
  d <- simgsynth
  ctrl <- .nt252_controls(d)
  ## half of the control cells missing and two factors too many: a slow EM
  set.seed(42)
  d <- d[-which(d$id %in% ctrl & stats::runif(nrow(d)) < 0.5), ]
  args <- list(Y ~ D + X1 + X2, data = d, index = c("id", "time"), method = "gsynth",
               se = FALSE, parallel = FALSE, tol = 1e-8, max.iteration = 1200)
  cv <- do.call(.nt252_warn, c(args, list(CV = TRUE, r = c(4, 4), k = 2, seed = 1)))
  direct <- do.call(.nt252_warn, c(args, list(CV = FALSE, r = 4)))
  expect_identical(as.integer(direct$value$niter), 1201L)
  ## before the fix: 1001 rounds and no warning
  expect_identical(as.integer(cv$value$niter), 1201L)
  expect_equal(cv$value$att.avg, direct$value$att.avg, tolerance = 1e-10)
  expect_identical(sum(grepl("did not converge", cv$warnings)), 1L)
})
