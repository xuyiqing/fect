## ---------------------------------------------------------------
## Twelve older bugs, fixed in 2.5.4:
##   1. fect_iden() after fect() dropped a covariate
##   2. the jackknife SE of the overall ATT when some treated cells have no
##      event time (units treated from the first period on that leave treatment)
##   3. covariate values of fits with normalize = TRUE, and the calendar plot
##      that selects cells by them
##   4. the covariate plot when an outcome is missing
##   5. estimand() when a leave-one-out refit failed
##   6. the calendar plot without its smooth line, return.data = TRUE
##   7. the reasons fect_carryover() gives when it cannot report a difference
##   8. the degrees of freedom of fect_iden()
##   9. log.att, aptt and imputed_outcomes() with a treated row without an outcome
##  10. n_cells counts the cells with an outcome
##  11. the calendar plot whose smooth line has two periods
##  12. fect_carryover() counts periods from the end of the spell, and says why
##      it has no difference to report
## Expected values are worked out here from the data and the effects stored in
## the fit. Rows are shuffled, ids are not 1..N and in no order, and periods are
## not 1..T, so that places in the fit are not places in the data.
## Self-contained: helpers are prefixed .ob_.
## ---------------------------------------------------------------

skip_on_cran()

## -- panels and helpers ---------------------------------------------------------

## A long panel from each unit's first treated period and first period after
## treatment (Inf: none). `ids` puts the units in another order than theirs.
.ob_long <- function(start, stop.at = rep(Inf, length(start)), TT,
                     ids = sample(1000:9999, length(start))) {
  N <- length(start)
  i <- rep(seq_len(N), each = TT)
  t <- rep(seq_len(TT), N)
  data.frame(i = i, t = t, id = ids[i], time = 1990 + 3 * t,
             D = as.integer(t >= start[i] & t < stop.at[i]),
             rel = ifelse(is.finite(start[i]), t - start[i] + 1, NA))
}

## 26 units, 12 periods, 14 units treated from the 6th, 7th or 8th period on.
## `rel` is the event time (1: first treated period). Covariates: X1 and Z are
## continuous and never near 0; X2 has eight values, X3 has the values 1 to 3, X4
## the values 2, 3, 5 and 7, B is 0 or 1; C is constant and U is constant within
## units, so fect() drops them. Some rows are missing. Y is complete; Yna lacks
## the outcome of nine treated and six pre-treatment rows, first treated periods
## included.
.ob_x2 <- c(0.43, 0.97, 1.7, 1.9, 3.3, 3.5, 3.7, 3.9)
.ob_panel <- function(seed = 4, N = 26, TT = 12) {
  set.seed(seed)
  start <- rep(Inf, N)
  start[sample(N, 14)] <- sample(rep(6:8, length.out = 14))
  d <- .ob_long(start, TT = TT)
  n <- nrow(d)
  d$X1 <- 5 + 0.5 * stats::rnorm(N)[d$i] + 0.6 * stats::rnorm(n)
  d$Z <- 30 + 4 * stats::rnorm(n)
  d$X2 <- sample(.ob_x2, n, replace = TRUE)
  d$X3 <- sample(1:3, n, replace = TRUE)
  d$X4 <- sample(c(2, 3, 5, 7), n, replace = TRUE)
  d$B <- sample(0:1, n, replace = TRUE)
  d$C <- 7
  d$U <- 10 * (d$i %% 4)
  d$Y <- 5.1 * (stats::rnorm(N)[d$i] + stats::rnorm(TT)[d$t] + 0.5 * d$X1 +
                  0.4 * d$X2 + 0.1 * d$Z + 0.2 * d$X4 +
                  d$D * (1 + stats::rnorm(N)[d$i] + 0.3 * d$X1^2 + 0.3 * d$X4) +
                  stats::rnorm(n, sd = 0.6))
  d$Yna <- d$Y
  d$Yna[c(sample(which(d$D == 1 & d$rel == 1), 2),
          sample(which(d$D == 1 & d$rel > 1), 7),
          sample(which(d$rel %in% -2:0), 6))] <- NA
  gone <- c(sample(which(d$D == 1 & d$rel > 1 & !is.na(d$Yna)), 4),
            sample(which(d$D == 0 & d$t < 5), 6))
  d <- d[-gone, ]
  d[sample(nrow(d)), ]
}

## With cm = TRUE the default tolerance takes many iterations; a loose one gives
## the same comparisons.
.ob_tol <- 1e-3

## Messages of fect() are not the subject of this file; warnings are shown.
.ob_fit <- function(d, X = NULL, method = "fe", Y = "Y", ...) {
  suppressMessages(fect(Y = Y, D = "D", X = X, data = d, method = method,
                        index = c("id", "time"), force = "two-way", CV = FALSE,
                        parallel = FALSE, ...))
}

## A fit with covariates that are dropped, which gives a warning.
.ob_fit_drop <- function(...) {
  expect_warning(f <- .ob_fit(...), "Dropped 1 covariate")
  f
}

## A plot call on a null device that is closed again. The smooth line of a
## calendar plot over few periods can give loess warnings (`loess = TRUE`).
.ob_plot <- function(..., loess = FALSE) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  if (loess) suppressWarnings(suppressMessages(plot(...)))
  else suppressMessages(plot(...))
}

## Place of each row of the data in the fit's matrices, and the values there.
.ob_at <- function(fit, d) {
  cbind(match(d$time, fit$rawtime), match(d$id, fit$id))
}
.ob_get <- function(m, at) unname(m[at])

## The covariate values a fit stores: its second entry named "X".
.ob_stored <- function(fit) {
  k <- which(names(fit) == "X")
  expect_length(k, 2L)
  fit[[k[2]]]
}

.ob_geoms <- function(p) {
  vapply(p$layers, function(l) class(l$geom)[1], "", USE.NAMES = FALSE)
}

.ob_msg <- function(expr) {
  tryCatch({
    suppressMessages(expr)
    NA_character_
  }, error = conditionMessage)
}

.ob_d <- .ob_panel()

test_that("the panel is what the tests need", {
  ids <- unique(.ob_d$id)
  expect_length(ids, 26L)
  expect_true(is.unsorted(ids[order(.ob_d$i[match(ids, .ob_d$id)])]))
  expect_equal(sort(unique(.ob_d$X2[.ob_d$D == 1])), .ob_x2)
  f <- .ob_fit(.ob_d, Y = "Yna")
  expect_setequal(f$id, ids)
  at <- .ob_at(f, .ob_d)
  expect_equal(.ob_get(f$T.on, at), .ob_d$rel)
  expect_equal(.ob_get(f$D.dat, at), .ob_d$D)
  expect_identical(is.na(.ob_get(f$eff, at)), is.na(.ob_d$Yna))
})

## -- 1. fect_iden() after a covariate was dropped -------------------------------

## The two regressions, without the call that made them.
.ob_iden <- function(...) {
  r <- fect_iden(...)
  lapply(r[c("e1", "e0")], function(e) {
    c(unlist(e[c("n", "r2", "stat", "df", "p")]), stats::coef(e$model))
  })
}

.ob_kept <- c("X1", "Z", "X4")
.ob_ref <- .ob_fit(.ob_d, .ob_kept, cm = TRUE, tol = .ob_tol)
.ob_dropped <- list(first = c("C", "X1", "Z", "X4"),
                    middle = c("X1", "C", "Z", "X4"),
                    last = c("X1", "Z", "X4", "C"),
                    unit = c("U", "X1", "Z", "X4"))
.ob_drops <- lapply(.ob_dropped, function(v) {
  suppressWarnings(.ob_fit(.ob_d, v, cm = TRUE, tol = .ob_tol))
})

test_that("1: fect() dropped one covariate from each of these fits", {
  for (nm in names(.ob_dropped)) {
    v <- .ob_dropped[[nm]]
    expect_identical(unname(is.na(.ob_drops[[nm]]$beta[, 1])), !v %in% .ob_kept,
                     info = nm)
  }
})

test_that("1: fect_iden() gives the result of the fit without the dropped covariate", {
  ## naming one covariate for the moderator: six different tests
  pairs <- expand.grid(m = .ob_kept, x = .ob_kept, stringsAsFactors = FALSE)
  pairs <- pairs[pairs$m != pairs$x, ]
  want <- Map(function(m, x) .ob_iden(.ob_ref, m, covariates = x), pairs$m, pairs$x)
  ## X1 with Z, X1 with X4 and Z with X4 are three different tests, so using
  ## another covariate than the one named would show
  stats <- vapply(want, function(r) r$e1[["stat"]], numeric(1))
  expect_length(unique(signif(stats, 6)), 3L)
  for (nm in names(.ob_dropped)) {
    f <- .ob_drops[[nm]]
    for (k in seq_len(nrow(pairs))) {
      expect_equal(.ob_iden(f, pairs$m[k], covariates = pairs$x[k]), want[[k]],
                   tolerance = 1e-8,
                   info = paste(nm, pairs$m[k], pairs$x[k]))
    }
    ## two named covariates, and other terms
    expect_equal(.ob_iden(f, "Z", covariates = c("X4", "X1"), quadratic = FALSE),
                 .ob_iden(.ob_ref, "Z", covariates = c("X4", "X1"),
                          quadratic = FALSE), tolerance = 1e-8, info = nm)
  }
})

test_that("1: the default covariates leave the dropped one out", {
  for (nm in names(.ob_dropped)) {
    f <- .ob_drops[[nm]]
    gone <- setdiff(.ob_dropped[[nm]], .ob_kept)
    for (m in .ob_kept) {
      info <- paste(nm, m)
      got <- .ob_iden(f, m)
      expect_equal(got, .ob_iden(.ob_ref, m), tolerance = 1e-8, info = info)
      expect_equal(got, .ob_iden(f, m, covariates = setdiff(.ob_kept, m)),
                   tolerance = 1e-8, info = info)
      expect_false(any(grepl(paste0("\\b", gone, "\\b"), names(got$e1))), info = info)
    }
  }
})

test_that("1: naming the dropped covariate stops and says that it was dropped", {
  for (nm in names(.ob_dropped)) {
    f <- .ob_drops[[nm]]
    gone <- setdiff(.ob_dropped[[nm]], .ob_kept)
    for (msg in list(.ob_msg(fect_iden(f, gone)),
                     .ob_msg(fect_iden(f, gone, covariates = "X1")),
                     .ob_msg(fect_iden(f, "X1", covariates = gone)),
                     .ob_msg(fect_iden(f, "X1", covariates = c("Z", gone))))) {
      expect_match(msg, "dropped", info = nm)
      expect_match(msg, paste0("\\b", gone, "\\b"), info = nm)
    }
  }
})

## -- jackknife, by hand (2 and 5) -----------------------------------------------

.ob_jack <- function(d, ...) {
  .ob_fit(d, se = TRUE, vartype = "jackknife", keep.sims = TRUE, ...)
}

## Treated cells with an event time and an effect.
.ob_treated <- function(fit) {
  !is.na(fit$D.dat) & fit$D.dat == 1 & !is.na(fit$T.on) & !is.na(fit$eff)
}

.ob_weights <- function(fit) {
  w <- fit[["W.agg", exact = TRUE]]
  if (is.null(w)) array(1, dim(fit$eff)) else w
}

## Estimands over a set of cells, from effects, observed outcomes and weights.
.ob_stat <- list(
  att = function(e, y, w) sum(w * e) / sum(w),
  aptt = function(e, y, w) sum(w * e) / sum(w * (y - e)),
  log.att = function(e, y, w) sum(w * (log(y) - log(y - e))) / sum(w))

## One row per value of `key` over the cells in `mask`: the estimate, the number
## of cells and the jackknife SE. Column k of eff.boot[, , b] is the unit
## colnames.boot[[b]][k] of the fit, and B is the number of kept replicates.
## `cum` adds the rows up, as att.cumu does. For a bootstrap fit the SE is the
## standard deviation of the draws that have a cell in the row.
.ob_hand <- function(fit, stat, key, mask, cum = FALSE,
                     units = lapply(fit$colnames.boot, as.integer)) {
  W <- .ob_weights(fit)
  rows <- sort(unique(key[mask]))
  each <- function(e, u) {
    m <- mask[, u, drop = FALSE]
    k <- key[, u, drop = FALSE]
    y <- fit$Y.dat[, u, drop = FALSE]
    w <- W[, u, drop = FALSE]
    v <- vapply(rows, function(r) {
      s <- which(m & k == r)
      .ob_stat[[stat]](e[s], y[s], w[s])
    }, numeric(1))
    if (cum) cumsum(v) else v
  }
  est <- each(fit$eff, seq_len(ncol(fit$eff)))
  B <- length(units)
  th <- vapply(seq_len(B), function(b) {
    each(matrix(fit$eff.boot[, seq_along(units[[b]]), b], nrow(fit$eff)), units[[b]])
  }, numeric(length(rows)))
  th <- matrix(th, nrow = length(rows))
  se <- vapply(seq_along(rows), function(r) {
    if (identical(fit$vartype, "bootstrap")) return(stats::sd(th[r, !is.na(th[r, ])]))
    sqrt(stats::var(B * est[r] - (B - 1) * th[r, ]) / B)
  }, numeric(1))
  data.frame(row = rows, estimate = est, se = se,
             n = vapply(rows, function(r) sum(mask & key == r), integer(1)))
}

## The rows of .ob_hand() with a cell that rests on one never-treated unit: in its period
## no other never-treated unit has an outcome. Such rows have no standard error.
.ob_alone <- function(fit, key, mask, cum = FALSE) {
  never <- colSums(fit$D.dat == 1, na.rm = TRUE) == 0
  one <- rowSums(!is.na(fit$Y.dat[, never, drop = FALSE])) == 1
  rows <- sort(unique(key[mask]))
  alone <- vapply(rows, function(r) any(one[row(mask)[mask & key == r]]), logical(1))
  if (cum) cumsum(alone) > 0 else alone
}

## A table of estimand() against the calculation, with the normal interval. Rows in `alone`
## have the estimate only.
.ob_expect_table <- function(tab, want, info = NULL, alone = rep(FALSE, nrow(want))) {
  z <- stats::qnorm(0.975)
  want$se[alone] <- NA
  expect_equal(nrow(tab), nrow(want), info = info)
  expect_true(all(is.finite(want$estimate)) && all(want$se[!alone] > 0), info = info)
  expect_equal(tab$estimate, want$estimate, tolerance = 1e-8, info = info)
  expect_equal(tab$se, want$se, tolerance = 1e-8, info = info)
  expect_equal(tab$ci.lo, want$estimate - z * want$se, tolerance = 1e-8, info = info)
  expect_equal(tab$ci.hi, want$estimate + z * want$se, tolerance = 1e-8, info = info)
}

## The overall ATT as est.avg reports it.
.ob_expect_avg <- function(tab, fit, info = NULL) {
  expect_equal(unlist(tab[1, c("estimate", "se", "ci.lo", "ci.hi")], use.names = FALSE),
               unname(fit$est.avg[1, c("ATT.avg", "S.E.", "CI.lower", "CI.upper")]),
               tolerance = 1e-8, info = info)
}

## -- 2. treated cells without an event time -------------------------------------

## 20 units, 10 periods; nine start treatment in the 4th to 7th period. With
## `early`, three more are treated in the first three periods, and one of these
## again from the 8th on.
.ob_early <- function(early, seed = 3) {
  set.seed(seed)
  N <- 20
  start <- rep(Inf, N)
  tr <- sample(N, 9)
  start[tr] <- sample(rep(4:7, length.out = 9))
  d <- .ob_long(start, TT = 10)
  if (early) {
    e <- setdiff(seq_len(N), tr)[c(2, 6, 9)]
    d$D[d$i %in% e & d$t <= 3] <- 1L
    d$D[d$i == e[3] & d$t >= 8] <- 1L
  }
  ## treated without an event time: in the unit's first spell, which has no
  ## untreated period before it
  first0 <- as.numeric(tapply(ifelse(d$D == 0, d$t, Inf), d$i, min))
  d$no.time <- d$D == 1 & d$t < first0[d$i]
  d$w <- stats::runif(N, 1, 4)[d$i]
  d$Y <- 20 + 2 * stats::rnorm(N)[d$i] + stats::rnorm(10)[d$t] +
    d$D * (1 + 2 * stats::rnorm(N)[d$i] + 3 * d$no.time) +
    stats::rnorm(nrow(d), sd = 0.6)
  d[sample(nrow(d)), ]
}

test_that("2: the jackknife SE of the overall ATT uses the cells of the estimate", {
  d <- .ob_early(TRUE)
  expect_equal(sum(d$no.time), 9L)
  for (a in list(list(), list(W = "w"), list(W.agg = "w"))) {
    info <- paste("weights:", names(a))
    f <- do.call(.ob_jack, c(list(d), a))
    N <- ncol(f$eff)
    expect_equal(N, 20L)
    at <- .ob_at(f, d)
    expect_identical(is.na(.ob_get(f$T.on, at)) & d$D == 1, d$no.time, info = info)
    ## every leave-one-out fit worked: replicate j is the fit without unit j
    expect_identical(lapply(f$colnames.boot, as.integer),
                     lapply(seq_len(N), function(j) seq_len(N)[-j]), info = info)
    tab <- estimand(f, "att", "overall")
    ## the estimate, from the rows of the data
    keep <- d$D == 1 & !d$no.time
    w <- if (length(a)) d$w else rep(1, nrow(d))
    expect_equal(tab$estimate, stats::weighted.mean(.ob_get(f$eff, at)[keep], w[keep]),
                 tolerance = 1e-10, info = info)
    expect_equal(tab$n_cells, sum(keep), info = info)
    one <- array(1L, dim(f$eff))
    want <- .ob_hand(f, "att", one, .ob_treated(f))
    .ob_expect_table(tab, want, info)
    ## est.avg averages the cells without an event time too: another estimate
    ## and another SE
    all <- .ob_hand(f, "att", one, !is.na(f$D.dat) & f$D.dat == 1)
    expect_equal(all$se, f$est.avg[[1, "S.E."]], tolerance = 1e-8, info = info)
    expect_gt(abs(all$se - want$se), 0.01)
    expect_gt(abs(all$estimate - want$estimate), 0.01)
  }
})

test_that("2: without such cells the overall ATT is still fit$est.avg", {
  d <- .ob_early(FALSE)
  expect_false(any(d$no.time))
  for (a in list(list(), list(W = "w"))) {
    info <- paste("weights:", names(a))
    f <- do.call(.ob_jack, c(list(d), a))
    tab <- estimand(f, "att", "overall")
    .ob_expect_avg(tab, f, info)
    .ob_expect_table(tab, .ob_hand(f, "att", array(1L, dim(f$eff)), .ob_treated(f)), info)
  }
})

## -- 3. covariate values with normalize = TRUE ----------------------------------

## How well the factors are estimated does not matter here.
.ob_methods <- list(fe = list(), ife = list(r = 1, tol = .ob_tol),
                    mc = list(lambda = 0.05), cfe = list(r = 1, tol = .ob_tol),
                    gsynth = list(r = 1))
.ob_norm <- lapply(stats::setNames(names(.ob_methods), names(.ob_methods)), function(m) {
  do.call(.ob_fit, c(list(.ob_d, c("X1", "X2", "Z"), m, normalize = TRUE),
                     .ob_methods[[m]]))
})

test_that("3: the stored covariate values are the data's, to the last digit", {
  ## dividing by the SD of the outcome and multiplying by it again changes some
  ## of the eight values in the last digit
  s <- stats::sd(.ob_d$Y)
  expect_gt(sum(.ob_x2 / s * s != .ob_x2), 1)
  for (m in names(.ob_norm)) {
    f <- .ob_norm[[m]]
    A <- .ob_stored(f)
    rows <- .ob_d[.ob_d$id %in% f$id, ]
    expect_gt(nrow(rows), 250)
    at <- .ob_at(f, rows)
    for (k in 1:3) {
      v <- c("X1", "X2", "Z")[k]
      expect_identical(.ob_get(A[, , k], at), rows[[v]], info = paste(m, v))
    }
  }
  ## the values of the kept covariates, when one is dropped
  f <- .ob_fit_drop(.ob_d, c("C", "X1", "X2"), normalize = TRUE)
  at <- .ob_at(f, .ob_d)
  expect_identical(.ob_get(.ob_stored(f)[, , 1], at), .ob_d$X1)
  expect_identical(.ob_get(.ob_stored(f)[, , 2], at), .ob_d$X2)
})

## Mean effect and number of cells by period, over the treated cells whose value
## of `v` `keep` accepts; by event time, the units' pre-treatment cells too.
.ob_periods <- function(fit, d, v = NULL, keep = function(x) TRUE, relative = FALSE,
                        y = "Y") {
  d <- d[d$id %in% fit$id & !is.na(d[[y]]), ]
  d <- d[if (relative) !is.na(d$rel) else d$D == 1, ]
  if (!is.null(v)) d <- d[keep(d[[v]]), ]
  by <- if (relative) d$rel else d$time
  data.frame(time = sort(unique(by)),
             att = as.numeric(tapply(.ob_get(fit$eff, .ob_at(fit, d)), by, mean)),
             count = as.numeric(table(by)))
}

## The same from the data of the plot; the effects are in the first column.
.ob_points <- function(r) {
  z <- r$data$point
  z <- z[!is.na(z$count) & z$count > 0, ]
  data.frame(time = as.numeric(z$time), att = as.numeric(z[[1]]),
             count = as.numeric(z$count))
}

.ob_calendar <- function(fit, v, value, range = FALSE, relative = FALSE) {
  .ob_points(.ob_plot(fit, type = "calendar", covariate = v, covariate.value = value,
                      covariate.value.range = range, relative.time = relative,
                      return.data = TRUE, loess = TRUE))
}

test_that("3: the calendar plot counts every treated cell with the chosen value", {
  for (m in names(.ob_norm)) {
    f <- .ob_norm[[m]]
    total <- 0
    for (value in c(as.list(.ob_x2), list(.ob_x2[c(1, 3, 5, 7)], .ob_x2[c(2, 4, 6, 8)]))) {
      info <- paste(m, paste(value, collapse = " "))
      want <- .ob_periods(f, .ob_d, "X2", function(x) x %in% value)
      expect_equal(.ob_calendar(f, "X2", value), want, tolerance = 1e-10, info = info)
      if (length(value) == 1) total <- total + sum(want$count)
    }
    expect_equal(total, sum(.ob_d$D == 1 & .ob_d$id %in% f$id), info = m)
  }
})

test_that("3: a range includes the cells at its end points", {
  for (m in names(.ob_norm)) {
    f <- .ob_norm[[m]]
    x <- sort(.ob_d$X1[.ob_d$D == 1 & .ob_d$id %in% f$id])
    ranges <- c(lapply(list(c(1, 4), c(2, 7), c(3, 8), c(5, 6)),
                       function(k) list("X2", .ob_x2[k])),
                lapply(1:3, function(k) list("X1", x[c(5 * k, length(x) - 6 * k)])))
    for (z in ranges) {
      want <- .ob_periods(f, .ob_d, z[[1]], function(v) v >= z[[2]][1] & v <= z[[2]][2])
      expect_equal(.ob_calendar(f, z[[1]], z[[2]], range = TRUE), want,
                   tolerance = 1e-10, info = paste(m, z[[1]], paste(z[[2]], collapse = " ")))
    }
  }
})

test_that("3: the same by time since treatment", {
  for (m in c("fe", "gsynth")) {
    f <- .ob_norm[[m]]
    for (value in c(as.list(.ob_x2), list(.ob_x2[c(1, 3, 8)]))) {
      want <- .ob_periods(f, .ob_d, "X2", function(x) x %in% value, relative = TRUE)
      expect_equal(.ob_calendar(f, "X2", value, relative = TRUE), want,
                   tolerance = 1e-10, info = paste(m, paste(value, collapse = " ")))
    }
    for (value in list(.ob_x2[c(1, 7)], .ob_x2[c(3, 8)])) {
      want <- .ob_periods(f, .ob_d, "X2", function(x) x >= value[1] & x <= value[2],
                          relative = TRUE)
      expect_equal(.ob_calendar(f, "X2", value, range = TRUE, relative = TRUE), want,
                   tolerance = 1e-10, info = paste(m, "range", paste(value, collapse = " ")))
    }
  }
})

test_that("3: two covariates with almost the same numbers keep their own values", {
  ## P holds hundredths made by division and Q hundredths made by
  ## multiplication: 47 / 100 and 47 * 0.01 differ in the last digit
  expect_false(47 / 100 == 47 * 0.01)
  d <- .ob_d
  set.seed(8)
  p <- sample(1:60, nrow(d), replace = TRUE)
  q <- sample(1:60, nrow(d), replace = TRUE)
  tr <- sample(which(d$D == 1), 24)
  p[tr[1:12]] <- 47
  q[tr[13:24]] <- 47
  d$P <- p / 100
  d$Q <- q * 0.01
  for (m in names(.ob_methods)) {
    f <- do.call(.ob_fit, c(list(d, c("P", "Q"), m, normalize = TRUE),
                            .ob_methods[[m]]))
    rows <- d[d$id %in% f$id, ]
    at <- .ob_at(f, rows)
    expect_identical(.ob_get(.ob_stored(f)[, , 1], at), rows$P, info = m)
    expect_identical(.ob_get(.ob_stored(f)[, , 2], at), rows$Q, info = m)
    for (z in list(list("P", 47 / 100), list("Q", 47 * 0.01))) {
      want <- .ob_periods(f, d, z[[1]], function(x) x == z[[2]])
      expect_gte(sum(want$count), 10)
      expect_equal(.ob_calendar(f, z[[1]], z[[2]]), want, tolerance = 1e-10,
                   info = paste(m, z[[1]]))
    }
  }
})

## -- 4. the covariate plot with missing outcomes --------------------------------

.ob_covs <- c("X1", "X3", "X4", "B")
.ob_na <- .ob_fit(.ob_d, .ob_covs, Y = "Yna")
.ob_na_cm <- .ob_fit(.ob_d, .ob_covs, Y = "Yna", cm = TRUE, tol = .ob_tol)

## Treated rows with an outcome, or the last three pre-treatment rows of the
## treated units; sorted by the covariate.
.ob_cells <- function(fit, v, pre = FALSE) {
  d <- .ob_d[!is.na(.ob_d$Yna) & .ob_d$id %in% fit$id, ]
  d <- d[if (pre) d$rel %in% -2:0 else d$D == 1, ]
  out <- data.frame(x = d[[v]], y = .ob_get(fit$eff, .ob_at(fit, d)))
  out[order(out$x, out$y), ]
}

## The curve of cm = TRUE, by hand. At the value x of the covariate `v` it is the
## average over the cells of the predicted treated outcome minus the predicted
## untreated outcome, with `v` set to x and the other covariates, the unit and
## the period as they are. A linear function of x.
.ob_cm_curve <- function(fit, v, pre = FALSE) {
  d <- .ob_d[!is.na(.ob_d$Yna) & .ob_d$id %in% fit$id, ]
  d <- d[if (pre) d$rel %in% -2:0 else d$D == 1, ]
  at <- .ob_at(fit, d)
  k <- match(v, .ob_covs)
  rest <- function(e) {
    e$mu + e$alpha[at[, 2]] + e$xi[at[, 1]] +
      drop(as.matrix(d[.ob_covs[-k]]) %*% e$beta[-k])
  }
  level <- mean(rest(fit$est.cm) - rest(fit))
  function(x) level + (fit$est.cm$beta[k] - fit$beta[k]) * x
}

.ob_hte <- function(fit, v, ...) {
  .ob_plot(fit, type = "hte", covariate = v, return.data = TRUE, ...)
}

## The table of a covariate with few values: its levels are those of the cells
## and the counts are right, in the data and in the plot.
.ob_expect_levels <- function(r, cells, means = TRUE, info = NULL) {
  z <- r$data$discrete
  expect_s3_class(z, "data.frame")
  expect_null(r$data$smooth, info = info)
  n <- table(cells$x)
  expect_identical(as.character(z$x), names(n), info = info)
  expect_equal(as.numeric(z$count), as.numeric(n), info = info)
  if (means) {
    expect_equal(as.numeric(z$mean), as.numeric(tapply(cells$y, cells$x, mean)),
                 tolerance = 1e-10, info = info)
  }
  k <- which(.ob_geoms(r$p) == "GeomPoint")
  expect_length(k, 1L)
  if (length(k) != 1L) return(invisible())
  expect_equal(nrow(ggplot2::layer_data(r$p, k)), length(n), info = info)
}

test_that("4: missing outcomes add no level and no count", {
  ## each covariate has treated and pre-treatment rows without an outcome
  expect_equal(sum(.ob_d$D == 1 & is.na(.ob_d$Yna)), 9L)
  expect_equal(sum(.ob_d$rel %in% -2:0 & is.na(.ob_d$Yna)), 6L)
  for (pre in c(FALSE, TRUE)) {
    for (v in c("X3", "X4", "B")) {
      info <- paste(v, "pre", pre)
      .ob_expect_levels(.ob_hte(.ob_na, v, pretreatment = pre),
                        .ob_cells(.ob_na, v, pre), info = info)
      r <- .ob_hte(.ob_na_cm, v, pretreatment = pre, cm = TRUE)
      .ob_expect_levels(r, .ob_cells(.ob_na_cm, v, pre), means = FALSE,
                        info = paste("cm", info))
      x <- as.numeric(as.character(r$data$discrete$x))
      expect_equal(as.numeric(r$data$discrete$mean),
                   .ob_cm_curve(.ob_na_cm, v, pre)(x), tolerance = 1e-8,
                   info = paste("cm", info))
    }
  }
})

test_that("4: a covariate with four values stays discrete in fits with draws", {
  for (f in list(.ob_fit(.ob_d, .ob_covs, Y = "Yna", se = TRUE, nboots = 20,
                         keep.sims = TRUE, seed = 1),
                 .ob_fit(.ob_d, .ob_covs, Y = "Yna", method = "gsynth", r = 0))) {
    r <- .ob_hte(f, "X4")
    .ob_expect_levels(r, .ob_cells(f, "X4"), info = f$method)
    expect_true(all(is.finite(r$data$discrete$se) & r$data$discrete$se > 0))
  }
})

test_that("4: the points of a continuous covariate are the cells with an outcome", {
  for (pre in c(FALSE, TRUE)) {
    for (cm in c(FALSE, TRUE)) {
      info <- paste("pre", pre, "cm", cm)
      f <- if (cm) .ob_na_cm else .ob_na
      want <- .ob_cells(f, "X1", pre)
      r <- .ob_hte(f, "X1", pretreatment = pre, cm = cm, loess.fit = FALSE)
      k <- which(.ob_geoms(r$p) == "GeomPoint")
      expect_length(k, 1L)
      got <- ggplot2::layer_data(r$p, k)[, c("x", "y")]
      got <- got[order(got$x, got$y), ]
      expect_equal(got$x, want$x, tolerance = 1e-10, info = info)
      expect_false(any(got$x == 0), info = info)
      ## a row without an outcome is in no point: with cm = TRUE each point is an
      ## average over the cells
      y <- if (cm) .ob_cm_curve(f, "X1", pre)(got$x) else want$y
      expect_equal(got$y, y, tolerance = 1e-8, info = info)
      ## the smooth curve has the same cells
      s <- .ob_hte(f, "X1", pretreatment = pre, cm = cm)$data$smooth
      expect_equal(sort(s$x), want$x, tolerance = 1e-10, info = info)
    }
  }
})

test_that("4: a missing outcome gives the plot of a missing row", {
  ## without the row of a first treated period the unit's event times would move,
  ## so those rows stay
  gone <- .ob_d[!(is.na(.ob_d$Yna) & !(.ob_d$rel %in% 1)), ]
  for (cm in c(FALSE, TRUE)) {
    a <- if (cm) .ob_na_cm else .ob_na
    b <- .ob_fit(gone, .ob_covs, Y = "Yna", cm = cm, tol = if (cm) .ob_tol else 1e-5)
    for (pre in c(FALSE, TRUE)) {
      for (v in c("X3", "X4", "B")) {
        x <- .ob_hte(a, v, pretreatment = pre, cm = cm)$data$discrete
        y <- .ob_hte(b, v, pretreatment = pre, cm = cm)$data$discrete
        expect_equal(x[c("x", "mean", "count")], y[c("x", "mean", "count")],
                     tolerance = 1e-8, info = paste(v, "pre", pre, "cm", cm))
      }
    }
  }
})

## -- 5. a leave-one-out refit that fails ----------------------------------------

## Fourteen units of which only the fifth by id is treated: without it no treated
## unit is left.
.ob_single <- function(seed = 1) {
  set.seed(seed)
  ids <- sample(1000:9999, 14)
  start <- rep(Inf, 14)
  start[order(ids)[5]] <- 6
  .ob_outcome(.ob_long(start, TT = 9, ids = ids))
}

## Ten units of which only the fourth by id is never treated: without it a fit on
## the never-treated units has none left, and every effect rests on it.
.ob_one_control <- function(seed = 2) {
  set.seed(seed)
  ids <- sample(1000:9999, 10)
  start <- rep(Inf, 10)
  start[order(ids)[-4]] <- sample(rep(6:8, 3))
  .ob_outcome(.ob_long(start, TT = 10, ids = ids))
}

## Outcomes, and imputed outcomes, are above zero, as log.att needs.
.ob_outcome <- function(d) {
  N <- max(d$i)
  d$w <- stats::runif(N, 1, 4)[d$i]
  d$Y <- 40 + 2 * stats::rnorm(N)[d$i] + stats::rnorm(max(d$t))[d$t] +
    d$D * (2 + 0.4 * d$t + stats::rnorm(N)[d$i]) + stats::rnorm(nrow(d), sd = 0.6)
  d[sample(nrow(d)), ]
}

.ob_failed <- list(
  single = list(fit = .ob_jack(.ob_single()), out = 5L),
  single.W = list(fit = .ob_jack(.ob_single(), W = "w"), out = 5L),
  control = list(fit = .ob_jack(.ob_one_control(), method = "gsynth", r = 0), out = 4L),
  control.W = list(fit = .ob_jack(.ob_one_control(), method = "gsynth", r = 0,
                                  W = "w"), out = 4L))

test_that("5: one refit failed, and it is not the last one", {
  for (nm in names(.ob_failed)) {
    f <- .ob_failed[[nm]]$fit
    N <- ncol(f$eff)
    expect_equal(N, if (startsWith(nm, "single")) 14L else 10L, info = nm)
    kept <- seq_len(N)[-.ob_failed[[nm]]$out]
    expect_equal(dim(f$eff.boot)[3], N - 1L, info = nm)
    expect_identical(lapply(f$colnames.boot, as.integer),
                     lapply(kept, function(j) seq_len(N)[-j]), info = nm)
  }
})

test_that("5: att by overall, event time, calendar time and cohort", {
  for (nm in names(.ob_failed)) {
    f <- .ob_failed[[nm]]$fit
    B <- ncol(f$eff) - 1L
    m <- .ob_treated(f)
    one <- array(1L, dim(f$eff))
    alone <- function(key, mask) .ob_alone(f, key, mask)
    expect_identical(alone(one, m), startsWith(nm, "control"), info = nm)
    tab <- estimand(f, "att", "overall")
    want <- .ob_hand(f, "att", one, m)
    .ob_expect_table(tab, want, paste(nm, "overall"), alone(one, m))
    .ob_expect_avg(tab, f, nm)
    expect_equal(tab$n_cells, want$n, info = nm)
    ## taking replicate b for the fit without unit b gives another SE, or none
    if (!alone(one, m)) {
      wrong <- tryCatch(.ob_hand(f, "att", one, m, units = lapply(seq_len(B), function(b) {
        seq_len(B + 1L)[-b]
      }))$se, error = function(e) NA)
      expect_false(isTRUE(all.equal(wrong, want$se, tolerance = 1e-4)), info = nm)
    }
    ## part of the treated cells
    late <- m & f$T.on >= 2 & f$T.on <= 3
    .ob_expect_table(estimand(f, "att", "overall", window = c(2, 3)),
                     .ob_hand(f, "att", one, late), paste(nm, "window"), alone(one, late))
    ## all event times, pre-treatment ones included
    tab <- estimand(f, "att", "event.time")
    all <- !is.na(f$T.on) & !is.na(f$eff)
    want <- .ob_hand(f, "att", f$T.on, all)
    expect_equal(tab$event.time, want$row, info = nm)
    .ob_expect_table(tab, want, paste(nm, "event.time"), alone(f$T.on, all))
    tab <- estimand(f, "att", "calendar.time")
    want <- .ob_hand(f, "att", row(f$eff), m)
    expect_equal(tab$calendar.time, f$rawtime[want$row], info = nm)
    .ob_expect_table(tab, want, paste(nm, "calendar.time"), alone(row(f$eff), m))
    expect_equal(tab$n_draws, ifelse(alone(row(f$eff), m), 0, B), info = nm)
    first <- apply(f$D.dat == 1, 2, function(v) match(TRUE, v))
    tab <- estimand(f, "att", "cohort")
    first <- matrix(first, nrow(m), ncol(m), byrow = TRUE)
    want <- .ob_hand(f, "att", first, m)
    expect_equal(tab$cohort, f$rawtime[want$row], info = nm)
    .ob_expect_table(tab, want, paste(nm, "cohort"), alone(first, m))
    expect_equal(tab$n_draws, ifelse(alone(first, m), 0, B), info = nm)
  }
})

test_that("5: aptt, log.att and att.cumu", {
  for (nm in names(.ob_failed)) {
    f <- .ob_failed[[nm]]$fit
    m <- .ob_treated(f)
    for (type in c("aptt", "log.att")) {
      tab <- estimand(f, type, "event.time")
      want <- .ob_hand(f, type, f$T.on, m)
      expect_equal(tab$event.time, want$row, info = paste(nm, type))
      .ob_expect_table(tab, want, paste(nm, type), .ob_alone(f, f$T.on, m))
    }
    want <- .ob_hand(f, "att", f$T.on, m, cum = TRUE)
    alone <- .ob_alone(f, f$T.on, m, cum = TRUE)
    tab <- estimand(f, "att.cumu", "event.time")
    expect_equal(tab$event.time, want$row, info = nm)
    .ob_expect_table(tab, want, paste(nm, "att.cumu"), alone)
    tab <- tryCatch(estimand(f, "att.cumu", "overall"), error = conditionMessage)
    if (is.character(tab)) {
      fail(paste(nm, "att.cumu overall stopped:", tab))
    } else {
      .ob_expect_table(tab, want[nrow(want), ], paste(nm, "att.cumu overall"),
                       alone[nrow(want)])
    }
  }
})

test_that("5: a failed refit and treated cells without an event time", {
  ## the treated unit is also treated in the first two periods
  d <- .ob_single()
  d$D[d$i == d$i[d$D == 1][1] & d$t <= 2] <- 1L
  f <- expect_one_treated(.ob_jack(d))
  expect_equal(dim(f$eff.boot)[3], ncol(f$eff) - 1L)
  expect_equal(sum(f$D.dat == 1 & is.na(f$T.on)), 2L)
  tab <- estimand(f, "att", "overall")
  expect_equal(tab$n_cells, 4L)
  .ob_expect_table(tab, .ob_hand(f, "att", array(1L, dim(f$eff)), .ob_treated(f)))
})

test_that("5: without the units of each replicate estimand() stops with a message", {
  calls <- list(c("att", "overall"), c("att", "calendar.time"), c("att", "cohort"),
                c("aptt", "event.time"), c("log.att", "event.time"))
  for (nm in names(.ob_failed)) {
    f <- .ob_failed[[nm]]$fit
    f$colnames.boot <- NULL
    for (a in calls) {
      expect_match(.ob_msg(estimand(f, a[1], a[2])), "colnames.boot", fixed = TRUE,
                   info = paste(nm, a[1], a[2]))
    }
  }
})

## -- 6. the calendar plot without the smooth line -------------------------------

.ob_cal <- list(
  plain = .ob_fit(.ob_d, "X2"),
  se = .ob_fit(.ob_d, "X2", se = TRUE, nboots = 20, seed = 1))

test_that("6: the calendar plot without a smooth line returns its points", {
  for (nm in names(.ob_cal)) {
    f <- .ob_cal[[nm]]
    for (relative in c(FALSE, TRUE)) {
      for (value in list(NULL, .ob_x2[3], .ob_x2[c(1, 5)])) {
        info <- paste(nm, "relative", relative, "value", paste(value, collapse = " "))
        cv <- if (is.null(value)) NULL else "X2"
        r <- .ob_plot(f, type = "calendar", covariate = cv, covariate.value = value,
                      relative.time = relative, loess.fit = FALSE, return.data = TRUE)
        want <- .ob_periods(f, .ob_d, cv, function(x) x %in% value, relative)
        expect_equal(.ob_points(r), want, tolerance = 1e-10, info = info)
        ## no fitted line, in the data or in the plot
        expect_s3_class(r$p, "ggplot")
        expect_false(any(grepl("fit|smooth", names(r$data), ignore.case = TRUE)),
                     info = info)
        cols <- unlist(lapply(r$data, names), use.names = FALSE)
        expect_false(any(grepl("fit", cols, ignore.case = TRUE)), info = info)
        expect_false(any(c("GeomLine", "GeomSmooth", "GeomRibbon") %in% .ob_geoms(r$p)),
                     info = info)
      }
    }
  }
})

test_that("6: with standard errors the points carry them, as with the line", {
  f <- .ob_cal$se
  r <- .ob_plot(f, type = "calendar", loess.fit = FALSE, return.data = TRUE)
  z <- r$data$point
  z <- z[z$count > 0, ]
  ref <- f$est.eff.calendar[match(z$time, f$rawtime), ]
  for (v in c("ATT-calendar", "S.E.", "CI.lower", "CI.upper", "count")) {
    expect_equal(z[[v]], unname(ref[, v]), tolerance = 1e-10, info = v)
  }
  for (nm in names(.ob_cal)) {
    a <- .ob_plot(.ob_cal[[nm]], type = "calendar", loess.fit = FALSE, return.data = TRUE)
    b <- .ob_plot(.ob_cal[[nm]], type = "calendar", return.data = TRUE, loess = TRUE)
    expect_equal(a$data$point, b$data$point, info = nm)
    expect_true("fit" %in% names(b$data), info = nm)
  }
})

## -- 7. the reasons fect_carryover() gives --------------------------------------

## 22 units, 9 periods, two groups of eleven. In each group six units start
## treatment early and five late or never; the first six leave it or not.
.ob_groups <- function(stop.at, late = c(Inf, Inf), m = c("north", "south"), seed = 1) {
  set.seed(seed)
  d <- .ob_long(start = c(rep(4, 6), rep(late[1], 5), rep(5, 6), rep(late[2], 5)),
                stop.at = c(rep(stop.at[1], 6), rep(Inf, 5), rep(stop.at[2], 6),
                            rep(Inf, 5)), TT = 9)
  south <- d$i > 11
  d$m <- m[1 + south]
  d$Y <- stats::rnorm(22)[d$i] + stats::rnorm(9)[d$t] + 0.1 * south * d$t +
    d$D * (1 + 0.5 * south) + stats::rnorm(nrow(d), sd = 0.7)
  d[sample(nrow(d)), ]
}

.ob_carryover <- function(d, L = 1, ...) {
  f <- .ob_fit(d, moderator = "m")
  .ob_msg(fect_carryover(f, L = L, nboots = 0, ...))
}

## The claim of the first two cases, and the same claim in any wording, which the
## third case must not make.
.ob_none <- "No untreated periods with an outcome follow a treatment spell"
.ob_claim <- "[Nn]o untreated periods( with an outcome)? follow"

## The panel in which both groups leave treatment, without the outcomes of the
## untreated periods after a spell in the groups `m`; with `drop`, without the
## rows.
.ob_after_na <- function(m, drop = FALSE) {
  d <- .ob_groups(c(6, 7))
  after <- d$D == 0 & ((d$i %in% 1:6 & d$t >= 6) | (d$i %in% 12:17 & d$t >= 7))
  after <- after & d$m %in% m
  d$Y[after] <- NA
  if (drop) d[!after, ] else d
}

test_that("7: no untreated period after any spell", {
  msg <- .ob_carryover(.ob_groups(c(Inf, Inf)))
  expect_match(msg, .ob_none)
  expect_no_match(msg, "north|south")
})

test_that("7: only one group has untreated periods after a spell", {
  ## the message names the group without them
  msg <- .ob_carryover(.ob_groups(c(6, Inf)))
  expect_match(msg, .ob_none)
  expect_match(msg, "\\bsouth\\b")
  expect_no_match(msg, "north")
  msg <- .ob_carryover(.ob_groups(c(Inf, 7)))
  expect_match(msg, .ob_none)
  expect_match(msg, "\\bnorth\\b")
  expect_no_match(msg, "south")
  ## groups given as numbers
  expect_match(.ob_carryover(.ob_groups(c(6, Inf), m = c(3, 8))), "\\b8\\b")
  expect_match(.ob_carryover(.ob_groups(c(Inf, 7), m = c(3, 8))), "\\b3\\b")
})

test_that("7: missing outcomes after a spell count as no untreated period", {
  msg <- .ob_carryover(.ob_after_na(c("north", "south")))
  expect_identical(msg, .ob_carryover(.ob_groups(c(Inf, Inf))))
  expect_no_match(msg, "north|south")
  for (z in list(c("north", "south"), c("south", "north"))) {
    msg <- .ob_carryover(.ob_after_na(z[1]))
    expect_match(msg, .ob_none, info = z[1])
    expect_match(msg, paste0("\\b", z[1], "\\b"))
    expect_no_match(msg, z[2])
    ## the same as when the rows are absent
    expect_identical(msg, .ob_carryover(.ob_after_na(z[1], drop = TRUE)), info = z[1])
  }
})

test_that("7: three groups, of which only one leaves treatment", {
  set.seed(3)
  d <- .ob_long(rep(c(4, Inf, 5, Inf, 4, Inf), rep(c(5, 4), 3)),
                c(rep(6, 5), rep(Inf, 22)), TT = 9)
  d$m <- c("east", "north", "south")[1 + (d$i > 9) + (d$i > 18)]
  d$Y <- stats::rnorm(27)[d$i] + stats::rnorm(9)[d$t] + d$D + stats::rnorm(nrow(d))
  d <- d[sample(nrow(d)), ]
  msg <- .ob_carryover(d, levels = c("east", "south"))
  expect_match(msg, .ob_none)
  expect_match(msg, "\\bsouth\\b")
  expect_no_match(msg, "east|north")
  ## a spell ends in the third group, so the message is about the chosen two
  msg <- .ob_carryover(d, levels = c("north", "south"))
  expect_match(msg, .ob_none)
  expect_match(msg, "\\bnorth\\b")
  expect_match(msg, "\\bsouth\\b")
  expect_no_match(msg, "east")
})

test_that("7: both groups have them, and one group's outcomes cannot be estimated", {
  both <- list(
    ## the first six units of a group leave treatment in the period in which its
    ## other five start: held out, nothing untreated is left in that period
    south.period = .ob_groups(c(6, 7), late = c(Inf, 7)),
    north.period = .ob_groups(c(6, 7), late = c(6, Inf)),
    ## the only untreated periods of the units that leave treatment are the two
    ## held out
    south.unit = local({
      d <- .ob_groups(c(6, 7))
      six <- d$i %in% 12:17
      d$D[six] <- as.integer(!(d$t[six] %in% 4:5))
      d
    }))
  for (nm in names(both)) {
    d <- both[[nm]]
    ## each group has an untreated period right after a treated one
    d <- d[order(d$i, d$t), ]
    after <- c(FALSE, diff(d$D) == -1 & diff(d$i) == 0)
    expect_setequal(d$m[after], c("north", "south"))
    msg <- .ob_carryover(both[[nm]], L = if (nm == "south.unit") 2 else 1)
    expect_match(msg, "cannot be estimated", info = nm)
    expect_no_match(msg, .ob_claim, info = nm)
  }
})

test_that("7: the three messages differ, and nothing stops when both can be estimated", {
  msgs <- c(.ob_carryover(.ob_groups(c(Inf, Inf))), .ob_carryover(.ob_groups(c(6, Inf))),
            .ob_carryover(.ob_groups(c(6, 7), late = c(Inf, 7))))
  expect_false(anyNA(msgs))
  expect_length(unique(msgs), 3L)
  d <- .ob_groups(c(6, 7))
  expect_identical(.ob_carryover(d), NA_character_)
  ## the difference is the difference of the two groups' means
  e <- suppressMessages(fect_carryover(.ob_fit(d, moderator = "m"), nboots = 0))$estimates
  est <- stats::setNames(e$estimate, e$term)
  expect_equal(est[["difference"]], est[["south"]] - est[["north"]], tolerance = 1e-10)
})

## -- 8. the degrees of freedom of fect_iden() -----------------------------------

## One of the two tests by hand, with lm(): the outcome of `rows` net of unit
## effects, period effects and the covariates, on the same terms with squares and
## interactions. n times R2, and a chi-squared with as many degrees of freedom as
## the squares and interactions add to the rank.
.ob_iden_lm <- function(rows, m, x, quadratic = TRUE, interaction = TRUE) {
  linear <- c(m, x, "factor(id)", "factor(time)")
  more <- c(if (quadratic) sprintf("I(%s^2)", c(m, x)),
            if (interaction && length(x)) paste0(m, ":", x))
  a <- stats::lm(stats::reformulate(linear, "Y"), data = rows)
  rows$res <- stats::resid(a)
  b <- stats::lm(stats::reformulate(c(linear, more), "res"), data = rows)
  r2 <- 1 - sum(stats::resid(b)^2) / sum(rows$res^2)
  df <- b$rank - a$rank
  c(n = nrow(rows), r2 = r2, stat = nrow(rows) * r2, df = df,
    p = stats::pchisq(nrow(rows) * r2, df, lower.tail = FALSE))
}

## Fits that differ in their covariates; the first with a tight tolerance, so
## that its residuals are those of lm().
.ob_iden_fits <- list(
  tight = .ob_fit(.ob_d, c("X1", "Z"), cm = TRUE, tol = 1e-7),
  one = .ob_fit(.ob_d, "X1", cm = TRUE, tol = .ob_tol),
  binary = .ob_fit(.ob_d, c("X1", "B"), cm = TRUE, tol = .ob_tol),
  three = .ob_ref)

test_that("8: df counts the squares and interactions, and p is the tail at that df", {
  ## the fit, its covariates, the moderator, other arguments and the df
  cases <- list(
    list("tight", c("X1", "Z"), "X1", list(), 3),
    list("tight", c("X1", "Z"), "Z", list(interaction = FALSE), 2),
    list("tight", c("X1", "Z"), "X1", list(quadratic = FALSE), 1),
    list("one", "X1", "X1", list(), 1),
    ## the square of a 0/1 covariate repeats it
    list("binary", c("X1", "B"), "X1", list(), 2),
    list("binary", c("X1", "B"), "B", list(), 2),
    list("binary", c("X1", "B"), "B", list(interaction = FALSE), 1),
    ## three squares and the moderator's two interactions
    list("three", .ob_kept, "Z", list(), 5))
  for (z in cases) {
    r <- do.call(fect_iden, c(list(.ob_iden_fits[[z[[1]]]], z[[3]]), z[[4]]))
    for (e in c("e1", "e0")) {
      info <- paste(z[[1]], z[[3]], names(z[[4]]), e)
      g <- r[[e]]
      rows <- .ob_d[.ob_d$D == (e == "e1"), ]
      expect_equal(g$df, z[[5]], info = info)
      expect_length(setdiff(names(stats::coef(g$model)), z[[2]]), z[[5]])
      expect_equal(g$n, nrow(rows), info = info)
      expect_equal(g$stat, g$n * g$r2, tolerance = 1e-10, info = info)
      expect_true(is.finite(g$p), info = info)
      expect_lt(abs(g$p - stats::pchisq(g$stat, z[[5]], lower.tail = FALSE)), 1e-12)
      want <- do.call(.ob_iden_lm, c(list(rows, z[[3]], setdiff(z[[2]], z[[3]])),
                                     z[[4]]))
      expect_equal(want[["df"]], z[[5]], info = info)
      if (z[[1]] == "tight") {
        expect_equal(unlist(g[names(want)]), want, tolerance = 1e-4, info = info)
      }
    }
  }
})

## -- 9 and 10. treated rows without an outcome ----------------------------------

## 22 units, 11 periods. Six units are treated in periods 5 to 8 and leave
## treatment; six start in the 6th period and one in the 7th, and stay. `off` is
## the number of periods since treatment ended. Outcomes are missing for six
## treated rows, three rows of the last two periods before treatment, two rows
## after it ended and four other rows. `none` removes more outcomes: those of
## every treated row it is TRUE for.
.ob_holes <- function(none = function(d) FALSE, seed = 5) {
  set.seed(seed)
  start <- c(rep(5, 6), rep(6, 6), 7, rep(Inf, 9))[sample(22)]
  d <- .ob_long(start, ifelse(start == 5, 9, Inf), TT = 11)
  d$start <- start[d$i]
  d$off <- ifelse(d$start == 5 & d$t >= 9, d$t - 8, NA)
  d$w <- stats::runif(22, 1, 4)[d$i]
  d$Y <- 40 + 2 * stats::rnorm(22)[d$i] + stats::rnorm(11)[d$t] +
    d$D * (2 + stats::rnorm(22)[d$i]) + stats::rnorm(nrow(d), sd = 0.6)
  d$Y[c(sample(which(d$D == 1 & d$rel == 1 & d$start < 7), 1),
        sample(which(d$D == 1 & d$rel > 1 & d$start < 7), 5),
        sample(which(d$rel %in% -1:0), 3), sample(which(d$off %in% 1:2), 2),
        sample(which(is.infinite(d$start)), 4))] <- NA
  d$Y[d$D == 1 & none(d)] <- NA
  d[sample(nrow(d)), ]
}

.ob_draws <- function(d, vartype, ...) {
  .ob_fit(d, se = TRUE, vartype = vartype, nboots = 20, keep.sims = TRUE, seed = 1, ...)
}

.ob_h <- .ob_holes()
.ob_h.fits <- list(boot = .ob_draws(.ob_h, "bootstrap"),
                   jack = .ob_draws(.ob_h, "jackknife"),
                   boot.W = .ob_draws(.ob_h, "bootstrap", W = "w"),
                   jack.W = .ob_draws(.ob_h, "jackknife", W = "w"))

## Rows of the data with an outcome, by `key`.
.ob_count <- function(d, keep, key) {
  as.integer(table(d[[key]][keep & !is.na(d$Y)]))
}

test_that("9: the panel has treated rows without an outcome, and the fit reads them", {
  expect_equal(sum(.ob_h$D == 1 & is.na(.ob_h$Y)), 6L)
  for (f in .ob_h.fits) {
    at <- .ob_at(f, .ob_h)
    expect_false(anyNA(at))
    expect_equal(.ob_get(f$D.dat, at), .ob_h$D)
    expect_identical(is.na(.ob_get(f$eff, at)), is.na(.ob_h$Y))
    expect_equal(sum(.ob_treated(f)), sum(.ob_h$D == 1 & !is.na(.ob_h$Y)))
    expect_equal(.ob_get(f$T.on, at)[.ob_h$D == 1], .ob_h$rel[.ob_h$D == 1])
  }
})

test_that("9: log.att averages the treated cells with an outcome", {
  for (nm in names(.ob_h.fits)) {
    f <- .ob_h.fits[[nm]]
    want <- .ob_hand(f, "log.att", f$T.on, .ob_treated(f))
    tab <- estimand(f, "log.att", "event.time", ci.method = "normal")
    expect_equal(tab$event.time, want$row, info = nm)
    .ob_expect_table(tab, want, nm)
    tab <- estimand(f, "log.att", "event.time", vartype = "none")
    expect_equal(tab$estimate, want$estimate, tolerance = 1e-10, info = nm)
    expect_true(all(is.na(tab$se)), info = nm)
    ## the default interval; for a bootstrap fit it warns about 20 draws
    tab <- suppressWarnings(estimand(f, "log.att", "event.time"))
    expect_equal(tab$estimate, want$estimate, tolerance = 1e-10, info = nm)
    expect_equal(tab$se, want$se, tolerance = 1e-8, info = nm)
  }
})

test_that("9: log.att still stops when an observed outcome is not positive", {
  for (value in c(0, -1)) {
    d <- .ob_h
    d$Y[which(d$D == 1 & !is.na(d$Y))[7]] <- value
    for (vt in c("bootstrap", "jackknife")) {
      f <- .ob_draws(d, vt)
      for (v in c("bootstrap", "none")) {
        expect_match(.ob_msg(estimand(f, "log.att", "event.time", vartype = v)),
                     "Y > 0", fixed = TRUE, info = paste(value, vt, v))
      }
    }
  }
})

test_that("9: imputed_outcomes() gives the data's outcomes, NA and 0 included", {
  d <- .ob_h
  d$Y[which(d$D == 1 & !is.na(d$Y))[7]] <- 0
  f <- .ob_draws(d, "bootstrap")
  cols <- c("id", "time", "event.time", "cohort", "treated", "Y_obs", "Y0_hat",
            "eff", "eff_debias", "W.agg")
  po <- imputed_outcomes(f)
  expect_named(po, cols)
  ## one row per treated row of the data
  tr <- d[d$D == 1, ]
  row <- match(paste(po$id, po$time), paste(tr$id, tr$time))
  expect_equal(sort(row), seq_len(nrow(tr)))
  expect_equal(po$Y_obs, tr$Y[row], tolerance = 1e-10)
  expect_equal(sum(is.na(po$Y_obs)), 6L)
  expect_equal(sum(po$Y_obs == 0, na.rm = TRUE), 1L)
  expect_equal(po$event.time, tr$rel[row])
  expect_equal(po$Y_obs - po$Y0_hat, po$eff, tolerance = 1e-10)
  ## every copy of a treated row in every draw
  pr <- imputed_outcomes(f, replicates = TRUE)
  expect_setequal(names(pr), c(cols, "replicate"))
  row <- match(paste(pr$id, pr$time), paste(tr$id, tr$time))
  expect_false(anyNA(row))
  expect_equal(pr$Y_obs, tr$Y[row], tolerance = 1e-10)
  per.unit <- colSums(f$D.dat == 1)
  expect_equal(as.integer(table(factor(pr$replicate, levels = 1:20))),
               vapply(f$colnames.boot, function(u) as.integer(sum(per.unit[as.integer(u)])),
                      integer(1)))
  expect_gt(sum(is.na(pr$Y_obs)), 20)
  expect_gt(sum(pr$Y_obs == 0, na.rm = TRUE), 0)
})

test_that("10: n_cells counts the cells with an outcome in every table", {
  d <- .ob_h
  tr <- d$D == 1
  for (nm in names(.ob_h.fits)) {
    f <- .ob_h.fits[[nm]]
    m <- .ob_treated(f)
    one <- array(1L, dim(f$eff))
    start <- matrix(d$start[match(f$id, d$id)], nrow(one), ncol(one), byrow = TRUE)
    sets <- list(
      overall = list(list(), one, m, sum(tr & !is.na(d$Y))),
      window = list(list(window = c(2, 3)), one, m & f$T.on %in% 2:3,
                    sum(tr & d$rel %in% 2:3 & !is.na(d$Y))),
      cells = list(list(cells = ~ time >= 2014), one, m & f$rawtime[row(one)] >= 2014,
                   sum(tr & d$time >= 2014 & !is.na(d$Y))),
      calendar.time = list(list(), row(one), m, .ob_count(d, tr, "time")),
      cohort = list(list(), start, m, .ob_count(d, tr, "start")))
    for (k in names(sets)) {
      z <- sets[[k]]
      by <- if (k %in% c("window", "cells")) "overall" else k
      want <- .ob_hand(f, "att", z[[2]], z[[3]])
      ## the cohort of one unit is not in the draws without it: no SE by hand
      ok <- if (k == "cohort") seq_len(2) else seq_len(nrow(want))
      for (v in c("bootstrap", "none")) {
        info <- paste(nm, k, v)
        tab <- do.call(estimand, c(list(f, "att", by, vartype = v), z[[1]]))
        expect_equal(tab$n_cells, z[[4]], info = info)
        expect_equal(tab$estimate, want$estimate, tolerance = 1e-10, info = info)
        if (v != "none") .ob_expect_table(tab[ok, ], want[ok, ], info)
      }
    }
    ## the event-time tables, and the count of est.att, which has been right
    n <- .ob_count(d, tr, "rel")
    ref <- f$est.att[as.numeric(rownames(f$est.att)) > 0, "count"]
    expect_equal(unname(ref), n, info = nm)
    for (type in c("aptt", "log.att")) {
      for (v in c("bootstrap", "none")) {
        tab <- estimand(f, type, "event.time", vartype = v, ci.method = "normal")
        expect_equal(tab$n_cells, n, info = paste(nm, type, v))
      }
    }
    .ob_expect_table(estimand(f, "aptt", "event.time", ci.method = "normal"),
                     .ob_hand(f, "aptt", f$T.on, m), paste(nm, "aptt"))
    ## rows add up
    all <- estimand(f, "att", "overall")$n_cells
    expect_equal(sum(estimand(f, "att", "calendar.time")$n_cells), all, info = nm)
    expect_equal(sum(estimand(f, "att", "cohort")$n_cells), all, info = nm)
  }
})

test_that("10: the same in the tables of the placebo and carryover tests", {
  d <- .ob_h
  for (vt in c("bootstrap", "jackknife")) {
    fits <- list(
      placebo = .ob_draws(d, vt, placeboTest = TRUE, placebo.period = c(-1, 0)),
      carryover = .ob_draws(d, vt, carryoverTest = TRUE, carryover.period = c(1, 2)))
    for (test in names(fits)) {
      f <- fits[[test]]
      key <- if (test == "placebo") f$T.on else f$T.off
      col <- if (test == "placebo") "rel" else "off"
      rows <- if (test == "placebo") -1:0 else 1:2
      m <- key %in% rows & !is.na(f$eff)
      dim(m) <- dim(key)
      n <- .ob_count(d, d[[col]] %in% rows, col)
      ## some of these rows have no outcome
      expect_lt(sum(n), sum(d[[col]] %in% rows))
      for (type in c("att", "aptt", "log.att")) {
        info <- paste(vt, test, type)
        want <- .ob_hand(f, type, key, m)
        expect_equal(want$n, n, info = info)
        tab <- estimand(f, type, "event.time", test = test, ci.method = "normal")
        expect_equal(tab$event.time, rows, info = info)
        expect_equal(tab$n_cells, n, info = info)
        .ob_expect_table(tab, want, info)
        tab <- estimand(f, type, "event.time", test = test, vartype = "none")
        expect_equal(tab$n_cells, n, info = info)
      }
      tab <- estimand(f, "att", "overall", test = test)
      expect_equal(tab$n_cells, sum(n), info = paste(vt, test))
      .ob_expect_table(tab, .ob_hand(f, "att", array(1L, dim(m)), m), paste(vt, test))
    }
  }
})

## A row of a table without any outcome: there, with 0 cells and no numbers.
.ob_expect_empty <- function(tab, by, value, info = NULL) {
  z <- tab[tab[[by]] == value, ]
  expect_equal(nrow(z), 1L, info = info)
  expect_equal(z$n_cells, 0, info = info)
  expect_true(all(is.na(unlist(z[c("estimate", "se", "ci.lo", "ci.hi")]))), info = info)
  rest <- tab[tab[[by]] != value, ]
  expect_true(all(rest$n_cells > 0) && all(is.finite(rest$estimate)), info = info)
}

test_that("10: a row in which no cell has an outcome stays, with 0 and NA", {
  ## no outcome in the third treated period of any unit
  third <- .ob_holes(function(d) d$rel == 3)
  ## no treated outcome in the 7th period, nor for the unit that starts in it
  seventh <- .ob_holes(function(d) d$t == 7 | d$start == 7)
  for (vt in c("bootstrap", "jackknife")) {
    f <- .ob_draws(third, vt)
    for (v in c("bootstrap", "none")) {
      tab <- estimand(f, "log.att", "event.time", vartype = v, ci.method = "normal")
      .ob_expect_empty(tab, "event.time", 3, paste(vt, v, "log.att"))
    }
    f <- .ob_draws(seventh, vt)
    for (v in c("bootstrap", "none")) {
      info <- paste(vt, v)
      .ob_expect_empty(estimand(f, "att", "calendar.time", vartype = v),
                       "calendar.time", 1990 + 3 * 7, info)
      .ob_expect_empty(estimand(f, "att", "cohort", vartype = v), "cohort",
                       1990 + 3 * 7, info)
    }
  }
})

## 20 units, 11 periods. Four units are treated in periods 4 to 8 and five in
## periods 6 to 8, so four reach the last event time, 5. All treated units leave
## treatment, so a deleted treated row changes nothing else in the panel. `level`
## is added to every outcome.
.ob_last <- function(level = 40, seed = 3) {
  set.seed(seed)
  start <- c(rep(4, 4), rep(6, 5), rep(Inf, 11))[sample(20)]
  d <- .ob_long(start, ifelse(is.finite(start), 9, Inf), TT = 11)
  d$w <- stats::runif(20, 1, 3)[d$i]
  d$Y <- level + stats::rnorm(20)[d$i] + stats::rnorm(11)[d$t] + 2 * d$D +
    stats::rnorm(nrow(d), sd = 0.5)
  d[sample(nrow(d)), ]
}

test_that("9: aptt at an event time that some draws reach only without an outcome", {
  d <- .ob_last()
  last <- which(d$D == 1 & d$rel == 5)
  expect_length(last, 4L)
  no.outcome <- d
  no.outcome$Y[last[1:2]] <- NA
  deleted <- d[-last[1:2], ]
  for (vt in c("bootstrap", "jackknife")) for (W in list(NULL, "w")) {
    info <- paste(vt, W)
    f <- .ob_draws(no.outcome, vt, W = W)
    g <- .ob_draws(deleted, vt, W = W)
    ## both fits have the same draws
    units <- lapply(f$colnames.boot, as.integer)
    expect_identical(units, lapply(g$colnames.boot, as.integer), info = info)
    if (vt == "bootstrap") {
      ## some draws have the two units without an outcome and not the other two
      k <- match(d$id[last], f$id)
      only <- vapply(units, function(u) any(k[1:2] %in% u) && !any(k[3:4] %in% u), NA)
      expect_gt(sum(only), 0)
    }
    methods <- if (vt == "bootstrap") c("bca", "normal", "percentile", "basic") else "normal"
    for (ci in methods) {
      ## 20 draws are few for a quantile interval, which gives a warning
      msg <- .ob_msg(tab <- suppressWarnings(
        estimand(f, "aptt", "event.time", ci.method = ci)))
      expect_identical(msg, NA_character_, info = paste(info, ci))
      if (!is.na(msg)) next
      ref <- suppressWarnings(estimand(g, "aptt", "event.time", ci.method = ci))
      expect_equal(tab, ref, tolerance = 1e-8, info = paste(info, ci))
      expect_equal(tab$n_cells, c(9, 9, 9, 4, 2), info = paste(info, ci))
      if (ci == "normal") {
        .ob_expect_table(tab, .ob_hand(f, "aptt", f$T.on, .ob_treated(f)), info)
      }
    }
  }
})

test_that("9: aptt still stops when the untreated outcomes of a draw average zero", {
  ## untreated outcomes of 1 or -1 that never change, and unit effects only: a
  ## draw with as many of one as of the other averages zero
  d <- .ob_last()
  sign <- rep(c(1, -1), 10)
  sign[unique(d$i[d$D == 1 & d$rel == 5])] <- c(1, 1, 1, -1)
  d$Y <- sign[d$i] + 5 * d$D
  f <- suppressMessages(fect(Y = "Y", D = "D", data = d, index = c("id", "time"),
                             method = "fe", force = "unit", CV = FALSE, parallel = FALSE,
                             se = TRUE, nboots = 30, keep.sims = TRUE, seed = 1))
  m <- .ob_treated(f) & f$T.on == 5
  mean0 <- vapply(seq_along(f$colnames.boot), function(b) {
    u <- as.integer(f$colnames.boot[[b]])
    y0 <- f$Y.dat[, u] - f$eff.boot[, seq_along(u), b]
    mean(y0[m[, u]])
  }, numeric(1))
  expect_true(any(abs(mean0) < 1e-12, na.rm = TRUE))
  expect_match(.ob_msg(estimand(f, "aptt", "event.time")), "APTT bootstrap is unreliable",
               fixed = TRUE)
})

test_that("9: aptt keeps an event time at which no unit has an outcome", {
  d <- .ob_holes(function(d) d$rel == 3)
  for (vt in c("bootstrap", "jackknife")) {
    f <- .ob_draws(d, vt)
    .ob_expect_empty(estimand(f, "aptt", "event.time", vartype = "none"),
                     "event.time", 3, vt)
    msg <- .ob_msg(tab <- estimand(f, "aptt", "event.time", ci.method = "normal"))
    expect_identical(msg, NA_character_, info = vt)
    if (!is.na(msg)) next
    .ob_expect_empty(tab, "event.time", 3, vt)
    .ob_expect_table(tab[tab$event.time != 3, ],
                     .ob_hand(f, "aptt", f$T.on, .ob_treated(f)), vt)
  }
})

## -- 11. the calendar plot whose smooth line has two periods --------------------

## The points of the plot are right, and its line has the periods `at` and goes
## through the points there.
.ob_expect_line <- function(r, want, at, info = NULL) {
  expect_equal(.ob_points(r), want, tolerance = 1e-10, info = info)
  z <- r$data$fit
  z <- z[z$time %in% at, ]
  expect_equal(as.numeric(z$time), at, info = info)
  y <- want$att[match(at, want$time)]
  expect_equal(as.numeric(z[[1]]), y, tolerance = 1e-10, info = info)
  k <- which(.ob_geoms(r$p) == "GeomLine")
  expect_length(k, 1L)
  drawn <- ggplot2::layer_data(r$p, k)
  expect_equal(drawn$y[match(at, drawn$x)], y, tolerance = 1e-10, info = info)
}

test_that("11: treated cells with the chosen value in two periods", {
  ## adjacent periods, two apart, and three periods, which worked
  for (periods in list(c(9, 10), c(8, 11), c(8, 9, 10))) {
    d <- .ob_d
    d$V <- 1 + (d$D == 0 & (d$i + d$t) %% 2 == 0)
    d$V[d$D == 1 & d$t %in% periods & d$i %% 3 > 0] <- 2
    for (se in c(FALSE, TRUE)) {
      f <- if (se) .ob_fit(d, "V", se = TRUE, nboots = 20, seed = 1) else .ob_fit(d, "V")
      info <- paste(paste(periods, collapse = " "), "se", se)
      want <- .ob_periods(f, d, "V", function(x) x == 2)
      expect_equal(want$time, 1990 + 3 * periods, info = info)
      r <- .ob_plot(f, type = "calendar", covariate = "V", covariate.value = 2,
                    return.data = TRUE, loess = TRUE)
      if (length(periods) == 2) {
        .ob_expect_line(r, want, want$time, info)
      } else {
        expect_equal(.ob_points(r), want, tolerance = 1e-10, info = info)
        expect_equal(as.numeric(r$data$fit$time), want$time, info = info)
      }
    }
  }
})

## 20 units, 9 periods, nine units treated in the last two.
.ob_two <- local({
  set.seed(6)
  start <- rep(Inf, 20)
  start[sample(20, 9)] <- 8
  d <- .ob_long(start, TT = 9)
  d$Y <- stats::rnorm(20)[d$i] + stats::rnorm(9)[d$t] +
    d$D * (1 + stats::rnorm(20)[d$i]) + stats::rnorm(nrow(d), sd = 0.5)
  d[sample(nrow(d)), ]
})
.ob_two.fits <- list(
  fe = .ob_fit(.ob_two),
  fe.se = .ob_fit(.ob_two, se = TRUE, nboots = 20, seed = 1),
  gsynth = .ob_fit(.ob_two, method = "gsynth", r = 1),
  gsynth.se = .ob_fit(.ob_two, method = "gsynth", r = 1, se = TRUE, nboots = 20, seed = 1))

test_that("11: two treated periods, by time since treatment", {
  for (nm in names(.ob_two.fits)) {
    f <- .ob_two.fits[[nm]]
    r <- .ob_plot(f, type = "calendar", relative.time = TRUE, return.data = TRUE,
                  loess = TRUE)
    want <- .ob_periods(f, .ob_two, relative = TRUE)
    .ob_expect_line(r, want, 1:2, nm)
    expect_equal(as.numeric(r$data$fit$time), want$time, info = nm)
  }
})

test_that("11: two treated periods, by calendar time", {
  for (nm in names(.ob_two.fits)) {
    f <- .ob_two.fits[[nm]]
    msg <- .ob_msg(r <- .ob_plot(f, type = "calendar", return.data = TRUE, loess = TRUE))
    expect_identical(msg, NA_character_, info = nm)
    want <- .ob_periods(f, .ob_two)
    if (is.na(msg)) .ob_expect_line(r, want, want$time, nm)
  }
})

## -- 12. fect_carryover() counts from the end of the spell ----------------------

## 22 units, 11 periods, two groups of eleven, six units of each with a spell of
## two or three periods. One unit is treated twice.
.ob_spells <- function(seed = 1) {
  set.seed(seed)
  d <- .ob_long(c(4, 4, 5, 5, 6, 6, rep(Inf, 5), 4, 5, 5, 6, 6, 7, rep(Inf, 5)),
                c(6, 7, 7, 8, 8, 9, rep(Inf, 5), 6, 7, 8, 8, 9, 9, rep(Inf, 5)), TT = 11)
  d$D[d$i == 1 & d$t %in% 9:10] <- 1L
  south <- d$i > 11
  d$m <- ifelse(south, "south", "north")
  d$Y <- stats::rnorm(22)[d$i] + stats::rnorm(11)[d$t] + 0.1 * south * d$t +
    d$D * (1 + 0.5 * south) + stats::rnorm(nrow(d), sd = 0.7)
  .ob_since(d)
}

## Adds `k`: the periods since the end of the unit's last spell, 1 in the first
## untreated row after it, whether or not the row has an outcome.
.ob_since <- function(d) {
  d <- d[order(d$i, d$t), ]
  d$k <- NA_real_
  for (u in split(seq_len(nrow(d)), d$i)) {
    first <- NA
    for (j in seq_along(u)[-1]) {
      if (d$D[u[j]] == 1) first <- NA
      else if (d$D[u[j - 1]] == 1) first <- d$t[u[j]]
      d$k[u[j]] <- d$t[u[j]] - first + 1
    }
  }
  d
}

## The mean held-out gap by period after a spell, for north, south and their
## difference. First stage: lm() in each group, with unit and period effects, on
## the untreated rows that are not held out.
.ob_gaps <- function(d, L) {
  held <- d$k %in% seq_len(L)
  g <- vapply(c("north", "south"), function(m) {
    own <- d$m == m & !is.na(d$Y)
    a <- stats::lm(Y ~ factor(i) + factor(t), data = d[own & d$D == 0 & !held, ])
    at <- d[own & held, ]
    gap <- at$Y - stats::predict(a, at)
    as.numeric(tapply(gap, factor(at$k, levels = seq_len(L)), mean))
  }, numeric(L))
  g <- matrix(g, nrow = L)
  cbind(north = g[, 1], south = g[, 2], difference = g[, 2] - g[, 1])
}

## The same from fect_carryover(): a column of its table, by period and term.
.ob_reported <- function(e, L, v = "estimate") {
  out <- matrix(NA_real_, L, 3, dimnames = list(NULL, c("north", "south", "difference")))
  out[cbind(e$period.after, match(e$term, colnames(out)))] <- e[[v]]
  out[is.nan(out)] <- NA
  out
}

.ob_spell.panels <- local({
  d <- .ob_spells()
  no.outcome <- function(rows) {
    d$Y[rows] <- NA
    d
  }
  list(complete = d,
       ## the first period after the spell of a unit of each group
       first = no.outcome(d$i %in% c(3, 13) & d$k %in% 1),
       second = no.outcome(d$i %in% c(4, 14) & d$k %in% 2),
       first.two = no.outcome(d$i == 3 & d$k %in% 1:2),
       ## between two spells
       between = no.outcome(d$i == 1 & d$k %in% 1),
       last.treated = no.outcome((d$i == 2 & d$t == 6) | (d$i == 14 & d$t == 7)),
       ## a group without any outcome in that period
       south.first = no.outcome(d$i > 11 & d$k %in% 1),
       absent.first = .ob_since(d[!(d$i %in% c(3, 13) & d$k %in% 1), ]),
       absent.second = .ob_since(d[!(d$i == 3 & d$k %in% 2), ]),
       absent.last = .ob_since(d[!(d$i == 2 & d$t == 6), ]))
})

test_that("12: periods after a spell are counted by the treatment column", {
  for (nm in names(.ob_spell.panels)) {
    d <- .ob_spell.panels[[nm]]
    f <- .ob_fit(d[sample(nrow(d)), ], moderator = "m")
    after <- !is.na(d$k)
    expect_equal(.ob_get(f$T.off, .ob_at(f, d))[after], d$k[after], info = nm)
    for (L in 1:3) {
      ## with L = 1 no period of south could be compared
      if (nm == "south.first" && L == 1) next
      info <- paste(nm, "L", L)
      r <- suppressMessages(fect_carryover(f, L = L, nboots = 0))
      expect_equal(.ob_reported(r$estimates, L), .ob_gaps(d, L), tolerance = 1e-8,
                   info = info)
      expect_equal(unname(r$n.unsupported), 0, info = info)
    }
  }
  ## the period without an outcome is one that would have been held out
  a <- .ob_gaps(.ob_spell.panels$complete, 1)
  expect_gt(max(abs(a - .ob_gaps(.ob_spell.panels$first, 1))), 0.01)
})

test_that("12: the message says why there is no difference to report", {
  d <- .ob_spells()
  south <- d$m == "south"
  ask <- function(rows, L) {
    d$Y[rows] <- NA
    f <- .ob_fit(d[sample(nrow(d)), ], moderator = "m")
    e <- NULL
    msg <- .ob_msg(e <- suppressMessages(fect_carryover(f, L = L, nboots = 0))$estimates)
    list(msg = msg, estimates = e, gaps = if (is.na(msg)) .ob_gaps(d, L))
  }
  ## south has outcomes only from the 3rd period after a spell
  late <- south & d$k %in% 1:2
  for (L in 1:2) {
    r <- ask(late, L)
    expect_match(r$msg, paste("No untreated periods with an outcome follow a",
                              "treatment spell within L =", L), fixed = TRUE)
    expect_match(r$msg, "m = south", fixed = TRUE)
    expect_no_match(r$msg, "north")
    expect_no_match(r$msg, "not in the same period")
  }
  ## the numbers, once L reaches that period
  r <- ask(late, 3)
  expect_identical(r$msg, NA_character_)
  expect_equal(.ob_reported(r$estimates, 3), r$gaps, tolerance = 1e-8)
  expect_true(is.finite(.ob_reported(r$estimates, 3)[3, "difference"]))
  ## the other group
  r <- ask(!south & d$k %in% 1, 1)
  expect_match(r$msg, "within L = 1", fixed = TRUE)
  expect_match(r$msg, "m = north", fixed = TRUE)
  expect_no_match(r$msg, "south")
  ## north has outcomes only in the 1st of the two periods, south in the 2nd
  split <- (south & d$k %in% 1) | (!south & d$k %in% 2)
  r <- ask(split, 2)
  expect_match(r$msg, "not in the same period", fixed = TRUE)
  expect_no_match(r$msg, "No untreated periods")
  ## in the 3rd period both have them
  r <- ask(split, 3)
  expect_identical(r$msg, NA_character_)
  expect_equal(.ob_reported(r$estimates, 3), r$gaps, tolerance = 1e-8)
  expect_true(is.finite(.ob_reported(r$estimates, 3)[3, "difference"]))
})

test_that("12: the jackknife SE leaves one unit out at a time", {
  for (nm in c("complete", "first")) {
    d <- .ob_spell.panels[[nm]]
    f <- .ob_fit(d[sample(nrow(d)), ], moderator = "m")
    for (L in 1:2) {
      info <- paste(nm, "L", L)
      e <- suppressMessages(fect_carryover(f, L = L, vartype = "jackknife"))$estimates
      est <- .ob_gaps(d, L)
      th <- vapply(1:22, function(j) .ob_gaps(d[d$i != j, ], L), est)
      dim(th) <- c(length(est), 22)
      se <- array(apply(th, 1, function(v) sqrt(21 / 22 * sum((v - mean(v))^2))), dim(est))
      expect_equal(unname(.ob_reported(e, L, "se")), se, tolerance = 1e-8, info = info)
      z <- stats::qnorm(0.975)
      expect_equal(unname(.ob_reported(e, L, "ci.lower")), unname(est) - z * se,
                   tolerance = 1e-8, info = info)
      expect_equal(unname(.ob_reported(e, L, "ci.upper")), unname(est) + z * se,
                   tolerance = 1e-8, info = info)
    }
  }
})
