## ---------------------------------------------------------------
## Event times of fect_moderate(), fect_pb() and fect_cm(): 1, 2, ... from the
## first treated period of a spell, -1, -2, ... back from the last untreated
## period before it. A period with a known treatment counts, with or without an
## outcome (or a covariate, with na.rm = TRUE). fect_carryover() counts the periods
## after a spell in the same way.
## Expected values are worked out here: event times from the treatment column,
## gaps from lm() on the untreated rows, or effects known by construction. Rows
## are shuffled, ids are in no order and periods are not 1..T.
## Self-contained: helpers are prefixed .et_.
## ---------------------------------------------------------------

skip_on_cran()

## -- panels ---------------------------------------------------------------------

## One row per unit and period. `treated` lists each unit's treated periods. M is
## the moderator, H a unit-level variable for fect_cm(), X a covariate.
.et_panel <- function(treated, TT = 10, seed = 1, M = rep_len(0:1, length(treated))) {
  set.seed(seed)
  N <- length(treated)
  i <- rep(seq_len(N), each = TT)
  t <- rep(seq_len(TT), N)
  D <- as.integer(unlist(lapply(treated, function(a) seq_len(TT) %in% a)))
  H <- rep_len(c(0, 0, 1, 1, 1, 0, 0, 1), N)
  X <- stats::rnorm(N * TT)
  y0 <- stats::rnorm(N)[i] + stats::rnorm(TT)[t] + M[i] * stats::rnorm(TT)[t] + 0.8 * X
  d <- data.frame(i = i, t = t, id = sample(1000:9999, N)[i], time = 1990 + 3 * t,
                  M = M[i], H = H[i], D = D, X = X, y0 = y0,
                  Y = y0 + D * (1 + M[i] + 0.5 * H[i] + 0.4 * t) +
                    stats::rnorm(N * TT, sd = 0.5))
  d$rel <- .et_rel(d)
  d
}

## Treated periods of 36 units: each pattern twice (one unit in each moderator
## group), then never-treated units.
.et_36 <- function(...) {
  a <- rep(list(...), each = 2)
  c(a, rep(list(integer(0)), 36 - length(a)))
}

## Event times of one unit from its treatment, one value per period. A spell that
## starts in the first period has none: no untreated period comes before it. With
## `after`, the untreated periods counted from the end of the last spell.
.et_times <- function(D, after = FALSE) {
  s <- rep(NA_real_, length(D))
  r <- rle(D)
  end <- cumsum(r$lengths)
  for (j in seq_along(end)) {
    p <- seq(end[j] - r$lengths[j] + 1, end[j])
    if (after) {
      if (r$values[j] == 0 && j > 1) s[p] <- seq_along(p)
    } else {
      if (r$values[j] == 1 && j > 1) s[p] <- seq_along(p)
      if (r$values[j] == 0 && j < length(end)) s[p] <- -rev(seq_along(p))
    }
  }
  s
}

## Event times of the rows of a panel. The outcome plays no role. A period of the
## data in which a unit has no row keeps the status of the period before it, as in
## fit$T.on.
.et_rel <- function(d, ...) {
  periods <- sort(unique(d$t))
  s <- rep(NA_real_, nrow(d))
  for (k in split(seq_len(nrow(d)), d$i)) {
    D <- d$D[k][match(periods, d$t[k])]
    for (p in seq_along(D)[-1]) if (is.na(D[p])) D[p] <- D[p - 1]
    known <- !is.na(D)
    s[k] <- .et_times(D[known], ...)[match(d$t[k], periods[known])]
  }
  s
}

.et_blank <- function(d, rows, var = "Y") {
  d[[var]][rows] <- NA
  d
}

## -- calls ----------------------------------------------------------------------

.et_fit <- function(d, formula = Y ~ D, ...) {
  set.seed(99)
  suppressMessages(fect(formula, data = d[sample(nrow(d)), setdiff(names(d), "rel")],
                        index = c("id", "time"), moderator = "M", parallel = FALSE, ...))
}
.et_mod <- function(f, ..., nboots = 0) {
  suppressMessages(fect_moderate(f, nboots = nboots, heldout = FALSE, ...))
}
.et_pb <- function(f, ..., k = 2, nboots = 0) {
  suppressMessages(fect_pb(f, k = k, n.single = 2, nboots = nboots, ...))
}
.et_cm <- function(f, d, ..., nboots = 0) {
  suppressMessages(fect_cm(f, gps = ~ H, data = d, k = 2, nboots = nboots, ...))
}

## -- the calculation by hand ----------------------------------------------------

## Gaps from lm() on the rows in `fit`: unit effects, period effects of each
## moderator group and, with `x`, a covariate. A row whose unit or whose period
## (in its group) has no row in `fit` has no gap.
.et_gaps <- function(d, fit, x = FALSE) {
  use <- !is.na(d$Y) & (!x | !is.na(d$X))
  fit <- which(fit & use)
  p <- paste(d$M, d$t)
  z <- data.frame(y = d$Y, u = factor(d$i, unique(d$i[fit])), p = factor(p, unique(p[fit])),
                  x = d$X)
  r <- stats::lm(if (x) y ~ u + p + x else y ~ u + p, data = z[fit, ])
  ## within each group, every unit and period effect is estimated
  stopifnot(r$rank == nlevels(z$u) + nlevels(z$p) - length(unique(d$M[fit])) + x)
  k <- which(use & !is.na(z$u) & !is.na(z$p))
  g <- rep(NA_real_, nrow(d))
  g[k] <- d$Y[k] - suppressWarnings(stats::predict(r, z[k, ]))
  g
}

## Inverse probability weights: a logit of the moderator on H over the treated
## cells with an outcome (and the covariate, with `x`).
.et_weights <- function(d, x) {
  r <- stats::glm(M ~ H, stats::binomial,
                  data = d[d$D == 1 & !is.na(d$Y) & (!x | !is.na(d$X)), ])
  p <- stats::predict(r, d, type = "response")
  ifelse(d$M == 1, 1 / p, 1 / (1 - p))
}

## Mean gaps of the two groups and their difference: all treated cells (post,
## lev1, lev2), by event time (post_s, ...), the last k untreated periods held out
## together (ho_j, ...), and earlier ones held out one at a time (loo_j). With
## `cm`, weighted means.
.et_hand <- function(d, k = 0, singles = NULL, x = FALSE, cm = FALSE) {
  g <- .et_gaps(d, d$D == 0, x)
  w <- if (cm) .et_weights(d, x) else rep(1, nrow(d))
  two <- function(g, cells, names) {
    v <- vapply(0:1, function(m) {
      c <- which(cells & d$M == m & !is.na(g))
      if (length(c)) sum(w[c] * g[c]) / sum(w[c]) else NA_real_
    }, numeric(1))
    stats::setNames(c(v[2] - v[1], v), names)
  }
  out <- two(g, d$D == 1, c("post", "lev1", "lev2"))
  for (s in sort(unique(d$rel[d$D == 1 & !is.na(g)]))) {
    out <- c(out, two(g, d$D == 1 & d$rel %in% s, paste0(c("post_", "lev1_", "lev2_"), s)))
  }
  if (k > 0) {
    h <- .et_gaps(d, d$D == 0 & !d$rel %in% -seq_len(k), x)
    for (j in seq_len(k)) {
      out <- c(out, two(h, d$D == 0 & d$rel %in% -j, paste0(c("ho_", "holev1_", "holev2_"), j)))
    }
  }
  for (j in singles) {
    h <- .et_gaps(d, d$D == 0 & !d$rel %in% -j, x)
    out <- c(out, two(h, d$D == 0 & d$rel %in% -j, paste0("loo_", j))[1])
  }
  out
}

## The panel of a draw: each drawn unit is a unit of its own and keeps the event
## times it has in the data.
.et_draw <- function(d, ids) {
  do.call(rbind, lapply(seq_along(ids), function(j) transform(d[d$id == ids[j], ], i = j)))
}

## -- comparisons ----------------------------------------------------------------

## Numbers of a tool, named as in .et_hand(), from the tables it returns.
.et_got <- function(r) {
  if (inherits(r, "fect_moderate")) {
    b <- r$by.time
    e <- r$estimates
    v <- c(e$estimate[match(c("EM contrast: 1 - 0", "EM level: 0", "EM level: 1"), e$term)],
           b$estimate)
    n <- c("post", "lev1", "lev2",
           paste0(c(contrast = "post_", "0" = "lev1_", "1" = "lev2_")[b$term], b$event.time))
  } else if (inherits(r, "fect_pb")) {
    e <- r$estimates
    v <- e$estimate
    n <- paste0(c("held-out (block)" = "ho_", "held-out (single)" = "loo_",
                  "post-treatment" = "post_")[e$type], abs(e$event.time))
  } else {
    e <- r$estimates
    v <- c(e$estimate[match(c("CM contrast: 1 - 0", "CM level: 0", "CM level: 1"), e$term)],
           r$by.time$estimate, r$heldout$estimate)
    n <- c("post", "lev1", "lev2", paste0("post_", r$by.time$event.time),
           paste0("ho_", -r$heldout$event.time))
  }
  v <- stats::setNames(v, n)
  v[!is.na(v)]
}

## The tool reports the numbers in `want` whose names match `which`, and no others.
.et_expect <- function(got, want, which, info = NULL, tolerance = 1e-8) {
  want <- want[!is.na(want) & grepl(which, names(want))]
  expect_setequal(names(got), names(want))
  expect_equal(got[names(want)], want, tolerance = tolerance, info = info)
}
.et_all <- list(mod = "^(post|lev)", pb = "^(post_|ho_|loo_)", cm = "^(post|ho_|lev.$)")

## Held-out means of each group.
.et_expect_groups <- function(r, want, info = NULL) {
  want <- want[!is.na(want) & grepl("^holev", names(want))]
  expect_equal(r$pt[names(want)], want, tolerance = 1e-8, info = info)
}

test_that("the event times used below are counted from the treatment", {
  expect_equal(.et_times(c(0, 0, 0, 1, 1, 0, 0, 1)), c(-3, -2, -1, 1, 2, -2, -1, 1))
  expect_equal(.et_times(c(1, 1, 0, 1, 0)), c(NA, NA, -1, 1, NA))
  expect_equal(.et_times(rep(0, 4)), rep(NA_real_, 4))
  expect_equal(.et_times(c(0, 1, 0, 0, 1, 0), after = TRUE), c(NA, NA, 1, 2, NA, 1))
  d <- .et_panel(.et_36(5:10, c(4:5, 8:10)))
  expect_equal(d$rel[d$i == 1], c(-4:-1, 1:6))
  expect_equal(d$rel[d$i == 3], c(-3:-1, 1:2, -2:-1, 1:3))
  expect_equal(.et_rel(d, after = TRUE)[d$i == 3], c(rep(NA, 5), 1:2, rep(NA, 3)))
})

## -- 1. periods without an outcome count ----------------------------------------

## Outcomes without noise: at event time s the effect is s in group 0 and 2s in
## group 1, before treatment 10 + |s| and 20 + 3|s| in the last two untreated
## periods if `pre`. So an estimate shows which event time its cells have.
.et_exact <- function(d, pre = FALSE) {
  s <- d$rel
  e <- ifelse(d$D == 1, s * (1 + d$M), 0)
  if (pre) {
    p <- which(s %in% -(1:2))
    e[p] <- (10 + 20 * d$M - s * (1 + 2 * d$M))[p]
  }
  d$Y <- ifelse(is.na(d$Y), NA, d$y0 + e)
  d
}

.et_d <- .et_panel(.et_36(5:10, 6:10, 7:10, 8:10), seed = 3)

## Rows without an outcome. The third pattern leaves the first treated period of
## every treated unit empty, so no cell has event time 1.
.et_holes <- with(.et_d, list(
  first = i %in% c(1, 2, 5) & rel %in% 1,
  "first two" = i %in% c(1, 2, 5) & rel %in% 1:2,
  "all first" = rel %in% 1,
  middle = i %in% c(1, 2, 3) & rel %in% 2:3,
  "last untreated" = i %in% c(1, 4, 5) & rel %in% -1,
  "both sides" = i %in% c(3, 4, 7) & rel %in% c(-2, -1, 1, 2)))

test_that("a period without an outcome counts, whether the outcome or a covariate is missing", {
  for (nm in names(.et_holes)) {
    for (v in c("Y", "X")) {
      info <- paste(nm, v)
      fit <- function(d) {
        if (v == "Y") .et_fit(d) else .et_fit(d, Y ~ D + X, na.rm = TRUE)
      }
      d <- .et_blank(.et_exact(.et_d), .et_holes[[nm]], v)
      if (v == "Y") d$Y <- d$Y - 0.8 * d$X
      s <- sort(unique(d$rel[d$D == 1 & !.et_holes[[nm]]]))
      expect_identical(1 %in% s, nm != "all first", info = info)
      f <- fit(d)
      b <- .et_mod(f)$by.time
      b <- b[!is.na(b$estimate), ]
      expect_equal(b$event.time[b$term == "0"], s, info = info)
      expect_equal(b$estimate[b$term == "0"], s, tolerance = 1e-8, info = info)
      expect_equal(b$estimate[b$term == "1"], 2 * s, tolerance = 1e-8, info = info)
      expect_equal(b$estimate[b$term == "contrast"], s, tolerance = 1e-8, info = info)
      b <- .et_cm(f, d)$by.time
      b <- b[!is.na(b$estimate), ]
      expect_equal(b$event.time, s, info = info)
      expect_equal(b$estimate, s, tolerance = 1e-8, info = info)

      ## the last two untreated periods, held out: group 1 minus group 0
      d <- .et_blank(.et_exact(.et_d, pre = TRUE), .et_holes[[nm]], v)
      if (v == "Y") d$Y <- d$Y - 0.8 * d$X
      f <- fit(d)
      h <- .et_pb(f)
      e <- h$estimates[h$estimates$type == "held-out (block)", ]
      expect_equal(e$event.time, c(-2, -1), info = info)
      expect_equal(e$estimate, c(24, 22), tolerance = 1e-8, info = info)
      expect_equal(unname(h$pt[c("holev1_1", "holev2_1", "holev1_2", "holev2_2")]),
                   c(11, 33, 12, 36), tolerance = 1e-8, info = info)
      e <- .et_cm(f, d)$heldout
      expect_equal(e$event.time, c(-1, -2), info = info)
      expect_equal(e$estimate, c(22, 24), tolerance = 1e-8, info = info)
    }
  }
})

test_that("a continuous moderator uses the same event times", {
  d <- .et_panel(.et_36(5:10, 6:10, 7:10, 8:10), seed = 3,
                 M = round(seq(-1, 1, length.out = 36)[c(rbind(1:18, 36:19))], 2))
  d <- .et_exact(d)
  d$Y <- d$Y - 0.8 * d$X
  hole <- d$i %in% c(1, 2, 5) & d$rel %in% 1:2
  b <- .et_mod(.et_fit(.et_blank(d, hole)))$by.time
  ## the slope of the effect s * (1 + M) on M is s
  expect_equal(b$event.time, 1:6)
  expect_equal(b$estimate, 1:6, tolerance = 1e-8)
})

## -- 2 and 3. against the calculation by hand -------------------------------------

.et_spells <- .et_panel(.et_36(c(4:5, 8:10), c(5:6, 9), c(3:4, 6:7, 10), c(6:7, 9:10)),
                        seed = 4)
## Holes at random, in rows with an event time close to the start of a spell and in
## rows without one.
.et_random <- function(d, var = "Y", seed = 8) {
  set.seed(seed)
  near <- which(d$rel %in% -3:3)
  .et_blank(d, c(sample(near, 14), sample(which(is.na(d$rel)), 40)), var)
}

## data, whether the fit has the covariate, and na.rm
.et_cases <- list(
  "first treated period" = list(.et_blank(.et_d, .et_holes[["first two"]])),
  "scattered" = list(.et_random(.et_d)),
  "scattered, with a covariate" = list(.et_random(.et_d), x = TRUE),
  "covariate missing" = list(.et_random(.et_d, "X"), x = TRUE, na.rm = TRUE),
  "several spells, scattered" = list(.et_random(.et_spells)),
  ## the only untreated period between two spells
  "between two spells" = list(.et_blank(.et_spells, with(.et_spells, i %in% 5:6 & t == 5))),
  ## untreated outcomes only after the first spell
  "none before treatment" = list(.et_blank(.et_spells, with(.et_spells, i %in% 1:2 & t < 4))))
.et_cases <- lapply(.et_cases, function(a) {
  a <- list(d = a[[1]], x = isTRUE(a$x), na.rm = isTRUE(a$na.rm))
  a$f <- .et_fit(a$d, if (a$x) Y ~ D + X else Y ~ D, na.rm = a$na.rm)
  a$want <- .et_hand(a$d, k = 2, singles = 3:4, x = a$x)
  a
})

test_that("a missing period between two spells separates them", {
  d <- .et_cases[["between two spells"]]$d
  expect_equal(d$rel[d$i == 5 & d$t %in% 3:8], c(1, 2, -1, 1, 2, -2))
  expect_true(is.na(d$Y[d$i == 5 & d$t == 5]))
  d <- .et_cases[["none before treatment"]]$d
  expect_equal(d$rel[d$i == 1 & d$D == 1], c(1, 2, 1, 2, 3))
  expect_true(all(is.na(d$Y[d$i == 1 & d$t < 4])))
})

test_that("fect_moderate() by event time equals the calculation by hand", {
  for (nm in names(.et_cases)) {
    a <- .et_cases[[nm]]
    .et_expect(.et_got(.et_mod(a$f)), a$want, .et_all$mod, info = nm)
  }
})

test_that("fect_pb() equals the calculation by hand", {
  for (nm in names(.et_cases)) {
    a <- .et_cases[[nm]]
    p <- .et_pb(a$f)
    .et_expect(.et_got(p), a$want, .et_all$pb, info = nm)
    .et_expect_groups(p, a$want, info = nm)
  }
})

## -- 4. fect_cm(), draws and the jackknife --------------------------------------

test_that("fect_cm() equals the calculation by hand", {
  for (nm in names(.et_cases)) {
    a <- .et_cases[[nm]]
    r <- .et_cm(a$f, a$d)
    want <- .et_hand(a$d, k = 2, x = a$x, cm = TRUE)
    .et_expect(.et_got(r), want, .et_all$cm, info = nm)
    .et_expect_groups(r, want, info = nm)
  }
})

## Draws of a tool against the same numbers worked out for each draw.
.et_expect_draws <- function(r, want, which, info = NULL) {
  expect_equal(nrow(r$draws), length(want), info = info)
  for (b in seq_along(want)) {
    v <- want[[b]]
    v <- v[!is.na(v) & grepl(which, names(v))]
    expect_equal(r$draws[b, names(v)], v, tolerance = 1e-8, info = paste(info, "draw", b))
  }
}

test_that("a bootstrap draw equals the calculation on the drawn units", {
  for (nm in c("scattered, with a covariate", "several spells, scattered")) {
    a <- .et_cases[[nm]]
    ids <- unique(a$d$id[order(a$d$i)])
    set.seed(5)
    ## within patterns of four units, so that a draw has cells everywhere
    draws <- lapply(1:3, function(b) {
      ids[unlist(lapply(split(1:36, rep(1:9, each = 4)), sample, replace = TRUE))]
    })
    hand <- function(...) lapply(draws, function(u) .et_hand(.et_draw(a$d, u), x = a$x, ...))
    .et_expect_draws(.et_mod(a$f, boot.units = draws), hand(), "^(post|lev)", nm)
    .et_expect_draws(.et_pb(a$f, boot.units = draws), hand(k = 2, singles = 3:4),
                     "^(post_|ho|loo_)", nm)
    .et_expect_draws(.et_cm(a$f, a$d, boot.units = draws), hand(k = 2, cm = TRUE),
                     "^(post|lev|ho)", nm)
  }
})

test_that("the jackknife equals the calculation without each unit", {
  a <- .et_cases[["first treated period"]]
  units <- unique(a$d$id)
  jse <- function(v) sqrt((length(v) - 1) / length(v) * sum((v - mean(v))^2))
  hand <- function(...) {
    lapply(units, function(u) .et_hand(a$d[a$d$id != u, ], x = a$x, ...))
  }
  check <- function(r, want, which, info) {
    ## the replicates are in no stated order: compare them sorted
    nm <- grep(which, names(a$want), value = TRUE)
    want <- do.call(rbind, lapply(want, function(v) stats::setNames(v[nm], nm)))
    ## at the last event time a group has one unit, so leaving it out gives none
    want <- want[, !apply(is.na(want), 2, any)]
    nm <- colnames(want)
    expect_true(all(c("post_1", "post_5") %in% nm))
    expect_equal(nrow(r$draws), length(units), info = info)
    for (v in nm) {
      expect_equal(sort(r$draws[, v]), sort(unname(want[, v])), tolerance = 1e-8,
                   info = paste(info, v))
    }
    apply(want, 2, jse)
  }
  r <- .et_mod(a$f, vartype = "jackknife", nboots = 1)
  se <- check(r, hand(), "^(post|lev)", "fect_moderate")
  b <- r$by.time[r$by.time$term == "contrast" & r$by.time$event.time < 6, ]
  expect_equal(b$se, unname(se[paste0("post_", b$event.time)]), tolerance = 1e-8)
  r <- .et_pb(a$f, vartype = "jackknife", nboots = 1)
  se <- check(r, hand(k = 2), "^(post_|ho_)", "fect_pb")
  e <- r$estimates[r$estimates$type == "held-out (block)", ]
  expect_equal(e$se, unname(se[paste0("ho_", -e$event.time)]), tolerance = 1e-8)
  r <- .et_cm(a$f, a$d, vartype = "jackknife", nboots = 1)
  se <- check(r, hand(k = 2, cm = TRUE), "^(post_|ho_)", "fect_cm")
  b <- r$by.time[r$by.time$event.time < 6, ]
  expect_equal(b$se, unname(se[paste0("post_", b$event.time)]), tolerance = 1e-8)
})

## -- 5. event.time ----------------------------------------------------------------

.et_table <- function(d, s) data.frame(id = d$id, time = d$time, s = s)

test_that("passing the right event times by hand gives the results of the default", {
  for (nm in c("scattered", "covariate missing", "several spells, scattered")) {
    a <- .et_cases[[nm]]
    et <- .et_table(a$d, a$d$rel)
    for (vt in c("bootstrap", "jackknife")) {
      info <- paste(nm, vt)
      one <- .et_mod(a$f, vartype = vt, nboots = 5, seed = 3)
      two <- .et_mod(a$f, vartype = vt, nboots = 5, seed = 3, event.time = et)
      expect_equal(one[c("estimates", "by.time", "pt", "draws")],
                   two[c("estimates", "by.time", "pt", "draws")], info = info)
      one <- .et_pb(a$f, vartype = vt, nboots = 5, seed = 3)
      two <- .et_pb(a$f, vartype = vt, nboots = 5, seed = 3, event.time = et)
      expect_equal(one[c("estimates", "wald", "equiv", "pt", "draws")],
                   two[c("estimates", "wald", "equiv", "pt", "draws")], info = info)
    }
  }
})

test_that("event.time replaces the numbering", {
  a <- .et_cases[["scattered"]]
  d <- a$d
  ## treated periods numbered by calendar period, untreated ones shifted by one
  s <- ifelse(d$D == 1, d$t, ifelse(d$rel == -1, NA, d$rel + 1))
  d$rel <- s
  want <- .et_hand(d, k = 2, singles = 3:4)
  expect_true(all(c("post_5", "post_10") %in% names(want)))
  .et_expect(.et_got(.et_mod(a$f, event.time = .et_table(d, s))), want, .et_all$mod)
  p <- .et_pb(a$f, event.time = .et_table(d, s))
  .et_expect(.et_got(p), want, .et_all$pb)
  .et_expect_groups(p, want)
  ## a treated cell without a number keeps its own event time
  d <- a$d
  s <- replace(d$rel + 20 * (d$D == 1), d$D == 1 & d$i %% 4 < 2, NA)
  d$rel <- ifelse(d$D == 1 & is.na(s), d$rel, s)
  .et_expect(.et_got(.et_mod(a$f, event.time = .et_table(d, s))), .et_hand(d), .et_all$mod)
})

## -- 6. panels in which every row has an outcome ----------------------------------

test_that("panels with every outcome keep their results", {
  panels <- list(
    staggered = .et_d,
    "several spells" = .et_spells,
    "treated from the first period" =
      .et_panel(.et_36(1:3, c(1:2, 6:8), 5:10, 6:8, 7:10), seed = 5))
  panels[["other periods"]] <- transform(.et_d, time = 2 * t)
  for (nm in names(panels)) {
    d <- panels[[nm]]
    expect_false(anyNA(d$Y))
    f <- .et_fit(d)
    want <- .et_hand(d, k = 2, singles = 3:4)
    .et_expect(.et_got(.et_mod(f)), want, .et_all$mod, info = nm)
    p <- .et_pb(f)
    .et_expect(.et_got(p), want, .et_all$pb, info = nm)
    .et_expect_groups(p, want, info = nm)
    .et_expect(.et_got(.et_cm(f, d)), .et_hand(d, k = 2, cm = TRUE), .et_all$cm, info = nm)
  }
})

test_that("the levels of the groups over all treated cells do not depend on event times", {
  for (nm in names(.et_cases)) {
    a <- .et_cases[[nm]]
    v <- c("post", "lev1", "lev2")
    expect_equal(.et_got(.et_mod(a$f))[v], a$want[v], tolerance = 1e-8, info = nm)
    expect_equal(.et_got(.et_cm(a$f, a$d))[v],
                 .et_hand(a$d, x = a$x, cm = TRUE)[v], tolerance = 1e-8, info = nm)
  }
})

## -- 7. rows that are not in the data -----------------------------------------------

test_that("without the row of the first treated period, the next treated row is 1", {
  gone <- with(.et_d, i %in% c(1, 2, 5) & rel %in% 1)
  d <- .et_d[!gone, ]
  d$rel <- .et_rel(d)
  expect_equal(d$rel[d$i == 1 & d$D == 1], 1:5)
  f <- .et_fit(d)
  ## event times as in the fit, where 0 is the last period before treatment
  at <- cbind(match(d$time, f$rawtime), match(d$id, f$id))
  on <- f$T.on[at]
  expect_equal(ifelse(on > 0, on, on - 1), d$rel)
  want <- .et_hand(d, k = 2, singles = 3:4)
  .et_expect(.et_got(.et_mod(f)), want, .et_all$mod)
  .et_expect(.et_got(.et_pb(f)), want, .et_all$pb)
  .et_expect(.et_got(.et_cm(f, d)), .et_hand(d, k = 2, cm = TRUE), .et_all$cm)
})

test_that("an absent row and a missing outcome are told apart", {
  ## the first treated period: no row for some units, no outcome for others
  d <- .et_blank(.et_d, with(.et_d, i %in% c(1, 4) & rel %in% 1))
  d <- d[!(d$i %in% c(2, 3) & d$rel %in% 1), ]
  d$rel <- .et_rel(d)
  expect_equal(d$rel[d$i == 2 & d$t > 5], 1:5)
  expect_equal(d$rel[d$i == 1 & d$t > 5], 2:6)
  .et_expect(.et_got(.et_mod(.et_fit(d))), .et_hand(d), .et_all$mod)
})

## The event times of a unit do not depend on the outcomes of other units.
test_that("a period in which no unit has an outcome counts", {
  d <- .et_blank(.et_d, .et_d$t == 6)
  ## unit 1 is treated from period 5 on, unit 3 from period 6 on, 5 from period 7 on
  expect_equal(d$rel[d$i == 1 & d$t %in% c(4, 5, 7, 8)], c(-1, 1, 3, 4))
  expect_equal(d$rel[d$i == 3 & d$t %in% c(4, 5, 7, 8)], c(-2, -1, 2, 3))
  expect_equal(d$rel[d$i == 5 & d$t %in% c(4, 5, 7, 8)], c(-3, -2, 1, 2))
  ## the only untreated period between two spells
  between <- .et_blank(.et_spells, .et_spells$t == 5)
  expect_equal(between$rel[between$i == 5 & between$t %in% 3:7], c(1, 2, -1, 1, 2))
  ## some units have no row in that period
  few <- d[!(d$t == 6 & d$i %in% c(2, 3, 5, 20)), ]
  few$rel <- .et_rel(few)
  expect_equal(few$rel[few$i == 2 & few$t %in% c(5, 7)], c(1, 3))
  for (a in list(list(d), list(between), list(few), list(d, TRUE))) {
    d <- a[[1]]
    f <- if (length(a) == 1) .et_fit(d) else .et_fit(d, na.rm = TRUE)
    want <- .et_hand(d, k = 2, singles = 3:4)
    .et_expect(.et_got(.et_mod(f)), want, .et_all$mod)
    .et_expect(.et_got(.et_pb(f)), want, .et_all$pb)
    .et_expect(.et_got(.et_cm(f, d)), .et_hand(d, k = 2, cm = TRUE), .et_all$cm)
  }
})

test_that("a period that is not in the data does not count", {
  d <- .et_d[.et_d$t != 6, ]
  d$rel <- .et_rel(d)
  expect_equal(d$rel[d$i == 1], c(-4:-1, 1:5))
  .et_expect(.et_got(.et_mod(.et_fit(d))), .et_hand(d), .et_all$mod)
})

## -- 8. a period without untreated outcomes --------------------------------------------

test_that("a period that fect() drops for lack of untreated outcomes still counts", {
  none <- .et_d$t == 6 & .et_d$D == 0
  blank <- .et_blank(.et_d, none)
  holes <- .et_blank(blank, with(.et_d, i %in% c(1, 4, 5) & rel %in% 1))
  for (d in list(blank, .et_d[!none, ], holes)) {
    ## unit 1 is treated from period 5 on: the dropped period is its second
    expect_equal(d$rel[d$i == 1 & d$t %in% 5:7], 1:3)
    expect_equal(.et_rel(d), d$rel)
    f <- .et_fit(d)
    expect_false((1990 + 3 * 6) %in% f$rawtime)
    want <- .et_hand(d, k = 2, singles = 3:4)
    .et_expect(.et_got(.et_mod(f)), want, .et_all$mod)
    .et_expect(.et_got(.et_pb(f)), want, .et_all$pb)
    .et_expect(.et_got(.et_cm(f, d)), .et_hand(d, k = 2, cm = TRUE), .et_all$cm)
  }
})

## -- 9. what estimand() suggests -----------------------------------------------------

test_that("the calls suggested when the draws of aptt or log.att are unreliable work", {
  ## 24 units, 8 periods; the first 8 are treated from period 6 on, or in periods 3
  ## to 5 for the carryover test. The tests hold out periods 4 and 5, and 6 and 7.
  d <- data.frame(id = rep(1:24, each = 8), time = rep(1:8, 24))
  tr <- d$id <= 8
  sign <- rep(c(1, -1), 12)
  settings <- list(
    none = list(D = 6:8, change = 6:8, rows = 1:3),
    placebo = list(D = 6:8, change = 4:5, rows = -1:0,
                   args = list(placeboTest = TRUE, placebo.period = c(-1, 0))),
    carryover = list(D = 3:5, change = 6:7, rows = 1:2,
                     args = list(carryoverTest = TRUE, carryover.period = c(1, 2))))
  for (test in names(settings)) {
    a <- settings[[test]]
    d$D <- as.integer(tr & d$time %in% a$D)
    for (type in c("aptt", "log.att")) {
      info <- paste(test, type)
      if (type == "aptt") {
        ## untreated outcomes are 1 or -1, so in some draws they average zero
        d$Y <- c(1, 1, 1, 1, 1, -1, -1, -1, sign[-(1:8)])[d$id] + 5 * d$D
      } else {
        ## outcomes are positive, but the untreated outcome of a treated unit is 0.3
        ## plus the change of the other units, which is 2 or -2 and averages zero
        d$Y <- ifelse(tr, 0.3 + 5 * d$D, 3 + 2 * sign[d$id] * (d$time %in% a$change))
      }
      fit <- suppressMessages(do.call(fect, c(
        list(Y ~ D, data = d, index = c("id", "time"), method = "fe", CV = FALSE,
             force = if (type == "aptt") "unit" else "two-way", se = TRUE, nboots = 60,
             keep.sims = TRUE, parallel = FALSE, seed = 1), a$args)))
      msg <- tryCatch({
        suppressWarnings(estimand(fit, type, "event.time", test = test))
        "no error"
      }, error = conditionMessage)
      expect_match(msg, "unreliable", info = info)
      expect_no_match(msg, "cells", info = info)
      ## the calls in the message, run as they are written
      calls <- regmatches(msg, gregexpr("estimand\\(fit,[^()]*\\)", msg))[[1]]
      expect_true(any(grepl("vartype = \"none\"", calls, fixed = TRUE)), info = info)
      expect_true(any(grepl("\"att\"", calls, fixed = TRUE)), info = info)
      for (call in calls) {
        if (test == "none") expect_no_match(call, "test *=", info = info)
        else expect_match(call, paste0("test = \"", test, "\""), fixed = TRUE, info = info)
        r <- tryCatch(suppressWarnings(eval(parse(text = call))), error = conditionMessage)
        expect_true(is.data.frame(r), info = paste(info, call, if (is.character(r)) r))
        if (!is.data.frame(r)) next
        if (test == "none") r <- r[r$event.time > 0, ]
        expect_setequal(r$event.time, a$rows)
        expect_true(all(is.finite(r$estimate)), info = paste(info, call))
      }
    }
  }
})

## -- 10. periods after a spell, fect_carryover() -----------------------------------------

## Mean gaps by period after a spell, the first L held out together: group 0,
## group 1 and their difference. First stage from lm(), as above.
.et_hand_after <- function(d, L, x = FALSE) {
  k <- d$after
  g <- .et_gaps(d, d$D == 0 & !k %in% seq_len(L), x)
  v <- vapply(0:1, function(m) {
    vapply(seq_len(L), function(j) {
      v <- g[d$D == 0 & k %in% j & d$M == m & !is.na(g)]
      if (length(v)) mean(v) else NA_real_
    }, numeric(1))
  }, numeric(L))
  v <- matrix(v, nrow = L)
  cbind("0" = v[, 1], "1" = v[, 2], difference = v[, 2] - v[, 1])
}

.et_after <- function(e, L) {
  v <- matrix(NA_real_, L, 3, dimnames = list(NULL, c("0", "1", "difference")))
  v[cbind(e$period.after, match(e$term, colnames(v)))] <- e$estimate
  v[is.nan(v)] <- NA
  v
}

test_that("fect_carryover() counts the periods after a spell by the treatment", {
  ## one pattern is treated from the first period on, two have a second spell
  d <- .et_panel(.et_36(3:5, 4:6, 5:7, c(4:5, 9:10), 1:5, c(3:4, 8)), seed = 6)
  d$after <- .et_rel(d, after = TRUE)
  expect_equal(d$after[d$i == 7], c(rep(NA, 5), 1:3, NA, NA))
  expect_equal(d$after[d$i == 9], c(rep(NA, 5), 1:5))
  first <- d$i %in% c(1, 2, 7) & d$after %in% 1
  two <- d$i %in% c(1, 4, 9) & d$after %in% 1:2
  gone <- d[!(d$i %in% c(1, 4) & d$after %in% 1), ]
  gone$after <- .et_rel(gone, after = TRUE)
  expect_equal(gone$after[gone$i == 1 & gone$t > 6], 1:4)
  panels <- list(
    complete = d,
    "first period" = .et_blank(d, first),
    "first two periods" = .et_blank(d, two),
    "last treated period" = .et_blank(d, d$i %in% c(1, 4) & d$rel %in% 3),
    "nobody has an outcome in period 6" = .et_blank(d, d$t == 6),
    "no untreated outcome in period 6" = .et_blank(d, d$t == 6 & d$D == 0),
    "no row for the first period" = gone)
  for (nm in names(panels)) {
    p <- panels[[nm]]
    for (na.rm in c(FALSE, TRUE)) {
      f <- .et_fit(p, na.rm = na.rm)
      for (L in 1:3) {
        e <- suppressMessages(fect_carryover(f, L = L, nboots = 0))$estimates
        expect_equal(.et_after(e, L), .et_hand_after(p, L), tolerance = 1e-8,
                     info = paste(nm, "na.rm", na.rm, "L", L))
      }
    }
  }
  ## a covariate is missing instead
  for (rows in list(first, two, d$t == 6)) {
    p <- .et_blank(d, rows, "X")
    f <- .et_fit(p, Y ~ D + X, na.rm = TRUE)
    e <- suppressMessages(fect_carryover(f, L = 2, nboots = 0))$estimates
    expect_equal(.et_after(e, 2), .et_hand_after(p, 2, x = TRUE), tolerance = 1e-8)
  }
})
