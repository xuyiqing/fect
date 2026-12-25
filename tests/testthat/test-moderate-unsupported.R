## ---------------------------------------------------------------
## The moderator tools in periods whose period effect cannot be estimated.
## fect_moderate(), fect_pb(), fect_cm() and fect_carryover() count the target
## cells in such periods (n.unsupported); fect_moderate() and fect_pb() take
## unsupported = "reference" (the default: the gap uses the reference period's
## effect) or "drop" (the cell is left out, in every refit by that refit's
## own cells). The expected values come from lm() on the untreated cells:
## unit effects, period effects and period effects times the moderator.
## Self-contained: helpers are prefixed .mu_.
## ---------------------------------------------------------------

## A panel from each unit's first treated period and its first period after
## treatment (Inf: none), and a moderator fixed within units. `rel` is the
## event time of the moderator tools: 1 is the first treated period, -1 the
## one before it, NA for never-treated units and after a spell.
.mu_panel <- function(start, stop.at = rep(Inf, length(start)), m, TT, seed) {
  set.seed(seed)
  N <- length(start)
  u <- rep(seq_len(N), each = TT)
  t <- rep(seq_len(TT), N)
  D <- as.integer(t >= start[u] & t < stop.at[u])
  rel <- ifelse(t >= start[u], t - start[u] + 1, t - start[u])
  rel[!is.finite(start[u]) | t >= stop.at[u]] <- NA
  mu <- if (is.numeric(m)) m else as.numeric(factor(m)) - 1
  y <- rnorm(N)[u] + rnorm(TT)[t] + mu[u] * seq(0, 1, length.out = TT)[t] +
    D * (1 + 0.5 * mu[u]) + rnorm(N * TT, sd = 0.7)
  data.frame(u = u, t = t, y = y, D = D, m = m[u], rel = rel, H = rnorm(N)[u])
}

.mu_fit <- function(d, ...) {
  suppressMessages(fect(y ~ D, data = d, index = c("u", "t"), moderator = "m",
                        se = FALSE, parallel = FALSE, ...))
}

## Periods whose effect the cells in `fit` can estimate: two distinct
## moderator values for effects linear in the moderator.
.mu_ok <- function(d, fit, need = 2L) {
  n <- vapply(seq_len(max(d$t)), function(s) {
    length(unique(d$m[fit & d$t == s]))
  }, 0L)
  n[d$t] >= need
}

## Gaps from lm() on the cells in `fit`, period 1 the reference and the
## moderator centred at `center`. A coefficient that cannot be estimated is
## zero, so a cell in a period without untreated cells is compared with its
## unit's outcome in the reference period; `drop` makes such a gap missing.
.mu_gaps <- function(d, fit, drop, center, main = FALSE) {
  TT <- max(d$t)
  U <- outer(d$u, sort(unique(d$u)), "==") * 1
  P <- outer(d$t, 2:TT, "==") * 1
  X <- cbind(U, P, P * (d$m - center), if (main) d$m - center)
  b <- stats::coef(stats::lm(y ~ 0 + X, data = list(y = d$y[fit], X = X[fit, ])))
  b[is.na(b)] <- 0
  g <- d$y - as.vector(X %*% b)
  g[!d$u %in% d$u[fit]] <- NA
  if (drop) g[!.mu_ok(d, fit)] <- NA
  g
}

.mu_slope <- function(g, m) {
  ok <- is.finite(g)
  if (length(unique(m[ok])) < 2L) return(NA_real_)
  stats::coef(stats::lm(g[ok] ~ m[ok]))[[2]]
}

## Slopes of the gaps on the moderator, by hand: all treated cells (post), by
## event time (post_s), the last k periods before treatment held out together
## (ho_j) and earlier ones held out one at a time (loo_s).
.mu_slopes <- function(d, drop, center, k = 0, singles = NULL, main = FALSE) {
  g <- .mu_gaps(d, d$D == 0, drop, center, main)
  out <- c(post = .mu_slope(g[d$D == 1], d$m[d$D == 1]))
  for (s in sort(unique(d$rel[d$D == 1]))) {
    i <- which(d$D == 1 & d$rel == s)
    out[paste0("post_", s)] <- .mu_slope(g[i], d$m[i])
  }
  if (k > 0) {
    ho <- d$rel %in% -seq_len(k)
    g <- .mu_gaps(d, d$D == 0 & !ho, drop, center, main)
    for (j in seq_len(k)) {
      i <- which(d$rel == -j)
      out[paste0("ho_", j)] <- .mu_slope(g[i], d$m[i])
    }
  }
  for (s in singles) {
    i <- which(d$rel == -s)
    g <- .mu_gaps(d, d$D == 0 & !d$rel %in% -s, drop, center, main)
    out[paste0("loo_", s)] <- .mu_slope(g[i], d$m[i])
  }
  out
}

## The panel of a draw: each drawn unit is a unit of its own.
.mu_draw <- function(d, units) {
  do.call(rbind, lapply(seq_along(units), function(j) {
    transform(d[d$u == units[j], ], u = j)
  }))
}

## Value of a call and the messages it gave; other conditions pass through.
.mu_run <- function(expr) {
  msg <- character(0)
  val <- withCallingHandlers(expr, message = function(m) {
    msg <<- c(msg, trimws(conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
  list(val = val, msg = msg)
}
.mu_q <- function(expr) suppressMessages(expr)

## The messages about such periods.
.mu_about <- function(msg) grep("period effect the first stage cannot estimate", msg,
                                value = TRUE)

.mu_na <- function(x) {
  x <- unname(x)
  x[is.nan(x)] <- NA_real_
  x
}

## Fields that must agree between two results.
.mu_same <- function(a, b, fields) {
  for (f in fields) expect_identical(a[[f]], b[[f]], info = f)
}

.mu_mod.fields <- c("estimates", "by.time", "curve", "pt", "draws", "grid",
                    "n.failed", "n.unsupported")
.mu_pb.fields <- c("estimates", "wald", "equiv", "flat", "curve", "pt", "draws",
                   "grid", "k", "n.single", "n.unsupported")

## ---- Panel 1: nobody is never treated -----------------------------------
## 30 units, 8 periods; 10 start in period 4, 10 in 5, 8 in 6 and 2 in 8. The
## last two have the same moderator value. So periods 6 and 7 have untreated
## cells with one moderator value, and period 8 has none.
.mu_d1 <- local({
  set.seed(1)
  m <- round(rnorm(30), 3)
  m[30] <- m[29]
  .mu_panel(rep(c(4, 5, 6, 8), c(10, 10, 8, 2)), m = m, TT = 8, seed = 2)
})
.mu_f1 <- .mu_fit(.mu_d1)
.mu_c1 <- mean(.mu_d1$m)

## Treated cells: 28 in period 6, 28 in period 7, 30 in period 8.
.mu_treated1 <- 28L + 28L + 30L
## Last two periods before treatment held out. Then period 4 has only the
## last two units (10 + 8 held-out cells there), period 5 too (8 cells), and
## periods 6 and 7 have none (2 cells each).
.mu_heldout1 <- 18L + 8L + 2L + 2L

## ---- Panel 2: a period emptied only by holding cells out ----------------
## 12 units are treated in periods 6 to 8, 9 units from period 9 on; 11
## periods. One never-treated unit has no rows in periods 6 to 8. Every period
## has untreated cells with several moderator values. Holding out periods 6 to
## 8 of the 9 late units leaves none there.
.mu_d2 <- local({
  set.seed(3)
  d <- .mu_panel(rep(c(6, 9, Inf), c(12, 9, 1)), rep(c(9, Inf), c(12, 10)),
                 m = round(rnorm(22), 3), TT = 11, seed = 4)
  d[!(d$u == 22 & d$t %in% 6:8), ]
})
.mu_f2 <- .mu_fit(.mu_d2)
.mu_c2 <- mean(.mu_d2$m)

## ---- Panel 3: a period lost only in some draws --------------------------
## 18 units start in periods 5 and 6; units 19 to 21 are never treated and
## are the only untreated ones from period 6 on; 8 periods.
.mu_d3 <- local({
  set.seed(5)
  .mu_panel(rep(c(5, 6, Inf), c(9, 9, 3)), m = round(rnorm(21), 3), TT = 8,
            seed = 6)
})
.mu_f3 <- .mu_fit(.mu_d3)
.mu_c3 <- mean(.mu_d3$m)
.mu_draws3 <- list(
  full = c(1:9, 10:18, 19, 20, 21),
  lost = c(1, 1, 2:9, 10:18, 10, 11),                 # no never-treated unit
  one = c(1:9, 9, 10:17, 20, 20, 20),                 # one, three times
  two = c(3, 3, 3, 4:9, 10:17, 10, 19, 21, 21))

## ---- Panel 4: a two-value moderator -------------------------------------
## Group "a": 6 units start in period 5, 6 are never treated. Group "b": 6
## start in 5, 4 in 6 and 2 in 7, so no "b" unit is untreated in 7 and 8.
.mu_d4 <- .mu_panel(rep(c(5, Inf, 5, 6, 7), c(6, 6, 6, 4, 2)),
                    m = rep(c("a", "b"), each = 12), TT = 8, seed = 7)
.mu_f4 <- .mu_fit(.mu_d4)

## ---- Panel 5: spells that end, two-value moderator ----------------------
## Units 14 to 24 are group "b": 4 treated in periods 4 to 6, 4 in 4 to 7 and
## 3 from period 7 on. So the first four are the only untreated "b" units in
## period 7, their first period after treatment. Group "a", units 1 to 13: 8
## units like those of "b" and 5 never-treated ones. 10 periods.
.mu_d5 <- .mu_panel(c(rep(4, 8), rep(Inf, 5), rep(4, 8), rep(7, 3)),
                    c(rep(c(7, 8), each = 4), rep(Inf, 5),
                      rep(c(7, 8), each = 4), rep(Inf, 3)),
                    m = rep(c("a", "b"), c(13, 11)), TT = 10, seed = 8)
.mu_f5 <- .mu_fit(.mu_d5)

## -- the count ---------------------------------------------------------------

test_that("the panels have the periods the tests are about", {
  unt <- function(d, s) unique(d$m[d$D == 0 & d$t == s])
  expect_equal(lengths(lapply(1:8, unt, d = .mu_d1))[6:8], c(1L, 1L, 0L))
  expect_true(all(lengths(lapply(1:5, unt, d = .mu_d1)) >= 2))
  expect_true(all(lengths(lapply(1:11, unt, d = .mu_d2)) >= 2))
  expect_true(all(lengths(lapply(1:8, unt, d = .mu_d3)) >= 2))
  ## and fect() keeps every unit
  for (z in list(list(.mu_f1, .mu_d1), list(.mu_f2, .mu_d2), list(.mu_f3, .mu_d3),
                 list(.mu_f4, .mu_d4), list(.mu_f5, .mu_d5))) {
    expect_equal(length(z[[1]]$id), length(unique(z[[2]]$u)))
  }
})

test_that("fect_moderate() counts treated and held-out cells", {
  n <- .mu_q(fect_moderate(.mu_f1, k = 2, nboots = 0))$n.unsupported
  expect_identical(n, c(treated = .mu_treated1, heldout = .mu_heldout1))
  ## the same from the data
  unt <- .mu_d1$D == 0
  ho <- .mu_d1$rel %in% -(1:2)
  expect_identical(n[["treated"]], sum(.mu_d1$D == 1 & !.mu_ok(.mu_d1, unt)))
  expect_identical(n[["heldout"]], sum(ho & !.mu_ok(.mu_d1, unt & !ho)))
  ## nothing held out: nothing to count there
  n <- .mu_q(fect_moderate(.mu_f1, heldout = FALSE, nboots = 0))$n.unsupported
  expect_identical(n, c(treated = .mu_treated1, heldout = 0L))
  ## "drop" counts the same cells
  n <- .mu_q(fect_moderate(.mu_f1, k = 2, nboots = 0, unsupported = "drop"))
  expect_identical(n$n.unsupported,
                   c(treated = .mu_treated1, heldout = .mu_heldout1))
})

test_that("a period emptied only by the held-out refit counts as held-out", {
  n <- .mu_q(fect_moderate(.mu_f2, k = 3, nboots = 0))$n.unsupported
  expect_identical(n, c(treated = 0L, heldout = 27L))        # 9 units, 3 periods
  n <- .mu_q(fect_pb(.mu_f2, k = 3, n.single = 0, nboots = 0))$n.unsupported
  expect_identical(n, c(treated = 0L, heldout = 27L, heldout.single = 0L))
  ## one period in the block, then periods -2 and -3 one at a time: each time
  ## the 9 late units are alone in the period
  n <- .mu_q(fect_pb(.mu_f2, k = 1, n.single = 2, nboots = 0))$n.unsupported
  expect_identical(n, c(treated = 0L, heldout = 9L, heldout.single = 18L))
})

test_that("fect_pb() counts by the cells each refit really has", {
  d <- .mu_d1
  unt <- d$D == 0
  n <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 3, nboots = 0))$n.unsupported
  one <- vapply(3:5, function(s) {
    ho <- d$rel %in% -s
    sum(ho & !.mu_ok(d, unt & !ho))
  }, 0L)
  expect_identical(n, c(treated = .mu_treated1, heldout = .mu_heldout1,
                        heldout.single = sum(one)))
})

test_that("fect_pb(k.type = \"unit\") counts with the cells that units keep", {
  ## Units 21 and 22 (treated from period 6) enter in period 4. With k = 3
  ## all their untreated cells, and those of units 1 to 10, are held out.
  ## With k.type = "unit" each of these units keeps its earliest cell, and
  ## the two kept cells in period 4 support that period.
  d <- .mu_d1[!(.mu_d1$u %in% 21:22 & .mu_d1$t <= 3), ]
  f <- .mu_fit(d)
  unt <- d$D == 0
  common <- d$rel %in% -(1:3)
  kept <- (d$u <= 10 & d$t == 1) | (d$u %in% 21:22 & d$t == 4)
  want <- c(common = sum(common & !.mu_ok(d, unt & !common)),
            unit = sum(common & !kept & !.mu_ok(d, unt & (!common | kept))))
  expect_gt(want[["common"]], want[["unit"]])
  for (type in names(want)) {
    n <- .mu_q(fect_pb(f, k = 3, n.single = 0, k.type = type,
                       nboots = 0))$n.unsupported
    expect_identical(n[["heldout"]], want[[type]], info = type)
  }
})

test_that("a two-value moderator: a period without untreated cells in the group", {
  ## 12 "b" units treated in periods 7 and 8
  want <- c(treated = 24L, heldout = 0L)
  expect_identical(.mu_q(fect_moderate(.mu_f4, nboots = 0))$n.unsupported, want)
  ## two periods held out: "b" has no other untreated cell in period 5 (4 + 2
  ## held-out cells) and in period 6 (2)
  n <- .mu_q(fect_pb(.mu_f4, k = 2, n.single = 2, nboots = 0))$n.unsupported
  expect_identical(n, c(treated = 24L, heldout = 8L, heldout.single = 0L))
  ## common period effects: the never-treated "a" units support every period
  f <- .mu_fit(.mu_d4, moderator.fe = "common")
  r <- .mu_run(fect_pb(f, k = 2, n.single = 2, nboots = 0))
  expect_identical(r$val$n.unsupported,
                   c(treated = 0L, heldout = 0L, heldout.single = 0L))
  expect_identical(.mu_about(r$msg), character(0))
})

test_that("common period effects need one untreated cell, whatever its moderator", {
  f <- .mu_fit(.mu_d1, moderator.fe = "common")
  n <- .mu_q(fect_moderate(f, heldout = FALSE, nboots = 0))$n.unsupported
  expect_identical(n[["treated"]], 30L)                      # period 8 only
})

test_that("fect_cm() counts and says so", {
  r <- .mu_run(fect_cm(.mu_f1, gps = ~ H, data = .mu_d1, k = 2, nboots = 0))
  expect_identical(r$val$n.unsupported,
                   c(treated = .mu_treated1, heldout = .mu_heldout1))
  expect_length(.mu_about(r$msg), 1L)
  r <- .mu_run(fect_cm(.mu_f4, gps = ~ H, data = .mu_d4, k = 2, nboots = 0))
  expect_identical(r$val$n.unsupported, c(treated = 24L, heldout = 8L))
  expect_length(.mu_about(r$msg), 1L)
  ## nothing to report
  r <- .mu_run(fect_cm(.mu_f3, gps = ~ H, data = .mu_d3, k = 2, nboots = 0))
  expect_identical(r$val$n.unsupported, c(treated = 0L, heldout = 0L))
  expect_identical(.mu_about(r$msg), character(0))
})

test_that("fect_carryover() counts and says so", {
  ## with the first period after each spell held out, "b" has no untreated cell
  ## left in period 7: its four held-out cells there are counted
  r <- .mu_run(fect_carryover(.mu_f5, L = 1, nboots = 0))
  expect_identical(r$val$n.unsupported, c(carryover = 4L))
  expect_length(.mu_about(r$msg), 1L)
  ## those cells are left out: the "b" mean uses period 8 alone
  d <- .mu_d5
  ho <- (d$u %in% 14:17 & d$t == 7) | (d$u %in% 18:21 & d$t == 8)
  lmf <- stats::lm(y ~ factor(u) + factor(t),
                   data = d[d$m == "b" & d$D == 0 & !ho, ])
  at <- d$u %in% 18:21 & d$t == 8
  e <- r$val$estimates
  expect_equal(e$estimate[e$term == "b"],
               mean(d$y[at] - stats::predict(lmf, d[at, ])), tolerance = 1e-8)
  ## with untreated "b" units in every period there is nothing to report
  d0 <- d
  d0$D[d0$u >= 22] <- 0L
  r <- .mu_run(fect_carryover(.mu_fit(d0), L = 1, nboots = 0))
  expect_identical(r$val$n.unsupported, c(carryover = 0L))
  expect_identical(.mu_about(r$msg), character(0))
})

## -- unsupported = "reference", the default ----------------------------------

test_that("the default is unsupported = \"reference\"", {
  skip_on_cran()
  bu <- list(c(1:30), c(1, 1:27, 29, 30), c(3:30, 12, 13))
  a <- .mu_q(fect_moderate(.mu_f1, k = 2, boot.units = bu))
  b <- .mu_q(fect_moderate(.mu_f1, k = 2, boot.units = bu,
                           unsupported = "reference"))
  .mu_same(a, b, .mu_mod.fields)
  a <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 2, boot.units = bu))
  b <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 2, boot.units = bu,
                     unsupported = "reference"))
  .mu_same(a, b, .mu_pb.fields)
  expect_error(.mu_q(fect_moderate(.mu_f1, nboots = 0, unsupported = "keep")),
               "drop")
  expect_error(.mu_q(fect_pb(.mu_f1, nboots = 0, unsupported = "keep")), "drop")
})

test_that("by default the gap in such a period uses the reference period's effect", {
  want <- .mu_slopes(.mu_d1, FALSE, .mu_c1, k = 2, singles = 3:4)
  em <- .mu_q(fect_moderate(.mu_f1, k = 2, nboots = 0))
  expect_equal(em$estimates$estimate[1], want[["post"]], tolerance = 1e-8)
  expect_equal(em$by.time$estimate, unname(want[paste0("post_", 1:5)]),
               tolerance = 1e-8)
  pb <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 2, nboots = 0))
  expect_equal(.mu_na(pb$pt[names(want)]), unname(want), tolerance = 1e-8)
  want <- .mu_slopes(.mu_d2, FALSE, .mu_c2, k = 3)
  pb <- .mu_q(fect_pb(.mu_f2, k = 3, n.single = 0, nboots = 0))
  expect_equal(.mu_na(pb$pt[names(want)]), unname(want), tolerance = 1e-8)
})

test_that("default messages keep their text", {
  why <- paste("lie in periods whose period effect the first stage cannot",
               "estimate (no untreated cells, or one moderator value); their",
               "gaps use the reference period's effect.")
  r <- .mu_run(fect_moderate(.mu_f1, k = 2, nboots = 0))
  expect_identical(.mu_about(r$msg), paste("86 treated and 30 held-out cells", why))
  r <- .mu_run(fect_pb(.mu_f1, k = 2, n.single = 0, nboots = 0))
  expect_identical(.mu_about(r$msg), paste("86 treated and 30 held-out cells", why))
  r <- .mu_run(fect_moderate(.mu_f2, k = 3, nboots = 0))
  expect_identical(.mu_about(r$msg), paste("0 treated and 27 held-out cells", why))
  r <- .mu_run(fect_pb(.mu_f4, k = 2, n.single = 0, nboots = 0))
  expect_identical(.mu_about(r$msg), paste(
    "24 treated and 8 held-out cells lie in periods whose period effect the",
    "first stage cannot estimate (no untreated cells in the moderator group);",
    "they are left out."))
  r <- .mu_run(fect_moderate(.mu_f3, k = 2, nboots = 0))
  expect_identical(.mu_about(r$msg), character(0))
})

## -- unsupported = "drop" ----------------------------------------------------

test_that("\"drop\" says that the cells are left out", {
  r <- list(.mu_run(fect_moderate(.mu_f1, k = 2, nboots = 0, unsupported = "drop")),
            .mu_run(fect_pb(.mu_f1, k = 2, n.single = 0, nboots = 0,
                            unsupported = "drop")))
  for (z in r) {
    msg <- .mu_about(z$msg)
    expect_length(msg, 1L)
    expect_match(msg, "86 treated and 30 held-out cells", fixed = TRUE)
    expect_match(msg, "left out")
    expect_false(grepl("reference period's effect", msg, fixed = TRUE))
  }
})

test_that("\"drop\": slope, slopes by event time and held-out slopes match lm()", {
  want <- .mu_slopes(.mu_d1, TRUE, .mu_c1, k = 2, singles = 3:4)
  ref <- .mu_slopes(.mu_d1, FALSE, .mu_c1, k = 2, singles = 3:4)
  ## the two rules differ here, so agreement with the wrong one shows
  expect_gt(abs(want[["post"]] - ref[["post"]]), 0.01)
  em <- .mu_q(fect_moderate(.mu_f1, k = 2, nboots = 0, unsupported = "drop"))
  expect_equal(em$estimates$estimate[1], want[["post"]], tolerance = 1e-8)
  expect_equal(em$by.time$event.time, 1:5)
  ## event time 5 has cells in period 8 only: no estimate
  expect_true(is.na(want[["post_5"]]))
  expect_equal(.mu_na(em$by.time$estimate), unname(want[paste0("post_", 1:5)]),
               tolerance = 1e-8)
  expect_equal(em$pt[["n_tr"]], sum(.mu_d1$D) - .mu_treated1)

  pb <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 2, nboots = 0,
                      unsupported = "drop"))
  e <- pb$estimates
  got <- function(type) .mu_na(e$estimate[e$type == type])
  expect_equal(got("held-out (block)"), unname(want[c("ho_2", "ho_1")]),
               tolerance = 1e-8)
  expect_equal(got("held-out (single)"), unname(want[c("loo_4", "loo_3")]),
               tolerance = 1e-8)
  expect_equal(got("post-treatment"), unname(want[paste0("post_", 1:5)]),
               tolerance = 1e-8)
})

test_that("\"drop\" follows the held-out refit, not the full one", {
  want <- .mu_slopes(.mu_d2, TRUE, .mu_c2, k = 3)
  ref <- .mu_slopes(.mu_d2, FALSE, .mu_c2, k = 3)
  a <- .mu_q(fect_pb(.mu_f2, k = 3, n.single = 0, nboots = 0))
  b <- .mu_q(fect_pb(.mu_f2, k = 3, n.single = 0, nboots = 0,
                     unsupported = "drop"))
  post <- grep("^post", names(want), value = TRUE)
  expect_identical(a$pt[post], b$pt[post])
  expect_gt(max(abs(want - ref)[c("ho_1", "ho_2", "ho_3")]), 0.01)
  expect_equal(.mu_na(b$pt[names(want)]), unname(want), tolerance = 1e-8)
  ## one at a time
  want <- .mu_slopes(.mu_d2, TRUE, .mu_c2, k = 1, singles = 2:3)
  b <- .mu_q(fect_pb(.mu_f2, k = 1, n.single = 2, nboots = 0,
                     unsupported = "drop"))
  expect_equal(.mu_na(b$pt[names(want)]), unname(want), tolerance = 1e-8)
})

test_that("\"drop\": the curve uses the cells that are left, on the same grid", {
  a <- .mu_q(fect_moderate(.mu_f1, k = 2, nboots = 0))
  b <- .mu_q(fect_moderate(.mu_f1, k = 2, nboots = 0, unsupported = "drop"))
  ## 21 points between the 5th and 95th percentiles over all treated cells
  q <- stats::quantile(.mu_d1$m[.mu_d1$D == 1], c(0.05, 0.95), names = FALSE)
  expect_equal(b$grid, seq(q[1], q[2], length.out = 21), tolerance = 1e-12)
  expect_identical(a$grid, b$grid)
  expect_identical(a$curve$moderator, b$curve$moderator)
  g <- .mu_gaps(.mu_d1, .mu_d1$D == 0, TRUE, .mu_c1)
  on <- .mu_d1$D == 1 & is.finite(g)
  m <- .mu_d1$m[on]
  g <- g[on]
  h <- 2.34 * stats::sd(m) * length(m)^(-1 / 5)
  want <- vapply(b$grid, function(m0) {
    w <- pmax(0, 1 - ((m - m0) / h)^2)
    if (sum(w > 0) < 3) return(NA_real_)             # too few cells nearby
    stats::coef(stats::lm(g ~ I(m - m0), weights = w, subset = w > 0))[[1]]
  }, 0)
  got <- b$curve[b$curve$panel == "post-treatment", "estimate"]
  expect_gt(sum(is.finite(want)), 15)
  expect_equal(got, want, tolerance = 1e-8)
  ## the held-out grid of fect_pb() stays as well
  a <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 0, nboots = 0))
  b <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 0, nboots = 0,
                     unsupported = "drop"))
  expect_identical(a$grid, b$grid)
})

test_that("\"drop\" in one bootstrap draw matches lm() on that draw", {
  skip_on_cran()
  units <- c(1:9, 2, 11:19, 12, 21:27, 27, 29, 30)
  z <- .mu_draw(.mu_d1, units)
  for (rule in c("drop", "reference")) {
    want <- .mu_slopes(z, rule == "drop", .mu_c1, k = 2, singles = 3:4)
    em <- .mu_q(fect_moderate(.mu_f1, k = 2, boot.units = list(units),
                              unsupported = rule))
    nm <- grep("^post", names(want), value = TRUE)
    expect_equal(.mu_na(em$draws[1, nm]), unname(want[nm]), tolerance = 1e-8,
                 info = rule)
    pb <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 2, boot.units = list(units),
                        unsupported = rule))
    expect_equal(.mu_na(pb$draws[1, names(want)]), unname(want),
                 tolerance = 1e-8, info = rule)
  }
})

test_that("a period lost only in some draws is dropped in those draws", {
  skip_on_cran()
  bu <- unname(.mu_draws3)
  a <- .mu_run(fect_pb(.mu_f3, k = 1, n.single = 0, boot.units = bu))
  b <- .mu_run(fect_pb(.mu_f3, k = 1, n.single = 0, boot.units = bu,
                       unsupported = "drop"))
  ## the full sample supports every period: no count, no message
  for (r in list(a, b)) {
    expect_identical(r$val$n.unsupported,
                     c(treated = 0L, heldout = 0L, heldout.single = 0L))
    expect_identical(.mu_about(r$msg), character(0))
  }
  a <- a$val
  b <- b$val
  expect_identical(a$pt, b$pt)
  for (j in seq_along(bu)) {
    z <- .mu_draw(.mu_d3, bu[[j]])
    nm <- names(.mu_slopes(z, TRUE, .mu_c3, k = 1))
    expect_equal(.mu_na(a$draws[j, nm]), tolerance = 1e-8,
                 unname(.mu_slopes(z, FALSE, .mu_c3, k = 1)),
                 info = names(.mu_draws3)[j])
    expect_equal(.mu_na(b$draws[j, nm]), tolerance = 1e-8,
                 unname(.mu_slopes(z, TRUE, .mu_c3, k = 1)),
                 info = names(.mu_draws3)[j])
  }
  ## draws that keep two never-treated units are the same under both rules;
  ## no such unit, or copies of one, is a lost period
  expect_identical(a$draws[c(1, 4), ], b$draws[c(1, 4), ])
  expect_gt(abs(a$draws[2, "post"] - b$draws[2, "post"]), 0.01)
  expect_gt(abs(a$draws[3, "post"] - b$draws[3, "post"]), 0.01)
})

test_that("a two-value moderator: \"drop\" and \"reference\" agree", {
  skip_on_cran()
  set.seed(9)
  bu <- replicate(4, sample(24, 24, replace = TRUE), simplify = FALSE)
  a <- .mu_run(fect_moderate(.mu_f4, boot.units = bu))
  b <- .mu_run(fect_moderate(.mu_f4, boot.units = bu, unsupported = "drop"))
  .mu_same(a$val, b$val, .mu_mod.fields)
  for (z in list(a, b)) {
    expect_length(.mu_about(z$msg), 1L)
    expect_match(.mu_about(z$msg), "24 treated and 0 held-out cells.*left out")
  }
  a <- .mu_q(fect_pb(.mu_f4, k = 2, n.single = 2, boot.units = bu))
  b <- .mu_q(fect_pb(.mu_f4, k = 2, n.single = 2, boot.units = bu,
                     unsupported = "drop"))
  .mu_same(a, b, .mu_pb.fields)
  ## and leaving the cells out is what lm() within the group gives
  d <- .mu_d4[.mu_d4$m == "b", ]
  f <- stats::lm(y ~ factor(u) + factor(t), data = d[d$D == 0, ])
  at <- d$D == 1 & d$t <= 6
  expect_equal(a$pt[["lev2"]], mean(d$y[at] - stats::predict(f, d[at, ])),
               tolerance = 1e-8)
})

test_that("\"drop\" with a moderator that varies within units", {
  d <- .mu_d1
  set.seed(10)
  d$m <- round(d$m + rnorm(nrow(d)), 3)
  ## fect() says that period 8 times the moderator has no coefficient
  expect_warning(f <- .mu_fit(d, moderator.fix = FALSE), "cannot be estimated")
  ## the last two units now differ in periods 6 and 7: period 8 is left
  b <- .mu_q(fect_moderate(f, heldout = FALSE, nboots = 0, unsupported = "drop"))
  expect_identical(b$n.unsupported, c(treated = 30L, heldout = 0L))
  g <- .mu_gaps(d, d$D == 0, TRUE, mean(d$m), main = TRUE)
  on <- d$D == 1
  expect_equal(b$estimates$estimate[1], .mu_slope(g[on], d$m[on]),
               tolerance = 1e-7)
})

## -- print() -----------------------------------------------------------------

## The one line that print() adds when the counts of `x` are set to zero.
.mu_extra <- function(x) {
  z <- x
  z$n.unsupported[] <- 0L
  a <- utils::capture.output(print(x))
  b <- utils::capture.output(print(z))
  expect_length(a, length(b) + 1L)
  setdiff(a, b)
}

## Every positive count, or their sum, is in the line as a number.
.mu_expect_line <- function(line, counts) {
  expect_length(line, 1L)
  num <- as.numeric(unlist(regmatches(line, gregexpr("[0-9]+", line))))
  expect_true(all(counts %in% num) || sum(counts) %in% num,
              info = paste(line, collapse = " "))
}

test_that("print() gives the count in one line, only when it is positive", {
  for (rule in c("reference", "drop")) {
    x <- .mu_q(fect_moderate(.mu_f1, k = 2, nboots = 0, unsupported = rule))
    .mu_expect_line(.mu_extra(x), c(86, 30))
    x <- .mu_q(fect_pb(.mu_f1, k = 2, n.single = 0, nboots = 0,
                       unsupported = rule))
    .mu_expect_line(.mu_extra(x), c(86, 30))
  }
  x <- .mu_q(fect_pb(.mu_f2, k = 1, n.single = 2, nboots = 0))
  .mu_expect_line(.mu_extra(x), c(9, 18))
  x <- .mu_q(fect_cm(.mu_f4, gps = ~ H, data = .mu_d4, k = 2, nboots = 0))
  .mu_expect_line(.mu_extra(x), c(24, 8))
  x <- .mu_q(fect_carryover(.mu_f5, L = 1, nboots = 0))
  .mu_expect_line(.mu_extra(x), 4)
})

test_that("print() without such cells is as before", {
  x <- .mu_q(fect_moderate(.mu_f3, k = 2, nboots = 0))
  out <- utils::capture.output(print(x))
  ## title, period effects, header, two rows
  expect_length(out, 5L)
  x <- .mu_q(fect_pb(.mu_f3, k = 2, n.single = 0, nboots = 0))
  out <- utils::capture.output(print(x))
  expect_length(out, 3L + nrow(x$estimates))
})
