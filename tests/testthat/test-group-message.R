## ---------------------------------------------------------------
## fect(group = ): the message that points to `moderator =`.
## `group` averages effects by group under one set of period effects for
## everyone. When treated units that start in the same period belong to
## different groups, period effects by group are the other choice, and fect()
## says so once, as a message. Groups that only collect adoption periods get
## no message, whatever their labels. No number depends on it.
## Self-contained: helpers are prefixed .gm_.
## ---------------------------------------------------------------

## 32 units, 12 periods. Units 1 to 24 start in periods 5, 6, 7 or 9, six
## units each; units 25 to 32 are never treated. Units 1 and 7 stop again.
.gm_start <- c(rep(c(5, 6, 7, 9), each = 6), rep(Inf, 8))

.gm_panel <- function(seed = 21) {
  set.seed(seed)
  N <- length(.gm_start)
  TT <- 12
  id <- rep(seq_len(N), each = TT)
  time <- rep(seq_len(TT), N)
  D <- as.integer(time >= .gm_start[id])
  D[id %in% c(1, 7) & time >= 10] <- 0L
  y <- rnorm(N)[id] + rnorm(TT)[time] + D * (1 + 0.1 * id) + rnorm(N * TT)
  data.frame(id = id, time = time, Y = y, D = D, start = .gm_start[id])
}

.gm_d <- .gm_panel()

## Fit; return the fit, its messages and its warnings.
.gm_fit <- function(d, group = NULL, ...) {
  msg <- character(0)
  wrn <- character(0)
  fit <- withCallingHandlers(
    fect(Y ~ D, data = d, index = c("id", "time"), method = "fe",
         force = "two-way", CV = FALSE, parallel = FALSE, group = group, ...),
    message = function(m) {
      msg <<- c(msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      wrn <<- c(wrn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(fit = fit, messages = msg, warnings = wrn)
}

## The messages (or warnings) that point to the argument `moderator`.
.gm_points <- function(x) grep("moderator", x, value = TRUE)

.gm_expect_said <- function(d, info = NULL, ...) {
  r <- .gm_fit(d, group = "g", se = FALSE, ...)
  expect_length(.gm_points(r$messages), 1L)
  expect_identical(r$warnings, character(0), info = info)
  invisible(r)
}

.gm_expect_quiet <- function(d, group = "g", info = NULL, ...) {
  r <- .gm_fit(d, group = group, se = FALSE, ...)
  expect_identical(.gm_points(r$messages), character(0), info = info)
  expect_identical(r$warnings, character(0), info = info)
  invisible(r)
}

test_that("units that start together in different groups: one message, no warning", {
  ## a characteristic that has nothing to do with the start of treatment
  d <- .gm_d
  d$g <- ifelse(d$id %% 2 == 0, "even", "odd")
  .gm_expect_said(d)
  d$g <- d$id %% 3
  .gm_expect_said(d)
})

test_that("one adoption period split between two groups is enough", {
  d <- .gm_d
  d$g <- ifelse(is.finite(d$start), paste("start", d$start), "never")
  d$g[d$id == 14] <- "start 5"      # unit 14 starts in period 7
  .gm_expect_said(d)
})

test_that("adoption cohorts are quiet, whatever the labels", {
  d <- .gm_d
  never <- !is.finite(d$start)
  labels <- list(
    text = ifelse(never, "never treated", paste("from", d$start)),
    number = ifelse(never, 0, d$start),
    late = ifelse(never, 9999, 2000 + d$start),
    scrambled = c(`5` = "delta", `6` = "alpha", `7` = "zeta", `9` = "beta",
                  `Inf` = "none")[as.character(d$start)],
    factor = factor(ifelse(never, "none", paste0("c", d$start)),
                    levels = c("none", "c9", "c7", "c6", "c5"))
  )
  for (nm in names(labels)) {
    d$g <- unname(labels[[nm]])
    r <- .gm_expect_quiet(d, info = nm)
    ## the cohort ATTs are there
    expect_gte(sum(is.finite(r$fit$group.att)), 4L)
  }
})

test_that("cohorts made by get.cohort() are quiet", {
  d <- .gm_d[, c("id", "time", "Y", "D")]
  ## without the units that stop treatment, get.cohort() has one spell each
  d <- d[!d$id %in% c(1, 7), ]
  co <- suppressMessages(get.cohort(d, D = "D", index = c("id", "time")))
  expect_true(all(c("Cohort:5", "Cohort:9", "Control") %in% co$Cohort))
  .gm_expect_quiet(co, group = "Cohort")
  ## pooled ranges, and the rest in "Cohort:Other"
  co <- suppressMessages(get.cohort(d, D = "D", index = c("id", "time"),
                                    entry.time = list(c(5, 6), c(7, 8))))
  expect_setequal(unique(co$Cohort),
                  c("Cohort:5-6", "Cohort:7-8", "Cohort:Other", "Control"))
  .gm_expect_quiet(co, group = "Cohort")
})

test_that("ranges of adoption periods are quiet when no period is split", {
  d <- .gm_d
  d$g <- ifelse(!is.finite(d$start), "never", ifelse(d$start <= 6, "early", "late"))
  .gm_expect_quiet(d)
  ## the same label for periods that are not neighbours
  d$g <- ifelse(d$start %in% c(5, 9), "a", "b")
  .gm_expect_quiet(d)
  ## never-treated units spread over the groups do not matter
  d$g <- ifelse(is.finite(d$start), ifelse(d$start <= 6, "early", "late"),
                ifelse(d$id %% 2 == 0, "early", "late"))
  .gm_expect_quiet(d)
})

test_that("missing rows do not turn cohorts into mixed groups", {
  d <- .gm_d
  d$g <- ifelse(is.finite(d$start), paste("from", d$start), "never")
  set.seed(4)
  ok <- which(d$time != d$start)       # keep each unit's first treated period
  .gm_expect_quiet(d[-sample(ok, 45), ])
})

test_that("quiet without group, with one group, and with one treated unit per period", {
  d <- .gm_d
  .gm_expect_quiet(d, group = NULL)
  d$g <- "all"
  .gm_expect_quiet(d)
  ## units 1, 7, 13 and 19 start in different periods: nothing to compare
  d <- d[d$id %in% c(1, 7, 13, 19) | d$id > 24, ]
  d$g <- d$id %% 5
  .gm_expect_quiet(d)
})

test_that("a group that varies over time counts at the first treated period", {
  d <- .gm_d
  odd <- d$id %% 2 == 1
  ## same group for all when treatment starts, split afterwards (and before)
  d$g <- ifelse(d$time > d$start & odd, "b", "a")
  r <- .gm_expect_quiet(d)
  expect_true(isTRUE(r$fit$group.time.varying))
  d$g <- ifelse(d$time < d$start & odd, "b", "a")
  .gm_expect_quiet(d)
  ## the group is the calendar period: units that start together share it
  d$g <- ifelse(d$time <= 6, "first half", "second half")
  .gm_expect_quiet(d)
  ## split only in the period in which treatment starts
  d$g <- ifelse(d$time == d$start & odd, "b", "a")
  r <- .gm_expect_said(d)
  expect_true(isTRUE(r$fit$group.time.varying))
})

test_that("a unit that starts again is judged at its first start", {
  d <- .gm_d
  ## unit 1 (starts in 5) and unit 7 (starts in 6) stop and restart in 12
  d$D[d$id %in% c(1, 7) & d$time == 12] <- 1L
  d$g <- ifelse(is.finite(d$start), paste("from", d$start), "never")
  .gm_expect_quiet(d)
})

test_that("the message changes no number", {
  d <- .gm_d
  d$g <- ifelse(d$id %% 2 == 0, "even", "odd")
  a <- .gm_expect_said(d)$fit
  b <- suppressMessages(fect(Y ~ D, data = d, index = c("id", "time"),
                             method = "fe", force = "two-way", CV = FALSE,
                             parallel = FALSE, group = "g", se = FALSE))
  same <- c("att.avg", "att", "time", "count", "eff", "Y.ct", "group.att",
            "group.output", "eff.calendar", "g.level", "sigma2")
  for (v in same) expect_identical(a[[v]], b[[v]], info = v)
  ## and the effects are those of the fit without groups
  f0 <- .gm_fit(d, se = FALSE)$fit
  expect_identical(a$eff, f0$eff)
  expect_identical(a$att.avg, f0$att.avg)
  ## group ATTs: means of the treated cells' effects
  even <- rep(as.numeric(as.character(a$id)) %% 2 == 0, each = nrow(a$eff))
  on <- a$D.dat == 1
  expect_equal(as.numeric(a$group.att[c("even", "odd")]),
               c(mean(a$eff[on & even]), mean(a$eff[on & !even])),
               tolerance = 1e-10)
})

test_that("with bootstrap draws: said once, and the draws are the same", {
  skip_on_cran()
  d <- .gm_d
  d$g <- ifelse(d$id %% 2 == 0, "even", "odd")
  r <- .gm_fit(d, group = "g", se = TRUE, nboots = 6, seed = 9)
  after <- get(".Random.seed", envir = globalenv())
  expect_length(.gm_points(r$messages), 1L)
  expect_identical(.gm_points(r$warnings), character(0))
  ## the message leaves the random-number stream alone: the draws are those
  ## of a fit whose groups are quiet
  d$g <- ifelse(is.finite(d$start), "treated", "never")
  q <- .gm_fit(d, group = "g", se = TRUE, nboots = 6, seed = 9)
  expect_length(.gm_points(q$messages), 0L)
  expect_identical(r$fit$att.avg.boot, q$fit$att.avg.boot)
  expect_identical(r$fit$att.boot, q$fit$att.boot)
  expect_identical(r$fit$est.avg, q$fit$est.avg)
  expect_identical(after, get(".Random.seed", envir = globalenv()))
})
