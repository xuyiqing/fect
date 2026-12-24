## Cross-validation of method = "cfe" with never-treated units as the comparison group and extra
## sets of groups in `index`: the folds do not depend on the sets of groups, and an outcome that
## the other outcomes do not determine is not scored.

## `region` holds the region of each unit; the outcome is filled in by .cg_fill()
.cg_panel <- function(region, TT = 12) {
  N <- length(region)
  data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N), region = rep(region, each = TT))
}
## unit and period effects, one effect for each value of `cell`, one factor, and an effect of 2
.cg_fill <- function(d, cell, seed) {
  set.seed(seed)
  N <- max(d$id); TT <- max(d$time); f <- rnorm(TT); l <- rnorm(N); u <- unique(cell); e <- rnorm(length(u))
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + e[match(cell, u)] + f[d$time] * l[d$id] + 2 * d$D +
    rnorm(nrow(d), sd = 0.5)
  d
}
.cg_fit <- function(d, groups = NULL, ...) {
  a <- list(...)
  b <- list(r = 0:2, CV = TRUE, seed = 7, method = "cfe", force = "two-way", min.T0 = 1,
            time.component.from = "nevertreated", parallel = FALSE)
  suppressMessages(do.call("fect", c(list(Y ~ D, data = d, index = c("id", "time", groups)), a,
                                     b[setdiff(names(b), names(a))])))
}

test_that("sets of groups that the unit effects absorb do not change the cross-validation", {
  skip_on_cran()
  set.seed(1); N <- 24; TT <- 12
  d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N))
  d$D <- as.integer(d$id <= 6 & d$time >= 9 + d$id %% 2)
  f <- matrix(rnorm(2 * TT), TT); l <- matrix(rnorm(2 * N), N)
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + 1.5 * rowSums(f[d$time, ] * l[d$id, ]) + 2 * d$D +
    rnorm(nrow(d), sd = 0.5)
  d$g1 <- d$id %% 3; d$g2 <- d$id %% 4
  gaps <- d[-sample(which(d$D == 0), 15), ]
  mspe <- list()
  for (cv in c("rolling", "all_units", "block")) for (k in c(3, 10)) for (miss in c(FALSE, TRUE)) {
    ## "block" is another name of "all_units"
    if (cv == "block" && k == 10 || miss && k == 10) next
    q <- if (miss) gaps else d
    f <- .cg_fit(q, cv.method = cv, k = k)
    for (g in list("g1", c("g1", "g2"))) {
      h <- .cg_fit(q, g, cv.method = cv, k = k)
      lab <- paste(cv, "k =", k, if (miss) "missing rows", "groups", paste(g, collapse = " and "))
      expect_identical(colnames(h$CV.out), colnames(f$CV.out), label = lab)
      expect_lt(max(abs(h$CV.out - f$CV.out)), 1e-8, label = paste(lab, "largest gap in CV.out"))
      expect_equal(h$r.cv, f$r.cv, label = paste(lab, "r.cv"))
      expect_equal(h$att.avg, f$att.avg, tolerance = 1e-8, label = paste(lab, "ATT"))
    }
    if (!miss) mspe[[paste(cv, k)]] <- h$CV.out[, "MSPE"]
  }
  ## with groups, too, the number of folds matters
  expect_gt(max(abs(mspe[["rolling 3"]] - mspe[["rolling 10"]])), 1e-3)
  expect_gt(max(abs(mspe[["all_units 3"]] - mspe[["all_units 10"]])), 1e-3)
})

test_that("leave-one-out leaves out a period that alone holds an effect of a treated region", {
  skip_on_cran()
  ## regions 1 and 2 hold the treated units only; block 2 is period 4 alone
  for (s in 1:3) {
    d <- .cg_panel(c(rep(1:2, each = 3), rep(3:5, each = 5)))
    d$D <- as.integer(d$region <= 2 & d$time >= 9)
    d$block <- findInterval(d$time, c(1, 4, 5)); d$cell <- 10 * d$region + d$block
    d <- .cg_fill(d, d$cell, s)
    loo <- function(d) .cg_fit(d, "cell", cv.method = "loo", tol = 1e-8)
    f <- loo(d)
    for (region in list(1, 2, 1:2)) {
      q <- d; k <- q$region %in% region & q$block == 2; q$Y[k] <- q$Y[k] + 10
      h <- loo(q); lab <- paste("seed", s, "region", paste(region, collapse = " and "))
      expect_lt(max(abs(h$CV.out - f$CV.out)), 1e-8, label = paste(lab, "largest gap in CV.out"))
      expect_equal(h$r.cv, f$r.cv, label = paste(lab, "r.cv"))
    }
    ## the score at r = 0 by hand: the period effects come from the never-treated units; each
    ## period before treatment is predicted from the treated units' other periods, if they can
    tr <- d$region <= 2
    b <- coef(lm(Y ~ factor(time) + factor(id) + factor(cell), d[!tr, ]))[paste0("factor(time)", d$time)]
    b[is.na(b)] <- 0; d$rest <- d$Y - b
    pre <- d[tr & d$D == 0, ]
    e <- unlist(lapply(unique(pre$time), function(t) {
      use <- pre[pre$time != t, ]; out <- pre[pre$time == t & pre$cell %in% use$cell, ]
      if (nrow(out) == 0) return(NULL)
      out$rest - predict(lm(rest ~ factor(id) + factor(cell), use), out)
    }))
    expect_length(e, 6 * 7)
    expect_equal(f$CV.out[[1, "MSPE"]], mean(e^2), tolerance = 1e-6, label = paste("seed", s, "MSPE"))
  }
})

test_that("leave-one-out stops when no held-out outcome can be predicted, and rolling folds work", {
  skip_on_cran()
  ## region-by-period groups; regions 1 and 2 hold treated units only, some of them treated later
  start <- c(9, 9, 11, 11, 9, 10, 11, 11, rep(Inf, 15))
  d <- .cg_panel(c(rep(1:2, each = 4), rep(3:5, each = 5)))
  d$D <- as.integer(d$time >= start[d$id]); d$cell <- 100 * d$region + d$time
  d <- .cg_fill(d, d$cell, 1)
  for (r in list(0:1, 0:2)) {
    m <- tryCatch({ .cg_fit(d, "cell", r = r, cv.method = "loo"); "no error" }, error = conditionMessage)
    expect_match(m, "cross-validation cannot score any held-out outcome", ignore.case = TRUE)
    expect_match(m, "cv.method = \"rolling\"", fixed = TRUE)
  }
  expect_no_warning(f <- .cg_fit(d, "cell", cv.method = "rolling", k = 3))
  expect_true(all(is.finite(f$CV.out[, "MSPE"])))
  expect_true(f$r.cv %in% 0:2)
  expect_true(is.finite(f$att.avg))
})

test_that("block folds do not score a region whose controls are all held out in a period", {
  skip_on_cran()
  mspe <- function(d, s) {
    .cg_fit(d, "cell", r = 0:1, cv.method = "all_units", k = 5, seed = s, tol = 1e-6)$CV.out[[1, "MSPE"]]
  }
  for (size in 2:3) {
    ## regions 1 to 8 hold `size` controls each; regions 1 and 2 also hold two treated units each
    d <- .cg_panel(c(rep(1:2, each = 2), rep(1:8, each = size)))
    d$D <- as.integer(d$id <= 4 & d$time >= 9); d$cell <- 100 * d$region + d$time
    d <- .cg_fill(d, d$cell, 1)
    set.seed(9); z <- matrix(sample(c(-10, 10), 8 * 12, TRUE), 8)[cbind(d$region, d$time)]
    for (s in 4:5) {
      a <- mspe(d, s)
      ## 10 more in one region and period: its own effect takes that up. The folds stop at a
      ## tolerance of 1e-3, so the score is the same up to about 1 percent.
      for (region in c(4, 5)) {
        q <- d; k <- q$region == region & q$time == 8; q$Y[k] <- q$Y[k] + 10
        expect_lt(abs(mspe(q, s) / a - 1), 0.015, label = paste(size, "controls, seed", s, "region", region))
      }
      ## 10 more or less in every early period of every region without treated units
      q <- d; k <- q$region > 2 & q$time %in% 2:8; q$Y[k] <- q$Y[k] + z[k]
      expect_lt(abs(mspe(q, s) / a - 1), 0.1, label = paste(size, "controls, seed", s, "all regions"))
    }
  }
})
