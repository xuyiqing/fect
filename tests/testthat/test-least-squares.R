## The imputation fits against least squares on the untreated observations: trends without unit
## effects, large means, cross-validation, extra effects of groups, and weights. Every expected
## number comes from a regression by hand or from a panel without noise whose answer is known.

.ls_panel <- function(N = 24, TT = 12, start = c(8, 8, 9, 10, 10, 11), seed = 1,
                      factor = 1, noise = 0.5, gaps = TRUE, off = FALSE) {
  set.seed(seed)
  start <- c(start, rep(Inf, N - length(start)))
  d <- data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N))
  d$D <- as.integer(d$time >= start[d$id])
  if (off) d$D[d$time >= start[d$id] + 2] <- 0L
  a <- rnorm(N); x <- cumsum(rnorm(TT)) / 2; L <- rnorm(N); b <- rnorm(N)
  d$X1 <- rnorm(nrow(d)) + 0.5 * a[d$id] + 0.5 * d$D
  d$X2 <- rnorm(nrow(d)) + 0.3 * x[d$time]
  d$Z1 <- (a + rnorm(N))[d$id]; d$Z2 <- runif(N)[d$id]
  d$w <- rep(c(1, 2, 1, 5, 1, 3, 2), length.out = N)[d$id]
  d$block <- (d$time + 3) %/% 4; d$half <- as.numeric(d$time %in% 5:9)
  d$rt <- 100 * (d$id %% 2) + d$time
  d$q1 <- sin(d$time); d$q2 <- cos(d$time) + d$time / 10
  ever <- start[d$id] < Inf
  d$g1 <- 10 * ever + d$id %% 2; d$g2 <- 10 * ever + d$id %% 3
  d$add <- a[d$id] + x[d$time] + 2 * d$D + 1.5 * d$X1 - 2 * d$X2
  d$slope <- b[d$id] * d$time
  d$Y <- 5 + d$add + d$Z1 * d$time / 8 + factor * L[d$id] * sin(d$time) +
    rnorm(nrow(d), sd = noise)
  if (gaps) {
    u <- which(d$D == 0)
    d$Y[sample(u, 20)] <- NA; d$Y[sample(which(d$D == 1), 2)] <- NA
    d <- d[-sample(u, 18), ]
  }
  d
}
## fect() with the settings of this file; messages and warnings are kept as attributes
.ls_said <- function(expr) {
  said <- warned <- character(0)
  v <- withCallingHandlers(expr,
    message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (is.list(v)) { attr(v, "said") <- said; attr(v, "warned") <- warned }
  v
}
.ls_fit <- function(d, form = Y ~ D + X1 + X2, ...) {
  a <- list(...)
  b <- list(index = c("id", "time"), force = "two-way", CV = FALSE, min.T0 = 1, parallel = FALSE)
  .ls_said(do.call("fect", c(list(form, data = d), a, b[setdiff(names(b), names(a))])))
}
.ls_tight <- function(d, ...) .ls_fit(d, ..., tol = 1e-9, max.iteration = 50000)
.ls_at <- function(m, f, d) m[cbind(match(d$time, f$rawtime), match(d$id, f$id))]
.ls_ever <- function(d) d$id %in% d$id[d$D == 1]
.ls_first <- function(d) ave(ifelse(d$D == 1, d$time, Inf), d$id, FUN = min)
## the columns of `form`, evaluated on every row
.ls_design <- function(d, form) {
  do.call(cbind, lapply(attr(terms(form), "term.labels"), function(v) {
    m <- matrix(1, nrow(d))
    for (p in strsplit(v, ":")[[1]]) {
      x <- eval(str2lang(p), d)
      x <- if (is.factor(x)) outer(as.character(x), levels(x), "==") + 0 else as.matrix(x)
      m <- do.call(cbind, lapply(seq_len(ncol(m)), function(j) x * m[, j]))
    }
    m
  }))
}
.ls_ols <- function(X, y, w) {
  s <- sqrt(colSums(X^2)); s[s == 0] <- 1
  b <- qr.coef(qr(sweep(X, 2, s, "/") * sqrt(w), tol = 1e-9), y * sqrt(w))
  b[is.na(b)] <- 0
  b / s
}
.ls_by <- function(g, M) do.call(cbind, lapply(sort(unique(g)), function(u) (g == u) * M))
## The untreated outcomes fitted by least squares, for every row: `form` holds the parts with
## common coefficients, `own` those of a unit or its group, r the factors with loadings by unit.
## never = TRUE: `form` and the factors come from the never-treated units, and the rest of a
## treated unit from its own outcomes before treatment.
.ls_hand <- function(d, form = ~ factor(time) + X1 + X2, own = ~ factor(id), r = 0,
                     never = FALSE, w = NULL, held = rep(FALSE, nrow(d))) {
  v <- if (is.null(w)) rep(1, nrow(d)) else d[[w]]
  G <- .ls_design(d, form); O <- if (is.null(own)) matrix(0, nrow(d), 0) else .ls_design(d, own)
  M <- cbind(G, O); n <- ncol(M)
  use <- !is.na(d$Y) & !held & d$D == 0 & (!never | !.ls_ever(d))
  tm <- match(d$time, sort(unique(d$time))); id <- match(d$id, sort(unique(d$id)))
  b <- .ls_ols(M[use, , drop = FALSE], d$Y[use], v[use]); fitted <- drop(M %*% b); H <- NULL
  if (r > 0) {
    E <- matrix(0, max(tm), max(id)); E[cbind(tm, id)[use, ]] <- (d$Y - fitted)[use]
    H <- svd(E)$u[, 1:r, drop = FALSE]; old <- 0
    for (it in 1:5000) {
      l <- .ls_ols(cbind(M, .ls_by(id, H[tm, , drop = FALSE]))[use, ], d$Y[use], v[use])
      l <- matrix(l[-seq_len(n)], max(id), r, byrow = TRUE)
      B <- cbind(M, .ls_by(tm, l[id, , drop = FALSE]))[use, ]
      h <- .ls_ols(B, d$Y[use], v[use]); new <- drop(B %*% h)
      H <- qr.Q(qr(matrix(h[-seq_len(n)], max(tm), r, byrow = TRUE)))
      if (max(abs(new - old)) < 1e-11) break
      old <- new
    }
    A <- cbind(M, .ls_by(id, H[tm, , drop = FALSE]))
    b <- .ls_ols(A[use, ], d$Y[use], v[use]); fitted <- drop(A %*% b)
  }
  if (never) {
    tr <- .ls_ever(d); k <- tr & !is.na(d$Y) & !held & d$time < .ls_first(d)
    base <- drop(G %*% b[seq_len(ncol(G))])
    O <- cbind(O, if (r > 0) .ls_by(id, H[tm, , drop = FALSE]))
    fitted[tr] <- (base + drop(O %*% .ls_ols(O[k, ], (d$Y - base)[k], rep(1, sum(k)))))[tr]
  }
  as.numeric(fitted)
}
## the counterfactual of each treated observation, and the overall ATT, against the hand fit
.ls_same <- function(f, d, hand, tol, label, w = NULL) {
  tr <- d$D == 1 & !is.na(d$Y); v <- if (is.null(w)) rep(1, nrow(d)) else d[[w]]
  expect_lt(max(abs(.ls_at(f$Y.ct, f, d) - hand)[tr]), tol, label = paste(label, "counterfactual gap"))
  expect_lt(abs(f$att.avg - weighted.mean((d$Y - hand)[tr], v[tr])), tol, label = paste(label, "ATT gap"))
}
.ls_nt <- "nevertreated"
.ls_f <- function(x) update(~ factor(time) + X1 + X2, x)


## ---- trends by unit without unit effects -------------------------------------------------

test_that("trends by unit in calendar years equal one regression, with force = \"none\" and \"time\"", {
  skip_on_cran()
  for (gaps in c(FALSE, TRUE)) {
    d <- .ls_panel(factor = 0, gaps = gaps)
    d$Y <- d$Y + d$slope; d$year <- 2000 + d$time; d$grp <- d$id %% 3; d$one <- 1
    for (force in c("none", "time")) for (x in c(FALSE, TRUE)) for (extra in c("no", "Z", "groups")) {
      form <- if (force == "none") ~ one else ~ factor(time)
      if (x) form <- update(form, ~ . + X1 + X2)
      a <- list(d, if (x) Y ~ D + X1 + X2 else Y ~ D, method = "cfe", r = 0, force = force, Q = "year")
      if (extra == "Z") {
        form <- update(form, ~ . + Z1:factor(block)); a <- c(a, list(Z = "Z1", gamma = "block"))
      }
      if (extra == "groups") {
        form <- update(form, ~ . + factor(grp)); a$index <- c("id", "time", "grp")
      }
      lab <- paste("force", force, if (x) "with covariates", "extra:", extra, if (gaps) "gaps")
      h <- .ls_hand(d, form, ~ factor(id):year)
      .ls_same(do.call(.ls_tight, a), d, h, 1e-5, lab)
      .ls_same(do.call(.ls_fit, a), d, h, 5e-3, paste(lab, "default tolerance"))
    }
  }
  ## the same with lm()
  m <- lm(Y ~ factor(time) + factor(id):year + X1, d[d$D == 0, ])
  tr <- d$D == 1 & !is.na(d$Y)
  f <- .ls_tight(d, Y ~ D + X1, method = "cfe", r = 0, force = "time", Q = "year")
  expect_equal(f$att.avg, mean(d$Y[tr] - suppressWarnings(predict(m, d[tr, ]))), tolerance = 1e-6)
  expect_equal(f$beta[1], coef(m)[["X1"]], tolerance = 1e-6)
})

test_that("a trend that fits a complete panel exactly does not run to max.iteration", {
  skip_on_cran()
  d <- .ls_panel(factor = 0, gaps = FALSE); d$year <- 2000 + d$time
  set.seed(2); y <- 3 + rnorm(24)[d$id] * d$year + 2 * d$D
  add <- list(none = 0, time = d$q1, unit = d$Z1, "two-way" = d$q1 + d$Z1)
  for (force in names(add)) for (from in c("notyettreated", .ls_nt)) for (tol in c(1e-5, 1e-10)) {
    q <- d; q$Y <- y + add[[force]]
    f <- .ls_fit(q, Y ~ D, method = "cfe", r = 0, force = force, Q = "year", tol = tol,
                 max.iteration = 2000, time.component.from = from)
    lab <- paste(force, from, tol)
    expect_lt(f$niter, 500, label = paste(lab, "rounds"))
    expect_length(attr(f, "warned"), 0)
    expect_lt(abs(f$att.avg - 2), if (tol < 1e-9) 1e-6 else 0.02, label = paste(lab, "ATT gap"))
  }
})

## ---- large means -------------------------------------------------------------------------

test_that("the mean of a covariate does not matter with force = \"none\"", {
  skip_on_cran()
  d <- .ls_panel(); d$grp <- d$id %% 3; d$one <- 1; g <- c("id", "time", "grp")
  cs <- list(ife = list(method = "ife", r = 1), mc = list(method = "mc", lambda = 0.02),
             cfe = list(method = "cfe", r = 0, index = g), cfe.factor = list(method = "cfe", r = 1),
             cfe.both = list(method = "cfe", r = 1, index = g))
  for (n in names(cs)) {
    f <- do.call(.ls_fit, c(list(d, force = "none"), cs[[n]]))
    for (k in c(100, 1000)) {
      q <- d; q$X1 <- q$X1 + k; h <- do.call(.ls_fit, c(list(q, force = "none"), cs[[n]]))
      expect_equal(h$att.avg, f$att.avg, tolerance = 1e-8, label = paste(n, k, "ATT"))
      expect_equal(c(h$beta), c(f$beta), tolerance = 1e-8, label = paste(n, k, "beta"))
    }
  }
  q <- d; q$X1 <- q$X1 + 1000; m <- lm(Y ~ X1 + X2 + factor(grp), q[q$D == 0, ])
  tr <- q$D == 1 & !is.na(q$Y); f <- .ls_fit(q, method = "cfe", r = 0, force = "none", index = g)
  expect_equal(f$att.avg, mean(q$Y[tr] - predict(m, q[tr, ])), tolerance = 1e-5)
  expect_equal(c(f$beta), unname(coef(m)[c("X1", "X2")]), tolerance = 1e-5)
})

test_that("the mean of the outcome does not matter, also for the number of factors", {
  skip_on_cran()
  d <- .ls_panel()
  cs <- list(ife = list(method = "ife", r = 2), ife.plain = list(form = Y ~ D, method = "ife", r = 2),
             fe.W = list(method = "fe", W = "w"), fe.W.plain = list(form = Y ~ D, method = "fe", W = "w"),
             ife.W = list(method = "ife", r = 1, W = "w"))
  for (n in names(cs)) for (force in if (n == "ife.plain") "time" else c("two-way", "none")) {
    a <- c(cs[[n]], force = force); f <- do.call(.ls_fit, c(list(d), a))
    for (k in c(1e3, 1e5)) {
      q <- d; q$Y <- q$Y + k
      expect_equal(do.call(.ls_fit, c(list(q), a))$att.avg, f$att.avg, tolerance = 1e-7,
                   label = paste(n, force, "Y +", k))
    }
  }
  p <- .ls_panel(N = 30, TT = 16, start = c(12, 12, 13, 13, 14), factor = 3)
  for (cv in c("rolling", "block")) {
    r <- lapply(c(0, 1e3, 1e5), function(k) {
      q <- p; q$Y <- q$Y + k
      .ls_fit(q, method = "ife", r = c(0, 3), CV = TRUE, k = 3, seed = 1, cv.method = cv)
    })
    expect_gt(r[[1]]$r.cv, 0)
    for (z in r[-1]) {
      expect_equal(z$r.cv, r[[1]]$r.cv, label = paste(cv, "rank"))
      expect_equal(z$CV.out.ife[, "MSPE"], r[[1]]$CV.out.ife[, "MSPE"], tolerance = 1e-6)
      expect_equal(z$att.avg, r[[1]]$att.avg, tolerance = 1e-7)
    }
  }
})

test_that("a large mean of the outcome does not stop a weighted fe fit early", {
  skip_on_cran()
  d <- .ls_panel(factor = 0, gaps = FALSE)
  for (m in c("fe", "ife")) for (force in c("two-way", "unit", "time")) {
    a <- list(method = m, W = "w", force = force); if (m == "ife") a$r <- 0
    f <- do.call(.ls_fit, c(list(d, Y ~ D), a)); q <- d; q$Y <- q$Y + 1000
    g <- do.call(.ls_fit, c(list(q, Y ~ D), a))
    expect_equal(g$att.avg, f$att.avg, tolerance = 1e-8, label = paste(m, force))
  }
  q <- d; q$Y <- q$Y + 1000; tr <- d$D == 1
  hand <- weighted.mean((q$Y - .ls_hand(q, ~ factor(time), w = "w"))[tr], q$w[tr])
  expect_equal(.ls_fit(q, Y ~ D, method = "fe", W = "w")$att.avg, hand, tolerance = 2e-3)
})

## ---- cross-validation and fitted values --------------------------------------------------

test_that("cross-validation finds the rank of a panel without noise that has trends by unit", {
  skip_on_cran()
  d <- .ls_panel(N = 30, TT = 32, start = c(27, 27, 28, 29, 30, 30, 31), noise = 0, gaps = FALSE)
  set.seed(3); L <- rnorm(30)
  d$Y <- d$add - 1.5 * d$X1 + 2 * d$X2 + d$slope + L[d$id] * (sin(d$time) + d$time / 8)
  for (s in 1:3) {
    f <- .ls_fit(d, Y ~ D, method = "cfe", r = c(0, 1), CV = TRUE, k = 4, cv.method = "rolling", seed = s,
                 min.T0 = 10, Q.type = "linear", time.component.from = .ls_nt)
    expect_equal(f$r.cv, 1, ignore_attr = TRUE, label = paste("rank, seed", s))
    expect_lt(f$CV.out[[2, "MSPE"]], 0.1, label = paste("score of the true model, seed", s))
  }
})

test_that("MSPTATT and MSE of the cross-validation table leave out cells without an outcome", {
  skip_on_cran()
  d <- .ls_panel(TT = 14, start = c(9, 9, 10, 11, 12, 12), gaps = FALSE); d$Y <- d$Y + 100
  hole <- d$id == 1 & d$time == 3; na <- d; na$Y[hole] <- NA
  for (q in list(d, na, d[!hole, ])) {
    f <- .ls_fit(q, Y ~ D, method = "ife", r = c(0, 1), CV = TRUE, k = 3, cv.method = "block", seed = 1)
    pre <- .ls_ever(q) & !is.na(q$Y) & q$time < .ls_first(q)
    e <- (q$Y - .ls_hand(q, ~ factor(time)))[pre]; on <- (q$time - .ls_first(q))[pre]
    expect_equal(f$CV.out.ife[[1, "MSE"]], mean(e^2), tolerance = 1e-3)
    expect_equal(f$CV.out.ife[[1, "MSPTATT"]], weighted.mean(tapply(e, on, mean)^2, table(on)),
                 tolerance = 1e-3)
  }
})

test_that("Y.ct.full of never-treated fits holds the fitted value where the panel has gaps", {
  skip_on_cran()
  d <- .ls_panel()
  all <- merge(expand.grid(id = unique(d$id), time = unique(d$time)), d, all.x = TRUE)
  all$D <- as.integer(all$time >= .ls_first(transform(all, D = ifelse(is.na(D), 0, D))))
  gap <- is.na(all$Y)
  for (m in c("fe", "cfe", "gsynth")) for (r in if (m == "fe") 0 else 0:1) {
    a <- list(d, Y ~ D, method = m, time.component.from = .ls_nt); if (m != "fe") a$r <- r
    f <- do.call(.ls_tight, a); h <- .ls_hand(all, ~ factor(time), r = r, never = TRUE)
    expect_lt(max(abs(.ls_at(f$Y.ct.full, f, all) - h)[gap]), 1e-4, label = paste(m, r))
  }
})

test_that("a cfe fit says that r is not searched, and which r it uses", {
  skip_on_cran()
  d <- .ls_panel(); said <- function(...) {
    f <- .ls_fit(d, method = "cfe", ...); list(grep("does not search over r", attr(f, "said"), value = TRUE), f)
  }
  for (r in list(0:2, c(1, 3), c(2, 0))) for (cv in c(TRUE, FALSE)) {
    m <- said(r = r, CV = cv)
    expect_length(m[[1]], 1)
    expect_match(m[[1]], paste0("r = ", min(r), " is used"), fixed = TRUE)
    expect_match(m[[1]], "r.cv.rolling(", fixed = TRUE)
    expect_equal(m[[2]]$r.cv, min(r), ignore_attr = TRUE)
  }
  expect_length(said(r = 1)[[1]], 0)
  expect_length(said(r = 1, CV = TRUE)[[1]], 0)
  expect_length(said(r = 0)[[1]], 0)
  expect_length(said(r = 0:2, CV = TRUE, k = 2, time.component.from = .ls_nt)[[1]], 0)
})

## ---- never-treated units as the comparison group -----------------------------------------

test_that("extra effects of groups that hold treated units only equal a regression on these units", {
  skip_on_cran()
  for (gaps in c(FALSE, TRUE)) for (x in c(FALSE, TRUE)) {
    set.seed(1); N <- 60; TT <- 14
    d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N)); ever <- d$id <= 30
    d$D <- as.integer(ever & d$time >= 10 + d$id %% 3)
    ## groups 10 to 13 hold treated units only; three of the 30 units change group in period 6
    d$grp <- ifelse(ever, 10 + d$id %% 4, d$id %% 3)
    k <- d$id <= 3 & d$time > 5; d$grp[k] <- 10 + (d$grp[k] - 9) %% 4
    d$X1 <- rnorm(nrow(d))
    d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + (3 * rnorm(14))[d$grp + 1] + 1.5 * d$X1 + 2 * d$D +
      rnorm(nrow(d), sd = 0.5)
    if (gaps) { d$Y[sample(which(d$D == 0), 30)] <- NA; d <- d[-sample(which(d$D == 0), 25), ] }
    m <- lm(if (x) Y ~ factor(time) + factor(id) + factor(grp) + X1 else
      Y ~ factor(time) + factor(id) + factor(grp), d[d$id > 30, ])
    b <- coef(m); p <- b[paste0("factor(time)", d$time)]; p[is.na(p)] <- 0
    d$rest <- d$Y - p - (if (x) b[["X1"]] * d$X1 else 0)
    own <- lm(rest ~ factor(id) + factor(grp), d[d$id <= 30 & d$D == 0, ])
    tr <- d$D == 1 & !is.na(d$Y); eff <- d$rest[tr] - predict(own, d[tr, ])
    f <- .ls_fit(d, if (x) Y ~ D + X1 else Y ~ D, method = "cfe", r = 0, index = c("id", "time", "grp"),
                 time.component.from = .ls_nt)
    lab <- paste(if (gaps) "gaps", if (x) "X1")
    expect_equal(.ls_at(f$eff, f, d)[tr], unname(eff), tolerance = 1e-6, label = paste(lab, "effects"))
    expect_equal(f$att.avg, mean(eff), tolerance = 1e-6, label = paste(lab, "ATT"))
  }
})

test_that("W.est weights the never-treated units' fit, not a treated unit's own regression", {
  skip_on_cran()
  d <- .ls_panel(factor = 0); set.seed(5); d$v <- rexp(nrow(d)) + 0.2
  ever <- .ls_ever(d); tr <- d$D == 1 & !is.na(d$Y); k <- ever & d$D == 0 & !is.na(d$Y)
  att <- function(controls, own) {
    d$cw <- if (controls) d$v else 1
    m <- lm(Y ~ factor(time) + factor(id) + X1 + X2, d[!ever, ], weights = cw)
    b <- coef(m); p <- b[paste0("factor(time)", d$time)]; p[is.na(p)] <- 0
    e <- d$Y - p - b[["X1"]] * d$X1 - b[["X2"]] * d$X2; w <- if (own) d$v else rep(1, nrow(d))
    a <- tapply((e * w)[k], d$id[k], sum) / tapply(w[k], d$id[k], sum)
    mean((e - a[as.character(d$id)])[tr])
  }
  hand <- att(TRUE, FALSE)
  ## the readings differ in this panel
  expect_gt(abs(hand - att(TRUE, TRUE)), 0.01)
  expect_gt(abs(hand - att(FALSE, FALSE)), 0.01)
  for (m in c("fe", "ife", "gsynth", "cfe")) {
    a <- list(d, method = m, W.est = "v", time.component.from = .ls_nt); if (m != "fe") a$r <- 0
    expect_equal(do.call(.ls_tight, a)$att.avg, hand, tolerance = 1e-6, label = m)
  }
})

## ---- weights and residuals ---------------------------------------------------------------

test_that("the residuals of a weighted fit are the outcome minus the fitted value", {
  skip_on_cran()
  d <- .ls_panel(); set.seed(5); d$v <- rexp(nrow(d))^2 + 0.05; d$v10 <- 10 * d$v
  gap <- function(a, b) max(abs(a - b), na.rm = TRUE)
  for (from in c("notyettreated", .ls_nt)) for (m in c("fe", "ife", "mc", "gsynth", "cfe")) {
    never <- from == .ls_nt
    if (m == "mc" && never || m == "gsynth" && !never) next
    ## without a covariate as well as with one
    for (x in c(FALSE, TRUE)) for (w in c("W", "W.est", "none")) {
      ## what is checked here holds after any number of rounds
      a <- list(d, if (x) Y ~ D + X1 else Y ~ D, method = m, time.component.from = from,
                max.iteration = 100)
      if (m == "mc") a$lambda <- 0.02 else if (m != "fe") a$r <- 1
      if (w != "none") a[[w]] <- "v"
      f <- do.call(.ls_fit, a); lab <- paste(from, m, if (x) "X1", w)
      Y <- matrix(NA_real_, length(f$rawtime), length(f$id)); D <- Y
      at <- cbind(match(d$time, f$rawtime), match(d$id, f$id)); Y[at] <- d$Y; D[at] <- d$D
      ## the cells of the fit: untreated, observed, and of never-treated units if only they enter
      units <- if (never) f$co else seq_along(f$id)
      used <- !is.na(Y[, units]) & D[, units] == 0
      cells <- function(z) (if (ncol(z) == length(units)) z else z[, units])[used]
      e <- cells(Y) - cells(f$Y.ct)
      expect_gt(length(e), 150)
      expect_lt(gap(cells(f$res), e), 1e-10, label = paste(lab, "res"))
      expect_lt(gap(cells(f$est$residuals), e), 1e-10, label = paste(lab, "est$residuals"))
      expect_lt(gap(cells(f$est$fit), cells(f$Y.ct)), 1e-10, label = paste(lab, "est$fit"))
      expect_equal(f$tost.threshold, 0.36 * sqrt(f$sigma2.fect), tolerance = 1e-10, label = lab)
      if (w == "none") next
      a[[w]] <- "v10"; g <- do.call(.ls_fit, a)
      for (s in c("att.avg", "sigma2", "sigma2.fect", "tost.threshold")) {
        expect_equal(g[[s]], f[[s]], tolerance = 1e-8, label = paste(lab, "weights x 10", s))
      }
      expect_lt(gap(g$res, f$res), 1e-8, label = paste(lab, "weights x 10 res"))
    }
  }
})

test_that("the residual variance does not shrink when the weights are spread out", {
  skip_on_cran()
  set.seed(1); N <- 40; TT <- 20
  d <- data.frame(id = rep(1:N, each = TT), time = rep(1:TT, N))
  d$D <- as.integer(d$id <= 10 & d$time >= 16); d$X1 <- rnorm(nrow(d))
  d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + d$X1 + 2 * d$D + rnorm(nrow(d))
  d$v <- rexp(nrow(d)) + 0.1
  expect_gt(max(d$v) / mean(d$v), 5)
  for (from in c("notyettreated", .ls_nt)) for (x in c(FALSE, TRUE)) {
    q <- d; if (!x) q$Y <- q$Y - q$X1
    u <- q[q$D == 0 & (from != .ls_nt | q$id > 10), ]
    m <- lm(if (x) Y ~ factor(id) + factor(time) + X1 else Y ~ factor(id) + factor(time), u, weights = v)
    want <- sum((u$Y - fitted(m))^2) / m$df.residual
    expect_lt(abs(want - 1), 0.25)
    for (n in c("fe", "ife", "cfe")) {
      a <- list(q, if (x) Y ~ D + X1 else Y ~ D, method = n, W = "v", time.component.from = from)
      if (n != "fe") a$r <- 0
      f <- do.call(.ls_tight, a); lab <- paste(from, n, if (x) "X1")
      expect_equal(f$sigma2, want, tolerance = 1e-6, label = paste(lab, "sigma2"))
      expect_equal(f$sigma2.fect, want, tolerance = 1e-6, label = paste(lab, "sigma2.fect"))
    }
  }
})
