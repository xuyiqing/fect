## Fits that stopped too early, and what was repaired with them. Every expected number comes from
## least squares on the untreated observations, or from a panel without noise whose answer is known.

.es_panel <- function(N = 24, TT = 12, start = c(8, 8, 9, 10, 10, 11), seed = 1,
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
.es_said <- function(expr) {
  said <- warned <- character(0)
  v <- withCallingHandlers(expr,
    message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (is.list(v)) { attr(v, "said") <- said; attr(v, "warned") <- warned }
  v
}
.es_fit <- function(d, form = Y ~ D + X1 + X2, ...) {
  a <- list(...)
  b <- list(index = c("id", "time"), force = "two-way", CV = FALSE, min.T0 = 1, parallel = FALSE)
  .es_said(do.call("fect", c(list(form, data = d), a, b[setdiff(names(b), names(a))])))
}
.es_tight <- function(d, ...) .es_fit(d, ..., tol = 1e-9, max.iteration = 50000)
.es_at <- function(m, f, d) m[cbind(match(d$time, f$rawtime), match(d$id, f$id))]
.es_ever <- function(d) d$id %in% d$id[d$D == 1]
.es_first <- function(d) ave(ifelse(d$D == 1, d$time, Inf), d$id, FUN = min)
## the columns of `form`, evaluated on every row
.es_design <- function(d, form) {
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
.es_ols <- function(X, y, w) {
  s <- sqrt(colSums(X^2)); s[s == 0] <- 1
  b <- qr.coef(qr(sweep(X, 2, s, "/") * sqrt(w), tol = 1e-9), y * sqrt(w))
  b[is.na(b)] <- 0
  b / s
}
.es_by <- function(g, M) do.call(cbind, lapply(sort(unique(g)), function(u) (g == u) * M))
## The untreated outcomes fitted by least squares, for every row: `form` holds the parts with
## common coefficients, `own` those of a unit or its group, r the factors with loadings by unit.
## never = TRUE: `form` and the factors come from the never-treated units, and the rest of a
## treated unit from its own outcomes before treatment.
.es_hand <- function(d, form = ~ factor(time) + X1 + X2, own = ~ factor(id), r = 0,
                     never = FALSE, w = NULL, held = rep(FALSE, nrow(d))) {
  v <- if (is.null(w)) rep(1, nrow(d)) else d[[w]]
  G <- .es_design(d, form); O <- if (is.null(own)) matrix(0, nrow(d), 0) else .es_design(d, own)
  M <- cbind(G, O); n <- ncol(M)
  use <- !is.na(d$Y) & !held & d$D == 0 & (!never | !.es_ever(d))
  tm <- match(d$time, sort(unique(d$time))); id <- match(d$id, sort(unique(d$id)))
  b <- .es_ols(M[use, , drop = FALSE], d$Y[use], v[use]); fitted <- drop(M %*% b); H <- NULL
  if (r > 0) {
    E <- matrix(0, max(tm), max(id)); E[cbind(tm, id)[use, ]] <- (d$Y - fitted)[use]
    H <- svd(E)$u[, 1:r, drop = FALSE]; old <- 0
    for (it in 1:5000) {
      l <- .es_ols(cbind(M, .es_by(id, H[tm, , drop = FALSE]))[use, ], d$Y[use], v[use])
      l <- matrix(l[-seq_len(n)], max(id), r, byrow = TRUE)
      B <- cbind(M, .es_by(tm, l[id, , drop = FALSE]))[use, ]
      h <- .es_ols(B, d$Y[use], v[use]); new <- drop(B %*% h)
      H <- qr.Q(qr(matrix(h[-seq_len(n)], max(tm), r, byrow = TRUE)))
      if (max(abs(new - old)) < 1e-11) break
      old <- new
    }
    A <- cbind(M, .es_by(id, H[tm, , drop = FALSE]))
    b <- .es_ols(A[use, ], d$Y[use], v[use]); fitted <- drop(A %*% b)
  }
  if (never) {
    tr <- .es_ever(d); k <- tr & !is.na(d$Y) & !held & d$time < .es_first(d)
    base <- drop(G %*% b[seq_len(ncol(G))])
    O <- cbind(O, if (r > 0) .es_by(id, H[tm, , drop = FALSE]))
    fitted[tr] <- (base + drop(O %*% .es_ols(O[k, ], (d$Y - base)[k], rep(1, sum(k)))))[tr]
  }
  as.numeric(fitted)
}
## the counterfactual of each treated observation, and the overall ATT, against the hand fit
.es_same <- function(f, d, hand, tol, label, w = NULL) {
  tr <- d$D == 1 & !is.na(d$Y); v <- if (is.null(w)) rep(1, nrow(d)) else d[[w]]
  expect_lt(max(abs(.es_at(f$Y.ct, f, d) - hand)[tr]), tol, label = paste(label, "counterfactual gap"))
  expect_lt(abs(f$att.avg - weighted.mean((d$Y - hand)[tr], v[tr])), tol, label = paste(label, "ATT gap"))
}
.es_nt <- "nevertreated"
.es_f <- function(x) update(~ factor(time) + X1 + X2, x)

## ---- a constant added to a variable ------------------------------------------------------

test_that("a constant added to a covariate, to Z or to the outcome, or calendar years, change nothing", {
  skip_on_cran()
  d <- .es_panel(); tr <- d$D == 1
  shift <- list(X10 = c("X1", 10), X100 = c("X1", 100), X1000 = c("X1", 1000), Z = c("Z1", 100),
                Y = c("Y", 1000), years = c("time", 2000))
  cs <- list(
    fe = list(method = "fe"), ife = list(method = "ife", r = 1),
    mc = list(method = "mc", lambda = 0.02), gsynth = list(method = "gsynth", r = 1),
    fe.never = list(method = "fe", time.component.from = .es_nt),
    ife.never = list(method = "ife", r = 1, time.component.from = .es_nt),
    cfe = list(method = "cfe", r = 1, Z = "Z1"),
    cfe.blocks = list(method = "cfe", r = 0, Z = c("Z1", "Z2"), gamma = "block"),
    cfe.trend = list(method = "cfe", r = 0, Q.type = "linear"),
    cfe.never = list(method = "cfe", r = 1, Z = "Z1", Q.type = "linear", time.component.from = .es_nt))
  for (n in names(cs)) for (w in list(NULL, "w")) {
    a <- cs[[n]]; if (!is.null(w)) a$W <- w
    f <- do.call(.es_fit, c(list(d), a))
    for (s in names(shift)) {
      v <- shift[[s]][1]; k <- as.numeric(shift[[s]][2])
      if (v == "Z1" && is.null(a$Z)) next
      if (!is.null(w) && !s %in% c("X1000", "Y")) next
      ## the outcome of a weighted "fe" fit: test below
      if (v == "Y" && n == "fe" && !is.null(w)) next
      q <- d; q[[v]] <- q[[v]] + k
      g <- do.call(.es_fit, c(list(q), a)); lab <- paste(n, if (!is.null(w)) "with W,", s)
      expect_equal(g$att.avg, f$att.avg, tolerance = 1e-8, label = paste(lab, "ATT"))
      expect_equal(c(g$beta), c(f$beta), tolerance = 1e-8, label = paste(lab, "beta"))
      gap <- .es_at(g$Y.ct, g, q) - .es_at(f$Y.ct, f, d) - (v == "Y") * k
      expect_lt(max(abs(gap[tr]), na.rm = TRUE), 1e-7, label = paste(lab, "counterfactual"))
    }
  }
})

test_that("fits with large means equal least squares on the untreated observations", {
  skip_on_cran()
  d <- .es_panel()
  d$X1 <- d$X1 + 1000; d$X2 <- d$X2 - 50; d$Z1 <- d$Z1 + 100; d$Y <- d$Y + 300
  Zt <- .es_f(~ . + Z1:factor(time)); Zb <- .es_f(~ . + Z1:factor(block) + Z2:factor(block))
  cs <- list(
    fe = list(list(method = "fe")), ife = list(list(method = "ife", r = 1), r = 1),
    cfe = list(list(method = "cfe", r = 1), r = 1),
    cfe.Z = list(list(method = "cfe", r = 0, Z = "Z1"), form = Zt),
    cfe.blocks = list(list(method = "cfe", r = 0, Z = c("Z1", "Z2"), gamma = "block"), form = Zb))
  for (n in names(cs)) for (never in c(FALSE, TRUE)) for (w in list(NULL, "w")) {
    a <- cs[[n]][[1]]; a$W <- w; if (never) a$time.component.from <- .es_nt
    h <- do.call(.es_hand, c(list(d), cs[[n]][-1], never = never, list(w = w)))
    .es_same(do.call(.es_tight, c(list(d), a)), d, h, 1e-4,
             paste(n, if (never) "never-treated", if (!is.null(w)) "with W"), w)
  }
  .es_same(.es_tight(d, method = "gsynth", r = 1), d, .es_hand(d, r = 1, never = TRUE), 1e-5, "gsynth")
  ## at the default tolerance, without weights
  .es_same(.es_fit(d, method = "cfe", r = 0), d, .es_hand(d), 1e-3, "cfe, default tolerance")
  .es_same(.es_fit(d, method = "ife", r = 1), d, .es_hand(d, r = 1), 0.02, "ife, default tolerance")
})

## ---- trends ------------------------------------------------------------------------------

test_that("trends by unit and by group equal least squares, in calendar years too", {
  skip_on_cran()
  d <- .es_panel(TT = 16, start = c(11, 11, 12, 13, 14, 14))
  d$t1 <- d$time - 8; d$t2 <- d$t1^2; d$t3 <- d$t1^3
  y <- d; y$time <- y$time + 2000; y$rt <- 10000 * (y$id %% 2) + y$time
  I <- ~ factor(id); u <- function(x) update(I, x); reg <- c("id", "time", "rt")
  cs <- list(
    linear = list(list(Q.type = "linear"), own = u(~ . + factor(id):t1)),
    quadratic = list(list(Q.type = c("linear", "quadratic")),
                     own = u(~ . + factor(id):t1 + factor(id):t2)),
    cubic = list(list(Q.type = c("linear", "quadratic", "cubic")),
                 own = u(~ . + factor(id):t1 + factor(id):t2 + factor(id):t3)),
    own.columns = list(list(Q = c("q1", "q2")), own = u(~ . + factor(id):q1 + factor(id):q2)),
    groups = list(list(Q = c("q1", "q2"), kappa = "g1"),
                  own = u(~ . + factor(g1):q1 + factor(g1):q2)),
    regions = list(list(Q.type = "linear", index = reg), form = .es_f(~ . + factor(rt)),
                   own = u(~ . + factor(id):t1)),
    regions.Z = list(list(Q.type = c("linear", "quadratic"), index = reg, Z = "Z1", gamma = "block"),
                     form = .es_f(~ . + factor(rt) + Z1:factor(block)),
                     own = u(~ . + factor(id):t1 + factor(id):t2)),
    factor = list(list(Q.type = "linear", r = 1), own = u(~ . + factor(id):t1), r = 1),
    group.factor = list(list(Q = "q2", kappa = "g1", r = 1), own = u(~ . + factor(g1):q2), r = 1))
  for (n in names(cs)) for (never in c(FALSE, TRUE)) {
    ## with not-yet-treated units the cubic trend takes 10,000 rounds: see below
    if (n == "cubic" && !never) next
    a <- c(cs[[n]][[1]], method = "cfe"); if (is.null(a$r)) a$r <- 0
    if (never) a$time.component.from <- .es_nt
    lab <- paste(n, if (never) "never-treated")
    h <- do.call(.es_hand, c(list(d), cs[[n]][-1], never = never))
    ## calendar years for every other model, so that the file stays short
    years <- n %in% c("quadratic", "cubic", "regions.Z", "factor"); q <- if (years) y else d
    .es_same(do.call(.es_tight, c(list(q), a)), q, h, 1e-4, lab)
  }
  z <- .es_panel(TT = 16, start = c(14, 14, 15, 15, 16, 16)); z$t1 <- z$time - 8
  z$t2 <- z$t1^2; z$t3 <- z$t1^3
  f <- .es_fit(z, method = "cfe", r = 0, Q.type = c("linear", "quadratic", "cubic"), tol = 1e-8,
               max.iteration = 50000)
  .es_same(f, z, .es_hand(z, own = cs$cubic$own), 1e-2, "cubic, late treatment")
  ## at the default tolerance the start of the calendar does not matter
  for (q in list("linear", c("linear", "quadratic")))
    expect_equal(.es_fit(y, method = "cfe", r = 0, Q.type = q)$att.avg,
                 .es_fit(d, method = "cfe", r = 0, Q.type = q)$att.avg, tolerance = 1e-8)
})

## ---- fitted values where the panel has gaps ----------------------------------------------

test_that("Y.ct.full at a cell without an outcome is the fitted value with the covariates at 0", {
  skip_on_cran()
  d <- .es_panel(); d$X1 <- d$X1 + 100; d$X2 <- d$X2 + 5; d$Y <- d$Y + 50
  all <- merge(expand.grid(id = unique(d$id), time = unique(d$time)), d, all.x = TRUE)
  all$D <- as.integer(all$time >= .es_first(transform(all, D = ifelse(is.na(D), 0, D))))
  gap <- is.na(all$Y); all$X1[gap] <- all$X2[gap] <- 0
  expect_gt(sum(gap), 30)
  for (a in list(list(method = "fe"), list(method = "ife", r = 1), list(method = "cfe", r = 0),
                 list(method = "cfe", r = 1))) {
    f <- do.call(.es_tight, c(list(d), a)); r <- if (is.null(a$r)) 0 else a$r
    h <- .es_hand(all, r = r)
    expect_lt(max(abs(.es_at(f$Y.ct.full, f, all) - h)[gap]), 1e-5, label = paste(a$method, r))
  }
})

## Outcomes without noise: the model that made them predicts every hidden outcome exactly.
test_that("fect_mspe() predicts hidden outcomes with their own covariates", {
  skip_on_cran()
  d <- .es_panel(TT = 14, start = c(9, 9, 10, 11, 12, 12), gaps = FALSE)
  set.seed(4); out <- sample(which(d$D == 0), 30)
  L <- rnorm(24)[d$id]; far <- 1.5 * 100 - 2 * 5
  d$X1 <- d$X1 + 100; d$X2 <- d$X2 + 5
  y <- list(add = d$add + far, factor = d$add + far + L * d$q1, trend = d$add + far + d$slope,
            Z = d$add + far + d$Z1 * d$q2)
  cs <- list(
    fe = list("add", method = "fe"), mc = list("add", method = "mc", lambda = 0.01),
    ife = list("factor", method = "ife", r = 1), gsynth0 = list("add", method = "gsynth", r = 0),
    gsynth = list("factor", method = "gsynth", r = 1), cfe = list("factor", method = "cfe", r = 1),
    cfe.trend = list("trend", method = "cfe", r = 0, Q.type = "linear"),
    cfe.Z = list("Z", method = "cfe", r = 0, Z = "Z1"),
    cfe.never = list("Z", method = "cfe", r = 0, Z = "Z1", time.component.from = .es_nt),
    ife.never = list("factor", method = "ife", r = 1, time.component.from = .es_nt))
  for (n in names(cs)) for (cv in c("block", "rolling")) for (norm in unique(c(FALSE, cv == "rolling"))) {
    a <- cs[[n]]; q <- d; q$Y <- y[[a[[1]]]]; q$Y[out[1:15]] <- NA; q <- q[-out[16:30], ]
    f <- do.call(.es_tight, c(list(q), a[-1], normalize = norm))
    m <- .es_said(fect_mspe(f, seed = 3, cv.method = cv, k = 2, cv.prop = 0.15, min.T0 = 4))
    expect_gt(sum(m$records$Hidden_N), 5)
    expect_lt(max(m$records$MSPE), 1e-6, label = paste(n, cv, if (norm) "normalized", "held-out error"))
  }
})

test_that("cross-validation scores equal those of a regression without the hidden outcomes", {
  skip_on_cran()
  d <- .es_panel(TT = 14, start = c(9, 9, 10, 11, 12, 12)); d$X1 <- d$X1 + 100; d$X2 <- d$X2 + 5
  for (cv in c("rolling", "block")) for (norm in c(FALSE, TRUE)) {
    f <- .es_fit(d, method = "ife", r = c(0, 1), CV = TRUE, k = 3, cv.method = cv, seed = 2,
                 normalize = norm)
    cell <- match(d$time, f$rawtime) + length(f$rawtime) * (match(d$id, f$id) - 1)
    e <- unlist(lapply(seq_along(f$rmCV), function(z) {
      s <- cell %in% f$estCV[[z]] & !is.na(d$Y)
      (d$Y - .es_hand(d, held = cell %in% f$rmCV[[z]]))[s]
    }))
    expect_equal(f$CV.out.ife[[1, "MSPE"]], mean(e^2), tolerance = 1e-3, label = paste(cv, norm))
  }
  ## each outcome of a treated unit before treatment left out in turn
  pre <- which(.es_ever(d) & !is.na(d$Y) & d$time < .es_first(d))
  loo <- function(r) mean(vapply(pre, function(i) {
    (d$Y - .es_hand(d, r = r, never = TRUE, held = seq_len(nrow(d)) == i))[i]
  }, 0)^2)
  hand <- loo(0)
  for (m in c("gsynth", "cfe")) {
    f <- .es_fit(d, method = m, r = c(0, 1), CV = TRUE, cv.method = "loo", time.component.from = .es_nt)
    expect_equal(f$CV.out[[1, "MSPE"]], hand, tolerance = 1e-6, label = m)
  }
})

test_that("a constant added to a covariate leaves the cross-validation scores as they are", {
  skip_on_cran()
  d <- .es_panel(TT = 14, start = c(9, 9, 10, 11, 12, 12)); q <- d; q$X1 <- q$X1 + 100
  cs <- list(list(method = "ife", r = c(0, 2)), list(method = "gsynth", r = c(0, 2)),
             list(method = "mc", lambda = c(0.05, 0.02)),
             list(method = "cfe", r = c(0, 2), Z = "Z1", time.component.from = .es_nt))
  for (a in cs) for (cv in c("rolling", "block", "treated_units")) {
    s <- lapply(list(d, q), function(x) {
      f <- do.call(.es_fit, c(list(x), a, CV = TRUE, k = 2, cv.method = cv, seed = 2))
      f$CV.out[, c("MSPE", "WMSPE", "GMSPE", "MAD")]
    })
    expect_equal(s[[2]], s[[1]], tolerance = 1e-6, label = paste(a$method, cv))
  }
})

## ---- Z.param and Q.param -----------------------------------------------------------------

test_that("Z.param and Q.param give each variable its groupings, in both forms", {
  skip_on_cran()
  d <- .es_panel(TT = 16, start = c(11, 11, 12, 13, 14, 14)); Z <- c("Z1", "Z2"); Q <- c("q1", "q2")
  one <- .es_f(~ . + Z1:factor(block) + Z2:factor(half))
  mix <- .es_f(~ . + Z1:factor(block) + Z1:factor(half) + Z2:factor(half))
  full <- .es_f(~ . + (Z1 + Z2):factor(block) + (Z1 + Z2):factor(half))
  both <- .es_f(~ . + Z1:factor(block) + Z2:factor(block))
  zs <- list(
    list(one, c("block", "half"), list(block = "Z1", half = "Z2")),
    list(one, c("block", "half"), list(Z1 = "block", Z2 = "half")),
    list(mix, c("block", "half"), list(block = "Z1", half = Z)),
    list(mix, c("block", "half"), list(Z1 = c("block", "half"), Z2 = "half")),
    list(both, "block", list(block = Z)), list(both, "block", list(Z1 = "block", Z2 = "block")),
    list(full, c("block", "half"), NULL))
  for (never in c(FALSE, TRUE)) for (i in seq_along(zs)) {
    f <- .es_tight(d, method = "cfe", r = 0, Z = Z, gamma = zs[[i]][[2]], Z.param = zs[[i]][[3]],
                   time.component.from = if (never) .es_nt else "notyettreated")
    .es_same(f, d, .es_hand(d, zs[[i]][[1]], never = never), 1e-5, paste("Z.param", i, never))
  }
  I <- ~ factor(id)
  qs <- list(
    list(update(I, ~ . + factor(g1):q1 + factor(g2):q2), c("g1", "g2"), list(g1 = "q1", g2 = "q2")),
    list(update(I, ~ . + factor(g1):q1 + factor(g2):q2), c("g1", "g2"), list(q1 = "g1", q2 = "g2")),
    list(update(I, ~ . + factor(g1):q1 + factor(g1):q2), "g1", list(g1 = Q)),
    list(update(I, ~ . + factor(g1):q1 + factor(g1):q2), "g1", list(q1 = "g1", q2 = "g1")),
    list(update(I, ~ . + factor(g1):q1 + factor(g1):q2 + factor(g2):q1 + factor(g2):q2),
         c("g1", "g2"), NULL))
  for (never in c(FALSE, TRUE)) for (i in seq_along(qs)) {
    f <- .es_tight(d, method = "cfe", r = 0, Q = Q, kappa = qs[[i]][[2]], Q.param = qs[[i]][[3]],
                   time.component.from = if (never) .es_nt else "notyettreated")
    .es_same(f, d, .es_hand(d, own = qs[[i]][[1]], never = never), 1e-5, paste("Q.param", i, never))
  }
})

test_that("Z.param and Q.param stop on names that do not match and on a variable left out", {
  skip_on_cran()
  d <- .es_panel()
  z <- function(gamma, p) .es_fit(d, method = "cfe", r = 0, Z = c("Z1", "Z2"), gamma = gamma, Z.param = p)
  q <- function(kappa, p) .es_fit(d, method = "cfe", r = 0, Q = c("q1", "q2"), kappa = kappa, Q.param = p)
  gm <- c("block", "half"); km <- c("g1", "g2")
  expect_error(z(gm, list(block = "Z1", decade = "Z2")), "same groupings.*decade")
  expect_error(z(gm, list(block = "Z1", half = "Z9")), "Z9.*not in \"Z\"")
  expect_error(z(gm, list("Z1", "Z2")), "must be a list with names")
  expect_error(z(gm, list(block = "Z1", "Z2")), "must be a list with names")
  expect_error(z(gm, list(block = "Z1")), "same groupings")
  expect_error(z("block", list(block = "Z1")), "no grouping for \"Z2\"")
  expect_error(z("block", list(Z1 = "block")), "no grouping for \"Z2\"")
  expect_error(q(km, list(g1 = "q1", region = "q2")), "same groupings.*region")
  expect_error(q(km, list(g1 = "q1", g2 = "q9")), "q9.*not in \"Q\"")
  expect_error(q(km, list("q1", "q2")), "must be a list with names")
  expect_error(q("g1", list(g1 = "q1")), "no grouping for \"q2\"")
  expect_error(q("g1", list(q1 = "g1")), "no grouping for \"q2\"")
})

## ---- the reported pieces -----------------------------------------------------------------

test_that("the reported constant, effects, coefficients and factors add up to the fitted values", {
  skip_on_cran()
  d <- .es_panel(); d$X1 <- d$X1 + 100; d$Y <- d$Y + 300
  cs <- list(
    fe = list(method = "fe"), ife = list(method = "ife", r = 2), cfe = list(method = "cfe", r = 1),
    weighted = list(method = "cfe", r = 1, W = "w"), normalized = list(method = "ife", r = 1, normalize = TRUE),
    gsynth = list(method = "gsynth", r = 1),
    fe.never = list(method = "fe", time.component.from = .es_nt),
    cfe.never = list(method = "cfe", r = 1, time.component.from = .es_nt),
    Z = list(method = "cfe", r = 1, Z = "Z1"), Q = list(method = "cfe", r = 1, Q = "q2"),
    ZQ = list(method = "cfe", r = 0, Z = c("Z1", "Z2"), Q = c("q1", "q2")))
  for (n in names(cs)) for (force in c("two-way", "unit", "time")) {
    f <- do.call(.es_fit, c(list(d), cs[[n]], force = force))
    id <- match(d$id, f$id); tt <- match(d$time, f$rawtime)
    ## effects and loadings of all units, or of the treated and the others apart
    unit <- function(x, tr, co) {
      if (length(x) > 0) return(as.matrix(x))
      m <- matrix(0, length(f$id), max(1, NCOL(tr), NCOL(co)))
      if (length(tr) > 0) { m[f$tr, ] <- tr; m[f$co, ] <- co }
      m
    }
    p <- c(f$mu) + unit(f$alpha, f$alpha.tr, f$alpha.co)[id, 1] + drop(cbind(d$X1, d$X2) %*% f$beta)
    if (length(f$xi) > 0) p <- p + f$xi[tt]
    if (!is.null(f$factor)) p <- p + rowSums(as.matrix(f$factor)[tt, , drop = FALSE] *
      unit(f$lambda, f$lambda.tr, f$lambda.co)[id, , drop = FALSE])
    z <- cs[[n]]$Z; q <- cs[[n]]$Q
    if (!is.null(z)) p <- p + rowSums(as.matrix(d[z]) * f$gamma[[1]][tt, , drop = FALSE])
    if (!is.null(q)) p <- p + rowSums(as.matrix(d[q]) * t(f$kappa[[1]])[id, , drop = FALSE])
    gap <- abs(.es_at(f$Y.ct, f, d) - p); obs <- !is.na(d$Y)
    expect_lt(max(gap[obs & d$D == 1]), 1e-8, label = paste(n, force, "treated"))
    expect_lt(max(gap[obs & d$D == 0]), 1e-8, label = paste(n, force, "untreated"))
  }
})

## ---- standard errors ---------------------------------------------------------------------

test_that("standard errors do not depend on the mean of a covariate", {
  skip_on_cran()
  d <- .es_panel(); d$X1 <- d$X1 + 1000; d$X2 <- d$X2 - 200
  z <- d; z$X1 <- z$X1 - mean(z$X1); z$X2 <- z$X2 - mean(z$X2)
  cs <- list(list(method = "fe"), list(method = "ife", r = 1), list(method = "mc", lambda = 0.02),
             list(method = "cfe", r = 1, W = "w"), list(method = "gsynth", r = 1),
             list(method = "cfe", r = 1, time.component.from = .es_nt))
  for (a in cs) for (v in c("bootstrap", if (a$method == "gsynth") "jackknife")) {
    g <- lapply(list(d, z), function(q)
      do.call(.es_fit, c(list(q), a, se = TRUE, vartype = v, nboots = 6, seed = 5)))
    lab <- paste(a$method, v)
    expect_gt(g[[2]]$est.avg[1, "S.E."], 0)
    expect_equal(g[[1]]$est.avg, g[[2]]$est.avg, tolerance = 1e-7, label = lab)
    expect_equal(g[[1]]$est.att, g[[2]]$est.att, tolerance = 1e-7, label = lab)
    expect_equal(g[[1]]$est.beta, g[[2]]$est.beta, tolerance = 1e-7, label = lab)
  }
})

## ---- no outcome under treatment ----------------------------------------------------------

test_that("without outcomes under treatment, the effects after it are still reported", {
  skip_on_cran()
  d <- .es_panel(gaps = FALSE, off = TRUE, start = c(5, 5, 6, 7)); d$Y[d$D == 1] <- NA
  end <- ave(ifelse(d$D == 1, d$time, -Inf), d$id, FUN = max); after <- .es_ever(d) & d$time > end
  none <- d; none$Y[after] <- NA
  for (m in c("fe", "cfe")) for (from in c("notyettreated", .es_nt)) {
    a <- list(method = m, time.component.from = from); if (m == "cfe") a$r <- 0
    f <- do.call(.es_tight, c(list(d), a)); lab <- paste(m, from)
    hand <- tapply((d$Y - .es_hand(d, never = from == .es_nt))[after], (d$time - end)[after], mean)
    expect_true(is.na(f$att.avg), label = paste(lab, "ATT is missing"))
    expect_equal(c(f$att.off)[match(as.numeric(names(hand)), f$time.off)], as.numeric(hand),
                 tolerance = 1e-6, label = paste(lab, "effects after treatment"))
    b <- do.call(.es_fit, c(list(d), a, se = TRUE, nboots = 10, seed = 1))
    expect_true(is.na(b$est.avg[1, "ATT.avg"]), label = paste(lab, "bootstrap ATT is missing"))
    expect_error(do.call(.es_fit, c(list(d), a, se = TRUE, vartype = "jackknife")),
                 "No treated observation is left")
    expect_error(do.call(.es_fit, c(list(none), a)), "No treated observation is left")
  }
})
