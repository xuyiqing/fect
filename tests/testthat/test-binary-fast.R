## The fast probit fits (src/binary_fast.cpp): without factors the maximum of the
## likelihood, with factors the same rounds as inter_fe_d_ub() and inter_fe_d_qr_ub().

bf_panel <- function(N, TT, r, seed, gaps = 0, p = 2) {
    set.seed(seed)
    F <- matrix(rnorm(TT * r), TT, r)
    L <- matrix(rnorm(N * r), N, r)
    X <- array(rnorm(TT * N * p), c(TT, N, p))
    D <- matrix(0, TT, N)
    for (i in seq_len(N %/% 4)) D[sample((TT %/% 2 + 2):(TT - 2), 1):TT, i] <- 1
    E <- -0.2 + rep(1, TT) %o% rnorm(N, 0, 0.4) + rnorm(TT, 0, 0.3) %o% rep(1, N) + 0.6 * F %*% t(L)
    if (p > 0) E <- E + 0.5 * X[, , 1]
    I <- matrix(as.numeric(runif(TT * N) >= gaps), TT, N)
    Y <- matrix(as.numeric(E + 0.5 * D + rnorm(TT * N) > 0), TT, N)
    list(Y = Y * I, D = D, X = X, II = (1 - D) * I, I = I)
}
bf_long <- function(d) {
    TT <- nrow(d$Y); N <- ncol(d$Y)
    out <- data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N),
                      Y = c(d$Y), D = c(d$D), X1 = c(d$X[, , 1]), X2 = c(d$X[, , 2]))
    out[c(d$I) == 1, ]
}
bf_start <- function(d, r, force, QR) {
    TT <- nrow(d$Y); N <- ncol(d$Y)
    Y <- d$Y; Y[d$II == 0] <- 0
    long <- cbind(c(Y), rep(seq_len(N), each = TT), rep(seq_len(TT), N), matrix(d$X, TT * N))
    c(list(Y = Y), BiInitialFit(long, QR = QR, r = r, force = force, oci = which(d$II == 1)))
}

test_that("the normal functions agree with pnorm() and dnorm(), tails included", {
    z <- c(seq(-38, 38, 0.013), 0, 1e-9, -1e-9, -200)
    got <- probit_cells(z)
    logp <- pnorm(z, log.p = TRUE)
    expect_equal(got[, 1], logp, tolerance = 1e-11)
    expect_lt(max(abs(got[, 2] / exp(dnorm(z, log = TRUE) - logp) - 1)[z < 30]), 1e-10)
})

test_that("without factors the fit is glm()'s, whatever tol is", {
    for (force in 0:3) {
        d <- bf_panel(40, 20, 1, 20 + force, gaps = 0.04)
        w <- data.frame(y = c(d$Y), i = factor(col(d$Y)), t = factor(row(d$Y)),
                        x1 = c(d$X[, , 1]), x2 = c(d$X[, , 2]))
        rhs <- c("x1", "x2", if (force %in% c(1, 3)) "i", if (force %in% 2:3) "t")
        g <- suppressWarnings(glm(reformulate(rhs, "y"), binomial("probit"), w[c(d$II) == 1, ],
                                  control = glm.control(1e-14, 200)))
        p <- suppressWarnings(predict(g, w, type = "response"))
        for (QR in c(FALSE, TRUE)) for (tol in c(1e-3, 1e-9)) {
            f <- .fect_binary_estimate(d$Y, d$X, d$II, 0, force, QR, tol)
            expect_true(f$converged)
            expect_equal(c(pnorm(f$fit)), unname(p), tolerance = 1e-7)
            expect_equal(c(f$beta), unname(coef(g)[c("x1", "x2")]), tolerance = 1e-6)
            ## the pieces add up to the index
            index <- f$mu + d$X[, , 1] * f$beta[1] + d$X[, , 2] * f$beta[2]
            if (force %in% c(1, 3)) index <- index + rep(1, 20) %o% c(f$alpha)
            if (force %in% 2:3) index <- index + c(f$xi) %o% rep(1, 40)
            expect_equal(index, f$fit, tolerance = 1e-10)
        }
    }
})

test_that("a covariate's units, a constant added to it and the order of the rows do not matter", {
    d <- bf_long(bf_panel(40, 20, 1, 31, gaps = 0.03))
    fit <- function(v) suppressMessages(fect(Y ~ D + X1 + X2, v, index = c("id", "time"), method = "ife",
                                             binary = TRUE, r = 0, CV = FALSE, se = FALSE))
    a <- fit(d)
    v <- d; v$X1 <- v$X1 * 1e8 + 5e8
    b <- fit(v)
    expect_equal(b$att.avg, a$att.avg, tolerance = 1e-8)
    expect_equal(b$beta[1] * 1e8, a$beta[1], tolerance = 1e-6)
    set.seed(1)
    expect_equal(fit(d[sample(nrow(d)), ])$att.avg, a$att.avg, tolerance = 1e-10)
})

test_that("a unit with the same outcome in every untreated period gets a probability of 0 or 1", {
    d <- bf_panel(40, 20, 1, 32)
    before <- d$D[, 1] == 0
    d$Y[before, 1] <- 0
    f <- .fect_binary_estimate(d$Y, d$X, d$II, 0, 3, FALSE, 1e-5)
    expect_true(f$converged)
    expect_lt(max(pnorm(f$fit[!before, 1])), 1e-6)
    expect_true(all(is.finite(f$fit)))
})

test_that("with factors the rounds and results are those of the general routines", {
    for (force in 0:3) for (r in 1:2) {
        d <- bf_panel(30 + 5 * r, 20, r, 40 + 10 * force + r, gaps = 0.03 * (r == 2))
        for (QR in c(FALSE, TRUE)) {
            s <- bf_start(d, r, force, QR)
            if (QR) {
                old <- inter_fe_d_qr_ub(s$Y, s$Y0, s$FE0, s$factor0, s$xi0, d$X, d$II, r, force, tol = 1e-4)
                new <- probit_ife_qr(s$Y, s$Y0, s$FE0, s$factor0, s$xi0, d$X, d$II, r, force, tol = 1e-4)
            } else {
                old <- inter_fe_d_ub(s$Y, s$Y0, s$FE0, d$X, d$II, r, force, tol = 1e-4)
                new <- probit_ife(s$Y, s$Y0, s$FE0, d$X, d$II, r, force, tol = 1e-4)
            }
            expect_setequal(names(new), names(old))
            expect_identical(new$niter, old$niter)
            for (k in setdiff(names(old), c("factor", "lambda"))) {
                expect_equal(c(new[[k]]), c(old[[k]]), tolerance = 1e-7, info = paste(k, force, r, QR))
            }
            expect_equal(new$factor %*% t(new$lambda), old$factor %*% t(old$lambda), tolerance = 1e-7)
        }
    }
})

test_that("a panel longer than wide and one without covariates follow the same rounds", {
    d <- bf_panel(16, 40, 1, 71)
    s <- bf_start(d, 1, 3, FALSE)
    old <- inter_fe_d_ub(s$Y, s$Y0, s$FE0, d$X, d$II, 1, 3, tol = 1e-4)
    new <- probit_ife(s$Y, s$Y0, s$FE0, d$X, d$II, 1, 3, tol = 1e-4)
    expect_identical(new$niter, old$niter)
    expect_equal(new$fit, old$fit, tolerance = 1e-7)
    none <- array(0, c(40, 16, 0))
    old <- inter_fe_d_ub(s$Y, s$Y0, s$FE0, none, d$II, 1, 3, tol = 1e-4)
    new <- probit_ife(s$Y, s$Y0, s$FE0, none, d$II, 1, 3, tol = 1e-4)
    expect_identical(new$niter, old$niter)
    expect_equal(new$fit, old$fit, tolerance = 1e-7)
})

test_that("the starting regression is least squares with unit and period effects", {
    for (gaps in c(0, 0.1)) {
        d <- bf_panel(30, 18, 1, 80, gaps = gaps)
        w <- data.frame(y = c(d$Y), i = factor(col(d$Y)), t = factor(row(d$Y)), x1 = c(d$X[, , 1]), x2 = c(d$X[, , 2]))
        g <- lm(y ~ i + t + x1 + x2, w[c(d$II) == 1, ])
        f <- additive_ls(d$Y, d$X, d$II, TRUE, TRUE)
        expect_equal(c(f$fit), unname(predict(g, w)), tolerance = 1e-9)
        f <- additive_ls(t(d$Y), aperm(d$X, c(2, 1, 3)), t(d$II), TRUE, TRUE) # units are the shorter side
        expect_equal(c(t(f$fit)), unname(predict(g, w)), tolerance = 1e-9)
    }
})

test_that("covariates that are collinear give finite coefficients that share the effect", {
    d <- bf_panel(40, 20, 0, 91)
    one <- .fect_binary_estimate(d$Y, d$X[, , 1, drop = FALSE], d$II, 0, 3, FALSE, 1e-5)
    X <- d$X
    X[, , 2] <- X[, , 1]
    f <- .fect_binary_estimate(d$Y, X, d$II, 0, 3, FALSE, 1e-5)
    expect_equal(c(f$beta), rep(one$beta[1] / 2, 2), tolerance = 1e-6)
    expect_equal(f$fit, one$fit, tolerance = 1e-6)
    ## a covariate equal to another except in one unit, which a jackknife refit leaves out
    w <- bf_long(d)
    w$X2 <- ifelse(w$id == 1, w$X2, w$X1)
    j <- suppressMessages(fect(Y ~ D + X1 + X2, data = w, index = c("id", "time"), method = "ife", binary = TRUE, r = 0,
                               CV = FALSE, se = TRUE, vartype = "jackknife", parallel = FALSE))
    expect_lt(max(abs(j$beta.boot)), 5)
})

test_that("an infinite covariate value and max.iteration = 0 stop with a message", {
    d <- bf_panel(30, 20, 0, 92)
    for (r in 0:1) {
        X <- d$X
        X[5, 3, 1] <- -Inf
        expect_error(.fect_binary_estimate(d$Y, X, d$II, r, 3, FALSE, 1e-5), "infinite values")
        expect_error(.fect_binary_estimate(d$Y, d$X, d$II, r, 3, FALSE, 1e-5, 0), "max.iteration must be at least 1")
    }
})

test_that("a sparse staggered panel converges when the likelihood is flat", {
    set.seed(1)
    n <- 100
    from <- 1 + round((seq_len(n) - 1) / (n - 1) * (n - 6)) # each unit is seen in 6 periods
    I <- vapply(from, function(s) as.numeric(seq_len(n) %in% s:(s + 5)), numeric(n))
    X <- array(rnorm(n * n), c(n, n, 1))
    Y <- (rep(1, n) %o% rnorm(n) + 0.5 * X[, , 1] + rnorm(n * n) > 0) * I
    f <- .fect_binary_estimate(Y, X, I, 0, 3, FALSE, 1e-5)
    expect_true(f$converged)
    expect_lt(f$niter, 200)
    more <- probit_additive(Y, X, I, 1 - I, 3L, FALSE, 5L * f$niter, 1e-16)
    expect_equal(f$loglikelihood, more$loglikelihood, tolerance = 1e-9)
})

test_that("the starting regression is the same in a large panel", {
    d <- bf_panel(40, 25, 1, 93, gaps = 0.2)
    for (y in list(d, list(Y = t(d$Y), X = aperm(d$X, c(2, 1, 3)), II = t(d$II)))) {
        a <- additive_ls(y$Y, y$X, y$II, TRUE, TRUE)
        b <- additive_ls(y$Y, y$X, y$II, TRUE, TRUE, limit = 0L) # the route for more than 600 units and periods
        expect_equal(a, b, tolerance = 1e-9)
    }
    ## each unit seen in 6 of 200 periods: slow for alternating means
    n <- 200
    from <- 1 + round((seq_len(n) - 1) / (n - 1) * (n - 6))
    I <- vapply(from, function(s) as.numeric(seq_len(n) %in% s:(s + 5)), numeric(n))
    set.seed(2)
    Y <- matrix(as.numeric(rnorm(n * n) > 0), n) * I
    none <- array(0, c(n, n, 0))
    used <- I == 1
    expect_equal(additive_ls(Y, none, I, TRUE, TRUE)$fit[used], additive_ls(Y, none, I, TRUE, TRUE, limit = 0L)$fit[used],
                 tolerance = 1e-8)
})

test_that("a covariate that predicts the outcome perfectly gives a warning", {
    d <- bf_panel(40, 20, 0, 94)
    w <- bf_long(d)
    rare <- w$D == 0 & w$id %in% 1:6 & w$time <= 3
    w$X2 <- as.numeric(rare | (w$D == 1 & w$time %% 2 == 0))
    fit <- function(dat) fect(Y ~ D + X1 + X2, data = dat, index = c("id", "time"), method = "ife", binary = TRUE, r = 0,
                              CV = FALSE, se = FALSE)
    expect_no_warning(suppressMessages(fit(w)))
    w$Y[rare] <- 0
    expect_warning(suppressMessages(fit(w)), "no finite value")
})
