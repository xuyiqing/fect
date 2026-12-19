## Binary Probit IFE: method choices, pre-trend tests and the equivalence plot.

make_binary_panel <- function(seed = 512) {
    set.seed(seed)
    N <- 30L; TT <- 16L
    d <- expand.grid(time = seq_len(TT), id = seq_len(N))
    d$D <- as.integer(d$id > 20 & d$time >= 10)
    d$X <- rnorm(nrow(d), sd = 0.3)
    u <- rnorm(N, sd = 0.25); tt <- rnorm(TT, sd = 0.2)
    d$Y <- rbinom(nrow(d), 1, pnorm(d$X + u[d$id] + tt[d$time] + 0.4 * d$D))
    d
}

bin_fit <- function(d, ...) {
    suppressMessages(fect(Y ~ D + X, data = d, index = c("id", "time"),
        binary = TRUE, QR = TRUE, parallel = FALSE, tol = 1e-3, ...))
}

test_that("binary = TRUE refuses methods it would ignore", {
    d <- make_binary_panel()
    for (m in c("gsynth", "mc", "cfe", "both")) {
        expect_error(bin_fit(d, method = m, r = 1, CV = FALSE, se = FALSE),
                     "not available for binary outcomes")
    }
    ## method = "fe" is the probit with no factors, the same as "ife" with r = 0
    fe <- bin_fit(d, method = "fe", se = FALSE)
    ife0 <- bin_fit(d, method = "ife", r = 0, CV = FALSE, se = FALSE)
    expect_equal(fe$att.avg, ife0$att.avg)
})

test_that("binary fits report pre-trend tests; equivalence needs a margin", {
    d <- make_binary_panel()
    fit <- bin_fit(d, method = "ife", r = 1, CV = FALSE, se = TRUE,
                   vartype = "jackknife")
    expect_false(is.null(fit$test.out))
    expect_true(is.finite(fit$test.out$f.p))
    ## no default margin on the probability scale
    expect_true(is.na(fit$test.out$tost.threshold))
    expect_true(is.na(fit$test.out$tost.equiv.p))
    expect_error(plot(fit, type = "equiv"), "no default equivalence margin")
    expect_s3_class(plot(fit, type = "equiv", tost.threshold = 0.05), "ggplot")
    expect_s3_class(plot(fit, type = "equiv", bound = "min"), "ggplot")
    expect_s3_class(plot(fit), "ggplot")

    fit.m <- bin_fit(d, method = "ife", r = 1, CV = FALSE, se = TRUE,
                     vartype = "jackknife", tost.threshold = 0.05)
    expect_equal(fit.m$test.out$tost.threshold, 0.05)
    expect_true(is.finite(fit.m$test.out$tost.equiv.p))
    expect_s3_class(plot(fit.m, type = "equiv"), "ggplot")
})
