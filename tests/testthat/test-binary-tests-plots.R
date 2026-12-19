## Binary Probit IFE: method choices and pre-trend diagnostics in plots.

make_binary_panel <- function(seed = 512) {
    set.seed(seed)
    N <- 30L; TT <- 16L
    d <- expand.grid(time = seq_len(TT), id = seq_len(N))
    d$D <- as.integer(d$id > 20 & d$time >= 10)
    ## units 29-30 leave treatment from period 14
    d$D[d$id > 28 & d$time >= 14] <- 0L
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

test_that("binary plots: no equivalence tests, placebo and carryover tests work", {
    d <- make_binary_panel()
    fit <- bin_fit(d, method = "ife", r = 1, CV = FALSE, se = TRUE,
                   vartype = "jackknife")
    expect_error(plot(fit, type = "equiv"),
                 "Equivalence tests are not available for binary outcomes")
    expect_error(plot(fit, stats = "equiv.p"),
                 "Equivalence tests are not available for binary outcomes")
    expect_s3_class(plot(fit), "ggplot")
    expect_s3_class(plot(fit, stats = "F.p"), "ggplot")

    pl <- bin_fit(d, method = "ife", r = 1, CV = FALSE, se = TRUE,
                  vartype = "jackknife", placeboTest = TRUE,
                  placebo.period = c(-2, 0))
    expect_true(is.finite(pl$est.placebo[1, "p.value"]))
    expect_s3_class(plot(pl), "ggplot")

    co <- bin_fit(d, method = "ife", r = 1, CV = FALSE, se = TRUE,
                  vartype = "jackknife", carryoverTest = TRUE,
                  carryover.period = c(1, 1))
    expect_s3_class(plot(co, type = "exit"), "ggplot")
})
