## The moderation tools' first stage (R/moderate-engine.R) solves the imputation
## least squares problem by hand. Compare its gaps with lm() on the same cells.

skip_on_cran()

.eng_panel <- function(seed = 1, N = 60, TT = 8, cont = FALSE) {
    set.seed(seed)
    m <- if (cont) rnorm(N) else rbinom(N, 1, 0.5)
    E <- sample(c(5L, 6L, NA), N, replace = TRUE)
    u <- rep(seq_len(N), each = TT); t <- rep(seq_len(TT), N)
    D <- as.integer(!is.na(E[u]) & t >= E[u])
    x <- rnorm(N * TT)
    y <- rnorm(N)[u] + rnorm(TT)[t] + m[u] * rnorm(TT)[t] + 0.5 * x + D + rnorm(N * TT)
    list(u = u, t = t, y = y, D = D, X = cbind(x = x), N = N, TT = TT,
         g = if (cont) rep(1L, N * TT) else m[u] + 1L, G = if (cont) 1L else 2L, m = m[u])
}

.eng_ref <- function(cl, fit, fx) {
    d <- data.frame(y = cl$y, u = factor(cl$u), t = factor(cl$t), g = factor(cl$g),
                    m = cl$m, x = cl$X[, 1])
    f <- switch(fx, common = y ~ u + t + x, specific = y ~ u + g:t + x,
                linear = y ~ u + t + t:m + x)
    fit_lm <- stats::lm(f, data = d[fit, ])
    d$y - stats::predict(fit_lm, newdata = d)
}

test_that("engine gaps match lm() for common, specific and linear period effects", {
    for (fx in c("common", "specific", "linear")) {
        cl <- .eng_panel(cont = fx == "linear")
        fit <- cl$D == 0
        g <- suppressWarnings(fect:::.mod_gaps(cl, fit, fx))
        r <- suppressWarnings(.eng_ref(cl, fit, fx))
        expect_equal(as.vector(g), unname(r), tolerance = 1e-8, info = fx)
    }
})

test_that("a held-out set changes only the fit cells, not the model", {
    cl <- .eng_panel(seed = 2)
    ho <- cl$D == 0 & cl$t %in% c(3, 4) & cl$u %% 2 == 0
    fit <- cl$D == 0 & !ho
    g <- fect:::.mod_gaps(cl, fit, "specific")
    r <- suppressWarnings(.eng_ref(cl, fit, "specific"))
    expect_equal(as.vector(g)[ho], unname(r)[ho], tolerance = 1e-8)
})

test_that("a moderator-by-period cell with no fit cells has no gap", {
    cl <- .eng_panel(seed = 3)
    fit <- cl$D == 0 & !(cl$g == 2 & cl$t == 7)
    g <- fect:::.mod_gaps(cl, fit, "specific")
    expect_true(all(is.na(g[cl$g == 2 & cl$t == 7])))
    expect_true(all(is.finite(g[!(cl$g == 2 & cl$t == 7)])))
})

test_that("event time follows the paper's convention (no zero)", {
    cl <- list(u = rep(1:2, each = 6), t = rep(1:6, 2), D = c(0, 0, 1, 1, 0, 1, rep(0, 6)),
               y = rnorm(12))
    rel <- fect:::.mod_event_time(cl)
    expect_equal(rel[1:6], c(-2, -1, 1, 2, -1, 1))
    expect_true(all(is.na(rel[7:12])))
})

test_that("rescaling a covariate does not change the gaps", {
    cl <- .eng_panel(seed = 4)
    fit <- cl$D == 0
    g1 <- fect:::.mod_gaps(cl, fit, "specific")
    cl2 <- cl; cl2$X <- cl$X * 1e-8
    g2 <- fect:::.mod_gaps(cl2, fit, "specific")
    expect_equal(as.vector(g1), as.vector(g2), tolerance = 1e-8)
})

test_that("a singular bootstrap covariance gives an NA Wald test, not an error", {
    w <- fect:::.mod_wald(c(0, 0, 0), matrix(0, 50, 3))
    expect_true(is.na(w[["p"]]))
})
