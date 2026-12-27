## The helpers that every round of the linear EM loops calls (src/auxiliary.cpp, src/fe_sub.cpp):
## same numbers and same lists as their definitions.

llh_data <- function(TT, N, p, seed = 1) {
    set.seed(seed)
    list(X = array(rnorm(TT * N * p), c(TT, N, p)), Y = matrix(rnorm(TT * N), TT, N),
         FE = matrix(rnorm(TT * N), TT, N), W = matrix(runif(TT * N, 0.2, 3), TT, N), A = crossprod(matrix(rnorm(9 * p), 9, p)))
}

test_that("the covariate step is the cross-product of the covariates and the outcome", {
    for (dims in list(c(12, 30, 3), c(30, 12, 1))) {
        d <- llh_data(dims[1], dims[2], dims[3])
        X <- matrix(d$X, ncol = dims[3])
        rest <- c(d$Y - d$FE)
        expect_equal(panel_beta(d$X, d$A, d$Y, d$FE), d$A %*% crossprod(X, rest), tolerance = 1e-12)
        expect_equal(wpanel_beta(d$X, d$A, d$W, d$Y, d$FE), d$A %*% crossprod(X, c(d$W) * rest), tolerance = 1e-12)
    }
})

test_that("the helpers return the same names, in the same order, for every force", {
    d <- llh_data(12, 20, 1)
    effects <- list(character(0), "alpha", "xi", c("alpha", "xi"))
    for (force in 0:3) {
        y <- Y_demean(d$Y, force)
        e <- effects[[force + 1]]
        expect_named(y, c("mu_Y", "YY", if (length(e)) paste0(e, "_Y")))
        a <- colMeans(d$Y)
        x <- rowMeans(d$Y)
        add <- fe_add(cbind(a), cbind(x), mean(d$Y), 12, 20, force)
        expect_named(add, c("mu", "FE_ad", e))
        expected <- mean(d$Y) + (force %in% c(1, 3)) * rep(a - mean(d$Y), each = 12) + (force %in% 2:3) * rep(x - mean(d$Y), 20)
        expect_equal(c(add$FE_ad), rep_len(expected, 240), tolerance = 1e-12)
        fit <- ife(d$Y, force, 0, 2, 0, 0)
        expect_named(fit, c("mu", "FE", e, "lambda", "factor", "VNT", "FE_inter_use"))
    }
    for (r in c(0, 2)) expect_named(panel_factor(d$Y, r), c("lambda", "factor", "VNT", "FE"))
    f <- panel_factor(d$Y, 2)
    expect_equal(f$FE, f$factor %*% t(f$lambda), tolerance = 1e-12)
})
