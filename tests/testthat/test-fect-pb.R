## fect_pb(): held-out differences, the joint Wald test and the equivalence test.

skip_on_cran()

test_that("fect_pb returns held-out and post estimates with both tests", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    pb <- fect_pb(f, nboots = 30, seed = 1)
    e <- pb$estimates
    expect_equal(sum(e$type == "held-out (block)"), 3)
    expect_equal(sum(e$type == "held-out (single)"), 4)
    expect_true(all(c("stat", "p") %in% names(pb$wald)))
    expect_true(pb$equiv$margin > 0)
    expect_output(print(pb), "Joint Wald")
    expect_s3_class(plot(pb), "ggplot")
})

test_that("the Wald statistic uses the Hotelling F reference", {
    set.seed(2)
    dr <- matrix(rnorm(300), 100, 3)
    est <- c(0.1, -0.2, 0.3)
    w <- fect:::.mod_wald(est, dr)
    W <- as.numeric(t(est) %*% solve(stats::cov(dr)) %*% est)
    expect_equal(unname(w[["stat"]]), W)
    expect_equal(unname(w[["p"]]), stats::pf(W * 97 / (3 * 99), 3, 97, lower.tail = FALSE))
})

test_that("a fixed margin is used as given; the held-out gaps detect failure", {
    data(sim_mod, package = "fect")
    f <- fect(Y_fail ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    pb <- fect_pb(f, nboots = 50, seed = 1, margin = 0.25)
    expect_equal(pb$equiv$margin, 0.25)
    expect_false(pb$equiv$reject)
    expect_lt(pb$wald[["p"]], 0.05)
})

test_that("a continuous moderator gets the flatness test and a band", {
    data(sim_mod, package = "fect")
    f <- fect(Y_c ~ D, data = sim_mod, index = c("id", "time"), moderator = "Mc", parallel = FALSE)
    pb <- fect_pb(f, nboots = 30, seed = 1)
    expect_true(is.finite(pb$flat[["p"]]))
    expect_true(all(c("band.lower", "band.upper") %in% names(pb$curve)))
})
