## sim_binary: the shipped data and its stored truth.

test_that("sim_binary has the documented design", {
    data("sim_binary", package = "fect", envir = environment())
    expect_equal(dim(sim_binary), c(6000L, 7L))
    expect_named(sim_binary, c("id", "time", "Y", "D", "X1", "X2", "eff"))
    expect_true(all(sim_binary$Y %in% 0:1))
    expect_true(all(sim_binary$D %in% 0:1))
    ## 80 treated units, 10 of which leave treatment
    ever <- tapply(sim_binary$D, sim_binary$id, max)
    expect_equal(sum(ever), 80)
    D <- matrix(sim_binary$D, nrow = 30)   # periods x units (sorted by id, then time)
    expect_equal(sum(apply(D, 2, function(v) any(diff(v) < 0))), 10)
    ## the truth is 0 in untreated cells; in treated cells it lies in [0, 1) (rounded to 4 digits)
    expect_true(all(sim_binary$eff[sim_binary$D == 0] == 0))
    expect_true(all(sim_binary$eff[sim_binary$D == 1] >= 0 &
                    sim_binary$eff[sim_binary$D == 1] < 1))
})

test_that("sim_binary is what data-raw/sim_binary.R generates", {
    gen <- testthat::test_path("..", "..", "data-raw", "sim_binary.R")
    skip_if_not(file.exists(gen), "data-raw/ is not in the built package")
    e <- new.env()
    sys.source(gen, envir = e)
    d <- e$.sim_binary_gen(seed = 20261218)
    d <- d[order(d$id, d$time), ]
    rownames(d) <- NULL
    data("sim_binary", package = "fect", envir = environment())
    expect_equal(d, sim_binary)
})
