## fect(..., moderator = ): first stage with moderator-specific period effects.

skip_on_cran()

.mod_dat <- function(seed = 1, N = 120, TT = 8) {
    set.seed(seed)
    M <- rbinom(N, 1, 0.5)
    E <- sample(c(5L, 6L, NA), N, replace = TRUE)
    d <- expand.grid(time = seq_len(TT), id = seq_len(N))
    d$M <- M[d$id]
    d$D <- as.integer(!is.na(E[d$id]) & d$time >= E[d$id])
    d$Y <- rnorm(N)[d$id] + rnorm(TT)[d$time] + d$M * rnorm(TT)[d$time] +
        d$D * (1 + d$M) + rnorm(nrow(d))
    d
}

test_that("a moderator fit returns the moderator slot and keeps the fect object", {
    d <- .mod_dat()
    f <- fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M", parallel = FALSE)
    expect_s3_class(f, "fect")
    expect_equal(f$moderator$name, "M")
    expect_equal(f$moderator$type, "discrete")
    expect_equal(f$moderator$period.fx, "specific")
    expect_true(is.finite(f$att.avg))
})

test_that("calls without a moderator are unchanged", {
    d <- .mod_dat(2)
    a <- fect(Y ~ D, data = d, index = c("id", "time"), method = "fe", parallel = FALSE, se = FALSE)
    b <- fect(Y ~ D, data = d, index = c("id", "time"), method = "fe", parallel = FALSE, se = FALSE,
              moderator = NULL)
    expect_identical(a$att.avg, b$att.avg)
    expect_identical(a$eff, b$eff)
    expect_null(a$moderator)
})

test_that("argument checks", {
    d <- .mod_dat(3)
    expect_error(fect(Y ~ D, data = d, index = c("id", "time"), moderator = "nope"), "moderator")
    expect_error(fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M", method = "ife"),
                 "fe")
    expect_error(fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M",
                      moderator.fe = "bogus"))
    ## a binary outcome stops rather than fitting the linear first stage
    d$Yb <- as.integer(d$Y > 0)
    expect_error(fect(Yb ~ D, data = d, index = c("id", "time"), moderator = "M",
                      binary = TRUE), "binary")
})

test_that("a moderator that varies before treatment is fixed at its last pre-treatment value", {
    d <- .mod_dat(4)
    d$M2 <- d$M
    d$M2[d$id == 1 & d$time == 1] <- 1 - d$M2[d$id == 1 & d$time == 1]
    expect_message(f <- fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M2",
                             parallel = FALSE), "varies")
    expect_equal(as.character(unname(f$moderator$unit.M[1])),
                 as.character(d$M[d$id == 1 & d$time == 8]))
})

test_that("common period effects and continuous moderators are accepted", {
    d <- .mod_dat(5)
    f <- fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M", moderator.fe = "common",
              parallel = FALSE)
    expect_equal(f$moderator$period.fx, "common")
    d$Mc <- d$M + rnorm(120)[d$id]
    g <- fect(Y ~ D, data = d, index = c("id", "time"), moderator = "Mc", parallel = FALSE)
    expect_equal(g$moderator$type, "continuous")
    expect_equal(g$moderator$period.fx, "linear")
})

test_that("settings the refits cannot honor are refused", {
    d <- .mod_dat(6)
    expect_error(fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M",
                      carryover.rm = 1), "carryover")
    expect_error(fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M",
                      force = "unit"), "two-way")
    d$time <- as.character(d$time)
    expect_error(fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M"),
                 "numeric time index")
})
