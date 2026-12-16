## fect_moderate(): effect modification estimates and the bootstrap.

skip_on_cran()

test_that("with one pre and one post period the EM contrast is the triple difference", {
    set.seed(11)
    N <- 80
    M <- rep(0:1, each = N / 2); tr <- rep(rep(0:1, each = N / 4), 2)
    d <- data.frame(id = rep(seq_len(N), each = 3), time = rep(1:3, N))
    d$M <- M[d$id]; d$tr <- tr[d$id]
    d$D <- as.integer(d$tr == 1 & d$time == 3)
    d$Y <- rnorm(N)[d$id] + d$time * (1 + d$M) + d$D * (2 + d$M) + rnorm(nrow(d))
    f <- fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M", parallel = FALSE)
    m <- fect_moderate(f, nboots = 0, heldout = FALSE)
    ## mean change from the pre-period mean, by cell
    ch <- with(d, tapply(Y * (time == 3) - Y * (time < 3) / 2, id, sum))
    cm <- tapply(ch, paste(M, tr), mean)
    ddd <- (cm[["1 1"]] - cm[["1 0"]]) - (cm[["0 1"]] - cm[["0 0"]])
    est <- m$estimates
    expect_equal(est$estimate[est$term == "EM contrast: 1 - 0"], ddd, tolerance = 1e-8)
})

test_that("estimates do not depend on row order or unused factor levels", {
    data(sim_mod, package = "fect")
    d <- sim_mod
    f1 <- fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M", parallel = FALSE)
    m1 <- fect_moderate(f1, nboots = 0)
    set.seed(3)
    d2 <- d[sample(nrow(d)), ]
    d2$M <- factor(d2$M, levels = c(0, 1, 9))
    f2 <- suppressMessages(fect(Y ~ D, data = d2, index = c("id", "time"), moderator = "M",
                                parallel = FALSE))
    m2 <- fect_moderate(f2, nboots = 0, levels = c("0", "1"))
    expect_equal(m1$estimates$estimate, m2$estimates$estimate, tolerance = 1e-10)
})

test_that("the bootstrap returns intervals and draws, and a seed reproduces them", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    a <- fect_moderate(f, nboots = 20, seed = 7)
    b <- fect_moderate(f, nboots = 20, seed = 7)
    expect_equal(a$estimates, b$estimates)
    expect_equal(nrow(a$draws), 20)
    expect_true(all(a$estimates$ci.lower <= a$estimates$estimate &
                        a$estimates$estimate <= a$estimates$ci.upper))
    expect_output(print(a), "EM contrast")
})

test_that("a continuous moderator gives slopes and a curve", {
    data(sim_mod, package = "fect")
    f <- fect(Y_c ~ D, data = sim_mod, index = c("id", "time"), moderator = "Mc", parallel = FALSE)
    m <- fect_moderate(f, nboots = 20, seed = 1)
    expect_true(all(c("slope (least squares)", "average slope") %in% m$estimates$term))
    expect_true(nrow(m$curve) > 0)
    pdf(NULL); on.exit(dev.off())
    p <- plot(m, type = "curve")
    expect_s3_class(p[[1]]$curve, "ggplot")
})
