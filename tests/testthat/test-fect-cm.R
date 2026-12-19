## fect_cm() (causal moderation by inverse-GPS weights) and fect_carryover().

skip_on_cran()

test_that("weighting on H recovers the CM contrast and balances H", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    cm <- fect_cm(f, gps = ~ H, data = sim_mod, nboots = 20, seed = 1)
    e <- cm$estimates
    con <- e$estimate[grepl("^CM contrast", e$term)]
    em <- fect_moderate(f, nboots = 0, heldout = FALSE)$estimates
    emc <- em$estimate[em$term == "EM contrast: 1 - 0"]
    ## H is unbalanced across M, so EM and CM differ; weighting balances H
    expect_gt(abs(emc - con), 0.05)
    expect_lt(abs(cm$balance$smd.after[cm$balance$variable == "H"]), 1e-6)
    expect_output(print(cm), "Causal moderation")
})

test_that("a GPS variable that varies within units is refused", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    d <- sim_mod; d$Hv <- d$H + d$time
    expect_error(fect_cm(f, gps = ~ Hv, data = d, nboots = 0))
})

test_that("the carryover check needs untreated periods after a spell", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    expect_error(fect_carryover(f, nboots = 0), "No untreated periods")
    d <- sim_mod
    d$D[d$time == 12] <- 0
    g <- fect(Y ~ D, data = d, index = c("id", "time"), moderator = "M", parallel = FALSE)
    co <- fect_carryover(g, L = 1, nboots = 20, seed = 1)
    expect_equal(nrow(co$estimates), 3)
})
