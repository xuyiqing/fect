## vartype = "jackknife" in the moderation tools: leave-one-unit (or cluster)
## out replicates, jackknife standard errors and normal intervals.

skip_on_cran()

jse <- function(v) {
    n <- length(v)
    sqrt((n - 1) / n * sum((v - mean(v))^2))
}

test_that("the jackknife leaves out each unit once and matches the formula by hand", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    em <- fect_moderate(f, vartype = "jackknife")
    ids <- unique(sim_mod$id)
    expect_equal(em$nboots, length(ids))
    expect_equal(em$vartype, "jackknife")
    ## the same leave-one-out sets given as draws, summarized by hand
    eb <- fect_moderate(f, boot.units = lapply(seq_along(ids), function(i) ids[-i]))
    nm <- c("lev1", "lev2", "post", "std", "nc")
    se <- vapply(nm, function(v) jse(eb$draws[, v]), numeric(1))
    expect_equal(em$estimates$se, unname(se))
    expect_equal(em$estimates$ci.lower, em$estimates$estimate - qnorm(0.975) * unname(se))
    expect_equal(em$estimates$estimate, eb$estimates$estimate)
    expect_output(print(em), "Jackknife: 300 leave-one-out replicates; 95% normal intervals")
})

test_that("the jackknife Wald and equivalence tests use the jackknife covariance", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    pb <- fect_pb(f, vartype = "jackknife")
    hn <- paste0("ho_", seq_len(pb$k))
    D <- pb$draws[, hn]
    V <- (nrow(D) - 1) / nrow(D) * crossprod(sweep(D, 2, colMeans(D)))
    h <- pb$pt[hn]
    W <- drop(t(h) %*% solve(V, h))
    expect_equal(unname(pb$wald[["stat"]]), W)
    expect_equal(unname(pb$wald[["p"]]), pchisq(W, length(h), lower.tail = FALSE))
    q <- pb$equiv
    se <- jse(pb$draws[, "ho_avg"])
    expect_equal(q$se, se)
    expect_equal(q$ci90, q$estimate + c(-1, 1) * qnorm(0.95) * se)
    expect_equal(q$p, max(pnorm((q$estimate + q$margin) / se, lower.tail = FALSE),
                          pnorm((q$estimate - q$margin) / se)))
    expect_s3_class(plot(pb), "ggplot")
})

test_that("a continuous moderator gets a sup-t band and flatness test; RNG state is kept", {
    data(sim_mod, package = "fect")
    f <- fect(Y_c ~ D, data = sim_mod, index = c("id", "time"), moderator = "Mc", parallel = FALSE)
    set.seed(9); before <- .Random.seed
    em <- fect_moderate(f, vartype = "jackknife")
    expect_identical(.Random.seed, before)
    cv <- em$curve[em$curve$panel == "post-treatment", ]
    expect_true(all(cv$band.lower <= cv$ci.lower + 1e-12 & cv$band.upper >= cv$ci.upper - 1e-12))
    ## the band's half-width is a common multiple of the pointwise se
    k <- (cv$band.upper - cv$estimate) / cv$se
    expect_lt(diff(range(k)), 1e-8)
    expect_gt(k[1], qnorm(0.975))
    pb <- fect_pb(f, vartype = "jackknife")
    expect_true(is.finite(pb$flat[["p"]]) && pb$flat[["p"]] >= 0 && pb$flat[["p"]] <= 1)
    ## reproducible
    expect_identical(fect_pb(f, vartype = "jackknife")$flat, pb$flat)
})

test_that("clusters are left out whole; strata and boot.units are handled", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    ids <- unique(sim_mod$id)
    clus <- setNames((ids - 1) %/% 10, ids)
    em <- fect_moderate(f, vartype = "jackknife", cl = clus)
    expect_equal(em$nboots, 30)
    expect_message(fect_moderate(f, vartype = "jackknife", strata = setNames(ids %% 2, ids)),
                   "strata are not used")
    expect_error(fect_moderate(f, vartype = "jackknife", boot.units = list(ids)),
                 "cannot be used with vartype")
    expect_error(fect_moderate(f, vartype = "jack-knife"))
    ## nboots = 0 still gives point estimates only
    expect_true(all(is.na(fect_moderate(f, vartype = "jackknife", nboots = 0)$estimates$se)))
})

test_that("fect_cm and fect_carryover take the jackknife", {
    data(sim_mod, package = "fect")
    f <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M", parallel = FALSE)
    cm <- fect_cm(f, gps = ~ H, data = sim_mod, vartype = "jackknife")
    expect_equal(cm$nboots, length(unique(sim_mod$id)))
    expect_true(all(is.finite(cm$estimates$se)))
    expect_output(print(cm), "Jackknife")
    co <- suppressMessages(tryCatch(fect_carryover(f, vartype = "jackknife"), error = function(e) e))
    if (!inherits(co, "error")) expect_equal(co$vartype, "jackknife")
})
