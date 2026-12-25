## With one treated unit no bootstrap draw and no jackknife refit shows that
## unit's own error, so fect() warns that the interval is too short.

one_panel <- function(n.tr = 1, N0 = 24, TT = 14, T0 = 10, seed = 1, reversal = FALSE) {
    set.seed(seed)
    N <- N0 + n.tr
    Y <- outer(rnorm(TT), rnorm(N)) + matrix(rnorm(TT * N), TT) + rep(1, TT) %o% rnorm(N)
    D <- matrix(0, TT, N)
    if (n.tr > 0) D[(T0 + 1):TT, seq_len(n.tr)] <- 1
    if (reversal) D[TT, ] <- 0
    data.frame(id = rep(seq_len(N), each = TT), time = rep(seq_len(TT), N),
               Y = c(Y), D = c(D), X = rnorm(TT * N),
               ## the treated units share cluster 1 when there are up to four of them
               g = rep((seq_len(N) - 1) %/% 4 + 1, each = TT), w = 1)
}

one_fit <- function(d, ..., formula = Y ~ D) {
    w <- character()
    fit <- withCallingHandlers(
        suppressMessages(fect(formula, data = d, index = c("id", "time"), force = "two-way",
                              CV = FALSE, se = TRUE, nboots = 20, seed = 1, ...)),
        warning = function(e) {
            w <<- c(w, conditionMessage(e))
            invokeRestart("muffleWarning")
        }
    )
    list(fit = fit, w = grep("Only one treated", w, value = TRUE))
}

test_that("one treated unit: one warning for the bootstrap and the jackknife", {
    d <- one_panel()
    for (m in c("fe", "ife", "gsynth")) {
        for (v in c("bootstrap", "jackknife")) {
            r <- one_fit(d, method = m, r = if (m == "fe") 0 else 1, vartype = v, parallel = FALSE)
            expect_length(r$w, 1L)
            expect_match(r$w, paste("Only one treated unit has estimated effects. The", v))
            expect_match(r$w, "vartype = \"conformal\"", fixed = TRUE)
        }
    }
    r <- one_fit(d, method = "mc", lambda = 0.05, vartype = "bootstrap", parallel = FALSE)
    expect_length(r$w, 1L)
})

test_that("the warning prints once with parallel = TRUE", {
    skip_on_cran()
    r <- one_fit(one_panel(), method = "ife", r = 1, vartype = "bootstrap",
                 parallel = TRUE, cores = 2)
    expect_length(r$w, 1L)
})

test_that("one treated cluster: a warning for the cluster bootstrap", {
    d <- one_panel(n.tr = 3)
    r <- one_fit(d, method = "fe", vartype = "bootstrap", cl = "g", parallel = FALSE)
    expect_length(r$w, 1L)
    expect_match(r$w, "Only one treated cluster")
    ## the same three units without clusters, or in two clusters
    expect_length(one_fit(d, method = "fe", vartype = "bootstrap", parallel = FALSE)$w, 0L)
    d$g[d$id == 3] <- 2
    expect_length(one_fit(d, method = "fe", vartype = "bootstrap", cl = "g", parallel = FALSE)$w, 0L)
})

test_that("no warning with two treated units or an interval that covers the error", {
    expect_length(one_fit(one_panel(2), method = "ife", r = 1, vartype = "bootstrap", parallel = FALSE)$w, 0L)
    expect_length(one_fit(one_panel(2), method = "ife", r = 1, vartype = "jackknife", parallel = FALSE)$w, 0L)
    d <- one_panel()
    expect_length(one_fit(d, method = "gsynth", r = 1, vartype = "parametric", parallel = FALSE)$w, 0L)
    expect_length(one_fit(d, method = "ife", r = 1, vartype = "conformal", parallel = FALSE)$w, 0L)
    expect_no_warning(suppressMessages(fect(Y ~ D, data = d, index = c("id", "time"),
                                            method = "fe", se = FALSE)))
})

test_that("the interval that the warning names runs for the same data", {
    d <- one_panel()
    small <- one_panel(N0 = 12)
    calls <- list(
        list(d = d, method = "fe"),
        list(d = d, method = "ife", r = 1),
        list(d = d, method = "gsynth", r = 1),
        list(d = d, method = "mc", lambda = 0.05),
        list(d = d, method = "fe", formula = Y ~ D + X),
        list(d = d, method = "ife", r = 1, formula = Y ~ D + X),
        list(d = d, method = "fe", W = "w"),
        list(d = d, method = "ife", r = 1, placeboTest = TRUE, placebo.period = c(-1, 0)),
        list(d = small, method = "ife", r = 1)
    )
    named <- character()
    for (a in calls) {
        w <- do.call(one_fit, c(a, list(vartype = "bootstrap", parallel = FALSE)))$w
        expect_length(w, 1L)
        if (grepl("\"conformal\"", w, fixed = TRUE)) {
            a$vartype <- "conformal"
        } else {
            expect_match(w, "method = \"gsynth\" with vartype = \"parametric\"", fixed = TRUE)
            a$method <- "gsynth"
            a$vartype <- "parametric"
        }
        named <- c(named, a$vartype)
        again <- do.call(one_fit, c(a, list(parallel = FALSE)))
        expect_length(again$w, 0L)
        if (is.null(a$placeboTest)) {
            expect_true(all(is.finite(again$fit$est.avg[, c("CI.lower", "CI.upper")])))
        }
    }
    expect_identical(named, c(rep("conformal", 4), "parametric", "conformal", rep("parametric", 3)))
})

test_that("no alternative is named where fect has none", {
    r <- one_fit(one_panel(reversal = TRUE), method = "fe", vartype = "bootstrap", parallel = FALSE)
    expect_match(r$w, "when the treatment switches off")
    d <- one_panel()
    d$Y <- as.numeric(d$Y > 0)
    r <- one_fit(d, method = "ife", r = 0, binary = TRUE, vartype = "bootstrap", parallel = FALSE)
    expect_match(r$w, "for a probit fit")
})

test_that("the warning changes no number", {
    r <- one_fit(one_panel(), method = "fe", vartype = "bootstrap", parallel = FALSE)
    b <- r$fit$att.avg.boot
    expect_equal(unname(r$fit$est.avg[1, "S.E."]), stats::sd(b), tolerance = 1e-8)
    expect_false(is.na(r$fit$est.avg[1, "p.value"]))
})
