## normalize = TRUE divides the outcome and the covariates by the standard
## deviation of the outcome. It must not change an estimate, also when the
## outcome is measured in units that make it very large. The coefficients keep
## their own scale: with the outcome multiplied by s, the ATT and the
## coefficients are multiplied by s.

.nl_panel <- function(seed = 1, N = 30, TT = 12) {
  set.seed(seed)
  d <- expand.grid(time = 1:TT, id = 1:N)
  d$D <- as.integer(d$id <= 8 & d$time >= TT - 3)
  a <- rnorm(N)
  d$X1 <- rnorm(nrow(d)) + 0.3 * a[d$id]
  d$X2 <- 10 * rnorm(nrow(d))
  d$Y <- 5 + a[d$id] + rnorm(TT)[d$time] + 2 * rnorm(N)[d$id] * sin(d$time) +
    1.5 * d$X1 - 0.07 * d$X2 + 2 * d$D + rnorm(nrow(d), sd = 0.5)
  d
}

.nl_fit <- function(data, method, normalize, formula = Y ~ D + X1 + X2, r = 1, ...) {
  a <- list(formula, data = data, index = c("id", "time"), method = method, normalize = normalize,
            CV = FALSE, parallel = FALSE, tol = 1e-8, max.iteration = 20000, ...)
  if (method != "fe") a$r <- r
  suppressWarnings(suppressMessages(do.call(fect::fect, a)))
}

.nl_est <- function(fit) c(ATT = fit$att.avg, X1 = fit$beta[1], X2 = fit$beta[2])

.nl_scales <- c(1, 1e5, 1e6, 1e8)

.nl_check <- function(d, method) {
  base <- .nl_est(.nl_fit(d, method, FALSE))
  expect_false(anyNA(base))
  for (s in .nl_scales) {
    q <- d
    q$Y <- q$Y * s
    off <- .nl_fit(q, method, FALSE)
    on <- .nl_fit(q, method, TRUE)
    expect_equal(.nl_est(off) / s, base, tolerance = 1e-6)
    expect_equal(.nl_est(on) / s, base, tolerance = 1e-6)
    expect_equal(on$eff / s, off$eff / s, tolerance = 1e-6)
  }
  base
}

for (.nl_m in c("fe", "ife", "cfe", "gsynth")) local({
  m <- .nl_m
  test_that(paste0("normalize = TRUE gives the same estimates for very large outcomes: ", m), {
    skip_on_cran()
    d <- .nl_panel()
    base <- .nl_check(d, m)
    if (m == "fe") {
      ols <- lm(Y ~ X1 + X2 + factor(id) + factor(time), d[d$D == 0, ])
      att <- mean(d$Y[d$D == 1] - predict(ols, d[d$D == 1, ]))
      expect_equal(unname(base), c(att, unname(coef(ols)[c("X1", "X2")])), tolerance = 1e-6)
    }
  })
})

test_that("normalize = TRUE gives the same estimates for very large outcomes: missing outcomes", {
  skip_on_cran()
  d <- .nl_panel(2)[-c(5, 77, 130, 200, 301), ]
  for (m in c("fe", "gsynth")) .nl_check(d, m)
})

test_that("interFE(): normalize = TRUE gives the same estimates for very large outcomes", {
  skip_on_cran()
  d <- .nl_panel()
  d <- d[d$id > 8, ]
  ols <- unname(coef(lm(Y ~ X1 + X2 + factor(id) + factor(time), d))[c("X1", "X2")])
  one <- function(s, r, normalize) {
    q <- d
    q$Y <- q$Y * s
    f <- suppressWarnings(suppressMessages(
      fect::interFE(Y ~ X1 + X2, data = q, index = c("id", "time"), r = r, force = "two-way",
                    normalize = normalize, tol = 1e-8, max_iteration = 20000)))
    as.numeric(f$beta) / s
  }
  factor1 <- one(1, 1, FALSE)
  for (s in .nl_scales) for (normalize in c(FALSE, TRUE)) {
    expect_equal(one(s, 0, normalize), ols, tolerance = 1e-6)
    expect_equal(one(s, 1, normalize), factor1, tolerance = 1e-6)
  }
})

test_that("gsynth: a covariate constant within units is treated alike at any size", {
  skip_on_cran()
  for (TT in c(12, 13)) {
    d <- .nl_panel(3, TT = TT)
    u <- rnorm(30)[d$id]
    for (force in c("unit", "two-way")) for (normalize in c(FALSE, TRUE)) {
      without <- .nl_fit(d, "gsynth", normalize, Y ~ D + X1, force = force)
      for (size in c(1, 1e9)) {
        d$U <- u * size
        fit <- .nl_fit(d, "gsynth", normalize, Y ~ D + X1 + U, force = force)
        expect_equal(c(fit$att.avg, fit$beta[1]), c(without$att.avg, without$beta[1]), tolerance = 1e-7)
        expect_true(is.na(fit$beta[2]))
      }
    }
  }
})

test_that("large unit levels of a covariate do not change the estimates", {
  skip_on_cran()
  ## unit effects absorb the levels
  d <- .nl_panel(4)
  q <- d
  q$X1 <- q$X1 + 1e5 * rnorm(30)[d$id]
  for (m in c("fe", "ife", "cfe", "gsynth")) for (normalize in c(FALSE, TRUE)) {
    expect_equal(.nl_est(.nl_fit(q, m, normalize)), .nl_est(.nl_fit(d, m, normalize)), tolerance = 1e-5)
  }
})
