## A parallel worker that dies during the bootstrap must not change a seeded
## result, and must not break the refits that follow it. Before the fix the
## retries ignored `seed`, every parallel retry failed ('could not find function
## "quiet_nonpara"'), and the stopped workers stayed registered, so with
## `loo = TRUE` each later refit failed over too, or R crashed.

## Runs fect() with the first worker of the first cluster set to quit at its
## first refit (lose = TRUE). Returns the fit, the warnings and the number of
## clusters made.
fit_losing_worker <- function(lose, ...) {
  made <- 0L
  real <- fect:::.fect_make_future_cluster
  testthat::local_mocked_bindings(
    .fect_make_future_cluster = function(cores) {
      cl <- real(cores)
      made <<- made + 1L
      if (lose && made == 1L) {
        parallel::clusterCall(cl[1], function() {
          utils::assignInNamespace("fect_fe", function(...) quit(save = "no"), "fect")
          NULL
        })
      }
      cl
    },
    .package = "fect"
  )
  warned <- character()
  fit <- withCallingHandlers(
    suppressMessages(fect::fect(
      Y ~ D + X1 + X2, data = small_panel(), index = c("id", "time"),
      method = "fe", force = "two-way", se = TRUE,
      parallel = TRUE, cores = 2, nboots = 10, ...
    )),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warned = warned, made = made)
}

small_panel <- function() {
  e <- new.env()
  utils::data("sim_base", package = "fect", envir = e)
  d <- e$sim_base
  d[d$id %in% unique(d$id)[1:60], ]
}

test_that("a lost worker does not change a seeded bootstrap", {
  skip_on_cran()
  clean <- fit_losing_worker(FALSE, seed = 1234)
  lost <- fit_losing_worker(TRUE, seed = 1234)

  expect_length(clean$warned, 0L)
  expect_true(any(grepl("Future backend failed", lost$warned)))
  ## the parallel retry works: no replicate is left for the later retries
  expect_false(any(grepl("Retrying [0-9]+ failed|Final local retry", lost$warned)))

  expect_identical(lost$fit$att.boot, clean$fit$att.boot)
  expect_identical(lost$fit$est.att, clean$fit$est.att)
  expect_identical(lost$fit$est.avg, clean$fit$est.avg)
})

test_that("with loo = TRUE the refits after a lost worker run normally", {
  skip_on_cran()
  clean <- fit_losing_worker(FALSE, seed = 1234, loo = TRUE, pre.periods = c(-1, 0))
  lost <- fit_losing_worker(TRUE, seed = 1234, loo = TRUE, pre.periods = c(-1, 0))

  ## one failure, one retry cluster, one new cluster for the later refits
  expect_length(grep("Future backend failed", lost$warned), 1L)
  expect_identical(lost$made, 3L)
  expect_identical(lost$fit$est.att, clean$fit$est.att)
  expect_identical(lost$fit$pre.est.att, clean$fit$pre.est.att)
  expect_identical(lost$fit$pre.att.boot, clean$fit$pre.att.boot)
})

test_that("a lost worker without a seed still gives standard errors", {
  skip_on_cran()
  lost <- fit_losing_worker(TRUE)
  expect_true(any(grepl("Future backend failed", lost$warned)))
  expect_true(all(is.finite(lost$fit$est.avg)))
})
