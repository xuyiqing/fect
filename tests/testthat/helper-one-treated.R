## For tests with one treated unit that are about something else: silences the
## warning that its interval is too short (test-one-treated.R checks it).
expect_one_treated <- function(expr) {
  n <- 0L
  value <- withCallingHandlers(expr, warning = function(w) {
    if (grepl("^Only one treated (unit|cluster) has estimated effects", conditionMessage(w))) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    }
  })
  testthat::expect_identical(n, 1L)
  value
}
