## CRAN asks that R_forceSymbols(dll, TRUE) is set for fect's compiled code.
## The call is in src/auxiliary.cpp, and R_init_fect() in src/RcppExports.cpp
## runs it. Regenerate that file with Rcpp::compileAttributes() after a merge.

test_that("compiled routines can be called by symbol but not by name", {
  x <- array(1, c(2, 2, 1))
  symbol <- get("_fect_XXinv", envir = asNamespace("fect"))
  expect_s3_class(symbol, "NativeSymbolInfo")
  expect_equal(.Call(symbol, x), matrix(0.25))
  expect_error(.Call("_fect_XXinv", x, PACKAGE = "fect"))
})
