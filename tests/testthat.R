library(testthat)
library(composablerecurrences)

test_results <- test_check("composablerecurrences")

if (any(as.data.frame(test_results)$warning > 0)) {
  stop("tests failed due to warnings", call. = FALSE)
}
