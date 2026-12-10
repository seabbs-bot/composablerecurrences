skip_if_no_cr_lib <- function() {
  testthat::skip_if_not(
    cr_has_lib(),
    message = "libcomposablerecurrences shared library is not available"
  )
  return(invisible(TRUE))
}
