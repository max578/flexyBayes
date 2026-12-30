# helper-inla-program.R -- a skip for an INLA that cannot run.
#
# INLA is an R package and a separate program. Where only the package is
# installed, as on r-universe's macOS with the previous R, every INLA fit stops
# with "INLA installation error; no such file". That says nothing about
# flexyBayes, so skip_if_not_installed("INLA") skips there too.

inla_program_missing <- function() {
  if (!requireNamespace("INLA", quietly = TRUE)) {
    return(TRUE)
  }
  tryCatch(
    {
      INLA::inla.getOption("inla.call")
      FALSE
    },
    error = function(e) {
      if (grepl("INLA installation error", conditionMessage(e), fixed = TRUE)) {
        return(TRUE)
      }
      stop(e)
    }
  )
}

skip_if_not_installed <- function(pkg, minimum_version = NULL) {
  testthat::skip_if_not_installed(pkg, minimum_version)
  if (identical(pkg, "INLA") && inla_program_missing()) {
    testthat::skip("INLA is installed without its program")
  }
  invisible(TRUE)
}
