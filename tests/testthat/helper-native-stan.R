# The live native Stan tests run where cmdstanr is set to CmdStan (>= 2.40),
# the package floor, and skip by name elsewhere.

skip_if_no_native_stan <- function() {
  testthat::skip_if_not_installed("cmdstanr")
  version <- cmdstanr::cmdstan_version(error_on_NA = FALSE)
  testthat::skip_if(
    is.null(version) ||
      package_version(sub("-.*$", "", version)) < package_version("2.40.0"),
    "CmdStan (>= 2.40) is not set in cmdstanr; external toolchain unavailable"
  )
}
