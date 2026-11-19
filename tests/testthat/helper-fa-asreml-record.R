# Read one stored ASReml 4.2 fa() reference fit from inst/validation, from
# the installed package or the source tree.
.fa_asreml_record <- function(name) {
  path <- system.file(
    "validation",
    "asreml-4.2",
    paste0(name, ".rds"),
    package = "flexyBayes"
  )
  if (!nzchar(path)) {
    path <- testthat::test_path(
      "..",
      "..",
      "inst",
      "validation",
      "asreml-4.2",
      paste0(name, ".rds")
    )
  }
  readRDS(path)
}
