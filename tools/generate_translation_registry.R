# tools/generate_translation_registry.R: regenerate the translation registry.
#
# One R-level table (.fb_translation_registry(), R/translation_registry.R) is
# the source of truth for what each ASReml structure is lowered to, which
# grammar vintage the spelling belongs to, what the lowering promises, and
# what independently grounds it. This script renders it to the Markdown block
# in inst/TRANSLATION.md and to the machine-readable CSV that ships at
# inst/translation/translation_registry.csv.
#
# Both carry the native Stan column, read from the code: every spelling a row
# lists is run on `backend = "stan"` up to compilation by
# tools/native_stan_cells.R, which holds one probe per spelling. A row with no
# probe there stops the script before anything is written.
#
# Run from the package root after editing the R table, the probes, or any
# native Stan module, lowering or refusal:
#
#   Rscript tools/generate_translation_registry.R
#
# tests/testthat/test-translation-registry.R fails when either committed
# artefact differs from a fresh render, so the generator must be re-run
# whenever the table or the native route changes.

if (!file.exists("DESCRIPTION")) {
  stop("Run this script from the package root.", call. = FALSE)
}

for (pkg in c("pkgload", "testthat")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "tools/generate_translation_registry.R needs ",
      pkg,
      " (a devtools dependency) to load the source tree and run the native ",
      "Stan probes.",
      call. = FALSE
    )
  }
}
pkgload::load_all(".", quiet = TRUE, export_all = TRUE)

ns <- asNamespace("flexyBayes")
table <- get(".fb_translation_table", envir = ns)
splice <- get(".fb_translation_splice", envir = ns)

source("tools/native_stan_cells.R")
native <- .fb_native_registry_cells()
for (i in which(nzchar(native$warnings))) {
  message(
    "warning from the native probe ",
    native$key[[i]],
    " / ",
    native$spelling[[i]],
    ": ",
    native$warnings[[i]]
  )
}

target <- "inst/TRANSLATION.md"
before <- readLines(target, warn = FALSE)
splice(target, write = TRUE, native = native)
after <- readLines(target, warn = FALSE)
message(
  if (identical(before, after)) "unchanged: " else "rewritten: ",
  target
)

csv_path <- "inst/translation/translation_registry.csv"
dir.create(dirname(csv_path), showWarnings = FALSE, recursive = TRUE)
reg <- table(native)
before_csv <- if (file.exists(csv_path)) {
  readLines(csv_path, warn = FALSE)
} else {
  character(0)
}
utils::write.csv(reg, csv_path, row.names = FALSE)
after_csv <- readLines(csv_path, warn = FALSE)
message(
  if (identical(before_csv, after_csv)) "unchanged: " else "rewritten: ",
  csv_path
)
