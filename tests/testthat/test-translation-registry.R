# =============================================================================
# The translation registry and its generated surfaces.
#
# Each ASReml spelling lowers in one of three ways: an exact structural
# translation, a covariance-family equivalent with different identification
# and priors, or an analogue built from a different basis. The registry,
# .fb_translation_registry(), says which. inst/TRANSLATION.md and
# inst/translation/translation_registry.csv are generated from it by
# tools/generate_translation_registry.R. These tests pin the vocabulary, pin
# the generated files to the table, and check that every `anchor` names a
# test file that exists.
#
# The generated files also carry the native Stan column, which no one types:
# tools/native_stan_cells.R runs every spelling a row lists on
# `backend = "stan"` up to compilation. The tests below recompute it, check
# that every module of the native manifest is reached by a row, and check
# that the rows only native Stan fits are planned there by fb_plan().
# =============================================================================

.tr_root <- function() {
  root <- normalizePath(
    file.path(testthat::test_path(), "..", ".."),
    mustWork = FALSE
  )
  if (file.exists(file.path(root, "DESCRIPTION"))) root else NA_character_
}

# The native Stan probes, sourced from the source tree once per file.
.tr_tools <- local({
  tools <- NULL
  function() {
    if (is.null(tools)) {
      root <- .tr_root()
      path <- file.path(root, "tools", "native_stan_cells.R")
      if (is.na(root) || !file.exists(path)) {
        testthat::skip("tools/native_stan_cells.R is not in the installed tree")
      }
      env <- new.env(parent = globalenv())
      sys.source(path, envir = env)
      tools <<- env
    }
    tools
  }
})

# The native cells of every registry probe, computed once per file.
.tr_native <- local({
  cells <- NULL
  function() {
    if (is.null(cells)) {
      cells <<- .tr_tools()$.fb_native_registry_cells()
    }
    cells
  }
})

# The lines of the committed registry block that differ from a fresh render
# with the native column.
.tr_stale_lines <- function(committed, native) {
  b <- which(committed == .FB_TRANSLATION_MARKER_BEGIN)
  e <- which(committed == .FB_TRANSLATION_MARKER_END)
  if (length(b) != 1L || length(e) != 1L) {
    return("markers missing")
  }
  block <- committed[seq.int(b, e)]
  fresh <- .fb_translation_markdown(markers = TRUE, native = native)
  if (length(block) != length(fresh)) {
    return("block length differs")
  }
  block[block != fresh]
}

# The manifest modules no registry row reaches.
.tr_unreached_modules <- function(native) {
  setdiff(
    names(.fb_stan_modules()),
    .tr_tools()$.fb_native_modules_reached(native)
  )
}

# A probe's call, by its row and spelling.
.tr_probe_call <- function(key, spelling) {
  probes <- .tr_tools()$.fb_native_registry_probes()[[key]]
  hit <- Filter(function(p) identical(p$spelling, spelling), probes)
  hit[[1L]]$call
}


test_that("the registry's class and vintage vocabularies are closed", {
  reg <- .fb_translation_registry()
  expect_true(all(reg$class %in% .FB_TRANSLATION_CLASSES))
  expect_true(all(reg$vintage %in% .FB_TRANSLATION_VINTAGES))
  expect_true(all(nzchar(reg$structure)))
  expect_true(all(nzchar(reg$spelling)))
  expect_true(all(nzchar(reg$oracle)))
})

test_that("every registry row names a test file that exists", {
  root <- .tr_root()
  if (is.na(root)) {
    testthat::skip("source tree not reachable (installed-package test run)")
  }
  reg <- .fb_translation_registry()
  anchors <- unique(reg$anchor)
  missing <- anchors[
    !file.exists(file.path(root, "tests", "testthat", anchors))
  ]
  expect_equal(missing, character(0))
})

test_that("a qualified row states its precondition", {
  # `conditional` means covariance-family equivalent only where a stated
  # precondition holds; `refused` means the request terminates and the row
  # has to say on what grounds. Both are promises carrying a qualification,
  # and a blank condition is that qualification removed.
  #
  # Asserted over both classes, since `conditional` alone may be empty.
  reg <- .fb_translation_registry()
  qualified <- reg[reg$class %in% c("conditional", "refused"), , drop = FALSE]
  expect_gt(nrow(qualified), 0L)
  expect_true(all(nzchar(qualified$condition)))
})

test_that("the ASReml 3 aliases are labelled as aliases, not as current syntax", {
  # ASReml 4 removed residual-side at() in favour of dsum(), and ped() in
  # favour of vm(). Both still work here, but neither may be presented as
  # current ASReml 4 syntax.
  reg <- .fb_translation_registry()
  aliases <- reg[reg$vintage == "ASReml 3 alias", , drop = FALSE]
  expect_true(any(grepl("at(env):units", aliases$spelling, fixed = TRUE)))
  expect_true(any(grepl("ped(g, A)", aliases$spelling, fixed = TRUE)))
  expect_true(all(grepl("ASReml 4", aliases$condition, fixed = TRUE)))
})

test_that("spl() is registered as an analogue, not as a translation", {
  reg <- .fb_translation_registry()
  row <- reg[grepl("spl(x)", reg$spelling, fixed = TRUE), , drop = FALSE]
  expect_equal(nrow(row), 1L)
  expect_equal(row$class[[1]], "analogue")
})

test_that("the rows beyond ASReml render in their own table, apart from the translations", {
  reg <- .fb_translation_registry()
  md <- .fb_translation_markdown(markers = FALSE)
  split <- which(md == "### Beyond ASReml")
  expect_length(split, 1L)
  row_line <- function(s) {
    which(startsWith(md, paste0("| ", .fb_md_escape(.fb_squish(s)), " |")))
  }
  at <- vapply(reg$structure, row_line, integer(1))
  beyond <- reg$vintage == .FB_TRANSLATION_BEYOND
  expect_true(any(beyond))
  expect_true(all(at[beyond] > split), label = "extensions after the split")
  expect_true(all(at[!beyond] < split), label = "translations before it")
})

test_that("inst/TRANSLATION.md matches a fresh render", {
  skip_if_covr()
  root <- .tr_root()
  if (is.na(root)) {
    testthat::skip("source tree not reachable (installed-package test run)")
  }
  path <- file.path(root, "inst", "TRANSLATION.md")
  committed <- readLines(path, warn = FALSE)
  b <- which(committed == .FB_TRANSLATION_MARKER_BEGIN)
  e <- which(committed == .FB_TRANSLATION_MARKER_END)
  expect_length(b, 1L)
  expect_length(e, 1L)
  expect_identical(
    .tr_stale_lines(committed, .tr_native()),
    character(0),
    label = paste(
      "inst/TRANSLATION.md is stale:",
      "re-run tools/generate_translation_registry.R"
    )
  )
})

test_that("the shipped CSV matches the table", {
  skip_if_covr()
  root <- .tr_root()
  if (is.na(root)) {
    testthat::skip("source tree not reachable (installed-package test run)")
  }
  path <- file.path(root, "inst", "translation", "translation_registry.csv")
  expect_true(file.exists(path))
  on_disk <- utils::read.csv(path, stringsAsFactors = FALSE)
  reg <- .fb_translation_registry()
  expect_equal(nrow(on_disk), nrow(reg))
  expect_equal(names(on_disk), c(names(reg), "stan"))
  expect_equal(on_disk$class, reg$class)
  expect_equal(on_disk$structure, reg$structure)
  # The native column, read from the code, is the one the CSV carries.
  expect_equal(on_disk, .fb_translation_table(.tr_native()))
})


# --- the native Stan column ---------------------------------------------------

test_that("a stale native cell in TRANSLATION.md is caught", {
  # One row's native cell is edited in a copy of the committed block, as a
  # hand edit or a lowering merged without a regeneration would leave it.
  skip_if_covr()
  root <- .tr_root()
  if (is.na(root)) {
    testthat::skip("source tree not reachable (installed-package test run)")
  }
  native <- .tr_native()
  committed <- readLines(
    file.path(root, "inst", "TRANSLATION.md"),
    warn = FALSE
  )
  key <- "Fixed factors, covariates, means model"
  tab <- .fb_translation_table(native)
  cell <- tab$stan[[match(key, tab$structure)]]
  row <- grep(paste0("| ", key, " |"), committed, fixed = TRUE)
  expect_length(row, 1L)
  planted <- committed
  planted[[row]] <- sub(
    paste0("| ", .fb_md_escape(cell), " |"),
    "| refuses: planted_reason |",
    planted[[row]],
    fixed = TRUE
  )
  expect_false(identical(planted[[row]], committed[[row]]))
  expect_identical(.tr_stale_lines(planted, native), planted[[row]])
  # A probe whose outcome changed since the block was written is caught the
  # same way.
  changed <- native
  hit <- changed$key == key
  changed$verdict[hit] <- "refuses"
  changed$reason[hit] <- "planted_reason"
  changed$priors[hit] <- ""
  expect_length(.tr_stale_lines(committed, changed), 1L)
})

test_that("every registry row has native probes, each a spelling it lists", {
  reg <- .fb_translation_registry()
  tools <- .tr_tools()
  probes <- tools$.fb_native_registry_probes()
  expect_null(tools$.fb_native_check_drift(
    reg$structure,
    reg$spelling,
    probes,
    "translation registry"
  ))
  # A row with no probe stops the generator before it computes a cell.
  expect_error(
    tools$.fb_native_check_drift(
      c(reg$structure, "A planted row"),
      c(reg$spelling, "`planted(f):g`"),
      probes,
      "translation registry"
    ),
    "rows with no probe: A planted row"
  )
  # So does a probe whose spelling its row does not write.
  moved <- probes
  moved[["Simple iid random intercept"]][[1L]]$spelling <- "~ planted"
  expect_error(
    tools$.fb_native_check_drift(
      reg$structure,
      reg$spelling,
      moved,
      "translation registry"
    ),
    "Simple iid random intercept: ~ planted",
    fixed = TRUE
  )
})

test_that("every module of the native manifest is reached by a registry row", {
  # The probes of the rows reach the family, covariance, helper and prior
  # modules of .fb_stan_modules() (R/emit_stan.R). A module added to the
  # manifest with no row whose spelling it lowers fails here.
  native <- .tr_native()
  expect_identical(.tr_unreached_modules(native), character(0))
  expect_true(all(native$verdict %in% c("fits", "refuses")))
  expect_true(all(nzchar(native$reason[native$verdict == "refuses"])))
  expect_true(all(nzchar(native$priors[native$verdict == "fits"])))
})

test_that("a module added to the manifest without a registry row is caught", {
  native <- .tr_native()
  modules <- .fb_stan_modules()
  planted <- modules$id
  planted$id <- "planted"
  planted$term_types <- "planted_type"
  local_mocked_bindings(
    .fb_stan_modules = function() c(modules, list(planted = planted))
  )
  expect_identical(.tr_unreached_modules(native), "planted")
})

test_that("the rows only native Stan fits agree with fb_plan() on the auto route", {
  # A model only the native route fits goes there on backend = "auto"
  # (routing policy stage5a_v2), and fb_plan() reports whether that route
  # will fit it. The plan's verdict must be the registry's native cell.
  native <- .tr_native()
  rows <- which(native$native_only %in% TRUE)
  expect_gte(length(rows), 10L)
  env <- .tr_tools()$.fb_native_probe_env()
  local_mocked_bindings(
    .fb_stan_cmdstanr_available = function() TRUE,
    .fb_stan_cmdstan_version = function() "2.40.0"
  )
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE
  )
  for (i in rows) {
    call <- .tr_probe_call(native$key[[i]], native$spelling[[i]])
    call[[1L]] <- as.name("fb_plan")
    names(call)[[2L]] <- "formula"
    plan <- suppressMessages(eval(call, env))
    label <- paste0(native$key[[i]], ": ", native$spelling[[i]])
    expect_identical(plan$backend_chosen, "stan", label = label)
    expect_identical(plan$path, "auto_native_only_to_stan", label = label)
    fits <- identical(native$verdict[[i]], "fits")
    expect_identical(plan$will_fit, fits, label = label)
    expect_identical(
      plan$will_fit_reason,
      if (fits) {
        NA_character_
      } else {
        paste0("native Stan refuses: ", native$reason[[i]])
      },
      label = label
    )
  }
})

test_that("the rows anchored here are refused by name on INLA and brms", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("brms")
  reg <- .fb_translation_registry()
  rows <- reg[reg$anchor == "test-translation-registry.R", , drop = FALSE]
  expect_gte(nrow(rows), 10L)
  native <- .tr_native()
  probes <- .tr_tools()$.fb_native_registry_probes()
  env <- .tr_tools()$.fb_native_probe_env()
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE
  )
  for (i in seq_len(nrow(rows))) {
    expect_identical(rows$class[[i]], "refused")
    # Each condition says backend = "auto" sends the row to native Stan.
    expect_true(all(native$native_only[native$key == rows$structure[[i]]]))
    for (probe in probes[[rows$structure[[i]]]]) {
      for (engine in strsplit(rows$engine[[i]], ",[[:space:]]*")[[1L]]) {
        call <- probe$call
        call$backend <- engine
        call$return_code <- TRUE
        call$verbose <- FALSE
        err <- tryCatch(
          suppressMessages(suppressWarnings(eval(call, env))),
          error = function(e) e
        )
        expect_s3_class(err, "flexybayes_refusal")
      }
    }
  }
})
