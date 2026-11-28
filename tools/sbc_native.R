# tools/sbc_native.R - simulation-based calibration of the native Stan
# nodes, with a planted prior defect per node (unit 2.5). The harness is
# tests/testthat/helper-sbc.R and the node simulators are
# tests/testthat/helper-sbc-node-*.R; this script states the runs and writes
# their evidence. The pass line is fixed in advance in the protocol file of
# the release review folder (PROTOCOL_2.5_sbc.md).
#
# Usage, from the package root, with cmdstanr set to CmdStan (>= 2.40):
#   Rscript tools/sbc_native.R time <out_dir>
#   Rscript tools/sbc_native.R run <out_dir> <run> <S>
#   Rscript tools/sbc_native.R summarise <out_dir>
# `time` fits one simulated dataset of each configuration and reports the
# seconds; `run` runs (or resumes) one named run of S simulations;
# `summarise` tests every run found under <out_dir> and writes
# summary.tsv and one .png per run.
#
# Not shipped (`^tools$` in .Rbuildignore).

args <- commandArgs(trailingOnly = TRUE)
if (!file.exists("DESCRIPTION")) {
  stop("run from the package root (no DESCRIPTION here)", call. = FALSE)
}
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
for (f in sort(list.files(
  "tests/testthat",
  pattern = "^helper-sbc.*\\.R$",
  full.names = TRUE
))) {
  sys.source(f, envir = globalenv())
}
options(
  flexyBayes.stan_cache_dir = file.path(tempdir(), "sbc_stan_cache")
)

# The runs: the true program and one planted defect per node type, each
# the program's prior scale on that node halved.
sbc_native_runs <- function() {
  runs <- list(
    scalar_true = list(config = "scalar", plant = NULL),
    scalar_planted_fixed = list(
      config = "scalar",
      plant = function(p) sbc_plant_scale(p, "b", 0.5)
    ),
    scalar_planted_gaussian = list(
      config = "scalar",
      plant = function(p) sbc_plant_scale(p, "sigma", 0.5)
    ),
    scalar_planted_id = list(
      config = "scalar",
      plant = function(p) sbc_plant_scale(p, "sd_1", 0.5)
    ),
    half_normal_true = list(config = "half_normal", plant = NULL),
    half_normal_planted_id = list(
      config = "half_normal",
      plant = function(p) sbc_plant_scale(p, "sd_1", 0.5)
    )
  )
  # The block priors (E1 step 6): each configuration's true program and
  # its planted defect, the prior scale on one block hyperparameter times
  # 0.25 (sbc_block_plants()).
  plants <- sbc_block_plants()
  for (name in names(plants)) {
    runs[[paste0(name, "_true")]] <- list(config = name, plant = NULL)
    runs[[paste0(name, "_planted")]] <- list(
      config = name,
      plant = plants[[name]]
    )
  }
  runs
}

mode <- args[[1L]]
out_dir <- args[[2L]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
configs <- c(sbc_native_configs(), sbc_block_configs())

if (identical(mode, "time")) {
  for (name in names(configs)) {
    config <- configs[[name]]
    started <- proc.time()[["elapsed"]]
    model <- .fb_stan_compile(sbc_program(config))
    compile <- proc.time()[["elapsed"]] - started
    rows <- lapply(1:3, function(s) {
      sim <- .fb_with_seed(1000L + s, sbc_simulate(config))
      sbc_one(config, model, sim, seed = 1000L + s)
    })
    cat(sprintf(
      "%s: compile %.1f s; fit seconds %s; divergent %s; min ess_bulk %s\n",
      name,
      compile,
      paste(sprintf("%.2f", vapply(rows, `[[`, 0, "seconds")), collapse = " "),
      paste(vapply(rows, `[[`, 0, "divergent"), collapse = " "),
      paste(round(vapply(rows, `[[`, 0, "min_ess_bulk")), collapse = " ")
    ))
  }
}

if (identical(mode, "run")) {
  run <- sbc_native_runs()[[args[[3L]]]]
  if (is.null(run)) {
    stop("no run named ", args[[3L]], call. = FALSE)
  }
  started <- proc.time()[["elapsed"]]
  ranks <- sbc_run(
    configs[[run$config]],
    S = as.integer(args[[4L]]),
    dir = file.path(out_dir, args[[3L]]),
    plant = run$plant
  )
  cat(sprintf(
    "RUN %s: %d simulations, wall %.0f s\n",
    args[[3L]],
    nrow(ranks),
    proc.time()[["elapsed"]] - started
  ))
}

if (identical(mode, "summarise")) {
  runs <- sbc_native_runs()
  found <- intersect(names(runs), list.dirs(out_dir, full.names = FALSE))
  summary <- do.call(
    rbind,
    lapply(found, function(name) {
      config <- configs[[runs[[name]]$config]]
      ranks <- utils::read.delim(
        file.path(out_dir, name, "ranks.tsv"),
        check.names = FALSE
      )
      sbc_plot(
        ranks,
        config$draws_kept,
        file.path(out_dir, paste0("ranks_", name, ".png")),
        title = name,
        bins = config$bins
      )
      tests <- sbc_uniformity(
        ranks,
        config$draws_kept,
        bins = config$bins,
        alpha = config$alpha
      )
      cbind(
        run = name,
        tests,
        run_flagged = any(tests$flagged),
        fits_divergent = sum(ranks$divergent > 0),
        fits_ess_below_kept = sum(ranks$min_ess_bulk < config$draws_kept),
        median_fit_s = stats::median(ranks$seconds),
        total_fit_s = sum(ranks$seconds)
      )
    })
  )
  utils::write.table(
    summary,
    file.path(out_dir, "summary.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  print(summary[, c(
    "run",
    "quantity",
    "S",
    "chisq",
    "p_value",
    "threshold",
    "flagged",
    "run_flagged"
  )])
}
