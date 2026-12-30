# stan_runner.R, the native Stan route's runner over cmdstanr.
#
# Five internal functions carry a Stan program from text to draws:
# .fb_stan_compile(), .fb_stan_sample(), .fb_stan_optimise(),
# .fb_stan_log_density() and .fb_stan_draws(); .fb_stan_runtime_estimate()
# times a short probe on the compiled program. Before any compile,
# .fb_stan_toolchain() checks that cmdstanr is installed and that it finds a
# CmdStan at or above the floor, and refuses by name when it does not.
#
# The program is written to the session's temporary directory under a name
# taken from the hash of its text. The executable is cached under
# tools::R_user_dir("flexyBayes", "cache"), one folder per CmdStan version,
# so the same program on the same CmdStan compiles once. Option
# flexyBayes.stan_cache_dir moves the cache.

.FB_CMDSTAN_FLOOR <- "2.40.0"


#' Whether cmdstanr is installed
#'
#' @return `TRUE` or `FALSE`.
#' @noRd
#' @keywords internal
.fb_stan_cmdstanr_available <- function() {
  requireNamespace("cmdstanr", quietly = TRUE)
}


#' The CmdStan version cmdstanr is set to use
#'
#' @return A version string, or `NULL` when cmdstanr finds no CmdStan.
#' @noRd
#' @keywords internal
.fb_stan_cmdstan_version <- function() {
  cmdstanr::cmdstan_version(error_on_NA = FALSE)
}


#' Check the toolchain the native Stan route needs
#'
#' @param stan_floor The lowest CmdStan version the program's modules accept.
#' @return The CmdStan version string, invisibly. Refuses by name when
#'   cmdstanr is missing, when it finds no CmdStan, or when the CmdStan it
#'   finds is below `stan_floor`.
#' @noRd
#' @keywords internal
.fb_stan_toolchain <- function(stan_floor = .FB_CMDSTAN_FLOOR) {
  if (!.fb_stan_cmdstanr_available()) {
    stop(.fb_refusal_condition(
      reason_code = "native_stan_requires_cmdstanr",
      message = paste0(
        "The native Stan route needs cmdstanr, which is not ",
        "installed.\n",
        "  Install it from https://stan-dev.r-universe.dev, then CmdStan ",
        "with cmdstanr::install_cmdstan()."
      )
    ))
  }
  version <- .fb_stan_cmdstan_version()
  if (is.null(version)) {
    stop(.fb_refusal_condition(
      reason_code = "native_stan_cmdstan_not_found",
      message = paste0(
        "The native Stan route needs CmdStan (>= ",
        stan_floor,
        "), and cmdstanr finds none.\n",
        "  Install it with cmdstanr::install_cmdstan(), or point cmdstanr ",
        "at an installation with cmdstanr::set_cmdstan_path()."
      )
    ))
  }
  # A release candidate ("2.40.0-rc1") compares as its release.
  if (package_version(sub("-.*$", "", version)) < package_version(stan_floor)) {
    stop(.fb_refusal_condition(
      reason_code = "native_stan_cmdstan_below_floor",
      message = paste0(
        "The native Stan route needs CmdStan (>= ",
        stan_floor,
        "), and cmdstanr is set to CmdStan ",
        version,
        ".\n",
        "  Install a newer one with cmdstanr::install_cmdstan(), or point ",
        "cmdstanr at one with cmdstanr::set_cmdstan_path()."
      )
    ))
  }
  invisible(version)
}


#' The cache folder for one CmdStan version
#'
#' Creating the folder for a new version removes the folders of every other
#' version, so the cache holds executables that can still run.
#'
#' @param version A CmdStan version string.
#' @return The folder's path.
#' @noRd
#' @keywords internal
.fb_stan_cache_dir <- function(version) {
  root <- file.path(
    getOption(
      "flexyBayes.stan_cache_dir",
      tools::R_user_dir("flexyBayes", "cache")
    ),
    "stan"
  )
  dir <- file.path(root, paste0("cmdstan-", version))
  if (!dir.exists(dir)) {
    stale <- setdiff(list.dirs(root, recursive = FALSE), dir)
    unlink(stale, recursive = TRUE)
    # Another session may create the folder between the test and here.
    if (
      !dir.create(dir, showWarnings = FALSE, recursive = TRUE) &&
        !dir.exists(dir)
    ) {
      stop("Cannot create the Stan cache folder ", dir, ".", call. = FALSE)
    }
  }
  dir
}


#' Compile a Stan program, or reuse its cached executable
#'
#' @param code The program, as a character vector of lines.
#' @param stan_floor The lowest CmdStan version the program's modules accept.
#' @param model_methods `TRUE` to compile the program in this session, so
#'   that the model carries the C++ source that [.fb_stan_log_density()]
#'   builds its model methods from. cmdstanr keeps that source only for an
#'   executable it compiled in this session, so this build skips the cache
#'   and compiles into the session's temporary directory. The methods
#'   themselves are built in a separate R process when the log density is
#'   evaluated.
#' @return A `CmdStanModel`.
#' @noRd
#' @keywords internal
.fb_stan_compile <- function(
  code,
  stan_floor = .FB_CMDSTAN_FLOOR,
  model_methods = FALSE
) {
  version <- .fb_stan_toolchain(stan_floor)

  # Name the program by its text ------------------------------------------
  stan_dir <- file.path(tempdir(), "flexyBayes_stan")
  if (!dir.exists(stan_dir)) {
    dir.create(stan_dir, recursive = TRUE)
  }
  draft <- tempfile("draft_", tmpdir = stan_dir, fileext = ".stan")
  writeLines(code, draft)
  name <- paste0("fb_", unname(tools::md5sum(draft)))
  stan_file <- file.path(stan_dir, paste0(name, ".stan"))
  if (!file.rename(draft, stan_file)) {
    stop("Cannot write the Stan program to ", stan_file, ".", call. = FALSE)
  }

  if (model_methods) {
    build_dir <- tempfile("build_", tmpdir = stan_dir)
    dir.create(build_dir)
    return(cmdstanr::cmdstan_model(
      stan_file,
      dir = build_dir,
      quiet = TRUE
    ))
  }

  # Reuse the cached executable, or build it into the cache ----------------
  cache <- .fb_stan_cache_dir(version)
  exe <- file.path(
    cache,
    paste0(name, if (.Platform$OS.type == "windows") ".exe" else "")
  )
  if (!file.exists(exe)) {
    # Build in a private folder inside the cache, then move the executable in:
    # two sessions that build the same program at once each write their own
    # file, the first to finish fills the cache, and the cache never holds a
    # half-written one. cmdstanr 1.0.0 and later also writes a hidden record
    # of the build, which moves with the executable.
    build_dir <- tempfile("build_", tmpdir = cache)
    dir.create(build_dir)
    on.exit(unlink(build_dir, recursive = TRUE), add = TRUE)
    built <- cmdstanr::cmdstan_model(stan_file, dir = build_dir, quiet = TRUE)
    if (!file.exists(exe)) {
      records <- setdiff(
        list.files(build_dir, all.files = TRUE, no.. = TRUE),
        basename(built$exe_file())
      )
      file.rename(file.path(build_dir, records), file.path(cache, records))
      if (!file.rename(built$exe_file(), exe) && !file.exists(exe)) {
        stop("Cannot move the Stan executable into ", cache, ".", call. = FALSE)
      }
    }
  }
  # Before 1.0.0, cmdstanr takes the program and its executable together. From
  # 1.0.0 it finds the executable in `dir`, and builds it again if the record
  # beside it is missing or out of date.
  if ("compile" %in% names(formals(cmdstanr::cmdstan_model))) {
    return(cmdstanr::cmdstan_model(stan_file, exe_file = exe, compile = FALSE))
  }
  cmdstanr::cmdstan_model(stan_file, dir = cache, quiet = TRUE)
}


#' Chains to run at once
#'
#' R CMD check sets `_R_CHECK_LIMIT_CORES_`, and then at most two run.
#'
#' @param chains The number of chains.
#' @return An integer.
#' @noRd
#' @keywords internal
.fb_stan_parallel_chains <- function(chains) {
  limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (nzchar(limit) && !identical(toupper(limit), "FALSE")) {
    return(as.integer(min(chains, 2L)))
  }
  as.integer(chains)
}


#' A new folder for one run's output files
#'
#' cmdstanr takes the random part of its output file names from R's stream,
#' which the runner restores after each call, so two runs in one minute
#' would otherwise write files of the same name.
#'
#' @return The folder's path.
#' @noRd
#' @keywords internal
.fb_stan_output_dir <- function() {
  dir <- tempfile("run_", tmpdir = file.path(tempdir(), "flexyBayes_stan"))
  if (!dir.create(dir, recursive = TRUE)) {
    stop("Cannot create the Stan output folder ", dir, ".", call. = FALSE)
  }
  dir
}


#' Run a cmdstanr call without moving the user's random-number stream
#'
#' cmdstanr's `$sample()` and `$optimize()` draw from R's stream even when
#' given a seed.
#'
#' @param expr The call.
#' @return The call's value.
#' @noRd
#' @keywords internal
.fb_stan_keep_user_seed <- function(expr) {
  seed <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit(.fb_isolation_set_seed(seed), add = TRUE)
  expr
}


#' How often CmdStan prints a chain's progress
#'
#' @param progress `TRUE` to print progress.
#' @param iterations Warmup plus sampling iterations, per chain.
#' @return `0L` (errors only) without progress, else the number of
#'   iterations between lines: a tenth of the run, at least 1.
#' @noRd
#' @keywords internal
.fb_stan_refresh <- function(progress, iterations) {
  if (!isTRUE(progress)) {
    return(0L)
  }
  max(1L, as.integer(iterations) %/% 10L)
}


#' Sample from a compiled program
#'
#' @param model A `CmdStanModel` from [.fb_stan_compile()].
#' @param data A named list of the program's data.
#' @param seed The sampler's seed, a whole number.
#' @param chains,iter_warmup,iter_sampling Passed to cmdstanr.
#' @param progress `TRUE` to print each chain's progress, one line per tenth
#'   of its iterations; `FALSE` prints only errors.
#' @param ... Further arguments of cmdstanr's `$sample()`.
#' @return A `CmdStanMCMC`.
#' @noRd
#' @keywords internal
.fb_stan_sample <- function(
  model,
  data,
  seed,
  chains = 4L,
  iter_warmup = 1000L,
  iter_sampling = 1000L,
  progress = FALSE,
  ...
) {
  .fb_stan_keep_user_seed(model$sample(
    data = data,
    seed = seed,
    output_dir = .fb_stan_output_dir(),
    chains = chains,
    parallel_chains = .fb_stan_parallel_chains(chains),
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    refresh = .fb_stan_refresh(progress, iter_warmup + iter_sampling),
    show_messages = isTRUE(progress),
    ...
  ))
}


#' Estimate a run's sampling time from a short probe
#'
#' Runs one chain of 20 transitions on the compiled program with adaptation
#' off and `max_treedepth = 1`, so each transition costs about one gradient,
#' and divides CmdStan's own sampling time by the leapfrog steps taken. A
#' NUTS transition takes from about 10 to about 100 gradient steps, so the
#' estimate is a range over that span, not a point.
#'
#' @inheritParams .fb_stan_sample
#' @return A list: `seconds_per_gradient`, `low` and `high` in seconds,
#'   `chains`, `iterations` (warmup plus sampling, per chain) and `waves`
#'   (how many rounds the chains run in, given the parallel limit).
#' @noRd
#' @keywords internal
.fb_stan_runtime_estimate <- function(
  model,
  data,
  seed,
  chains = 4L,
  iter_warmup = 1000L,
  iter_sampling = 1000L
) {
  probe <- .fb_stan_sample(
    model,
    data,
    seed,
    chains = 1L,
    iter_warmup = 0L,
    iter_sampling = 20L,
    adapt_engaged = FALSE,
    max_treedepth = 1L,
    diagnostics = NULL
  )
  # nolint start: commas_linter. Air writes the empty indices as [,,
  steps <- sum(probe$sampler_diagnostics()[,, "n_leapfrog__"])
  # nolint end
  seconds <- sum(probe$time()$chains$sampling)
  per_gradient <- seconds / max(steps, 1)

  iterations <- as.integer(iter_warmup) + as.integer(iter_sampling)
  waves <- ceiling(chains / .fb_stan_parallel_chains(chains))
  list(
    seconds_per_gradient = per_gradient,
    low = per_gradient * iterations * 10 * waves,
    high = per_gradient * iterations * 100 * waves,
    chains = as.integer(chains),
    iterations = iterations,
    waves = waves
  )
}


#' The printed line of a run-time estimate
#'
#' @param estimate A list from [.fb_stan_runtime_estimate()].
#' @return One string.
#' @noRd
#' @keywords internal
.fb_stan_format_estimate <- function(estimate) {
  as_time <- function(s) {
    if (s < 1) {
      return("under 1 s")
    }
    if (s < 120) {
      return(sprintf("%.0f s", s))
    }
    if (s < 7200) {
      return(sprintf("%.0f min", s / 60))
    }
    sprintf("%.1f h", s / 3600)
  }
  sprintf(
    paste0(
      "  estimated sampling time: %s to %s (%d chain%s of %s iterations, ",
      "in %d round%s; 10 to 100 gradient steps per iteration at %.2g ms ",
      "per gradient)\n"
    ),
    as_time(estimate$low),
    as_time(estimate$high),
    estimate$chains,
    if (estimate$chains == 1L) "" else "s",
    format(estimate$iterations, big.mark = ","),
    as.integer(estimate$waves),
    if (estimate$waves == 1) "" else "s",
    1000 * estimate$seconds_per_gradient
  )
}


#' Find the posterior mode of a compiled program
#'
#' @inheritParams .fb_stan_sample
#' @param ... Further arguments of cmdstanr's `$optimize()`.
#' @return A `CmdStanMLE`.
#' @noRd
#' @keywords internal
.fb_stan_optimise <- function(model, data, seed, ...) {
  .fb_stan_keep_user_seed(model$optimize(
    data = data,
    seed = seed,
    output_dir = .fb_stan_output_dir(),
    refresh = 0L,
    show_messages = FALSE,
    ...
  ))
}


#' Evaluate the log density at points on the unconstrained scale
#'
#' The model methods are compiled and evaluated in a separate R process. They
#' link CmdStan's own TBB library, and a session that has already loaded
#' another TBB (RcppParallel's, which brms and rstan load) cannot load them:
#' the dynamic loader resolves the library by name to the copy already loaded,
#' which lacks the symbols CmdStan's build needs. A fresh process has loaded
#' no TBB, so the value does not depend on what the session has loaded.
#'
#' @param fit A fit of a model compiled with `model_methods = TRUE`.
#' @param points A numeric vector, one point, or a matrix with one point per
#'   row.
#' @param jacobian `TRUE` to include the Jacobian of the constraining
#'   transform.
#' @return A numeric vector, one log density per point.
#' @noRd
#' @keywords internal
.fb_stan_log_density <- function(fit, points, jacobian = TRUE) {
  if (!is.matrix(points)) {
    points <- matrix(points, nrow = 1L)
  }
  .fb_isolated_call(
    .fb_stan_log_density_child,
    list(fit = fit, points = points, jacobian = jacobian),
    engine = "none",
    entry_point = ".fb_stan_log_density()"
  )
}


#' The log density at each point, inside the separate process
#'
#' The fit arrives serialised from the session. Model methods the session
#' had already built for it point at code loaded in the session only, so the
#' fit is given a fresh store holding just the C++ source of the program,
#' and the methods are built from that source here.
#'
#' @inheritParams .fb_stan_log_density
#' @param points A matrix with one point per row.
#' @return A numeric vector, one log density per point.
#' @noRd
#' @keywords internal
.fb_stan_log_density_child <- function(fit, points, jacobian) {
  private <- fit$.__enclos_env__$private
  hpp_code <- private$model_methods_env_$hpp_code_
  if (length(hpp_code)) {
    private$model_methods_env_ <- new.env()
    private$model_methods_env_$hpp_code_ <- hpp_code
  }
  fit$init_model_methods()
  vapply(
    seq_len(nrow(points)),
    function(i) fit$log_prob(points[i, ], jacobian = jacobian),
    numeric(1)
  )
}


#' Draws of a fit as a `posterior::draws_array`
#'
#' @param fit A `CmdStanMCMC`.
#' @param variables Variable names, or `NULL` for all.
#' @return A `draws_array`.
#' @noRd
#' @keywords internal
.fb_stan_draws <- function(fit, variables = NULL) {
  fit$draws(variables = variables, format = "draws_array")
}
