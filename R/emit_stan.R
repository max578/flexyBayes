# emit_stan.R, the native Stan emitter: IR to Stan program text.
#
# A program is composed from modules. Each module is one file of Stan
# functions in inst/stan/functions/, one per family or covariance function,
# with a manifest row naming its file and the oldest CmdStan it compiles
# on (`stan_floor`). The emitter writes the data, parameters and model
# blocks around the modules a model uses, and states every prior in the
# program text with a normalised `_lpdf`, so the program's log density is
# the model's.
#
# A family, term or residual that no module lowers is refused by name.

#' The native Stan modules
#'
#' @return A named list of manifest rows, one per module: `id`, `kind`
#'   (`"family"` or `"covariance"`), `version`, `stan_floor` and `file`
#'   (under `inst/stan/functions/`).
#' @noRd
#' @keywords internal
.fb_stan_modules <- function() {
  list(
    gaussian = list(
      id = "gaussian",
      kind = "family",
      version = "1",
      stan_floor = "2.40.0",
      file = "family_gaussian.stan"
    ),
    id = list(
      id = "id",
      kind = "covariance",
      version = "1",
      stan_floor = "2.40.0",
      file = "cov_id.stan"
    )
  )
}

# The IR term types each lowering takes.
.FB_STAN_FIXED_TYPES <- c(
  "continuous",
  "factor",
  "interaction",
  "factor_interaction",
  "factor_numeric_interaction"
)
.FB_STAN_ID_TYPES <- c("simple", "ide", "id")


#' Refuse a part of the model no native module lowers
#'
#' @param what A short description of the part, naming it as written.
#' @return Does not return.
#' @noRd
#' @keywords internal
.fb_stan_not_lowered <- function(what) {
  stop(.fb_refusal_condition(
    reason_code = "native_stan_not_lowered",
    message = paste0(
      "The native Stan route has no module for ",
      what,
      ", so it is refused instead of fitted as another model.\n",
      "  backend = \"inla\" or backend = \"brms\" may fit it."
    )
  ))
}


#' Check that every part of the IR has a native lowering
#'
#' @param ir An `fb_terms` object.
#' @return The ids of the modules the program uses.
#' @noRd
#' @keywords internal
.fb_stan_lowering_plan <- function(ir) {
  if (!identical(ir$family, "gaussian") || !identical(ir$link, "identity")) {
    .fb_stan_not_lowered(paste0(
      "family ",
      ir$family,
      " with link ",
      ir$link
    ))
  }
  if (
    !isTRUE(ir$priors$legacy) ||
      !is.numeric(ir$priors$fixed_sd) ||
      !is.numeric(ir$priors$vc_sd)
  ) {
    .fb_stan_not_lowered("a prior other than prior_fixed_sd and prior_vc_sd")
  }
  if (length(ir$offsets) > 0L) {
    .fb_stan_not_lowered("an offset")
  }
  if (length(ir$addition_terms) > 0L) {
    .fb_stan_not_lowered(paste0(
      "the response addition term(s) ",
      paste(names(ir$addition_terms), collapse = ", ")
    ))
  }
  for (term in ir$fixed_terms) {
    if (!term$type %in% .FB_STAN_FIXED_TYPES) {
      .fb_stan_not_lowered(paste0(
        "the fixed term ",
        term$label %||% term$var %||% term$type,
        " (",
        term$type,
        ")"
      ))
    }
  }
  for (term in ir$random_terms) {
    if (!term$type %in% .FB_STAN_ID_TYPES) {
      .fb_stan_not_lowered(paste0(
        "the random term ",
        term$var %||% term$type,
        " (",
        term$type,
        ")"
      ))
    }
  }
  residual_types <- vapply(ir$residual_terms, `[[`, character(1), "type")
  if (!identical(residual_types, "units")) {
    .fb_stan_not_lowered(paste0(
      "the residual ",
      paste(residual_types, collapse = " + ")
    ))
  }
  c("gaussian", if (length(ir$random_terms) > 0L) "id")
}


#' Write the Stan program for an IR
#'
#' @param ir An `fb_terms` object.
#' @return A character vector of program lines, with attributes `modules`
#'   (the module ids used) and `stan_floor` (the highest floor among them).
#' @noRd
#' @keywords internal
.fb_emit_stan <- function(ir) {
  module_ids <- .fb_stan_lowering_plan(ir)
  modules <- .fb_stan_modules()[module_ids]
  fixed_sd <- .fmt_num(ir$priors$fixed_sd)
  vc_sd <- .fmt_num(ir$priors$vc_sd)
  n_random <- length(ir$random_terms)
  random_index <- seq_len(n_random)

  # Functions block, one module file after another ------------------------
  functions <- unlist(
    lapply(modules, function(m) {
      path <- system.file("stan", "functions", m$file, package = "flexyBayes")
      if (!nzchar(path)) {
        stop(
          "The Stan module file ",
          m$file,
          " is not installed.",
          call. = FALSE
        )
      }
      c(
        paste0("  // module ", m$id, " ", m$version),
        paste0("  ", readLines(path))
      )
    }),
    use.names = FALSE
  )

  # Data, parameters, transformed parameters --------------------------------
  data <- c(
    "  int<lower=1> N;",
    "  vector[N] y;",
    "  int<lower=0> K;",
    "  matrix[N, K] X;",
    unlist(lapply(random_index, function(i) {
      c(
        sprintf("  int<lower=1> J_%d;", i),
        sprintf("  array[N] int<lower=1, upper=J_%d> idx_%d;", i, i)
      )
    }))
  )
  parameters <- c(
    "  vector[K] b;",
    "  real<lower=0> sigma;",
    unlist(lapply(random_index, function(i) {
      c(
        sprintf("  real<lower=0> sd_%d;", i),
        sprintf("  vector[J_%d] z_%d;", i, i)
      )
    }))
  )
  transformed <- unlist(lapply(random_index, function(i) {
    sprintf("  vector[J_%d] u_%d = fb_id_effects(z_%d, sd_%d);", i, i, i, i)
  }))

  # Model: linear predictor, priors, likelihood -----------------------------
  model <- c(
    "  vector[N] eta = X * b;",
    sprintf("  eta += u_%d[idx_%d];", random_index, random_index),
    sprintf("  target += normal_lpdf(b | 0, %s);", fixed_sd),
    sprintf("  target += lognormal_lpdf(sigma | 0, %s);", vc_sd),
    sprintf("  target += lognormal_lpdf(sd_%d | 0, %s);", random_index, vc_sd),
    sprintf("  target += fb_id_lpdf(z_%d);", random_index),
    "  target += fb_gaussian_lpdf(y | eta, sigma);"
  )

  program <- c(
    "// flexyBayes native Stan program, IR schema 1",
    "functions {",
    functions,
    "}",
    "data {",
    data,
    "}",
    "parameters {",
    parameters,
    "}",
    if (n_random > 0L) c("transformed parameters {", transformed, "}"),
    "model {",
    model,
    "}"
  )
  floors <- vapply(modules, `[[`, character(1), "stan_floor")
  structure(
    program,
    modules = unname(module_ids),
    stan_floor = as.character(max(package_version(floors)))
  )
}
