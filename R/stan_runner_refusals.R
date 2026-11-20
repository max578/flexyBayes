# Native Stan runner refusals: registry population for R/stan_runner.R.
#
# Three codes are thrown by .fb_stan_toolchain() and triggered in
# tests/testthat/test-stan-runner.R with cmdstanr's absence, CmdStan's
# absence and an older CmdStan simulated. native_stan_not_lowered is thrown
# by the emitter (R/emit_stan.R) and the data builder (R/fit_stan.R), and
# triggered in test-emit-stan.R and test-fit-stan.R.
# native_stan_method_unavailable is thrown by the methods a native fit does
# not have yet (R/methods_stan.R) and triggered in test-fit-stan.R.
# native_stan_known_matrix_invalid is thrown by the vm module (R/stan_vm.R)
# and triggered in test-stan-diag-vm.R.
# native_stan_us_without_inner_factor is thrown by the correlated modules
# (R/stan_correlated.R) and triggered in test-stan-correlated.R.

.populate_refusal_registry_stan_runner <- function() {
  .register_refusal(
    reason_code = "native_stan_requires_cmdstanr",
    description = paste0(
      "The native Stan route compiles and runs its program through ",
      "cmdstanr, which is in Suggests and not installed. The request is ",
      "refused before any program is written."
    ),
    message_template = paste0(
      "%s: the native Stan route needs cmdstanr, which is not ",
      "installed."
    ),
    registered_in_adr = "0.20.0 native Stan runner",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  .register_refusal(
    reason_code = "native_stan_cmdstan_not_found",
    description = paste0(
      "cmdstanr is installed and finds no CmdStan installation, so the ",
      "native Stan route has nothing to compile with."
    ),
    message_template = paste0(
      "%s: the native Stan route needs CmdStan, and cmdstanr finds none."
    ),
    registered_in_adr = "0.20.0 native Stan runner",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  .register_refusal(
    reason_code = "native_stan_cmdstan_below_floor",
    description = paste0(
      "cmdstanr is set to a CmdStan older than the lowest version the ",
      "program's modules accept (2.40 for the package as a whole). The ",
      "refusal names both versions."
    ),
    message_template = paste0(
      "%s: the native Stan route needs CmdStan (>= %s), and cmdstanr is set ",
      "to CmdStan %s."
    ),
    registered_in_adr = "0.20.0 native Stan runner",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  .register_refusal(
    reason_code = "native_stan_not_lowered",
    description = paste0(
      "The model has a family, term, residual, prior, offset or response ",
      "addition term that no native Stan module lowers, or data the route ",
      "does not carry. It is refused by name, ",
      "never fitted as the nearest model a module does lower."
    ),
    message_template = paste0(
      "%s: the native Stan route has no module for %s."
    ),
    registered_in_adr = "0.20.0 native Stan emitter",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  .register_refusal(
    reason_code = "native_stan_method_unavailable",
    description = paste0(
      "A method the native Stan route does not have yet, predict() among ",
      "them, was called on a fit from that route. It is refused by name ",
      "instead of answered from another engine's code."
    ),
    message_template = paste0(
      "%s: %s is not available on a fit from the native Stan route."
    ),
    registered_in_adr = "0.20.0 native Stan route",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  .register_refusal(
    reason_code = "native_stan_known_matrix_invalid",
    description = paste0(
      "The known matrix of a vm(g, K) term cannot be read on the native ",
      "Stan route: it is missing from known_matrices, is given in a form ",
      "other than a dense covariance, does not name every level of g in ",
      "matching row and column names, or is not a symmetric ",
      "positive-definite covariance over those levels."
    ),
    message_template = paste0(
      "vm(%s, %s) on the native Stan route: %s"
    ),
    registered_in_adr = "0.20.0 native Stan route",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  .register_refusal(
    reason_code = "native_stan_us_without_inner_factor",
    description = paste0(
      "A us(), corgh() or chol() term written with no inner factor, such ",
      "as us(env) alone, gives each level one effect, so the variances and ",
      "covariances among the levels rest on a single draw of those effects. ",
      "The native Stan route refuses it by name; us(env):g, the structure ",
      "repeated over the levels of g, is the form it fits."
    ),
    message_template = paste0(
      "%s has no inner factor; write %s:g for the factor g the covariance ",
      "is repeated over."
    ),
    registered_in_adr = "0.20.0 native Stan route",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  invisible(NULL)
}
