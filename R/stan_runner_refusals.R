# Native Stan runner refusals: registry population for R/stan_runner.R.
#
# Three codes are thrown by .fb_stan_toolchain() and triggered in
# tests/testthat/test-stan-runner.R with cmdstanr's absence, CmdStan's
# absence and an older CmdStan simulated. native_stan_not_lowered is thrown
# by the emitter (R/emit_stan.R) and triggered in test-emit-stan.R.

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
      "addition term that no native Stan module lowers. It is refused by ",
      "name, never fitted as the nearest model a module does lower."
    ),
    message_template = paste0(
      "%s: the native Stan route has no module for %s."
    ),
    registered_in_adr = "0.20.0 native Stan emitter",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  invisible(NULL)
}
