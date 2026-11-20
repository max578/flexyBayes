# The auto route for models only the native Stan route fits.
#
# A model written with idv(), corgh(), chol(), ar1v(), ar1h(), cor(),
# corh() or str() has no INLA or brms lowering. On backend = "auto" it goes
# to native Stan, by the auto_native_only_to_stan row of the routing policy
# table, and fb_plan() reports the same route. A missing cmdstanr or CmdStan
# is refused by name, and a row whose module has not landed is refused as
# not lowered: neither falls back to an engine that fits another model. A
# row whose module has landed, corh(env):gen, is planned to fit.
# Models INLA or brms fit keep their auto route.

.ar_data <- function() {
  set.seed(41L)
  d <- expand.grid(
    rep = factor(seq_len(2L)),
    gen = factor(seq_len(6L)),
    env = factor(paste0("E", seq_len(4L)))
  )
  d$trait <- factor(rep(seq_len(2L), length.out = nrow(d)))
  d$y <- stats::rnorm(nrow(d), 10, 2)
  d
}

.ar_grid <- function() {
  set.seed(42L)
  g <- expand.grid(row = factor(seq_len(6L)), col = factor(seq_len(5L)))
  g$y <- stats::rnorm(nrow(g))
  g
}

# Every native-only row, as the arguments of a call. cor(env):gen and other
# unmatched interactions are the generic composition, tested on its own.
.ar_cases <- function() {
  d <- .ar_data()
  g <- .ar_grid()
  list(
    idv = list(fixed = y ~ 1, random = ~ idv(rep), data = d),
    corgh = list(fixed = y ~ env, random = ~ corgh(env):gen, data = d),
    chol_full = list(fixed = y ~ env, random = ~ chol(env):gen, data = d),
    chol_k = list(fixed = y ~ env, random = ~ chol(env, 2):gen, data = d),
    ar1v_random = list(fixed = y ~ 1, random = ~ ar1v(row), data = g),
    ar1h_random = list(fixed = y ~ 1, random = ~ ar1h(row), data = g),
    ar1v_residual = list(
      fixed = y ~ 1,
      residual = ~ ar1v(col):ar1(row),
      data = g
    ),
    ar1h_residual = list(
      fixed = y ~ 1,
      residual = ~ ar1h(col):ar1(row),
      data = g
    ),
    cor = list(fixed = y ~ 1, random = ~ cor(env), data = d),
    corh = list(fixed = y ~ 1, random = ~ corh(env), data = d),
    corh_gxe = list(fixed = y ~ env, random = ~ corh(env):gen, data = d),
    str = list(fixed = y ~ 1, random = ~ str(~gen, ~ us(2):id(gen)), data = d)
  )
}

# The rows a native module lowers and names, so their auto fit and plan
# go ahead: corh(env):gen and the ar1v() and ar1h() residual fields.
.ar_lowered <- c("corh_gxe", "ar1v_residual", "ar1h_residual")

# The condition an auto call raises, or the fit.
.ar_auto <- function(case, return_code = FALSE) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE
  )
  tryCatch(
    suppressMessages(do.call(
      flexybayes,
      c(
        case,
        list(backend = "auto", return_code = return_code, verbose = FALSE)
      )
    )),
    error = function(e) e
  )
}

.ar_plan <- function(case) {
  args <- list(formula = case$fixed, data = case$data)
  args$random <- case$random
  args$residual <- case$residual
  suppressMessages(do.call(fb_plan, args))
}

# A toolchain that the route accepts, without compiling anything.
.ar_toolchain_present <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(
    .fb_stan_cmdstanr_available = function() TRUE,
    .fb_stan_cmdstan_version = function() "2.40.0",
    .env = env
  )
}

test_that("every native-only row is recognised, and the plain rows are not", {
  cases <- .ar_cases()
  for (nm in names(cases)) {
    fb <- suppressWarnings(do.call(
      fb_from_asreml,
      c(cases[[nm]], list(family = "gaussian"))
    ))
    expect_true(.fb_model_native_only(fb), label = nm)
  }
  d <- .ar_data()
  plain <- list(
    ~gen,
    ~ id(gen),
    ~ diag(env):gen,
    ~ us(env):gen,
    ~ at(env):gen
  )
  for (rf in plain) {
    fb <- fb_from_asreml(y ~ env, random = rf, data = d)
    expect_false(.fb_model_native_only(fb), label = deparse(rf))
  }
  g <- .ar_grid()
  fb <- fb_from_asreml(y ~ 1, residual = ~ ar1(col):ar1(row), data = g)
  expect_false(.fb_model_native_only(fb))
})

test_that("the routing policy sends a native-only model to stan on auto only", {
  fb <- fb_from_asreml(y ~ env, random = ~ corgh(env):gen, data = .ar_data())
  for (gate in c("accept", "refuse_structural", "refuse_memory")) {
    for (inla in c(TRUE, FALSE)) {
      r <- .resolve_routing("auto", gate, "clear", inla, fb = fb)
      expect_identical(r$chosen_backend, "stan")
      expect_identical(r$reason_code, "auto_native_only_to_stan")
      expect_identical(
        vapply(r$rejected_routes, `[[`, character(1L), "reason"),
        "structure_native_stan_only"
      )
    }
  }
  # An explicit request is not rerouted.
  r <- .resolve_routing("inla", "refuse", NA_character_, TRUE, fb = fb)
  expect_identical(r$reason_code, "explicit_inla_gate_refused")
  r <- .resolve_routing("brms", NA_character_, NA_character_, TRUE, fb = fb)
  expect_identical(r$chosen_backend, "brms")
})

test_that("auto sends every native-only row to native Stan", {
  # The program is written by the native emitter, which writes the rows a
  # module lowers and refuses the rest as not lowered; INLA and brms would
  # refuse with structure_native_stan_only or their own named codes.
  lowered <- .ar_lowered
  cases <- .ar_cases()
  for (nm in names(cases)) {
    out <- .ar_auto(cases[[nm]], return_code = TRUE)
    if (nm %in% lowered) {
      expect_type(out, "character")
      expect_match(out, "parameters {", fixed = TRUE, label = nm)
    } else {
      expect_s3_class(out, "flexybayes_refusal")
      expect_identical(out$reason_code, "native_stan_not_lowered", label = nm)
    }
  }
})

test_that("with the toolchain present, an auto fit reaches the native lowering", {
  .ar_toolchain_present()
  cases <- .ar_cases()
  # The lowered rows have modules that name their draws, so their fits are
  # not refused; the next test shows their plans will fit.
  for (nm in setdiff(names(cases), .ar_lowered)) {
    err <- .ar_auto(cases[[nm]])
    expect_s3_class(err, "flexybayes_refusal")
    expect_identical(err$reason_code, "native_stan_not_lowered", label = nm)
    expect_false(
      grepl("backend = \"inla\"", conditionMessage(err), fixed = TRUE),
      label = nm
    )
  }
})

test_that("auto refuses a native-only row by name when cmdstanr is missing", {
  testthat::local_mocked_bindings(.fb_stan_cmdstanr_available = function() {
    FALSE
  })
  cases <- .ar_cases()
  for (nm in names(cases)) {
    err <- .ar_auto(cases[[nm]])
    expect_s3_class(
      err,
      "flexybayes_refusal_native_stan_requires_cmdstanr"
    )
    expect_match(conditionMessage(err), "cmdstanr", fixed = TRUE)
    plan <- .ar_plan(cases[[nm]])
    expect_identical(plan$backend_chosen, "stan", label = nm)
    expect_false(plan$will_fit)
    expect_identical(
      plan$will_fit_reason,
      "native Stan refuses: native_stan_requires_cmdstanr",
      label = nm
    )
  }
})

test_that("auto refuses a native-only row by name when CmdStan is missing", {
  testthat::local_mocked_bindings(
    .fb_stan_cmdstanr_available = function() TRUE,
    .fb_stan_cmdstan_version = function() NULL
  )
  cases <- .ar_cases()
  for (nm in names(cases)) {
    err <- .ar_auto(cases[[nm]])
    expect_s3_class(
      err,
      "flexybayes_refusal_native_stan_cmdstan_not_found"
    )
    expect_match(conditionMessage(err), "CmdStan", fixed = TRUE)
    plan <- .ar_plan(cases[[nm]])
    expect_identical(
      plan$will_fit_reason,
      "native Stan refuses: native_stan_cmdstan_not_found",
      label = nm
    )
  }
})

test_that("fb_plan() reports the native route the fit takes", {
  .ar_toolchain_present()
  cases <- .ar_cases()
  for (nm in names(cases)) {
    plan <- .ar_plan(cases[[nm]])
    expect_identical(plan$backend_chosen, "stan", label = nm)
    expect_identical(plan$path, "auto_native_only_to_stan", label = nm)
    expect_identical(plan$engine_label, "native Stan HMC")
    if (nm %in% .ar_lowered) {
      # Lowered and named on the native route, so the plan fits it.
      expect_true(plan$will_fit)
      expect_identical(plan$will_fit_reason, NA_character_)
      next
    }
    expect_false(plan$will_fit)
    err <- .ar_auto(cases[[nm]])
    expect_identical(
      plan$will_fit_reason,
      paste0("native Stan refuses: ", err$reason_code),
      label = nm
    )
  }
})

test_that("a generic Kronecker composition goes to native Stan on auto", {
  # us(trait):vm(gen, K), the multi-trait idiom, is composed on the native
  # route (R/stan_kronecker.R), so a missing toolchain is what refuses it.
  d <- .ar_data()
  k <- diag(6)
  dimnames(k) <- list(as.character(seq_len(6L)), as.character(seq_len(6L)))
  case <- list(
    fixed = y ~ env,
    random = ~ us(trait):vm(gen, K),
    data = d,
    known_matrices = list(K = k)
  )
  testthat::local_mocked_bindings(.fb_stan_cmdstanr_available = function() {
    FALSE
  })
  err <- .ar_auto(case)
  expect_s3_class(err, "flexybayes_refusal_native_stan_requires_cmdstanr")
  fb <- fb_from_asreml(y ~ env, random = ~ us(trait):vm(gen, K), data = d)
  expect_true(.fb_model_native_only(fb))
  plan <- suppressMessages(fb_plan(
    y ~ env,
    random = ~ us(trait):vm(gen, K),
    data = d,
    known_matrices = list(K = k)
  ))
  expect_identical(plan$backend_chosen, "stan")
  expect_identical(
    plan$will_fit_reason,
    "native Stan refuses: native_stan_requires_cmdstanr"
  )
})

test_that("a composition the composer does not read keeps its named refusal on auto", {
  # The composition goes to native Stan, whose dispatch guard refuses it by
  # name; a missing toolchain does not hide that no engine fits it.
  d <- .ar_data()
  k <- diag(6)
  dimnames(k) <- list(as.character(seq_len(6L)), as.character(seq_len(6L)))
  case <- list(
    fixed = y ~ env,
    random = ~ vm(gen, K):ar1(rep),
    data = d,
    known_matrices = list(K = k)
  )
  testthat::local_mocked_bindings(.fb_stan_cmdstanr_available = function() {
    FALSE
  })
  err <- .ar_auto(case)
  expect_s3_class(err, "flexybayes_refusal_interaction_not_representable")
  fb <- fb_from_asreml(y ~ env, random = ~ vm(gen, K):ar1(rep), data = d)
  expect_true(.fb_model_native_only(fb))
  plan <- suppressMessages(fb_plan(
    y ~ env,
    random = ~ vm(gen, K):ar1(rep),
    data = d,
    known_matrices = list(K = k)
  ))
  expect_identical(plan$backend_chosen, "stan")
  expect_identical(
    plan$will_fit_reason,
    "native Stan refuses: interaction_not_representable"
  )
})

test_that("rows INLA or brms fit keep their auto route", {
  skip_if_not_installed("INLA")
  d <- .ar_data()
  g <- .ar_grid()
  inla_rows <- list(
    list(formula = y ~ env, random = ~gen, data = d),
    list(formula = y ~ env, random = ~ id(gen), data = d),
    list(formula = y ~ env, random = ~ diag(env):gen, data = d),
    list(formula = y ~ 1, random = ~ ar1(row), data = g),
    list(formula = y ~ 1, residual = ~ ar1(col):ar1(row), data = g)
  )
  for (args in inla_rows) {
    plan <- suppressMessages(do.call(fb_plan, args))
    expect_identical(plan$backend_chosen, "inla")
    expect_false(identical(plan$path, "auto_native_only_to_stan"))
  }
  skip_if_not_installed("brms")
  plan <- suppressMessages(fb_plan(y ~ env, random = ~ us(env):gen, data = d))
  expect_identical(plan$backend_chosen, "brms")
})

test_that("an INLA row on auto is still fitted on INLA", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  fit <- suppressMessages(flexybayes(
    y ~ env,
    random = ~gen,
    data = .ar_data(),
    backend = "auto",
    verbose = FALSE
  ))
  bd <- fit$extras$backend_decision
  expect_identical(bd$backend, "inla")
  expect_identical(bd$path, "auto_accept")
})

test_that("an auto fit on the native route records the route and its reason", {
  # idv() has no native module until its wave lands. Lowering it as id(),
  # which is its covariance (DESIGN 2.3, class A), stands in for that wave so
  # the whole auto path runs to a fit.
  skip_if_no_native_stan()
  skip_on_cran()
  testthat::local_mocked_bindings(
    .fb_stan_term_parameterisation = function(term) ""
  )
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  d <- .ar_data()
  fit <- suppressMessages(flexybayes(
    y ~ 1,
    random = ~ idv(gen),
    data = d,
    backend = "auto",
    n_samples = 200,
    warmup = 200,
    chains = 1,
    seed = 3L,
    verbose = FALSE,
    mcmc_verbose = FALSE
  ))
  bd <- backend_decision(fit)
  expect_identical(bd$backend, "stan")
  expect_identical(bd$path, "auto_native_only_to_stan")
  expect_identical(
    bd$reason,
    paste0(
      "auto routed to the native Stan route: `idv(gen)` is a structure ",
      "only native Stan fits, and INLA and brms refuse it by name ",
      "(lgm_gate() not consulted on this path)."
    )
  )
  expect_identical(
    vapply(bd$rejected_routes, `[[`, character(1L), "reason"),
    "structure_native_stan_only"
  )
  plan <- suppressMessages(fb_plan(y ~ 1, random = ~ idv(gen), data = d))
  expect_identical(plan$backend_chosen, bd$backend)
  expect_identical(plan$path, bd$path)
  expect_true(plan$will_fit)
})
