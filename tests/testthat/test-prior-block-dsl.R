# Block priors in the prior DSL (0.21.0, E1 build step 1).
#
# ridge_reml(), group_ridge(), horseshoe() and r2d2m2() put one prior on a
# set of fixed-effect coefficients, b(c(...)). This file covers what the DSL
# judges on its own (the spelling, the defaults, the refusals) and the
# routing: INLA and brms refuse a block prior by name, and backend = "auto"
# sends the model to the native Stan route. The Stan lowering is tested
# with its module.

.bp_data <- function() {
  set.seed(20261122L)
  data.frame(
    y = stats::rnorm(60),
    x1 = stats::rnorm(60),
    x2 = stats::rnorm(60),
    g = factor(rep(paste0("g", 1:6), 10))
  )
}

.bp_refusal <- function(expr) {
  tryCatch(
    {
      force(expr)
      NULL
    },
    flexybayes_refusal = function(e) e
  )
}

test_that("b() takes a set of names, written out or spliced in", {
  expect_identical(
    flexyBayes:::.parse_prior_target(quote(b(c("x1", "x2", "f")))),
    list(type = "b", name = c("x1", "x2", "f"))
  )
  expect_identical(
    flexyBayes:::.parse_prior_target(quote(b(c(x1, x2)))),
    list(type = "b", name = c("x1", "x2"))
  )
  nm <- c("a", "b")
  spliced <- eval(bquote(b(.(nm)) ~ ridge_reml()))
  expect_identical(fb_prior(spliced)$specs[[1]]$target$name, nm)
  # One name stays the scalar it has always been.
  expect_identical(
    flexyBayes:::.parse_prior_target(quote(b(c("x1")))),
    list(type = "b", name = "x1")
  )
})

test_that("each block prior parses with its defaults, in table order", {
  p <- fb_prior(
    b(c("x1", "x2")) ~ ridge_reml(),
    b(c("x1", "x2")) ~ group_ridge(scale = 0.5),
    b(c("x1", "x2")) ~ horseshoe(p0 = 1),
    b(c("x1", "x2")) ~ r2d2m2(decomposition = "logistic_normal")
  )
  args <- lapply(p$specs, function(s) s$spec$args)
  expect_identical(args[[1]], list(df = 3, scale = 1))
  expect_identical(args[[2]], list(df = 3, scale = 0.5))
  expect_identical(args[[3]], list(p0 = 1, slab_df = 4, slab_scale = 2))
  expect_identical(
    args[[4]],
    list(
      mean_R2 = 0.5,
      prec_R2 = 2,
      cons_D2 = 0.5,
      decomposition = "logistic_normal"
    )
  )
  expect_identical(
    vapply(p$specs, function(s) s$spec$family, character(1)),
    flexyBayes:::.fb_block_prior_families()
  )
  # The defaults are brms 2.23 R2D2()'s, read from its formals.
  skip_if_not_installed("brms")
  f <- formals(brms::R2D2)
  expect_identical(
    unname(args[[4]][c("mean_R2", "prec_R2", "cons_D2")]),
    list(f$mean_R2, f$prec_R2, f$cons_D2)
  )
})

test_that("print() shows a set of names and every argument", {
  out <- utils::capture.output(print(fb_prior(
    b(c("x1", "x2")) ~ horseshoe(p0 = 2)
  )))
  expect_match(
    out[[2]],
    "b(c(\"x1\", \"x2\")) ~ horseshoe(p0 = 2, slab_df = 4, slab_scale = 2)",
    fixed = TRUE
  )
})

test_that("the DSL refuses a block prior it cannot honour", {
  cases <- list(
    prior_target_not_a_single_name = quote(b(c("x", "z")) ~ normal(0, 1)),
    prior_target_unsupported = quote(sigma ~ horseshoe(p0 = 1)),
    prior_target_unsupported = quote(
      sd(group = "g") ~ ridge_reml()
    ),
    prior_target_unsupported = quote(b(c("Intercept", "z")) ~ ridge_reml()),
    prior_target_unsupported = quote(
      b(c("(Intercept)", "z")) ~ r2d2m2()
    ),
    prior_target_not_a_single_name = quote(b(c("x", "x")) ~ ridge_reml()),
    prior_argument_missing = quote(b(c("x", "z")) ~ horseshoe()),
    prior_argument_unknown = quote(b(c("x", "z")) ~ horseshoe(p0 = 1, nu = 3)),
    prior_hyperparameter_out_of_domain = quote(
      b(c("x", "z")) ~ horseshoe(p0 = 0)
    ),
    prior_hyperparameter_out_of_domain = quote(
      b(c("x", "z")) ~ r2d2m2(mean_R2 = 1)
    ),
    prior_hyperparameter_out_of_domain = quote(
      b(c("x", "z")) ~ r2d2m2(decomposition = "ilr")
    ),
    prior_hyperparameter_out_of_domain = quote(
      b(c("x", "z")) ~ r2d2m2(decomposition = dirichlet)
    ),
    prior_hyperparameter_not_scalar = quote(
      b(c("x", "z")) ~ ridge_reml(scale = c(1, 2))
    )
  )
  for (i in seq_along(cases)) {
    f <- stats::as.formula(cases[[i]])
    err <- .bp_refusal(fb_prior(f))
    expect_s3_class(err, "flexybayes_refusal")
    expect_identical(
      err$reason_code,
      names(cases)[[i]],
      label = deparse(cases[[i]])
    )
  }
})

test_that("a block prior is not a pooling SD", {
  err <- .bp_refusal(fb_prior(
    sd(group = "E:G", by = "E") ~ pooled(scale = horseshoe(p0 = 1))
  ))
  expect_identical(err$reason_code, "prior_distribution_unknown")
})

test_that("INLA and brms refuse a block prior by name, before the engine", {
  d <- .bp_data()
  pr <- fb_prior(b(c("x1", "x2")) ~ ridge_reml())
  for (be in c("inla", "brms")) {
    err <- .bp_refusal(suppressMessages(flexybayes(
      y ~ x1 + x2,
      random = ~g,
      data = d,
      prior = pr,
      backend = be,
      verbose = FALSE
    )))
    expect_s3_class(err, "flexybayes_refusal_prior_block_native_stan_only")
    expect_match(
      conditionMessage(err),
      "`b(c(\"x1\", \"x2\")) ~ ridge_reml(df = 3, scale = 1)`",
      fixed = TRUE
    )
    expect_match(conditionMessage(err), "backend = \"stan\"", fixed = TRUE)
  }
  # The falsifier: the same model without the block prior is not refused
  # by this code on either engine.
  fb_plain <- fb_from_asreml(y ~ x1 + x2, random = ~g, data = d)
  expect_null(flexyBayes:::.fb_refuse_block_priors(fb_plain))
})

test_that("a block prior makes the model native-only, so auto routes to stan", {
  d <- .bp_data()
  fb <- fb_from_asreml(y ~ x1 + x2, random = ~g, data = d)
  expect_false(flexyBayes:::.fb_model_native_only(fb))
  fb$priors <- fb_prior(b(c("x1", "x2")) ~ horseshoe(p0 = 1))
  expect_true(flexyBayes:::.fb_model_native_only(fb))
  r <- flexyBayes:::.resolve_routing("auto", "accept", "clear", TRUE, fb = fb)
  expect_identical(r$chosen_backend, "stan")
  expect_identical(r$reason_code, "auto_native_only_to_stan")
  expect_identical(
    vapply(r$rejected_routes, `[[`, character(1L), "reason"),
    "prior_block_native_stan_only"
  )
  expect_match(
    flexyBayes:::.fb_native_route_reason(fb),
    "horseshoe(p0 = 1",
    fixed = TRUE
  )
  # An explicit request is not rerouted.
  r <- flexyBayes:::.resolve_routing(
    "brms",
    NA_character_,
    NA_character_,
    TRUE,
    fb = fb
  )
  expect_identical(r$chosen_backend, "brms")
})

test_that("a block prior keys as one set in the manifest", {
  spec <- fb_prior(b(c("x1", "x2")) ~ ridge_reml())$specs[[1]]
  expect_identical(flexyBayes:::.fb_manifest_spec_key(spec), "x1+x2")
  expect_identical(flexyBayes:::.fb_manifest_spec_input_id(spec), "b:x1+x2")
})
