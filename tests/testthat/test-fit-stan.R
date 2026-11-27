# The native Stan engine (R/fit_stan.R, R/methods_stan.R): the modules'
# lowerings, the program's data, the prior readback from the program text,
# the registry entry, the refusals, the convergence verdict, and a live fit
# through flexybayes(backend = "stan") read by every accessor.

stan_fit_data <- function() {
  set.seed(20261119)
  # Unbalanced: group sizes 2 to 9, and levels in a non-alphabetical order.
  g <- factor(
    rep(c("k", "b", "x", "a", "m", "c"), times = c(2, 9, 4, 7, 3, 5)),
    levels = c("k", "b", "x", "a", "m", "c")
  )
  n <- length(g)
  d <- data.frame(
    x = stats::rnorm(n),
    f = factor(rep(c("lo", "mid", "hi"), length.out = n)),
    g = g,
    h = factor(rep(1:4, length.out = n))
  )
  d$y <- 1 +
    0.5 * d$x +
    c(0, 0.8, -0.6)[as.integer(d$f)] +
    stats::rnorm(nlevels(g), sd = 0.7)[as.integer(g)] +
    stats::rnorm(n, sd = 0.4)
  d
}


# Module lowerings ------------------------------------------------------------

test_that("each module carries its own lowering in the manifest", {
  modules <- .fb_stan_modules()
  for (m in modules) {
    if (identical(m$kind, "prior")) {
      # A prior module defines a density the slots name; it lowers nothing.
      expect_true(is.character(m$distribution), label = m$id)
    } else if (identical(m$kind, "helper")) {
      # A helper module only supplies functions that other modules require.
      expect_null(m$lower, label = m$id)
    } else {
      expect_true(is.function(m$lower), label = m$id)
      expect_true(is.function(m$reference_density), label = m$id)
    }
  }
  ir <- fb_from_asreml(fixed = y ~ x, random = ~g, data = stan_fit_data())
  id <- modules$id$lower(ir, 3L)
  expect_identical(id$eta, "  eta += u_3[idx_3];")
  expect_true("  real<lower=0> sd_3;" %in% id$parameters)
  family <- modules$gaussian$lower(ir)
  expect_identical(
    family$likelihood,
    "  target += fb_gaussian_lpdf(y | eta, sigma);"
  )
})

test_that("one response addition term is named in the singular", {
  ir <- fb_from_asreml(fixed = y ~ x, data = stan_fit_data())
  ir$addition_terms <- list(weights = list(type = "weights"))
  err <- tryCatch(.fb_emit_stan(ir), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "response addition term weights")
  expect_no_match(conditionMessage(err), "term(s)", fixed = TRUE)
})


# Data ------------------------------------------------------------------------

test_that("the data builder lays out an unbalanced two-term design", {
  d <- stan_fit_data()
  ir <- fb_from_asreml(fixed = y ~ x + f, random = ~ g + h, data = d)
  sd <- .fb_stan_data(ir, d, y ~ x + f)
  X <- stats::model.matrix(~ x + f, d)

  expect_identical(
    names(sd),
    c("N", "y", "K", "X", "J_1", "idx_1", "J_2", "idx_2")
  )
  expect_identical(sd$N, nrow(d))
  expect_identical(sd$y, d$y)
  expect_identical(sd$K, ncol(X))
  expect_identical(colnames(sd$X), colnames(X))
  expect_equal(unname(sd$X), unname(X), ignore_attr = TRUE)
  expect_identical(sd$J_1, 6L)
  expect_identical(sd$J_2, 4L)
  # Level i of the program is level i of the recorded levels.
  expect_identical(
    ir$random_terms[[1L]]$var_levels[sd$idx_1],
    as.character(d$g)
  )
  expect_identical(
    as.vector(table(factor(sd$idx_1, levels = 1:6))),
    c(2L, 9L, 4L, 7L, 3L, 5L)
  )
  expect_identical(
    ir$random_terms[[2L]]$var_levels[sd$idx_2],
    as.character(d$h)
  )
})

test_that("the data builder refuses missing values by name", {
  d <- stan_fit_data()
  ir <- fb_from_asreml(fixed = y ~ x + f, random = ~g, data = d)
  d_y <- d
  d_y$y[c(2, 5)] <- NA
  err <- tryCatch(.fb_stan_data(ir, d_y, y ~ x + f), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "missing response (2 rows)", fixed = TRUE)
  expect_match(conditionMessage(err), "na_action = \"omit\"", fixed = TRUE)
  d_x <- d
  d_x$x[4] <- NA
  err <- tryCatch(.fb_stan_data(ir, d_x, y ~ x + f), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "fixed-effect column x", fixed = TRUE)
})

test_that("flexybayes() refuses a missing response on the native route", {
  d <- stan_fit_data()
  d$y[3] <- NA
  err <- tryCatch(
    flexybayes(
      y ~ x + f,
      random = ~g,
      data = d,
      backend = "stan",
      prior_vc_sd = 1,
      verbose = FALSE
    ),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_not_lowered")
})


# Prior readback --------------------------------------------------------------

test_that("every prior slot in the IR is read back once with its value", {
  d <- stan_fit_data()
  ir <- fb_from_asreml(fixed = y ~ x + f, random = ~ g + h, data = d)
  ir$priors$fixed_sd <- 7.5
  ir$priors$vc_sd <- 0.25
  program <- .fb_emit_stan(ir)
  rb <- .fb_stan_prior_readback(program)

  # The slots, from the IR: the fixed effects, the residual and one
  # standard deviation per random term.
  slots <- list(
    b = list(distribution = "normal", values = c(0, 7.5)),
    sigma = list(distribution = "lognormal", values = c(0, 0.25)),
    sd_1 = list(distribution = "lognormal", values = c(0, 0.25)),
    sd_2 = list(distribution = "lognormal", values = c(0, 0.25))
  )
  expect_setequal(rb$parameter, names(slots))
  for (p in names(slots)) {
    row <- rb[rb$parameter == p, , drop = FALSE]
    expect_identical(nrow(row), 1L, label = p)
    expect_identical(row$distribution, slots[[p]]$distribution, label = p)
    expect_identical(
      as.numeric(strsplit(row$arguments, ",", fixed = TRUE)[[1L]]),
      slots[[p]]$values,
      label = p
    )
  }

  manifest <- .fb_manifest_stan(ir, program)
  expect_s3_class(manifest, "fb_manifest")
  expect_identical(manifest$engine, "stan")
  expect_identical(manifest$slots$engine_slot, names(slots))
  expect_identical(manifest$slots$target_key, c("b", "sigma", "g", "h"))
  expect_true(all(manifest$slots$readback_agrees))
  expect_true(manifest$readback_complete)
  expect_identical(
    manifest$inputs$n_slots[manifest$inputs$input_id == "scalar:prior_vc_sd"],
    3L
  )
})

test_that("a program whose prior differs from the IR fails the readback", {
  d <- stan_fit_data()
  ir <- fb_from_asreml(fixed = y ~ x, random = ~ g + h, data = d)
  program <- .fb_emit_stan(ir)
  # Planted: the second standard deviation's prior on the variance scale.
  planted <- sub(
    "lognormal_lpdf(sd_2 | 0, 1)",
    "lognormal_lpdf(sd_2 | 0, 2)",
    program,
    fixed = TRUE
  )
  manifest <- .fb_manifest_stan(ir, planted)
  expect_identical(
    manifest$slots$readback_agrees,
    c(TRUE, TRUE, TRUE, FALSE)
  )
  expect_false(manifest$readback_complete)
  # A prior on a parameter the IR has no slot for is unexpected.
  extra <- append(
    program,
    "  target += normal_lpdf(z_1 | 0, 3);",
    after = length(program) - 1L
  )
  manifest <- .fb_manifest_stan(ir, extra)
  expect_identical(manifest$slots$source[[5L]], "unexpected")
  expect_false(manifest$readback_complete)
})


# A small program whose model block is `model`; the parameters are `b` and
# `sigma`, so a prior on either one is read back and the likelihood is not.
rb_program <- function(model) {
  c(
    "data {",
    "  int<lower=1> N;",
    "  vector[N] y;",
    "}",
    "parameters {",
    "  real b;",
    "  real<lower=0> sigma;",
    "}",
    "model {",
    model,
    "}"
  )
}

rb_priors <- c(
  "  target += normal_lpdf(b | 0, 10);",
  "  target += lognormal_lpdf(sigma | 0, 1);",
  "  target += normal_lpdf(y | eta, sigma);"
)

test_that("a braced loop before the priors does not cut the model block short", {
  program <- rb_program(c(
    "  vector[N] eta = rep_vector(b, N);",
    "  for (i in 1:N) {",
    "    eta[i] += 0;",
    "  }",
    rb_priors
  ))
  rb <- .fb_stan_prior_readback(program)
  expect_identical(rb$parameter, c("b", "sigma"))
  expect_identical(rb$distribution, c("normal", "lognormal"))
  expect_identical(rb$arguments, c("0, 10", "0, 1"))
  # The block holds every line between its braces, the loop's included.
  expect_identical(
    .fb_stan_block(trimws(program), "model"),
    trimws(c(
      "  vector[N] eta = rep_vector(b, N);",
      "  for (i in 1:N) {",
      "    eta[i] += 0;",
      "  }",
      rb_priors
    ))
  )
})

test_that("nested blocks, if and else are matched brace for brace", {
  program <- rb_program(c(
    "  vector[N] eta = rep_vector(b, N);",
    "  target += normal_lpdf(b | 0, 10);",
    "  for (i in 1:N) {",
    "    if (i > 1) {",
    "      eta[i] += 0;",
    "    } else {",
    "      {",
    "        eta[i] += 1;",
    "      }",
    "    }",
    "  }",
    "  target += lognormal_lpdf(sigma | 0, 1);",
    "  target += normal_lpdf(y | eta, sigma);"
  ))
  expect_identical(
    .fb_stan_prior_readback(program)$parameter,
    c("b", "sigma")
  )
})

test_that("a brace in a comment or a string does not move the block's end", {
  program <- rb_program(c(
    "  vector[N] eta = rep_vector(b, N);",
    "  for (i in 1:N) { // opens {",
    "    eta[i] += 0;",
    "    print(\"a closing brace }\");",
    "  } /* closes */",
    "  /* a block comment",
    "  }",
    "  with a closing brace on a line of its own",
    "  */",
    rb_priors
  ))
  expect_identical(
    .fb_stan_prior_readback(program)$parameter,
    c("b", "sigma")
  )
  # An opening brace in a comment or a string does not hide the block's end,
  # and a comment marker inside a string does not start a comment.
  program <- rb_program(c(
    "  // a comment with an opening brace {",
    "  print(\"an opening brace {\");",
    "  print(\"/* not a comment, and a lone brace }\");",
    "  print(\"// not a comment either {\");",
    rb_priors
  ))
  expect_identical(
    .fb_stan_prior_readback(program)$parameter,
    c("b", "sigma")
  )
  expect_identical(
    .fb_stan_block(trimws(program), "model"),
    c(
      "// a comment with an opening brace {",
      "print(\"an opening brace {\");",
      "print(\"/* not a comment, and a lone brace }\");",
      "print(\"// not a comment either {\");",
      trimws(rb_priors)
    )
  )
})

test_that("a missing block is empty and an unclosed one is an error", {
  lines <- c("parameters {", "real b;", "}")
  expect_identical(.fb_stan_block(lines, "model"), character(0))
  expect_error(
    .fb_stan_block(c("model {", "for (i in 1:N) {", "}"), "model"),
    "no closing brace"
  )
})


# Registry, vocabulary and refusals -----------------------------------------

test_that("the native Stan engine is registered with its hooks", {
  e <- .lookup_backend("stan")
  expect_identical(e$status, "active")
  expect_identical(e$engine, ".fb_fit_stan")
  expect_false(e$default_in_auto)
  expect_true(is.na(e$route_rank))
  expect_identical(e$available_pkg, "cmdstanr")
  for (h in c("emit", "run", "draws", "prior_readback", "point_value")) {
    expect_true(is.function(e[[h]]), label = h)
  }
  expect_identical(.backend_emit_fn("stan"), .fb_fit_stan)
  expect_false("stan" %in% .auto_default_backend_names())

  ir <- fb_from_asreml(fixed = y ~ x, random = ~g, data = stan_fit_data())
  program <- e$emit(ir, NULL, list())
  expect_identical(program, .fb_emit_stan(ir))
  expect_identical(
    e$prior_readback(program, NULL)$parameter,
    c(
      "b",
      "sigma",
      "sd_1"
    )
  )
})

test_that("flexybayes() takes backend = \"stan\" and names it on refusal", {
  expect_true("stan" %in% eval(formals(flexybayes)$backend))
  d <- stan_fit_data()
  code <- flexybayes(
    y ~ x + f,
    random = ~g,
    data = d,
    backend = "stan",
    prior_vc_sd = 1,
    return_code = TRUE,
    verbose = FALSE
  )
  expect_identical(
    code,
    paste(
      .fb_emit_stan(fb_from_asreml(
        fixed = y ~ x + f,
        random = ~g,
        data = d
      )),
      collapse = "\n"
    )
  )
  err <- tryCatch(
    flexybayes(y ~ x, data = d, backend = "nope"),
    error = function(e) e
  )
  expect_identical(err$reason_code, "unknown_backend")
  expect_match(conditionMessage(err), "\"inla\", \"brms\" and \"stan\"")
})

test_that("a refusal names the bar term and the addition term it refuses", {
  d <- stan_fit_data()
  d$w <- seq(0.5, 1.5, length.out = nrow(d))
  refusal <- function(...) {
    tryCatch(
      suppressMessages(flexybayes(
        ...,
        data = d,
        backend = "stan",
        return_code = TRUE,
        verbose = FALSE
      )),
      error = function(e) e
    )
  }
  bar <- refusal(y ~ x + (1 | g))
  weights <- refusal(y ~ x, random = ~g, weights = d$w)
  for (err in list(bar, weights)) {
    expect_identical(err$reason_code, "native_stan_not_lowered")
    expect_false(grepl(" , ", conditionMessage(err), fixed = TRUE))
  }
  expect_match(conditionMessage(bar), "brms grammar", fixed = TRUE)
  expect_match(conditionMessage(bar), "random = ~ g", fixed = TRUE)
  expect_match(
    conditionMessage(weights),
    "the response addition term weights",
    fixed = TRUE
  )
})

test_that("a known matrix no term reads is refused for that reason", {
  d <- stan_fit_data()
  K <- diag(nlevels(d$g))
  dimnames(K) <- list(levels(d$g), levels(d$g))
  err <- tryCatch(
    suppressMessages(flexybayes(
      y ~ x,
      random = ~g,
      data = d,
      known_matrices = list(K = K),
      backend = "stan",
      return_code = TRUE,
      verbose = FALSE
    )),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_not_lowered")
  msg <- conditionMessage(err)
  expect_match(msg, "`known_matrices` names K", fixed = TRUE)
  expect_match(msg, "vm(g, K)", fixed = TRUE)
  expect_false(grepl("has no module", msg, fixed = TRUE))
  expect_false(grepl("backend = \"inla\"", msg, fixed = TRUE))
})

test_that("a method the native route lacks is refused by name", {
  fit <- structure(
    list(extras = list()),
    class = c("flexybayes_stan", "flexybayes", "list")
  )
  err <- tryCatch(stats::predict(fit), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_method_unavailable")
  err <- tryCatch(fb_log_posterior(fit), error = function(e) e)
  expect_identical(err$reason_code, "log_density_producer_unavailable")
  # A native fit carries its response, and logLik() is refused for the
  # route, not for a missing family.
  fit$glm <- list(y = c(1, 2, 3))
  err <- tryCatch(stats::logLik(fit), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_method_unavailable")
  expect_match(conditionMessage(err), "^logLik\\(\\) is not available")
  expect_false(grepl("response family", conditionMessage(err), fixed = TRUE))
})

test_that("the native verdict votes as the brms verdict does", {
  psrf <- matrix(
    c(1.002, 1.004, NA, NA),
    ncol = 2L,
    dimnames = list(c("x", "sd_g"), c("Point est.", "Upper C.I."))
  )
  conv <- list(
    gelman = list(psrf = psrf),
    n_eff = c(x = 900, sd_g = 800),
    n_eff_tail = c(x = 700, sd_g = 650),
    n_divergent = 0L,
    n_max_treedepth = 3L,
    max_treedepth = 10,
    ebfmi = c(0.9, 0.8)
  )
  fit <- structure(
    list(extras = list(convergence = conv)),
    class = c("flexybayes_stan", "flexybayes", "list")
  )
  v <- fb_convergence(fit)
  expect_identical(v$engine, "stan")
  expect_true(v$ok)
  expect_identical(v$evidence$n_max_treedepth, 3L)

  bad <- fit
  bad$extras$convergence$n_divergent <- 2L
  bad$extras$convergence$ebfmi <- c(0.9, 0.1)
  bad$extras$convergence$n_eff_tail <- c(x = 700, sd_g = 120)
  v <- fb_convergence(bad)
  expect_false(v$ok)
  expect_length(v$reasons, 3L)
  expect_match(v$reasons, "divergent|E-BFMI|tail ESS", all = TRUE)
})


# A live fit ------------------------------------------------------------------

stan_live_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      withr::local_options(
        flexyBayes.stan_cache_dir = file.path(tempdir(), "fb_stan_cache")
      )
      fit <<- suppressWarnings(suppressMessages(flexybayes(
        y ~ x + f,
        random = ~g,
        data = stan_fit_data(),
        backend = "stan",
        prior_vc_sd = 1,
        chains = 2L,
        warmup = 300L,
        n_samples = 300L,
        seed = 11L,
        verbose = FALSE
      )))
    }
    fit
  }
})

test_that("a native fit leaves the user's random-number stream alone", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(
    flexyBayes.stan_cache_dir = file.path(tempdir(), "fb_stan_cache")
  )
  d <- stan_fit_data()
  set.seed(5)
  before <- .Random.seed
  fit <- suppressWarnings(suppressMessages(flexybayes(
    y ~ x,
    random = ~g,
    data = d,
    backend = "stan",
    prior_vc_sd = 1,
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    verbose = FALSE
  )))
  expect_identical(.Random.seed, before)
  expect_s3_class(fit, "flexybayes_stan")
})

test_that("a native fit answers the accessors under canonical names", {
  skip_on_cran()
  skip_if_not_installed("posterior")
  skip_if_no_native_stan()
  fit <- stan_live_fit()
  d <- stan_fit_data()
  fixed <- colnames(stats::model.matrix(~ x + f, d))
  blups <- sprintf("r_g[%s]", levels(d$g))

  expect_identical(class(fit), c("flexybayes_stan", "flexybayes", "list"))
  expect_s3_class(fit$stan, "CmdStanMCMC")
  expect_identical(fit$extras$engine$name, "stan")
  expect_identical(fit$extras$engine$descriptor_schema, 1L)
  expect_identical(backend_decision(fit)$backend, "stan")

  draws <- posterior::as_draws(fit)
  expect_s3_class(draws, "draws_array")
  expect_identical(posterior::nchains(draws), 2L)
  expect_identical(posterior::ndraws(draws), 600L)
  expect_identical(
    posterior::variables(draws),
    c(fixed, "sigma", "sd_g", blups)
  )
  expect_identical(
    names(posterior::as_draws_df(fit))[seq_along(fixed)],
    fixed
  )
  expect_identical(posterior::as_draws_array(fit), draws)
  expect_identical(
    names(fb_as_draws_simple(fit)),
    c(
      sprintf("b[%d]", seq_along(fixed)),
      "sigma",
      "sd_1",
      sprintf("u_1[%d]", seq_along(blups))
    )
  )
  expect_identical(
    canonical_names(fit, drop = TRUE)$map[["u_1[2]"]],
    "r_g[b]"
  )

  expect_identical(names(coef(fit)), fixed)
  expect_identical(dimnames(vcov(fit)), list(fixed, fixed))
  expect_identical(rownames(stats::confint(fit)), fixed)
  s <- summary(fit)
  expect_identical(s$engine, "stan")
  expect_identical(s$fixed$term, fixed)
  expect_identical(s$varcomp$component, c("sd_g", "sigma"))
  expect_identical(s$varcomp$prior, rep("lognormal(0, 1)", 2L))
  expect_identical(names(s$random), "g")
  expect_identical(s$random$g$level, levels(d$g))
  expect_identical(ranef(fit), s$random)
  expect_length(stats::fitted(fit), nrow(d))
  expect_output(print(fit), "native Stan HMC")

  ps <- prior_summary(fit)
  expect_identical(ps$backend, "stan")
  expect_identical(ps$slots$engine_slot, c("b", "sigma", "sd_1"))
  expect_true(all(ps$slots$readback_agrees))

  v <- fb_convergence(fit)
  expect_identical(v$engine, "stan")
  expect_true(all(
    c(
      "max_rhat",
      "min_ess_bulk",
      "min_ess_tail",
      "n_divergent",
      "min_ebfmi"
    ) %in%
      names(v$evidence)
  ))
  expect_true(is.finite(v$evidence$max_rhat))
  expect_true(is.finite(v$evidence$min_ess_tail))
  expect_true(is.integer(v$evidence$n_divergent))
  expect_true(is.logical(v$ok))
})

test_that("a verbose native fit prints its run-time estimate before sampling", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(
    flexyBayes.stan_cache_dir = file.path(tempdir(), "fb_stan_cache")
  )
  run <- function(verbose) {
    suppressWarnings(suppressMessages(flexybayes(
      y ~ x,
      random = ~g,
      data = stan_fit_data(),
      backend = "stan",
      prior_vc_sd = 1,
      chains = 2L,
      warmup = 200L,
      n_samples = 200L,
      seed = 3L,
      verbose = verbose,
      mcmc_verbose = FALSE
    )))
  }
  expect_output(run(TRUE), "estimated sampling time: .* to .*2 chains of 400")
  expect_silent(run(FALSE))
})
