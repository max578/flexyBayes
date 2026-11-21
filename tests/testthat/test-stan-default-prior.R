# The native Stan route's priors from fb_prior(), the half-normal default
# among them: the program's statements, the slot table's refusals, the
# manifest readback, and a live fit with no prior argument.

dp_data <- function() {
  set.seed(20261118)
  d <- data.frame(
    x = stats::rnorm(40),
    g = factor(rep(c("p", "q", "r", "s", "t"), times = c(4, 12, 6, 10, 8)))
  )
  d$y <- 50 +
    2 * d$x +
    stats::rnorm(5, sd = 3)[as.integer(d$g)] +
    stats::rnorm(40, sd = 2)
  d
}

dp_refusal <- function(ir) {
  tryCatch(.fb_emit_stan(ir), error = function(e) e)
}


test_that("the default prior lowers to half-normals and flat fixed effects", {
  d <- dp_data()
  code <- strsplit(
    flexybayes(
      y ~ x,
      random = ~g,
      data = d,
      backend = "stan",
      return_code = TRUE,
      verbose = FALSE
    ),
    "\n",
    fixed = TRUE
  )[[1L]]
  scale <- attr(
    .default_half_normal_prior(
      data = d,
      response = "y",
      family = "gaussian",
      link = "identity",
      random_groups = "g"
    ),
    "fb_prior_default_scale"
  )
  stated <- sprintf(
    "  target += fb_half_normal_lpdf(%s | %s);",
    c("sigma", "sd_1"),
    .fmt_num(scale)
  )
  expect_true(all(stated %in% code))
  expect_false(any(grepl("_lpdf(b |", code, fixed = TRUE)))
  expect_true("  // module half_normal 2" %in% code)
})

test_that("a prior the native route cannot lower is refused by name", {
  d <- dp_data()
  ir <- fb_from_asreml(fixed = y ~ x, random = ~g, data = d)
  cases <- list(
    unstated = fb_prior(sigma ~ half_normal(1)),
    family = fb_prior(
      sigma ~ half_normal(1),
      sd(group = "g") ~ exponential(1)
    ),
    group = fb_prior(
      sigma ~ half_normal(1),
      sd(group = "g") ~ half_normal(1),
      sd(group = "nope") ~ half_normal(1)
    )
  )
  messages <- c(
    unstated = "no stated prior \\(g\\)",
    family = "exponential prior on sd:g",
    group = "sd:nope, which matches no"
  )
  for (case in names(cases)) {
    ir$priors <- cases[[case]]
    err <- dp_refusal(ir)
    expect_identical(err$reason_code, "native_stan_not_lowered", label = case)
    expect_match(conditionMessage(err), messages[[case]], label = case)
  }
})

test_that("the manifest reads back every slot of an fb_prior() program", {
  d <- dp_data()
  ir <- fb_from_asreml(fixed = y ~ x, random = ~g, data = d)
  ir$priors <- fb_prior(
    sigma ~ half_normal(2.5),
    sd(group = "g") ~ half_normal(4)
  )
  program <- .fb_emit_stan(ir)
  manifest <- .fb_manifest_stan(ir, program)
  slots <- manifest$slots
  expect_true(manifest$readback_complete)
  expect_identical(
    slots$emitted,
    c("flat", "fb_half_normal(2.5)", "fb_half_normal(4)")
  )
  expect_identical(slots$input_id, c(NA, "sigma:sigma", "sd:g"))

  # A program whose scale differs from the IR's fails the readback, and so
  # does one that states a prior on the flat fixed effects.
  wrong <- sub("sd_1 | 4)", "sd_1 | 5)", program, fixed = TRUE)
  expect_false(.fb_manifest_stan(ir, wrong)$readback_complete)
  stated_b <- append(
    as.vector(program),
    "  target += normal_lpdf(b | 0, 10);",
    after = match("model {", program)
  )
  expect_false(.fb_manifest_stan(ir, stated_b)$readback_complete)
})

test_that("a supplied prior_fixed_sd is stated on the fixed effects under the default prior", {
  d <- dp_data()
  code_of <- function(...) {
    strsplit(
      suppressMessages(flexybayes(
        y ~ x,
        random = ~g,
        data = d,
        backend = "stan",
        return_code = TRUE,
        verbose = FALSE,
        ...
      )),
      "\n",
      fixed = TRUE
    )[[1L]]
  }
  expect_true(
    "  target += normal_lpdf(b | 0, 10);" %in% code_of(prior_fixed_sd = 10)
  )
  expect_false(any(grepl("_lpdf(b |", code_of(), fixed = TRUE)))

  # The manifest reads the stated prior back and ties it to the argument.
  ir <- fb_from_asreml(fixed = y ~ x, random = ~g, data = d)
  ir$priors <- fb_prior(
    sigma ~ half_normal(2.5),
    sd(group = "g") ~ half_normal(4)
  )
  ir$prior_scalars <- list(
    fixed_sd = 10,
    vc_sd = 1,
    supplied = c(fixed_sd = TRUE, vc_sd = FALSE)
  )
  program <- .fb_emit_stan(ir)
  manifest <- .fb_manifest_stan(ir, program)
  slots <- manifest$slots
  expect_true(manifest$readback_complete)
  expect_identical(slots$emitted[[1L]], "normal(0, 10)")
  expect_identical(slots$readback[[1L]], "normal(0, 10)")
  expect_identical(slots$input_id[[1L]], "scalar:prior_fixed_sd")
  expect_true("scalar:prior_fixed_sd" %in% manifest$inputs$input_id)
  flat_b <- program[!grepl("_lpdf(b |", program, fixed = TRUE)]
  expect_false(.fb_manifest_stan(ir, flat_b)$readback_complete)
})

test_that("flexybayes(backend = \"stan\") fits with no prior argument", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  fit <- suppressMessages(flexybayes(
    y ~ x,
    random = ~g,
    data = dp_data(),
    backend = "stan",
    chains = 2,
    warmup = 300,
    n_samples = 300,
    seed = 7L,
    verbose = FALSE
  ))
  expect_s3_class(fit, "flexybayes_stan")
  expect_true(fit$extras$manifest$readback_complete)
  expect_true(all(
    c("sigma", "sd_g") %in% posterior::variables(posterior::as_draws(fit))
  ))
})
