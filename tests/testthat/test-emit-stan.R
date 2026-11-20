# The native Stan emitter (R/emit_stan.R): the program text for a Gaussian
# model with id() random intercepts, the modules and floor it records, the
# refusals for parts no module lowers, and stanc's acceptance of the
# program on the CmdStan floor.

emit_data <- function() {
  set.seed(20261118)
  data.frame(
    y = stats::rnorm(36),
    x = stats::rnorm(36),
    f = factor(rep(c("a", "b", "c"), 12)),
    g = factor(rep(1:6, 6)),
    h = factor(rep(1:4, each = 9))
  )
}

emit_refusal <- function(ir) {
  tryCatch(.fb_emit_stan(ir), error = function(e) e)
}


# Program text ---------------------------------------------------------------

test_that("the random-intercept program is written as recorded", {
  ir <- fb_from_asreml(fixed = y ~ x, random = ~g, data = emit_data())
  program <- .fb_emit_stan(ir)
  expect_snapshot(cat(program, sep = "\n"))
  expect_identical(attr(program, "modules"), c("gaussian", "id"))
  expect_identical(attr(program, "stan_floor"), "2.40.0")
})

test_that("each random term gets its own index, effects and prior", {
  ir <- fb_from_asreml(fixed = y ~ x, random = ~ id(g) + h, data = emit_data())
  program <- .fb_emit_stan(ir)
  for (i in 1:2) {
    expect_true(any(grepl(
      sprintf("int<lower=1> J_%d;", i),
      program,
      fixed = TRUE
    )))
    expect_true(any(grepl(
      sprintf("eta += u_%d[idx_%d];", i, i),
      program,
      fixed = TRUE
    )))
    expect_true(any(grepl(
      sprintf("lognormal_lpdf(sd_%d | 0, 1)", i),
      program,
      fixed = TRUE
    )))
  }
  expect_false(any(grepl("J_3", program, fixed = TRUE)))
})

test_that("a model with no random term uses the family module alone", {
  ir <- fb_from_asreml(fixed = y ~ x + f, data = emit_data())
  program <- .fb_emit_stan(ir)
  expect_identical(attr(program, "modules"), "gaussian")
  expect_false(any(grepl("transformed parameters", program, fixed = TRUE)))
  expect_false(any(grepl("fb_id_", program, fixed = TRUE)))
})

test_that("the prior scales written are the IR's", {
  ir <- fb_from_asreml(fixed = y ~ x, random = ~g, data = emit_data())
  ir$priors$fixed_sd <- 7.5
  ir$priors$vc_sd <- 0.25
  program <- .fb_emit_stan(ir)
  expect_true(any(grepl("normal_lpdf(b | 0, 7.5)", program, fixed = TRUE)))
  expect_true(any(grepl(
    "lognormal_lpdf(sigma | 0, 0.25)",
    program,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "lognormal_lpdf(sd_1 | 0, 0.25)",
    program,
    fixed = TRUE
  )))
})


# Refusals -------------------------------------------------------------------

test_that("parts no module lowers are refused by name", {
  d <- emit_data()
  d$count <- stats::rpois(nrow(d), 3)
  cases <- list(
    family = fb_from_asreml(
      fixed = count ~ x,
      data = d,
      family = "poisson"
    ),
    random = fb_from_asreml(fixed = y ~ x, random = ~ ar2(f), data = d),
    # idh(f):units, one SD per level, is lowered; a level subset is not.
    residual = fb_from_asreml(
      fixed = y ~ x,
      residual = ~ at(f, "a"):units,
      data = d
    )
  )
  prior <- fb_from_asreml(fixed = y ~ x, data = d)
  prior$priors <- list(legacy = FALSE)
  cases$prior <- prior
  offset <- fb_from_asreml(fixed = y ~ x, data = d)
  offset$offsets <- "x"
  cases$offset <- offset
  for (case in names(cases)) {
    err <- emit_refusal(cases[[case]])
    expect_s3_class(err, "flexybayes_refusal")
    expect_identical(err$reason_code, "native_stan_not_lowered", label = case)
  }
})


# stanc on the floor ---------------------------------------------------------

test_that("stanc accepts the emitted programs on the CmdStan floor", {
  skip_on_cran()
  skip_if_no_native_stan()
  d <- emit_data()
  irs <- list(
    fb_from_asreml(fixed = y ~ x, random = ~g, data = d),
    fb_from_asreml(fixed = y ~ x * f, random = ~ id(g) + h, data = d),
    fb_from_asreml(fixed = y ~ 1, data = d)
  )
  for (ir in irs) {
    file <- withr::local_tempfile(fileext = ".stan")
    writeLines(.fb_emit_stan(ir), file)
    model <- cmdstanr::cmdstan_model(file, compile = FALSE)
    expect_true(model$check_syntax(quiet = TRUE, pedantic = TRUE))
  }
})
