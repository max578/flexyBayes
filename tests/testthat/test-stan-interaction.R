# The interaction module of the native Stan route (R/stan_interaction.R): a
# plain random term A:B lowered as id() on the interaction factor, the levels
# of A and B that occur together. Its program and data against those of id()
# on that factor written as a column, its levels and names against the INLA
# route's, brms's and the ASReml bank's, its prior slot and
# read-back, the refusals that remain, the 20-point point-value gate within
# 1e-8 relative with its planted defects, and a live fit of
# agridat::john.alpha.

ai_data <- function() {
  set.seed(20261121)
  # Two factors with their levels out of alphabetical order, unbalanced, with
  # one combination (x with 1) that never occurs and the rows shuffled, so
  # the interaction factor drops a cell and orders its levels by g first.
  cells <- expand.grid(
    h = c("3", "1", "2"),
    g = c("k", "b", "x"),
    stringsAsFactors = FALSE
  )
  cells <- cells[!(cells$g == "x" & cells$h == "1"), ]
  d <- cells[rep(seq_len(nrow(cells)), c(2, 5, 3, 4, 1, 6, 3, 2)), ]
  d <- d[sample.int(nrow(d)), c("g", "h")]
  rownames(d) <- NULL
  d$g <- factor(d$g, levels = c("k", "b", "x"))
  d$h <- factor(d$h, levels = c("3", "1", "2"))
  n <- nrow(d)
  d$x <- stats::rnorm(n)
  d$f <- factor(rep(c("lo", "mid", "hi"), length.out = n))
  cell <- interaction(d$g, d$h, drop = TRUE)
  d$y <- 1 +
    0.5 * d$x +
    stats::rnorm(3, sd = 0.6)[as.integer(d$g)] +
    stats::rnorm(nlevels(cell), sd = 0.5)[as.integer(cell)] +
    stats::rnorm(n, sd = 0.4)
  d
}

# The levels of g:h, g slowest, as the INLA route indexes the term.
.ai_levels <- c("k:3", "k:1", "k:2", "b:3", "b:1", "b:2", "x:3", "x:2")

ai_ir <- function(random, d) {
  ir <- fb_from_asreml(fixed = y ~ x + f, random = random, data = d)
  ir$priors$fixed_sd <- 7.5
  ir$priors$vc_sd <- 0.6
  .fb_stan_cov_fill(ir, d)
}

ai_refusal <- function(expr) {
  tryCatch(expr, error = function(e) e)
}

# The program's log density and the reference at n points, with the largest
# relative difference. `edit_data` plants a defect in the program's data.
ai_gate <- function(program, ir, d, n = 20L, edit_data = identity) {
  model <- .fb_stan_compile(program, model_methods = TRUE)
  fit <- .fb_stan_sample(
    model,
    edit_data(.fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))),
    seed = 5L,
    chains = 1L,
    iter_warmup = 20L,
    iter_sampling = 20L
  )
  ref <- list(
    X = fb_fixed_design(.fb_to_fixed_only_formula(ir), d)$X,
    frame = d
  )
  size <- sum(unlist(lapply(.fb_stan_reference_parts(ir, ref), function(p) {
    vapply(p$layout, `[[`, integer(1), "size")
  })))
  points <- .fb_with_seed(20261119L, {
    matrix(stats::rnorm(n * size), nrow = n)
  })
  native <- .fb_stan_log_density(fit, points, jacobian = TRUE)
  reference <- .lookup_backend("stan")$point_value(ir, points, d)
  list(
    native = native,
    reference = reference,
    max_relative = max(abs(native - reference) / abs(reference))
  )
}


# Program and data -------------------------------------------------------------

test_that("A:B lowers as id() on the interaction factor written as a column", {
  d <- ai_data()
  ir <- ai_ir(~ g + g:h, d)
  expect_identical(.fb_stan_lowering_plan(ir)$terms, c("id", "id_interaction"))
  # id(g):id(h) and ide(g):h read into the same term.
  for (random in list(~ g + id(g):id(h), ~ g + ide(g):h)) {
    expect_identical(
      as.vector(.fb_emit_stan(ai_ir(random, d))),
      as.vector(.fb_emit_stan(ir))
    )
  }
  # The same model with the interaction factor built by hand as a column gh
  # and fitted as id(gh): the program and its data are the same.
  d_col <- d
  d_col$gh <- interaction(d$g, d$h, drop = TRUE, lex.order = TRUE, sep = ":")
  ir_col <- ai_ir(~ g + gh, d_col)
  expect_identical(levels(d_col$gh), .ai_levels)
  expect_identical(
    as.vector(.fb_emit_stan(ir)),
    as.vector(.fb_emit_stan(ir_col))
  )
  expect_identical(
    .fb_stan_data(ir, d, y ~ x + f),
    .fb_stan_data(ir_col, d_col, y ~ x + f)
  )
})

test_that("each row reads the effect of its own level of g:h", {
  d <- ai_data()
  ir <- ai_ir(~ g + g:h, d)
  expect_identical(ir$random_terms[[2L]]$stan_levels, .ai_levels)
  sd <- .fb_stan_data(ir, d, y ~ x + f)
  expect_identical(sd$J_2, 8L)
  expect_identical(
    ir$random_terms[[2L]]$stan_levels[sd$idx_2],
    paste(d$g, d$h, sep = ":")
  )
})

test_that("a missing value and an absent factor of A:B are refused by name", {
  d <- ai_data()
  ir <- ai_ir(~ g:h, d)
  d_na <- d
  d_na$h[4L] <- NA
  err <- ai_refusal(.fb_stan_data(ir, d_na, y ~ x + f))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "a value of g or h that is missing or outside the recorded levels of g:h",
    fixed = TRUE
  )
  absent <- fb_from_asreml(fixed = y ~ x, random = ~ g:nope, data = d)
  err <- ai_refusal(.fb_stan_cov_fill(absent, d))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "the random term g:nope, whose factor nope is not in the data",
    fixed = TRUE
  )
})

test_that("A:B:C and idv(A):B stay refused by name", {
  d <- ai_data()
  err <- ai_refusal(.fb_emit_stan(ai_ir(~ g:h:f, d)))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  msg <- conditionMessage(err)
  expect_match(
    msg,
    "the random term g:h:f, an interaction of 3 factors",
    fixed = TRUE
  )
  # One refusal, not one per factor of the term.
  expect_length(gregexpr("has no module", msg, fixed = TRUE)[[1L]], 1L)
  err <- ai_refusal(.fb_emit_stan(ai_ir(~ idv(g):h, d)))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "written with idv()", fixed = TRUE)
})

test_that("the auto route still sends A:B to INLA", {
  d <- ai_data()
  fb <- fb_from_asreml(fixed = y ~ x, random = ~ g + g:h, data = d)
  expect_false(.fb_model_native_only(fb))
  r <- .resolve_routing("auto", "accept", "clear", TRUE, fb = fb)
  expect_identical(r$chosen_backend, "inla")
})


# Names ------------------------------------------------------------------------

test_that("the names are those of the INLA route and the ASReml bank", {
  d <- ai_data()
  ir <- ai_ir(~ g + g:h, d)
  map <- .fb_stan_canonical_map(ir, "(Intercept)")
  expect_identical(unname(map["sd_2"]), "sd_g:h")
  expect_identical(
    unname(map[sprintf("u_2[%d]", seq_along(.ai_levels))]),
    sprintf("r_g:h[%s]", .ai_levels)
  )
  # The levels are those the INLA route labels the term's effects with.
  expect_identical(
    .fb_inla_index_specs(ir, d)[["g_h_id"]]$levels,
    ir$random_terms[[2L]]$stan_levels
  )
  # The standard deviation is the one INLA's mapper names.
  inla <- list(
    inla = list(
      summary.fixed = data.frame(mean = 0, row.names = "(Intercept)"),
      summary.hyperpar = data.frame(
        mean = c(1, 1),
        row.names = c("Precision for g", "Precision for g_h_id")
      )
    )
  )
  expect_identical(
    unname(.mapper_inla(inla, ir)$map[["Precision for g_h_id"]]),
    "sd_g:h"
  )

  # ASReml's components, from `rownames(fit$varcomp)` of the bank's fits
  # id_john (~ id(rep) + rep:block on agridat::john.alpha) and idh_das4
  # (~ idh(env):gen + env:rep on the dasilva4 data, environments E1 to E4),
  # ASReml-R 4.2.0.482.
  bank <- list(
    john = list(
      random = ~ id(rep) + rep:block,
      data = expand.grid(
        rep = factor(paste0("R", 1:3)),
        block = factor(paste0("B", 1:6)),
        plot = 1:2
      ),
      term = c("rep", "rep:block", "units!R")
    ),
    das4 = list(
      random = ~ idh(env):gen + env:rep,
      data = expand.grid(
        env = factor(paste0("E", 1:4)),
        gen = factor(paste0("G", 1:5)),
        rep = factor(1:3)
      ),
      term = c(
        "env:rep",
        "env:gen!env_E1",
        "env:gen!env_E2",
        "env:gen!env_E3",
        "env:gen!env_E4",
        "units!R"
      )
    )
  )
  for (nm in names(bank)) {
    b <- bank[[nm]]
    bd <- b$data
    bd$y <- seq_len(nrow(bd)) / 10
    bank_ir <- .fb_stan_cov_fill(
      fb_from_asreml(fixed = y ~ 1, random = b$random, data = bd),
      bd
    )
    components <- c(
      .fb_stan_component_names(
        bank_ir,
        .fb_stan_canonical_map(bank_ir, "(Intercept)"),
        NA_integer_
      ),
      "sigma"
    )
    expect_setequal(components, .ap_component_name(b$term))
  }
})

test_that("the standard deviation is the one brms's mapper names", {
  skip_if_not_installed("posterior")
  ir <- ai_ir(~ g + g:h, ai_data())
  local_mocked_bindings(
    .fb_brms_draws_matrix = function(x) {
      matrix(0, 1L, 1L, dimnames = list(NULL, "sd_g:h__Intercept"))
    }
  )
  expect_identical(
    unname(.mapper_brms_via_stan(list(brms = TRUE), ir)$map),
    "sd_g:h"
  )
})

test_that("the names check fails when the levels run with A fastest", {
  d <- ai_data()
  # Planted: the module's interaction factor built with g fastest.
  local_mocked_bindings(
    .fb_stan_interaction_factor = function(term, frame) {
      interaction(
        lapply(.fb_nested_vars(term), function(v) factor(frame[[v]])),
        drop = TRUE,
        sep = ":"
      )
    }
  )
  ir <- ai_ir(~ g + g:h, d)
  expect_false(identical(
    .fb_inla_index_specs(ir, d)[["g_h_id"]]$levels,
    ir$random_terms[[2L]]$stan_levels
  ))
})


# Prior slot and read-back -------------------------------------------------------

test_that("the default prior puts a half-normal on the A:B standard deviation", {
  d <- ai_data()
  ir <- ai_ir(~ g + g:h, d)
  expect_true("g:h" %in% .fb_default_prior_targets(ir)$shared)
  ir$priors <- .default_half_normal_prior(
    data = d,
    response = "y",
    family = "gaussian",
    link = "identity",
    random_groups = .fb_default_prior_targets(ir)$shared
  )
  scale <- attr(ir$priors, "fb_prior_default_scale")
  slots <- .fb_stan_ir_prior_slots(ir)
  row <- slots[slots$parameter == "sd_2", ]
  expect_identical(row$target_key, "g:h")
  expect_identical(row$structure, "nested")
  expect_identical(row$distribution, "fb_half_normal")
  expect_identical(row$scale, scale)

  program <- .fb_emit_stan(ir)
  readback <- .fb_stan_prior_readback(program)
  expect_identical(
    readback$statement[readback$parameter == "sd_2"],
    sprintf("target += fb_half_normal_lpdf(sd_2 | %s);", .fmt_num(scale))
  )
  manifest <- .fb_manifest_stan(ir, program)
  expect_true(manifest$readback_complete)
  expect_identical(
    manifest$slots$input_id,
    c(NA, "sigma:sigma", "sd:g", "sd:g:h")
  )
  # A program that drops the A:B prior fails the read-back.
  dropped <- program[
    !grepl("fb_half_normal_lpdf(sd_2 |", program, fixed = TRUE)
  ]
  expect_false(.fb_manifest_stan(ir, dropped)$readback_complete)
  # An fb_prior() with no prior on g:h is refused by name.
  ir$priors <- fb_prior(
    sigma ~ half_normal(1),
    sd(group = "g") ~ half_normal(1)
  )
  err <- ai_refusal(.fb_emit_stan(ir))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "no stated prior (g:h)", fixed = TRUE)
})


# stanc and the point-value gate ---------------------------------------------------

test_that("the A:B program matches the dense reference, and the gate catches defects", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- ai_data()
  ir <- ai_ir(~ g + g:h, d)
  program <- .fb_emit_stan(ir)
  gate <- ai_gate(program, ir, d)
  expect_length(gate$native, 20L)
  expect_true(all(is.finite(gate$reference)))
  expect_lt(gate$max_relative, 1e-8)

  # Planted: the rows grouped by h alone, as if g:h were h.
  by_h <- ai_gate(program, ir, d, edit_data = function(sd) {
    sd$idx_2 <- as.integer(d$h)
    sd
  })
  # Planted: the effects scaled by a variance.
  variance <- sub(
    "fb_id_effects(z_2, sd_2)",
    "fb_id_effects(z_2, square(sd_2))",
    program,
    fixed = TRUE
  )
  expect_false(identical(variance, as.vector(program)))
  by_variance <- ai_gate(variance, ir, d)
  # Planted: the module's interaction factor built with g fastest. The
  # reference orders the cells from the model, not from the module's factor.
  local_mocked_bindings(
    .fb_stan_interaction_factor = function(term, frame) {
      interaction(
        lapply(.fb_nested_vars(term), function(v) factor(frame[[v]])),
        drop = TRUE,
        sep = ":"
      )
    }
  )
  by_order <- ai_gate(program, .fb_stan_cov_fill(ir, d), d)
  message(sprintf(
    "A:B: gate %.3g; planted defects: grouped by h %.3g, variance %.3g, g fastest %.3g",
    gate$max_relative,
    by_h$max_relative,
    by_variance$max_relative,
    by_order$max_relative
  ))
  expect_gt(by_h$max_relative, 1e-8)
  expect_gt(by_variance$max_relative, 1e-8)
  expect_gt(by_order$max_relative, 1e-8)
})


# A live fit ---------------------------------------------------------------------

test_that("agridat::john.alpha fits rep + rep:block and names its draws", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.stan_cache_dir = withr::local_tempdir(),
    flexyBayes.silence_default_prior_note = TRUE
  )
  d <- agridat::john.alpha
  fit <- flexybayes(
    yield ~ gen,
    random = ~ rep + rep:block,
    data = d,
    backend = "stan",
    chains = 2L,
    warmup = 500L,
    n_samples = 500L,
    seed = 20261121L,
    control = list(adapt_delta = 0.99),
    verbose = FALSE
  )
  expect_s3_class(fit, "flexybayes_stan")
  expect_true(fit$extras$manifest$readback_complete)
  draws <- posterior::as_draws_matrix(posterior::as_draws(fit))
  cells <- levels(interaction(
    d$rep,
    d$block,
    drop = TRUE,
    lex.order = TRUE,
    sep = ":"
  ))
  expect_length(cells, 18L)
  expect_true(all(
    c("sigma", "sd_rep", "sd_rep:block", sprintf("r_rep:block[%s]", cells)) %in%
      colnames(draws)
  ))
  expect_identical(ranef(fit)[["rep:block"]]$level, cells)
  # ASReml's REML estimate of the rep:block variance in the bank's id_john
  # fit is 0.06195183. The posterior median of its SD is within a factor of
  # 1.6 of the square root.
  ratio <- stats::median(draws[, "sd_rep:block"]) / sqrt(0.06195183)
  expect_gt(ratio, 1 / 1.6)
  expect_lt(ratio, 1.6)
})
