# Simulation-based calibration of the native Stan nodes (helper-sbc.R): the
# harness's own parts, engine-free, and a small live run in the long tier
# that must find the true program uniform and a planted prior defect
# flagged. The full runs and their pass line are tools/sbc_native.R and
# PROTOCOL_2.5_sbc.md.

# Engine-free -----------------------------------------------------------------

test_that("the SBC simulator draws every node from the program's prior slots", {
  skip_on_cran()
  config <- sbc_native_configs()$scalar
  sim <- .fb_with_seed(1L, sbc_simulate(config))
  expect_named(
    sim$values,
    c("b[1]", "b[2]", "sd_1", sprintf("u_1[%d]", 1:8), "sigma")
  )
  expect_identical(
    sim$rank,
    c("b[1]", "b[2]", "sd_1", "u_1[1]", "u_1[2]", "sigma")
  )
  expect_length(sim$y, 16L)
  expect_true(all(sim$values[c("sd_1", "sigma")] > 0))

  # The SDs follow lognormal(0, 0.5): the log of many draws has SD near 0.5.
  draws <- .fb_with_seed(2L, {
    vapply(
      seq_len(1000L),
      function(s) {
        sbc_simulate(config)$values[["sd_1"]]
      },
      numeric(1)
    )
  })
  expect_equal(stats::sd(log(draws)), 0.5, tolerance = 0.05)
})

test_that("a flat prior, or a module with no simulator, is refused by name", {
  configs <- sbc_native_configs()
  flat <- configs$half_normal
  flat$slots <- .fb_stan_ir_prior_slots(flat$ir)
  expect_error(sbc_simulate(flat), "No SBC sampler for the flat prior on b")
  expect_error(sbc_node("no_such_module"), "sbc_node_no_such_module")
})

test_that("a planted defect changes one prior statement, or is refused", {
  config <- sbc_native_configs()$scalar
  program <- sbc_program(config)
  planted <- sbc_plant_scale(program, "sd_1", 0.25)
  changed <- which(planted != program)
  expect_length(changed, 1L)
  expect_identical(
    planted[[changed]],
    "  target += lognormal_lpdf(sd_1 | 0, 0.125);"
  )
  expect_error(sbc_plant_scale(program, "sd_9", 0.5), "Found 0 prior")
})

test_that("the half-normal configuration states a proper prior on b", {
  config <- sbc_native_configs()$half_normal
  program <- sbc_program(config)
  expect_length(grep("normal_lpdf(b | 0, 1);", program, fixed = TRUE), 1L)
  expect_length(
    grep("fb_half_normal_lpdf(sd_1 | 1);", program, fixed = TRUE),
    1L
  )
})

test_that("the uniformity test passes uniform ranks and flags skewed ones", {
  set.seed(1L)
  uniform <- data.frame(sim = 1:500, a = sample(0:99, 500L, replace = TRUE))
  skewed <- data.frame(sim = 1:500, a = pmin(99, rbinom(500L, 99, 0.55)))
  ok <- sbc_uniformity(uniform, draws_kept = 99L)
  bad <- sbc_uniformity(skewed, draws_kept = 99L)
  expect_false(ok$flagged)
  expect_true(bad$flagged)
  expect_equal(ok$threshold, 0.01)
})


# Live, long tier ---------------------------------------------------------------

test_that("SBC finds the native program uniform and a planted prior defect", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  config <- sbc_native_configs()$scalar
  out <- withr::local_tempdir()

  true_ranks <- sbc_run(
    config,
    S = 100L,
    dir = file.path(out, "true"),
    verbose = FALSE
  )
  planted_ranks <- sbc_run(
    config,
    S = 100L,
    dir = file.path(out, "planted"),
    plant = function(p) sbc_plant_scale(p, "sd_1", 0.25),
    verbose = FALSE
  )
  truth <- sbc_uniformity(true_ranks, config$draws_kept)
  planted <- sbc_uniformity(planted_ranks, config$draws_kept)
  expect_identical(nrow(truth), 7L)
  expect_false(any(truth$flagged))
  expect_true(any(planted$flagged))
})


# Block priors (E1 step 6) ------------------------------------------------------
#
# Engine-free: the block configurations build, every slot has a sampler,
# the fixed part and the budget-set SDs are drawn and ranked, and each
# planted defect changes one prior statement. Long tier: each of the five
# configurations is uniform, and its planted defect is flagged (plan
# section 3, ruling D5 (a)).

test_that("the block SBC simulator draws the fixed part and ranks its hyperparameters", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  configs <- sbc_block_configs()
  expect_named(
    configs,
    c(
      "ridge_reml",
      "group_ridge",
      "horseshoe",
      "r2d2m2_dirichlet",
      "r2d2m2_logistic"
    )
  )
  expected <- list(
    ridge_reml = "sb_1",
    group_ridge = c("sb_1[1]", "sb_1[2]"),
    horseshoe = c("hs_local_1[1]", "hs_global_1", "hs_slab_1"),
    r2d2m2_dirichlet = c("r2d2_R2_1", "sd_1", sprintf("sd_2[%d]", 1:4)),
    r2d2m2_logistic = c("r2d2_R2_1", "sd_1", sprintf("sd_2[%d]", 1:4))
  )
  for (name in names(configs)) {
    sim <- .fb_with_seed(3L, sbc_simulate(configs[[name]]))
    expect_true(all(sprintf("b[%d]", 1:4) %in% sim$rank), label = name)
    expect_true(all(expected[[name]] %in% sim$rank), label = name)
    expect_true("sigma" %in% sim$rank, label = name)
    expect_false(anyDuplicated(names(sim$values)) > 0L, label = name)
    expect_length(sim$y, 40L)
    expect_true(all(is.finite(sim$values)), label = name)
  }
})

test_that("under r2d2m2() the simulated SDs are the budget's shares, with C from lme4", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  config <- sbc_block_configs()$r2d2m2_dirichlet
  d <- config$design$data
  # The id() term has C = 1; the diag(f):g term has C_e = n_e / N.
  expect_equal(sbc_scale_oracle(config$ir, 1L, d), 1, tolerance = 1e-12)
  expect_equal(
    sbc_scale_oracle(config$ir, 2L, d),
    c(4, 8, 12, 16) / 40,
    tolerance = 1e-12
  )
  # With sigma, R2 and the shares known, each SD is sigma sqrt(phi tau2 / C):
  # over many draws, sd_2[e]^2 * C_e / sigma^2 sums with the block's and
  # sd_1's to tau2 = R2 / (1 - R2).
  sims <- .fb_with_seed(4L, lapply(1:50, function(s) sbc_simulate(config)))
  for (sim in sims) {
    v <- sim$values
    tau2 <- v[["r2d2_R2_1"]] / (1 - v[["r2d2_R2_1"]])
    random <- (v[["sd_1"]]^2 *
      1 +
      sum(v[sprintf("sd_2[%d]", 1:4)]^2 * c(4, 8, 12, 16) / 40)) /
      v[["sigma"]]^2
    expect_lte(random, tau2 * (1 + 1e-10))
  }
})

test_that("each block configuration's planted defect changes one prior statement", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  configs <- sbc_block_configs()
  plants <- sbc_block_plants()
  expect_identical(names(plants), names(configs))
  for (name in names(configs)) {
    program <- sbc_program(configs[[name]])
    planted <- plants[[name]](program)
    expect_length(which(planted != program), 1L)
  }
})

test_that("SBC finds each block-prior program uniform and its planted defect", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("lme4")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  configs <- sbc_block_configs()
  plants <- sbc_block_plants()
  out <- withr::local_tempdir()
  # S = 400 under r2d2m2(): at S = 100 neither planted R2 prior was flagged
  # (p = 0.19 and 0.0018 against 0.000625); at S = 400 both are (2e-6 and
  # 9e-11) and both true programs are not (tools/sbc_native.R, 2026-11-27).
  sims <- function(name) if (startsWith(name, "r2d2m2")) 400L else 100L
  for (name in names(configs)) {
    config <- configs[[name]]
    true_ranks <- sbc_run(
      config,
      S = sims(name),
      dir = file.path(out, name, "true"),
      verbose = FALSE
    )
    planted_ranks <- sbc_run(
      config,
      S = sims(name),
      dir = file.path(out, name, "planted"),
      plant = plants[[name]],
      verbose = FALSE
    )
    expect_false(
      any(sbc_uniformity(true_ranks, config$draws_kept)$flagged),
      label = name
    )
    expect_true(
      any(sbc_uniformity(planted_ranks, config$draws_kept)$flagged),
      label = name
    )
  }
})
