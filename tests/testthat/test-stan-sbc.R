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
