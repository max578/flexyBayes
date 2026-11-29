# Levels of a known matrix with no records on the native Stan route
# (R/stan_vm.R, R/stan_kronecker.R, R/dispatch.R): vm(g, K) and the inner
# vm() of a composed term keep an effect for every level K names, the data's
# levels first and K's others after them, and say so once; the fit names
# those effects; and a missing response on a model only this route fits is
# not sent to INLA. Before 0.21.1 the levels came from the data alone, so a
# level of K without rows lost its effect, silently.

# Eight cultivars in two families of four, related 0.5 within a family;
# c4 and c8 have no rows, while g keeps all eight as factor levels.
uv_data <- function() {
  lev <- sprintf("c%d", 1:8)
  K <- kronecker(diag(2), matrix(0.5, 4, 4)) + diag(0.5, 8)
  dimnames(K) <- list(lev, lev)
  withr::with_seed(20261128L, {
    d <- expand.grid(g = lev, rep = 1:10, stringsAsFactors = FALSE)
    d$x1 <- stats::rnorm(nrow(d))
    d$x2 <- stats::rnorm(nrow(d))
    d$y <- 1 + 0.5 * d$x1 - 0.3 * d$x2 + stats::rnorm(nrow(d), sd = 0.3)
  })
  d$g <- factor(d$g, levels = lev)
  list(data = d[!d$g %in% c("c4", "c8"), ], K = K, lev = lev)
}

uv_ir <- function(random, sim, fixed = y ~ x1 + x2, data = sim$data) {
  ir <- fb_from_asreml(fixed = fixed, random = random, data = data)
  ir$priors$fixed_sd <- 7.5
  ir$priors$vc_sd <- 0.6
  .fb_stan_prepare(ir, data, list(K = sim$K))
}

test_that("vm(g, K) keeps an effect for each level of K without records", {
  skip_on_cran()
  sim <- uv_data()
  ir <- uv_ir(~ vm(g, K), sim)
  term <- ir$random_terms[[1L]]
  recorded <- c("c1", "c2", "c3", "c5", "c6", "c7")
  expect_identical(term$var_levels, c(recorded, "c4", "c8"))
  expect_identical(term$var_n, 8L)
  expect_identical(
    term$stan_K,
    sim$K[term$var_levels, term$var_levels]
  )
  sd <- .fb_stan_data(ir, sim$data, y ~ x1 + x2)
  expect_identical(sd$J_1, 8L)
  expect_identical(term$var_levels[sd$idx_1], as.character(sim$data$g))
  expect_identical(
    names(.fb_stan_vm_draw_names(ir, 1L)$effects),
    sprintf("u_1[%d]", 1:8)
  )
})

test_that("a K naming exactly the data's levels keeps the data's order", {
  skip_on_cran()
  sim <- uv_data()
  sim$K <- sim$K[c("c7", "c1", "c5", "c2", "c6", "c3"), ]
  sim$K <- sim$K[, rownames(sim$K)]
  ir <- uv_ir(~ vm(g, K), sim)
  expect_identical(
    ir$random_terms[[1L]]$var_levels,
    c("c1", "c2", "c3", "c5", "c6", "c7")
  )
})

test_that("the inner vm() of a composed term keeps K's levels too", {
  skip_on_cran()
  sim <- uv_data()
  ir <- uv_ir(
    ~ str(~ g:x1 + g:x2, ~ us(2):vm(g, K)),
    sim,
    fixed = y ~ 0 + x1 + x2
  )
  term <- ir$random_terms[[1L]]
  expect_identical(
    term$stan_inner_levels,
    c("c1", "c2", "c3", "c5", "c6", "c7", "c4", "c8")
  )
  expect_identical(
    term$stan_K,
    sim$K[term$stan_inner_levels, term$stan_inner_levels]
  )
})

test_that("the levels without records are named once, and only when there are any", {
  skip_on_cran()
  sim <- uv_data()
  ir <- uv_ir(~ vm(g, K), sim)
  expect_message(
    .fb_stan_vm_note_unrecorded(ir, sim$data),
    "2 levels of K without records (c4, c8) keep an effect",
    fixed = TRUE
  )
  full <- sim
  full$K <- sim$K[c("c1", "c2", "c3", "c5", "c6", "c7"), ]
  full$K <- full$K[, rownames(full$K)]
  expect_silent(
    .fb_stan_vm_note_unrecorded(uv_ir(~ vm(g, K), full), sim$data)
  )
})

test_that("a missing response on a model only this route fits is not sent to INLA", {
  skip_on_cran()
  sim <- uv_data()
  d <- sim$data
  d$y[d$g == "c1"] <- NA_real_
  ir <- uv_ir(
    ~ str(~ g:x1 + g:x2, ~ us(2):vm(g, K)),
    sim,
    fixed = y ~ 0 + x1 + x2,
    data = d
  )
  expect_true(.fb_model_native_only(ir))
  err <- tryCatch(
    .fb_stan_data(ir, d, y ~ 0 + x1 + x2),
    error = function(e) e
  )
  expect_s3_class(err, "flexybayes_refusal")
  expect_no_match(conditionMessage(err), "inla", fixed = TRUE)
  expect_match(conditionMessage(err), "No other engine fits this model")
  # A model INLA fits keeps the pointer.
  ir_vm <- uv_ir(~ vm(g, K), sim, data = d)
  expect_false(.fb_model_native_only(ir_vm))
  err <- tryCatch(
    .fb_stan_data(ir_vm, d, y ~ x1 + x2),
    error = function(e) e
  )
  expect_match(conditionMessage(err), "backend = \"inla\"", fixed = TRUE)
})

test_that("a native fit names the effects of K's levels without records", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  sim <- uv_data()
  expect_message(
    fit <- flexybayes(
      fixed = y ~ x1 + x2,
      random = ~ vm(g, K),
      data = sim$data,
      known_matrices = list(K = sim$K),
      backend = "stan",
      chains = 2L,
      warmup = 200L,
      n_samples = 200L,
      seed = 7L,
      verbose = FALSE
    ),
    "without records (c4, c8)",
    fixed = TRUE
  )
  effects <- grep(
    "^r_vm_g\\[",
    posterior::variables(posterior::as_draws_df(fit)),
    value = TRUE
  )
  expect_setequal(effects, sprintf("r_vm_g[%s]", sim$lev))
})
