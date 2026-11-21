# The names of a known-matrix term vm(g, K) (R/stan_vm.R,
# R/canonical_names.R): its standard deviation is sd_vm_<g> and its effects
# r_vm_<g>[<level>] on the native Stan route, INLA and brms, so that
# vm(g, K) + ide(g) reports two terms, the ide() term keeping sd_<g>.
# ped(g, A), the ASReml 3 spelling of vm(g, A), takes the same names on INLA
# and brms.
#
# Three oracles. ASReml-R's own component names for vm(gen, Kinv) + ide(gen),
# read from the unit 2.3 ASReml bank (ASReml-R 4.2.0.482, run
# 20261119_131843) and mapped by .ap_component_name()
# (helper-asreml-names.R). The INLA route's names for the same models. brms's
# names for a lone vm() term. Each name check is shown to fail when the
# module names the term after its group alone.

# A trial of n_gen genotypes in n_rep replicates. Each genotype's effect is a
# part with covariance sd_vm^2 K plus an independent part with standard
# deviation sd_ide.
.vn_data <- function(
  n_gen = 30L,
  n_rep = 3L,
  sd_vm = 1,
  sd_ide = 0.6,
  seed = 20261121L
) {
  withr::with_seed(seed, {
    lev <- sprintf("G%02d", seq_len(n_gen))
    M <- matrix(stats::rbinom(n_gen * 200L, 2L, 0.3), n_gen)
    W <- sweep(M, 2L, colMeans(M))
    K <- tcrossprod(W) / mean(diag(tcrossprod(W))) + diag(0.05, n_gen)
    dimnames(K) <- list(lev, lev)
    u <- sd_vm *
      drop(t(chol(K)) %*% stats::rnorm(n_gen)) +
      stats::rnorm(n_gen, sd = sd_ide)
    d <- data.frame(
      gen = factor(rep(lev, n_rep), levels = lev),
      rep = factor(rep(seq_len(n_rep), each = n_gen))
    )
    d$y <- 10 + u[as.integer(d$gen)] + stats::rnorm(nrow(d), sd = 0.5)
  })
  list(data = d, K = K)
}

# The IR of a model on the simulated trial, its vm terms filled.
.vn_ir <- function(random, sim) {
  ir <- fb_from_asreml(fixed = y ~ 1, random = random, data = sim$data)
  .fb_stan_vm_fill(.fb_stan_cov_fill(ir, sim$data), list(K = sim$K))
}

# The component names a native fit of the IR reports, in table order.
.vn_components <- function(ir) {
  map <- .fb_stan_canonical_map(ir, "(Intercept)")
  c(.fb_stan_component_names(ir, map, NA_integer_), "sigma")
}

.vn_fit_stan <- function(random, sim) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  suppressMessages(flexybayes(
    fixed = y ~ 1,
    random = random,
    data = sim$data,
    known_matrices = list(K = sim$K),
    backend = "stan",
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    seed = 11L,
    verbose = FALSE
  ))
}


# Names, without a fit ------------------------------------------------------

test_that("vm(g, K) names its draws sd_vm_<g> and r_vm_<g>[<level>] beside ide(g)", {
  sim <- .vn_data(n_gen = 5L)
  lev <- levels(sim$data$gen)
  ir <- .vn_ir(~ vm(gen, K) + ide(gen), sim)
  map <- .fb_stan_canonical_map(ir, "(Intercept)")
  expect_identical(unname(map[c("sd_1", "sd_2")]), c("sd_vm_gen", "sd_gen"))
  expect_identical(
    unname(map[sprintf("u_1[%d]", seq_along(lev))]),
    sprintf("r_vm_gen[%s]", lev)
  )
  expect_identical(
    unname(map[sprintf("u_2[%d]", seq_along(lev))]),
    sprintf("r_gen[%s]", lev)
  )
  expect_null(.fb_stan_fit_surface_check(ir))
  # A lone vm() term takes the same name.
  lone <- .vn_ir(~ vm(gen, K), sim)
  expect_identical(.vn_components(lone), c("sd_vm_gen", "sigma"))
  # Planted: the module names the term after its group alone.
  local_mocked_bindings(.fb_vm_group = function(var) var)
  expect_false(identical(.vn_components(lone), c("sd_vm_gen", "sigma")))
})

test_that("ASReml's vm(gen, Kinv) + ide(gen) components are the native route's, by name", {
  # rownames(fit$varcomp) and fit$varcomp$component of vm_ide_vmsim2 in the
  # bank: ~ rep + vm(gen, Kinv) + ide(gen), Kinv the inverse of K.
  term <- c("rep", "vm(gen, Kinv)", "ide(gen)", "units!R")
  component <- c(0.03695752, 0.47648888, 0.59329311, 1.33922027)
  expect_identical(
    .ap_component_name(term),
    c("sd_rep", "sd_vm_gen", "sd_gen", "sigma")
  )
  ir <- .vn_ir(~ rep + vm(gen, K) + ide(gen), .vn_data(n_gen = 5L))
  expect_setequal(.vn_components(ir), .ap_component_name(term))
  expect_equal(
    .ap_component_value(term, component),
    stats::setNames(sqrt(component), .ap_component_name(term))
  )
  # Planted: the module names the term after its group alone, and the two
  # standard deviations of gen meet on one name.
  local_mocked_bindings(.fb_vm_group = function(var) var)
  expect_false(setequal(.vn_components(ir), .ap_component_name(term)))
})

test_that("a composed vm(g, K) keeps the composer's names, and str() over it takes vm_<g>", {
  sim <- .vn_data(n_gen = 4L)
  sim$data$env <- factor(c("E1", "E2", "E1")[as.integer(sim$data$rep)])
  sim$data$x <- c(0, 1.5, 3)[as.integer(sim$data$rep)]
  # The composer names id(f):vm(g, K), vm(g, K):id(f) and us(f):vm(g, K)
  # by their written factors, never sd_<g>, and they keep those names.
  expect_identical(
    .vn_components(.vn_ir(~ id(env):vm(gen, K), sim)),
    c("sd_env:gen", "sigma")
  )
  expect_identical(
    .vn_components(.vn_ir(~ vm(gen, K):id(env), sim)),
    c("sd_gen:env", "sigma")
  )
  expect_identical(
    .vn_components(.vn_ir(~ us(env):vm(gen, K), sim)),
    c("sd_gen__envE1", "sd_gen__envE2", "cor_gen__envE1__envE2", "sigma")
  )
  # str() names its columns as the correlated slope (x | g) does, sd_<g> for
  # the column of the factor alone. Over an inner vm(g, K) the group is
  # vm_<g>, as for a lone vm(g, K).
  str_vm <- .vn_ir(~ str(~ gen + x:gen, ~ us(2):vm(gen, K)), sim)
  expect_identical(
    .vn_components(str_vm),
    c("sd_vm_gen", "sd_x_vm_gen", "cor_vm_gen__Intercept__x", "sigma")
  )
  effects <- unname(.fb_stan_canonical_map(str_vm, "(Intercept)"))
  expect_true(all(
    sprintf("r_vm_gen[%s,Intercept]", levels(sim$data$gen)) %in% effects
  ))
  expect_identical(
    .vn_components(.vn_ir(~ str(~ gen + x:gen, ~ us(2):id(gen)), sim)),
    c("sd_gen", "sd_x_gen", "cor_gen__Intercept__x", "sigma")
  )
  expect_null(.fb_stan_fit_surface_check(
    .vn_ir(~ str(~ gen + x:gen, ~ us(2):vm(gen, K)) + ide(gen), sim)
  ))
  # Planted: the str() term over vm(g, K) is named after its group alone.
  local_mocked_bindings(.fb_vm_group = function(var) var)
  expect_false("sd_vm_gen" %in% .vn_components(str_vm))
})

test_that("brms's standard deviation of vm(g, K) is reported as sd_vm_<g>", {
  draws <- matrix(
    c(0.8, 0.9, 1.1, 0.4, 0.5, 0.45),
    ncol = 2L,
    dimnames = list(NULL, c("sd_gen__Intercept", "sigma"))
  )
  sim <- .vn_data(n_gen = 5L)
  vm <- fb_from_asreml(fixed = y ~ 1, random = ~ vm(gen, K), data = sim$data)
  plain <- fb_from_asreml(fixed = y ~ 1, random = ~gen, data = sim$data)
  expect_identical(
    .brms_variance_comps(NULL, draws, vm)$component,
    c("sd_vm_gen", "sigma")
  )
  expect_identical(
    names(attr(.brms_variance_comps(NULL, draws, vm), "posterior_median")),
    c("sd_vm_gen", "sigma")
  )
  expect_identical(
    .brms_variance_comps(NULL, draws, plain)$component,
    c("sd_gen", "sigma")
  )
  expect_identical(
    .fb_brms_vm_sd_names(vm),
    c(sd_gen__Intercept = "sd_vm_gen")
  )
  expect_length(.fb_brms_vm_sd_names(plain), 0L)
})

test_that("ped(g, A) takes vm(g, A)'s names on INLA and brms", {
  # ped() is the ASReml 3 spelling of vm() and shares its carrier, so its
  # standard deviation is sd_vm_<g> and its block vm_<g> on every engine
  # that fits it.
  sim <- .vn_data(n_gen = 5L)
  lev <- levels(sim$data$gen)
  ped <- fb_from_asreml(fixed = y ~ 1, random = ~ ped(gen, K), data = sim$data)
  vm <- fb_from_asreml(fixed = y ~ 1, random = ~ vm(gen, K), data = sim$data)
  expect_identical(ped$random_terms[[1L]]$type, "ped")
  expect_identical(.fb_vm_vars(ped), "gen")
  # brms: sd_gen__Intercept is sd_vm_gen.
  draws <- matrix(
    c(0.8, 0.9, 1.1, 0.4, 0.5, 0.45),
    ncol = 2L,
    dimnames = list(NULL, c("sd_gen__Intercept", "sigma"))
  )
  expect_identical(
    .brms_variance_comps(NULL, draws, ped)$component,
    c("sd_vm_gen", "sigma")
  )
  expect_identical(
    .fb_brms_vm_sd_names(ped),
    c(sd_gen__Intercept = "sd_vm_gen")
  )
  # INLA: the precision of the index gen_id is sd_vm_gen, and the block of
  # effects over it is vm_gen, as for vm(gen, K).
  inla <- list(
    inla = list(
      summary.fixed = data.frame(mean = 0, row.names = "(Intercept)"),
      summary.hyperpar = data.frame(
        mean = c(1, 1),
        row.names = c(
          "Precision for the Gaussian observations",
          "Precision for gen_id"
        )
      )
    )
  )
  inla_names <- function(ir) {
    unname(.mapper_inla(inla, ir)$map[c(
      "Precision for gen_id",
      "Precision for the Gaussian observations"
    )])
  }
  expect_identical(inla_names(ped), c("sd_vm_gen", "sigma"))
  expect_identical(inla_names(ped), inla_names(vm))
  spec <- .fb_inla_index_specs(ped, sim$data)[["gen_id"]]
  expect_identical(spec$label, "vm_gen")
  expect_identical(spec$levels, lev)
  # Planted: the known-matrix terms are read as vm() alone, and ped() falls
  # back to the name of its group.
  local_mocked_bindings(
    .fb_vm_vars = function(ir) {
      vm <- Filter(
        function(t) identical(t$type, "vm"),
        ir$random_terms %||% list()
      )
      vapply(vm, `[[`, character(1L), "var")
    }
  )
  expect_false(identical(
    .brms_variance_comps(NULL, draws, ped)$component,
    c("sd_vm_gen", "sigma")
  ))
})


# Live fits ------------------------------------------------------------------

test_that("vm(gen, K) + ide(gen) fits on the native route under two names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  sim <- .vn_data()
  lev <- levels(sim$data$gen)
  fit <- .vn_fit_stan(~ vm(gen, K) + ide(gen), sim)
  rows <- c("sd_vm_gen", "sd_gen", "sigma")
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, rows)
  expect_true(all(vc$q2.5 > 0))
  s <- summary(fit)
  expect_identical(s$varcomp$component, rows)
  expect_false(anyNA(s$varcomp$prior))
  expect_identical(names(s$random), c("vm_gen", "gen"))
  expect_identical(s$random$vm_gen$level, lev)
  expect_identical(s$random$gen$level, lev)
  expect_identical(ranef(fit), s$random)
  variables <- posterior::variables(posterior::as_draws(fit))
  expect_true(all(
    c(
      rows,
      sprintf("r_vm_gen[%s]", lev),
      sprintf("r_gen[%s]", lev)
    ) %in%
      variables
  ))
  dm <- posterior::as_draws_matrix(fit)
  expect_false(isTRUE(all.equal(
    as.numeric(dm[, "sd_vm_gen"]),
    as.numeric(dm[, "sd_gen"])
  )))
  expect_true(all(prior_summary(fit)$slots$readback_agrees))
  expect_true(fit$extras$manifest$readback_complete)
})

test_that("INLA and the native route name vm(gen, K) sd_vm_gen and pair on it", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.inla_threads = "1:1",
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_weak_identification_warning = TRUE
  )
  sim <- .vn_data()
  lev <- levels(sim$data$gen)
  Q <- solve(sim$K)
  inla_fit <- function(random) {
    suppressMessages(flexybayes(
      fixed = y ~ 1,
      random = random,
      data = sim$data,
      known_matrices = list(Q = Q),
      backend = "inla",
      verbose = FALSE
    ))
  }
  native <- .vn_fit_stan(~ vm(gen, K), sim)
  inla <- inla_fit(~ vm(gen, cov = fb_cov(Q, type = "precision")))
  for (fit in list(native, inla)) {
    expect_setequal(
      fit$extras$variance_comps$component,
      c("sd_vm_gen", "sigma")
    )
    expect_identical(names(ranef(fit)), "vm_gen")
    expect_identical(ranef(fit)$vm_gen$level, lev)
  }
  # The two engines' draws meet on sd_vm_gen, and it is the same quantity:
  # the posterior medians agree within 10%.
  med <- vapply(
    list(native, inla),
    function(fit) {
      stats::median(posterior::as_draws_matrix(fit)[, "sd_vm_gen"])
    },
    numeric(1L)
  )
  expect_lt(abs(log(med[[1L]] / med[[2L]])), log(1.1))
  # vm(gen) + ide(gen): INLA reports the native route's names.
  both <- inla_fit(~ vm(gen, cov = fb_cov(Q, type = "precision")) + ide(gen))
  expect_setequal(
    both$extras$variance_comps$component,
    .vn_components(.vn_ir(~ vm(gen, K) + ide(gen), sim))
  )
  expect_identical(names(ranef(both)), c("vm_gen", "gen"))
})

test_that("brms names a lone vm(gen, K) sd_vm_gen and its effects vm_gen", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_if_not_long_tier()
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  sim <- .vn_data(n_gen = 15L)
  fit <- suppressWarnings(suppressMessages(flexybayes(
    fixed = y ~ 1,
    random = ~ vm(gen, K),
    data = sim$data,
    known_matrices = list(K = sim$K),
    backend = "brms",
    chains = 1L,
    warmup = 200L,
    n_samples = 200L,
    seed = 3L,
    verbose = FALSE,
    mcmc_verbose = FALSE
  )))
  expect_setequal(fit$extras$variance_comps$component, c("sd_vm_gen", "sigma"))
  expect_identical(names(ranef(fit)), "vm_gen")
  expect_identical(ranef(fit)$vm_gen$level, levels(sim$data$gen))
  expect_true("sd_vm_gen" %in% unname(canonical_names(fit)$map))
  expect_false(anyNA(summary(fit)$varcomp$prior))
  expect_false("engine default" %in% summary(fit)$varcomp$prior)
})
