# The separable AR1 x AR1 residual with no nugget on the native Stan route
# (R/stan_separable.R): V = D (A1 (x) A2) D on each section's complete grid,
# with the plots that have no row sampled as parameters. The module is held
# to the point-value gate (the program's log density against a dense R
# reference built with kronecker() and chol(), at 20 points within 1e-8
# relative) on grids with missing plots, and shown to fail it on planted
# defects.

sp_data <- function(seed = 20261120L) {
  withr::with_seed(seed, {
    # A 5 x 4 grid, so a transposed grid changes the density, with three
    # plots missing and the rows shuffled.
    d <- expand.grid(
      col = factor(c(3, 1, 4, 2)),
      row = factor(1:5)
    )
    d <- d[c("col", "row")]
    d$rep <- factor(ifelse(as.integer(d$row) <= 2L, "r1", "r2"))
    d <- d[-c(2L, 9L, 17L), ]
    d <- d[sample.int(nrow(d)), ]
    d$x <- stats::rnorm(nrow(d))
    d$y <- 2 + 0.3 * d$x + stats::rnorm(nrow(d))
  })
  rownames(d) <- NULL
  d
}

sp_ir <- function(d, residual = ~ ar1(col):ar1(row), prior = NULL) {
  ir <- fb_from_asreml(
    fixed = y ~ x,
    random = ~rep,
    residual = residual,
    data = d
  )
  if (is.null(prior)) {
    ir$priors$fixed_sd <- 7.5
    ir$priors$vc_sd <- 0.6
  } else {
    ir$priors <- prior
  }
  .fb_stan_cov_fill(ir, d)
}

# The program's log density and the reference at n points, with the largest
# relative difference.
sp_gate <- function(program, ir, d, n = 20L) {
  model <- .fb_stan_compile(program, model_methods = TRUE)
  fit <- .fb_stan_sample(
    model,
    .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)),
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
    vapply(p$layout, function(par) as.integer(par$size), integer(1))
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


# Engine-free -----------------------------------------------------------------

test_that("the residual field owns the likelihood and the family has no sigma", {
  d <- sp_data()
  ir <- sp_ir(d)
  expect_identical(.fb_stan_term_module_ids(ir), c("id", "ar1_separable"))
  program <- .fb_emit_stan(ir)
  expect_true("ar1_separable" %in% attr(program, "modules"))
  lines <- trimws(as.character(program))
  for (block in c("data", "parameters", "model")) {
    expect_false(
      any(grepl("sigma", .fb_stan_block(lines, block), fixed = TRUE)),
      label = block
    )
  }
  expect_false(any(grepl("fb_gaussian_lpdf(y", program, fixed = TRUE)))
  expect_length(grep("fb_ar1_separable_lpdf(", program, fixed = TRUE), 2L)
  expect_true("  vector[M_2] miss_2;" %in% program)
  slots <- .fb_stan_ir_prior_slots(ir)
  expect_false("sigma" %in% slots$parameter)
  expect_identical(
    slots$distribution[slots$parameter %in% c("rho_2", "rho2_2")],
    c("fb_uniform", "fb_uniform")
  )
  expect_true(.fb_manifest_stan(ir, program)$readback_complete)
  readback <- .fb_stan_prior_readback(program)
  expect_setequal(readback$parameter, c("b", "sd_1", "sd_2", "rho_2", "rho2_2"))
})

test_that("each row reads its plot, and the missing plots are listed in order", {
  d <- sp_data()
  ir <- sp_ir(d)
  data <- .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))
  # col (first factor) has levels 1:4, row 1:5; row runs fastest.
  expect_identical(data$R1_2, as.array(4L))
  expect_identical(data$R2_2, as.array(5L))
  expect_identical(data$T_2, 20L)
  expect_identical(
    data$cell_2,
    (as.integer(d$col) - 1L) * 5L + as.integer(d$row)
  )
  expect_identical(data$M_2, 3L)
  expect_identical(
    data$miss_cell_2,
    as.array(setdiff(1:20, data$cell_2))
  )
  expect_true(all(diff(data$miss_cell_2) > 0L))
  expect_identical(data$S_2, 1L)
})

test_that("the field's draws carry the INLA route's names and ASReml's terms", {
  d <- sp_data()
  ir <- sp_ir(d)
  map <- .fb_stan_canonical_map(ir, c("(Intercept)", "x"))
  expect_identical(
    map[c("sd_2[1]", "rho_2[1]", "rho2_2[1]")],
    c(`sd_2[1]` = "sd_spatial", `rho_2[1]` = "rho_col", `rho2_2[1]` = "rho_row")
  )
  expect_false(any(c("sigma", "miss_2[1]") %in% names(map)))
  # ASReml's components of residual ~ ar1(colf):ar1(rowf) (bank fit id_serp)
  # are colf:rowf!R, the field variance, and colf:rowf!colf!cor and
  # colf:rowf!rowf!cor, the correlation along each factor.
  asreml <- c(
    "colf:rowf!R" = "sd_spatial",
    "colf:rowf!colf!cor" = "rho_colf",
    "colf:rowf!rowf!cor" = "rho_rowf"
  )
  d2 <- d
  names(d2)[match(c("col", "row"), names(d2))] <- c("colf", "rowf")
  ir2 <- sp_ir(d2, residual = ~ ar1(colf):ar1(rowf))
  stated <- .fb_stan_component_names(
    ir2,
    .fb_stan_canonical_map(ir2, c("(Intercept)", "x")),
    NA_integer_
  )
  expect_setequal(stated, c("sd_rep", unname(asreml)))
})

test_that("a plot observed twice or a missing grid value is refused by name", {
  d <- sp_data()
  ir <- sp_ir(d)
  twice <- rbind(d, d[1L, ])
  err <- tryCatch(
    .fb_stan_data(ir, twice, .fb_to_fixed_only_formula(ir)),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "two observations on one plot")
  gap <- d
  gap$row[[3L]] <- NA
  err <- tryCatch(
    .fb_stan_data(ir, gap, .fb_to_fixed_only_formula(ir)),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "ar1(col):ar1(row)", fixed = TRUE)
})

test_that("a sigma prior, or a second marginal term, is refused by name", {
  d <- sp_data()
  ir <- sp_ir(
    d,
    prior = fb_prior(
      sigma ~ half_normal(1),
      sd(group = "rep") ~ half_normal(1),
      sd(group = "spatial") ~ half_normal(1)
    )
  )
  err <- tryCatch(.fb_emit_stan(ir), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "the prior on sigma:sigma", fixed = TRUE)

  ir <- sp_ir(d)
  modules <- .fb_stan_modules()
  modules$id$marginal <- TRUE
  local_mocked_bindings(.fb_stan_modules = function() modules)
  err <- tryCatch(.fb_stan_lowering_plan(ir), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "two terms whose effects", fixed = TRUE)
})

test_that("the closed form is the dense density on a complete grid", {
  # log|A_n(rho)| = (n - 1) log(1 - rho^2), and the tridiagonal precision
  # is the inverse of rho^|i - j|.
  A <- .fb_stan_reference_ar1(0.6, 5L)
  expect_equal(
    as.numeric(determinant(A)$modulus),
    4 * log(1 - 0.36),
    tolerance = 1e-12
  )
  Q <- diag(c(1, rep(1 + 0.36, 3L), 1))
  Q[cbind(1:4, 2:5)] <- -0.6
  Q[cbind(2:5, 1:4)] <- -0.6
  expect_equal(solve(A), Q / (1 - 0.36), tolerance = 1e-12)
})


# The gate --------------------------------------------------------------------

sp_plants <- list(
  log_det = c(
    "                 + n2 * (n1 - 1) * log1m(square(rho1))",
    "                 + 0"
  ),
  transposed = c(
    "| rep_vector(sd_2[s], R1_2[s]), rep_vector(1, R2_2[s]), rho_2[s], rho2_2[s]);",
    "| rep_vector(sd_2[s], R1_2[s]), rep_vector(1, R2_2[s]), rho2_2[s], rho_2[s]);"
  )
)

test_that("point-value gate and planted defects: AR1 x AR1 residual", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- sp_data()
  ir <- sp_ir(d)
  program <- .fb_emit_stan(ir)
  gate <- sp_gate(program, ir, d)
  expect_length(gate$native, 20L)
  expect_true(all(is.finite(gate$reference)))
  expect_lt(gate$max_relative, 1e-8)
  for (name in names(sp_plants)) {
    plant <- sp_plants[[name]]
    planted <- sub(plant[[1L]], plant[[2L]], program, fixed = TRUE)
    expect_false(identical(planted, as.vector(program)), label = name)
    defect <- sp_gate(planted, ir, d)
    message(sprintf(
      "AR1 x AR1 residual: gate %.3g, planted %s %.3g",
      gate$max_relative,
      name,
      defect$max_relative
    ))
    expect_gt(defect$max_relative, 1e-8, label = name)
  }
})

test_that("the residual gate holds under an fb_prior() on the field SD", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- sp_data()
  ir <- sp_ir(
    d,
    prior = fb_prior(
      sd(group = "rep") ~ half_normal(1.7),
      sd(group = "spatial") ~ half_normal(0.9)
    )
  )
  program <- .fb_emit_stan(ir)
  expect_lt(sp_gate(program, ir, d)$max_relative, 1e-8)
})


# Fit surface -----------------------------------------------------------------

test_that("an AR1 x AR1 residual fit reports the field and no sigma", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  ar1 <- function(r, n) r^abs(outer(seq_len(n), seq_len(n), "-"))
  truth <- c(sd_spatial = 2, rho_col = 0.3, rho_row = 0.8)
  d <- withr::with_seed(20261122L, {
    n_col <- 10L
    n_row <- 12L
    e <- t(chol(ar1(0.8, n_row))) %*%
      matrix(stats::rnorm(n_row * n_col), n_row) %*%
      chol(ar1(0.3, n_col))
    d <- expand.grid(row = factor(seq_len(n_row)), col = factor(seq_len(n_col)))
    d$y <- 10 + 2 * as.vector(e)
    d[-c(5L, 40L, 77L), ]
  })
  started <- proc.time()[["elapsed"]]
  fit <- suppressMessages(flexybayes(
    fixed = y ~ 1,
    residual = ~ ar1(col):ar1(row),
    data = d,
    backend = "stan",
    prior_vc_sd = 1,
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    seed = 7L,
    na_action = "omit",
    verbose = FALSE
  ))
  message(sprintf(
    "AR1 x AR1 residual fit: %.1f s",
    proc.time()[["elapsed"]] - started
  ))
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, names(truth))
  expect_identical(summary(fit)$varcomp$component, names(truth))
  expect_identical(ranef(fit), list())
  expect_true(all(prior_summary(fit)$slots$readback_agrees))
  expect_true(fit$extras$manifest$readback_complete)
  expect_length(stats::fitted(fit), nrow(d))
  med <- stats::setNames(attr(vc, "posterior_median"), vc$component)
  gap <- abs(med[names(truth)] - truth)
  gap[["sd_spatial"]] <- abs(log(med[["sd_spatial"]] / truth[["sd_spatial"]]))
  lim <- c(log(1.6), 0.35, 0.35)
  expect_true(all(gap < lim), label = paste(round(gap, 2), collapse = " "))

  # Planted: the two correlations named after each other's factor.
  named <- .fb_stan_sep_draw_names
  swapped <- function(ir, i) {
    out <- named(ir, i)
    out$parameters[2:3] <- out$parameters[3:2]
    out
  }
  local_mocked_bindings(.fb_stan_sep_draw_names = swapped)
  draws <- posterior::as_draws_matrix(.fb_stan_canonical_draws(fit))
  med <- apply(unclass(draws[, names(truth)]), 2L, stats::median)
  expect_false(all(abs(med[2:3] - truth[2:3]) < 0.35))
})
