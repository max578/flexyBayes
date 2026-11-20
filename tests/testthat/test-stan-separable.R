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


# dsum(~ ar1(r):ar1(c) | s) -----------------------------------------------------

# Two sections of unequal grids: s1 the 5 x 4 grid of sp_data() with three
# plots missing, s2 a 3 x 4 grid on columns 2 to 4 with one plot missing.
sp_sections <- function() {
  d1 <- sp_data()
  d1$sec <- "s1"
  d2 <- withr::with_seed(20261123L, {
    d <- expand.grid(col = factor(c(2, 3, 4)), row = factor(1:4))
    d$rep <- factor(ifelse(as.integer(d$row) <= 2L, "r1", "r2"))
    d <- d[-5L, ]
    d$x <- stats::rnorm(nrow(d))
    d$y <- 1 + stats::rnorm(nrow(d), sd = 2)
    d
  })
  d2$sec <- "s2"
  d <- rbind(d1, d2[names(d1)])
  d$sec <- factor(d$sec, levels = c("s2", "s1"))
  d$col <- factor(as.character(d$col), levels = c("3", "1", "4", "2"))
  d
}

test_that("dsum(ar1:ar1 | s) is one field per section, 3 parameters each", {
  d <- sp_sections()
  ir <- sp_ir(d, residual = ~ dsum(~ ar1(col):ar1(row) | sec))
  expect_identical(.fb_stan_term_module_ids(ir), c("id", "ar1_separable"))
  data <- .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))
  # Sections in the level order of sec (s2 first); each grid holds the
  # levels present in its section, in the factor's level order.
  expect_identical(data$G_2, 2L)
  expect_identical(data$R1_2, as.array(c(3L, 4L)))
  expect_identical(data$R2_2, as.array(c(4L, 5L)))
  expect_identical(data$off_2, as.array(c(0L, 12L)))
  expect_identical(data$T_2, 32L)
  expect_identical(data$M_2, 4L)
  expect_identical(data$S_2, 2L)
  s2 <- d$sec == "s2"
  first <- c("3", "4", "2")
  expect_identical(
    data$cell_2[s2],
    (match(as.character(d$col[s2]), first) - 1L) *
      4L +
      as.integer(as.character(d$row[s2]))
  )
  map <- .fb_stan_canonical_map(ir, c("(Intercept)", "x"))
  expect_identical(
    unname(map[grep("^(sd|rho|rho2)_2\\[", names(map))]),
    c(
      "sd_spatial__secs2",
      "rho_col__secs2",
      "rho_row__secs2",
      "sd_spatial__secs1",
      "rho_col__secs1",
      "rho_row__secs1"
    )
  )
  # The names the INLA route gives the same fields.
  inla <- fb_from_asreml(
    fixed = y ~ x,
    random = ~rep,
    residual = ~ dsum(~ ar1(col):ar1(row) | sec),
    data = d
  )
  field <- inla$random_terms[[2L]]
  expect_identical(
    paste0(
      .fb_ar1_rho_names(field)[["row"]],
      "__",
      field$by_var,
      field$by_levels
    ),
    c("rho_col__secs2", "rho_col__secs1")
  )
  program <- .fb_emit_stan(ir)
  expect_true(.fb_manifest_stan(ir, program)$readback_complete)
})

test_that("a sectioned residual written with ar1v() or ar1h() is refused by name", {
  d <- sp_sections()
  ir <- sp_ir(d, residual = ~ at(sec):ar1v(col):ar1(row))
  err <- tryCatch(.fb_emit_stan(ir), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "ar1v(col)", fixed = TRUE)
})

test_that("point-value gate and planted defect: dsum(ar1:ar1 | s)", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- sp_sections()
  ir <- sp_ir(d, residual = ~ dsum(~ ar1(col):ar1(row) | sec))
  program <- .fb_emit_stan(ir)
  gate <- sp_gate(program, ir, d)
  expect_length(gate$native, 20L)
  expect_true(all(is.finite(gate$reference)))
  expect_lt(gate$max_relative, 1e-8)
  # Planted: every section reads the first section's SD.
  planted <- sub(
    "rep_vector(sd_2[s], R1_2[s])",
    "rep_vector(sd_2[1], R1_2[s])",
    program,
    fixed = TRUE
  )
  expect_false(identical(planted, as.vector(program)))
  defect <- sp_gate(planted, ir, d)
  message(sprintf(
    "dsum AR1 x AR1 residual: gate %.3g, planted defect %.3g",
    gate$max_relative,
    defect$max_relative
  ))
  expect_gt(defect$max_relative, 1e-8)
})

test_that("a dsum(ar1:ar1 | s) fit reports each section's field", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  ar1 <- function(r, n) r^abs(outer(seq_len(n), seq_len(n), "-"))
  field <- function(sd, r1, r2, n1, n2) {
    sd *
      as.vector(
        t(chol(ar1(r2, n2))) %*%
          matrix(stats::rnorm(n1 * n2), n2) %*%
          chol(ar1(r1, n1))
      )
  }
  d <- withr::with_seed(20261124L, {
    one <- function(sec, sd, r1, r2, mu) {
      d <- expand.grid(row = factor(1:10), col = factor(1:8))
      d$y <- mu + field(sd, r1, r2, 8L, 10L)
      d$sec <- sec
      d
    }
    d <- rbind(one("A", 1, 0.2, 0.8, 5), one("B", 3, 0.6, 0.3, 9))
    d$sec <- factor(d$sec)
    d[-c(3L, 50L, 120L), ]
  })
  started <- proc.time()[["elapsed"]]
  fit <- suppressMessages(flexybayes(
    fixed = y ~ sec,
    residual = ~ dsum(~ ar1(col):ar1(row) | sec),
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
    "dsum AR1 x AR1 residual fit: %.1f s",
    proc.time()[["elapsed"]] - started
  ))
  truth <- c(
    sd_spatial__secA = 1,
    rho_col__secA = 0.2,
    rho_row__secA = 0.8,
    sd_spatial__secB = 3,
    rho_col__secB = 0.6,
    rho_row__secB = 0.3
  )
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, names(truth))
  expect_identical(ranef(fit), list())
  expect_true(fit$extras$manifest$readback_complete)
  med <- stats::setNames(attr(vc, "posterior_median"), vc$component)
  gap <- abs(med - truth)
  is_sd <- startsWith(names(truth), "sd_")
  gap[is_sd] <- abs(log(med[is_sd] / truth[is_sd]))
  lim <- ifelse(is_sd, log(1.6), 0.35)
  expect_true(all(gap < lim), label = paste(round(gap, 2), collapse = " "))
})


# ar1v() and ar1h() residuals ---------------------------------------------------

test_that("ar1v() is the plain field, and ar1h() one SD per level of its factor", {
  d <- sp_data()
  plain <- sp_ir(d)
  ar1v <- sp_ir(d, residual = ~ ar1v(col):ar1(row))
  # ASReml's ar1v_serp and the ar1:ar1 fit id_serp of the bank reach one
  # log-likelihood with R fixed at 1 and colf!var at the field variance.
  expect_identical(.fb_emit_stan(ar1v), .fb_emit_stan(plain))
  expect_identical(
    .fb_stan_canonical_map(ar1v, c("(Intercept)", "x")),
    .fb_stan_canonical_map(plain, c("(Intercept)", "x"))
  )

  first <- sp_ir(d, residual = ~ ar1h(col):ar1(row))
  data <- .fb_stan_data(first, d, .fb_to_fixed_only_formula(first))
  expect_identical(data$S_2, 4L)
  program <- .fb_emit_stan(first)
  expect_length(
    grep("| sd_2, rep_vector(1, R2_2[s])", program, fixed = TRUE),
    1L
  )
  map <- .fb_stan_canonical_map(first, c("(Intercept)", "x"))
  levels_col <- levels(d$col)
  expect_identical(
    unname(map[sprintf("sd_2[%d]", 1:4)]),
    .ap_component_name(paste0("col:row!col_", levels_col))
  )
  expect_identical(
    unname(map[c("rho_2[1]", "rho2_2[1]")]),
    c("rho_col", "rho_row")
  )
  expect_true(.fb_manifest_stan(first, program)$readback_complete)

  second <- sp_ir(d, residual = ~ ar1(col):ar1h(row))
  data <- .fb_stan_data(second, d, .fb_to_fixed_only_formula(second))
  expect_identical(data$S_2, 5L)
  map <- .fb_stan_canonical_map(second, c("(Intercept)", "x"))
  expect_identical(
    unname(map[sprintf("sd_2[%d]", 1:5)]),
    paste0("sd_col__row", 1:5)
  )

  both <- sp_ir(d, residual = ~ ar1v(col):ar1h(row))
  err <- tryCatch(.fb_emit_stan(both), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "ar1v(col):ar1h(row)", fixed = TRUE)
})

test_that("point-value gate and planted defect: ar1h() on either factor", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- sp_data()
  plants <- list(
    first = list(
      residual = ~ ar1h(col):ar1(row),
      plant = c(
        "| sd_2, rep_vector(1, R2_2[s])",
        "| rep_vector(sd_2[1], R1_2[s]), rep_vector(1, R2_2[s])"
      )
    ),
    second = list(
      residual = ~ ar1(col):ar1h(row),
      plant = c(
        "| rep_vector(1, R1_2[s]), sd_2,",
        "| rep_vector(1, R1_2[s]), reverse(sd_2),"
      )
    )
  )
  for (name in names(plants)) {
    ir <- sp_ir(d, residual = plants[[name]]$residual)
    program <- .fb_emit_stan(ir)
    gate <- sp_gate(program, ir, d)
    expect_lt(gate$max_relative, 1e-8, label = name)
    plant <- plants[[name]]$plant
    planted <- sub(plant[[1L]], plant[[2L]], program, fixed = TRUE)
    expect_false(identical(planted, as.vector(program)), label = name)
    defect <- sp_gate(planted, ir, d)
    message(sprintf(
      "ar1h on the %s factor: gate %.3g, planted defect %.3g",
      name,
      gate$max_relative,
      defect$max_relative
    ))
    expect_gt(defect$max_relative, 1e-8, label = name)
  }
})

test_that("an ar1h() residual fit reports one SD per level under ASReml's names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  ar1 <- function(r, n) r^abs(outer(seq_len(n), seq_len(n), "-"))
  sds <- c(0.5, 1, 2, 4)
  d <- withr::with_seed(20261125L, {
    n_row <- 30L
    e <- t(chol(ar1(0.6, n_row))) %*%
      matrix(stats::rnorm(n_row * 4L), n_row) %*%
      chol(ar1(0.4, 4L)) %*%
      diag(sds)
    d <- expand.grid(row = factor(seq_len(n_row)), col = factor(1:4))
    d$y <- 10 + as.vector(e)
    d[-c(7L, 70L), ]
  })
  started <- proc.time()[["elapsed"]]
  fit <- suppressMessages(flexybayes(
    fixed = y ~ 1,
    residual = ~ ar1h(col):ar1(row),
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
    "ar1h residual fit: %.1f s",
    proc.time()[["elapsed"]] - started
  ))
  truth <- c(
    stats::setNames(sds, paste0("sd_row__col", 1:4)),
    rho_col = 0.4,
    rho_row = 0.6
  )
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, names(truth))
  expect_true(fit$extras$manifest$readback_complete)
  med <- stats::setNames(attr(vc, "posterior_median"), vc$component)
  gap <- abs(med - truth)
  is_sd <- startsWith(names(truth), "sd_")
  gap[is_sd] <- abs(log(med[is_sd] / truth[is_sd]))
  lim <- ifelse(is_sd, log(1.6), 0.35)
  expect_true(all(gap < lim), label = paste(round(gap, 2), collapse = " "))
  # Planted: each SD named after the next level.
  named <- .fb_stan_sep_draw_names
  rotated <- function(ir, i) {
    out <- named(ir, i)
    out$parameters[1:4] <- out$parameters[c(2:4, 1L)]
    out
  }
  local_mocked_bindings(.fb_stan_sep_draw_names = rotated)
  draws <- posterior::as_draws_matrix(.fb_stan_canonical_draws(fit))
  med <- apply(unclass(draws[, names(truth)[1:4]]), 2L, stats::median)
  expect_false(all(abs(log(med / sds)) < log(1.6)))
})


# SBC node --------------------------------------------------------------------

test_that("the SBC residual node draws the field and owns the log likelihood", {
  # A complete 5 x 4 grid, so the observed rows' marginal density is the
  # module's reference density.
  d <- withr::with_seed(1L, {
    d <- expand.grid(col = factor(1:4), row = factor(1:5))
    d$y <- 0
    d
  })
  ir <- .fb_stan_cov_fill(
    .fb_from_asreml_impl(
      fixed = y ~ 1,
      residual = ~ ar1(col):ar1(row),
      data = d,
      prior_fixed_sd = 1,
      prior_vc_sd = 0.5
    ),
    d
  )
  config <- sbc_config(ir, d)
  sim <- .fb_with_seed(2L, sbc_simulate(config))
  expect_named(sim$values, c("b[1]", "sd_1[1]", "rho_1[1]", "rho2_1[1]"))
  expect_identical(sim$rank, names(sim$values))
  # No nugget: the response is the fixed part plus the field.
  expect_false(any(c("sigma", "sigma[1]") %in% names(sim$values)))
  loglik <- sbc_loglik(sim)
  truth <- matrix(
    sim$values,
    nrow = 1L,
    dimnames = list(NULL, names(sim$values))
  )
  eta <- sbc_eta(config, sim$nodes, truth)
  expect_equal(drop(eta), rep(sim$values[["b[1]"]], nrow(d)))
  theta <- list(
    sd = sim$values[["sd_1[1]"]],
    rho = sim$values[["rho_1[1]"]],
    rho2 = sim$values[["rho2_1[1]"]],
    miss = numeric(0)
  )
  module <- .fb_stan_modules()$ar1_separable
  ref <- module$reference_density(
    ir,
    1L,
    theta,
    list(y = sim$y, frame = d),
    eta = drop(eta)
  ) -
    .fb_stan_reference_prior(ir, "sd_1", theta$sd) -
    .fb_stan_reference_prior(ir, "rho_1", theta$rho) -
    .fb_stan_reference_prior(ir, "rho2_1", theta$rho2)
  expect_equal(
    loglik(ir, config$design, sim$y, eta, truth),
    ref,
    tolerance = 1e-10
  )

  # With missing plots, their values are drawn and the first is ranked.
  gap <- d[-c(3L, 11L), ]
  ir <- .fb_stan_cov_fill(
    .fb_from_asreml_impl(
      fixed = y ~ 1,
      residual = ~ ar1(col):ar1(row),
      data = gap,
      prior_fixed_sd = 1,
      prior_vc_sd = 0.5
    ),
    gap
  )
  sim <- .fb_with_seed(3L, sbc_simulate(sbc_config(ir, gap)))
  expect_true(all(c("miss_1[1]", "miss_1[2]") %in% names(sim$values)))
  expect_true("miss_1[1]" %in% sim$rank)
  expect_false("miss_1[2]" %in% sim$rank)
})

test_that("the field's components are ASReml's, by name", {
  # ASReml's terms for the bank's id_serp, ar1v_serp and ar1h_serp fits
  # (ASReml-R 4.2.0.482, run 20261119_131843), with colf and rowf spelled
  # col and row and ar1h()'s levels those of this grid. Under ar1v() and
  # ar1h() ASReml fixes col:row!R at 1, a scale flexyBayes does not have.
  d <- sp_data()
  per_level <- paste0("col:row!col_", levels(d$col))
  bank <- list(
    plain = list(
      residual = ~ ar1(col):ar1(row),
      term = c("rep", "col:row!R", "col:row!col!cor", "col:row!row!cor")
    ),
    ar1v = list(
      residual = ~ ar1v(col):ar1(row),
      term = c(
        "rep",
        "col:row!R",
        "col:row!col!cor",
        "col:row!col!var",
        "col:row!row!cor"
      )
    ),
    ar1h = list(
      residual = ~ ar1h(col):ar1(row),
      term = c(
        "rep",
        "col:row!R",
        "col:row!col!cor",
        per_level,
        "col:row!row!cor"
      )
    )
  )
  for (nm in names(bank)) {
    ir <- sp_ir(d, residual = bank[[nm]]$residual)
    map <- .fb_stan_canonical_map(ir, c("(Intercept)", "x"))
    asreml <- .ap_component_name(bank[[nm]]$term)
    expect_identical(sum(is.na(asreml)), if (nm == "plain") 0L else 1L)
    expect_setequal(
      .fb_stan_component_names(ir, map, NA_integer_),
      asreml[!is.na(asreml)]
    )
  }
  # The AR1 correlation along the first factor has a cor() correlation's
  # shape, and is still read as the AR1 correlation.
  expect_identical(.ap_component_name(bank$plain$term)[[3L]], "rho_col")
})
