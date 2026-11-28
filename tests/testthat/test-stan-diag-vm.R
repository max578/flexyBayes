# The diagonal (diag/idh/at) and known-matrix (vm) covariance modules of the
# native Stan route (R/stan_diag.R, R/stan_vm.R): their programs, data,
# selectors, prior slots and refusals, stanc's acceptance on the CmdStan
# floor, and the 20-point point-value gate within 1e-8 relative, with one
# planted defect per module that the gate catches.

bd_data <- function() {
  set.seed(20261119)
  # Unbalanced, with the levels of f and of g out of alphabetical order.
  f <- factor(
    rep(c("mid", "lo", "hi"), times = c(14, 11, 9)),
    levels = c("mid", "lo", "hi")
  )
  n <- length(f)
  g <- factor(
    rep(c("t", "p", "r", "q", "s"), length.out = n),
    levels = c("t", "p", "r", "q", "s")
  )
  d <- data.frame(
    x = stats::rnorm(n),
    f = f,
    g = g,
    h = factor(rep(c(3, 1, 4, 2), length.out = n))
  )
  sd_f <- c(mid = 0.5, lo = 1.4, hi = 0.9)
  d$y <- 1 +
    0.5 * d$x +
    sd_f[as.character(f)] * stats::rnorm(n) +
    stats::rnorm(5, sd = 0.8)[as.integer(g)] +
    stats::rnorm(n, sd = 0.4)
  d
}

# A relationship matrix over the levels of g, with its rows and columns in
# the reverse of the data's level order.
bd_K <- function() {
  set.seed(11L)
  lev <- c("t", "p", "r", "q", "s")
  A <- matrix(stats::rnorm(25), 5)
  K <- crossprod(A) / 5 + diag(0.4, 5)
  dimnames(K) <- list(lev, lev)
  rev_lev <- rev(lev)
  list(in_order = K, reversed = K[rev_lev, rev_lev])
}

bd_ir <- function(random, d, known_matrices = NULL) {
  ir <- fb_from_asreml(fixed = y ~ x, random = random, data = d)
  ir$priors$fixed_sd <- 7.5
  ir$priors$vc_sd <- 0.6
  .fb_stan_vm_fill(ir, known_matrices)
}

bd_refusal <- function(expr) {
  tryCatch(expr, error = function(e) e)
}

# The program's log density and the reference at n points, with the largest
# relative difference. `edit_data` plants a defect in the program's data.
bd_gate <- function(program, ir, d, n = 20L, edit_data = identity) {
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


# Diagonal: program and data ---------------------------------------------------

test_that("diag(), idh() and at() lower to the diagonal module", {
  d <- bd_data()
  for (random in list(~ diag(f):g, ~ idh(f):g, ~ at(f):g, ~ at(f, "lo"):g)) {
    ir <- bd_ir(random, d)
    expect_identical(.fb_stan_lowering_plan(ir)$terms, "diag")
  }
  # The three spellings are one model, and write one program.
  programs <- lapply(list(~ diag(f):g, ~ idh(f):g, ~ at(f):g), function(r) {
    as.vector(.fb_emit_stan(bd_ir(r, d)))
  })
  expect_identical(programs[[2L]], programs[[1L]])
  expect_identical(programs[[3L]], programs[[1L]])
})

test_that("the diagonal program is written as recorded", {
  ir <- bd_ir(~ idh(f):g + h, bd_data())
  program <- .fb_emit_stan(ir)
  expect_snapshot(cat(program, sep = "\n"))
  expect_identical(attr(program, "modules"), c("gaussian", "diag", "id"))
})

test_that("the diagonal data reads each row's effect at level of f fastest", {
  d <- bd_data()
  ir <- bd_ir(~ idh(f):g, d)
  sd <- .fb_stan_data(ir, d, y ~ x)
  expect_identical(sd$W_1, 3L)
  expect_identical(sd$J_1, 5L)
  expect_identical(sd$M_1, nrow(d))
  expect_identical(as.vector(sd$obs_1), seq_len(nrow(d)))
  o <- match(as.character(d$f), c("mid", "lo", "hi"))
  j <- match(as.character(d$g), c("t", "p", "r", "q", "s"))
  expect_identical(as.vector(sd$idx_1), (j - 1L) * 3L + o)
})

test_that("at(f, levels):g gives no effect to a row in a level it does not keep", {
  d <- bd_data()
  ir <- bd_ir(~ at(f, c("hi", "lo")):g, d)
  term <- ir$random_terms[[1L]]
  # The kept levels are in the order at() names them.
  expect_identical(term$outer_levels, c("hi", "lo"))
  sd <- .fb_stan_data(ir, d, y ~ x)
  kept <- which(d$f %in% c("lo", "hi"))
  # Only the rows in a kept level are read, so the program adds nothing to
  # the linear predictor of a row in "mid".
  expect_identical(sd$M_1, length(kept))
  expect_identical(as.vector(sd$obs_1), kept)
  expect_identical(sd$W_1, 2L)
  # The dense reference gives those rows a zero contribution too.
  theta <- list(sd = c(1.3, 0.7), z = seq(-1, 1, length.out = 10L))
  ref <- .fb_stan_diag_reference_density(ir, 1L, theta, list(frame = d))
  expect_true(all(ref$eta[d$f == "mid"] == 0))
  expect_true(all(ref$eta[kept] != 0))
})

test_that("the diagonal data refuses a missing level by name", {
  d <- bd_data()
  ir <- bd_ir(~ at(f, "lo"):g, d)
  d_f <- d
  d_f$f[3] <- NA
  err <- bd_refusal(.fb_stan_data(ir, d_f, y ~ x))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "missing value of f", fixed = TRUE)
  # A missing g in a level at() does not keep is not read, and so is not
  # refused; in a kept level it is.
  d_g <- d
  d_g$g[which(d$f == "mid")[1L]] <- NA
  expect_identical(.fb_stan_data(ir, d_g, y ~ x)$M_1, sum(d$f == "lo"))
  d_g$g[which(d$f == "lo")[1L]] <- NA
  err <- bd_refusal(.fb_stan_data(ir, d_g, y ~ x))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "value of g", fixed = TRUE)
})

test_that("bare at(f) on the random side is refused by name", {
  ir <- bd_ir(~ at(f), bd_data())
  err <- bd_refusal(.fb_emit_stan(ir))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "random term f (at)", fixed = TRUE)
})


# Known matrix: program, data, alignment and refusals ------------------------

test_that("the vm program is written as recorded, and vm + ide are two terms", {
  d <- bd_data()
  K <- bd_K()$reversed
  ir <- bd_ir(~ vm(g, K) + ide(g), d, list(K = K))
  program <- .fb_emit_stan(ir)
  expect_snapshot(cat(program, sep = "\n"))
  expect_identical(attr(program, "modules"), c("gaussian", "vm", "id"))
  expect_identical(.fb_stan_lowering_plan(ir)$terms, c("vm", "id"))
  # Two standard deviations and two sets of effects, each with its prior.
  for (line in c(
    "  real<lower=0> sd_1;",
    "  real<lower=0> sd_2;",
    "  vector[J_1] u_1 = sd_1 * (LK_1 * z_1);",
    "  vector[J_2] u_2 = fb_id_effects(z_2, sd_2);",
    "  eta += u_1[idx_1];",
    "  eta += u_2[idx_2];",
    "  target += lognormal_lpdf(sd_1 | 0, 0.6);",
    "  target += lognormal_lpdf(sd_2 | 0, 0.6);"
  )) {
    expect_true(line %in% program, label = line)
  }
})

test_that("ped(g, K) lowers as vm(g, K): the same program, data and names", {
  # ped() is the ASReml 3 spelling of vm(), read so on INLA and brms
  # (test-stan-vm-names.R); the native route lowers it with the vm module.
  d <- bd_data()
  K <- bd_K()$reversed
  for (rest in c("", " + ide(g)")) {
    ped <- bd_ir(stats::as.formula(paste0("~ ped(g, K)", rest)), d, list(K = K))
    vm <- bd_ir(stats::as.formula(paste0("~ vm(g, K)", rest)), d, list(K = K))
    expect_identical(ped$random_terms[[1L]]$type, "ped")
    expect_identical(
      .fb_stan_lowering_plan(ped)$terms,
      .fb_stan_lowering_plan(vm)$terms
    )
    expect_identical(
      as.character(.fb_emit_stan(ped)),
      as.character(.fb_emit_stan(vm))
    )
    fixed <- .fb_to_fixed_only_formula(vm)
    expect_identical(.fb_stan_data(ped, d, fixed), .fb_stan_data(vm, d, fixed))
    expect_identical(
      .fb_stan_vm_draw_names(ped, 1L),
      .fb_stan_vm_draw_names(vm, 1L)
    )
  }
  # Planted: a ped term the fill skips carries no K, and is not lowered.
  bare <- fb_from_asreml(fixed = y ~ x, random = ~ ped(g, K), data = d)
  expect_error(.fb_stan_vm_K(bare, 1L), "no known matrix recorded")
})

test_that("K is aligned to the levels of g by name, whatever its own order", {
  d <- bd_data()
  Ks <- bd_K()
  lev <- levels(d$g)
  # The data's level order is not K's row order.
  expect_false(identical(rownames(Ks$reversed), lev))
  ir_rev <- bd_ir(~ vm(g, K), d, list(K = Ks$reversed))
  ir_ord <- bd_ir(~ vm(g, K), d, list(K = Ks$in_order))
  expect_identical(ir_rev$random_terms[[1L]]$stan_K, Ks$in_order[lev, lev])
  sd_rev <- .fb_stan_data(ir_rev, d, y ~ x)
  # Row k of the factor is level k of g, as idx_1 reads it.
  expect_equal(
    tcrossprod(sd_rev$LK_1),
    unname(Ks$in_order[lev, lev]),
    tolerance = 1e-12
  )
  expect_identical(sd_rev$LK_1, .fb_stan_data(ir_ord, d, y ~ x)$LK_1)
  expect_identical(lev[sd_rev$idx_1], as.character(d$g))
  # A matrix without names is read in the order of the levels.
  unnamed <- unname(Ks$in_order)
  ir_un <- bd_ir(~ vm(g, K), d, list(K = unnamed))
  expect_identical(.fb_stan_data(ir_un, d, y ~ x)$LK_1, sd_rev$LK_1)
})

test_that("a K the route cannot read is refused by name", {
  d <- bd_data()
  K <- bd_K()$in_order
  refuse <- function(known, random = ~ vm(g, K)) {
    ir <- fb_from_asreml(fixed = y ~ x, random = random, data = d)
    bd_refusal(.fb_stan_vm_fill(ir, known))
  }
  not_pd <- K
  not_pd["t", "p"] <- not_pd["p", "t"] <- 10
  asym <- K
  asym["t", "p"] <- asym["t", "p"] + 0.1
  short <- K[-1L, -1L]
  cases <- list(
    missing = list(known = list(), match = "K is not in known_matrices"),
    not_pd = list(
      known = list(K = not_pd),
      match = "not a symmetric positive-definite covariance"
    ),
    asymmetric = list(
      known = list(K = asym),
      match = "not a symmetric positive-definite covariance"
    ),
    levels = list(
      known = list(K = short),
      match = "naming every level of g"
    )
  )
  for (case in names(cases)) {
    err <- refuse(cases[[case]]$known)
    expect_s3_class(err, "flexybayes_refusal")
    expect_identical(
      err$reason_code,
      "native_stan_known_matrix_invalid",
      label = case
    )
    expect_match(conditionMessage(err), cases[[case]]$match, label = case)
  }
  # A carrier given other than as a dense covariance.
  err <- refuse(
    list(L = t(chol(K))),
    ~ vm(g, cov = fb_cov(L, type = "chol"))
  )
  expect_identical(err$reason_code, "native_stan_known_matrix_invalid")
  expect_match(conditionMessage(err), "given as \"chol\"", fixed = TRUE)
  # A matrix without names of the wrong size: the check the other routes
  # make.
  err <- refuse(list(K = unname(short)))
  expect_identical(err$reason_code, "known_matrix_dim_mismatch")
})

test_that("a known matrix reaches the native fit only through a vm term", {
  d <- bd_data()
  err <- bd_refusal(flexybayes(
    y ~ x,
    random = ~g,
    data = d,
    backend = "stan",
    known_matrices = list(K = bd_K()$in_order),
    prior_vc_sd = 1,
    verbose = FALSE
  ))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "which no term of this model reads",
    fixed = TRUE
  )
})


# Selectors -------------------------------------------------------------------

test_that("a term carrying a field the modules do not read is not lowered", {
  d <- bd_data()
  K <- bd_K()$in_order
  ir <- bd_ir(~ idh(f):g, d)
  ir$random_terms[[1L]]$param <- "corgh"
  err <- bd_refusal(.fb_emit_stan(ir))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  ir <- bd_ir(~ vm(g, K), d, list(K = K))
  ir$random_terms[[1L]]$var_struct <- "per_level"
  err <- bd_refusal(.fb_emit_stan(ir))
  expect_identical(err$reason_code, "native_stan_not_lowered")
})


# Prior slots and readback -----------------------------------------------------

test_that("every SD of both modules is stated and read back", {
  d <- bd_data()
  K <- bd_K()$in_order
  ir <- bd_ir(~ at(f, c("lo", "hi")):g + vm(h, K2), d, list(K2 = diag(4)))
  ir$priors <- fb_prior(
    sigma ~ half_normal(2.5),
    sd(group = "g") ~ half_normal(4),
    sd(group = "h") ~ half_normal(1.5)
  )
  slots <- .fb_stan_ir_prior_slots(ir)
  # The diagonal term's SDs are keyed by g, as on INLA and brms.
  expect_identical(slots$target_key, c("b", "sigma", "g", "h"))
  expect_identical(slots$structure, c("fixed", "units", "at_simple", "vm"))
  program <- .fb_emit_stan(ir)
  expect_true(
    "  target += fb_half_normal_lpdf(sd_1 | 4);" %in% program
  )
  manifest <- .fb_manifest_stan(ir, program)
  expect_true(manifest$readback_complete)
  expect_identical(
    manifest$slots$emitted,
    c(
      "flat",
      "fb_half_normal(2.5)",
      "fb_half_normal(4)",
      "fb_half_normal(1.5)"
    )
  )
  expect_identical(
    manifest$slots$input_id,
    c(NA, "sigma:sigma", "sd:g", "sd:h")
  )
  wrong <- sub("sd_1 | 4)", "sd_1 | 5)", program, fixed = TRUE)
  expect_false(.fb_manifest_stan(ir, wrong)$readback_complete)
})

test_that("the default prior reaches vm(g, K) + ide(g) once per SD", {
  d <- bd_data()
  code <- strsplit(
    suppressMessages(flexybayes(
      y ~ x,
      random = ~ vm(g, K) + ide(g),
      data = d,
      backend = "stan",
      known_matrices = list(K = bd_K()$reversed),
      return_code = TRUE,
      verbose = FALSE
    )),
    "\n",
    fixed = TRUE
  )[[1L]]
  stated <- grep("fb_half_normal_lpdf\\(sd_", code, value = TRUE)
  expect_length(stated, 2L)
  expect_identical(
    sub("^.*\\| ", "", stated[[1L]]),
    sub("^.*\\| ", "", stated[[2L]])
  )
})

test_that("the fit surface refuses before compiling what it cannot name", {
  d <- bd_data()
  # The diagonal module names its draws (test-stan-fit-names.R), so a
  # diagonal term passes; two terms whose draws take one name do not.
  ir <- .fb_stan_vm_fill(
    fb_from_asreml(fixed = y ~ x, random = ~ idh(f):g, data = d),
    NULL
  )
  expect_null(.fb_stan_fit_surface_check(ir))
  clash_err <- bd_refusal(flexybayes(
    y ~ x,
    random = ~ idh(f):g + diag(f):g,
    data = d,
    backend = "stan",
    prior_vc_sd = 1,
    verbose = FALSE
  ))
  expect_identical(clash_err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(clash_err),
    "both be named sd_g__fmid",
    fixed = TRUE
  )
  # vm(g, K) is named sd_vm_g beside ide(g)'s sd_g (test-stan-vm-names.R),
  # so the two pass. Two vm() terms on g share sd_vm_g and do not.
  K <- bd_K()$in_order
  expect_null(.fb_stan_fit_surface_check(
    bd_ir(~ vm(g, K) + ide(g), d, list(K = K))
  ))
  both_err <- bd_refusal(flexybayes(
    y ~ x,
    random = ~ vm(g, K) + vm(g, K),
    data = d,
    backend = "stan",
    known_matrices = list(K = K),
    prior_vc_sd = 1,
    verbose = FALSE
  ))
  expect_identical(both_err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(both_err),
    "two random terms on g, whose draws would both be named sd_vm_g",
    fixed = TRUE
  )
})


# stanc on the floor -----------------------------------------------------------

test_that("stanc accepts the diagonal and vm programs on the CmdStan floor", {
  skip_on_cran()
  skip_if_no_native_stan()
  d <- bd_data()
  K <- bd_K()$reversed
  irs <- list(
    bd_ir(~ idh(f):g + h, d),
    bd_ir(~ at(f, "lo"):g, d),
    bd_ir(~ vm(g, K) + ide(g), d, list(K = K))
  )
  for (ir in irs) {
    file <- withr::local_tempfile(fileext = ".stan")
    writeLines(.fb_emit_stan(ir), file)
    model <- cmdstanr::cmdstan_model(file, compile = FALSE)
    expect_true(model$check_syntax(quiet = TRUE, pedantic = TRUE))
  }
})


# The point-value gate ---------------------------------------------------------

test_that("the diagonal module matches the dense reference at 20 points", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- bd_data()
  for (random in list(~ idh(f):g + h, ~ at(f, c("hi", "lo")):g)) {
    ir <- bd_ir(random, d)
    gate <- bd_gate(.fb_emit_stan(ir), ir, d)
    expect_length(gate$native, 20L)
    expect_true(all(is.finite(gate$reference)))
    expect_lt(gate$max_relative, 1e-8)
  }
})

test_that("the gate fails on a planted defect: each SD on the wrong level", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- bd_data()
  ir <- bd_ir(~ idh(f):g + h, d)
  program <- .fb_emit_stan(ir)
  planted <- sub(
    "diag_pre_multiply(sd_1,",
    "diag_pre_multiply(reverse(sd_1),",
    program,
    fixed = TRUE
  )
  expect_false(identical(planted, as.vector(program)))
  expect_gt(bd_gate(planted, ir, d)$max_relative, 1e-8)
})

test_that("the vm module matches the dense reference at 20 points", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- bd_data()
  K <- bd_K()$reversed
  for (random in list(~ vm(g, K), ~ vm(g, K) + ide(g), ~ ped(g, K))) {
    ir <- bd_ir(random, d, list(K = K))
    gate <- bd_gate(.fb_emit_stan(ir), ir, d)
    expect_length(gate$native, 20L)
    expect_true(all(is.finite(gate$reference)))
    expect_lt(gate$max_relative, 1e-8)
  }
})

test_that("the gate fails on planted defects: K's factor transposed or misaligned", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- bd_data()
  Ks <- bd_K()
  ir <- bd_ir(~ vm(g, K) + ide(g), d, list(K = Ks$reversed))
  program <- .fb_emit_stan(ir)

  # The upper factor in place of the lower: covariance L'L, not K.
  planted <- sub("(LK_1 * z_1)", "(LK_1' * z_1)", program, fixed = TRUE)
  expect_false(identical(planted, as.vector(program)))
  expect_gt(bd_gate(planted, ir, d)$max_relative, 1e-8)

  # The factor of K in its own row order, not aligned to the levels of g.
  misaligned <- function(data) {
    data$LK_1 <- unname(t(chol(Ks$reversed)))
    data
  }
  expect_gt(
    bd_gate(program, ir, d, edit_data = misaligned)$max_relative,
    1e-8
  )
})
