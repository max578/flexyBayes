# The composition module of the native Stan route (R/stan_kronecker.R):
# outer(f):inner(g) with the outer structure diag/idh/at, us/cor/corh or
# ar1 and the inner structure id, vm(g, K) or ar1, the one-variance
# id(f):vm(g, K) in either order, and str(~ g + g:x, ~ us(2):id(g)) over a
# per-column design. Each composition is held to the point-value gate (the
# program's log density against a dense R reference at 20 points within
# 1e-8 relative) and shown to fail it on a planted defect.

kr_data <- function() {
  set.seed(20261120)
  # Levels out of alphabetical order, non-consecutive times, and cells
  # dropped, so the design is unbalanced and the reference reads each
  # factor's own order.
  d <- expand.grid(
    gen = factor(c("g3", "g1", "g4", "g2"), levels = c("g3", "g1", "g4", "g2")),
    env = factor(c("E2", "E1", "E3"), levels = c("E2", "E1", "E3")),
    t = c(5, 1, 2)
  )
  d <- d[-c(2L, 7L, 15L, 22L, 30L), ]
  d$x <- stats::rnorm(nrow(d))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(nrow(d))
  d
}

# A relationship matrix over the genotypes, its rows in another order than
# the data's levels, so the module must align it by name.
kr_K <- function() {
  set.seed(7L)
  lev <- c("g1", "g2", "g3", "g4")
  A <- matrix(stats::rnorm(16L), 4L)
  K <- crossprod(A) / 4 + diag(0.3, 4L)
  dimnames(K) <- list(lev, lev)
  K
}

# Subjects followed over a covariate, unbalanced, for str().
kr_str_data <- function() {
  set.seed(20261121)
  d <- expand.grid(
    x = c(0, 1.5, 3, 4.5),
    s = factor(
      c("s5", "s2", "s9", "s1", "s7"),
      levels = c("s5", "s2", "s9", "s1", "s7")
    )
  )
  d <- d[-c(3L, 9L, 18L), ]
  d$w <- stats::rnorm(nrow(d))
  d$y <- 2 + 0.3 * d$x + stats::rnorm(nrow(d))
  d
}

kr_str_K <- function() {
  set.seed(9L)
  lev <- c("s1", "s2", "s5", "s7", "s9")
  A <- matrix(stats::rnorm(25L), 5L)
  K <- crossprod(A) / 5 + diag(0.4, 5L)
  dimnames(K) <- list(lev, lev)
  K
}

kr_ir <- function(random, d, K = kr_K(), prior = NULL, fixed = y ~ x) {
  ir <- fb_from_asreml(fixed = fixed, random = random, data = d)
  if (is.null(prior)) {
    ir$priors$fixed_sd <- 7.5
    ir$priors$vc_sd <- 0.6
  } else {
    ir$priors <- prior
  }
  .fb_stan_cov_fill(.fb_stan_vm_fill(ir, list(K = K)), d)
}

# The program's log density and the reference at n points, with the largest
# relative difference. `edit_data` plants a defect in the program's data.
kr_gate <- function(program, ir, d, n = 20L, edit_data = identity) {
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

# Planted data defects.
# The Kronecker order transposed: each row reads the effect at the inner
# level fastest instead of the outer level.
kr_transposed_order <- function(dat) {
  w <- dat$W_1 %||% dat$J_1
  q <- dat$Q_1
  a <- (dat$idx_1 - 1L) %% w + 1L
  b <- (dat$idx_1 - 1L) %/% w + 1L
  dat$idx_1 <- array(as.integer(b + (a - 1L) * q), dim = length(a))
  dat
}
# The covariate applied to the other design column.
kr_swapped_columns <- function(dat) {
  dat$Xs_1 <- dat$Xs_1[, 2:1]
  dat
}
# The known matrix's factor in the reverse of the levels' order.
kr_misaligned_K <- function(dat) {
  L <- dat$LKin_1
  K <- L %*% t(L)
  r <- rev(seq_len(nrow(K)))
  dat$LKin_1 <- t(chol(K[r, r]))
  dat
}

# Each composition, with its planted defect: a program text replaced (and
# its replacement), or a data edit.
kr_forms <- list(
  us_vm = list(
    random = ~ us(env):vm(gen, K),
    plant = c("LKin_1'", "LKin_1")
  ),
  us_ar1 = list(
    random = ~ us(env):ar1(t),
    edit = kr_transposed_order
  ),
  corh_ar1 = list(
    random = ~ corh(env):ar1(t),
    plant = c("fb_ar1_factor(rhoin_1, Q_1)'", "fb_ar1_factor(rhoin_1, Q_1)")
  ),
  cor_vm = list(
    random = ~ cor(env):vm(gen, K),
    edit = kr_misaligned_K
  ),
  diag_vm = list(
    random = ~ diag(env):vm(gen, K),
    plant = c("diag_pre_multiply(sd_1,", "diag_pre_multiply(sd_1 .* sd_1,")
  ),
  at_ar1 = list(
    random = ~ at(env, c("E3", "E2")):ar1(t),
    plant = c("fb_ar1_factor(rhoin_1, Q_1)", "fb_ar1_factor(rhoin_1 / 2, Q_1)")
  ),
  ar1_vm = list(
    random = ~ ar1(t):vm(gen, K),
    edit = kr_transposed_order
  ),
  id_vm = list(
    random = ~ id(env):vm(gen, K),
    plant = c("rep_vector(sd_1, J_1)", "rep_vector(square(sd_1), J_1)")
  ),
  vm_id = list(
    random = ~ vm(gen, K):id(env),
    edit = kr_transposed_order
  ),
  corgh_ar1 = list(
    random = ~ corgh(env):ar1(t),
    edit = kr_transposed_order
  ),
  chol_vm = list(
    random = ~ chol(env):vm(gen, K),
    edit = kr_misaligned_K
  ),
  str_us = list(
    random = ~ str(~ s + s:x, ~ us(2):id(s)),
    str = TRUE,
    edit = kr_swapped_columns
  ),
  str_diag = list(
    random = ~ str(~ s + s:x, ~ diag(2):id(s)),
    str = TRUE,
    plant = c("col(Xs_1, k) .* ", "")
  ),
  str_vm = list(
    random = ~ str(~ s + x:s, ~ us(2):vm(s, K)),
    str = TRUE,
    edit = kr_misaligned_K
  )
)

kr_form_ir <- function(form, prior = NULL) {
  if (isTRUE(form$str)) {
    d <- kr_str_data()
    list(d = d, ir = kr_ir(form$random, d, K = kr_str_K(), prior = prior))
  } else {
    d <- kr_data()
    list(d = d, ir = kr_ir(form$random, d, prior = prior))
  }
}


# Engine-free -----------------------------------------------------------------

test_that("each composition lowers to the composer, its outer side to its own module", {
  outer_module <- c(
    us_vm = "us",
    us_ar1 = "us",
    corh_ar1 = "equicor",
    cor_vm = "equicor",
    diag_vm = "diag",
    at_ar1 = "diag",
    ar1_vm = "ar1",
    id_vm = "id",
    vm_id = "id",
    corgh_ar1 = "us",
    chol_vm = "us",
    str_us = "us",
    str_diag = "diag",
    str_vm = "us"
  )
  for (name in names(kr_forms)) {
    x <- kr_form_ir(kr_forms[[name]])
    plan <- .fb_stan_lowering_plan(x$ir)
    expect_identical(plan$terms, "kronecker", label = name)
    expect_true(outer_module[[name]] %in% plan$helpers, label = name)
  }
  # The pairs another module lowers stay with it.
  d <- kr_data()
  expect_identical(
    .fb_stan_lowering_plan(kr_ir(~ cor(env):gen, d))$terms,
    "equicor"
  )
  expect_identical(.fb_stan_lowering_plan(kr_ir(~ us(env):gen, d))$terms, "us")
  expect_identical(.fb_stan_lowering_plan(kr_ir(~ ar1(t):gen, d))$terms, "ar1")
})

test_that("an inner vm() or ar1() is composed, not dropped", {
  x <- kr_form_ir(kr_forms$us_vm)
  program <- .fb_emit_stan(x$ir)
  expect_true(any(grepl(
    "u_1 = to_vector(fb_us_factor(sd_1, Lcorr_1) * to_matrix(z_1, W_1, Q_1) * LKin_1');",
    program,
    fixed = TRUE
  )))
  # The known matrix is aligned to the data's level order by name.
  dat <- .fb_stan_data(x$ir, x$d, y ~ x)
  K <- kr_K()[levels(x$d$gen), levels(x$d$gen)]
  expect_equal(dat$LKin_1 %*% t(dat$LKin_1), unname(K), tolerance = 1e-12)
  x <- kr_form_ir(kr_forms$us_ar1)
  program <- .fb_emit_stan(x$ir)
  expect_true(any(grepl("fb_ar1_factor(rhoin_1, Q_1)'", program, fixed = TRUE)))
  expect_identical(.fb_stan_data(x$ir, x$d, y ~ x)$Q_1, 3L)
})

test_that("each row reads its cell with the outer level fastest", {
  x <- kr_form_ir(kr_forms$us_ar1)
  dat <- .fb_stan_data(x$ir, x$d, y ~ x)
  a <- match(as.character(x$d$env), c("E2", "E1", "E3"))
  b <- match(as.character(x$d$t), c("1", "2", "5"))
  expect_identical(as.vector(dat$idx_1), a + (b - 1L) * 3L)
  expect_identical(dat$M_1, nrow(x$d))
  # vm(gen, K):id(env) is id(env):vm(gen, K): env is the outer factor.
  x <- kr_form_ir(kr_forms$vm_id)
  dat <- .fb_stan_data(x$ir, x$d, y ~ x)
  a <- match(as.character(x$d$env), c("E2", "E1", "E3"))
  b <- match(as.character(x$d$gen), c("g3", "g1", "g4", "g2"))
  expect_identical(as.vector(dat$idx_1), a + (b - 1L) * 3L)
  # at(f, levels) leaves the rows outside its levels without an effect.
  x <- kr_form_ir(kr_forms$at_ar1)
  dat <- .fb_stan_data(x$ir, x$d, y ~ x)
  kept <- which(x$d$env %in% c("E3", "E2"))
  expect_identical(as.vector(dat$obs_1), kept)
  expect_identical(dat$W_1, 2L)
})

test_that("a str() term reads its covariate on its own column", {
  x <- kr_form_ir(kr_forms$str_us)
  dat <- .fb_stan_data(x$ir, x$d, y ~ x)
  b <- match(as.character(x$d$s), levels(x$d$s))
  expect_identical(dat$pos_1, cbind(1L + (b - 1L) * 2L, 2L + (b - 1L) * 2L))
  expect_identical(dat$Xs_1, cbind(rep(1, nrow(x$d)), x$d$x))
  # The column order is the formula's: g:x written first is column 1.
  d <- kr_str_data()
  ir <- kr_ir(~ str(~ s:x + s, ~ us(2):id(s)), d)
  dat <- .fb_stan_data(ir, d, y ~ x)
  expect_identical(dat$Xs_1, cbind(d$x, rep(1, nrow(d))))
})

test_that("compositions the composer does not read are refused by name", {
  d <- kr_data()
  for (random in list(
    ~ vm(gen, K):ar1(t),
    ~ ar1v(t):vm(gen, K),
    ~ us(env):ar1v(t),
    ~ diag(env):vm(gen, K):id(t)
  )) {
    ir <- fb_from_asreml(fixed = y ~ x, random = random, data = d)
    err <- tryCatch(.fb_stan_lowering_plan(ir), error = function(e) e)
    expect_s3_class(err, "flexybayes_refusal")
    expect_identical(err$reason_code, "native_stan_not_lowered")
  }
  # str() with an outer structure over another number of columns than its
  # formula has terms, or one str() does not take, is refused.
  s <- kr_str_data()
  for (random in list(
    ~ str(~ s + s:x, ~ us(3):id(s)),
    ~ str(~ s + s:x, ~ corh(2):id(s)),
    ~ str(~ s + s:x:w, ~ us(2):id(s))
  )) {
    ir <- fb_from_asreml(fixed = y ~ x, random = random, data = s)
    err <- tryCatch(.fb_stan_lowering_plan(ir), error = function(e) e)
    expect_s3_class(err, "flexybayes_refusal")
    expect_match(conditionMessage(err), "str(", fixed = TRUE)
  }
  # A known matrix that is not among known_matrices is refused by name.
  err <- tryCatch(kr_ir(~ us(env):vm(gen, A), d), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_known_matrix_invalid")
})

test_that("an outer parameterisation goes to the module that lowers outer(f):g", {
  # corgh(env), chol(env) and chol(env, 1) reach whichever module lowers
  # the same outer structure over gen; where none does, the composition is
  # refused by name, not fitted as us(env). chol(env) is the full order in a
  # composition as in chol(env):gen.
  d <- kr_data()
  for (outer in c("corgh(env)", "chol(env)", "chol(env, 1)")) {
    plain <- fb_from_asreml(
      fixed = y ~ x,
      random = stats::as.formula(paste0("~ ", outer, ":gen")),
      data = d
    )$random_terms[[1L]]
    composed <- kr_ir(stats::as.formula(paste0("~ ", outer, ":vm(gen, K)")), d)
    term <- composed$random_terms[[1L]]
    expected <- .fb_stan_match_module(.fb_stan_cov_fill(
      structure(list(random_terms = list(plain)), class = "fb_terms"),
      d
    )$random_terms[[1L]])
    if (is.null(expected)) {
      err <- tryCatch(.fb_stan_kron_delegate(term), error = function(e) e)
      expect_identical(err$reason_code, "native_stan_not_lowered")
      expect_match(
        conditionMessage(err),
        paste0(outer, ":vm(gen, K)"),
        fixed = TRUE
      )
    } else {
      expect_identical(.fb_stan_kron_delegate(term)$id, expected)
    }
  }
})

test_that("the readback lists each slot once, with the prior as ruled", {
  priors <- list(
    gen = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "gen") ~ half_normal(1.7)
    ),
    t = fb_prior(sigma ~ half_normal(0.9), sd(group = "t") ~ half_normal(1.7)),
    spatial = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "spatial") ~ half_normal(1.7)
    ),
    `env:gen` = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "env:gen") ~ half_normal(1.7)
    ),
    `gen:env` = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "gen:env") ~ half_normal(1.7)
    ),
    s = fb_prior(sigma ~ half_normal(0.9), sd(group = "s") ~ half_normal(1.7))
  )
  key <- c(
    us_vm = "gen",
    us_ar1 = "t",
    corh_ar1 = "t",
    cor_vm = "gen",
    diag_vm = "gen",
    at_ar1 = "t",
    ar1_vm = "spatial",
    id_vm = "env:gen",
    vm_id = "gen:env",
    corgh_ar1 = "t",
    chol_vm = "gen",
    str_us = "s",
    str_diag = "s",
    str_vm = "s"
  )
  for (name in names(kr_forms)) {
    form <- kr_forms[[name]]
    expect_identical(
      .fb_stan_kron_key(fb_from_asreml(
        fixed = y ~ x,
        random = form$random,
        data = if (isTRUE(form$str)) kr_str_data() else kr_data()
      )$random_terms[[1L]]),
      key[[name]],
      label = name
    )
    x <- kr_form_ir(form, prior = priors[[key[[name]]]])
    program <- .fb_emit_stan(x$ir)
    rb <- .fb_stan_prior_readback(program)
    hit <- rb[rb$parameter == "sd_1", ]
    expect_identical(nrow(hit), 1L, label = name)
    expect_identical(hit$distribution, "fb_half_normal", label = name)
    expect_identical(hit$arguments, "1.7", label = name)
    if (grepl("ar1", name)) {
      rho <- rb[rb$parameter == "rhoin_1", ]
      expect_identical(nrow(rho), as.integer(name != "ar1_vm"), label = name)
      if (name != "ar1_vm") {
        expect_identical(rho$distribution, "fb_uniform")
        expect_identical(rho$arguments, "-1, 1")
      }
    }
    expect_false(anyDuplicated(rb$parameter) > 0L, label = name)
    expect_true(
      .fb_manifest_stan(x$ir, program)$readback_complete,
      label = name
    )
  }
})

test_that("the default prior covers every composed term's SDs", {
  for (name in names(kr_forms)) {
    form <- kr_forms[[name]]
    d <- if (isTRUE(form$str)) kr_str_data() else kr_data()
    fb <- fb_from_asreml(fixed = y ~ x, random = form$random, data = d)
    targets <- .fb_default_prior_targets(fb)
    expect_true(
      .fb_stan_kron_key(fb$random_terms[[1L]]) %in% targets$shared,
      label = name
    )
    expect_identical(nrow(targets$engine), 0L, label = name)
  }
})

test_that("the composition is refused on INLA and brms, and names backend = \"stan\"", {
  d <- kr_data()
  fb <- fb_from_asreml(fixed = y ~ x, random = ~ us(env):ar1(t), data = d)
  err <- tryCatch(
    .refuse_unrepresentable_structures(fb, "inla"),
    error = function(e) e
  )
  expect_s3_class(err, "flexybayes_refusal_interaction_not_representable")
  expect_match(conditionMessage(err), "backend = \"stan\"", fixed = TRUE)
  expect_null(.refuse_unrepresentable_structures(fb, "stan"))
  # vm(g, K):id(f) and at(f):ar1(t) are native-only rows.
  for (random in list(~ vm(gen, K):id(env), ~ at(env):ar1(t))) {
    fb <- fb_from_asreml(fixed = y ~ x, random = random, data = d)
    expect_true(.fb_model_native_only(fb), label = deparse(random))
  }
  # A composition the composer does not read keeps the refusal on stan too.
  fb <- fb_from_asreml(fixed = y ~ x, random = ~ vm(gen, K):ar1(t), data = d)
  err <- tryCatch(
    .refuse_unrepresentable_structures(fb, "stan"),
    error = function(e) e
  )
  expect_s3_class(err, "flexybayes_refusal_interaction_not_representable")
  expect_false(grepl("backend = \"stan\"", conditionMessage(err), fixed = TRUE))
})

test_that("the composed draws take the outer module's names", {
  d <- kr_data()
  ir <- kr_ir(~ us(env):vm(gen, K), d)
  named <- .fb_stan_kron_draw_names(ir, 1L)
  expect_identical(
    unname(named$parameters),
    c(
      "sd_gen__envE2",
      "sd_gen__envE1",
      "sd_gen__envE3",
      "cor_gen__envE2__envE1",
      "cor_gen__envE2__envE3",
      "cor_gen__envE1__envE3"
    )
  )
  expect_identical(
    unname(named$effects[1:4]),
    c(
      "r_env:gen[E2:g3]",
      "r_env:gen[E1:g3]",
      "r_env:gen[E3:g3]",
      "r_env:gen[E2:g1]"
    )
  )
  named <- .fb_stan_kron_draw_names(kr_ir(~ vm(gen, K):id(env), d), 1L)
  expect_identical(unname(named$parameters), "sd_gen:env")
  expect_identical(
    unname(named$effects[1:2]),
    c("r_gen:env[g3:E2]", "r_gen:env[g3:E1]")
  )
  named <- .fb_stan_kron_draw_names(kr_ir(~ diag(env):ar1(t), d), 1L)
  expect_identical(
    unname(named$parameters),
    c("sd_t__envE2", "sd_t__envE1", "sd_t__envE3", "rho_t")
  )
})

# ASReml's components of str(~ Subject + Subject:t, ~ us(2):id(Subject)) on
# sleepstudy and Orthodont, from the unit 2.3 ASReml bank (ASReml-R
# 4.2.0.482, run 20261119_131843, fits str_sleep and str_ort): the
# column-1 variance, the covariance and the column-2 variance.
kr_str_bank <- list(
  sleep = list(
    term = c(
      "Subject+Subject:Days!us(2)_1:1",
      "Subject+Subject:Days!us(2)_2:1",
      "Subject+Subject:Days!us(2)_2:2",
      "units!R"
    ),
    component = c(612.170176, 9.605693, 35.076338, 655.028450)
  ),
  ort = list(
    term = c(
      "Subject+Subject:age!us(2)_1:1",
      "Subject+Subject:age!us(2)_2:1",
      "Subject+Subject:age!us(2)_2:2",
      "units!R"
    ),
    component = c(5.41510076, -0.32106153, 0.05126963, 1.71620516)
  )
)

# ASReml's str() component as flexyBayes names it: column 1 is the factor
# alone (sd_<g>), column 2 the factor by the covariate (sd_<x>_<g>), and the
# off-diagonal their correlation (cor_<g>__Intercept__<x>); each value on
# the scale flexyBayes reports, an SD or a correlation.
kr_str_asreml <- function(term, component) {
  pat <- "^([^+]+)\\+([^:]+):([^!]+)!us\\(2\\)_([12]):([12])$"
  g <- sub(pat, "\\1", term[[1L]])
  x <- sub(pat, "\\3", term[[1L]])
  hit <- grepl(pat, term)
  i <- sub(pat, "\\4", term[hit])
  j <- sub(pat, "\\5", term[hit])
  v <- component[hit]
  v11 <- v[i == "1" & j == "1"]
  v22 <- v[i == "2" & j == "2"]
  name <- ifelse(
    i == j,
    ifelse(i == "1", paste0("sd_", g), paste0("sd_", x, "_", g)),
    paste0("cor_", g, "__Intercept__", x)
  )
  value <- v / sqrt(v11 * v22)
  value[i == j] <- sqrt(v[i == j])
  c(
    stats::setNames(value, name),
    sigma = sqrt(component[term == "units!R"])
  )
}

test_that("a str() term's components are ASReml's, by name", {
  skip_if_not_installed("lme4")
  s <- lme4::sleepstudy
  ir <- kr_ir(
    ~ str(~ Subject + Subject:Days, ~ us(2):id(Subject)),
    s,
    fixed = Reaction ~ Days
  )
  map <- .fb_stan_canonical_map(ir, c("(Intercept)", "Days"))
  stated <- c(.fb_stan_component_names(ir, map, NA_integer_), "sigma")
  b <- kr_str_bank$sleep
  expect_setequal(stated, names(kr_str_asreml(b$term, b$component)))
  expect_identical(
    stated,
    c("sd_Subject", "sd_Days_Subject", "cor_Subject__Intercept__Days", "sigma")
  )
  # The correlated slope (Days | Subject) carries the same names on the
  # INLA and brms routes (R/canonical_names.R).
  expect_true("cor_Subject__Intercept__Days" %in% stated)
  # Planted: the two columns' SDs named after each other's column.
  named <- .fb_stan_kron_draw_names
  swapped <- function(ir, i) {
    out <- named(ir, i)
    out$parameters[1:2] <- out$parameters[2:1]
    out
  }
  local_mocked_bindings(.fb_stan_kron_draw_names = swapped)
  stated <- c(.fb_stan_component_names(ir, map, NA_integer_), "sigma")
  expect_false(identical(
    stated,
    c("sd_Subject", "sd_Days_Subject", "cor_Subject__Intercept__Days", "sigma")
  ))
})


# The gate --------------------------------------------------------------------

for (name in names(kr_forms)) {
  local({
    form <- kr_forms[[name]]
    test_that(paste0("point-value gate and planted defect: ", name), {
      skip_on_cran()
      skip_if_no_native_stan()
      withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
      x <- kr_form_ir(form)
      program <- .fb_emit_stan(x$ir)
      gate <- kr_gate(program, x$ir, x$d)
      expect_length(gate$native, 20L)
      expect_true(all(is.finite(gate$reference)))
      expect_lt(gate$max_relative, 1e-8)

      if (is.null(form$edit)) {
        planted <- sub(
          form$plant[[1L]],
          form$plant[[2L]],
          program,
          fixed = TRUE
        )
        expect_false(identical(planted, as.vector(program)))
        defect <- kr_gate(planted, x$ir, x$d)
      } else {
        defect <- kr_gate(program, x$ir, x$d, edit_data = form$edit)
      }
      message(sprintf(
        "%s: gate %.3g, planted defect %.3g",
        name,
        gate$max_relative,
        defect$max_relative
      ))
      expect_gt(defect$max_relative, 1e-8)
    })
  })
}

test_that("the gate holds under an fb_prior() on a composed term", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  prior <- fb_prior(
    sigma ~ half_normal(0.9),
    sd(group = "t") ~ half_normal(1.7)
  )
  x <- kr_form_ir(kr_forms$corh_ar1, prior = prior)
  gate <- kr_gate(.fb_emit_stan(x$ir), x$ir, x$d)
  message(sprintf("corh_ar1 under fb_prior(): gate %.3g", gate$max_relative))
  expect_lt(gate$max_relative, 1e-8)
})


# Full fits -------------------------------------------------------------------

kr_fit <- function(fixed, random, data, known_matrices = NULL) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  suppressMessages(flexybayes(
    fixed = fixed,
    random = random,
    data = data,
    known_matrices = known_matrices,
    backend = "stan",
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    seed = 7L,
    verbose = FALSE
  ))
}

# The surface every composed fit carries: the table's rows are the stated
# names, SDs positive and correlations inside (-1, 1), summary(), ranef()
# and the prior read-back agree with it.
kr_expect_surface <- function(fit, rows, group, n_levels, label) {
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, rows, label = label)
  is_cor <- startsWith(rows, "cor_") | startsWith(rows, "rho_")
  expect_true(all(vc$q2.5[!is_cor] > 0), label = label)
  expect_true(all(abs(vc$estimate[is_cor]) < 1), label = label)
  s <- summary(fit)
  expect_identical(s$varcomp$component, rows, label = label)
  expect_identical(names(s$random), group, label = label)
  expect_identical(nrow(s$random[[group]]), n_levels, label = label)
  expect_identical(ranef(fit), s$random)
  ps <- prior_summary(fit)
  expect_true(all(ps$slots$readback_agrees), label = label)
  expect_true(fit$extras$manifest$readback_complete, label = label)
}

test_that("str() on sleepstudy and Orthodont fits, named as the correlated slope, near ASReml", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  skip_if_not_installed("lme4")
  skip_if_not_installed("nlme")
  ort <- as.data.frame(nlme::Orthodont)
  ort$Subject <- factor(as.character(ort$Subject))
  cases <- list(
    sleep = list(
      fixed = Reaction ~ Days,
      random = ~ str(~ Subject + Subject:Days, ~ us(2):id(Subject)),
      data = lme4::sleepstudy,
      x = "Days"
    ),
    ort = list(
      fixed = distance ~ age,
      random = ~ str(~ Subject + Subject:age, ~ us(2):id(Subject)),
      data = ort,
      x = "age"
    )
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    started <- proc.time()[["elapsed"]]
    fit <- kr_fit(cs$fixed, cs$random, cs$data)
    message(sprintf(
      "str %s fit: %.1f s",
      nm,
      proc.time()[["elapsed"]] - started
    ))
    rows <- c(
      "sd_Subject",
      paste0("sd_", cs$x, "_Subject"),
      paste0("cor_Subject__Intercept__", cs$x),
      "sigma"
    )
    n_subject <- nlevels(factor(cs$data$Subject))
    kr_expect_surface(fit, rows, "Subject", 2L * n_subject, nm)
    expect_identical(
      summary(fit)$random$Subject$level[1:2],
      paste0(
        levels(factor(cs$data$Subject))[1L],
        c(",Intercept", paste0(",", cs$x))
      )
    )
    # The posterior medians of the SDs sit within a factor of 1.6 of
    # ASReml's REML estimates, and sigma within 1.25. The correlation is
    # weakly identified on both data sets (ASReml's z ratio is 0.21 and
    # 0.76), so it is checked for its sign only where ASReml's is clear.
    b <- kr_str_bank[[nm]]
    asr <- kr_str_asreml(b$term, b$component)
    med <- stats::setNames(
      attr(fit$extras$variance_comps, "posterior_median"),
      fit$extras$variance_comps$component
    )
    sds <- c(rows[1:2])
    gap <- abs(log(med[sds] / asr[sds]))
    message(sprintf(
      "str %s: %s",
      nm,
      paste(
        sprintf("%s %.3g (ASReml %.3g)", rows, med[rows], asr[rows]),
        collapse = "; "
      )
    ))
    expect_true(all(gap <= log(1.6)), label = paste(nm, "SDs"))
    expect_lt(
      abs(log(med[["sigma"]] / asr[["sigma"]])),
      log(1.25),
      label = paste(nm, "sigma")
    )
  }
})

test_that("us(env):vm(gen, K) and vm(gen, K):id(env) fit with their names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  # A trial of 30 genotypes in 3 environments, their effects drawn from
  # G (x) K with K a relationship matrix over the genotypes.
  set.seed(20261122)
  n_gen <- 30L
  lev <- sprintf("g%02d", seq_len(n_gen))
  A <- matrix(stats::rnorm(n_gen * n_gen), n_gen)
  K <- crossprod(A) / n_gen + diag(0.5, n_gen)
  dimnames(K) <- list(lev, lev)
  sd <- c(1, 2, 1.5)
  cor <- matrix(c(1, 0.6, 0.2, 0.6, 1, 0.4, 0.2, 0.4, 1), 3)
  G <- diag(sd) %*% cor %*% diag(sd)
  u <- t(chol(G)) %*% matrix(stats::rnorm(3L * n_gen), 3L) %*% chol(K)
  d <- expand.grid(
    rep = factor(1:2),
    gen = factor(lev),
    env = factor(c("E1", "E2", "E3"))
  )
  d$y <- 10 +
    u[cbind(as.integer(d$env), as.integer(d$gen))] +
    stats::rnorm(nrow(d), sd = 0.4)

  started <- proc.time()[["elapsed"]]
  fit <- kr_fit(y ~ env, ~ us(env):vm(gen, K), d, known_matrices = list(K = K))
  message(sprintf("us:vm fit: %.1f s", proc.time()[["elapsed"]] - started))
  rows <- c(
    paste0("sd_gen__envE", 1:3),
    "cor_gen__envE1__envE2",
    "cor_gen__envE1__envE3",
    "cor_gen__envE2__envE3",
    "sigma"
  )
  kr_expect_surface(fit, rows, "env:gen", 3L * n_gen, "us:vm")
  med <- stats::setNames(
    attr(fit$extras$variance_comps, "posterior_median"),
    fit$extras$variance_comps$component
  )
  message(sprintf(
    "us:vm medians: %s",
    paste(sprintf("%s %.2f", rows, med[rows]), collapse = "; ")
  ))
  expect_true(all(abs(log(med[rows[1:3]] / sd)) <= log(1.6)))

  fit <- kr_fit(y ~ env, ~ vm(gen, K):id(env), d, known_matrices = list(K = K))
  kr_expect_surface(
    fit,
    c("sd_gen:env", "sigma"),
    "gen:env",
    3L * n_gen,
    "vm:id"
  )
  expect_identical(
    summary(fit)$random[["gen:env"]]$level[1:2],
    c("g01:E1", "g01:E2")
  )
})
