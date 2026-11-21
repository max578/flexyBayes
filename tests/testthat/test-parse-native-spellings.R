# The five ASReml spellings only the native Stan route parameterises:
# idv(), corgh(), chol(), ar1v() and ar1h().
#
# Each reads into the IR node of the plain structure it shares a covariance
# family with (id(), us(), ar1()) and carries a field naming its
# parameterisation: `spelled` for idv(), `param` and `rank` for corgh() and
# chol(), `variance` for ar1v() and ar1h() (`row_variance` / `col_variance`
# on the fields built from them). INLA and brms refuse every one of them by
# name, and the native route refuses each until a module lowers it, so no
# engine fits the plain structure in its place.

.ns_data <- function(n_env = 4L, n_gen = 6L) {
  set.seed(41L)
  d <- expand.grid(
    rep = factor(seq_len(2L)),
    gen = factor(seq_len(n_gen)),
    env = factor(paste0("E", seq_len(n_env)))
  )
  d$y <- stats::rnorm(nrow(d), 10, 2)
  d
}

.ns_grid <- function(n_row = 6L, n_col = 5L) {
  set.seed(42L)
  g <- expand.grid(
    row = factor(seq_len(n_row)),
    col = factor(seq_len(n_col))
  )
  g$trial <- factor(rep(c("A", "B"), length.out = nrow(g)))
  g$y <- stats::rnorm(nrow(g))
  g
}

.ns_term <- function(random, data = .ns_data()) {
  terms <- .parse_formula(random, data)
  expect_length(terms, 1L)
  terms[[1L]]
}

.ns_condition <- function(random, data = .ns_data()) {
  tryCatch(.parse_formula(random, data), error = function(e) e)
}

# The condition a public call raises, or NULL when it does not refuse.
.ns_refusal <- function(..., backend) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE
  )
  res <- tryCatch(
    suppressMessages(flexybayes(
      ...,
      backend = backend,
      return_code = TRUE,
      verbose = FALSE
    )),
    error = function(e) e
  )
  if (inherits(res, "error")) res else NULL
}

# Each new spelling as a model, with the data it needs.
.ns_cases <- function() {
  d <- .ns_data()
  g <- .ns_grid()
  list(
    idv = list(fixed = y ~ 1, random = ~ idv(rep), data = d),
    corgh = list(fixed = y ~ env, random = ~ corgh(env):gen, data = d),
    chol_full = list(fixed = y ~ env, random = ~ chol(env):gen, data = d),
    chol_k = list(fixed = y ~ env, random = ~ chol(env, 2):gen, data = d),
    ar1v_random = list(fixed = y ~ 1, random = ~ ar1v(row), data = g),
    ar1h_random = list(fixed = y ~ 1, random = ~ ar1h(row), data = g),
    ar1v_residual = list(
      fixed = y ~ 1,
      residual = ~ ar1v(col):ar1(row),
      data = g
    ),
    ar1h_residual = list(
      fixed = y ~ 1,
      residual = ~ ar1h(col):ar1(row),
      data = g
    )
  )
}

.ns_ir <- function(case) {
  args <- c(case, list(family = "gaussian"))
  if (is.null(args$random)) {
    args$random <- NULL
  }
  suppressWarnings(do.call(fb_from_asreml, args))
}

# --- parse: one existing node, one field -------------------------------- #

test_that("idv(f) reads into the id node with its spelling kept", {
  t_idv <- .ns_term(~ idv(rep))
  t_id <- .ns_term(~ id(rep))
  expect_identical(t_idv$type, "ide")
  expect_identical(t_idv$spelled, "idv")
  expect_identical(t_idv$var_levels, c("1", "2"))
  expect_null(t_id$spelled)
  t_idv$spelled <- NULL
  expect_identical(t_idv, t_id)
})

test_that("corgh(f):g reads into us_gxe with param = corgh", {
  t_c <- .ns_term(~ corgh(env):gen)
  t_us <- .ns_term(~ us(env):gen)
  expect_identical(t_c$type, "us_gxe")
  expect_identical(t_c$param, "corgh")
  expect_null(t_c$rank)
  expect_identical(t_c$outer_levels, paste0("E", 1:4))
  expect_identical(t_c$n_inner, 6L)
  expect_null(t_us$param)
  t_c$param <- NULL
  expect_identical(t_c[order(names(t_c))], t_us[order(names(t_us))])
})

test_that("chol(f):g is the full order and chol(f, k):g keeps k", {
  full <- .ns_term(~ chol(env):gen)
  expect_identical(full$type, "us_gxe")
  expect_identical(full$param, "chol")
  expect_identical(full$rank, 4L)
  # k = w is the full order, the same node as chol(f).
  at_w <- .ns_term(~ chol(env, 4):gen)
  expect_identical(at_w[order(names(at_w))], full[order(names(full))])
  reduced <- .ns_term(~ chol(env, 1):gen)
  expect_identical(reduced$rank, 1L)
  expect_identical(.ns_term(~ chol(env, 3):gen)$rank, 3L)
  # The bare spelling reads into the us node.
  bare <- .ns_term(~ chol(env, 2))
  expect_identical(bare$type, "us")
  expect_identical(bare$param, "chol")
  expect_identical(bare$rank, 2L)
  expect_identical(.ns_term(~ corgh(env))$param, "corgh")
})

test_that("chol(f, k) refuses an order that is not 1 <= k <= levels", {
  for (case in c(
    "chol(env, 5):gen",
    "chol(env, 0):gen",
    "chol(env, k):gen",
    "chol(env, 1.5):gen",
    "chol(env, \"2\"):gen",
    "chol(env, TRUE):gen"
  )) {
    err <- .ns_condition(stats::as.formula(paste("~", case)))
    expect_s3_class(err, "flexybayes_refusal_chol_rank_invalid")
    expect_identical(err$reason_code, "chol_rank_invalid", label = case)
  }
  err <- .ns_condition(~ chol(env, 5):gen)
  expect_match(conditionMessage(err), "1 <= k <= 4", fixed = TRUE)
})

test_that("the new spellings take the argument shape ASReml gives them", {
  for (case in c("idv()", "corgh()", "ar1v()", "ar1h()", "chol()")) {
    err <- .ns_condition(stats::as.formula(paste("~", case)))
    expect_s3_class(err, "flexybayes_refusal_grammar_arity_too_few")
  }
  for (case in c("idv(a, b)", "corgh(a, b)", "ar1v(a, b)", "ar1h(a, b)")) {
    err <- .ns_condition(stats::as.formula(paste("~", case)))
    expect_s3_class(err, "flexybayes_refusal_grammar_arity_too_many")
  }
  err <- .ns_condition(~ chol(env, 2, 3):gen)
  expect_s3_class(err, "flexybayes_refusal_grammar_arity_too_many")
})

test_that("ar1v() and ar1h() read into the ar1 node with the variance named", {
  g <- .ns_grid()
  v <- .ns_term(~ ar1v(row), g)
  h <- .ns_term(~ ar1h(row), g)
  expect_identical(v$type, "ar1")
  expect_identical(v$variance, "single")
  expect_identical(h$variance, "per_level")
  expect_identical(v$var, "row")
})

test_that("ar1v() and ar1h() carry the variance onto the separable field", {
  g <- .ns_grid()
  plain <- .ns_term(~ ar1(col):ar1(row), g)
  v <- .ns_term(~ ar1v(col):ar1(row), g)
  h <- .ns_term(~ ar1h(col):ar1(row), g)
  expect_identical(v$type, "ar1_spatial")
  expect_identical(v$row_var, "col")
  expect_identical(v$col_var, "row")
  expect_true(v$col_ar1)
  expect_identical(v$row_variance, "single")
  expect_null(v$col_variance)
  expect_identical(h$row_variance, "per_level")
  v$row_variance <- NULL
  expect_identical(v, plain)
  # Written on the second factor, and in the grouped and per-trial forms.
  expect_identical(
    .ns_term(~ ar1(row):ar1h(col), g)$col_variance,
    "per_level"
  )
  expect_identical(.ns_term(~ trial:ar1v(row), g)$row_variance, "single")
  expect_identical(
    .ns_term(~ at(trial):ar1v(row):ar1(col), g)$row_variance,
    "single"
  )
  expect_identical(
    .ns_term(~ id(trial):ar1(row):ar1h(col), g)$col_variance,
    "per_level"
  )
})

test_that("the residual ar1v() and ar1h() fields reach the IR with the variance", {
  g <- .ns_grid()
  for (fn in c("ar1v", "ar1h")) {
    fb <- suppressWarnings(fb_from_asreml(
      fixed = y ~ 1,
      residual = stats::as.formula(paste0("~", fn, "(col):ar1(row)")),
      data = g,
      family = "gaussian"
    ))
    field <- Filter(function(t) isTRUE(t$residual), fb$random_terms)
    expect_length(field, 1L)
    expect_identical(
      field[[1L]]$row_variance,
      if (fn == "ar1v") "single" else "per_level"
    )
    expect_true(isTRUE(fb$residual_terms[[1L]]$nugget_free))
  }
})

test_that("an idv() factor inside an interaction is recorded on the node", {
  expect_identical(.ns_term(~ us(env):idv(gen))$part_spelled, "idv")
  expect_identical(.ns_term(~ env:idv(gen))$part_spelled, "idv")
  expect_null(.ns_term(~ us(env):id(gen))$part_spelled)
})

test_that("the plain spellings carry no parameterisation field", {
  g <- .ns_grid()
  plain <- c(
    .parse_formula(~ id(rep) + us(env):gen + us(env), .ns_data()),
    .parse_formula(~ ar1(row) + ar1(col):ar1(row) + trial:ar1(row), g)
  )
  for (t in plain) {
    expect_false(.fb_term_native_only(t), label = t$type)
    expect_identical(.fb_stan_term_parameterisation(t), "")
  }
})

# --- INLA and brms refuse each by name ---------------------------------- #

# backend = "auto" sends these spellings to native Stan
# (test-auto-route-native-only.R).
test_that("INLA and brms refuse every new spelling by name", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("brms")
  cases <- .ns_cases()
  for (nm in names(cases)) {
    for (engine in c("inla", "brms")) {
      err <- do.call(.ns_refusal, c(cases[[nm]], list(backend = engine)))
      label <- paste(nm, "on", engine)
      expect_s3_class(err, "flexybayes_refusal")
      expect_identical(
        err$reason_code,
        "structure_native_stan_only",
        label = label
      )
      expect_match(
        conditionMessage(err),
        "backend = \"stan\"",
        fixed = TRUE,
        label = label
      )
    }
  }
})

test_that("the INLA gate and the brms predicate refuse the new fields themselves", {
  cases <- .ns_cases()
  for (nm in names(cases)) {
    fb <- .ns_ir(cases[[nm]])
    gated <- lgm_gate(fb)
    expect_s3_class(gated, "lgm_refusal")
    expect_identical(
      gated$primary_rule,
      "structure_native_stan_only",
      label = nm
    )
    expect_identical(
      gated$failures[[1L]]$reason_code,
      "structure_native_stan_only"
    )
    cap <- .backend_can_fit("brms", fb)
    expect_false(cap$ok)
    expect_identical(cap$reason_code, "structure_native_stan_only", label = nm)
  }
})

test_that("a direct emit on INLA or brms refuses instead of writing the plain structure", {
  cases <- .ns_cases()
  for (nm in names(cases)) {
    fb <- .ns_ir(cases[[nm]])
    err <- tryCatch(.fb_to_brms_formula(fb), error = function(e) e)
    expect_s3_class(err, "flexybayes_refusal_structure_native_stan_only")
    err <- tryCatch(
      emit_inla(fb, cases[[nm]]$data, return_code = TRUE, verbose = FALSE),
      error = function(e) e
    )
    expect_s3_class(err, "flexybayes_refusal_structure_native_stan_only")
  }
})

test_that("idv() inside an interaction is refused on INLA and brms too", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("brms")
  d <- .ns_data()
  for (engine in c("inla", "brms")) {
    err <- .ns_refusal(
      y ~ env,
      random = ~ env:idv(gen),
      data = d,
      backend = engine
    )
    expect_s3_class(err, "flexybayes_refusal_structure_native_stan_only")
    expect_match(conditionMessage(err), "idv()", fixed = TRUE)
  }
})

# --- the native route refuses each until a module lowers it -------------- #

test_that("the native Stan route refuses every new spelling as not lowered", {
  # The residual ar1v() and ar1h() fields are lowered by the separable
  # residual module (test-stan-separable.R), idv() by the id module,
  # corgh() and the full-order chol() by the us module
  # (test-stan-correlated.R), and chol(f, k) with k below w - 1 by the
  # banded module (test-stan-chol-banded.R).
  cases <- .ns_cases()
  lowered <- c(
    "ar1v_residual",
    "ar1h_residual",
    "idv",
    "corgh",
    "chol_full",
    "chol_k"
  )
  cases <- cases[setdiff(names(cases), lowered)]
  for (nm in names(cases)) {
    err <- do.call(.ns_refusal, c(cases[[nm]], list(backend = "stan")))
    expect_s3_class(err, "flexybayes_refusal")
    expect_identical(err$reason_code, "native_stan_not_lowered", label = nm)
    # The message names the spelling, not the plain node it reads into, and
    # does not send the user to an engine that refuses it too.
    expect_false(grepl(
      "backend = \"inla\"",
      conditionMessage(err),
      fixed = TRUE
    ))
    err_ir <- tryCatch(.fb_emit_stan(.ns_ir(cases[[nm]])), error = function(e) {
      e
    })
    expect_identical(err_ir$reason_code, "native_stan_not_lowered", label = nm)
  }
  # With the us and banded modules set aside, a chol(f, k) refusal names
  # the spelling with its order.
  modules <- .fb_stan_modules()
  modules$us <- NULL
  modules$chol_banded <- NULL
  local_mocked_bindings(.fb_stan_modules = function() modules)
  err <- .ns_refusal(
    y ~ env,
    random = ~ chol(env, 3):gen,
    data = .ns_data(),
    backend = "stan"
  )
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "chol(env, 3):gen", fixed = TRUE)
})

test_that("a us module that does not list corgh never receives a corgh term", {
  # The package's own us and banded chol modules are set aside, so the
  # stub is the only module that can take a us_gxe term.
  modules <- .fb_stan_modules()
  modules$us <- NULL
  modules$chol_banded <- NULL
  stub <- modules$id
  stub$id <- "us_stub"
  stub$term_types <- "us_gxe"
  with_stub <- c(modules, list(us_stub = stub))
  local_mocked_bindings(.fb_stan_modules = function() with_stub)
  d <- .ns_data()
  plain <- suppressWarnings(fb_from_asreml(
    fixed = y ~ env,
    random = ~ us(env):gen,
    data = d
  ))
  expect_identical(.fb_stan_term_module_ids(plain), "us_stub")
  for (rf in list(~ corgh(env):gen, ~ chol(env):gen, ~ chol(env, 2):gen)) {
    fb <- suppressWarnings(fb_from_asreml(
      fixed = y ~ env,
      random = rf,
      data = d
    ))
    err <- tryCatch(.fb_stan_term_module_ids(fb), error = function(e) e)
    expect_identical(err$reason_code, "native_stan_not_lowered")
  }
  # A module selects a parameterisation by listing its key.
  stub$parameterisations <- c("", "param=corgh")
  with_corgh <- c(modules, list(us_stub = stub))
  local_mocked_bindings(.fb_stan_modules = function() with_corgh)
  fb <- suppressWarnings(fb_from_asreml(
    fixed = y ~ env,
    random = ~ corgh(env):gen,
    data = d
  ))
  expect_identical(.fb_stan_term_module_ids(fb), "us_stub")
  expect_identical(
    .fb_stan_term_parameterisation(fb$random_terms[[1L]]),
    "param=corgh"
  )
})

test_that("the id module takes an idv() term by listing its key", {
  fb <- .ns_ir(.ns_cases()$idv)
  expect_identical(
    .fb_stan_term_parameterisation(fb$random_terms[[1L]]),
    "spelled=idv"
  )
  expect_identical(.fb_stan_term_module_ids(fb), "id")
  # Without the key in its list, the id module leaves the term alone.
  modules <- .fb_stan_modules()
  modules$id$parameterisations <- NULL
  local_mocked_bindings(.fb_stan_modules = function() modules)
  err <- tryCatch(.fb_stan_term_module_ids(fb), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
})
