# The banded Cholesky module of the native Stan route
# (R/stan_chol_banded.R): chol(f, k):g with k below w - 1, G = U D U' with U
# unit lower triangular and non-zero below the diagonal only in its first k
# sub-diagonals, alone and as the outer side of a composition with an inner
# vm() or ar1() structure. Each form is held to the point-value gate (the
# program's log density against a dense R reference at 20 points within
# 1e-8 relative) and shown to fail it on a planted defect.

cb_data <- function() {
  set.seed(20261121)
  # Levels out of alphabetical order, and three cells dropped, so the
  # design is unbalanced and the reference reads each factor's own order.
  d <- expand.grid(
    gen = factor(paste0("g", 1:5)),
    env = factor(c("E2", "E1", "E3", "E4"), levels = c("E2", "E1", "E3", "E4"))
  )
  d <- d[-c(3L, 8L, 14L), ]
  d$x <- stats::rnorm(nrow(d))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(nrow(d))
  d
}

# Three environments over genotypes and times, unbalanced, for the
# compositions.
cb_kron_data <- function() {
  set.seed(20261122)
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
# the data's levels.
cb_K <- function() {
  set.seed(7L)
  lev <- c("g1", "g2", "g3", "g4")
  A <- matrix(stats::rnorm(16L), 4L)
  K <- crossprod(A) / 4 + diag(0.3, 4L)
  dimnames(K) <- list(lev, lev)
  K
}

cb_ir <- function(random, d, prior = NULL) {
  ir <- fb_from_asreml(fixed = y ~ x, random = random, data = d)
  if (is.null(prior)) {
    ir$priors$fixed_sd <- 7.5
    ir$priors$vc_sd <- 0.6
  } else {
    ir$priors <- prior
  }
  .fb_stan_cov_fill(.fb_stan_vm_fill(ir, list(K = cb_K())), d)
}

# The program's log density and the reference at n points, with the largest
# relative difference.
cb_gate <- function(program, ir, d, n = 20L) {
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

# Each form, with its planted defect: the program text replaced, and its
# replacement.
cb_forms <- list(
  k1 = list(
    random = ~ chol(env, 1):gen,
    data = cb_data,
    # Each band entry one diagonal lower: U[a, b] written at U[a + 1, b].
    plant = c("U[a, b] = band[pos];", "U[min(a + 1, w), b] = band[pos];")
  ),
  k2 = list(
    random = ~ chol(env, 2):gen,
    data = cb_data,
    # The band read into the upper triangle, G = U' D U.
    plant = c("U[a, b] = band[pos];", "U[b, a] = band[pos];")
  ),
  k1_vm = list(
    random = ~ chol(env, 1):vm(gen, K),
    data = cb_kron_data,
    # The SDs on the wrong side of U: diag(sd) U, not U diag(sd).
    plant = c("diag_post_multiply(U_1, sd_1)", "diag_pre_multiply(sd_1, U_1)")
  ),
  k1_ar1 = list(
    random = ~ chol(env, 1):ar1(t),
    data = cb_kron_data,
    # The band entries' prior scale doubled.
    plant = c("normal_lpdf(lband_1 | 0, 1)", "normal_lpdf(lband_1 | 0, 2)")
  )
)


# Engine-free -----------------------------------------------------------------

test_that("chol(f, k):g lowers to the banded module for k below w - 1", {
  d <- cb_data()
  module <- function(random) {
    .fb_stan_lowering_plan(cb_ir(random, d))$terms
  }
  expect_identical(module(~ chol(env, 1):gen), "chol_banded")
  expect_identical(module(~ chol(env, 2):gen), "chol_banded")
  # The full order stays with the us module.
  expect_identical(module(~ chol(env):gen), "us")
  expect_identical(module(~ chol(env, 4):gen), "us")
  # k = w - 1: the band covers every entry below the diagonal, and no module
  # takes it.
  err <- tryCatch(module(~ chol(env, 3):gen), error = function(e) e)
  expect_s3_class(err, "flexybayes_refusal")
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "chol(env, 3):gen", fixed = TRUE)
  # Three levels: k = 1 is banded.
  d3 <- d[d$env != "E4", ]
  d3$env <- droplevels(d3$env)
  expect_identical(
    .fb_stan_lowering_plan(cb_ir(~ chol(env, 1):gen, d3))$terms,
    "chol_banded"
  )
})

test_that("the term has w (k + 1) - k (k + 1) / 2 parameters", {
  d <- cb_data()
  count <- function(random, d) {
    ir <- cb_ir(random, d)
    layout <- .fb_stan_chol_banded_reference_layout(ir, 1L, list(frame = d))
    layout$sd$size + layout$lband$size
  }
  expect_identical(count(~ chol(env, 1):gen, d), 7L)
  expect_identical(count(~ chol(env, 2):gen, d), 9L)
  d3 <- d[d$env != "E4", ]
  d3$env <- droplevels(d3$env)
  expect_identical(count(~ chol(env, 1):gen, d3), 5L)
  # The band holds the first k sub-diagonals, by row and then by column.
  expect_identical(
    unname(.fb_stan_chol_banded_pairs(4L, 1L)),
    cbind(c(2L, 3L, 4L), c(1L, 2L, 3L))
  )
  expect_identical(
    unname(.fb_stan_chol_banded_pairs(5L, 2L)),
    cbind(c(2L, 3L, 3L, 4L, 4L, 5L, 5L), c(1L, 1L, 2L, 2L, 3L, 3L, 4L))
  )
  dat <- .fb_stan_data(cb_ir(~ chol(env, 2):gen, d), d, y ~ x)
  expect_identical(dat$B_1, 2L)
  expect_identical(dat$W_1, 4L)
})

test_that("the components are ASReml's estimated chol(env, 1) positions, by name", {
  # ASReml's components of chol(env, 1):gen + env:rep on the das4 data
  # (rownames(summary(fit)$varcomp) of chol1_dasilva4, retry run
  # 20261119_142658). Its start-values table lists every position of the
  # lower triangle and marks E3:E1, E4:E1 and E4:E2 <NotEstimated>: the
  # estimated off-diagonal positions are the first sub-diagonal.
  asreml_terms <- c(
    "env:gen!env_E1:E1",
    "env:gen!env_E2:E1",
    "env:gen!env_E2:E2",
    "env:gen!env_E3:E2",
    "env:gen!env_E3:E3",
    "env:gen!env_E4:E3",
    "env:gen!env_E4:E4",
    "units!R"
  )
  components <- function() {
    d <- expand.grid(
      gen = factor(paste0("G", 1:5)),
      env = factor(paste0("E", 1:4))
    )
    d$y <- seq_len(nrow(d)) / 10
    ir <- .fb_stan_cov_fill(
      fb_from_asreml(fixed = y ~ env, random = ~ chol(env, 1):gen, data = d),
      d
    )
    map <- .fb_stan_canonical_map(ir, "(Intercept)")
    c(.fb_stan_component_names(ir, map, NA_integer_), "sigma")
  }
  expect_identical(components(), .ap_chol_component_name(asreml_terms))
  # Planted: the band read as the first k columns, U[2, 1], U[3, 1], U[4, 1].
  local_mocked_bindings(.fb_stan_chol_banded_pairs = function(w, k) {
    a <- rep(seq_len(w), times = w)
    b <- rep(seq_len(w), each = w)
    keep <- a > b & b <= k
    pairs <- cbind(a = a[keep], b = b[keep])
    pairs[order(pairs[, "a"], pairs[, "b"]), , drop = FALSE]
  })
  expect_false(identical(
    components(),
    .ap_chol_component_name(asreml_terms)
  ))
})

test_that("the readback lists every new slot once, with the prior as ruled", {
  d <- cb_data()
  prior <- fb_prior(
    sigma ~ half_normal(0.9),
    sd(group = "gen") ~ half_normal(1.7)
  )
  for (random in list(~ chol(env, 1):gen, ~ chol(env, 2):gen)) {
    ir <- cb_ir(random, d, prior = prior)
    program <- .fb_emit_stan(ir)
    rb <- .fb_stan_prior_readback(program)
    expect_false(anyDuplicated(rb$parameter) > 0L)
    expected <- list(
      sd_1 = c("fb_half_normal", "1.7"),
      lband_1 = c("normal", "0, 1")
    )
    for (p in names(expected)) {
      hit <- rb[rb$parameter == p, ]
      expect_identical(nrow(hit), 1L, label = p)
      expect_identical(hit$distribution, expected[[p]][[1L]], label = p)
      expect_identical(hit$arguments, expected[[p]][[2L]], label = p)
    }
    slots <- .fb_stan_ir_prior_slots(ir)
    expect_identical(
      slots$target_key[slots$parameter %in% c("sd_1", "lband_1")],
      c("gen", "gen")
    )
    expect_true(.fb_manifest_stan(ir, program)$readback_complete)
  }
  # Under the scalar pair the SDs take lognormal(0, prior_vc_sd), and the
  # band keeps normal(0, 1).
  rb <- .fb_stan_prior_readback(.fb_emit_stan(cb_ir(~ chol(env, 1):gen, d)))
  expect_identical(
    rb$statement[rb$parameter == "sd_1"],
    "target += lognormal_lpdf(sd_1 | 0, 0.6);"
  )
  expect_identical(
    rb$statement[rb$parameter == "lband_1"],
    "target += normal_lpdf(lband_1 | 0, 1);"
  )
  # The default prior covers the term's SDs by its inner factor.
  fb <- fb_from_asreml(fixed = y ~ x, random = ~ chol(env, 1):gen, data = d)
  expect_true("gen" %in% .fb_default_prior_targets(fb)$shared)
})

test_that("a composition takes the banded module as its outer side", {
  d <- cb_kron_data()
  # The SDs and their names take the inner factor's key, as every
  # composition's outer side does.
  cases <- list(
    list(random = ~ chol(env, 1):vm(gen, K), key = "gen"),
    list(random = ~ chol(env, 1):ar1(t), key = "t")
  )
  for (case in cases) {
    random <- case$random
    ir <- cb_ir(random, d)
    plan <- .fb_stan_lowering_plan(ir)
    expect_identical(plan$terms, "kronecker")
    expect_true("chol_banded" %in% plan$helpers)
    program <- .fb_emit_stan(ir)
    rb <- .fb_stan_prior_readback(program)
    expect_identical(
      rb$statement[rb$parameter == "lband_1"],
      "target += normal_lpdf(lband_1 | 0, 1);"
    )
    expect_true(.fb_manifest_stan(ir, program)$readback_complete)
    named <- .fb_stan_kron_draw_names(ir, 1L)$parameters
    expect_identical(
      unname(named[startsWith(named, "U_") | startsWith(named, "D_")]),
      sub(
        "KEY",
        case$key,
        c(
          "D_KEY__envE2",
          "U_KEY__envE1__envE2",
          "D_KEY__envE1",
          "U_KEY__envE3__envE1",
          "D_KEY__envE3"
        ),
        fixed = TRUE
      ),
      label = deparse(random)
    )
  }
})


# The gate --------------------------------------------------------------------

for (name in names(cb_forms)) {
  local({
    form <- cb_forms[[name]]
    test_that(paste0("point-value gate and planted defect: chol ", name), {
      skip_on_cran()
      skip_if_no_native_stan()
      withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
      d <- form$data()
      ir <- cb_ir(form$random, d)
      program <- .fb_emit_stan(ir)
      gate <- cb_gate(program, ir, d)
      expect_length(gate$native, 20L)
      expect_true(all(is.finite(gate$reference)))
      expect_lt(gate$max_relative, 1e-8)

      planted <- sub(form$plant[[1L]], form$plant[[2L]], program, fixed = TRUE)
      expect_false(identical(planted, as.vector(program)))
      defect <- cb_gate(planted, ir, d)
      message(sprintf(
        "chol %s: gate %.3g, planted defect %.3g",
        name,
        gate$max_relative,
        defect$max_relative
      ))
      expect_gt(defect$max_relative, 1e-8)
    })
  })
}

test_that("the gate holds under an fb_prior()", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  prior <- fb_prior(
    sigma ~ half_normal(0.9),
    sd(group = "gen") ~ half_normal(1.7)
  )
  d <- cb_data()
  ir <- cb_ir(~ chol(env, 1):gen, d, prior = prior)
  gate <- cb_gate(.fb_emit_stan(ir), ir, d)
  message(sprintf("chol k1 under fb_prior(): gate %.3g", gate$max_relative))
  expect_lt(gate$max_relative, 1e-8)
})

test_that("chol(f, k) reports U and D of G = U D U' at 20 draws", {
  # The reference is written from the definition: U the identity with the
  # sampled band set at its positions, D the squared SDs.
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- cb_data()
  ir <- cb_ir(~ chol(env, 2):gen, d)
  w <- 4L
  pairs <- rbind(c(2, 1), c(3, 1), c(3, 2), c(4, 2), c(4, 3))
  reported_gap <- function(program) {
    fit <- .fb_stan_sample(
      .fb_stan_compile(program),
      .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)),
      seed = 9L,
      chains = 1L,
      iter_warmup = 100L,
      iter_sampling = 20L,
      sig_figs = 18L
    )
    dm <- unclass(posterior::as_draws_matrix(fit$draws(c(
      "sd_1",
      "lband_1",
      "U_1",
      "D_1"
    ))))
    gaps <- vapply(
      seq_len(nrow(dm)),
      function(r) {
        row <- dm[r, ]
        U_ref <- diag(w)
        U_ref[pairs] <- row[sprintf("lband_1[%d]", 1:5)]
        D_ref <- row[sprintf("sd_1[%d]", seq_len(w))]^2
        U <- matrix(
          row[sprintf(
            "U_1[%d,%d]",
            rep(seq_len(w), w),
            rep(seq_len(w), each = w)
          )],
          w
        )
        D <- row[sprintf("D_1[%d]", seq_len(w))]
        max(
          abs(U - U_ref) / pmax(abs(U_ref), 1),
          abs(D - D_ref) / abs(D_ref)
        )
      },
      numeric(1)
    )
    expect_length(gaps, 20L)
    max(gaps)
  }
  program <- .fb_emit_stan(ir)
  gate <- reported_gap(program)
  expect_lt(gate, 1e-8)

  # Planted: D reported as the SDs, not their squares.
  planted <- sub(
    "vector[W_1] D_1 = square(sd_1);",
    "vector[W_1] D_1 = sd_1;",
    program,
    fixed = TRUE
  )
  expect_false(identical(planted, as.vector(program)))
  defect <- reported_gap(planted)
  message(sprintf(
    "chol(f, k) U and D: gate %.3g, planted defect %.3g",
    gate,
    defect
  ))
  expect_gt(defect, 1e-8)
})


# Full fit --------------------------------------------------------------------

test_that("chol(env, 1):gen fits and reports U and D of the planted G", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  lev <- paste0("E", 1:4)
  U <- diag(4L)
  U[cbind(2:4, 1:3)] <- c(0.6, -0.5, 0.4)
  D <- c(1, 0.5, 0.8, 0.6)
  G <- U %*% diag(D) %*% t(U)
  d <- withr::with_seed(20261124L, {
    u <- matrix(stats::rnorm(40L * 4L), 40L) %*% chol(G)
    d <- expand.grid(
      rep = factor(1:2),
      gen = factor(sprintf("g%02d", 1:40)),
      env = factor(lev, levels = lev)
    )
    d$y <- 10 +
      u[cbind(as.integer(d$gen), as.integer(d$env))] +
      stats::rnorm(nrow(d), sd = 0.3)
    d
  })
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  started <- proc.time()[["elapsed"]]
  fit <- suppressMessages(flexybayes(
    fixed = y ~ env,
    random = ~ chol(env, 1):gen,
    data = d,
    backend = "stan",
    prior_vc_sd = 1,
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    seed = 7L,
    verbose = FALSE
  ))
  message(sprintf(
    "chol(env, 1) fit: %.1f s",
    proc.time()[["elapsed"]] - started
  ))
  rows <- c(
    "D_gen__envE1",
    "U_gen__envE2__envE1",
    "D_gen__envE2",
    "U_gen__envE3__envE2",
    "D_gen__envE3",
    "U_gen__envE4__envE3",
    "D_gen__envE4",
    "sigma"
  )
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, rows)
  expect_true(all(vc$q2.5[startsWith(rows, "D_")] > 0))
  s <- summary(fit)
  expect_identical(s$varcomp$component, rows)
  expect_identical(names(s$random), "env:gen")
  expect_identical(nrow(s$random[["env:gen"]]), 160L)
  expect_true(all(prior_summary(fit)$slots$readback_agrees))
  expect_true(fit$extras$manifest$readback_complete)
  # Each D row's prior cell names the SD prior, each U row the band's.
  expect_true(all(
    s$varcomp$prior[startsWith(rows, "D_")] == "lognormal(0, 1)"
  ))
  expect_true(all(s$varcomp$prior[startsWith(rows, "U_")] == "normal(0, 1)"))

  # The posterior medians of U and D recover the planted values: each D
  # within a factor of 1.6, each band entry within 0.35.
  med <- vc$estimate[seq_len(7L)]
  names(med) <- rows[seq_len(7L)]
  truth <- c(D[1], 0.6, D[2], -0.5, D[3], 0.4, D[4])
  is_d <- startsWith(names(med), "D_")
  expect_true(all(abs(log(med[is_d] / truth[is_d])) <= log(1.6)))
  expect_true(all(abs(med[!is_d] - truth[!is_d]) <= 0.35))
})


# SBC node --------------------------------------------------------------------

# The SBC design of the banded module: 4 environments by 6 genotypes, two
# rows a cell, one covariate, the scalar prior pair.
cb_sbc_config <- function(random = ~ chol(env, 1):gen) {
  d <- .fb_with_seed(20261123L, {
    d <- expand.grid(
      rep = factor(1:2),
      gen = factor(sprintf("g%d", 1:6)),
      env = factor(c("E1", "E2", "E3", "E4"))
    )
    d$x <- round(stats::rnorm(nrow(d)), 3L)
    d$y <- 0
    d
  })
  ir <- .fb_stan_cov_fill(
    .fb_from_asreml_impl(
      fixed = y ~ x,
      random = random,
      data = d,
      prior_fixed_sd = 1,
      prior_vc_sd = 0.5
    ),
    d
  )
  sbc_config(ir, d)
}

test_that("the SBC banded node draws from the prior slots and forms the effects", {
  config <- cb_sbc_config()
  expect_identical(.fb_stan_term_module_ids(config$ir), "chol_banded")
  sim <- .fb_with_seed(2L, sbc_simulate(config))
  v <- sim$values
  expect_identical(
    sim$rank,
    c(
      "b[1]",
      "b[2]",
      "sd_1[1]",
      "sd_1[2]",
      "U_1[2,1]",
      "U_1[3,2]",
      "u_1[1]",
      "u_1[2]",
      "sigma"
    )
  )
  expect_true(all(sprintf("u_1[%d]", 1:24) %in% names(v)))
  expect_true(all(sprintf("lband_1[%d]", 1:3) %in% names(v)))
  expect_identical(
    unname(v[c("U_1[2,1]", "U_1[3,2]", "U_1[4,3]")]),
    unname(v[sprintf("lband_1[%d]", 1:3)])
  )
  # The rows reach their cell's effect, environment fastest.
  truth <- matrix(v, nrow = 1L, dimnames = list(NULL, names(v)))
  eta <- drop(sbc_eta(config, sim$nodes, truth))
  cell <- as.integer(config$design$data$env) +
    4L * (as.integer(config$design$data$gen) - 1L)
  expect_equal(
    eta,
    v[["b[1]"]] +
      v[["b[2]"]] * config$design$data$x +
      v[sprintf("u_1[%d]", cell)],
    ignore_attr = TRUE,
    tolerance = 1e-12
  )
  # The band's prior is the slot's normal(0, 1): many draws have SD near 1.
  draws <- .fb_with_seed(4L, {
    vapply(
      seq_len(1000L),
      function(s) sbc_simulate(config)$values[["lband_1[1]"]],
      numeric(1)
    )
  })
  expect_equal(stats::sd(draws), 1, tolerance = 0.06)
})
