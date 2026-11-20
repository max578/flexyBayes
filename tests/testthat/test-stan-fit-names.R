# The fit surface of the native Stan route's diagonal and correlated
# covariance modules (R/stan_diag.R, R/stan_correlated.R): the canonical
# names of their draws, the variance-component table a full fit reports,
# and the scale of each row (a standard deviation, not a variance; a
# correlation, not a covariance).
#
# Three oracles. ASReml-R's own component names for the same models, read
# from the unit 2.3 ASReml bank (ASReml-R 4.2.0.482, run 20261119_131843)
# and mapped by .ap_component_name() (helper-asreml-names.R). The INLA
# route's names for the models it fits. The values a simulation planted,
# which a short fit recovers within a factor of 1.6 on a standard deviation
# and 0.35 on a correlation. Each check is shown to fail on a planted
# defect in the module's names or in the scale.

# The bank's components ----------------------------------------------------

# Transcribed from `rownames(fit$varcomp)` and `fit$varcomp$component` of
# the bank's fits idh_d07, cor_d07, corh_d07 and us_das4, and of corgh_d07
# from the retry run 20261119_133455. The d07 data have environments C1 to
# C3, the das4 data E1 to E4.
.fn_bank <- list(
  idh = list(
    random = ~ idh(env):gen,
    levels = paste0("C", 1:3),
    term = c("env:gen!env_C1", "env:gen!env_C2", "env:gen!env_C3", "units!R")
  ),
  cor = list(
    random = ~ cor(env):gen,
    levels = paste0("C", 1:3),
    term = c("env:gen", "env:gen!env!cor", "units!R")
  ),
  corh = list(
    random = ~ corh(env):gen,
    levels = paste0("C", 1:3),
    term = c(
      "env:gen!env!cor",
      "env:gen!env_C1",
      "env:gen!env_C2",
      "env:gen!env_C3",
      "units!R"
    )
  ),
  corgh = list(
    random = ~ corgh(env):gen,
    levels = paste0("C", 1:3),
    term = c(
      "env:gen!env!C2:!env!C1.cor",
      "env:gen!env!C3:!env!C1.cor",
      "env:gen!env!C3:!env!C2.cor",
      "env:gen!env_C1",
      "env:gen!env_C2",
      "env:gen!env_C3",
      "units!R"
    )
  ),
  us = list(
    random = ~ us(env):gen,
    levels = paste0("E", 1:4),
    term = c(
      "env:gen!env_E1:E1",
      "env:gen!env_E2:E1",
      "env:gen!env_E2:E2",
      "env:gen!env_E3:E1",
      "env:gen!env_E3:E2",
      "env:gen!env_E3:E3",
      "env:gen!env_E4:E1",
      "env:gen!env_E4:E2",
      "env:gen!env_E4:E3",
      "env:gen!env_E4:E4",
      "units!R"
    ),
    component = c(
      0.55850972,
      0.24758326,
      0.12215083,
      0.21026095,
      0.10092237,
      0.16781951,
      0.18553859,
      0.16500461,
      0.20714416,
      0.77702137,
      0.74733868
    )
  )
)

# The IR of a model over the given levels of env, its terms filled.
.fn_ir <- function(random, levels) {
  d <- expand.grid(gen = factor(paste0("G", 1:5)), env = factor(levels))
  d$y <- seq_len(nrow(d)) / 10
  .fb_stan_cov_fill(
    fb_from_asreml(fixed = y ~ env, random = random, data = d),
    d
  )
}

# The component names a native fit of the IR reports, in table order.
.fn_components <- function(ir) {
  map <- .fb_stan_canonical_map(ir, "(Intercept)")
  c(.fb_stan_component_names(ir, map, NA_integer_), "sigma")
}

test_that("each module's components are ASReml's, by name", {
  for (nm in names(.fn_bank)) {
    b <- .fn_bank[[nm]]
    ir <- .fn_ir(b$random, b$levels)
    expect_setequal(.fn_components(ir), .ap_component_name(b$term))
  }
})

test_that("chol() components are ASReml's chol() positions, by name", {
  # ASReml's parameter table for chol(env, 1):gen on the das4 data (the
  # start-values table of the retry run 20261119_142658) lists every
  # position of the lower triangle, those outside order 1 marked
  # <NotEstimated>; at the full order every position is estimated.
  asreml_terms <- c(
    "env:gen!env_E1:E1",
    "env:gen!env_E2:E1",
    "env:gen!env_E2:E2",
    "env:gen!env_E3:E1<NotEstimated>",
    "env:gen!env_E3:E2",
    "env:gen!env_E3:E3",
    "env:gen!env_E4:E1<NotEstimated>",
    "env:gen!env_E4:E2<NotEstimated>",
    "env:gen!env_E4:E3",
    "env:gen!env_E4:E4",
    "units!R"
  )
  term <- sub("<NotEstimated>", "", asreml_terms, fixed = TRUE)
  ir <- .fn_ir(~ chol(env):gen, paste0("E", 1:4))
  expect_identical(.fn_components(ir), .ap_chol_component_name(term))
  # Planted: the module names U[a, b] with the earlier level first.
  named <- .fb_stan_cc_draw_names
  transposed <- function(ir, i) {
    out <- named(ir, i)
    p <- out$parameters
    hit <- startsWith(p, "U_")
    p[hit] <- sub("^(U_[^_]+)__(.+)__(.+)$", "\\1__\\3__\\2", p[hit])
    out$parameters <- p
    out
  }
  local_mocked_bindings(.fb_stan_cc_draw_names = transposed)
  expect_false(identical(
    .fn_components(.fn_ir(~ chol(env):gen, paste0("E", 1:4))),
    .ap_chol_component_name(term)
  ))
})

test_that("idv() takes ASReml's name for it, rep!rep where id() has rep", {
  # idv_john and id_john in the bank: ~ idv(rep) + rep:block and
  # ~ id(rep) + rep:block, with the same log-likelihood.
  d <- expand.grid(rep = factor(c("R1", "R2", "R3")), plot = 1:4)
  d$y <- seq_len(nrow(d)) / 10
  for (case in list(
    list(random = ~ idv(rep), term = c("rep!rep", "units!R")),
    list(random = ~ id(rep), term = c("rep", "units!R"))
  )) {
    ir <- fb_from_asreml(fixed = y ~ 1, random = case$random, data = d)
    expect_identical(.fn_components(ir), .ap_component_name(case$term))
  }
})

test_that("a us() covariance becomes the correlation of its two levels", {
  b <- .fn_bank$us
  v <- .ap_component_value(b$term, b$component)
  expect_equal(
    v[["cor_gen__envE1__envE2"]],
    0.24758326 / sqrt(0.55850972 * 0.12215083),
    tolerance = 1e-12
  )
  expect_equal(v[["sd_gen__envE4"]], sqrt(0.77702137), tolerance = 1e-12)
  expect_equal(v[["sigma"]], sqrt(0.74733868), tolerance = 1e-12)
})

test_that("the name check fails when the module transposes a correlation", {
  # Planted: each correlation named with the later level first.
  named <- .fb_stan_cc_draw_names
  transposed <- function(ir, i) {
    out <- named(ir, i)
    p <- out$parameters
    hit <- startsWith(p, "cor_")
    p[hit] <- sub("^(cor_[^_]+)__(.+)__(.+)$", "\\1__\\3__\\2", p[hit])
    out$parameters <- p
    out
  }
  local_mocked_bindings(.fb_stan_cc_draw_names = transposed)
  b <- .fn_bank$us
  stated <- .fn_components(.fn_ir(b$random, b$levels))
  expect_false(setequal(stated, .ap_component_name(b$term)))
  expect_true("cor_gen__envE2__envE1" %in% stated)
})


# Live fits ------------------------------------------------------------------

# A genotype-by-environment trial with its effects drawn from G, the
# covariance among environments, and a small residual.
.fn_gxe <- function(sd, cor, n_gen = 40L, seed = 20261120L) {
  w <- length(sd)
  lev <- paste0("E", seq_len(w))
  G <- diag(sd, w) %*% cor %*% diag(sd, w)
  withr::with_seed(seed, {
    u <- matrix(stats::rnorm(n_gen * w), n_gen) %*% chol(G)
    d <- expand.grid(
      rep = factor(1:2),
      gen = factor(sprintf("g%02d", seq_len(n_gen))),
      env = factor(lev, levels = lev)
    )
    d$y <- 10 +
      u[cbind(as.integer(d$gen), as.integer(d$env))] +
      stats::rnorm(nrow(d), sd = 0.3)
  })
  d
}

# A field of n_row x n_col plots with an AR1 x AR1 effect, or an AR1 effect
# along row repeated independently over the columns.
.fn_field <- function(rho_row, rho_col, sd, n_row, n_col, seed = 20261121L) {
  ar1 <- function(r, n) r^abs(outer(seq_len(n), seq_len(n), "-"))
  withr::with_seed(seed, {
    u <- t(chol(ar1(rho_row, n_row))) %*%
      matrix(stats::rnorm(n_row * n_col), n_row) %*%
      chol(ar1(rho_col, n_col))
    d <- expand.grid(row = factor(seq_len(n_row)), col = factor(seq_len(n_col)))
    d$y <- 5 + sd * as.vector(u) + stats::rnorm(nrow(d), sd = 0.3)
  })
  d
}

.fn_fit <- function(fixed, random, data) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  suppressMessages(flexybayes(
    fixed = fixed,
    random = random,
    data = data,
    backend = "stan",
    prior_vc_sd = 1,
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    seed = 7L,
    na_action = "omit",
    verbose = FALSE
  ))
}

# Posterior medians by component, from the draws under the names the
# module states at the time of the call, so a planted naming defect is read
# from the same draws.
.fn_medians <- function(fit) {
  ir <- .fb_stan_cov_fill(.fb_fit_ir(fit), fit$data)
  dm <- posterior::as_draws_matrix(.fb_stan_canonical_draws(fit))
  map <- .fb_stan_canonical_map(ir, fit$extras$model_info$fixed_names)
  cmp <- c(.fb_stan_component_names(ir, map, NA_integer_), "sigma")
  apply(unclass(dm[, cmp, drop = FALSE]), 2L, stats::median)
}

# The gap of each planted value: |log(median / truth)| for a standard
# deviation, |median - truth| for a correlation. NA for a name the fit
# lacks.
.fn_gap <- function(med, truth) {
  m <- unname(med[names(truth)])
  is_sd <- startsWith(names(truth), "sd_")
  gap <- abs(m - truth)
  gap[is_sd] <- abs(log(m[is_sd] / truth[is_sd]))
  stats::setNames(gap, names(truth))
}

.fn_recovered <- function(med, truth) {
  gap <- .fn_gap(med, truth)
  lim <- ifelse(startsWith(names(truth), "sd_"), log(1.6), 0.35)
  !anyNA(gap) && all(gap <= lim)
}

.fn_expect_recovered <- function(med, truth, label) {
  gap <- .fn_gap(med, truth)
  expect_true(
    .fn_recovered(med, truth),
    label = paste(
      label,
      paste(sprintf("%s %.2f", names(gap), gap), collapse = "; ")
    )
  )
}

# The checks every module's fit carries: the table's rows are the stated
# names, standard deviations positive and correlations inside (-1, 1),
# summary(), ranef() and the prior read-back agree with it, and the planted
# values are recovered.
.fn_expect_surface <- function(fit, rows, truth, group, n_levels, label) {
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
  .fn_expect_recovered(.fn_medians(fit), truth, label)
}

test_that("idh(env):gen reports one SD per environment, and at(env, levels) its kept ones", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  sd <- c(0.4, 2.5, 4)
  d <- .fn_gxe(sd, diag(3))
  started <- proc.time()[["elapsed"]]
  fit <- .fn_fit(y ~ env, ~ idh(env):gen, d)
  message(sprintf("idh fit: %.1f s", proc.time()[["elapsed"]] - started))
  rows <- c(paste0("sd_gen__envE", 1:3), "sigma")
  truth <- stats::setNames(c(sd, 0.3), rows)
  .fn_expect_surface(fit, rows, truth, "env:gen", 120L, "idh")
  expect_identical(
    summary(fit)$random[["env:gen"]]$level[1:4],
    c("E1:g01", "E2:g01", "E3:g01", "E1:g02")
  )

  # Planted: a variance reported under a standard deviation's name.
  med <- .fn_medians(fit)
  expect_false(.fn_recovered(med^2, truth))
  # Planted: each SD named after the next level.
  named <- .fb_stan_diag_draw_names
  rotated <- function(ir, i) {
    out <- named(ir, i)
    out$parameters[] <- out$parameters[c(2:3, 1L)]
    out
  }
  local_mocked_bindings(.fb_stan_diag_draw_names = rotated)
  expect_false(.fn_recovered(.fn_medians(fit), truth))
})

test_that("at(env, levels):gen reports the kept levels only", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  sd <- c(0.4, 2.5, 4)
  d <- .fn_gxe(sd, diag(3))
  fit <- .fn_fit(y ~ env, ~ at(env, c("E3", "E2")):gen, d)
  rows <- c("sd_gen__envE3", "sd_gen__envE2", "sigma")
  # The effects in E1, which the term leaves out, are read as residual, so
  # sigma is not the planted 0.3 and is not compared.
  truth <- stats::setNames(c(4, 2.5), rows[1:2])
  .fn_expect_surface(fit, rows, truth, "env:gen", 80L, "at")
  # The rows in E1 take no effect from the term: their fitted values are
  # the environment's mean.
  e1 <- d$env == "E1"
  expect_equal(
    unique(round(stats::fitted(fit)[e1], 10)),
    round(unname(coef(fit)[["(Intercept)"]]), 10)
  )
})

test_that("us(env):gen reports SDs and correlations under the shared names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  sd <- c(0.4, 2.5, 4)
  cor <- matrix(c(1, 0.8, -0.5, 0.8, 1, 0, -0.5, 0, 1), 3)
  d <- .fn_gxe(sd, cor)
  started <- proc.time()[["elapsed"]]
  fit <- .fn_fit(y ~ env, ~ us(env):gen, d)
  message(sprintf("us fit: %.1f s", proc.time()[["elapsed"]] - started))
  rows <- c(
    paste0("sd_gen__envE", 1:3),
    "cor_gen__envE1__envE2",
    "cor_gen__envE1__envE3",
    "cor_gen__envE2__envE3",
    "sigma"
  )
  truth <- stats::setNames(c(sd, 0.8, -0.5, 0, 0.3), rows)
  .fn_expect_surface(fit, rows, truth, "env:gen", 120L, "us")

  # Planted: the correlations named in the wrong pair order. Program order
  # Omega[2,1], Omega[3,1], Omega[3,2] read as E1:E2, E2:E3, E1:E3.
  named <- .fb_stan_cc_draw_names
  misread <- function(ir, i) {
    out <- named(ir, i)
    hit <- which(startsWith(out$parameters, "cor_"))
    out$parameters[hit] <- out$parameters[hit[c(1L, 3L, 2L)]]
    out
  }
  local_mocked_bindings(.fb_stan_cc_draw_names = misread)
  expect_false(.fn_recovered(.fn_medians(fit), truth))
})

test_that("corgh(env):gen reports SDs and correlations under the shared names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  sd <- c(0.4, 2.5, 4)
  cor <- matrix(c(1, 0.8, -0.5, 0.8, 1, 0, -0.5, 0, 1), 3)
  d <- .fn_gxe(sd, cor)
  fit <- .fn_fit(y ~ env, ~ corgh(env):gen, d)
  rows <- c(
    paste0("sd_gen__envE", 1:3),
    "cor_gen__envE1__envE2",
    "cor_gen__envE1__envE3",
    "cor_gen__envE2__envE3",
    "sigma"
  )
  truth <- stats::setNames(c(sd, 0.8, -0.5, 0, 0.3), rows)
  .fn_expect_surface(fit, rows, truth, "env:gen", 120L, "corgh")
  # Planted: each SD named after the next level.
  named <- .fb_stan_cc_draw_names
  rotated <- function(ir, i) {
    out <- named(ir, i)
    hit <- which(startsWith(out$parameters, "sd_"))
    out$parameters[hit] <- out$parameters[hit[c(2:3, 1L)]]
    out
  }
  local_mocked_bindings(.fb_stan_cc_draw_names = rotated)
  expect_false(.fn_recovered(.fn_medians(fit), truth))
})

test_that("chol(env):gen reports U and D, from which G is recovered", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  sd <- c(0.4, 2.5, 4)
  cor <- matrix(c(1, 0.8, -0.5, 0.8, 1, 0, -0.5, 0, 1), 3)
  d <- .fn_gxe(sd, cor)
  started <- proc.time()[["elapsed"]]
  fit <- .fn_fit(y ~ env, ~ chol(env):gen, d)
  message(sprintf("chol fit: %.1f s", proc.time()[["elapsed"]] - started))
  rows <- c(
    "D_gen__envE1",
    "U_gen__envE2__envE1",
    "D_gen__envE2",
    "U_gen__envE3__envE1",
    "U_gen__envE3__envE2",
    "D_gen__envE3",
    "sigma"
  )
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, rows)
  expect_true(all(vc$q2.5[startsWith(rows, "D_")] > 0))
  s <- summary(fit)
  expect_identical(s$varcomp$component, rows)
  expect_identical(names(s$random), "env:gen")
  expect_identical(nrow(s$random[["env:gen"]]), 120L)
  expect_identical(ranef(fit), s$random)
  expect_true(all(prior_summary(fit)$slots$readback_agrees))
  expect_true(fit$extras$manifest$readback_complete)
  # Each U and D row's prior cell names the two priors it is drawn from.
  expect_true(all(grepl(
    "lkj_corr_cholesky(1)",
    s$varcomp$prior[startsWith(rows, "U_") | startsWith(rows, "D_")],
    fixed = TRUE
  )))

  # G = U D U' at each draw, read by the reported names, recovers the
  # planted SDs and correlations.
  recovered_from <- function(fit) {
    ir <- .fb_stan_cov_fill(.fb_fit_ir(fit), fit$data)
    dm <- unclass(posterior::as_draws_matrix(.fb_stan_canonical_draws(fit)))
    lev <- paste0("envE", 1:3)
    g <- t(vapply(
      seq_len(nrow(dm)),
      function(r) {
        U <- diag(3)
        for (a in 2:3) {
          for (b in seq_len(a - 1L)) {
            U[a, b] <- dm[r, paste0("U_gen__", lev[a], "__", lev[b])]
          }
        }
        D <- dm[r, paste0("D_gen__", lev)]
        G <- U %*% diag(D) %*% t(U)
        c(sqrt(diag(G)), stats::cov2cor(G)[cbind(c(2, 3, 3), c(1, 1, 2))])
      },
      numeric(6)
    ))
    med <- apply(g, 2L, stats::median)
    names(med) <- c(
      paste0("sd_gen__envE", 1:3),
      "cor_gen__envE1__envE2",
      "cor_gen__envE1__envE3",
      "cor_gen__envE2__envE3"
    )
    med
  }
  truth <- stats::setNames(
    c(sd, 0.8, -0.5, 0),
    c(
      paste0("sd_gen__envE", 1:3),
      "cor_gen__envE1__envE2",
      "cor_gen__envE1__envE3",
      "cor_gen__envE2__envE3"
    )
  )
  .fn_expect_recovered(recovered_from(fit), truth, "chol")

  # Planted: the D rows named in reverse level order.
  named <- .fb_stan_cc_draw_names
  reversed <- function(ir, i) {
    out <- named(ir, i)
    hit <- which(startsWith(out$parameters, "D_"))
    out$parameters[hit] <- rev(out$parameters[hit])
    out
  }
  local_mocked_bindings(.fb_stan_cc_draw_names = reversed)
  expect_false(.fn_recovered(recovered_from(fit), truth))
})

test_that("idv(g) reports its SD as sd_g!g", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  d <- withr::with_seed(20261122L, {
    d <- expand.grid(plot = 1:4, g = factor(sprintf("g%02d", 1:30)))
    d$y <- 3 +
      stats::rnorm(30L, sd = 2.5)[as.integer(d$g)] +
      stats::rnorm(nrow(d), sd = 0.5)
    d
  })
  fit <- .fn_fit(y ~ 1, ~ idv(g), d)
  rows <- c("sd_g!g", "sigma")
  truth <- stats::setNames(c(2.5, 0.5), rows)
  .fn_expect_surface(fit, rows, truth, "g", 30L, "idv")
  # Planted: the variance under the SD's name.
  med <- .fn_medians(fit)
  med[["sd_g!g"]] <- med[["sd_g!g"]]^2
  expect_false(.fn_recovered(med, truth))
})

test_that("cor(env):gen reports one SD and one correlation", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  cor <- matrix(0.7, 3, 3)
  diag(cor) <- 1
  d <- .fn_gxe(rep(2.5, 3), cor)
  fit <- .fn_fit(y ~ env, ~ cor(env):gen, d)
  rows <- c("sd_env:gen", "cor_gen__env", "sigma")
  truth <- stats::setNames(c(2.5, 0.7, 0.3), rows)
  .fn_expect_surface(fit, rows, truth, "env:gen", 120L, "cor")
  # Planted: the variance under the SD's name.
  med <- .fn_medians(fit)
  med[["sd_env:gen"]] <- med[["sd_env:gen"]]^2
  expect_false(.fn_recovered(med, truth))
})

test_that("corh(env):gen reports one SD per environment and one correlation", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  sd <- c(0.4, 2.5, 4)
  cor <- matrix(0.6, 3, 3)
  diag(cor) <- 1
  d <- .fn_gxe(sd, cor)
  fit <- .fn_fit(y ~ env, ~ corh(env):gen, d)
  rows <- c(paste0("sd_gen__envE", 1:3), "cor_gen__env", "sigma")
  truth <- stats::setNames(c(sd, 0.6, 0.3), rows)
  .fn_expect_surface(fit, rows, truth, "env:gen", 120L, "corh")
  # Planted: a variance reported under each SD's name.
  med <- .fn_medians(fit)
  sds <- startsWith(names(med), "sd_")
  med[sds] <- med[sds]^2
  expect_false(.fn_recovered(med, truth))
})

test_that("the AR1 forms report sd_spatial and a correlation per factor", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  # ar1(row): one field along 100 rows, observed twice. The nugget and the
  # field share the variance of one realisation, so sigma is not compared
  # on any AR1 form.
  one <- .fn_field(0.7, 0, 2.5, 100L, 1L)
  one <- rbind(one, one)
  one$y <- one$y + withr::with_seed(3L, stats::rnorm(nrow(one), sd = 0.3))
  fit <- .fn_fit(y ~ 1, ~ ar1(row), one)
  rows <- c("sd_spatial", "rho_row", "sigma")
  truth <- stats::setNames(c(2.5, 0.7), rows[1:2])
  .fn_expect_surface(fit, rows, truth, "row", 100L, "ar1(row)")

  # ar1(row):col: the same AR1 along row, independently in each column.
  by_col <- .fn_field(0.7, 0, 2.5, 15L, 8L)
  fit <- .fn_fit(y ~ 1, ~ ar1(row):col, by_col)
  rows <- c("sd_spatial", "rho_row", "sigma")
  truth <- stats::setNames(c(2.5, 0.7), rows[1:2])
  .fn_expect_surface(fit, rows, truth, "row:col", 120L, "ar1(row):col")

  # ar1(row):ar1(col): rows far more correlated than columns.
  field <- .fn_field(0.8, 0.2, 2.5, 12L, 12L)
  started <- proc.time()[["elapsed"]]
  fit <- .fn_fit(y ~ 1, ~ ar1(row):ar1(col), field)
  message(sprintf("ar1:ar1 fit: %.1f s", proc.time()[["elapsed"]] - started))
  rows <- c("sd_spatial", "rho_row", "rho_col", "sigma")
  truth <- stats::setNames(c(2.5, 0.8, 0.2), rows[1:3])
  .fn_expect_surface(fit, rows, truth, "row:col", 144L, "ar1(row):ar1(col)")
  # Planted: the two correlations named after each other's factor.
  named <- .fb_stan_cc_draw_names
  swapped <- function(ir, i) {
    out <- named(ir, i)
    hit <- which(startsWith(out$parameters, "rho_"))
    out$parameters[hit] <- rev(out$parameters[hit])
    out
  }
  local_mocked_bindings(.fb_stan_cc_draw_names = swapped)
  expect_false(.fn_recovered(.fn_medians(fit), truth))
})


# The same model on another engine ----------------------------------------

test_that("INLA and the native route give idh() and the AR1 forms the same names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.inla_threads = "1:1",
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE,
    flexyBayes.silence_weak_identification_warning = TRUE
  )
  inla_names <- function(fixed, random, data) {
    fit <- suppressMessages(flexybayes(
      fixed = fixed,
      random = random,
      data = data,
      backend = "inla",
      prior_vc_sd = 1,
      verbose = FALSE
    ))
    fit$extras$variance_comps$component
  }
  d <- .fn_gxe(c(0.4, 2.5, 4), diag(3), n_gen = 10L)
  field <- .fn_field(0.8, 0.2, 2.5, 6L, 5L)
  cases <- list(
    list(y ~ env, ~ idh(env):gen, d),
    list(y ~ env, ~ at(env, c("E3", "E1")):gen, d),
    list(y ~ 1, ~ ar1(row):col, field),
    list(y ~ 1, ~ ar1(row):ar1(col), field)
  )
  for (case in cases) {
    ir <- .fb_stan_cov_fill(
      fb_from_asreml(
        fixed = case[[1L]],
        random = case[[2L]],
        data = case[[3L]]
      ),
      case[[3L]]
    )
    expect_setequal(
      .fn_components(ir),
      inla_names(case[[1L]], case[[2L]], case[[3L]])
    )
  }
})

test_that("brms and the native route give us() the same names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("brms")
  skip_if_not_long_tier()
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  d <- .fn_gxe(c(0.4, 2.5, 4), diag(3), n_gen = 10L)
  fit <- suppressWarnings(suppressMessages(flexybayes(
    y ~ env,
    random = ~ us(env):gen,
    data = d,
    backend = "brms",
    prior_vc_sd = 1,
    chains = 1L,
    warmup = 100L,
    n_samples = 100L,
    seed = 3L,
    verbose = FALSE
  )))
  ir <- .fb_stan_cov_fill(
    fb_from_asreml(fixed = y ~ env, random = ~ us(env):gen, data = d),
    d
  )
  expect_setequal(.fn_components(ir), fit$extras$variance_comps$component)
})
