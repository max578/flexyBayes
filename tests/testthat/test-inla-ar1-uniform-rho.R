# Every AR1 correlation the INLA emitter writes carries a uniform prior on rho
# over (-1, 1), stated in the hyper specification and read back from INLA.
#
# INLA's AR1 correlation is theta = log((1 + rho) / (1 - rho)). Its default
# prior, a normal with precision 0.15 on theta, pulls rho towards 1. A uniform
# density of 1/2 on rho is the density 1 / (2 + exp(theta) + exp(-theta)) on
# theta. The tests below check the program text for every AR1 shape, the
# prior INLA evaluates (against the density written out here), and the
# read-back record of the fit.

# The uniform-on-rho prior, written out in full and independently of the
# package constant.
.u_rho_text <- paste0(
  "expression: log_dens = -log(2 + exp(theta) + exp(-theta));",
  " return(log_dens);"
)

# The log of the uniform density on rho, as a function of INLA's theta,
# derived from rho = tanh(theta / 2): log(1/2) + log(d rho / d theta).
.u_rho_logdens <- function(theta) {
  rho <- tanh(theta / 2)
  log(0.5) + log((1 - rho^2) / 2)
}

.u_text_of <- function(formula) {
  gsub("[[:space:]]+", " ", paste(deparse(formula), collapse = " "))
}

# Count the AR1 models written (latent plus group) and the uniform priors.
.u_counts <- function(txt) {
  n_ar1 <- lengths(regmatches(
    txt,
    gregexpr('model = "ar1"', txt, fixed = TRUE)
  ))
  n_rho <- lengths(regmatches(
    txt,
    gregexpr(.u_rho_text, txt, fixed = TRUE)
  ))
  c(ar1 = n_ar1, rho = n_rho)
}

.u_grid <- function(n_row = 6L, n_col = 5L, seed = 11L) {
  set.seed(seed)
  g <- expand.grid(col = seq_len(n_col), row = seq_len(n_row))
  data.frame(
    y = stats::rnorm(nrow(g)) + rep(stats::rnorm(n_row), each = n_col),
    row = factor(g$row),
    col = factor(g$col),
    trial = factor(rep(c("T1", "T2"), length.out = nrow(g)))
  )
}

test_that("the package constant is the written-out uniform-on-rho density", {
  expect_identical(flexyBayes:::.FB_INLA_AR1_RHO_PRIOR, .u_rho_text)
})

test_that("every AR1 term shape writes the uniform rho prior on each AR1 model", {
  d <- .u_grid()
  shapes <- list(
    ar1_1d = list(random = ~ ar1(row), expect_ar1 = 1L),
    ar1_x_ar1 = list(random = ~ ar1(row):ar1(col), expect_ar1 = 2L),
    ar1_x_iid = list(random = ~ ar1(row):col, expect_ar1 = 1L)
  )
  for (nm in names(shapes)) {
    fb <- fb_from_asreml(y ~ 1, random = shapes[[nm]]$random, data = d)
    out <- flexyBayes:::.build_inla_formula(fb, with_slots = TRUE)
    n <- .u_counts(.u_text_of(out$formula))
    expect_identical(unname(n[["ar1"]]), shapes[[nm]]$expect_ar1, info = nm)
    expect_identical(unname(n[["rho"]]), shapes[[nm]]$expect_ar1, info = nm)
    rho_slots <- out$slots[out$slots$short_name %in% "rho", , drop = FALSE]
    expect_identical(nrow(rho_slots), shapes[[nm]]$expect_ar1, info = nm)
    expect_true(all(rho_slots$emitted_prior == .u_rho_text), info = nm)
  }
})

test_that("the residual spelling and the per-trial fields write it too", {
  d <- .u_grid()
  fb_res <- fb_from_asreml(
    y ~ 1,
    random = NULL,
    residual = ~ ar1(row):ar1(col),
    data = d
  )
  out <- flexyBayes:::.build_inla_formula(fb_res, with_slots = TRUE)
  n <- .u_counts(.u_text_of(out$formula))
  expect_identical(unname(n[["ar1"]]), 2L)
  expect_identical(unname(n[["rho"]]), 2L)

  skip_if_not_installed("INLA")
  ref_path <- system.file(
    "extdata",
    "at_ar1_reference.rds",
    package = "flexyBayes"
  )
  if (!nzchar(ref_path)) {
    ref_path <- testthat::test_path(
      "..",
      "..",
      "inst",
      "extdata",
      "at_ar1_reference.rds"
    )
  }
  ref <- readRDS(ref_path)
  for (spec in list(
    list(
      random = ~ at(TRIAL, c("T1", "T3")):ar1(ROW):ar1(RANGE),
      residual = NULL,
      data = ref$data$at_field,
      fields = 2L
    ),
    list(
      random = NULL,
      residual = ~ dsum(~ ar1(ROW):ar1(RANGE) | TRIAL),
      data = ref$data$dsum_field,
      fields = 3L
    )
  )) {
    code <- suppressMessages(flexybayes(
      y ~ TRIAL,
      random = spec$random,
      residual = spec$residual,
      data = spec$data,
      backend = "inla",
      return_code = TRUE
    ))
    n <- .u_counts(.u_text_of(code$formula))
    # One latent AR1 and one AR1 group model per trial field.
    expect_identical(unname(n[["ar1"]]), 2L * spec$fields)
    expect_identical(unname(n[["rho"]]), 2L * spec$fields)
  }
})

test_that("the prior INLA evaluates on theta is the uniform density on rho", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  # No observations, so the posterior over the correlations is the prior.
  # Each grid point's log.posterior.orig is the log prior relative to its
  # value at theta = (0, 0). One latent AR1 and one AR1 group model.
  d <- expand.grid(r = 1:6, c = 1:5)
  d$y <- NA_real_
  d$rid <- d$r
  d$cid <- d$c
  rho_hyper <- list(prior = .u_rho_text, initial = 0)
  fit <- suppressWarnings(INLA::inla(
    y ~ -1 +
      f(
        rid,
        model = "ar1",
        group = cid,
        control.group = list(model = "ar1", hyper = list(rho = rho_hyper)),
        hyper = list(
          prec = list(initial = 2, fixed = TRUE),
          rho = rho_hyper
        )
      ),
    data = d,
    num.threads = "1:1",
    control.compute = list(config = TRUE),
    control.family = list(hyper = list(prec = list(initial = 1, fixed = TRUE))),
    control.inla = list(int.strategy = "grid", dz = 0.7, diff.logdens = 20)
  ))
  cfg <- fit$misc$configs$config
  expect_gt(length(cfg), 20L)
  theta <- t(vapply(cfg, function(cf) as.numeric(cf$theta), numeric(2L)))
  log_prior <- vapply(cfg, function(cf) cf$log.posterior.orig, numeric(1L))
  expected <- .u_rho_logdens(theta[, 1L]) +
    .u_rho_logdens(theta[, 2L]) -
    2 * .u_rho_logdens(0)
  expect_lt(max(abs(log_prior - expected)), 1e-8)
  # The mapping INLA uses for both models is the one the density assumes.
  models <- INLA::inla.models()
  th <- c(-3, 0.4, 2)
  expect_equal(
    models$latent$ar1$hyper$theta2$from.theta(th),
    tanh(th / 2),
    tolerance = 1e-12
  )
  expect_equal(
    models$group$ar1$hyper$theta$from.theta(th),
    tanh(th / 2),
    tolerance = 1e-12
  )
  # The density is not INLA's default: planted check that the comparison can
  # fail. The default normal(0, precision 0.15) departs from it by far more
  # than the tolerance at the same points.
  default_expected <- -0.15 * theta[, 1L]^2 / 2
  gap <- (.u_rho_logdens(theta[, 1L]) - .u_rho_logdens(0)) - default_expected
  expect_gt(max(abs(gap)), 0.1)
})

test_that("the fit's prior read-back lists the uniform rho prior for every AR1 slot", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  d <- .u_grid()
  fit <- suppressMessages(flexybayes(
    y ~ 1,
    random = ~ ar1(row):ar1(col),
    data = d,
    backend = "inla"
  ))
  slots <- flexyBayes:::.fb_manifest(fit)$slots
  rho <- slots[
    slots$engine_slot %in% c("random row_id theta2", "group row_id theta"),
    ,
    drop = FALSE
  ]
  expect_identical(nrow(rho), 2L)
  expect_true(all(rho$emitted == .u_rho_text))
  expect_true(all(rho$readback == .u_rho_text))
  expect_true(all(rho$readback_agrees))
  expect_true(all(rho$source == "package"))
  expect_setequal(rho$target_key, c("rho:rho_row", "rho:rho_col"))
  # The summary does not call the correlations INLA's own default.
  expect_false(any(startsWith(
    names(prior_summary(fit)$engine_default),
    "rho_"
  )))

  # An AR1 along rows with an iid second dimension has the latent slot only.
  fit2 <- suppressMessages(flexybayes(
    y ~ 1,
    random = ~ ar1(row):col,
    data = d,
    backend = "inla"
  ))
  slots2 <- flexyBayes:::.fb_manifest(fit2)$slots
  expect_true(
    all(
      slots2$readback[slots2$engine_slot == "random row_id theta2"] ==
        .u_rho_text
    )
  )
  expect_false(any(slots2$section == "group"))
})
