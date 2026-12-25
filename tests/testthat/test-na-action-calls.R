# A covariate with no value inside a call of the fixed part, as in I(gap^2) or
# log(signed) at a negative value. INLA reads such a row as zero, so the
# covariate policy (R/na_action.R) has to see it before the engine does.

nc_data <- function() {
  .fb_with_seed(20261225L, {
    n <- 120L
    d <- data.frame(
      plot = factor(rep(seq_len(30L), each = 4L)),
      f = factor(rep(1:2, 60L)),
      x = round(stats::runif(n, 1, 5), 2)
    )
    d$y <- 2 +
      0.4 * d$x^2 +
      stats::rnorm(30L, 0, 0.5)[d$plot] +
      stats::rnorm(n, 0, 0.5)
    d$gap <- replace(d$x, c(5L, 20L, 77L), NA)
    d$signed <- replace(d$x, c(8L, 90L), -1)
    d
  })
}

nc_ir <- function(fixed, data) {
  .build_ir_polymorphic(
    fixed = fixed,
    random = ~plot,
    residual = NULL,
    data = data,
    family = "gaussian",
    link = NULL,
    weights = NULL,
    known_matrices = list(),
    prior = NULL,
    prior_fixed_sd = 100,
    prior_vc_sd = 1,
    syntax = "auto"
  )
}

test_that("a call without a value on a row is a missing covariate", {
  d <- nc_data()
  refused <- list(
    y ~ I(gap^2),
    y ~ log(gap),
    y ~ scale(gap),
    y ~ poly(gap, 2),
    y ~ x + log(signed),
    log(y) ~ I(gap^2)
  )
  for (fixed in refused) {
    err <- expect_error(
      .fb_apply_covariate_policy(nc_ir(fixed, d), d, "fail"),
      class = "flexybayes_missing_covariate_not_supported"
    )
    call <- setdiff(
      rownames(attr(stats::terms(fixed), "factors")),
      c("y", "f", "x", "log(y)")
    )
    expect_match(conditionMessage(err), call, fixed = TRUE)
  }
  expect_error(
    .fb_apply_covariate_policy(nc_ir(y ~ I(gap^2), d), d, "include"),
    class = "flexybayes_covariate_zero_fill_not_supported"
  )
  # Rows are dropped together, whichever term they are missing in.
  expect_warning(
    got <- .fb_apply_covariate_policy(
      nc_ir(y ~ I(gap^2) + log(signed), d),
      d,
      "omit"
    ),
    "dropped 5 row\\(s\\) of 120"
  )
  expect_identical(got$n_dropped, 5L)
  expect_equal(got$data$y, d$y[-c(5L, 8L, 20L, 77L, 90L)])
  # A value on every row is none of these, a missing response included.
  d$y[[3L]] <- NA
  for (fixed in list(y ~ I(is.na(gap)), y ~ I(x^2) + factor(f), y ~ x)) {
    got <- .fb_apply_covariate_policy(nc_ir(fixed, d), d, "fail")
    expect_identical(got$n_dropped, 0L)
    expect_identical(got$data, d)
  }
})

test_that("an INLA fit does not read a call without a value as zero", {
  skip_if_not_installed("INLA")
  skip_on_cran() # INLA: heavy + core-limited under --as-cran
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  d <- nc_data()
  fit <- function(fixed, data = d, ...) {
    suppressMessages(flexybayes(
      fixed,
      random = ~plot,
      data = data,
      backend = "inla",
      verbose = FALSE,
      ...
    ))
  }
  for (fixed in list(y ~ I(gap^2), y ~ log(signed))) {
    expect_error(
      fit(fixed),
      class = "flexybayes_missing_covariate_not_supported"
    )
  }
  expect_warning(
    omitted <- fit(
      y ~ I(gap^2),
      na_action = list(y = "include", x = "omit")
    ),
    "dropped 3 row"
  )
  complete <- fit(y ~ I(gap^2), d[!is.na(d$gap), ])
  expect_equal(coef(omitted), coef(complete), tolerance = 1e-6)
  # The weights are dropped with their rows.
  w <- rep(c(1, 4), 60L)
  suppressWarnings(
    omitted <- fit(
      y ~ I(gap^2),
      weights = w,
      na_action = list(y = "include", x = "omit")
    )
  )
  whole <- !is.na(d$gap)
  complete <- fit(y ~ I(gap^2), d[whole, ], weights = w[whole])
  expect_equal(coef(omitted), coef(complete), tolerance = 1e-6)
  flag <- fit(y ~ x + I(is.na(gap)))
  expect_length(coef(flag), 3L)
})
