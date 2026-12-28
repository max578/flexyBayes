# A covariate far from zero for its spread on INLA (R/inla_design_condition.R).
# The reference is glm() or lm() on the centred covariate, or the exact
# posterior under the same priors.

.idc_data <- function() {
  set.seed(1)
  n <- 400L
  u <- stats::rnorm(n)
  data.frame(
    t = factor(rep(LETTERS[1:4], each = 100L)),
    yes = stats::rbinom(n, 1L, 0.3),
    count = stats::rpois(n, 2),
    score = cut(
      u + stats::rlogis(n),
      c(-Inf, -1, 1, Inf),
      labels = 1:3,
      ordered_result = TRUE
    ),
    north = 6.13e6 + 100 * u,
    centred = 100 * u,
    year = rep(2016:2025, 40L)
  )
}

.idc_fit <- function(fixed, family, ...) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  suppressMessages(suppressWarnings(flexybayes(
    fixed,
    data = .idc_data(),
    family = family,
    backend = "inla",
    verbose = FALSE,
    ...
  )))
}

.idc_class <- "flexybayes_refusal_inla_design_nearly_singular"
.idc_warning <- "flexybayes_warning_covariate_far_from_zero"

# What the check says of a model: "refused", "warned" or "silent". No fit.
.idc_says <- function(fixed, data, family, prior = NULL) {
  fb <- fb_from_asreml(fixed, data = data, family = family)
  if (!is.null(prior)) {
    fb$priors <- prior
  }
  tryCatch(
    {
      .fb_inla_check_fixed_design(fb, data)
      "silent"
    },
    flexybayes_refusal_inla_design_nearly_singular = function(e) "refused",
    flexybayes_warning_covariate_far_from_zero = function(w) "warned"
  )
}

# 400 rows with x exactly `r` of its standard deviations from zero.
.idc_far <- function(r) {
  d <- .idc_data()
  u <- cos(seq_len(400L))
  u <- (u - mean(u)) / sqrt(mean((u - mean(u))^2))
  d$z <- rep(c(-1, 1), 200L)
  d$x <- r + u
  d$dry <- u + sin(seq_len(400L))
  d
}

test_that("a covariate far from zero is refused off the Gaussian identity route", {
  skip_if_not_installed("INLA")
  for (case in list(
    list(yes ~ t + north, "binomial"),
    list(count ~ t + north, "poisson"),
    list(score ~ t + north, "cumulative"),
    list(yes ~ t + I(north / 1000), "binomial"),
    list(yes ~ t * north, "binomial"),
    list(count ~ year + I(year^2), "poisson")
  )) {
    err <- expect_error(.idc_fit(case[[1L]], case[[2L]]), class = .idc_class)
    named <- if (
      identical(case[[2L]], "poisson") && "year" %in% all.vars(case[[1L]])
    ) {
      "year"
    } else {
      "north"
    }
    expect_match(
      conditionMessage(err),
      "`d$x <- d$x - mean(d$x)`",
      fixed = TRUE
    )
    expect_match(conditionMessage(err), named, fixed = TRUE)
  }
})

test_that("the centred model fits, with the standard error of glm()", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  fit <- .idc_fit(yes ~ t + centred, "binomial")
  ref <- stats::glm(yes ~ t + centred, stats::binomial(), .idc_data())
  expect_equal(
    sqrt(stats::vcov(fit)["centred", "centred"]),
    summary(ref)$coefficients["centred", 2L],
    tolerance = 0.02
  )
})

test_that("each limit is where the measured loss begins", {
  says <- function(r, fixed, family) .idc_says(fixed, .idc_far(r), family)
  # The ridge: a warning from 300, a refusal from 850. Never for a Gaussian
  # model with the identity link.
  for (case in list(
    list(yes ~ t + x, "binomial"),
    list(count ~ x, "poisson")
  )) {
    got <- vapply(c(295, 305, 845, 855), says, "", case[[1L]], case[[2L]])
    expect_identical(got, c("silent", "warned", "warned", "refused"))
  }
  expect_identical(says(5000, dry ~ t + x, "gaussian"), "silent")
  # With the square the distance grows as the square of r, here 1.41 r^2.
  got <- vapply(c(14, 15, 24, 25), says, "", count ~ x + I(x^2), "poisson")
  expect_identical(got, c("silent", "warned", "warned", "refused"))
  # A default prior where the covariate is zero.
  for (fixed in list(dry ~ t * x, dry ~ 0 + t + x)) {
    got <- vapply(c(19.5, 20.5, 5000), says, "", fixed, "gaussian")
    expect_identical(got, c("silent", "warned", "warned"))
  }
  for (fixed in list(yes ~ t * x, yes ~ x * z, yes ~ t:x, yes ~ 0 + t + x)) {
    got <- vapply(c(19.5, 20.5, 860), says, "", fixed, "binomial")
    expect_identical(got, c("silent", "warned", "refused"))
  }
  # On the identity link the default on a numeric column does no harm.
  for (fixed in list(dry ~ x * z, dry ~ t:x, dry ~ x + I(x^2))) {
    expect_identical(says(700, fixed, "gaussian"), "silent")
  }
  # The threshold prior of a cumulative model: (K - 1) r from 2 and from 4,
  # with two categories read as three.
  for (K in c(2L, 3L, 5L, 9L)) {
    got <- vapply(
      c(1.9, 2.1, 3.9, 4.1) / max(K - 1L, 2L),
      function(r) {
        d <- .idc_far(r)
        d$score <- rep_len(seq_len(K), 400L)
        .idc_says(score ~ t + x, d, "cumulative")
      },
      ""
    )
    expect_identical(got, c("silent", "warned", "warned", "refused"), label = K)
  }
  got <- vapply(c(19.5, 20.5), says, "", score ~ t + x, "cratio")
  expect_identical(got, c("silent", "warned"))
})

test_that("the square of a centred covariate is not read as far from zero", {
  d <- data.frame(u = rep(c(-1, 0, 1), 60L), score = rep_len(1:9, 180L))
  d$score <- d$score[order(cos(seq_len(180L)))]
  # The square alone has a mean 1.41 times its standard deviation. INLA then
  # takes part of its coefficient, so a warning names it.
  expect_warning(
    .fb_inla_check_fixed_design(
      fb_from_asreml(score ~ u + I(u^2), data = d, family = "cumulative"),
      d
    ),
    "`I(u^2)` (its mean is 1.41 times",
    fixed = TRUE,
    class = .idc_warning
  )
  three <- transform(d, score = rep_len(1:3, 180L))
  expect_identical(.idc_says(score ~ u + I(u^2), three, "cumulative"), "silent")
  d$x <- d$u + 20
  err <- expect_error(
    .fb_inla_check_fixed_design(
      fb_from_asreml(score ~ x + I(x^2), data = d, family = "cumulative"),
      d
    ),
    class = .idc_class
  )
  # The distance named is the covariate's own: 20 over sqrt(2 / 3).
  expect_match(
    conditionMessage(err),
    "`x` (its mean is 24.5 times",
    fixed = TRUE
  )
})

test_that("a covariate centred inside the formula is read as centred", {
  d <- data.frame(rate = rep_len(1:5, 180L))
  d$u <- d$rate - 3
  d$g <- exp(d$u)
  d$score <- rep_len(1:9, 180L)[order(cos(seq_len(180L)))]
  d$text <- as.character(d$rate)
  # Text order, so that the codes do not follow the values: "10" before "2".
  d$level <- factor(5 * d$rate)
  d$level <- factor(d$level, levels = sort(levels(d$level)))
  for (fixed in list(
    score ~ I(as.numeric(text) - 3) + I((as.numeric(text) - 3)^2),
    score ~ I(as.numeric(as.character(level)) / 5 - 3) +
      I((as.numeric(as.character(level)) / 5 - 3)^2),
    score ~ I(rate - 3) + I(exp(rate - 3)),
    score ~ I(rate - 3) + I((rate - 3)^2),
    score ~ I((rate - 3)^2) + I(rate - 3),
    score ~ poly(u, 2, raw = TRUE),
    score ~ log(g) + I(log(g)^2)
  )) {
    expect_identical(.idc_says(fixed, d, "cumulative"), "warned")
    three <- transform(d, score = rep_len(1:3, 180L))
    expect_identical(.idc_says(fixed, three, "cumulative"), "silent")
  }
  # Not centred, the column named is the one measured: 2 over sqrt(2).
  for (case in list(
    list(
      score ~ I(rate - 1) + I((rate - 1)^2),
      "`I(rate - 1)` (its mean is 1.41 "
    ),
    list(score ~ poly(rate, 2, raw = TRUE), "2.12 times")
  )) {
    err <- expect_error(
      .fb_inla_check_fixed_design(
        fb_from_asreml(case[[1L]], data = d, family = "cumulative"),
        d
      ),
      class = .idc_class
    )
    expect_match(conditionMessage(err), case[[2L]], fixed = TRUE)
  }
})

test_that("a product counts through the covariates the model has alone", {
  n <- 180L
  d <- data.frame(v = cos(seq_len(n)))
  d$z <- d$v + sin(seq_len(n)^2) / 2
  d[] <- lapply(d, function(x) (x - mean(x)) / sqrt(mean((x - mean(x))^2)))
  d$far <- d$z + 3
  d$t <- factor(rep_len(c("A", "B"), n))
  d$score <- rep_len(1:9, n)
  # The product has a mean of 0.8, far over the limit for nine categories.
  expect_gt(
    8 * .fb_origin_distance(cbind(d$v * d$z)),
    .FB_INLA_FAR_CUMULATIVE_REFUSE
  )
  for (fixed in list(
    score ~ v * z,
    score ~ v + z + I(v * z),
    score ~ t + v * z
  )) {
    expect_identical(.idc_says(fixed, d, "cumulative"), "warned")
    three <- transform(d, score = rep_len(1:3, 180L))
    expect_identical(.idc_says(fixed, three, "cumulative"), "silent")
  }
  # A product on its own, and a covariate that is itself far from zero.
  for (fixed in list(
    score ~ v:z,
    score ~ I(v * z),
    score ~ v * far,
    score ~ v + z + I(v + far)
  )) {
    expect_identical(.idc_says(fixed, d, "cumulative"), "refused")
  }
})

test_that("a power that is not zero where the covariate is counts as far", {
  d <- data.frame(rate = rep_len(1:5, 180L))
  d$x <- d$rate + 20
  d$u <- d$rate - 3
  d$score <- rep_len(1:9, 180L)[order(cos(seq_len(180L)))]
  says <- function(fixed, K = 9L) {
    d$score <- rep_len(seq_len(K), 180L)
    fb <- fb_from_asreml(fixed, data = d, family = "cumulative")
    tryCatch(
      .fb_inla_check_fixed_design(fb, d),
      condition = conditionMessage
    )
  }
  # The square is 9 where rate - 3 is 0, over an SD of 8.65: 1.04. The message
  # gives the column's mean over its SD, 11 / 8.65.
  expect_match(
    says(score ~ I(rate - 3) + I(rate^2)),
    "`I(rate^2)` (its mean is 1.27",
    fixed = TRUE
  )
  expect_match(
    says(score ~ I(rate - 3) + I(rate^2), 3L),
    "`I(rate^2)` (its mean is 1.27",
    fixed = TRUE
  )
  expect_match(
    says(score ~ u + I((u + 3)^2)),
    "`I((u + 3)^2)` (its mean is 1.27",
    fixed = TRUE
  )
  for (K in c(3L, 9L)) {
    expect_match(
      says(score ~ I(x - 23) + I(x^2), K),
      "too far from zero .*`I[(]x\\^2[)]`"
    )
    expect_match(
      says(score ~ I(x - 23) + I(log(x)), K),
      "too far from zero .*`I[(]log[(]x[)][)]`"
    )
  }
  # The warning gives the square's own distance.
  expect_match(
    says(score ~ poly(u, 2, raw = TRUE)),
    "`poly(u, 2, raw = TRUE)` (its mean is 1.2 times",
    fixed = TRUE
  )
  expect_match(says(score ~ u + I(u^2)), "a square, a product", fixed = TRUE)
  expect_null(says(score ~ u + I(u^2), 3L))
})

test_that("a column with a mean of zero does not count, whatever the covariate", {
  # Continuous, skewed and few-valued covariates, not on an even grid.
  n <- 180L
  even <- (seq_len(n) - 0.5) / n
  d <- data.frame(
    normal = stats::qnorm(even),
    skewed = stats::qexp(even) - mean(stats::qexp(even)),
    counts = stats::qpois(even, 2)
  )
  d$score <- rep_len(1:9, n)
  for (name in c("normal", "skewed", "counts")) {
    d$v <- d[[name]]
    d$x <- d$v + 20
    for (fixed in list(
      score ~ poly(x, 2),
      score ~ poly(v, 3),
      score ~ scale(x) + scale(x^2),
      score ~ scale(v) + scale(v^2),
      score ~ scale(v) + scale(pmax(v, 0)),
      score ~ scale(x) + I(x^2 - mean(x^2))
    )) {
      expect_identical(
        .idc_says(fixed, d, "cumulative"),
        "silent",
        label = name
      )
    }
    # Off by one row, as in a fold or an update.
    expect_identical(
      .idc_says(score ~ scale(v) + I(v^2 - 1), d[-1L, ], "cumulative") ==
        "refused",
      FALSE
    )
    # The square itself, not centred and far.
    expect_identical(
      .idc_says(score ~ scale(x) + I(x^2), d, "cumulative"),
      "refused",
      label = name
    )
  }
  # A step and an exponential of a centred covariate warn and do not refuse.
  for (fixed in list(
    score ~ normal + I(1 * (normal > 0)),
    score ~ normal + I(exp(normal))
  )) {
    expect_identical(.idc_says(fixed, d, "cumulative"), "warned")
  }
})

test_that("columns that nearly repeat each other warn, however near each is", {
  # With three categories the square alone is within the limit, 2 * 1.19. The
  # two columns together are 5.3 from zero, and INLA kept half the coefficient.
  d <- data.frame(x = rep_len(1:10, 180L))
  d$u <- d$x - mean(d$x)
  for (K in 3:4) {
    d$score <- rep_len(seq_len(K), 180L)
    for (fixed in list(
      score ~ u + I((u + 5.5)^2),
      score ~ I(x - mean(x)) + I(x^2),
      score ~ cbind(x - mean(x), x^2)
    )) {
      expect_identical(.idc_says(fixed, d, "cumulative"), "warned")
    }
    expect_identical(.idc_says(score ~ u + I(u^2), d, "cumulative"), "silent")
    expect_identical(.idc_says(score ~ poly(x, 2), d, "cumulative"), "silent")
  }
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_seed(1)
  eta <- as.numeric(scale(d$x)) * 0.5 + as.numeric(scale(d$x^2)) * 0.6
  d$score <- as.integer(cut(eta + stats::rlogis(180L), 3L))
  d$square <- d$x^2 - mean(d$x^2)
  square <- function(fixed) {
    withr::local_options(
      flexyBayes.silence_default_prior_note = TRUE,
      flexyBayes.inla_threads = "1:1"
    )
    fit <- suppressMessages(flexybayes(
      fixed,
      data = d,
      family = "cumulative",
      backend = "inla",
      verbose = FALSE
    ))
    utils::tail(stats::coef(fit), 1L)[[1L]]
  }
  # The fault the warning is about, and its cure.
  expect_warning(raw <- square(score ~ u + I(x^2)), class = .idc_warning)
  expect_no_warning(centred <- square(score ~ u + square), class = .idc_warning)
  d$score <- factor(d$score, ordered = TRUE)
  reference <- stats::coef(MASS::polr(score ~ u + square, data = d))[["square"]]
  expect_equal(centred, reference, tolerance = 0.1)
  expect_gt(abs(raw - reference), 0.2 * abs(reference))
})

test_that("a constant in the formula is not a covariate", {
  d <- data.frame(rate = rep_len(1:5, 180L), score = rep_len(1:3, 180L))
  assign(".idc_centre", 3, envir = globalenv())
  withr::defer(rm(".idc_centre", envir = globalenv()))
  fixed <- score ~ I(rate - .idc_centre) + I((rate - .idc_centre)^2)
  environment(fixed) <- globalenv()
  expect_identical(.idc_says(fixed, d, "cumulative"), "silent")
})

test_that("a matrix column is judged column by column on every family", {
  d <- .idc_far(4)
  d$M <- cbind(d$x, d$z)
  d$score <- rep_len(1:3, 400L)
  for (fixed in list(yes ~ scale(M), yes ~ I(M - 1), yes ~ M)) {
    expect_identical(.idc_says(fixed, d, "binomial"), "silent")
    expect_identical(.idc_says(fixed, d, "gaussian"), "silent")
  }
  expect_identical(.idc_says(score ~ scale(M), d, "cumulative"), "silent")
  expect_identical(.idc_says(score ~ M, d, "cumulative"), "refused")
})

test_that("two categories are refused by brms, and auto keeps the INLA advice", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("brms")
  d <- data.frame(rate = rep_len(1:5, 200L))
  d$u <- d$rate - 3
  d$score <- 1L + (cos(seq_len(200L)) + d$u / 3 > 0)
  call <- function(fixed, backend, family = "cumulative", ...) {
    withr::local_options(
      flexyBayes.silence_default_prior_note = TRUE,
      flexyBayes.inla_threads = "1:1"
    )
    suppressMessages(flexybayes(
      fixed,
      data = d,
      family = family,
      backend = backend,
      verbose = FALSE,
      ...
    ))
  }
  # The reason, in brms's own words.
  program <- brms::make_stancode(
    score ~ u,
    data = transform(d, score = factor(score, ordered = TRUE)),
    family = "cumulative"
  )
  expect_match(program, "int<lower=2> nthres", fixed = TRUE)
  for (family in c("cumulative", "cratio")) {
    expect_error(
      call(score ~ u, "brms", family),
      class = "flexybayes_refusal_ordinal_two_categories_on_brms"
    )
  }
  err <- expect_error(call(score ~ rate, "auto"), class = .idc_class)
  expect_match(conditionMessage(err), "Subtract its mean first", fixed = TRUE)
  plan <- call(score ~ rate, "auto", plan = TRUE)
  expect_false(plan$will_fit)
  expect_match(
    paste(utils::capture.output(print(plan)), collapse = " "),
    "inla_design_nearly_singular"
  )
  skip_on_cran()
  fit <- call(score ~ u, "auto")
  reference <- stats::glm(I(score - 1) ~ u, stats::binomial(), d)
  expect_equal(
    stats::coef(fit)[["u"]],
    stats::coef(reference)[["u"]],
    tolerance = 0.05
  )
})

test_that("neither the sign nor the unit of the covariate decides", {
  for (unit in c(1e-6, 1, -1e6)) {
    d <- .idc_far(900)
    d$x <- unit * d$x
    expect_identical(.idc_says(count ~ x, d, "poisson"), "refused")
    d <- .idc_far(800)
    d$x <- unit * d$x
    expect_identical(.idc_says(count ~ x, d, "poisson"), "warned")
  }
})

test_that("only the rows with a response count", {
  d <- .idc_far(900)
  d$x[1:10] <- 1e6
  expect_identical(.idc_says(count ~ x, d, "poisson"), "silent")
  d$count[1:10] <- NA
  expect_identical(.idc_says(count ~ x, d, "poisson"), "refused")
})

test_that("ordinary models get no message", {
  d <- .idc_far(4)
  d$day <- as.Date("2020-06-01") + rep(0:9, 40L)
  d$one <- 7
  d$copy <- d$x + 1e-5 * sin(seq_len(400L)^2)
  d$k <- rep(1:10, 40L)
  for (fixed in list(
    count ~ t * x,
    count ~ x + I(x^2),
    count ~ x * z,
    count ~ t + one,
    count ~ x + copy,
    count ~ k + I(k^2) + I(k^3) + I(k^4) + I(k^5),
    count ~ scale(north) + t,
    count ~ poly(year, 2) + t,
    count ~ factor(year),
    count ~ t
  )) {
    expect_identical(.idc_says(fixed, d, "poisson"), "silent")
  }
  expect_identical(.idc_says(dry ~ t + day, d, "gaussian"), "silent")
  expect_identical(.idc_says(dry ~ year, d, "gaussian"), "silent")
  # A covariate and one that turns with it but does not repeat it.
  expect_identical(
    .idc_says(dry ~ year + sin(year), d, "gaussian"),
    "silent"
  )
})

test_that("a stated prior takes the message away where it takes the fault away", {
  d <- .idc_data()
  wide <- fb_prior(
    b("tB") ~ normal(0, 1e6),
    b("tC") ~ normal(0, 1e6),
    b("tD") ~ normal(0, 1e6)
  )
  one <- fb_prior(b("tB") ~ normal(0, 1e6))
  expect_identical(.idc_says(centred ~ t * year, d, "gaussian"), "warned")
  expect_identical(.idc_says(centred ~ t * year, d, "gaussian", wide), "silent")
  expect_identical(.idc_says(centred ~ t * year, d, "gaussian", one), "warned")
  # A prior on the intercept, against the information in the data.
  held <- function(sd, family, data = d, fixed = yes ~ t + north) {
    prior <- do.call(
      fb_prior,
      list(stats::as.formula(sprintf("b('Intercept') ~ normal(0, %g)", sd)))
    )
    .idc_says(fixed, data, family, prior)
  }
  expect_identical(held(100, "binomial"), "silent")
  expect_identical(held(1000, "binomial"), "refused")
  expect_identical(held(100, "poisson", fixed = count ~ t + north), "silent")
  many <- d
  many$count <- 500L * d$count
  expect_identical(held(5, "poisson", many, count ~ t + north), "refused")
  expect_identical(held(1, "poisson", many, count ~ t + north), "silent")
})

test_that("a covariate that nearly repeats another fits, as the exact posterior", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  d <- .idc_data()
  d$x <- d$centred / 100
  d$copy <- d$x + 1e-4 * sin(seq_len(400L)^2)
  fit <- suppressMessages(flexybayes(
    count ~ x + copy,
    data = d,
    family = "poisson",
    backend = "inla",
    verbose = FALSE
  ))
  # The default prior on each slope has SD sqrt(1000) in units of 1 / sd(x),
  # and the data say next to nothing about the difference of the two.
  prior_sd <- sqrt(1000) / c(stats::sd(d$x), stats::sd(d$copy))
  mu <- stats::fitted(stats::glm(count ~ x, stats::poisson(), d))
  X <- stats::model.matrix(~ x + copy, d)
  exact <- solve(crossprod(X * sqrt(mu)) + diag(c(0, 1 / prior_sd^2)))
  expect_equal(
    sqrt(diag(as.matrix(stats::vcov(fit))))[["copy"]],
    sqrt(exact[3L, 3L]),
    tolerance = 0.01
  )
})

test_that("treatment by year is warned of, and centring gives the slopes of lm()", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  d <- .idc_data()
  d$dry <- d$centred / 20 + as.integer(d$t) * (d$year - 2020) * 0.3
  fit <- function(fixed) {
    withr::local_options(
      flexyBayes.silence_default_prior_note = TRUE,
      flexyBayes.inla_threads = "1:1"
    )
    suppressMessages(flexybayes(
      fixed,
      data = d,
      family = "gaussian",
      backend = "inla",
      verbose = FALSE
    ))
  }
  expect_warning(far <- fit(dry ~ t * year), class = .idc_warning)
  slope <- stats::coef(stats::lm(dry ~ t * year, d))[["tD:year"]]
  # The fault the warning is about.
  expect_lt(stats::coef(far)[["tD:year"]], 0.5 * slope)
  d$year <- d$year - mean(d$year)
  expect_no_warning(near <- fit(dry ~ t * year), class = .idc_warning)
  expect_equal(stats::coef(near)[["tD:year"]], slope, tolerance = 0.02)
})

test_that("a Gaussian fit INLA stops on names the covariate to centre", {
  skip_if_not_installed("INLA")
  # INLA stops on some of these designs and solves others, so the stop is made
  # here.
  d <- .idc_data()
  d$dry <- d$centred / 100 + cos(seq_len(nrow(d)))
  fb <- fb_from_asreml(dry ~ t + north, data = d, family = "gaussian")
  expect_silent(.fb_inla_check_fixed_design(fb, d))
  err <- .inla_program_failed_condition(fb, d, "the inla program failed")
  expect_match(
    conditionMessage(err),
    "mean(d$x)`, for `north`",
    fixed = TRUE
  )
  fb <- fb_from_asreml(dry ~ t + centred, data = d, family = "gaussian")
  err <- .inla_program_failed_condition(fb, d, "the inla program failed")
  expect_no_match(conditionMessage(err), "far from zero")
})

test_that("a further INLA fit that stops is refused as the first is", {
  skip_if_not_installed("INLA")
  local_mocked_bindings(.fb_inla_best_of = function(...) {
    stop("INLA fit 2 of 3 failed: The inla-program exited with an error.")
  })
  expect_error(
    .idc_fit(centred ~ t, "gaussian"),
    class = "flexybayes_refusal_inla_program_failed"
  )
})

test_that("a plan says where such a model goes", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("brms")
  plan <- function(fixed, family, backend) {
    suppressMessages(flexybayes(
      fixed,
      data = .idc_data(),
      family = family,
      backend = backend,
      plan = TRUE
    ))
  }
  auto <- plan(yes ~ t + north, "binomial", "auto")
  expect_identical(auto$backend_chosen, "brms")
  expect_true(auto$will_fit)
  expect_identical(auto$path, "auto_inla_numerical_fallback_to_brms")
  inla <- plan(yes ~ t + north, "binomial", "inla")
  expect_false(inla$will_fit)
  expect_match(inla$will_fit_reason, "inla_design_nearly_singular")
  for (kept in list(
    plan(yes ~ t + centred, "binomial", "auto"),
    plan(centred ~ t + north, "gaussian", "auto")
  )) {
    expect_identical(kept$backend_chosen, "inla")
    expect_true(kept$will_fit)
  }
  # A model the fit warns of gives the plan the same warning.
  for (backend in c("auto", "inla")) {
    expect_warning(
      warned <- plan(centred ~ t * year, "gaussian", backend),
      class = .idc_warning
    )
    expect_identical(warned$backend_chosen, "inla")
    expect_true(warned$will_fit)
  }
})
