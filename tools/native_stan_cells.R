# tools/native_stan_cells.R: the native Stan cells of the translation
# registry and of the capability matrix.
#
# The native column of inst/TRANSLATION.md, of
# inst/translation/translation_registry.csv and of the capability block in
# README.md and inst/KNOWN_ISSUES.md is read from the code, never typed. Each
# row of .fb_translation_registry() (R/translation_registry.R) and of
# .fb_capability_matrix() (R/capability_matrix.R) has probes here, one call
# per spelling the row lists, written as a user writes it. A probe runs the
# whole fit path with `backend = "stan"`: the entry function's checks, the
# dispatch guards, the preparation and lowering of every part of the model
# (the module manifest, .fb_stan_modules() in R/emit_stan.R), the fit
# surface and the program data. It stops where the program would be
# compiled, so no toolchain is needed. A probe that gets there `fits`, and
# its cell names the prior distributions the prior slot table
# (.fb_stan_ir_prior_slots(), R/fit_stan.R) gives the program, by the id of
# the prior module that defines each one. A probe that is refused `refuses`,
# with the refusal's reason code. Any other end stops the generator.
#
# tools/generate_translation_registry.R and tools/generate_capability_matrix.R
# render the cells, and tests/testthat/test-translation-registry.R and
# tests/testthat/test-capability-matrix.R recompute them to check the
# committed surfaces. A registry or matrix row with no probes here, or probes
# naming no row, stops both before any cell is computed.

# --- probe data ----------------------------------------------------------- #

#' The data the probes run on
#'
#' Fixed values, with no random draws, so that every run computes the same
#' cells.
#'
#' @return An environment whose parent is the flexyBayes namespace, holding
#'   `met` (2 replicates of 6 genotypes in 3 environments), `met_na` (the same
#'   with two responses missing), `grid` (a 6 x 5 field), `grid2` (two trials
#'   of that field), `tg` (8 times by 5 groups), `K` (a relationship matrix
#'   over the 6 genotypes) and `stub` (an object of the native fit's class).
#' @noRd
#' @keywords internal
.fb_native_probe_env <- function() {
  env <- new.env(parent = asNamespace("flexyBayes"))
  met <- expand.grid(
    rep = factor(seq_len(2L)),
    gen = factor(seq_len(6L)),
    env = factor(seq_len(3L))
  )
  s <- seq_len(nrow(met))
  met$block <- factor(rep(seq_len(4L), length.out = nrow(met)))
  met$trial <- met$env
  met$trait <- factor(rep(seq_len(2L), length.out = nrow(met)))
  met$x <- sin(s)
  met$z <- cos(2 * s)
  met$y <- 10 + 2 * cos(1.3 * s) + 0.5 * sin(0.7 * s)
  met$bin <- as.integer(s %% 2L)
  met$cnt <- as.integer(s %% 5L)
  met$hg <- ifelse(s %% 4L == 0L, 0, 1 + abs(met$x))
  met$ord <- factor(
    c("low", "mid", "high")[s %% 3L + 1L],
    levels = c("low", "mid", "high"),
    ordered = TRUE
  )
  met$w <- as.numeric(s)
  env$met <- met

  met_na <- met
  met_na$y[c(3L, 17L)] <- NA_real_
  env$met_na <- met_na

  grid <- expand.grid(row = factor(seq_len(6L)), col = factor(seq_len(5L)))
  grid$y <- cos(seq_len(nrow(grid)))
  env$grid <- grid

  grid2 <- rbind(
    cbind(grid, trial = factor("A", levels = c("A", "B"))),
    cbind(grid, trial = factor("B", levels = c("A", "B")))
  )
  grid2$y <- sin(seq_len(nrow(grid2)))
  env$grid2 <- grid2

  tg <- expand.grid(t = factor(seq_len(8L)), g = factor(seq_len(5L)))
  tg$y <- cos(seq_len(nrow(tg)))
  env$tg <- tg

  K <- diag(6L)
  dimnames(K) <- list(as.character(seq_len(6L)), as.character(seq_len(6L)))
  env$K <- K

  env$stub <- structure(
    list(),
    class = c("flexybayes_stan", "flexybayes", "list")
  )
  env
}

# One probe: the spelling as the row writes it, and the call that tries it.
.fb_native_probe <- function(spelling, call) {
  list(spelling = spelling, call = substitute(call))
}

# --- the probes of the translation registry ------------------------------- #

#' The probes of each translation-registry row
#'
#' @return A named list, one entry per row of `.fb_translation_registry()`
#'   keyed by its `structure`, each a list of probes.
#' @noRd
#' @keywords internal
.fb_native_registry_probes <- function() {
  p <- .fb_native_probe
  list(
    "Fixed factors, covariates, means model" = list(
      p("fixed = ~ trt + x", flexybayes(y ~ env + x, data = met))
    ),
    "Simple iid random intercept" = list(
      p("~ g", flexybayes(y ~ env, random = ~gen, data = met)),
      p("id(g)", flexybayes(y ~ env, random = ~ id(gen), data = met)),
      p("ide(g)", flexybayes(y ~ env, random = ~ ide(gen), data = met)),
      p("(1 | g)", flexybayes(y ~ env + (1 | gen), data = met))
    ),
    "Nested and interacted iid terms" = list(
      p("~ rep:block", flexybayes(y ~ env, random = ~ rep:block, data = met)),
      p("~ gen:env", flexybayes(y ~ env, random = ~ gen:env, data = met))
    ),
    "Diagonal heterogeneous variance over a factor" = list(
      p("diag(f):g", flexybayes(y ~ env, random = ~ diag(env):gen, data = met)),
      p("idh(f):g", flexybayes(y ~ env, random = ~ idh(env):gen, data = met)),
      p("at(f):g", flexybayes(y ~ env, random = ~ at(env):gen, data = met))
    ),
    "Sectioned residual, one variance per section" = list(
      p(
        "residual = ~ dsum(~ units | env)",
        flexybayes(
          y ~ env,
          random = ~gen,
          residual = ~ dsum(~ units | env),
          data = met
        )
      )
    ),
    "Sectioned residual, ASReml 3 spelling" = list(
      p(
        "residual = ~ at(env):units",
        flexybayes(
          y ~ env,
          random = ~gen,
          residual = ~ at(env):units,
          data = met
        )
      )
    ),
    "Per-trial genotype and residual variances" = list(
      p(
        "random = ~ diag(trial):g",
        flexybayes(
          y ~ trial,
          random = ~ diag(trial):gen,
          residual = ~ dsum(~ units | trial),
          data = met
        )
      )
    ),
    "Unstructured covariance over a factor, on brms" = list(
      p("us(f):g", flexybayes(y ~ env, random = ~ us(env):gen, data = met))
    ),
    "Unstructured covariance over a factor, on INLA" = list(
      p("us(f):g", flexybayes(y ~ env, random = ~ us(env):gen, data = met))
    ),
    "Factor-analytic covariance" = list(
      p(
        "fa(f, k):g",
        flexybayes(y ~ env, random = ~ fa(env, 1):gen, data = met)
      ),
      p(
        "fa(f, k):vm(g, K)",
        flexybayes(
          y ~ env,
          random = ~ fa(env, 1):vm(gen, K),
          data = met,
          known_matrices = list(K = K)
        )
      )
    ),
    "Known covariance or precision carrier" = list(
      p(
        "vm(g, K)",
        flexybayes(
          y ~ env,
          random = ~ vm(gen, K),
          data = met,
          known_matrices = list(K = K)
        )
      ),
      p(
        "vm(g, cov = fb_cov(...))",
        flexybayes(
          y ~ env,
          random = ~ vm(gen, cov = fb_cov(K)),
          data = met,
          known_matrices = list(K = K)
        )
      )
    ),
    "Pedigree relationship carrier" = list(
      p(
        "ped(g, A)",
        flexybayes(
          y ~ env,
          random = ~ ped(gen, K),
          data = met,
          known_matrices = list(K = K)
        )
      )
    ),
    "Correlated random slope, on brms" = list(
      p("(x | g)", flexybayes(y ~ x + (x | gen), data = met))
    ),
    "Correlated random slope, on INLA" = list(
      p("(x | g)", flexybayes(y ~ x + (x | gen), data = met))
    ),
    "Uncorrelated random slope" = list(
      p("(x || g)", flexybayes(y ~ x + (x || gen), data = met))
    ),
    "Ordinal response, cumulative" = list(
      p(
        "family = \"cumulative\"",
        flexybayes(ord ~ env, random = ~gen, data = met, family = "cumulative")
      )
    ),
    "Ordinal response, continuation ratio" = list(
      p(
        "family = \"cratio\"",
        flexybayes(ord ~ env, random = ~gen, data = met, family = "cratio")
      )
    ),
    "Temporal AR1 on the random side" = list(
      p("~ ar1(t)", flexybayes(y ~ 1, random = ~ ar1(t), data = tg)),
      p("grouped AR1", flexybayes(y ~ 1, random = ~ ar1(t):g, data = tg))
    ),
    "Separable residual AR1 x AR1" = list(
      p(
        "residual = ~ ar1(row):ar1(col)",
        flexybayes(y ~ 1, residual = ~ ar1(row):ar1(col), data = grid)
      )
    ),
    "Separable residual AR1 x AR1 per section" = list(
      p(
        "residual = ~ dsum(~ ar1(row):ar1(col) | trial)",
        flexybayes(
          y ~ trial,
          residual = ~ dsum(~ ar1(row):ar1(col) | trial),
          data = grid2
        )
      )
    ),
    "Random term on selected levels of a factor" = list(
      p(
        "at(f, level):g",
        flexybayes(y ~ env, random = ~ at(env, 1):gen, data = met)
      )
    ),
    "Separable AR1 field per level of a factor" = list(
      p(
        "at(trial):ar1(row):ar1(col)",
        flexybayes(
          y ~ trial,
          random = ~ at(trial):ar1(row):ar1(col),
          data = grid2
        )
      ),
      p(
        "at(trial, level):ar1(row):ar1(col)",
        flexybayes(
          y ~ trial,
          random = ~ at(trial, "A"):ar1(row):ar1(col),
          data = grid2
        )
      )
    ),
    "Penalised spline" = list(
      p("spl(x)", flexybayes(y ~ 1, random = ~ spl(x), data = met)),
      p("s(x)", flexybayes(y ~ 1, random = ~ s(x), data = met))
    ),
    "Gaussian relative weights" = list(
      p(
        "weights = w",
        flexybayes(y ~ env, random = ~gen, data = met, weights = met$w)
      )
    ),
    "Missing response retained as a prediction target" = list(
      p(
        "na_action = \"augment\"",
        flexybayes(y ~ env, random = ~gen, data = met_na, na_action = "augment")
      )
    ),
    "Prediction over a random classify factor" = list(
      p("predict(fit, classify = \"gen\")", predict(stub, classify = "gen"))
    ),
    "Prediction at a level the fit did not see" = list(
      p(
        "predict(fit, newdata, allow_new_levels = TRUE, mean_by = ~ trial)",
        predict(stub, newdata = met, allow_new_levels = TRUE, mean_by = ~trial)
      )
    ),
    "Heterogeneous variance with one common correlation" = list(
      p("corh(f):g", flexybayes(y ~ env, random = ~ corh(env):gen, data = met))
    ),
    "Tensor-product and multivariate smooths" = list(
      p("te(x, z)", flexybayes(y ~ 1, random = ~ te(x, z), data = met)),
      p("ti()", flexybayes(y ~ 1, random = ~ ti(x, z), data = met)),
      p("t2()", flexybayes(y ~ 1, random = ~ t2(x, z), data = met)),
      p("s(x, z)", flexybayes(y ~ 1, random = ~ s(x, z), data = met))
    ),
    "Structured inner term inside a sectioned residual" = list(
      p(
        "dsum(~ ar1(a) | b)",
        flexybayes(y ~ env, residual = ~ dsum(~ ar1(rep) | env), data = met)
      )
    ),
    "Identity covariance written idv()" = list(
      p("idv(g)", flexybayes(y ~ env, random = ~ idv(gen), data = met))
    ),
    "Unstructured covariance written corgh()" = list(
      p(
        "corgh(f):g",
        flexybayes(y ~ env, random = ~ corgh(env):gen, data = met)
      )
    ),
    "Unstructured covariance written chol(), full order" = list(
      p("chol(f):g", flexybayes(y ~ env, random = ~ chol(env):gen, data = met))
    ),
    "Banded Cholesky covariance, chol() below full order" = list(
      p(
        "chol(f, k):g",
        flexybayes(y ~ env, random = ~ chol(env, 1):gen, data = met)
      )
    ),
    "One variance and one correlation shared by every pair of levels" = list(
      p("cor(f):g", flexybayes(y ~ env, random = ~ cor(env):gen, data = met))
    ),
    "Uniform correlation with no grouping term" = list(
      p("cor(f)", flexybayes(y ~ 1, random = ~ cor(env), data = met)),
      p("corh(f)", flexybayes(y ~ 1, random = ~ corh(env), data = met))
    ),
    "AR1 with its variance written, on the random side" = list(
      p("ar1v(t)", flexybayes(y ~ 1, random = ~ ar1v(row), data = grid)),
      p("ar1h(t)", flexybayes(y ~ 1, random = ~ ar1h(row), data = grid))
    ),
    "Separable residual AR1 x AR1 with its variance written" = list(
      p(
        "residual = ~ ar1v(col):ar1(row)",
        flexybayes(y ~ 1, residual = ~ ar1v(col):ar1(row), data = grid)
      ),
      p(
        "residual = ~ ar1h(col):ar1(row)",
        flexybayes(y ~ 1, residual = ~ ar1h(col):ar1(row), data = grid)
      )
    ),
    "Terms sharing one covariance, written str()" = list(
      p(
        "str(~ g + g:x, ~ us(2):id(g))",
        flexybayes(
          y ~ env,
          random = ~ str(~ gen + gen:x, ~ us(2):id(gen)),
          data = met
        )
      )
    ),
    "Block shrinkage priors on fixed coefficients" = list(
      p(
        "ridge_reml()",
        flexybayes(
          y ~ env + x + z,
          data = met,
          prior = fb_prior(
            sigma ~ half_normal(2),
            b(c("x", "z")) ~ ridge_reml()
          )
        )
      ),
      p(
        "group_ridge()",
        flexybayes(
          y ~ env + x + z,
          data = met,
          prior = fb_prior(
            sigma ~ half_normal(2),
            b(c("x", "env")) ~ group_ridge()
          )
        )
      ),
      p(
        "horseshoe(p0 = 1)",
        flexybayes(
          y ~ env + x + z,
          data = met,
          prior = fb_prior(
            sigma ~ half_normal(2),
            b(c("x", "z")) ~ horseshoe(p0 = 1)
          )
        )
      ),
      p(
        "r2d2m2()",
        flexybayes(
          y ~ env + x + z,
          data = met,
          prior = fb_prior(
            sigma ~ half_normal(2),
            b(c("x", "z")) ~ r2d2m2()
          )
        )
      )
    ),
    "Kronecker composition of two structures" = list(
      p(
        "us(trait):vm(g, K)",
        flexybayes(
          y ~ env,
          random = ~ us(trait):vm(gen, K),
          data = met,
          known_matrices = list(K = K)
        )
      ),
      p(
        "vm(g, K):id(f)",
        flexybayes(
          y ~ env,
          random = ~ vm(gen, K):id(env),
          data = met,
          known_matrices = list(K = K)
        )
      ),
      p(
        "at(f):ar1(t)",
        flexybayes(y ~ env, random = ~ at(env):ar1(rep), data = met)
      )
    )
  )
}

# --- the probes of the capability matrix ---------------------------------- #

#' The probes of each capability-matrix row
#'
#' @return A named list, one entry per row of `.fb_capability_matrix()`
#'   keyed by its `model_class`, each a list of probes.
#' @noRd
#' @keywords internal
.fb_native_capability_probes <- function() {
  p <- .fb_native_probe
  list(
    "Gaussian LMM, simple random intercept" = list(
      p("random = ~ g", flexybayes(y ~ env, random = ~gen, data = met)),
      p("(1 | g)", flexybayes(y ~ env + (1 | gen), data = met))
    ),
    "GLMM (binomial, Poisson, negative binomial, gamma, beta), simple random effect" = list(
      p(
        "(1 | g)",
        flexybayes(bin ~ env + (1 | gen), data = met, family = "binomial")
      )
    ),
    "Hurdle gamma (zero mass plus a positive gamma part)" = list(
      p(
        "family = \"hurdle_gamma\"",
        flexybayes(hg ~ env, random = ~gen, data = met, family = "hurdle_gamma")
      )
    ),
    "Ordinal regression (cumulative, continuation ratio)" = list(
      p(
        "family = \"cumulative\"",
        flexybayes(ord ~ env, random = ~gen, data = met, family = "cumulative")
      ),
      p(
        "family = \"cratio\"",
        flexybayes(ord ~ env, random = ~gen, data = met, family = "cratio")
      )
    ),
    "Uncorrelated random slope" = list(
      p("(x || g)", flexybayes(y ~ x + (x || gen), data = met))
    ),
    "Factor-by-numeric fixed interaction" = list(
      p("y ~ f * x", flexybayes(y ~ env * x, data = met))
    ),
    "Correlated random slope" = list(
      p("(x | g)", flexybayes(y ~ x + (x | gen), data = met))
    ),
    "Nested / interaction random effects, multi-stratum" = list(
      p("~ gen:env", flexybayes(y ~ env, random = ~ gen:env, data = met)),
      p(
        "~ env:rep:block",
        flexybayes(y ~ env, random = ~ env:rep:block, data = met)
      )
    ),
    "Heterogeneous variance by factor level" = list(
      p(
        "~ diag(f):g",
        flexybayes(y ~ env, random = ~ diag(env):gen, data = met)
      ),
      p("~ idh(f):g", flexybayes(y ~ env, random = ~ idh(env):gen, data = met)),
      p("~ at(f):g", flexybayes(y ~ env, random = ~ at(env):gen, data = met))
    ),
    "Unstructured genotype-by-environment covariance" = list(
      p("~ us(f):g", flexybayes(y ~ env, random = ~ us(env):gen, data = met))
    ),
    "Heterogeneous variances with one shared correlation" = list(
      p(
        "~ corh(f):g",
        flexybayes(y ~ env, random = ~ corh(env):gen, data = met)
      )
    ),
    "Heterogeneous residual by factor level" = list(
      p(
        "residual = ~ dsum(~ units | f)",
        flexybayes(
          y ~ env,
          random = ~gen,
          residual = ~ dsum(~ units | env),
          data = met
        )
      ),
      p(
        "~ at(f):units",
        flexybayes(
          y ~ env,
          random = ~gen,
          residual = ~ at(env):units,
          data = met
        )
      )
    ),
    "Baseline heteroscedastic MET: iid genotype, iid genotype-by-environment and a sectioned residual" = list(
      p(
        "random = ~ gen + gen:env",
        flexybayes(
          y ~ env,
          random = ~ gen + gen:env,
          residual = ~ dsum(~ units | env),
          data = met
        )
      )
    ),
    "Factor-analytic genotype-by-environment covariance" = list(
      p(
        "~ fa(env, k):gen",
        flexybayes(y ~ env, random = ~ fa(env, 1):gen, data = met)
      )
    ),
    "Multi-trait covariance" = list(
      p(
        "~ us(trait):vm(gen, K)",
        flexybayes(
          y ~ env,
          random = ~ us(trait):vm(gen, K),
          data = met,
          known_matrices = list(K = K)
        )
      )
    ),
    "Known-covariance genomic / pedigree random effect" = list(
      p(
        "~ vm(g, K)",
        flexybayes(
          y ~ env,
          random = ~ vm(gen, K),
          data = met,
          known_matrices = list(K = K)
        )
      ),
      p(
        "~ ped(a, A)",
        flexybayes(
          y ~ env,
          random = ~ ped(gen, K),
          data = met,
          known_matrices = list(K = K)
        )
      )
    ),
    "Separable AR1 spatial field" = list(
      p(
        "random = ~ ar1(row):ar1(col)",
        flexybayes(y ~ 1, random = ~ ar1(row):ar1(col), data = grid)
      ),
      p("random = ~ ar1(t)", flexybayes(y ~ 1, random = ~ ar1(t), data = tg))
    ),
    "Per-trial separable AR1 field" = list(
      p(
        "random = ~ id(trial):ar1(row):ar1(col)",
        flexybayes(y ~ 1, random = ~ id(trial):ar1(row):ar1(col), data = grid2)
      )
    ),
    "Grouped temporal AR1 field" = list(
      p(
        "random = ~ ar1(t):g",
        flexybayes(y ~ 1, random = ~ ar1(t):g, data = tg)
      ),
      p("~ g:ar1(t)", flexybayes(y ~ 1, random = ~ g:ar1(t), data = tg)),
      p("~ ar1(t):id(g)", flexybayes(y ~ 1, random = ~ ar1(t):id(g), data = tg))
    ),
    "Univariate P-spline" = list(
      p("~ spl(x)", flexybayes(y ~ 1, random = ~ spl(x), data = met))
    ),
    "Observation weights (Gaussian, identity link)" = list(
      p(
        "weights = w",
        flexybayes(y ~ env, random = ~gen, data = met, weights = met$w)
      )
    ),
    "Exact sufficient-statistic aggregation (binomial, Poisson)" = list(
      p(
        "aggregate = TRUE",
        flexybayes(
          cnt ~ env,
          random = ~gen,
          data = met,
          family = "poisson",
          aggregate = TRUE
        )
      ),
      p(
        "flexybayes_stream()",
        flexybayes_stream(
          cnt ~ env,
          random = ~gen,
          source = met,
          family = "poisson"
        )
      )
    ),
    "Exact sufficient-statistic aggregation (Gaussian)" = list(
      p(
        "aggregate = TRUE",
        flexybayes(y ~ env, random = ~gen, data = met, aggregate = TRUE)
      ),
      p(
        "flexybayes_stream(family = \"gaussian\")",
        flexybayes_stream(
          y ~ env,
          random = ~gen,
          source = met,
          family = "gaussian"
        )
      )
    )
  )
}

# --- drift ------------------------------------------------------------------ #

#' Stop when a table's rows and the probes have drifted apart
#'
#' Every row has probes, every probe list names a row, and every probe's
#' spelling is written in its row's spelling.
#'
#' @param keys The table's row keys.
#' @param spellings The table's spelling cells, in the order of `keys`.
#' @param probes The probe list, keyed by row.
#' @param what The table's name, for the message.
#' @return `NULL`, invisibly, or does not return.
#' @noRd
#' @keywords internal
.fb_native_check_drift <- function(keys, spellings, probes, what) {
  missing <- setdiff(keys, names(probes))
  extra <- setdiff(names(probes), keys)
  empty <- names(probes)[lengths(probes) == 0L]
  unwritten <- character(0)
  for (k in intersect(keys, names(probes))) {
    written <- spellings[[match(k, keys)]]
    for (probe in probes[[k]]) {
      if (!grepl(probe$spelling, written, fixed = TRUE)) {
        unwritten <- c(unwritten, paste0(k, ": ", probe$spelling))
      }
    }
  }
  if (length(c(missing, extra, empty, unwritten)) == 0L) {
    return(invisible(NULL))
  }
  stop(
    "The ",
    what,
    " and its native Stan probes (tools/native_stan_cells.R) have drifted ",
    "apart.\n",
    if (length(missing) > 0L) {
      paste0("  rows with no probe: ", paste(missing, collapse = " | "), "\n")
    },
    if (length(extra) > 0L) {
      paste0("  probes naming no row: ", paste(extra, collapse = " | "), "\n")
    },
    if (length(empty) > 0L) {
      paste0(
        "  rows with an empty probe list: ",
        paste(empty, collapse = " | "),
        "\n"
      )
    },
    if (length(unwritten) > 0L) {
      paste0(
        "  probe spellings their row does not write: ",
        paste(unwritten, collapse = " | "),
        "\n"
      )
    },
    "Every row's native cell is read from its probes.",
    call. = FALSE
  )
}

# --- running a probe ---------------------------------------------------------- #

#' Run one probe on the native Stan route
#'
#' The call gains `backend = "stan"` and `verbose = FALSE` where its function
#' takes them, and runs with the compile step replaced by a stop that carries
#' the program. The IR the dispatch guard reads and the IR the fit prepares
#' are recorded on the way.
#'
#' @param call The probe's call.
#' @param env The probe data, from [.fb_native_probe_env()].
#' @return A list: `verdict` (`"fits"` or `"refuses"`), `reason` (the reason
#'   code, `""` on a fit), `priors` (the prior module ids, or distribution
#'   names, of the slots the program states, in slot order), `modules` (the
#'   manifest modules the probe reaches), `native_only` (whether the model
#'   is one only the native route fits, `NA` when no IR was read) and
#'   `warnings`.
#' @noRd
#' @keywords internal
.fb_native_cell <- function(call, env) {
  ns <- asNamespace("flexyBayes")
  real_guard <- get(".refuse_unrepresentable_structures", envir = ns)
  real_prepare <- get(".fb_stan_prepare", envir = ns)
  seen <- new.env(parent = emptyenv())
  formal_names <- names(formals(eval(call[[1L]], env)))
  if ("backend" %in% formal_names) {
    call$backend <- "stan"
  }
  if ("verbose" %in% formal_names) {
    call$verbose <- FALSE
  }
  compiled <- function(code, ...) {
    stop(structure(
      class = c("fb_native_compile", "condition"),
      list(
        message = "the program reached compilation",
        call = NULL,
        program = code
      )
    ))
  }
  old <- options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE
  )
  on.exit(options(old), add = TRUE)
  warned <- character(0)
  result <- testthat::with_mocked_bindings(
    withCallingHandlers(
      tryCatch(
        eval(call, env),
        flexybayes_refusal = function(e) e,
        fb_native_compile = function(e) e
      ),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      },
      message = function(m) invokeRestart("muffleMessage")
    ),
    .refuse_unrepresentable_structures = function(fb, backend = NULL) {
      seen$raw <- fb
      real_guard(fb, backend)
    },
    .fb_stan_prepare = function(fb, data, known_matrices = NULL) {
      out <- real_prepare(fb, data, known_matrices)
      seen$ir <- out
      out
    },
    .fb_stan_compile = compiled,
    .package = "flexyBayes"
  )
  native_only <- if (is.null(seen$raw)) {
    NA
  } else {
    ns$.fb_model_native_only(seen$raw)
  }
  if (inherits(result, "fb_native_compile")) {
    return(list(
      verdict = "fits",
      reason = "",
      priors = .fb_native_priors(seen$ir),
      modules = attr(result$program, "modules"),
      native_only = native_only,
      warnings = warned
    ))
  }
  if (inherits(result, "flexybayes_refusal")) {
    return(list(
      verdict = "refuses",
      reason = result$reason_code,
      priors = character(0),
      modules = .fb_native_matched_modules(seen$raw),
      native_only = native_only,
      warnings = warned
    ))
  }
  stop(
    "The native Stan probe `",
    paste(deparse(call), collapse = " "),
    "` returned without reaching compilation or a refusal.",
    call. = FALSE
  )
}

#' The priors a prepared IR's program states
#'
#' @param ir The IR the fit prepared.
#' @return The distributions of the prior slots, flat ones left out, each
#'   named by the id of the prior module that defines it where one does, in
#'   slot order.
#' @noRd
#' @keywords internal
.fb_native_priors <- function(ir) {
  ns <- asNamespace("flexyBayes")
  slots <- ns$.fb_stan_ir_prior_slots(ir)
  stated <- unique(slots$distribution[slots$distribution != "flat"])
  modules <- Filter(
    function(m) identical(m$kind, "prior"),
    ns$.fb_stan_modules()
  )
  ids <- stats::setNames(
    vapply(modules, `[[`, character(1L), "id"),
    vapply(modules, `[[`, character(1L), "distribution")
  )
  unname(ifelse(stated %in% names(ids), ids[stated], stated))
}

#' The modules that would lower the parts of a refused model
#'
#' The family module that matches its family and link, the covariance
#' module each random term matches (`.fb_stan_match_module()`), and the
#' modules those name in `requires`. A model refused before its terms were
#' matched to modules, a factor-analytic term at a rank no validation has
#' admitted for one, still names the module that lowers it.
#'
#' @param ir The IR the dispatch guard read, or `NULL`.
#' @return A character vector of module ids.
#' @noRd
#' @keywords internal
.fb_native_matched_modules <- function(ir) {
  if (is.null(ir)) {
    return(character(0))
  }
  ns <- asNamespace("flexyBayes")
  modules <- ns$.fb_stan_modules()
  family <- names(Filter(
    function(m) {
      identical(m$kind, "family") &&
        identical(m$family, ir$family) &&
        identical(m$link, ir$link)
    },
    modules
  ))
  terms <- unlist(
    lapply(ir$random_terms, ns$.fb_stan_match_module),
    use.names = FALSE
  )
  required <- unlist(
    lapply(modules[terms], function(m) {
      if (is.character(m$requires)) m$requires else NULL
    }),
    use.names = FALSE
  )
  unique(c(family, terms, required))
}

#' The native cells of every probe of a table
#'
#' @param probes The probe list, keyed by row.
#' @param env The probe data.
#' @return A data frame with one row per probe: `key`, `spelling`,
#'   `verdict`, `reason`, `priors` and `modules` (each comma-joined),
#'   `native_only` and `warnings` (joined by newlines).
#' @noRd
#' @keywords internal
.fb_native_cells <- function(probes, env = .fb_native_probe_env()) {
  rows <- lapply(names(probes), function(key) {
    lapply(probes[[key]], function(probe) {
      cell <- .fb_native_cell(probe$call, env)
      data.frame(
        key = key,
        spelling = probe$spelling,
        verdict = cell$verdict,
        reason = cell$reason,
        priors = paste(cell$priors, collapse = ", "),
        modules = paste(cell$modules, collapse = ", "),
        native_only = cell$native_only,
        warnings = paste(cell$warnings, collapse = "\n"),
        stringsAsFactors = FALSE
      )
    })
  })
  out <- do.call(rbind, unlist(rows, recursive = FALSE))
  rownames(out) <- NULL
  out
}

#' The manifest modules a table's probes reach
#'
#' @param cells The cells from [.fb_native_cells()].
#' @return A character vector of module ids.
#' @noRd
#' @keywords internal
.fb_native_modules_reached <- function(cells) {
  ids <- unlist(strsplit(cells$modules, ", ", fixed = TRUE), use.names = FALSE)
  unique(ids[nzchar(ids)])
}

#' The native cells of the translation registry
#'
#' @return The cells, from [.fb_native_cells()], after the drift check.
#' @noRd
#' @keywords internal
.fb_native_registry_cells <- function() {
  reg <- asNamespace("flexyBayes")$.fb_translation_registry()
  probes <- .fb_native_registry_probes()
  .fb_native_check_drift(
    reg$structure,
    reg$spelling,
    probes,
    "translation registry"
  )
  .fb_native_cells(probes)
}

#' The native cells of the capability matrix
#'
#' @return The cells, from [.fb_native_cells()], after the drift check.
#' @noRd
#' @keywords internal
.fb_native_capability_cells <- function() {
  cap <- asNamespace("flexyBayes")$.fb_capability_matrix()
  probes <- .fb_native_capability_probes()
  .fb_native_check_drift(
    cap$model_class,
    cap$spelling,
    probes,
    "capability matrix"
  )
  .fb_native_cells(probes)
}
