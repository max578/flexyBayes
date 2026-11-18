# emit_stan.R, the native Stan emitter: IR to Stan program text.
#
# A program is composed from modules. Each module is one file of Stan
# functions in inst/stan/functions/, one per family or covariance function,
# with a manifest entry naming its file, the oldest CmdStan it compiles on
# (`stan_floor`) and its lowering: a function that returns the program
# fragments for one family or one random term. The fixed effects are the
# one part every program has, and their fragments are written here. The
# emitter only composes fragments, so a new module adds a manifest entry and
# a file and touches nothing else. Every prior is stated in the program text
# with a normalised `_lpdf`, so the program's log density is the model's.
#
# A family, term or residual that no module lowers is refused by name.

#' The native Stan modules
#'
#' Each entry is a manifest row. A family module carries the `family` and
#' `link` it lowers, and a covariance module the IR `term_types` it lowers.
#' `lower(ir, i)` returns the fragments of one instance as a list with any
#' of the elements `data`, `parameters`, `transformed`, `eta`, `priors` and
#' `likelihood`, each a character vector of program lines. `i` is the
#' position of the random term among the IR's random terms, and is unused
#' by a family module.
#'
#' Each module also states its density in dense R, written from the model
#' and not from its Stan text, for the point-value gate
#' (R/stan_reference.R). `reference_layout(ir, i, data)` lists the
#' module's parameters in their declaration order, each with its length and
#' lower bound. `reference_density()` evaluates the module at constrained
#' parameter values `theta`: a covariance module's takes `(ir, i, theta,
#' data)` and returns its `eta` contribution and `log_density`, and a family
#' module's takes `(ir, theta, eta, data)` and returns the log density of
#' its prior and of the response.
#'
#' @return A named list of manifest entries: `id`, `kind` (`"family"` or
#'   `"covariance"`), `version`, `stan_floor`, `file` (under
#'   `inst/stan/functions/`), the selector fields above, `lower`,
#'   `reference_layout` and `reference_density`.
#' @noRd
#' @keywords internal
.fb_stan_modules <- function() {
  list(
    gaussian = list(
      id = "gaussian",
      kind = "family",
      version = "1",
      stan_floor = "2.40.0",
      file = "family_gaussian.stan",
      family = "gaussian",
      link = "identity",
      lower = function(ir, i = NULL) {
        list(
          data = "  vector[N] y;",
          parameters = "  real<lower=0> sigma;",
          priors = .fb_stan_prior_line(ir, "sigma"),
          likelihood = "  target += fb_gaussian_lpdf(y | eta, sigma);"
        )
      },
      reference_layout = function(ir, i = NULL, data) {
        list(sigma = list(size = 1L, lower = 0))
      },
      reference_density = function(ir, theta, eta, data) {
        .fb_stan_reference_prior(ir, "sigma", theta$sigma) +
          sum(stats::dnorm(data$y, eta, theta$sigma, log = TRUE))
      }
    ),
    id = list(
      id = "id",
      kind = "covariance",
      version = "1",
      stan_floor = "2.40.0",
      file = "cov_id.stan",
      term_types = c("simple", "ide", "id"),
      lower = function(ir, i) {
        list(
          data = c(
            sprintf("  int<lower=1> J_%d;", i),
            sprintf("  array[N] int<lower=1, upper=J_%d> idx_%d;", i, i)
          ),
          parameters = c(
            sprintf("  real<lower=0> sd_%d;", i),
            sprintf("  vector[J_%d] z_%d;", i, i)
          ),
          transformed = sprintf(
            "  vector[J_%d] u_%d = fb_id_effects(z_%d, sd_%d);",
            i,
            i,
            i,
            i
          ),
          eta = sprintf("  eta += u_%d[idx_%d];", i, i),
          priors = c(
            .fb_stan_prior_line(ir, sprintf("sd_%d", i)),
            sprintf("  target += fb_id_lpdf(z_%d);", i)
          )
        )
      },
      reference_layout = function(ir, i, data) {
        n_levels <- length(ir$random_terms[[i]]$var_levels)
        list(
          sd = list(size = 1L, lower = 0),
          z = list(size = n_levels, lower = -Inf)
        )
      },
      reference_density = function(ir, i, theta, data) {
        # The effects are the term's SD times its standardised effects, and
        # reach the observations through a dense indicator design.
        term <- ir$random_terms[[i]]
        Z <- outer(as.character(data$frame[[term$var]]), term$var_levels, "==")
        list(
          eta = drop(Z %*% (theta$sd * theta$z)),
          log_density = .fb_stan_reference_prior(
            ir,
            sprintf("sd_%d", i),
            theta$sd
          ) +
            sum(stats::dnorm(theta$z, log = TRUE))
        )
      }
    ),
    half_normal = list(
      id = "half_normal",
      kind = "prior",
      version = "1",
      stan_floor = "2.40.0",
      file = "prior_half_normal.stan",
      distribution = "fb_half_normal"
    )
  )
}

# The IR fixed-term types the fixed design lowers.
.FB_STAN_FIXED_TYPES <- c(
  "continuous",
  "factor",
  "interaction",
  "factor_interaction",
  "factor_numeric_interaction"
)


#' The fixed effects' program fragments
#'
#' @param ir An `fb_terms` object.
#' @return A list of fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_fixed_fragments <- function(ir) {
  list(
    data = c("  int<lower=0> K;", "  matrix[N, K] X;"),
    parameters = "  vector[K] b;",
    eta = "  vector[N] eta = X * b;",
    priors = .fb_stan_prior_line(ir, "b")
  )
}


#' Refuse a part of the model no native module lowers
#'
#' @param what A short description of the part, naming it as written.
#' @param instead The sentence that says what to do instead.
#' @return Does not return.
#' @noRd
#' @keywords internal
.fb_stan_not_lowered <- function(
  what,
  instead = "backend = \"inla\" or backend = \"brms\" may fit it."
) {
  stop(.fb_refusal_condition(
    reason_code = "native_stan_not_lowered",
    message = paste0(
      "The native Stan route has no module for ",
      what,
      ", so it is refused instead of fitted as another model.\n  ",
      instead
    )
  ))
}


#' Check that every part of the IR has a native lowering
#'
#' @param ir An `fb_terms` object.
#' @return A list: `family`, the id of the family module, `terms`, the id
#'   of the covariance module for each random term in IR order, and
#'   `priors`, the ids of the prior modules the slots use.
#' @noRd
#' @keywords internal
.fb_stan_lowering_plan <- function(ir) {
  modules <- .fb_stan_modules()
  kinds <- vapply(modules, `[[`, character(1), "kind")

  # Family ------------------------------------------------------------------
  family <- Filter(
    function(m) {
      identical(m$family, ir$family) && identical(m$link, ir$link)
    },
    modules[kinds == "family"]
  )
  if (length(family) == 0L) {
    .fb_stan_not_lowered(paste0(
      "family ",
      ir$family,
      " with link ",
      ir$link
    ))
  }

  # Offsets, addition terms, fixed terms ------------------------------------
  if (length(ir$offsets) > 0L) {
    .fb_stan_not_lowered("an offset")
  }
  n_addition <- length(ir$addition_terms)
  if (n_addition > 0L) {
    .fb_stan_not_lowered(paste0(
      "the response addition ",
      if (n_addition == 1L) "term " else "terms ",
      paste(names(ir$addition_terms), collapse = ", ")
    ))
  }
  for (term in ir$fixed_terms) {
    if (!term$type %in% .FB_STAN_FIXED_TYPES) {
      .fb_stan_not_lowered(paste0(
        "the fixed term ",
        term$label %||% term$var %||% term$type,
        " (",
        term$type,
        ")"
      ))
    }
  }

  # Random terms, each to the covariance module that lowers its type --------
  covariance <- modules[kinds == "covariance"]
  terms <- vapply(
    ir$random_terms,
    function(term) {
      hit <- Filter(function(m) term$type %in% m$term_types, covariance)
      if (length(hit) == 0L) {
        .fb_stan_not_lowered(paste0(
          "the random term ",
          term$var %||% term$type,
          " (",
          term$type,
          ")"
        ))
      }
      hit[[1L]]$id
    },
    character(1)
  )

  residual_types <- vapply(ir$residual_terms, `[[`, character(1), "type")
  if (!identical(residual_types, "units")) {
    .fb_stan_not_lowered(paste0(
      "the residual ",
      paste(residual_types, collapse = " + ")
    ))
  }

  # Priors, each slot's distribution to the module that defines it ----------
  slots <- .fb_stan_ir_prior_slots(ir)
  priors <- Filter(
    function(m) m$distribution %in% slots$distribution,
    modules[kinds == "prior"]
  )
  list(
    family = family[[1L]]$id,
    terms = unname(terms),
    priors = unname(vapply(priors, `[[`, character(1), "id"))
  )
}


#' Write the Stan program for an IR
#'
#' The data block opens with the response, and every other block lists the
#' fixed effects first, then the family, then the random terms in IR order.
#'
#' @param ir An `fb_terms` object.
#' @return A character vector of program lines, with attributes `modules`
#'   (the module ids used) and `stan_floor` (the highest floor among them).
#' @noRd
#' @keywords internal
.fb_emit_stan <- function(ir) {
  plan <- .fb_stan_lowering_plan(ir)
  all_modules <- .fb_stan_modules()
  module_ids <- unique(c(plan$family, plan$terms, plan$priors))
  modules <- all_modules[module_ids]

  # Fragments, one set per part ---------------------------------------------
  fixed <- .fb_stan_fixed_fragments(ir)
  family <- all_modules[[plan$family]]$lower(ir)
  terms <- lapply(seq_along(plan$terms), function(i) {
    all_modules[[plan$terms[[i]]]]$lower(ir, i)
  })
  parts <- c(list(fixed, family), terms)
  collect <- function(field, from = parts) {
    unlist(lapply(from, `[[`, field), use.names = FALSE)
  }

  # Functions block, one module file after another ------------------------
  functions <- unlist(
    lapply(modules, function(m) {
      path <- system.file("stan", "functions", m$file, package = "flexyBayes")
      if (!nzchar(path)) {
        stop(
          "The Stan module file ",
          m$file,
          " is not installed.",
          call. = FALSE
        )
      }
      c(
        paste0("  // module ", m$id, " ", m$version),
        paste0("  ", readLines(path))
      )
    }),
    use.names = FALSE
  )

  transformed <- collect("transformed")
  program <- c(
    "// flexyBayes native Stan program, IR schema 1",
    "functions {",
    functions,
    "}",
    "data {",
    "  int<lower=1> N;",
    collect("data", c(list(family, fixed), terms)),
    "}",
    "parameters {",
    collect("parameters"),
    "}",
    if (length(transformed) > 0L) {
      c("transformed parameters {", transformed, "}")
    },
    "model {",
    collect("eta"),
    collect("priors"),
    collect("likelihood"),
    "}"
  )
  floors <- vapply(modules, `[[`, character(1), "stan_floor")
  structure(
    program,
    modules = module_ids,
    stan_floor = as.character(max(package_version(floors)))
  )
}
