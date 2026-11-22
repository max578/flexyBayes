# emit_stan.R, the native Stan emitter: IR to Stan program text.
#
# A program is composed from modules. Each module is one file of Stan
# functions in inst/stan/functions/, one per family or covariance function,
# with a manifest entry naming its file (a covariance module the composer
# lowers with built-in functions alone has none), the oldest CmdStan it
# compiles on (`stan_floor`) and its lowering: a function that returns the
# program fragments for one family or one random term. The fixed effects are
# the one part every program has, and their fragments are written here. The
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
#' A covariance module whose effects enter the linear predictor states its
#' covariance by `factors(ir, i)`, the term's outer and inner Cholesky
#' factors (R/stan_compose.R), and forms its effects with the composer.
#'
#' A covariance module lowers only the plain spelling of its term types
#' unless it lists others in `parameterisations`: the keys
#' `.fb_stan_term_parameterisation()` returns (`"param=corgh"`,
#' `"param=chol"`, `"spelled=idv"`, `"row_variance=single"` and others),
#' with `""` for the plain spelling. A module for `us` that does not list
#' `"param=corgh"` therefore never receives a corgh() term, and one that
#' lists it reads `term$param` (and `term$rank` for chol()) to choose its
#' parameterisation.
#'
#' A covariance module may also carry `selects(term)`, which narrows the
#' terms of its `term_types` it lowers; `slot_key(term)`, the target key of
#' its one standard-deviation slot when that is not `term$var`;
#' `fit_surface = FALSE` when its draws have no canonical names yet, so that
#' only its program is written; `requires`, the ids of the modules whose
#' function files its program calls (a `"helper"` module, a function file
#' with no lowering, or another module), or a function `(ir, i)` returning
#' them for one term; and
#' `prior_slots(ir, i)` and `stan_data(ir, i, data)`, its own slot rows and
#' program data in place of one standard deviation and one level index. A
#' module with `marginal = TRUE` integrates its effects out: its
#' `likelihood` fragment replaces the family's, it adds nothing to `eta`,
#' and its `reference_density(ir, i, theta, data, eta, sigma)` returns the
#' log density of the response and of its priors. A module with
#' `draw_names(ir, i)` names its draws itself (R/fit_stan.R): it returns
#' the canonical names of its reported `parameters` and of its `effects`,
#' each keyed by the program's names.
#'
#' A family module may carry `stan_data(ir, data)`, its program data beyond
#' the response, and `draw_names(ir)`, the canonical names of its residual
#' standard deviations keyed by the program's names (R/stan_residual.R).
#'
#' @return A named list of manifest entries: `id`, `kind` (`"family"`,
#'   `"covariance"`, `"prior"` or `"helper"`), `version`, `stan_floor`,
#'   `file` (under `inst/stan/functions/`; absent for a module whose
#'   lowering calls no function of its own), the selector fields above,
#'   `lower`, `reference_layout` and `reference_density`.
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
      lower = .fb_stan_gaussian_lower,
      stan_data = .fb_stan_residual_data,
      draw_names = .fb_stan_residual_names,
      reference_layout = .fb_stan_gaussian_reference_layout,
      reference_density = .fb_stan_gaussian_reference_density
    ),
    id = list(
      id = "id",
      kind = "covariance",
      version = "1",
      stan_floor = "2.40.0",
      file = "cov_id.stan",
      term_types = c("simple", "ide", "id"),
      parameterisations = c("", "spelled=idv"),
      factors = .fb_stan_id_factors,
      draw_names = .fb_stan_id_draw_names,
      lower = .fb_stan_id_lower,
      reference_layout = function(ir, i, data) {
        n_levels <- length(ir$random_terms[[i]]$var_levels)
        list(
          sd = list(size = 1L, lower = 0),
          z = list(size = n_levels, lower = -Inf)
        )
      },
      reference_density = function(ir, i, theta, data) {
        # The effects are the Kronecker product of a 1 x 1 factor (the SD)
        # and the identity on the levels, and reach the observations
        # through a dense indicator design.
        term <- ir$random_terms[[i]]
        Z <- outer(as.character(data$frame[[term$var]]), term$var_levels, "==")
        u <- .fb_stan_reference_effects(
          matrix(theta$sd),
          diag(length(term$var_levels)),
          theta$z
        )
        list(
          eta = drop(Z %*% u),
          log_density = .fb_stan_reference_prior(
            ir,
            sprintf("sd_%d", i),
            theta$sd
          ) +
            sum(stats::dnorm(theta$z, log = TRUE))
        )
      }
    ),
    id_interaction = .fb_stan_interaction_module(),
    fa_core = list(
      id = "fa_core",
      kind = "helper",
      version = "1",
      stan_floor = "2.40.0",
      file = "fa_core.stan"
    ),
    diag = .fb_stan_diag_module(),
    vm = .fb_stan_vm_module(),
    fa_k1 = .fb_stan_fa_module("fa_k1", "cov_fa_k1.stan", "K1"),
    fa_k2 = .fb_stan_fa_module("fa_k2", "cov_fa_k2.stan", "K2"),
    us = .fb_stan_cc_module(
      "us",
      "cov_us.stan",
      "us_gxe",
      version = "2",
      parameterisations = c("", "param=corgh", "param=chol"),
      selects = .fb_stan_us_selects
    ),
    chol_banded = .fb_stan_chol_banded_module(),
    equicor = .fb_stan_cc_module(
      "equicor",
      "cov_equicorrelation.stan",
      c("interaction_generic", "corh_gxe"),
      kinds = c("cor", "corh")
    ),
    ar1 = .fb_stan_cc_module("ar1", "cov_ar1.stan", c("ar1", "ar1_spatial")),
    ar1_separable = .fb_stan_sep_module(),
    kronecker = .fb_stan_kron_module(),
    half_normal = list(
      id = "half_normal",
      kind = "prior",
      version = "2",
      stan_floor = "2.40.0",
      file = "prior_half_normal.stan",
      distribution = "fb_half_normal"
    ),
    lkj_corr_cholesky = list(
      id = "lkj_corr_cholesky",
      kind = "prior",
      version = "1",
      stan_floor = "2.40.0",
      file = "prior_lkj_corr_cholesky.stan",
      distribution = "fb_lkj_corr_cholesky"
    ),
    uniform = list(
      id = "uniform",
      kind = "prior",
      version = "2",
      stan_floor = "2.40.0",
      file = "prior_uniform.stan",
      distribution = "fb_uniform"
    )
  )
}

#' The factors of an id() term
#'
#' One standard deviation on independent levels: a scalar outer factor by
#' the identity on the term's levels.
#'
#' @param ir An `fb_terms` object.
#' @param i The position of the term among the IR's random terms.
#' @return A list of the `outer` and `inner` factors.
#' @noRd
#' @keywords internal
.fb_stan_id_factors <- function(ir, i) {
  list(
    outer = .fb_stan_factor("scalar", "1", sprintf("sd_%d", i)),
    inner = .fb_stan_factor("identity", sprintf("J_%d", i))
  )
}


#' The program fragments of an id() term
#'
#' One standard deviation `sd_i`, standardised effects `z_i` over the `J_i`
#' levels, and each row's level in `idx_i`. The interaction module
#' (R/stan_interaction.R) lowers A:B with the same fragments.
#'
#' @param ir An `fb_terms` object.
#' @param i The position of the term among the IR's random terms.
#' @return A list of fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_id_lower <- function(ir, i) {
  factors <- .fb_stan_id_factors(ir, i)
  list(
    data = c(
      sprintf("  int<lower=1> J_%d;", i),
      sprintf("  array[N] int<lower=1, upper=J_%d> idx_%d;", i, i)
    ),
    parameters = c(
      sprintf("  real<lower=0> sd_%d;", i),
      sprintf("  vector[J_%d] z_%d;", i, i)
    ),
    transformed = .fb_stan_compose(i, factors$outer, factors$inner),
    eta = sprintf("  eta += u_%d[idx_%d];", i, i),
    priors = c(
      .fb_stan_prior_line(ir, sprintf("sd_%d", i)),
      sprintf("  target += fb_id_lpdf(z_%d);", i)
    )
  )
}


#' The canonical names of an id() term's draws
#'
#' The standard deviation is `sd_<f>` and the effects `r_<f>[<level>]`.
#' idv(f) is the same covariance, and ASReml names its variance `f!f`
#' where it names that of id(f) `f`, so its standard deviation is
#' `sd_<f>!<f>`.
#'
#' @param ir An `fb_terms` object.
#' @param i The position of the term among the IR's random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects`.
#' @noRd
#' @keywords internal
.fb_stan_id_draw_names <- function(ir, i) {
  term <- ir$random_terms[[i]]
  levels <- term$var_levels
  sd_name <- if (identical(term$spelled, "idv")) {
    paste0("sd_", term$var, "!", term$var)
  } else {
    paste0("sd_", term$var)
  }
  list(
    parameters = stats::setNames(sd_name, sprintf("sd_%d", i)),
    effects = stats::setNames(
      sprintf("r_%s[%s]", term$var, levels),
      sprintf("u_%d[%d]", i, seq_along(levels))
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
  blocks <- .fb_block_prior_labels(ir)
  if (length(blocks) > 0L) {
    .fb_stan_not_lowered(
      paste0("the block prior `", blocks[[1L]], "`"),
      instead = paste0(
        "Block priors read and write their slots, but the program does not ",
        "yet state them. Fit without the block prior."
      )
    )
  }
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


#' The parameterisation key of a random term
#'
#' The plain spellings carry none of the parameterisation fields and get
#' `""`. idv(), corgh(), chol(), ar1v() and ar1h() read into the IR nodes of
#' id(), us() and ar1() with a field naming the parameterisation, and get
#' one `field=value` entry per such field, sorted and joined by `;`, for
#' example `"param=chol"` or `"col_variance=per_level"`. The order of a
#' chol() term (`rank`) is not part of the key: a module for chol() reads
#' it from the term.
#'
#' @param term One IR term.
#' @return A single string.
#' @noRd
#' @keywords internal
.fb_stan_term_parameterisation <- function(term) {
  fields <- intersect(sort(.FB_NATIVE_ONLY_FIELDS), names(term))
  fields <- fields[!vapply(term[fields], is.null, logical(1L))]
  if (length(fields) == 0L) {
    return("")
  }
  paste0(
    fields,
    "=",
    vapply(term[fields], as.character, character(1L)),
    collapse = ";"
  )
}


#' The covariance module of each random term
#'
#' A module lowers a term when the term's type is among its `term_types`,
#' the term's parameterisation key is among its `parameterisations` (the
#' plain spelling, `""`, when the module lists none), and its `selects()`,
#' if it has one, accepts the term.
#'
#' @param ir An `fb_terms` object.
#' @return A character vector of module ids, one per random term in IR
#'   order. Refuses by name a term no module lowers.
#' @noRd
#' @keywords internal
.fb_stan_term_module_ids <- function(ir) {
  vapply(
    ir$random_terms,
    function(term) {
      key <- .fb_stan_term_parameterisation(term)
      hit <- .fb_stan_match_module(term)
      if (is.null(hit)) {
        if (nzchar(key)) {
          .fb_stan_not_lowered(
            paste0("the random term ", .fb_native_only_spelling(term)),
            "flexyBayes has no INLA or brms lowering for it either."
          )
        }
        if (term$type %in% c("cor", "corh", "corh_gxe")) {
          .fb_stan_not_lowered(
            paste0(
              "the random term ",
              term$var %||% term$outer %||% term$type,
              " (",
              term$type,
              ")"
            ),
            "flexyBayes has no INLA or brms lowering for it either."
          )
        }
        if (
          term$type %in%
            c("str", "interaction_generic", "vm_gxe", "at_ar1_partial")
        ) {
          .fb_stan_not_lowered(
            paste0(
              "the random term ",
              .fb_stan_kron_spelling(term),
              ", which composes no outer and inner structure pair it ",
              "lowers"
            ),
            "flexyBayes has no INLA or brms lowering for it either."
          )
        }
        if (identical(term$type, "combo")) {
          vars <- .fb_nested_vars(term)
          .fb_stan_not_lowered(paste0(
            "the random term ",
            paste(vars, collapse = ":"),
            ", an interaction of ",
            length(vars),
            " factors"
          ))
        }
        .fb_stan_not_lowered(paste0(
          "the random term ",
          term$var %||% term$type,
          " (",
          term$type,
          ")"
        ))
      }
      hit
    },
    character(1)
  )
}


#' The covariance module that lowers one term
#'
#' The first module in manifest order whose `term_types` hold the term's
#' type, whose `parameterisations` hold its key, and whose `selects()`, if
#' it has one, accepts it.
#'
#' @param term One random term of the IR.
#' @return The module id, or `NULL` when no module lowers the term.
#' @noRd
#' @keywords internal
.fb_stan_match_module <- function(term) {
  key <- .fb_stan_term_parameterisation(term)
  for (m in .fb_stan_modules()) {
    if (
      identical(m$kind, "covariance") &&
        term$type %in% m$term_types &&
        key %in% (m$parameterisations %||% "") &&
        (is.null(m$selects) || isTRUE(m$selects(term)))
    ) {
      return(m$id)
    }
  }
  NULL
}


#' Check that every part of the IR has a native lowering
#'
#' @param ir An `fb_terms` object.
#' @return A list: `family`, the id of the family module, `terms`, the id
#'   of the covariance module for each random term in IR order, `helpers`,
#'   the helper modules those require, and `priors`, the ids of the prior
#'   modules the slots use.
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
    # An addition term is named by its type, `weights` for example.
    added <- vapply(
      ir$addition_terms,
      function(a) a$type %||% "of unknown type",
      character(1)
    )
    .fb_stan_not_lowered(paste0(
      "the response addition ",
      if (n_addition == 1L) "term " else "terms ",
      paste(added, collapse = ", ")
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

  # Random terms, each to the covariance module that lowers it --------------
  .fb_stan_fa_check(ir)
  terms <- .fb_stan_term_module_ids(ir)
  helpers <- unique(unlist(
    lapply(seq_along(terms), function(i) {
      r <- modules[[terms[[i]]]]$requires
      if (is.function(r)) r(ir, i) else r
    }),
    use.names = FALSE
  ))
  # A marginal module's density is a Gaussian one: it reads the family's
  # sigma as the residual SD.
  marginal <- vapply(modules[terms], function(m) isTRUE(m$marginal), logical(1))
  if (any(marginal) && !identical(family[[1L]]$id, "gaussian")) {
    stop(.fb_refusal_condition(
      reason_code = "fa_kernel_cannot_carry",
      message = paste0(
        "A factor-analytic term is fitted with a Gaussian response on the ",
        "identity link, and this model has family ",
        ir$family,
        " with link ",
        ir$link,
        ". Write diag(f):g for one genotype variance per level of f."
      ),
      feature = "family"
    ))
  }

  residual_types <- vapply(ir$residual_terms, `[[`, character(1), "type")
  by <- .fb_stan_residual_by(ir)
  # A model written in brms grammar, with bar terms, reaches here with no
  # residual term: the native route reads ASReml syntax only.
  if (length(residual_types) == 0L && identical(ir$source, "brms")) {
    .fb_stan_not_lowered(
      "a model written in brms grammar, with bar terms",
      instead = paste0(
        "Write it in ASReml syntax, random = ~ g for (1 | g), which the ",
        "native route reads, or fit it with backend = \"brms\"."
      )
    )
  }
  if (length(residual_types) == 0L) {
    .fb_stan_not_lowered("a model with no residual term")
  }
  if (!identical(residual_types, "units") && is.null(by)) {
    .fb_stan_not_lowered(paste0(
      "the residual ",
      paste(residual_types, collapse = " + ")
    ))
  }
  # Each marginal module's likelihood replaces the family's, so a model
  # carries one.
  if (sum(marginal) > 1L) {
    .fb_stan_not_lowered(
      "two terms whose effects are integrated out of the likelihood"
    )
  }
  # A residual field is the whole residual: the model's residual is the
  # nugget-free units term R/fb.R leaves beside it.
  field <- vapply(ir$random_terms, function(t) isTRUE(t$residual), logical(1))
  if (any(field) && !.fb_stan_nugget_free(ir)) {
    .fb_stan_not_lowered(
      "a residual field beside a residual with its own variance"
    )
  }
  # A marginal module reads one residual SD for every row.
  if (!is.null(by) && any(marginal)) {
    .fb_stan_not_lowered(paste0(
      "the residual dsum(~ units | ",
      by$var,
      ") together with a term whose effects are integrated out of the ",
      "likelihood, which reads one residual SD for every row"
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
    helpers = as.character(helpers),
    priors = unname(vapply(priors, `[[`, character(1), "id"))
  )
}


#' Write the Stan program for an IR
#'
#' The data block opens with the response, and every other block lists the
#' fixed effects first, then the family, then the random terms in IR order.
#' The functions block holds the family's module, then the helper modules,
#' then the term and prior modules.
#'
#' With `blups = TRUE` the program is the one that draws a marginal
#' term's effects on demand: the same data, parameters and model, the data
#' block extended by the terms' `blup_data` lines, and a generated
#' quantities block that declares the terms' `blup_declare` outputs and
#' fills them by the `blup` statements, with `eta` rebuilt in a local
#' block. Its parameters are the sampling program's, so it runs over a
#' fit's draws with cmdstanr's `$generate_quantities()`.
#'
#' @param ir An `fb_terms` object.
#' @param blups `TRUE` for the program that draws a marginal term's
#'   effects.
#' @return A character vector of program lines, with attributes `modules`
#'   (the module ids used) and `stan_floor` (the highest floor among them).
#' @noRd
#' @keywords internal
.fb_emit_stan <- function(ir, blups = FALSE) {
  plan <- .fb_stan_lowering_plan(ir)
  all_modules <- .fb_stan_modules()
  module_ids <- unique(c(plan$family, plan$helpers, plan$terms, plan$priors))
  modules <- all_modules[module_ids]

  # Fragments, one set per part ---------------------------------------------
  fixed <- .fb_stan_fixed_fragments(ir)
  family <- all_modules[[plan$family]]$lower(ir)
  terms <- lapply(seq_along(plan$terms), function(i) {
    all_modules[[plan$terms[[i]]]]$lower(ir, i)
  })
  # A marginal term's likelihood replaces the family's.
  marginal <- vapply(
    all_modules[plan$terms],
    function(m) isTRUE(m$marginal),
    logical(1)
  )
  if (any(marginal)) {
    family$likelihood <- NULL
  }
  parts <- c(list(fixed, family), terms)
  collect <- function(field, from = parts) {
    unlist(lapply(from, `[[`, field), use.names = FALSE)
  }

  # Functions block, one module file after another; a module whose
  # lowering needs no function of its own has no file ---------------------
  functions <- unlist(
    lapply(modules, function(m) {
      if (is.null(m$file)) {
        return(NULL)
      }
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
  generated <- if (isTRUE(blups)) {
    c(
      "generated quantities {",
      collect("blup_declare", terms),
      "  {",
      paste0("  ", collect("eta")),
      collect("blup", terms),
      "  }",
      "}"
    )
  }
  program <- c(
    "// flexyBayes native Stan program, IR schema 1",
    "functions {",
    functions,
    "}",
    "data {",
    "  int<lower=1> N;",
    collect("data", c(list(family, fixed), terms)),
    if (isTRUE(blups)) collect("blup_data", terms),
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
    "}",
    generated
  )
  floors <- vapply(modules, `[[`, character(1), "stan_floor")
  structure(
    program,
    modules = module_ids,
    stan_floor = as.character(max(package_version(floors)))
  )
}
