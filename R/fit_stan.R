# fit_stan.R, the native Stan engine: data, prior readback, manifest, the
# engine call and the `flexybayes_stan` fit object.
#
# The engine writes the program with .fb_emit_stan(), builds the program's
# data from the IR and the analysis data, compiles and samples through the
# runner (R/stan_runner.R), and returns a fit of class
# c("flexybayes_stan", "flexybayes", "list") with the slots `stan` (the
# CmdStanMCMC), `glm`, `fb`, `data` and `extras`.
#
# The priors the fit records are read back from the program text: every
# `target += <dist>_lpdf(<parameter> | <arguments>);` statement on a declared
# parameter is one readback row. The manifest compares each row with the
# prior the IR records. Under an `fb_prior()`, the half-normal default
# included, each standard deviation carries a half-normal and the fixed
# effects are flat unless the call supplies `prior_fixed_sd`, which puts
# normal(0, prior_fixed_sd) on each of them. Under the scalar pair, used when
# `prior_vc_sd` is passed without an `fb_prior()`, the fixed effects carry
# normal(0, prior_fixed_sd) and each standard deviation lognormal(0,
# prior_vc_sd).
#
# Draws carry canonical names: "(Intercept)" and the other fixed-effect
# columns as model.matrix() names them, "sigma", "sd_<group>", and each
# random effect as "r_<group>[<level>]", the posterior of that level's
# effect (its BLUP draws).

# --- data -------------------------------------------------------------- #

#' The data of a native Stan program
#'
#' @param ir An `fb_terms` object.
#' @param data The analysis data, as the missing-response layer left it.
#' @param fixed_formula The two-sided fixed formula.
#' @return A named list: `N`, `y`, `K`, `X` (with the design's column
#'   names), the family's own data (the sectioned residual's `n_sigma` and
#'   `sigma_idx`), and `J_i`, `idx_i` for each random term `i`, the levels
#'   in the order of `term$var_levels`, or the data its module's
#'   `stan_data()` returns. Refuses by name a missing response, a
#'   missing fixed-effect value and a grouping value outside the recorded
#'   levels.
#' @noRd
#' @keywords internal
.fb_stan_data <- function(ir, data, fixed_formula) {
  design <- fb_fixed_design(fixed_formula, data)
  y <- as.numeric(stats::model.response(design$frame))
  X <- design$X
  attr(X, "assign") <- NULL
  attr(X, "contrasts") <- NULL
  rownames(X) <- NULL

  # Missing values are refused, never dropped ----------------------------
  n_missing <- sum(is.na(y))
  if (n_missing > 0L) {
    .fb_stan_not_lowered(
      paste0(
        "a missing response (",
        n_missing,
        if (n_missing == 1L) " row" else " rows",
        ")"
      ),
      instead = if (.fb_model_native_only(ir)) {
        paste0(
          "na_action = \"omit\" fits the observed rows. No other engine ",
          "fits this model, so none carries its missing response."
        )
      } else {
        paste0(
          "na_action = \"omit\" fits the observed rows, and backend = ",
          "\"inla\" carries a missing response as latent."
        )
      }
    )
  }
  incomplete <- colnames(X)[colSums(is.na(X)) > 0L]
  if (length(incomplete) > 0L) {
    .fb_stan_not_lowered(paste0(
      "a missing value in the fixed-effect ",
      if (length(incomplete) == 1L) "column " else "columns ",
      paste(incomplete, collapse = ", ")
    ))
  }

  out <- list(N = length(y), y = y, K = ncol(X), X = X)
  # Block priors: the columns outside every block, and each block's columns
  # (and, under group_ridge(), each column's term within the set).
  block_design <- .fb_stan_block_design(ir, data)
  if (!is.null(block_design)) {
    out$K_fix <- length(block_design$fix)
    out$idx_fix <- block_design$fix
    for (j in seq_along(block_design$blocks)) {
      block <- block_design$blocks[[j]]
      out[[paste0("K_b_", j)]] <- length(block$idx)
      out[[paste0("idx_b_", j)]] <- block$idx
      if (identical(block$family, "group_ridge")) {
        out[[paste0("G_b_", j)]] <- length(unique(block$group))
        out[[paste0("grp_b_", j)]] <- block$group
      }
    }
  }
  family <- .fb_stan_modules()[[.fb_stan_lowering_plan(ir)$family]]
  if (!is.null(family$stan_data)) {
    out <- c(out, family$stan_data(ir, data))
  }
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(ir)]
  for (i in seq_along(ir$random_terms)) {
    if (!is.null(modules[[i]]$stan_data)) {
      out <- c(out, modules[[i]]$stan_data(ir, i, data))
      next
    }
    term <- ir$random_terms[[i]]
    idx <- match(as.character(data[[term$var]]), term$var_levels)
    if (anyNA(idx)) {
      .fb_stan_not_lowered(paste0(
        "a value of ",
        term$var,
        " that is missing or outside its recorded levels"
      ))
    }
    out[[paste0("J_", i)]] <- length(term$var_levels)
    out[[paste0("idx_", i)]] <- idx
  }
  out
}


# --- prior readback ---------------------------------------------------- #

#' Stan program lines with comments and string literals taken out
#'
#' A `//` comment runs to the end of its line, a `/* */` comment may span
#' lines, and a string literal stays on one line. Each is replaced by a
#' space, so what is left is the code Stan reads, one entry per input line.
#'
#' @param lines The program lines.
#' @return A character vector the length of `lines`, trimmed.
#' @noRd
#' @keywords internal
.fb_stan_code_only <- function(lines) {
  token <- "\"(?:[^\"\\\\]|\\\\.)*\"|//.*$|/\\*.*?\\*/"
  out <- character(length(lines))
  in_comment <- FALSE
  for (i in seq_along(lines)) {
    line <- lines[[i]]
    if (in_comment) {
      if (!grepl("*/", line, fixed = TRUE)) {
        next
      }
      line <- sub("^.*?\\*/", "", line, perl = TRUE)
    }
    line <- gsub(token, " ", line, perl = TRUE)
    # What is left of a `/*` after the whole comments are gone opens a
    # comment that carries on to a later line.
    in_comment <- grepl("/*", line, fixed = TRUE)
    out[[i]] <- trimws(sub("/\\*.*$", "", line))
  }
  out
}


#' The lines of one top-level block of a program
#'
#' The block ends at the closing brace that matches its opening brace, so a
#' braced statement inside it (a `for` loop, an `if` and its `else`, a
#' nested block) does not end it early. Braces in comments and in string
#' literals are not counted. The closing brace is on a line of its own.
#'
#' @param lines The program lines, trimmed.
#' @param name The block name, `"parameters"` or `"model"`.
#' @return The lines between the line that opens the block and the line that
#'   holds its closing brace, empty when the program has no such block.
#' @noRd
#' @keywords internal
.fb_stan_block <- function(lines, name) {
  code <- .fb_stan_code_only(lines)
  start <- match(paste(name, "{"), code)
  if (is.na(start)) {
    return(character(0))
  }
  # Every brace from the block's opening one on, with the line it stands
  # on. Depth is 1 inside the block and falls to 0 at its closing brace.
  braces <- regmatches(code, gregexpr("[{}]", code))
  at <- rep(seq_along(braces), lengths(braces))
  step <- 2L * (unlist(braces) == "{") - 1L
  depth <- cumsum(step[at >= start])
  end <- at[at >= start][match(0L, depth)]
  if (is.na(end)) {
    stop(
      "The Stan program's ",
      name,
      " block has no closing brace.",
      call. = FALSE
    )
  }
  lines[seq_len(end - start - 1L) + start]
}


#' Read the priors back from a program's text
#'
#' @param program The program lines, from [.fb_emit_stan()].
#' @return A data frame with one row per prior statement on a declared
#'   parameter: `parameter`, `distribution`, `arguments` (as written) and
#'   `statement`.
#' @noRd
#' @keywords internal
.fb_stan_prior_readback <- function(program) {
  lines <- trimws(as.character(program))
  declared <- sub(
    "^.*[[:space:]]([A-Za-z][A-Za-z0-9_]*);$",
    "\\1",
    .fb_stan_block(lines, "parameters")
  )
  model <- .fb_stan_block(lines, "model")
  # A statement with no arguments, std_normal_lpdf(z), has no bar.
  pattern <- paste0(
    "^target \\+= ([A-Za-z][A-Za-z0-9_]*)_lpdf\\(",
    "([A-Za-z][A-Za-z0-9_]*)( \\| (.*))?\\);$"
  )
  statements <- model[grepl(pattern, model)]
  parameter <- sub(pattern, "\\2", statements)
  # A module's latent effects, z_<i> and miss_<i>, carry a density with no
  # arguments (std_normal or fb_id) as part of its lowering, not a prior. A
  # block's zb_<j> is a prior slot and is read.
  latent <- grepl("^(z|miss)_[0-9]+$", parameter) &
    !grepl(" | ", statements, fixed = TRUE)
  keep <- parameter %in% declared & !latent
  statements <- statements[keep]
  data.frame(
    parameter = parameter[keep],
    distribution = sub(pattern, "\\1", statements),
    arguments = sub(pattern, "\\4", statements),
    statement = statements,
    stringsAsFactors = FALSE
  )
}


#' The prior slots of an IR, with the prior each one should carry
#'
#' Two forms of prior lower. The scalar pair: `prior_fixed_sd` is
#' normal(0, prior_fixed_sd) on every fixed effect and `prior_vc_sd` is
#' lognormal(0, prior_vc_sd) on the residual and on each random-term
#' standard deviation. An `fb_prior()` (the half-normal default among
#' them): a half-normal on the residual and on each random-term standard
#' deviation, one specification per slot, and no prior on the fixed
#' effects, which are flat as under REML, unless the call supplies
#' `prior_fixed_sd`, which is then normal(0, prior_fixed_sd) on every fixed
#' effect. Any other prior is refused by name, so no slot falls to an
#' engine default.
#'
#' A module that states its own slots may leave a standard deviation's
#' distribution `NA`: the model's variance prior fills it as it fills a
#' plain term's, lognormal(0, prior_vc_sd) under the scalar pair and the
#' half-normal keyed by the row's `target_key` under an `fb_prior()`.
#'
#' @param ir An `fb_terms` object.
#' @return A data frame with one row per slot: `parameter` (the program's
#'   name), `section`, `target_key`, `structure`, `input_id`,
#'   `distribution` (`"normal"`, `"lognormal"`, `"fb_half_normal"`,
#'   `"fb_lkj_corr_cholesky"`, `"fb_uniform"` or `"flat"`), `location`
#'   (`NA` where the distribution has none) and `scale` (`NA` for
#'   `"flat"`). An LKJ row holds its shape in `scale`, and a uniform row
#'   its interval's lower end in `location` and upper end in `scale`.
#' @noRd
#' @keywords internal
.fb_stan_ir_prior_slots <- function(ir) {
  # A term whose module states its own slots (an fa term) brings them;
  # every other term has one standard deviation.
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(ir)]
  own <- vapply(modules, function(m) !is.null(m$prior_slots), logical(1))
  own_slots <- do.call(
    rbind,
    c(
      list(.fb_stan_empty_slots()),
      lapply(which(own), function(i) {
        .fb_stan_slot_columns(modules[[i]]$prior_slots(ir, i))
      })
    )
  )
  # Own standard deviations the model's variance prior fills.
  fill <- is.na(own_slots$distribution)
  sd_terms <- which(!own)
  n <- length(sd_terms)
  # The slot's target key is the term's group, or the key its module names.
  groups <- vapply(
    sd_terms,
    function(i) {
      key <- modules[[i]]$slot_key
      if (is.null(key)) ir$random_terms[[i]]$var else key(ir$random_terms[[i]])
    },
    character(1)
  )
  types <- vapply(ir$random_terms[sd_terms], `[[`, character(1), "type")
  slots <- data.frame(
    parameter = c("b", "sigma", sprintf("sd_%d", sd_terms)),
    section = c("fixed", "residual", rep("random", n)),
    target_key = c("b", "sigma", groups),
    structure = c(
      "fixed",
      if (is.null(.fb_stan_residual_by(ir))) "units" else "at_units",
      types
    ),
    df = NA_real_,
    stringsAsFactors = FALSE
  )
  # Under the nugget-free residual the field is the whole residual, and
  # there is no residual SD.
  if (.fb_stan_nugget_free(ir)) {
    slots <- slots[slots$parameter != "sigma", , drop = FALSE]
  }
  n_sd <- nrow(slots) - 1L
  prior <- ir$priors

  # The scalar pair ----------------------------------------------------------
  if (
    !inherits(prior, "fb_prior") &&
      isTRUE(prior$legacy) &&
      is.numeric(prior$fixed_sd) &&
      is.numeric(prior$vc_sd)
  ) {
    slots$input_id <- c(
      "scalar:prior_fixed_sd",
      rep("scalar:prior_vc_sd", n_sd)
    )
    slots$distribution <- c("normal", rep("lognormal", n_sd))
    slots$location <- 0
    slots$scale <- c(prior$fixed_sd, rep(prior$vc_sd, n_sd))
    own_slots$input_id[fill] <- "scalar:prior_vc_sd"
    own_slots$distribution[fill] <- "lognormal"
    own_slots$location[fill] <- 0
    own_slots$scale[fill] <- prior$vc_sd
    return(rbind(slots, own_slots))
  }
  if (!inherits(prior, "fb_prior")) {
    .fb_stan_not_lowered("a prior other than fb_prior() or the scalar pair")
  }

  # Block priors on b(c(...)): their own slots, and under r2d2m2() the
  # standard deviations the R2 budget sets, which take no prior of their own.
  blocks <- .fb_block_prior_specs(prior)
  prior$specs <- Filter(
    function(s) !(s$spec$family %||% "") %in% .fb_block_prior_families(),
    prior$specs
  )
  block_slots <- .fb_stan_block_slots(ir, blocks)
  r2d2 <- Filter(function(s) identical(s$spec$family, "r2d2m2"), blocks)
  share_keys <- character(0)
  if (length(r2d2) > 0L) {
    .fb_stan_budget_check(ir, modules)
    share_keys <- c(
      slots$target_key[slots$section == "random"],
      own_slots$target_key[fill]
    )
    # Priors are matched by the name of the grouping column, so one named as
    # the residual standard deviation is would take that one's prior away.
    clash <- intersect(
      share_keys,
      slots$target_key[-1L][slots$section[-1L] != "random"]
    )
    if (length(clash) > 0L) {
      .fb_stan_not_lowered(
        paste0("a grouping column named `", clash[[1L]], "` under r2d2m2()"),
        instead = "Rename that column in the data."
      )
    }
  }
  if (length(blocks) > 0L) {
    # The coefficients outside every block keep the fixed-effect prior.
    slots$parameter[[1L]] <- "b_fix"
  }

  # An fb_prior(): one half-normal per variance slot -------------------------
  sd_keys <- setdiff(
    c(slots$target_key[-1L], own_slots$target_key[fill]),
    share_keys
  )
  keys <- vapply(prior$specs, .fb_manifest_spec_key, character(1))
  # The package default names an fa term's inner factor, the key its
  # specific variances take on INLA. Here the fa module states that term's
  # priors itself, so the default entry is dropped unless a plain term has
  # the same key. A prior the user states there is refused below.
  if (!is.null(attr(prior, "fb_prior_default_scale"))) {
    fa_inner <- vapply(
      ir$random_terms[which(own)],
      function(t) t$inner %||% NA_character_,
      character(1)
    )
    keep <- !keys %in% setdiff(fa_inner, sd_keys)
    prior$specs <- prior$specs[keep]
    keys <- keys[keep]
  }
  # The default states one half-normal per group, and states it twice for a
  # group that carries both a vm() or ped() term and a plain term. The two
  # are the same prior on that group's slots, so it is kept once.
  if (!is.null(attr(prior, "fb_prior_default_scale"))) {
    same <- duplicated(lapply(prior$specs, function(s) {
      list(.fb_manifest_spec_key(s), s$spec)
    }))
    prior$specs <- prior$specs[!same]
    keys <- keys[!same]
  }
  for (spec in prior$specs) {
    type <- spec$target$type %||% ""
    key <- .fb_manifest_spec_key(spec)
    if (type == "sd" && key %in% share_keys) {
      .fb_stan_not_lowered(
        paste0(
          "the prior on ",
          .fb_manifest_spec_input_id(spec),
          ", a standard deviation the r2d2m2() budget sets"
        ),
        instead = paste0(
          "Drop that row: under r2d2m2() each random-term standard ",
          "deviation is its share of the R2 budget."
        )
      )
    }
    if (!type %in% c("sigma", "sd") || !key %in% sd_keys) {
      .fb_stan_not_lowered(paste0(
        "the prior on ",
        .fb_manifest_spec_input_id(spec),
        ", which matches no residual or random-term standard deviation"
      ))
    }
    if (!identical(spec$spec$family, "half_normal")) {
      .fb_stan_not_lowered(paste0(
        "the ",
        spec$spec$family,
        " prior on ",
        .fb_manifest_spec_input_id(spec)
      ))
    }
  }
  if (anyDuplicated(keys) > 0L) {
    .fb_stan_not_lowered(paste0(
      "two priors on ",
      keys[duplicated(keys)][[1L]]
    ))
  }
  unstated <- setdiff(sd_keys, keys)
  if (length(unstated) > 0L) {
    .fb_stan_not_lowered(
      paste0(
        "a standard deviation with no stated prior (",
        paste(unstated, collapse = ", "),
        ")"
      ),
      instead = "State a half_normal() prior on it in fb_prior()."
    )
  }
  # A standard deviation takes its stated half-normal, or, when the r2d2m2()
  # budget sets it, the share row: no prior line, the budget's input.
  share_id <- if (length(r2d2) > 0L) {
    .fb_manifest_spec_input_id(r2d2[[1L]])
  } else {
    NA_character_
  }
  sd_fill <- function(target_keys) {
    share <- target_keys %in% share_keys
    spec_of <- prior$specs[match(target_keys, keys)]
    list(
      input_id = ifelse(
        share,
        share_id,
        vapply(
          spec_of,
          function(s) {
            if (is.null(s)) NA_character_ else .fb_manifest_spec_input_id(s)
          },
          character(1)
        )
      ),
      distribution = ifelse(share, "fb_r2d2m2_share", "fb_half_normal"),
      scale = ifelse(
        share,
        NA_real_,
        vapply(
          spec_of,
          function(s) {
            if (is.null(s)) NA_real_ else as.numeric(s$spec$args$scale)
          },
          numeric(1)
        )
      )
    )
  }
  sd_rows <- sd_fill(slots$target_key[-1L])
  slots$input_id <- c(NA_character_, sd_rows$input_id)
  slots$distribution <- c("flat", sd_rows$distribution)
  slots$location <- NA_real_
  slots$scale <- c(NA_real_, sd_rows$scale)
  # A `prior_fixed_sd` the call supplies is normal(0, prior_fixed_sd) on
  # every fixed effect, as on the other engines. Left unsupplied, the fixed
  # effects stay flat.
  if (.fb_prior_scalar_supplied(ir, "fixed_sd")) {
    slots$input_id[[1L]] <- "scalar:prior_fixed_sd"
    slots$distribution[[1L]] <- "normal"
    slots$location[[1L]] <- 0
    slots$scale[[1L]] <- .fb_prior_scalar_value(ir, "fixed_sd")
  }
  own_rows <- sd_fill(own_slots$target_key[fill])
  own_slots$input_id[fill] <- own_rows$input_id
  own_slots$distribution[fill] <- own_rows$distribution
  own_slots$scale[fill] <- own_rows$scale
  rbind(slots, own_slots, block_slots)
}


# The columns of the slot table, with no rows. `df` is the leading
# degrees-of-freedom argument of a Student-t; it is NA for every other
# distribution.
.fb_stan_empty_slots <- function() {
  data.frame(
    parameter = character(0),
    section = character(0),
    target_key = character(0),
    structure = character(0),
    input_id = character(0),
    distribution = character(0),
    df = numeric(0),
    location = numeric(0),
    scale = numeric(0),
    stringsAsFactors = FALSE
  )
}

# A module's slot rows in the table's columns: a module that states its own
# slots writes no `df`, since none of its distributions has one.
.fb_stan_slot_columns <- function(rows) {
  if (is.null(rows$df)) {
    rows$df <- rep(NA_real_, nrow(rows))
  }
  rows[names(.fb_stan_empty_slots())]
}


#' The slot rows of the block priors
#'
#' Each block prior on `b(c(...))` is non-centred: `zb_<j>` holds the
#' standardised coefficients, and the coefficient is
#' `zb_<j> * (the block's scale) * sigma / sd(x)`, so every prior below is
#' stated on the standardised coefficient and has numeric arguments. The
#' blocks are numbered in the order they are written.
#'
#' * `ridge_reml()`: `sb_<j>`, one scale, half-t(df, 0, scale).
#' * `group_ridge()`: `sb_<j>`, one scale per term in the set (a factor's
#'   contrast columns share theirs), each half-t(df, 0, scale).
#' * `horseshoe()`, in brms 2.23's form (Piironen and Vehtari 2017,
#'   Appendix C): local scales `hs_local_<j>` half-t(1, 0, 1); the global
#'   scale `hs_global_<j>` half-t(1, 0, 1), multiplied by
#'   `tau0 = p0 / (K - p0) / sqrt(N)` in the program, which equals a
#'   half-t(1, 0, tau0) on the global scale itself; the slab `hs_slab_<j>`
#'   inv-gamma(slab_df / 2, slab_df / 2), with `c^2 = slab_scale^2 *
#'   hs_slab_<j>`.
#' * `r2d2m2()` (Aguilar and Bürkner 2023): `r2d2_R2_<j>`
#'   beta(mean_R2 * prec_R2, (1 - mean_R2) * prec_R2). Under the Dirichlet
#'   decomposition, `r2d2_g_<j>` gamma(cons_D2, 1), normalised in the
#'   program into the shares. Under the logistic-normal one, `r2d2_zphi_<j>`
#'   normal(0, sqrt(2 * trigamma(cons_D2))), the log-ratio form of Aguilar
#'   and Bürkner (2025, eq. 13).
#'
#' For beta, gamma and inv-gamma, `location` and `scale` hold the first and
#' second arguments in Stan's order.
#'
#' @param ir An `fb_terms` object.
#' @param blocks The block-prior rows of its `fb_prior()`.
#' @return Slot rows in the columns of `.fb_stan_ir_prior_slots()`,
#'   section `"block"`, possibly none.
#' @noRd
#' @keywords internal
.fb_stan_block_slots <- function(ir, blocks) {
  labels <- vapply(ir$fixed_terms, `[[`, character(1), "label")
  seen <- character(0)
  n_r2d2 <- 0L
  rows <- list(.fb_stan_empty_slots())
  for (j in seq_along(blocks)) {
    s <- blocks[[j]]
    names <- s$target$name
    written <- paste0(
      .format_prior_target(s$target),
      " ~ ",
      s$spec$family,
      "()"
    )
    unknown <- setdiff(names, labels)
    if (length(unknown) > 0L) {
      stop(.fb_refusal_condition(
        reason_code = "prior_target_unsupported",
        message = paste0(
          "`",
          written,
          "` names ",
          paste0("\"", unknown, "\"", collapse = ", "),
          ", which ",
          if (length(unknown) == 1L) "is not a" else "are not",
          " fixed-formula term",
          if (length(unknown) == 1L) "" else "s",
          ". A block names the fixed terms as the formula writes them: ",
          if (length(labels) > 0L) {
            paste0("\"", labels, "\"", collapse = ", ")
          } else {
            "this model has none"
          },
          "."
        )
      ))
    }
    again <- intersect(names, seen)
    if (length(again) > 0L) {
      stop(.fb_refusal_condition(
        reason_code = "prior_target_unsupported",
        message = paste0(
          "`",
          written,
          "` puts ",
          paste0("\"", again, "\"", collapse = ", "),
          " in a second block prior. A coefficient takes one prior, so ",
          "each term sits in one block."
        )
      ))
    }
    seen <- c(seen, names)
    a <- s$spec$args
    family <- s$spec$family
    if (identical(family, "r2d2m2")) {
      n_r2d2 <- n_r2d2 + 1L
      if (n_r2d2 > 1L) {
        stop(.fb_refusal_condition(
          reason_code = "prior_target_unsupported",
          message = paste0(
            "`",
            written,
            "` is a second r2d2m2() block. r2d2m2() divides one R2 among ",
            "the whole model's terms, so a model takes one: put the terms ",
            "in one set."
          )
        ))
      }
    }
    row <- function(
      parameter,
      distribution,
      df = NA_real_,
      location = NA_real_,
      scale = NA_real_
    ) {
      data.frame(
        parameter = sprintf("%s_%d", parameter, j),
        section = "block",
        target_key = .fb_manifest_spec_key(s),
        structure = family,
        input_id = .fb_manifest_spec_input_id(s),
        distribution = distribution,
        df = as.numeric(df),
        location = as.numeric(location),
        scale = as.numeric(scale),
        stringsAsFactors = FALSE
      )
    }
    rows[[length(rows) + 1L]] <- row("zb", "std_normal")
    rows[[length(rows) + 1L]] <- switch(
      family,
      ridge_reml = ,
      group_ridge = row("sb", "fb_half_student_t", a$df, scale = a$scale),
      horseshoe = rbind(
        row("hs_local", "fb_half_student_t", 1, scale = 1),
        row("hs_global", "fb_half_student_t", 1, scale = 1),
        row(
          "hs_slab",
          "inv_gamma",
          location = a$slab_df / 2,
          scale = a$slab_df / 2
        )
      ),
      r2d2m2 = rbind(
        row(
          "r2d2_R2",
          "beta",
          location = a$mean_R2 * a$prec_R2,
          scale = (1 - a$mean_R2) * a$prec_R2
        ),
        if (identical(a$decomposition, "dirichlet")) {
          row("r2d2_g", "gamma", location = a$cons_D2, scale = 1)
        } else {
          row(
            "r2d2_zphi",
            "normal",
            location = 0,
            scale = sqrt(2 * trigamma(a$cons_D2))
          )
        }
      )
    )
  }
  do.call(rbind, rows)
}


#' Refuse an r2d2m2() budget over a part it cannot divide
#'
#' The budget gives one share to each variance parameter of a term that adds
#' to the linear predictor. An fa() term's loadings are not variances; a
#' banded chol() term's standard deviation is not its marginal one; the
#' nugget-free residual has no sigma to scale the budget by; and no source
#' defines R2 under a residual sectioned by dsum(~ units | g). The residual
#' is checked before the modules' shares: a nugget-free residual moves its
#' separable field to the random side, and that field can never take a
#' share, so it is refused for the missing sigma. A module that states no
#' share (`budget_share`) is refused too. A composed
#' term is divided as the module of its outer structure divides it, so a
#' banded chol(f, k) outer side is refused as the banded term is. A str()
#' term over a us() outer is refused: a row sums its correlated columns, so
#' its variance depends on their correlation, which the budget leaves out.
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param modules The module of each random term, in term order.
#' @return `invisible(NULL)`, or a `native_stan_not_lowered` refusal.
#' @noRd
#' @keywords internal
.fb_stan_budget_check <- function(ir, modules) {
  instead <- paste0(
    "Drop r2d2m2(), or use a block prior without a budget: ridge_reml(), ",
    "group_ridge() or horseshoe()."
  )
  composed <- vapply(
    modules,
    function(m) identical(m$id, "kronecker"),
    logical(1)
  )
  modules[composed] <- lapply(
    ir$random_terms[composed],
    .fb_stan_kron_delegate
  )
  # The term as written: a composed term by its spelling, another by its
  # group or, without one, by its native spelling.
  written <- function(i) {
    term <- ir$random_terms[[i]]
    if (composed[[i]]) {
      return(.fb_stan_kron_spelling(term))
    }
    term$var %||% .fb_native_only_spelling(term)
  }
  # A str() row sums its columns, so a us() outer adds the columns'
  # covariances to the row's variance; a diag() outer adds none.
  for (i in which(composed)) {
    sides <- .fb_stan_kron_sides(ir$random_terms[[i]])
    if (!is.null(sides$columns) && identical(sides$outer$type, "us")) {
      .fb_stan_not_lowered(
        paste0(
          "an r2d2m2() budget over the term on ",
          written(i),
          ", a str() term whose us() columns are correlated within a row, ",
          "so its variance depends on their correlation"
        ),
        instead = paste0(
          "Write its outer structure as diag(",
          length(sides$columns),
          "), drop r2d2m2(), or use a block prior without a budget: ",
          "ridge_reml(), group_ridge() or horseshoe()."
        )
      )
    }
  }
  ids <- vapply(modules, function(m) m$id %||% "", character(1))
  why <- c(
    fa_k1 = "whose loadings are not variances",
    fa_k2 = "whose loadings are not variances",
    chol_banded = "whose standard deviation is not the marginal one"
  )
  bad <- which(ids %in% names(why))
  if (length(bad) > 0L) {
    i <- bad[[1L]]
    .fb_stan_not_lowered(
      paste0(
        "an r2d2m2() budget over the term on ",
        written(i),
        ", ",
        why[[ids[[i]]]]
      ),
      instead = instead
    )
  }
  # The residual first: the separable field of a nugget-free residual has
  # no share to state, so its refusal names the missing sigma.
  if (.fb_stan_nugget_free(ir)) {
    .fb_stan_not_lowered(
      "an r2d2m2() budget with a nugget-free residual, which has no sigma",
      instead = instead
    )
  }
  by <- .fb_stan_residual_by(ir)
  if (!is.null(by)) {
    .fb_stan_not_lowered(
      paste0(
        "an r2d2m2() budget under the residual dsum(~ units | ",
        by$var,
        "), where R2 has no single residual variance to stand against"
      ),
      instead = instead
    )
  }
  # A module joins the budget by stating its share (`budget_share`); one
  # that states none is refused by name.
  unstated <- which(
    !vapply(
      modules,
      function(m) is.function(m$budget_share),
      logical(1)
    )
  )
  if (length(unstated) > 0L) {
    i <- unstated[[1L]]
    .fb_stan_not_lowered(
      paste0(
        "an r2d2m2() budget over the term on ",
        written(i),
        " (module ",
        ids[[i]],
        "), whose share of the budget is not stated yet"
      ),
      instead = instead
    )
  }
  invisible(NULL)
}


#' Whether the r2d2m2() budget sets a parameter
#'
#' @param ir An `fb_terms` object.
#' @param parameter The program's name of a standard deviation.
#' @return `TRUE` when its slot is a share of the budget.
#' @noRd
#' @keywords internal
.fb_stan_budget_sets <- function(ir, parameter) {
  slots <- .fb_stan_ir_prior_slots(ir)
  identical(
    slots$distribution[slots$parameter == parameter],
    "fb_r2d2m2_share"
  )
}


#' The declaration of a random term's standard deviation
#'
#' The seam every covariance module declares its standard deviation
#' through. Under an r2d2m2() budget the standard deviation is not a
#' parameter: the fixed part declares it in transformed parameters and
#' computes it from its share (`.fb_stan_fixed_fragments()`).
#'
#' @param ir An `fb_terms` object.
#' @param parameter The program's name of the standard deviation.
#' @param line Its declaration in the parameters block.
#' @return `line`, or no line when the budget sets the parameter.
#' @noRd
#' @keywords internal
.fb_stan_sd_declaration <- function(ir, parameter, line) {
  if (.fb_stan_budget_sets(ir, parameter)) character(0) else line
}


#' The reference prior density of a random term's standard deviation
#'
#' A share of the r2d2m2() budget has no density of its own (the budget's
#' slots carry it), so it adds 0 here; `.fb_stan_reference_prior()` still
#' refuses a share slot, so no other caller scores one silently.
#'
#' @param ir An `fb_terms` object.
#' @param parameter The program's name of the standard deviation.
#' @param value Its value.
#' @return A log density.
#' @noRd
#' @keywords internal
.fb_stan_reference_sd_prior <- function(ir, parameter, value) {
  if (.fb_stan_budget_sets(ir, parameter)) {
    return(0)
  }
  .fb_stan_reference_prior(ir, parameter, value)
}


#' The random-term shares of the r2d2m2() budget
#'
#' One entry per random term, in IR order, from its module's
#' `budget_share(ir, i)`: `parameter`, the program's name of the standard
#' deviation; `size`, `NULL` for one standard deviation or the data name of
#' the length of a vector of them; `count`, that length as a number;
#' `declaration`, its transformed-parameters line; `scale`, the name of its
#' scaling constant C in the program; `scale_data`, the transformed-data
#' lines that state C; `reference`, the name of the standard deviation in
#' the module's reference parameters; and `reference_scale(frame)`, C
#' written from the model and the data for the reference.
#' `.fb_stan_budget_check()` has refused every module with no
#' `budget_share`.
#'
#' @param ir An `fb_terms` object.
#' @return A list, empty without an r2d2m2() block.
#' @noRd
#' @keywords internal
.fb_stan_budget_shares <- function(ir) {
  families <- vapply(
    .fb_block_prior_specs(ir$priors),
    function(s) s$spec$family %||% "",
    character(1)
  )
  if (!"r2d2m2" %in% families) {
    return(list())
  }
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(ir)]
  lapply(seq_along(modules), function(i) {
    c(list(i = i), modules[[i]]$budget_share(ir, i))
  })
}


#' The prior statement of one parameter, as a program line
#'
#' @param ir An `fb_terms` object.
#' @param parameter The program's name of the parameter.
#' @return A character vector: one line, or none for a flat prior.
#' @noRd
#' @keywords internal
.fb_stan_prior_line <- function(ir, parameter) {
  slots <- .fb_stan_ir_prior_slots(ir)
  s <- slots[slots$parameter == parameter, ]
  args <- c(s$df, s$location, s$scale)
  args <- args[!is.na(args)]
  # A flat slot has no statement, nor does a standard deviation the
  # r2d2m2() budget sets: the program computes it from its share.
  if (any(s$distribution %in% c("flat", "fb_r2d2m2_share"))) {
    return(character(0))
  }
  # A uniform's interval is written as the parameter's bounds are, so the
  # prior's support and the declared bounds are the same numbers.
  fmt <- if (identical(s$distribution, "fb_uniform")) {
    .fb_stan_bound_text
  } else {
    .fmt_num
  }
  if (length(args) == 0L) {
    return(sprintf("  target += %s_lpdf(%s);", s$distribution, parameter))
  }
  sprintf(
    "  target += %s_lpdf(%s | %s);",
    s$distribution,
    parameter,
    paste(vapply(args, fmt, character(1)), collapse = ", ")
  )
}


#' The log density of one prior slot, in base R
#'
#' @param ir An `fb_terms` object.
#' @param parameter The program's name of the parameter.
#' @param value The parameter's value: a vector for the fixed effects and
#'   for a vector of standard deviations, the matrix for a correlation
#'   Cholesky factor.
#' @return The summed log density.
#' @noRd
#' @keywords internal
.fb_stan_reference_prior <- function(ir, parameter, value) {
  slots <- .fb_stan_ir_prior_slots(ir)
  s <- slots[slots$parameter == parameter, ]
  sum(switch(
    s$distribution,
    flat = 0,
    std_normal = stats::dnorm(value, log = TRUE),
    normal = stats::dnorm(value, s$location, s$scale, log = TRUE),
    fb_half_student_t = log(2) +
      stats::dt(value / s$scale, s$df, log = TRUE) -
      log(s$scale),
    beta = stats::dbeta(value, s$location, s$scale, log = TRUE),
    gamma = stats::dgamma(value, s$location, rate = s$scale, log = TRUE),
    inv_gamma = s$location *
      log(s$scale) -
      lgamma(s$location) -
      (s$location + 1) * log(value) -
      s$scale / value,
    lognormal = stats::dlnorm(value, s$location, s$scale, log = TRUE),
    fb_half_normal = log(2) + stats::dnorm(value, 0, s$scale, log = TRUE),
    fb_uniform = ifelse(
      value >= s$location & value <= s$scale,
      -log(s$scale - s$location),
      -Inf
    ),
    fb_lkj_corr_cholesky = .fb_stan_reference_lkj(value, s$scale),
    stop(
      "No reference density for the slot `",
      parameter,
      "` (",
      s$distribution,
      ").",
      call. = FALSE
    )
  ))
}


#' The manifest of a native Stan fit
#'
#' @param ir An `fb_terms` object.
#' @param program The program lines the fit ran.
#' @return An `fb_manifest` for engine `"stan"`. Each IR prior slot is
#'   one slot row, compared with the program's statement on that
#'   parameter. A statement on a parameter the IR has no slot for is a row
#'   of source `"unexpected"`.
#' @noRd
#' @keywords internal
.fb_manifest_stan <- function(ir, program) {
  wanted <- .fb_stan_ir_prior_slots(ir)
  readback <- .fb_stan_prior_readback(program)
  scalars <- if (!inherits(ir$priors, "fb_prior")) {
    list(
      prior_fixed_sd = sprintf("normal(0, %.12g)", ir$priors$fixed_sd),
      prior_vc_sd = sprintf("lognormal(0, %.12g)", ir$priors$vc_sd)
    )
  } else if (.fb_prior_scalar_supplied(ir, "fixed_sd")) {
    list(
      prior_fixed_sd = sprintf(
        "normal(0, %.12g)",
        .fb_prior_scalar_value(ir, "fixed_sd")
      )
    )
  } else {
    list()
  }
  inputs <- .fb_manifest_inputs(ir, scalars = scalars)
  read_text <- paste0(readback$distribution, "(", readback$arguments, ")")

  rows <- lapply(seq_len(nrow(wanted)), function(k) {
    w <- wanted[k, ]
    hit <- which(readback$parameter == w$parameter)
    found <- length(hit) == 1L
    args <- c(w$df, w$location, w$scale)
    args <- args[!is.na(args)]
    # A flat slot agrees when the program states no prior on it, as does a
    # standard deviation the r2d2m2() budget sets.
    agrees <- if (w$distribution %in% c("flat", "fb_r2d2m2_share")) {
      length(hit) == 0L
    } else {
      found &&
        identical(readback$distribution[[hit]], w$distribution) &&
        isTRUE(all.equal(
          suppressWarnings(as.numeric(
            strsplit(readback$arguments[[hit]], ",", fixed = TRUE)[[1L]]
          )),
          args,
          tolerance = 1e-12
        ))
    }
    data.frame(
      slot_id = paste0("stan:", w$parameter),
      engine = "stan",
      section = w$section,
      engine_slot = w$parameter,
      target_key = w$target_key,
      input_id = w$input_id,
      structure = w$structure,
      emitted = if (length(args) == 0L) {
        w$distribution
      } else {
        sprintf(
          "%s(%s)",
          w$distribution,
          paste(sprintf("%.12g", args), collapse = ", ")
        )
      },
      readback = if (found) read_text[[hit]] else NA_character_,
      readback_agrees = agrees,
      source = "package",
      stringsAsFactors = FALSE
    )
  })
  extra <- which(!readback$parameter %in% wanted$parameter)
  for (j in extra) {
    rows[[length(rows) + 1L]] <- data.frame(
      slot_id = paste0("stan:", readback$parameter[[j]]),
      engine = "stan",
      section = NA_character_,
      engine_slot = readback$parameter[[j]],
      target_key = NA_character_,
      input_id = NA_character_,
      structure = NA_character_,
      emitted = NA_character_,
      readback = read_text[[j]],
      readback_agrees = NA,
      source = "unexpected",
      stringsAsFactors = FALSE
    )
  }
  slots <- .fb_manifest_bind_out(rows)
  package_rows <- slots$source == "package"
  .fb_manifest_assemble(
    engine = "stan",
    route = "per_row",
    inputs = inputs,
    slots = slots,
    reasons = character(0),
    evidence = .fb_manifest_evidence_unavailable("evidence_not_computed"),
    readback_complete = all(slots$readback_agrees[package_rows]) &&
      length(extra) == 0L
  )
}


# --- names ------------------------------------------------------------- #

#' The canonical name of each native draw
#'
#' The random effects are named `r_<group>[<level>]`, one per level of the
#' grouping factor in its recorded order. The standardised effects `z_<i>`
#' have no canonical name, nor do an fa term's sampled loadings and specific
#' SDs, which are read through [.fb_stan_fa_derived_draws()]. A term whose
#' module carries `draw_names()` takes the names it states.
#'
#' @param ir An `fb_terms` object, its correlated terms filled
#'   (`.fb_stan_cov_fill()`).
#' @param fixed_names The fixed-effect column names, in program order.
#' @return A named character vector: canonical names keyed by the
#'   program's names.
#' @noRd
#' @keywords internal
.fb_stan_canonical_map <- function(ir, fixed_names) {
  map <- c(
    stats::setNames(fixed_names, sprintf("b[%d]", seq_along(fixed_names))),
    .fb_stan_residual_names(ir)
  )
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(ir)]
  for (i in seq_along(ir$random_terms)) {
    term <- ir$random_terms[[i]]
    if (identical(term$type, "fa_gxe")) {
      next
    }
    if (!is.null(modules[[i]]$draw_names)) {
      named <- modules[[i]]$draw_names(ir, i)
      map <- c(map, named$parameters, named$effects)
      next
    }
    levels <- term$var_levels
    map <- c(
      map,
      stats::setNames(paste0("sd_", term$var), paste0("sd_", i)),
      stats::setNames(
        sprintf("r_%s[%s]", term$var, levels),
        sprintf("u_%d[%d]", i, seq_along(levels))
      )
    )
  }
  map
}


#' The canonical-name mapper of the native Stan engine
#'
#' @param fit A `flexybayes_stan` fit.
#' @param fb Its `fb_terms` object.
#' @return `list(map, transform)`, as [register_canonical_mapper()] takes.
#' @noRd
#' @keywords internal
.mapper_stan <- function(fit, fb) {
  list(
    map = .fb_stan_canonical_map(
      .fb_stan_cov_fill(fb, fit$data),
      fit$extras$model_info$fixed_names
    ),
    transform = list()
  )
}

register_canonical_mapper("stan", .mapper_stan)


#' The draws of a native Stan fit under canonical names
#'
#' @param fit A `flexybayes_stan` fit.
#' @return A `posterior::draws_array`, chains kept, with an fa term's
#'   derived draws after the mapped ones.
#' @noRd
#' @keywords internal
.fb_stan_canonical_draws <- function(fit) {
  ir <- .fb_fit_ir(fit)
  map <- .mapper_stan(fit, ir)$map
  raw <- fit$stan$draws(format = "draws_array")
  draws <- posterior::subset_draws(raw, variable = names(map))
  posterior::variables(draws) <- unname(map[posterior::variables(draws)])
  fa <- .fb_stan_fa_derived_draws(ir, raw)
  if (is.null(fa)) {
    return(draws)
  }
  posterior::bind_draws(draws, fa, along = "variable")
}


# --- the engine call --------------------------------------------------- #

#' The sampler settings a `control` list may carry
#'
#' @param control `NULL` or a named list.
#' @return A named list of cmdstanr `$sample()` arguments.
#' @noRd
#' @keywords internal
.fb_stan_control <- function(control) {
  if (is.null(control)) {
    return(list())
  }
  known <- c("adapt_delta", "max_treedepth")
  unknown <- setdiff(names(control), known)
  if (!is.list(control) || is.null(names(control)) || length(unknown) > 0L) {
    stop(
      "On backend = \"stan\", `control` is a named list of ",
      paste(known, collapse = " and "),
      if (length(unknown) > 0L) {
        paste0(". It names ", paste(unknown, collapse = ", "), ".")
      } else {
        "."
      },
      call. = FALSE
    )
  }
  control
}


#' The checks and data reads a native Stan fit makes before its program
#'
#' Refuses an fa term or a known relationship matrix the route cannot
#' carry, then fills the fa, vm and correlated terms from the data and the
#' known matrices. The fit and `fb_plan()` both call it, so the plan refuses
#' with the code the fit refuses with.
#'
#' @param fb An `fb_terms` object.
#' @param data The analysis data.
#' @param known_matrices A named list of known matrices, or `NULL`.
#' @return The IR, its terms filled.
#' @noRd
#' @keywords internal
.fb_stan_prepare <- function(fb, data, known_matrices = NULL) {
  .fb_stan_fa_check(fb)
  reads_known <- vapply(
    fb$random_terms,
    function(t) {
      (identical(t$type, "fa_gxe") && identical(.fb_fa_kernel(t), "K2")) ||
        t$type %in% c("vm", "ped") ||
        .fb_stan_kron_reads_known(t)
    },
    logical(1)
  )
  if (length(known_matrices) > 0L && !any(reads_known)) {
    # A matrix that no term names is a call to correct, not a structure the
    # route lacks.
    if (length(.fb_stan_matrix_names(fb$random_terms)) == 0L) {
      stop(.fb_refusal_condition(
        reason_code = "native_stan_not_lowered",
        message = paste0(
          "`known_matrices` names ",
          paste(names(known_matrices), collapse = ", "),
          ", which no term of this model reads. Drop it, or reference it ",
          "with vm(g, ",
          names(known_matrices)[[1L]],
          ")."
        )
      ))
    }
    .fb_stan_not_lowered("a known relationship matrix")
  }
  fb <- .fb_stan_fa_fill(fb, data, known_matrices)
  fb <- .fb_stan_vm_fill(fb, known_matrices)
  .fb_stan_cov_fill(fb, data)
}


#' The known-matrix names the terms of a model refer to
#'
#' @param terms A list of IR terms.
#' @return A character vector: every `mat` field found in the terms and in
#'   the structures nested inside them.
#' @noRd
#' @keywords internal
.fb_stan_matrix_names <- function(terms) {
  found <- character(0)
  walk <- function(x) {
    if (!is.list(x)) {
      return(invisible(NULL))
    }
    if (is.character(x[["mat"]])) {
      found <<- c(found, x[["mat"]])
    }
    for (part in x) {
      walk(part)
    }
    invisible(NULL)
  }
  walk(terms)
  unique(found)
}


#' Fit a model on the native Stan route
#'
#' The engine function the registry names for backend `"stan"`. It takes
#' the arguments the dispatcher passes every engine.
#'
#' @inheritParams flexybayes
#' @param fb An `fb_terms` object.
#' @param the_call The recorded call.
#' @param data_name The name of the data argument, as written.
#' @param requested_backend,requested_aggregate The engine and the
#'   aggregation the call asked for, recorded for `update()`.
#' @return A `flexybayes_stan` fit, or with `return_code = TRUE` the program
#'   as one string.
#' @noRd
#' @keywords internal
.fb_fit_stan <- function(
  fb,
  data,
  known_matrices = NULL,
  weights = NULL,
  n_samples = 1000,
  warmup = 500,
  chains = 4,
  seed = NULL,
  control = NULL,
  prior_fixed_sd = 100,
  prior_vc_sd = 1,
  verbose = TRUE,
  mcmc_verbose = TRUE,
  return_code = FALSE,
  the_call = NULL,
  fixed = NULL,
  random = NULL,
  residual = NULL,
  family = "gaussian",
  link = NULL,
  data_name = NULL,
  na_action = NULL,
  requested_backend = "stan",
  requested_aggregate = "auto"
) {
  fb <- .fb_stan_prepare(fb, data, known_matrices)
  program <- .fb_emit_stan(fb)
  if (isTRUE(return_code)) {
    return(paste(program, collapse = "\n"))
  }
  .fb_stan_vm_note_unrecorded(fb, data)
  .fb_stan_fit_surface_check(fb)
  stan_data <- .fb_stan_data(fb, data, .fb_to_fixed_only_formula(fb))
  sample_args <- .fb_stan_control(control)

  # Compile and sample ----------------------------------------------------
  started <- proc.time()[["elapsed"]]
  model <- .fb_stan_compile(program, stan_floor = attr(program, "stan_floor"))
  if (isTRUE(verbose)) {
    cat(.fb_stan_format_estimate(.fb_stan_runtime_estimate(
      model,
      stan_data,
      seed,
      chains = as.integer(chains),
      iter_warmup = as.integer(warmup),
      iter_sampling = as.integer(n_samples)
    )))
  }
  stan_fit <- do.call(
    .fb_stan_sample,
    c(
      list(
        model = model,
        data = stan_data,
        seed = seed,
        chains = as.integer(chains),
        iter_warmup = as.integer(warmup),
        iter_sampling = as.integer(n_samples),
        progress = isTRUE(mcmc_verbose)
      ),
      sample_args
    )
  )
  elapsed <- proc.time()[["elapsed"]] - started

  call_info <- list(
    fixed = fixed,
    random = random,
    residual = residual,
    data_name = data_name,
    family = family,
    link = link,
    known_matrices = known_matrices,
    weights = weights,
    n_samples = n_samples,
    warmup = warmup,
    chains = chains,
    seed = seed,
    control = control,
    prior_fixed_sd = prior_fixed_sd,
    prior_vc_sd = prior_vc_sd,
    na_action = na_action,
    backend = requested_backend,
    aggregate = requested_aggregate,
    verbose = verbose
  )
  .fb_stan_fit_object(
    stan_fit = stan_fit,
    fb = fb,
    data = data,
    program = program,
    stan_data = stan_data,
    call_info = call_info,
    the_call = the_call,
    run_time = elapsed
  )
}


#' Refuse a model whose draws the fit surface cannot name
#'
#' A term whose module has no canonical names yet (`fit_surface = FALSE`),
#' and two terms whose draws would take the same canonical names (two terms
#' on one grouping factor, two `vm()` terms on one factor, or two terms whose
#' modules state one name), are refused before the program is compiled. A
#' `vm(g, K)` term and another term on `g` take different names. Their
#' programs are still written by `return_code = TRUE`.
#'
#' @param fb An `fb_terms` object.
#' @return `NULL`, invisibly, or does not return.
#' @noRd
#' @keywords internal
.fb_stan_fit_surface_check <- function(fb) {
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(fb)]
  instead <- paste0(
    "return_code = TRUE writes its program; ",
    if (.fb_model_native_only(fb)) {
      "flexyBayes has no INLA or brms lowering for this model either."
    } else {
      "backend = \"inla\" or backend = \"brms\" may fit it."
    }
  )
  for (k in seq_along(modules)) {
    if (isFALSE(modules[[k]]$fit_surface)) {
      term <- fb$random_terms[[k]]
      .fb_stan_not_lowered(
        paste0(
          "the fit surface (canonical names, effects and summaries) of ",
          "the random term ",
          paste(
            c(
              term$outer %||% term$var %||% term$row_var %||% term$left$var,
              term$inner %||% term$col_var %||% term$right$var
            ),
            collapse = ":"
          ),
          " (",
          term$type,
          ")"
        ),
        instead = instead
      )
    }
  }
  named <- !vapply(modules, function(m) isTRUE(m$marginal), logical(1))
  terms <- fb$random_terms[named]
  vars <- vapply(terms, function(t) t$var %||% NA_character_, character(1))
  # A known-matrix term's draws are named after vm_<g> (.fb_vm_group()), so
  # it shares no name with another term on g, and two of them share theirs.
  groups <- vars
  is_vm <- vapply(terms, function(t) t$type %in% c("vm", "ped"), logical(1))
  groups[is_vm] <- .fb_vm_group(vars[is_vm])
  twice <- which(duplicated(groups) & !is.na(groups))
  if (length(twice) > 0L) {
    k <- twice[[1L]]
    .fb_stan_not_lowered(
      paste0(
        "two random terms on ",
        vars[[k]],
        ", whose draws would both be named sd_",
        groups[[k]],
        " and r_",
        groups[[k]],
        "[<level>]"
      ),
      instead = instead
    )
  }
  # Terms whose modules name their own draws can still meet on one name,
  # as idh(f):g and us(f):g do on sd_<g>__<f><level>.
  stated <- unlist(
    lapply(seq_along(modules), function(k) {
      if (is.null(modules[[k]]$draw_names) || !named[[k]]) {
        return(NULL)
      }
      unname(unlist(modules[[k]]$draw_names(fb, k), use.names = FALSE))
    }),
    use.names = FALSE
  )
  clash <- unique(stated[duplicated(stated)])
  if (length(clash) > 0L) {
    .fb_stan_not_lowered(
      paste0(
        "two random terms whose draws would both be named ",
        clash[[1L]]
      ),
      instead = instead
    )
  }
  invisible(NULL)
}


# --- the fit object ---------------------------------------------------- #

#' The convergence record of a native Stan fit
#'
#' @param stan_fit A `CmdStanMCMC`.
#' @param draws Its canonical draws.
#' @return A list in the shape the brms route records (`gelman`, `n_eff`,
#'   `n_eff_tail`, `n_divergent`) and the sampler's own evidence:
#'   `n_max_treedepth`, `max_treedepth` and `ebfmi` per chain.
#' @noRd
#' @keywords internal
.fb_stan_convergence <- function(stan_fit, draws) {
  summ <- posterior::summarise_draws(
    draws,
    rhat = posterior::rhat,
    ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  )
  psrf <- matrix(
    c(summ$rhat, rep(NA_real_, nrow(summ))),
    nrow = nrow(summ),
    ncol = 2L,
    dimnames = list(summ$variable, c("Point est.", "Upper C.I."))
  )
  sampler <- stan_fit$diagnostic_summary(quiet = TRUE)
  list(
    gelman = list(psrf = psrf),
    n_eff = stats::setNames(summ$ess_bulk, summ$variable),
    n_eff_tail = stats::setNames(summ$ess_tail, summ$variable),
    n_divergent = as.integer(sum(sampler$num_divergent)),
    n_max_treedepth = as.integer(sum(sampler$num_max_treedepth)),
    max_treedepth = as.numeric(stan_fit$metadata()$max_treedepth),
    ebfmi = as.numeric(sampler$ebfmi)
  )
}


#' The variance components of a native Stan fit
#'
#' @param draws The canonical draws, as a matrix.
#' @param components The component names, `sd_<group>` then `sigma`.
#' @return The five-column table the other engines record, with the
#'   posterior medians as the attribute `posterior_median`.
#' @noRd
#' @keywords internal
.fb_stan_variance_comps <- function(draws, components) {
  x <- draws[, components, drop = FALSE]
  out <- data.frame(
    component = components,
    estimate = colMeans(x),
    sd = apply(x, 2L, stats::sd),
    q2.5 = apply(x, 2L, stats::quantile, probs = 0.025, names = FALSE),
    q97.5 = apply(x, 2L, stats::quantile, probs = 0.975, names = FALSE),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  attr(out, "posterior_median") <- apply(x, 2L, stats::median)
  out
}


#' The variance-component names of a native Stan fit's random terms
#'
#' @param fb The `fb_terms` object, its correlated terms filled.
#' @param map The canonical map, from [.fb_stan_canonical_map()].
#' @param fa_at The position of the fa term, or `NA`.
#' @return A character vector: `sd_<group>` for a term with one standard
#'   deviation, and the parameter names a module's `draw_names()` states,
#'   in term order.
#' @noRd
#' @keywords internal
.fb_stan_component_names <- function(fb, map, fa_at) {
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(fb)]
  unlist(
    lapply(setdiff(seq_along(fb$random_terms), fa_at), function(i) {
      if (!is.null(modules[[i]]$draw_names)) {
        return(unname(modules[[i]]$draw_names(fb, i)$parameters))
      }
      unname(map[sprintf("sd_%d", i)])
    }),
    use.names = FALSE
  )
}


#' The reproducibility record of a native Stan fit
#'
#' @param stan_fit A `CmdStanMCMC`.
#' @param seed The seed the engine received, or `NULL`.
#' @return The record (R/reproducibility_record.R).
#' @noRd
#' @keywords internal
.fb_repro_record_stan <- function(stan_fit, seed = NULL) {
  md <- stan_fit$metadata()
  chains <- stan_fit$num_chains()
  list(
    r_version = R.version.string,
    flexybayes_version = .fb_repro_version("flexyBayes"),
    engine = "stan",
    backend = "cmdstanr",
    engine_versions = c(
      cmdstanr = .fb_repro_version("cmdstanr"),
      CmdStan = paste(
        md$stan_version_major,
        md$stan_version_minor,
        md$stan_version_patch,
        sep = "."
      )
    ),
    threads = list(
      chains = chains,
      cores = .fb_stan_parallel_chains(chains),
      threads_per_chain = as.integer(md$threads_per_chain %||% 1L),
      omp_num_threads = .fb_repro_omp()
    ),
    seed = list(
      supplied = .fb_repro_seed_supplied(seed),
      as_run = as.integer(md$seed)
    )
  )
}


#' Assemble the `flexybayes_stan` fit
#'
#' @param stan_fit The `CmdStanMCMC`.
#' @param fb The `fb_terms` object.
#' @param data The analysis data.
#' @param program The program lines.
#' @param stan_data The program's data.
#' @param call_info The call record.
#' @param the_call The recorded call.
#' @param run_time Seconds from compile to the end of sampling.
#' @return The fit.
#' @noRd
#' @keywords internal
.fb_stan_fit_object <- function(
  stan_fit,
  fb,
  data,
  program,
  stan_data,
  call_info,
  the_call,
  run_time
) {
  X <- stan_data$X
  fixed_names <- colnames(X)
  groups <- vapply(
    fb$random_terms,
    function(t) t$var %||% NA_character_,
    character(1)
  )
  shell <- list(
    stan = stan_fit,
    fb = fb,
    data = data,
    extras = list(model_info = list(fixed_names = fixed_names))
  )
  draws <- .fb_stan_canonical_draws(shell)
  dm <- posterior::as_draws_matrix(draws)
  dm_plain <- matrix(
    unclass(dm),
    nrow = nrow(dm),
    dimnames = list(NULL, posterior::variables(dm))
  )

  # Fixed effects and the linear predictor's posterior mean ----------------
  fixed_draws <- dm_plain[, fixed_names, drop = FALSE]
  coefs <- colMeans(fixed_draws)
  vcov_mx <- stats::cov(fixed_draws)
  # A marginal term (an fa term, the separable residual) has no effects in
  # the linear predictor.
  eta <- as.numeric(X %*% coefs)
  fa_at <- .fb_stan_fa_position(fb)
  map <- .fb_stan_canonical_map(fb, fixed_names)
  marginal <- which(vapply(
    .fb_stan_modules()[.fb_stan_term_module_ids(fb)],
    function(m) isTRUE(m$marginal),
    logical(1)
  ))
  for (i in setdiff(seq_along(groups), marginal)) {
    # Term i's effects, u_<i>[1], u_<i>[2], ..., in program order.
    raw <- grep(sprintf("^u_%d\\[", i), names(map), value = TRUE)
    u <- colMeans(dm_plain[, unname(map[raw]), drop = FALSE])
    # A str() term reads one effect per column, times the column's
    # covariate (R/stan_kronecker.R).
    pos <- stan_data[[paste0("pos_", i)]]
    if (!is.null(pos)) {
      xs <- stan_data[[paste0("Xs_", i)]]
      eta <- eta + rowSums(xs * matrix(u[pos], nrow = nrow(pos)))
      next
    }
    # A term that reaches only some rows lists them in obs_<i>.
    rows <- stan_data[[paste0("obs_", i)]] %||% seq_along(eta)
    eta[rows] <- eta[rows] + u[stan_data[[paste0("idx_", i)]]]
  }
  eta <- unname(eta)
  glm_obj <- structure(
    list(
      coefficients = coefs,
      fitted.values = eta,
      linear.predictors = eta,
      residuals = stan_data$y - eta,
      family = stats::gaussian(),
      formula = .fb_to_fixed_only_formula(fb),
      data = data,
      y = stan_data$y
    ),
    class = c("flexybayes_glm", "list"),
    posterior_vcov = vcov_mx,
    posterior_draws = fixed_draws
  )

  cmdstan_version <- paste(
    unlist(stan_fit$metadata()[c(
      "stan_version_major",
      "stan_version_minor",
      "stan_version_patch"
    )]),
    collapse = "."
  )
  extras <- structure(
    list(
      fb_terms = fb,
      call_info = call_info,
      run_time = run_time,
      fingerprint = .fb_model_fingerprint(
        fb,
        data,
        prior_vc_sd = call_info$prior_vc_sd
      ),
      model_info = list(
        n_obs = stan_data$N,
        n_fixed = length(fixed_names),
        n_random = length(groups),
        n_params = ncol(dm_plain),
        family = fb$family,
        link = fb$link,
        fixed_names = fixed_names
      ),
      the_call = the_call,
      variance_comps = .fb_stan_variance_comps(
        dm_plain,
        c(
          .fb_stan_component_names(fb, map, fa_at),
          unname(.fb_stan_residual_names(fb)),
          setdiff(colnames(dm_plain), map)
        )
      ),
      convergence = .fb_stan_convergence(stan_fit, draws),
      stan_program = as.character(program),
      manifest = .fb_manifest_stan(fb, program),
      engine = list(
        name = "stan",
        version = cmdstan_version,
        descriptor_schema = 1L
      ),
      reproducibility = .fb_repro_record_stan(stan_fit, call_info$seed)
    ),
    class = "flexybayes_extras"
  )

  structure(
    list(
      stan = stan_fit,
      glm = glm_obj,
      fb = fb,
      data = data,
      extras = extras
    ),
    class = c("flexybayes_stan", "flexybayes", "list")
  )
}


# --- registry hooks ---------------------------------------------------- #

# The engine socket's entries for backend "stan" (R/backend_registry.R).
# `settings` is a list of the sampler settings: seed, chains, warmup,
# n_samples and control.

.fb_stan_hook_emit <- function(fb, data, settings) {
  fb <- .fb_stan_fa_fill(fb, data, settings$known_matrices)
  fb <- .fb_stan_vm_fill(fb, settings$known_matrices)
  .fb_emit_stan(.fb_stan_cov_fill(fb, data))
}

.fb_stan_hook_run <- function(program, data, settings) {
  model <- .fb_stan_compile(program, stan_floor = attr(program, "stan_floor"))
  do.call(
    .fb_stan_sample,
    c(
      list(
        model = model,
        data = data,
        seed = settings$seed,
        chains = as.integer(settings$chains %||% 4L),
        iter_warmup = as.integer(settings$warmup %||% 500L),
        iter_sampling = as.integer(settings$n_samples %||% 1000L)
      ),
      .fb_stan_control(settings$control)
    )
  )
}

# `raw` is the flexybayes_stan fit, which carries the names the draws need.
.fb_stan_hook_draws <- function(raw) {
  .fb_stan_canonical_draws(raw)
}

.fb_stan_hook_prior_readback <- function(program, raw) {
  .fb_stan_prior_readback(program)
}
