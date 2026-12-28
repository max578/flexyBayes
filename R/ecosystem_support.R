# Shared helpers for the downstream-ecosystem integrations (emmeans,
# marginaleffects) and for predictions at new rows: the fit's data, its fixed
# terms, and the fixed-effect design of new rows.
#
# That design is built as the fit built its own: from the fit's terms, each
# factor with the levels and the contrasts it had in the fit, and each call
# with the basis it had there. Its columns must then be the coefficients the
# fit reports. A structure whose columns are not is refused, not silently
# mis-mapped.

# Data frame a fit was trained on (brms keeps it on the glm shim,
# INLA keeps it at the top level).
#
# An INLA fit's `$data` is the copy with make.names() factor levels that
# emit_inla() fitted against (`$level_labels` carries the map). The user's
# own levels are restored here, so every consumer builds a design matrix
# or reference grid that lines up with coef()'s restored labels.
.fb_fit_data <- function(object) {
  data <- object$data %||% object$glm$data
  .inla_restore_data_original_levels(object$level_labels, data)
}

# Evaluate `expr` under the default contrasts of the session `object` was
# fitted in, the current ones when the fit has no record of them.
.fb_with_fit_contrasts <- function(object, expr) {
  if (!is.null(object$extras$contrasts)) {
    old <- options(contrasts = object$extras$contrasts)
    on.exit(options(old), add = TRUE)
  }
  force(expr)
}

# How the fit read the fixed part: `terms`, which carry the basis of a call
# such as scale(x) or poly(x, 2) on the fit's rows, and each factor's levels
# and contrasts. `data` are the fit's rows. A factor has the contrasts set on
# its column or, with none set, the default of the session it was fitted in
# (`contrasts`, the current one when the fit has no record of it).
.fb_fixef_coding <- function(trms, data, contrasts = NULL) {
  default <- contrasts %||% getOption("contrasts")
  frame <- stats::model.frame(trms, data = data, na.action = stats::na.pass)
  coded <- vapply(
    frame,
    function(x) is.factor(x) || is.character(x) || is.logical(x),
    logical(1L)
  )
  read <- stats::terms(frame)
  list(
    terms = read,
    xlev = stats::.getXlevels(read, frame),
    contrasts = lapply(frame[coded], function(x) {
      attr(x, "contrasts") %||% default[[1L + is.ordered(x)]]
    })
  )
}

# The fixed-effect design matrix of `grid`, read as the fit on `data` read its
# own rows (`.fb_fixef_coding()`), its columns in the order of the coefficient
# names `target_names`. A row of `grid` with a missing value keeps its place
# and is missing in the design. Refuses when the columns are not those
# coefficients.
.fb_fixef_model_matrix <- function(
  trms,
  grid,
  target_names,
  data,
  contrasts = NULL
) {
  X <- tryCatch(
    {
      coding <- .fb_fixef_coding(trms, data, contrasts)
      # Contrasts set on a column of the grid are not read, and R would warn
      # that it drops them.
      for (v in intersect(names(coding$xlev), names(grid))) {
        attr(grid[[v]], "contrasts") <- NULL
      }
      stats::model.matrix(
        coding$terms,
        data = stats::model.frame(
          coding$terms,
          data = grid,
          na.action = stats::na.pass,
          xlev = coding$xlev
        ),
        contrasts.arg = if (length(coding$contrasts)) coding$contrasts
      )
    },
    error = function(e) {
      stop(
        "Could not build the fixed-effect design matrix for this ",
        "fit: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  if (!setequal(colnames(X), target_names)) {
    stop(
      "The downstream-ecosystem integration (emmeans / ",
      "marginaleffects) could not reconcile this model's fixed-effect ",
      "design matrix (columns: ",
      paste(colnames(X), collapse = ", "),
      ") with the fitted coefficients (",
      paste(target_names, collapse = ", "),
      "). This happens for fixed-effect structures ",
      "whose model-matrix columns do not line up one-to-one with the ",
      "fitted coefficient basis. Work with the posterior draws via ",
      "fb_as_draws_simple() for this model.",
      call. = FALSE
    )
  }
  X[, target_names, drop = FALSE]
}

# Fixed-effect terms (response deleted) for either backend, from the
# captured fixed-effect formula.
.fb_fixef_terms <- function(object) {
  stats::delete.response(stats::terms(stats::formula(object)))
}
