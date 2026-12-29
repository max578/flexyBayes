# marginaleffects support: population-level predictions (default method)

The fixed part of the model, its
[`offset()`](https://rdrr.io/r/stats/offset.html) included, with random
effects held at zero. A fit or a row whose number would be wrong is
refused by name.

## Usage

``` r
# S3 method for class 'flexybayes'
get_predict(model, newdata = NULL, type = "response", ...)

# S3 method for class 'flexybayes_inla'
get_predict(model, newdata = NULL, type = "response", ...)
```

## Arguments

- model:

  A `flexybayes_inla` fit.

- newdata:

  Data frame to predict on (default: fit data).

- type:

  Prediction scale (identity link only).

- ...:

  Ignored. Present for compatibility with the generic.

## Value

A data frame with `rowid` and `estimate`.

## Details

Refused are:

- a link other than the identity, and a `lognormal` or `hurdle_gamma`
  fit on any link, whose mean response is not the linear predictor
  (`marginaleffects_link_not_supported`),

- a fit with `spl(x)`, whose curve is not in the fixed part
  (`spline_prediction_not_supported`),

- new rows without a column the offset reads (`newdata_offset_missing`),

- on a fit with `fixed_alias = "drop"`, a call that needs a row the data
  do not estimate (`fixed_effects_aliased`). This includes a slope or
  contrast at such a row, even one the data estimate. `emmeans()` gives
  those contrasts and reports what is not estimated as `nonEst`, and
  [`coef()`](https://rdrr.io/r/stats/coef.html) gives the slope of a
  covariate.

Some marginaleffects calls replace the class of a refusal by their own,
and then only the text of the error names it.
