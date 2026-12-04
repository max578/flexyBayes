# Methods for a fit on the native Stan route

A fit made with `backend = "stan"` has class
`c("flexybayes_stan", "flexybayes", "list")`. Most generics reach the
shared `flexybayes` methods. These are the ones the native route answers
itself.

## Usage

``` r
# S3 method for class 'flexybayes_stan'
confint(object, parm = NULL, level = 0.95, ...)

# S3 method for class 'flexybayes_stan'
prior_summary(object, ...)

# S3 method for class 'flexybayes_stan'
canonical_names(fit, drop = FALSE, ...)

# S3 method for class 'flexybayes_stan'
fb_as_draws_simple(fit, ...)

# S3 method for class 'flexybayes_stan'
as_draws(x, n_draws = 1000L, ...)

# S3 method for class 'flexybayes_stan'
as_draws_df(x, n_draws = 1000L, ...)

# S3 method for class 'flexybayes_stan'
as_draws_matrix(x, n_draws = 1000L, ...)

# S3 method for class 'flexybayes_stan'
predict(object, ...)

# S3 method for class 'flexybayes_stan'
fitted(object, ...)

# S3 method for class 'flexybayes_stan'
residuals(object, ...)

# S3 method for class 'flexybayes_stan'
fb_log_posterior(fit, ...)
```

## Arguments

- object, x, fit:

  A `flexybayes_stan` fit.

- parm:

  Fixed-effect names to return, or `NULL` (the default) for all.

- level:

  Credible level, as a proportion.

- ...:

  For
  [`fb_as_draws_simple()`](https://aagi-aus.github.io/flexyBayes/reference/fb_as_draws_simple.md),
  `n_samples` is refused with `method_argument_not_supported`. Ignored
  elsewhere.

- drop:

  `TRUE` to leave the draws with no canonical name out of the unmapped
  list.

- n_draws:

  Accepted for compatibility with the other engines' methods. The draws
  are those the sampler kept.

## Value

[`confint()`](https://rdrr.io/r/stats/confint.html): a matrix of
posterior quantiles, one row per fixed effect.
[`prior_summary()`](https://aagi-aus.github.io/flexyBayes/reference/prior_summary.md):
a `prior_summary_flexybayes` object.
[`canonical_names()`](https://aagi-aus.github.io/flexyBayes/reference/canonical_names.md):
the name map.
[`fb_as_draws_simple()`](https://aagi-aus.github.io/flexyBayes/reference/fb_as_draws_simple.md):
a named list of draw vectors under the program's names. The draws
generics: a posterior draws object.
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`fb_log_posterior()`](https://aagi-aus.github.io/flexyBayes/reference/fb_log_posterior.md)
refuse.

## Details

The route fits a Gaussian response with the identity link, written in
ASReml syntax. On the random side it fits `id()` (also written as a bare
factor, `ide()` or `idv()`),
[`diag()`](https://rdrr.io/r/base/diag.html), `idh()`, `at()`, `us()`,
`corgh()`, the full-order `chol(f)` and the banded `chol(f, k)`,
[`cor()`](https://rdrr.io/r/stats/cor.html) and `corh()` over a grouping
factor, `ar1()` and the AR1 x AR1 field, a known relationship matrix
`vm(g, K)` (with `ide(g)` beside it if wanted),
[`str()`](https://rdrr.io/r/utils/str.html), a plain interaction `A:B`
of two factors, and the Kronecker product of an outer
[`diag()`](https://rdrr.io/r/base/diag.html), `idh()`, `at()`, `us()`,
`corgh()`, [`chol()`](https://rdrr.io/r/base/chol.html),
[`cor()`](https://rdrr.io/r/stats/cor.html), `corh()` or `ar1()`
structure with an inner `id()`, `vm(g, K)` or `ar1()` structure. On the
residual side it fits `units`, `dsum(~ units | f)`, the AR1 x AR1 field
with no nugget, `dsum(~ ar1(f):ar1(g) | s)`, `ar1v()` and `ar1h()`. Any
other part of a model is refused by name, the bar term `(1 | g)` and an
interaction of three factors included. `backend = "auto"` sends a model
here when it has a structure only this route fits (see the `backend`
argument of
[`flexybayes()`](https://aagi-aus.github.io/flexyBayes/reference/flexybayes.md)).
Every prior the program states is listed by
[`prior_summary()`](https://aagi-aus.github.io/flexyBayes/reference/prior_summary.md).

The draws carry canonical names: `(Intercept)` and the other
fixed-effect columns as
[`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
names them, `sigma` for the residual standard deviation, `sd_<group>`
for each random term's standard deviation, and `r_<group>[<level>]` for
each level's random effect. A known relationship matrix `vm(g, K)` takes
`sd_vm_<g>` and `r_vm_<g>[<level>]`, the names every engine gives it, so
`vm(g, K) + ide(g)` reports the two terms apart. A term with one
standard deviation per level of a factor `f` over a grouping factor `g`
([`diag()`](https://rdrr.io/r/base/diag.html), `idh()`, `at()`, `us()`,
`corh()`) names them `sd_<g>__<f><level>`, and its correlations
`cor_<g>__<f><level>__<f><level>` (`us()`) or `cor_<g>__<f>`
([`cor()`](https://rdrr.io/r/stats/cor.html), `corh()`). `cor(f):g` has
one standard deviation, `sd_<f>:<g>`, and so does a plain interaction
`f:g`, which has one effect for each pair of levels of `f` and `g` that
occurs in the data. An AR1 term's standard deviation is `sd_spatial` and
its correlations `rho_<factor>`. The effects of a term over two factors
are `r_<f>:<g>[<level of f>:<level of g>]`.

The residual takes the same names. `dsum(~ units | f)` has one standard
deviation per level, `sigma_<level>`. An AR1 x AR1 residual with no
nugget is the field alone, `sd_spatial` and `rho_<factor>`, with no
`sigma`; inside `dsum(ar1(f):ar1(g) | s)` each name carries the suffix
`__<s><level>`. `ar1v()` has the one `sd_spatial`, and `ar1h(f)` beside
`g` one standard deviation per level of `f`, `sd_<g>__<f><level>`.
Missing plots in the field are sampled with the other parameters and
carry no canonical name. `as_draws()` returns a `draws_array` and keeps
the chains, so
[`posterior::as_draws_array()`](https://mc-stan.org/posterior/reference/draws_array.html)
does too.
