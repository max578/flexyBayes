# Tidy a per-row INLA fit into a one-row-per-term data frame

The INLA backend returns a `flexybayes_inla` object whose internal
layout differs from the other engines', it has no `$glm` shim, so it
needs its own [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
method even though it shares the `flexybayes` parent class. The
fixed-effect summary is read directly off INLA's `summary.fixed` table,
whose `mean`, `sd`, and `0.025quant` / `0.975quant` columns map cleanly
onto the `broom`-canonical `estimate`, `std.error`, `conf.low`, and
`conf.high`.

## Usage

``` r
# S3 method for class 'flexybayes_inla'
tidy(
  x,
  conf.int = TRUE,
  conf.level = 0.95,
  effects = c("fixed", "random"),
  ...
)
```

## Arguments

- x:

  A `flexybayes_inla` fit.

- conf.int:

  Logical. Whether to attach the credible-interval columns. Defaults to
  `TRUE`.

- conf.level:

  Numeric in `(0, 1)`. Accepted for generic compatibility. INLA reports
  the 95% marginal bounds, so a non-0.95 request is noted.

- effects:

  Character. Which effects to return: `"fixed"` for the population-level
  coefficients or `"random"` for the variance-component summary.
  Defaults to `"fixed"`.

- ...:

  Currently unused. Present for generic compatibility.

## Value

A `data.frame` with one row per term and the columns `term`, `estimate`,
`std.error`, and (when `conf.int = TRUE`) `conf.low` / `conf.high`. The
rows are the fixed-effect terms under `effects = "fixed"` and the
variance components under `effects = "random"`.

## Details

Because the INLA fixed-effect intervals come from the marginal
posteriors INLA has already integrated, the `conf.level` argument is
accepted for generic compatibility but only the 95% bounds INLA reports
are returned. A one-off message notes this when a different level is
requested rather than silently ignoring it.

The `effects` argument is the same one
[`tidy.flexybayes()`](https://aagi-aus.github.io/flexyBayes/reference/tidy.flexybayes.md)
carries, and means the same thing on both: `"fixed"` returns the
population-level coefficients, `"random"` the variance-component
summary. Before 0.9.1 this method had no such argument, so
`effects = "random"` on an INLA fit was absorbed by `...` and the
FIXED-effect table came back under a call that asked for variance
components, a wrong answer with no error. An unrecognised value now
stops.

## See also

[`tidy.flexybayes()`](https://aagi-aus.github.io/flexyBayes/reference/tidy.flexybayes.md)

## Examples

``` r
# \donttest{
set.seed(1)
dat <- data.frame(yield = rnorm(40),
                  env = factor(rep(1:4, each = 10)),
                  block = factor(rep(1:5, times = 8)))
fit <- flexybayes(yield ~ env, random = ~block, data = dat,
                  backend = "inla", verbose = FALSE)
#> Warning: flexyBayes: a variance component in this fit is weakly identified: sd_block (95% interval 0.00892 to 0.969, 17% of its prior's probability, 5.65 times its median). Its 95% interval spans 40% or more of its prior's probability, or is 4.24 or more times its posterior median, so the data say little about the reported value. Common causes are a grouping factor with few levels and a random term that splits the rows as a fixed term already does. Report the component as weakly identified, not as an estimate, state a prior you can defend with fb_prior(), or remove the term the data cannot separate. summary(fit)$varcomp marks the row `weakly identified`. Silence via options(flexyBayes.silence_weak_identification_warning = TRUE).
tidy(fit)
#>          term   estimate std.error   conf.low conf.high
#> 1 (Intercept)  0.1321840 0.3411790 -0.5405037 0.8048684
#> 2        env2  0.1166473 0.4292249 -0.7301167 0.9634123
#> 3        env3 -0.2658260 0.4292249 -1.1125863 0.5809427
#> 4        env4 -0.0114524 0.4292249 -0.8582152 0.8353138
tidy(fit, effects = "random")
#>       term  estimate std.error    conf.low conf.high
#> 1    sigma 0.9526344 0.1178544 0.758025698 1.2023569
#> 2 sd_block 0.2500742 0.3015876 0.008923438 0.9691406
# }
```
