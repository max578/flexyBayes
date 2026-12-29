# Identified covariance for factor-analytic structured-covariance terms

For each `fa(outer, k)` term in a fit, reconstruct the implied
outer-factor covariance \\G = \Lambda\Lambda^\top +
\mathrm{diag}(\psi)\\ from the posterior draws and summarise it. Unlike
the raw loadings \\\Lambda\\, which are identified only up to rotation
and sign, so their per-entry Rhat is meaningless, the covariance \\G\\
and the correlation derived from it are rotation- and sign-invariant.

## Usage

``` r
fb_structured_cov(fit)
```

## Arguments

- fit:

  A flexybayes fit.

## Value

An empty list (with a message): no active backend fits an `fa()` term
(both refuse it with `factor_analytic_not_repeatable`), so no fit
carries one to reconstruct. Non-factor-analytic structured terms (`us`,
`ar1`) are reported as not-yet-reconstructed.

## Examples

``` r
# Reports on factor-analytic structured covariance. A fit carrying no
# such term is told so, not returned an empty object.
# \donttest{
if (requireNamespace("INLA", quietly = TRUE)) {
  set.seed(1)
  d <- data.frame(y = rnorm(60), x = rnorm(60), g = factor(rep(1:6, 10)))
  fit <- flexybayes(y ~ x + (1 | g), data = d, backend = "inla",
                    verbose = FALSE)
  flexyBayes:::fb_structured_cov(fit)
}
#> Warning: flexyBayes: a variance component in this fit is weakly identified: sd_g (95% interval 0.00671 to 0.809, 15% of its prior's probability, 5.18 times its median). Its 95% interval spans 40% or more of its prior's probability, or is 4.24 or more times its posterior median, so the data say little about the reported value. Common causes are a grouping factor with few levels and a random term that splits the rows as a fixed term already does. Report the component as weakly identified, not as an estimate, state a prior you can defend with fb_prior(), or remove the term the data cannot separate. summary(fit)$varcomp marks the row `weakly identified`. Silence via options(flexyBayes.silence_weak_identification_warning = TRUE).
#> flexyBayes: this fit carries no factor-analytic structured-covariance term, so there is nothing to report.
# }
```
