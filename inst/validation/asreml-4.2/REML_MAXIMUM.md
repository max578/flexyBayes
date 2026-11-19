# Banked fits short of the REML maximum

The banked ASReml 4.2 fits for `06_us_dim2` and `07_us_dim3` carry
`converged = FALSE`, and their REML log-likelihood is 0.080 and 0.314 units
below the REML maximum of the same model and data. The maximum lies at a
genetic correlation on the boundary (about 0.998 for 06). Both log-likelihoods
in `REML_MAXIMUM.tsv` are evaluated under one REML objective, so the gap is
not a difference of program constants. A second, independent REML
implementation (glmmTMB) gives the same gain.

The banked values stay the parity targets, as ASReml produced them. A
comparison against these two fits reads the gap beside the target: an engine
that reaches the maximum is above the banked fit by the stated amount, which
is agreement with the model, not a parity failure.
