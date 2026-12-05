# Plaintext references for the pending exact-fit implementation

`reference.R` creates reproducible synthetic inputs and reference summaries for
Gaussian, binomial, Poisson, negative binomial, proportional-odds ordinal,
multinomial, ridge, lasso, random-intercept LMM/GLMM, exchangeable GEE and Cox
models. It uses `lm`, `glm`, `MASS`, `nnet`, `glmnet`, `lme4`, `geepack` and
`survival`, with a fixed seed and explicit fit choices. P includes the intercept.

```bash
timeout 1500 Rscript bench/exact-fast/reference.R 1000 5 all /tmp/exact-reference
```

Run each combination of n={1000,10000,100000}, p={5,20} separately, with an
external deadline below 30 minutes. Use one family instead of `all` if a mixed
model approaches the deadline. The script records package versions, elapsed
times, R profiles, warnings and scalar/matrix summaries; it does not save model
frames or fitted/residual vectors. Missing packages or optimizer failures are
recorded as errors, not silently replaced by another estimator.

All rows explicitly report `mpc_status=not_implemented`. These are reference
fixtures, **not MPC benchmarks or parity tests**. The server companion harness
measures two-role OT products, not regression. No three-owner fit has been
implemented. GLMM uses `glmer`'s Laplace likelihood approximation (`nAGQ=1`);
an eventual parity claim must specify that same estimator. Penalised references
do not manufacture standard errors where the reference supplies none.

Before a model can be admitted, use these fixtures to compare coefficients,
standard errors, likelihood/deviance and convergence against an actual pinned,
aligned, final-only MPC run. Proposed tolerances are 1e-6 absolute/relative for
coefficients and 1e-4 for standard errors, with explicit family-specific checks.
Neither tolerance is a validated claim for the current package.
