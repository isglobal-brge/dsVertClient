# Step 2 preparation checks

These checks do **not** implement or measure a protected model. The public
federated fitting methods still stop before requesting any computation.
See dsVert's `inst/docs/core-status.md` for the missing protocol construction.

`R/core_gram.R` contains internal numerical consumers of already released
centered moments: positive-weight observation count, sum of weights, weighted
column means, and the weighted centered cross-product matrix. No function in
that file takes a connection or a row vector. A single immutable moments
object serves all five Gram-family consumers and subsequent column subsets.
This is reuse of an already available aggregate, not a server cache or a
release-authorization mechanism.

Gaussian inference uses RSS/(n-rank) for dispersion. The penalized objective is
RSS/(2*sum(weights)) + lambda*(alpha*L1 + (1-alpha)*L2^2/2), with alpha=0 for
ridge or alpha=1 for lasso. The intercept is unpenalized. Standardization, when
requested, applies the penalty in scaled predictor units. A lasso result is
returned only after the KKT residual meets the requested tolerance. No
post-selection standard errors are invented. PCA produces an R `prcomp`
summary without observation scores; the current numerical helper requires
unweighted moments.

The production producer of these moments, nfilter enforcement, formula/data
selection, version-bound caching, protected transfer and public result-object
integration remain to be implemented. Do not construct moments from private
rows on the client to use these helpers.

Run the numerical tests from the parent workspace:

```sh
Rscript -e 'testthat::test_local("dsVertClient", filter="^core-gram$", stop_on_failure=TRUE)'
```

The tests compare against `glm`, `lm`, `cor`, `prcomp`, augmented least squares
for ridge, and a separate `optim(..., method="L-BFGS-B")` optimization over
synthetic rows for lasso. They include 1,000 Gaussian seeds, weights, offsets,
factor/interactions supplied as model-matrix columns, missing-row selection,
scaled columns, constant columns, singular/invalid moments and nonconvergence.
They do not test federated missing-value coordination or cross-owner formula
evaluation.

After installing both packages, run each harness cell from `dsVertClient`:

```sh
GOMAXPROCS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  taskset -c "$CPU" Rscript tests/step2-gram-benchmark.R 1000 5 "$OUTPUT"
```

Use n=1000/10000/100000 and p=5/20, where p excludes the intercept. The harness
uses the original step-1 DSLite fixture with independent service roots and
native workers, checks alignment against a plaintext merge, and records the
serialized DSI request/response sizes and calls. It then verifies that the
federated computation stops without issuing any fit calls. Local numerical
timings and parity errors are computed from **synthetic plaintext** moments
and stored in separately named columns. `protected_fit_*` fields stay NA,
with status `not_implemented`. They must not be interpreted as zero-cost fits.

The retained step-2 run driver, environment, process-tree RSS watchdog logs,
CSV results and exact reproduction paths are under `scratch/step2` in the
workspace. The requested implementation report is
`/workspace/astra/dsvert-step2-report.md`.
