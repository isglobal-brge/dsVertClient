# Exact joint guard evidence (tests only)

- The step-N evidence importer keeps the numerical guard study and H6 circuit prices separate from the unimplemented protected H3-H5 pipeline. It checks refusal denominators against step M and records complete guard costs as unavailable. No client function, registration or production gate changes.

# Correlation and PCA reuse uncentred Gaussian moments (development)

- After `ds.vert.glm`, `ds.vert.cor` and `ds.vert.pca` again reuse the fit's moments without protected work: both now request the moments the Gaussian fit computes (exact local coordinates, restored to original units), so a reuse equals a fresh computation at the same precision, values and error bounds alike. A fresh correlation costs what those moments cost: n = 3,000, six columns, two owners 8.0 s and 62 MB, against 4.7 s and 29 MB with the earlier standardised columns; three owners use the keyed chain. Private-cohort correlations of strongly uncentred columns are exact: columns near 1e4 were off by 5e-6, now by 1e-12.
- Cached moments are keyed on their coordinates (the normalisation and whether owners centre): a model without an intercept computes its own moments, and moments in local coordinates (GEE, lmer) are never returned as original units. Several column sets of the same rows stay cached, so a correlation of other columns keeps a fit's moments. `tests/step2c-reuse.R`.

# Quiet cost preflight (development)

- Ordinary fits keep their cost estimate attribute without printing a preflight. Use `options(dsvert.cost.show=TRUE)` for a short time and traffic summary, or `options(dsvert.cost.only=TRUE)` to display it and stop before model uploads. Unknown estimates use one plain sentence.

# dsVert 2 IPW sandwiches for binary outcomes (development)

- `ds.vert.ipw(robust = TRUE)` covers a binary outcome: the HC0 sandwich of `glm(outcome, binomial, weights = w)` as `sandwich::sandwich` computes it, from the certified bread and one protected meat pass, with standard errors certified within 1e-8 (`robust.se.error`).
- `ds.vert.ipw(stacked = TRUE)` adds standard errors that account for the propensity fit: the outcome block of the M-estimation sandwich of the stacked propensity and weighted outcome scores (binary outcome, unstabilized ATE weights), certified within 1e-8 (`stacked.se`, `stacked.se.error`, `vcov(fit, type = "stacked")`). The propensity and outcome fits are certified to 3e-13 and 1e-12 for it.
- `tests/catalogue-row3-fit.R survival 200 ROOT private`: three-owner survival on a private cohort (missing values and a subset at both covariate owners) against glm on survSplit rows.

# dsVertClient legacy clean-up (development)

- Fixed: asynchronous fan-out (DSOpal) stopped with "could not find function" before any job, since the connector login key lost its lookup with the size probe; `ds.vert.desc` and the other aggregate-only functions use this path.
- Retired, with their tests, the unexported legacy backends that called server methods the server no longer registers (`ds.vertGLM`, `ds.vertGEE`, `ds.vertGLMM`, `ds.vertLMM`, `ds.vertNB`, `ds.vertOrdinal`, `ds.vertMultinom`, `ds.vertCox`, `ds.vertPCA`, `ds.vertCor`, `ds.vertChisqCross` and their Ring63/Ring127, Beaver and exact-GC helpers), the chunked and typed-blob transports and the custodian numeric contract. Exported functions are unchanged; `ds.vert.cox`, `ds.vert.glmm`, `ds.vert.lasso_iter` and `ds.vert.multinom` still refuse until the new core supports them.
- Documentation: one page per function, usage that matches the code; MASS is imported only.

# dsVert 2 certificates: cloglog, Gaussian GEE and lmer (development)

- `ds.vert.survglm(link = "cloglog")` certifies the coefficient radius with the observed information, the score's Jacobian for this non-canonical link, instead of Fisher's: rows without the event move by a factor within exp(-L r) on the ball and event rows by the certified slope 0.43. Standard errors keep Fisher's matrix and its drift bound. One more information pass output set; the two-owner comparison at n = 200 took 529 s instead of 479 s.
- `ds.vert.geeglm` returns only certified fits: the exchangeable correlation is a fixed point of the scalar map alpha -> T(alpha), certified by a sign change of the exact T(a) - a on a small interval (every released moment within its error bound), beta then follows from one linear solve, and the robust standard errors from the released cluster scores; `coef.error`, `se.error`, `alpha.error` and `scale.error` report the bounds. Moments that cannot certify 1e-8 at 52 fractional bits are repeated at 58 and 64. A negative exchangeable correlation no longer fails (square roots of negative weights).
- `ds.vert.lmer` returns only certified fits, random intercepts and slopes, ML and REML: the score of the profiled criterion over its curvature bounds the distance to the exact minimiser, with the criterion bounded on a complex ball around the returned relative factor (the change of V = I + ZLL'Z' is relative, since L'R_gL <= I), Cauchy's estimates for the third derivative and the Hessian's data error, and complex steps on the released moments for the score's. `coef.error`, `se.error` and `logLik.error` report the bounds. Grouped moments now start at 52 fractional bits (36 before) and refine to 58 and 64 when needed.

# dsVert 2 three-owner survival and binomial lasso, cloglog survival (development)

- `ds.vert.survglm` and the binomial `ds.vert.lasso` run with three owners on the three-owner protected-row passes (survival always through the joint admission of its period counts); one-pass checks at R's solution in `tests/catalogue-row3-survival.R` and `tests/catalogue-row3-lasso.R`, full fits in `tests/catalogue-row3-fit.R`.
- `ds.vert.survglm(link = "cloglog")` fits `glm(event ~ factor(period) + terms, binomial("cloglog"))` on survSplit rows for two owners, with an absolute information-drift certificate. Logit survival certificates use the sharper Loewner-order standard-error bound.

# dsVert 2 multi-owner people matching (development)

- `ds.vert.align()` with three or more servers matches people with PSImple (AsiaCCS 2022): every server learns the people that all servers hold and nothing about smaller overlaps, and the analyst only their number, where the previous collector saw overlaps between other hospitals. Two servers keep the previous matching. A changed or replayed packet ends the alignment as an incident that the server's administrator clears. Matching is the slow step and runs once per cohort, since saved alignments are reused as before: at n = 10,000 it took 385-439 s and 1.78 GB relayed through DSLite with three servers and 798 s and 3.56 GB with four, about 17 and 34 GB at n = 100,000; server memory stays bounded for any number of servers (`tests/multi-owner-matching.R`, `tests/multi-owner-incident.R`, `tests/alignment-reuse.R`).

# dsVert 2 alignment reuse (development)

- A later `ds.vert.align()` on the same servers, tables and identifier columns in one R session reuses the sealed row orders of the last alignment, as `ds.vert.align(saved)` does: a fresh federation with fresh keys and no matching. A server whose identifier column changed, or another set of servers, matches people again. At n = 100,000 a repeat fit saves about 70 s and 68 MB with two owners and 135 s and 149 MB with three (`tests/alignment-reuse.R`).

# dsVert 2 multi-owner joint admission (development)

- With three or more owners, Gaussian and Poisson models (`ds.vert.glm`, and `ds.vert.cor`, `ds.vert.pca`, ridge and lasso on them) accept subsets, missing values (na.omit, na.exclude) and zero weights at any owner: the joint cohort is admitted on the keyed chain before any model share, and a refusal names the rule (`Joint model refused: nfilter.tab`). When every owner states a complete cohort, the complete aligned stage runs without admission. Logistic and the families built on it keep the complete aligned cohort for now; tables spanning three owners stay refused. Compared with plain R in `tests/multi-owner-admission.R`.

# dsVert 2 tables across owners gated (development)

- `ds.vert.table` and the tests built on it (`ds.vert.chisq.test`, `ds.vert.fisher.test`, `ds.vert.mantelhaen.test`, `ds.vert.epi2x2`, `ds.vert.standardize`) refuse a table whose variables span owners before any count is formed: tables across hospitals wait for the protected comparison that keeps small cells hidden. One-owner tables are unchanged.

# dsVert 2 three owners (development; incomplete)

- With three or more owners, weighted, offset, cross-owner interaction and total products run on the keyed chain (one local factor per owner and row, separate key parts) instead of being refused: weighted Gaussian and Poisson GLMs, inference on their fits, Gaussian GEE and the Poisson lasso work on the complete aligned cohort, compared with plain R in `tests/catalogue-three.R`. lmer already did.
- A table whose variables and subset sit at two owners runs between those two on the common aligned cohort; counts spanning three owners are refused until a multi-owner admission lane is specified.
- Still refused across three owners: private cohorts (subsets, missing values) and the separable-link families (logistic, negative binomial, ordinal, IPW, discrete-time survival, binomial lasso), which need the three-owner protected-row producer.

# dsVert 2 catalogue A, phases 2 to 4 and phase-1 options (development)

- Add `ds.vert.table(x, y, z, data, subset)` and, on its released counts, `ds.vert.chisq.test`, `ds.vert.fisher.test`, `ds.vert.mantelhaen.test`, `ds.vert.epi2x2` and `ds.vert.standardize(event, stratum, data, standard, method)`, shaped like the R functions. Cells across owners come from the masked joint counts of admission (independent masks per count): one admitted run per combination of the level side, whose owner restricts its eligibility while the other owner's level combinations are counted. Both owners refuse any cell between zero and nfilter.tab and any cohort below nfilter.subset before the new `table` action releases the counts.
- Add `anova()` for nested protected GLM fits (anova.glm's table with chi-squared or F tests), `ds.vert.confint` (confint.default), `ds.vert.wald` and `ds.vert.contrast` (z tests and a joint Wald test). They use only released coefficients, covariances, deviances and degrees of freedom.
- Add `ds.vert.geeglm(formula, gaussian, data, id, corstr)`: Gaussian GEE with independence or exchangeable working correlation and geepack's robust standard errors, scale and correlation estimators, from the design Gram, cluster sums (groups() refuses clusters below the disclosure thresholds) and per-cluster scores at the final coefficients. Complete aligned cohort; the GEE iteration is not certified.
- `ds.vert.lasso(family = binomial or poisson)` computes glmnet's default lambda path when `lambda` is omitted (`nlambda`, `lambda.min.ratio`, glmnet's stopping rules). Proximal steps compare penalty changes coordinate by coordinate, so decreases below the objective's rounding no longer stop a fit short of its certificate.
- Add `ds.vert.cv.lasso(formula, data, family, foldid, nfolds, ...)`: K-fold cross-validation as `cv.glmnet(..., foldid)` with the deviance measure; each fold's own path is interpolated at the full-data lambdas as predict.glmnet does and the held-out deviance is a protected sum. Binomial deviances are unclipped (cv.glmnet clips probabilities beyond 1e-5 of 0 or 1; flagged when the bands cannot exclude it).
- `ds.vert.ipw` gains `weights` (positive integer weights for both models: `glm(T ~ X, weights = w)` and `glm(outcome, weights = w * ipw)`) and `robust = TRUE` (HC0 sandwich of a Gaussian or Poisson outcome as `sandwich::sandwich`, the weights taken as given; `vcov(fit, type = "robust")`).

| Previous function | Current function |
| --- | --- |
| `ds.vert.chisq`, `ds.vert.fisher`, `ds.vert.chisq_cross` | Forward to `ds.vert.chisq.test(x, y, data)` and `ds.vert.fisher.test(x, y, data)` on the released joint table |
| `ds.vert.mantelhaen.test` and `ds.vert.epi2x2` as aliases of `ds.vertMantelHaenszel` and `ds.vertEpi2x2` | `ds.vert.mantelhaen.test(x, y, z, data)` and `ds.vert.epi2x2(...)` on the released joint table; a non-character `x` still reaches `ds.vertMantelHaenszel` |
| `ds.vert.lr`, former `ds.vert.confint`, `ds.vert.wald`, `ds.vert.contrast` wrappers | `anova(reduced, full)` (`ds.vert.lr` forwards), and the same names on protected fits |
| `ds.vert.gee(formula, data, precision, ...)` (refused: needed the new core) | `ds.vert.geeglm(formula, gaussian, data, id, corstr)`; `ds.vert.gee` forwards |
| `ds.vertLASSOCV` (an information criterion, not cross-validation) | `ds.vert.cv.lasso(formula, data, family, foldid, nfolds)` |

# dsVert 2 catalogue A (development; comparisons in progress)

- Add `ds.vert.ipw(outcome, treatment, data, family, estimand, stabilize, subset, na.action, control, datasources)`: a protected propensity logistic fit, weights formed inside the servers from its public coefficients (ATE, ATT, ATC, stabilized ATE) and the weighted gaussian, binomial or Poisson outcome, shaped like `glm(outcome, weights = w)` on the pooled rows. Both models share one admitted cohort. The propensity certificate is propagated into the outcome bounds; when it limits them, the propensity is refitted with a tighter certificate. A binomial outcome returns no AIC, because R rounds non-integer binomial weights in its AIC. Outcome standard errors are glm's model-based ones.
- Add `ds.vert.survglm(Surv(time, event) ~ terms, data, breaks, ...)`: discrete-time logistic survival, the model of `glm(event ~ factor(period) + terms, binomial)` on `survival::survSplit(..., cut = breaks)` rows, fitted without forming those rows. Coefficients, covariance, deviance, null deviance (with offsets), AIC and person-period degrees of freedom follow glm; weighted events and people at risk per period are returned.
- `ds.vert.lasso` gains `family = binomial()` and `poisson()`: glmnet's objective and standardization with an unpenalized intercept, proximal Newton steps on protected scores and information, and a certified KKT residual that bounds each lambda's coefficients within 1e-8. Results carry glmnet's `a0`, `beta`, `df`, `lambda`, `dev.ratio` and `nulldev`; supply `lambda`.
- The logistic fit accepts an optional tighter coefficient goal as a target (accepting the smallest radius reachable when more precision stops helping) and stops after repeated precision increases instead of looping.

| Previous function | Current function |
| --- | --- |
| `ds.vert.ipw(outcome_formula, propensity_formula, ..., precision)`, `ds.vertIPW(..., weights_column)` | `ds.vert.ipw(outcome, treatment, ...)`; weights are formed from the propensity fit, no server weight column |
| `ds.vert.cox(method = "discrete")`, `ds.vertCoxDiscreteNonDisclosive(J, bin_breaks)` | `ds.vert.survglm(Surv(time, event) ~ terms, breaks = ...)` |
| `ds.vert.lasso_iter(family = ...)` for binomial and Poisson | `ds.vert.lasso(..., family = ...)` |

- Add the two-owner negative-binomial score consumer on admitted separable factors, with full-Gram BFGS initialization, final information checks, theta and SE.theta. `ds.vert.glm.nb` follows the R counterpart's name; `ds.vert.nb` uses the same implementation. The former method selector is replaced by ordinary model arguments.
- Return expected beta covariance, conditional observed theta information, deviance, log-likelihood and AIC. The inherited numerical scope excludes some local floating-point arithmetic. See the server catalogue design note for the tight plain-R theta-information reference and the scenario register for completion status.

# dsVert 2 step 2g (development; incomplete)

- Avoid general string escaping for complete ASCII relay frames; retain R's literal encoder for all other strings and the existing strict server parser. Installed tests cover control characters, Unicode and large fragments.
- Preserve separate installed-package baseline, current and bounded-native-bonus measurements. The coefficient-total producer and its traffic floor are unchanged; the keyed chain, session-wide encrypted-column/key reuse and missing families remain unfinished.

# dsVert 2 step 2f (development; incomplete)

- Use a decreasing certified logistic score approximation budget and evaluate a potential converged point at the final budget before accepting it. Offset null models keep their full approximation accuracy.
- Use coarse local design-row norm bands in the logistic inference certificate, starting accumulation at 40 fractional bits with automatic refinement. Select information accuracy separately, refining only that approximation when its error is the limiting contribution. Preserve the final coefficient, SE and deviance acceptance checks.
- Bound uniform information-link error with the already available local Gram blocks in complete unweighted models. Keep entrywise quantization bounds and the existing weighted/joint fallback; the final certificate still decides whether precision or approximation must increase.
- Add benchmark accounting for DSI bytes, worker elapsed time, strict DSLite translation and pass metadata. These changes do not deliver the keyed chain, session-wide encrypted-column reuse or the missing likelihood families.

# dsVert 2 step 2d (development; incomplete)

- Extend complete-cohort Gram models to any owner roster through protected owner pairs. Joint filters and iterative products with three or more owners still require the separate-key chain.
- Reduce local relay framing calls, fan out common phases and replace rational allocation in the exact binary64 quantizer. These changes do not yet meet the cold-fit speed targets or provide encrypted-column reuse.
- Restore `ds.vert.mi` with the original local draw procedures, protected analysis fits and Rubin pooling. Its assign-only server operation respects the privacy level and removes temporary tables after each round. It does not implement pooled-data MICE.

- Add `ds.vert.lmer` for complete-cohort ML/REML with one grouping term and numeric random slopes; compare two and three owners with a tightly optimized lme4 reference. Other lmer options remain unfinished.

| Previous function | Current function |
| --- | --- |
| `ds.vertMI` | `ds.vert.mi`; model controls use `control` |
| `ds.vertLMM`, `ds.vertLMM.k3`, `ds.vert.lmm` | `ds.vert.lmer`; random effects use the formula |

# dsVert 2 step 2c (development; outside review pending)

- Connect Gaussian GLM, correlation, PCA, ridge and Gaussian lasso to protected Gram moments; add resident score-only Poisson and binary logistic fits with final information.
- Add masked native joint counts, bilateral disclosure decisions and grants checked before model shares. Keep counts server-side and bind expressions, roles, weights, subsets and missing-value action to the plan.
- Support joint complete cases, local subset conjunctions, factor-level dropping and zero weights in the implemented producers. Likelihood constants inherit the resident cohort.
- Keep immutable released-moment reuse, streamed keys, cost-selected reply packing, exact norm checks, exact CRT decoding and full binary64 coefficient transport.
- Derive score/information products by row block from resident bases and link factors. Refine logistic factor proposals with MPFR residual corrections under the unchanged uniform acceptance test.
- Record traffic and installed-code benchmark/reference results. Analytic logistic and protected-arithmetic bounds do not yet constitute a whole-fit floating-point proof.
- Joint numeric-to-binary classification and base-R Gaussian AIC with zero weights need further protocol specification. Grouped binomial responses, cross-owner iterative interactions, full R option parity and output tiling remain unfinished. See inst/docs/scenarios.md in dsVert and the step-2c report.

# dsVert 2 step 2 (preparation; federated fits still unavailable)

- Add internal numerical consumers of already released centered moments for
  Gaussian fits, correlation, PCA, ridge and Gaussian lasso. The same moments
  support subsequent column subsets without recomputing them.
- Compare with plain R, including weights, offsets, factors, interactions,
  missing-row selection, scaling, penalty optimality and 1,000 Gaussian seeds.
- No protected cross-sum protocol or new server release is enabled. The two
  requested cryptographic protections still require a complete construction;
  numerical parity alone does not close that prerequisite.

# dsVert 2 step 1 (development)

- Service-native lazy keys; only public keys reach R and the analyst.
- `dsvert.trusted` is a decoded, session-pinned local list. Every server decides for itself.
- Signed fresh hellos and plan-bound authenticated messages precede unpadded matching.
- `ds.vert.align(data, id)` returns sealed row orders for saveRDS/readRDS reuse.
- Padded matching, its journal, source-registration policy and size probes are removed.
- Old fitting transport is unavailable pending the new core. Descriptive and same-owner table statistics use the new alignment.
- Client export migration: see NEWS-step1-migration.md in dsVertClient.

# dsVertClient 1.4.2.9002 (development; migration in progress)

- Use resident Gram shares for Gaussian normal equations and independent Gram
  pair sessions. Grouped-model sessions retain their existing representation
  until their subsequent shared-product consumers support handles.

- Batch independent two-party GLM input, predictor and gradient phases through
  the asynchronous DSI fan-out wrapper.
- Add bounded federation matrix instrumentation with persistent phase, byte
  and DataSHIELD cycle events, including externally interrupted runs.
- Use dsBase disclosure settings for aggregate releases: `nfilter.tab`,
  `nfilter.glm`, `nfilter.subset` and their `default.nfilter.*` fallbacks.
- The former statistical-protection options no longer exist. Historical
  service state is deleted at package startup. Installation and package loading
  do not generate persistent secrets; custodians provision signing identities.
- Restore client-driven fitting with guarded sufficient statistics, scores,
  information matrices and deviance. Row-level values remain server-side.
- Add a persistent, authenticated runtime channel with bounded binary frames.
  Upgrade client, server and all peer runtimes together; runtime API is 2.0.0.
- Add analytic expected-information computation for canonical two-party GLMs
  and joint beta/dispersion updates for negative-binomial regression.
- Optimizers stop at convergence; fixed iteration schedule options no longer exist.
- This development snapshot has incomplete family and release-boundary
  validation. Consult the implementation report before deployment.

<!-- historical-release-notes -->

# dsVertClient 1.4.2.9001 (development; migration incomplete)

- Add a strict internal reader for final model summaries. It validates family,
  coefficient names, covariance/SE consistency and convergence, rejects unknown
  result fields and strips arbitrary attributes. It does not activate a fit route.
- Advisory disclosure checks use dsBase's nfilter names/defaults; remove client
  diagnostic bypasses. Each server still must independently enforce admission.
- Add reproducible plaintext reference fixtures and R profiles for twelve
  model families. They are labelled as references, not MPC parity results.

Migration status: the planned major release removes DP and returns exact final
model results. The DP APIs and artifact routes are still present in this
version; the final-only server optimizer and authenticated joint-dimension
admission are unfinished. No deprecated compatibility layer has been introduced
as a substitute for the requested removal.

# dsVertClient 1.4.2

* Admit authenticated cross-owner Gaussian correlation and PCA, including
  certificate-only offline inputs and explicit `ds.vertDPCor(artifact_family =
  "gaussian_models")`. Pairwise remains the default. Freeze the public anchor
  at registration; return loadings, eigenvalues and variance, never scores.
* Correct cross-only quantization validation and owner-qualified duplicate
  physical names. Canonicalize v2 Gaussian workload references to the existing
  server schema keys before hashing, fixing client schema-binding parity.
  Registration retains the existing exact canonical-label contract.
  Preserve existing valid artifacts, identities and same-owner outputs.
* Fix the production cross-owner Gaussian Synopsis path affected in 1.4.1:
  authenticate its dedicated computation session with Synopsis PREPARE before
  exact-MPC transport binding, avoiding an incorrect legacy-policy fallback.
  Preserve pin, signature and provenance checks, sticky release identities and
  native runtime bytes; this authorization adds no privacy release.
* Restore the signed authorization dependency closure when reconstructing a
  Gaussian Synopsis certificate for validation. The omission also affected
  current same-owner certificates in 1.4.1. Rebuild from the signed federation
  evidence and retain full signature/epoch validation; certificate bytes and
  release identities are unchanged.
* Export NB, LASSO, multinomial and ordinal grid adapters; add authenticated
  embedded-contract dispatch to safe NB/categorical front doors and explicit
  signed LASSO extension contracts. Accept current cross Gaussian certificates
  in Gaussian LASSO and mechanism inference helpers.
* Correct registry and documentation. Keep Cox/LMM/GLMM/GEE cross entry points
  explicit because their front-door controls describe additional estimands.
* Coordinate with dsVert 1.4.2 metadata/fixture updates; retain 1.4.1 provenance
  capabilities, existing protocol identities and unchanged native runtime.

* Targeted validation passes 8,671 client and 6,382 server assertions (one optional
  Cox harness skip); same-owner golden and fixed signed bytes remain identical.
  Real separate-process DSLite K2 Cor/PCA, exact replay, offline zero-DSI
  conversion and binomial/Poisson LASSO pass after the lifecycle fixes. Poisson's
  earlier interruption was the external campaign budget, not a deployment
  timeout. A mixed-pair K3 Cor/PCA run (three owners, four variables, n=64,
  epsilon 8) passed in one maintainer-approved extended run: Cor 3,378.7 s,
  PCA 2.6 s. Its runtime is dominated by 17 serial exact-GC multiplication
  operations under the 64-element chunk cap; the earlier 900-second attempt had
  stopped at that cap without error. Optional K5 was not attempted. See
  `inst/validation/v1.4.2/RESULTS.md` for campaign budgets, timings and limits.

Public family inventory (limits are part of the release contract):

| Public method family (aliases share the stated route) | Public cross-owner entry point in 1.4.2 | Estimand and limits | Remaining same-owner scope and reason |
|---|---|---|---|
| Identity and alignment | `ds.getIdentityPks`, `ds.psiAlign`, `ds.isPsiAligned` | Pinned private record alignment across K peers; no public intersection size | None; alignment is not a statistical release |
| Status, planning, calibration and certificates | `ds.vertSecurityStatus`, `ds.vertMethodStatus`, `ds.vertNumericPreflight`, `ds.vertDPStatus`, `ds.vertDPCapsulePlan`, `ds.vertDPCalibrate`, `ds.validateDPGaussianCertificate` | Public contracts, utility planning and authenticated artifact checks; readiness is route-specific | `ds.validateDPLMMCertificate` validates the existing same-owner LMM certificate; cross LMM uses its own grid validation |
| Count | `ds.vertDPCount` | One signed aligned-cohort count artifact; distinct artifacts compose | No multivariate estimand |
| Frequency and frequency inference | `ds.vertDPFrequency`, `ds.vertDPFrequencyInference` | One explicit source owner, two noise authorities, other peers sign; fixed categorical domain | One variable naturally has one owner; not a joint-table producer |
| Description, moments, quantiles and medians | `ds.vertDesc`, `ds.vertDPMeanVar`, `ds.vertDPDescribe`, `ds.vertDPQuantile`, `ds.vertDPMedian` | Bounded per-column summaries across an aligned federation; quantiles are release-only fixed-bin post-processing | Each described column is owned locally; no extra cross moments are inferred |
| Correlation | `ds.vertCor`, `ds.vertDPCor(artifact_family="gaussian_models")`, `ds.vert.cor` | All pairs from one authenticated intercept-containing Gaussian Synopsis; full registered-set complete cases, fixed anchor, bounded quantized Pearson correlation | Default `ds.vertDPCor` pairwise-complete artifact remains same-owner; no cross pairwise producer |
| PCA | `ds.vertPCA`, `ds.vert.pca` | PSD-projected Gaussian correlation eigenvalues, loadings and variance; offline current certificates accepted | Pairwise artifacts rejected; individual scores are never released |
| Gaussian regression | `ds.vertDPGaussian`, `ds.vertGLM(family="gaussian", dp_analysis_id=...)` | Bounded normalized complete-case Gaussian moments; explicit ridge if required | Existing same-owner artifacts retained; no sampling inference |
| Binomial / Poisson GLM | `ds.vertGLM(..., analysis_id=...)` | Authenticated finite signed coefficient grid; fixed bounded design | Completed formal-certificate reader retained; fresh formal/legacy iterative routes remain sealed |
| Gaussian mechanism inference | `ds.vertConfint`, `ds.vertContrast`, `ds.vertWald`, `ds.vertLR`, `type="mechanism"` | Gaussian fits with current same- or cross-owner certificates; simultaneous mechanism regions, including nested RSS reduction | No new sampling covariance, p-values or population-inference claim; LR is not a likelihood-ratio test |
| Gaussian LASSO | `ds.vertLASSO`, `ds.vertLASSO1Step`, `ds.vertLASSOProximal`, `ds.vertLASSOCV`; Gaussian `ds.vertLASSOIter` | Deterministic Gaussian L1 path/KKT and pseudo-information-criterion selection from validated current cross Gaussian provenance | Historical same-owner inputs retained; historic cross capsules rejected; CV name is not cross-validation |
| Binomial / Poisson LASSO | `dp_lasso_grid`; `ds.vertLASSOIter(..., cross_contract=..., base_contract=...)` | Signed finite candidate and lambda grid over an authenticated base contract | Existing same-owner `analysis_id` path retained; no unrestricted optimizer; Poisson live-connector evidence is not claimed by unit tests |
| Negative binomial | `dp_nb_grid`; safe `ds.vertNB`, `ds.vertNBFullRegTheta`, `ds.vert.nb` with `analysis_id` | Bounded NB2 beta/theta grid with complete negative log-PMF, signed by source owners | Intercept-only Frequency method-of-moments retained; historical disclosive NB body is internal and never dispatched |
| Multinomial | `dp_multinomial_grid`; `ds.vertMultinom`, `ds.vertMultinomJoint`, `ds.vertMultinomJointNewton` with `analysis_id` | Signed finite additive softmax grid with fixed outcome levels | Intercept-only Frequency path retained; no transformed predictors or unconstrained optimization |
| Ordinal | `dp_ordinal_grid`; `ds.vertOrdinal`, `ds.vert.ordinal` with `analysis_id` | Signed finite proportional-odds coefficient/threshold grid, exact declared clinical order | Intercept-only Frequency path retained; no unconstrained optimization |
| Cox PH | `dp_cox_grid` | Signed finite Breslow coefficient grid within admitted capacity; no standard errors or baseline hazard | `ds.vertCox`, profile and aliases retain same-owner grid/completed-certificate routes; their risk-set controls do not map transparently to the cross contract |
| Discrete hazard | `ds.vertCoxDiscreteNonDisclosive`, `ds.vert.cox(method="discrete")` read a compatible completed certificate | Fixed pooled-logistic time-grid certificate; no fresh person-period computation | No new cross-owner producer; this is not Cox PH |
| Linear mixed models | `dp_lmm_grid` | Signed finite cross-owner random-intercept ML grid | `ds.vertDPLMM`, `ds.vertLMM`, `ds.vertLMM.k3` and aliases retain same-owner moments, ML/REML and random-slope scopes; different contracts prevent implicit dispatch |
| Generalized linear mixed models | `dp_glmm_grid` | Signed binomial/Poisson random-intercept finite grid with fixed quadrature | `ds.vertGLMM` and aliases retain same-owner moments and random-slope grids; different estimands/controls prevent implicit dispatch |
| GEE | `dp_gee_grid` | Signed binomial/Poisson finite grid with fixed working correlation; evaluated independence lane; no sandwich covariance | `ds.vertGEE` retains Gaussian exchangeable/AR(1), robust-independence and completed-certificate scopes; those require different covariance contracts |
| Contingency, chi-square and Fisher | `ds.vertDPContingency`, `ds.vertChisq`, `ds.vertChisqCross`, `ds.vertFisher` | Signed cross-owner categorical pair; concordant-unit estimand, mechanism-aware/plugin inference | No classical exact-test claim for a noisy confidential table |
| DP epidemiology, diagnosis, ROC and standardization | `ds.vertDPEpi2x2*`, `ds.vertDPPrevalenceRatio*`, `ds.vertDPMantelHaenszel`, `ds.vertDPDiagnostic2x2*`, `ds.vertDPROC`, `ds.vertDPDirectStandardization*`, `ds.vertDPIndirectStandardization*`, `ds.vertDPCausalStandardization*` | Post-processing of a compatible authenticated cross table and fixed public mappings/weights | A stratum or combined arm must be one registered categorical column; no new cross multiway producer; scientific sampling/causal assumptions remain external |
| IPW | `ds.vertIPW`, `ds.vert.ipw` using a signed cross contingency table | Binary intercept-only or one categorical saturated-stratum IPW/g-formula identities; no released individual weights | Stratum+treatment must already form one registered arm column; arbitrary propensity models unavailable |
| Multiple imputation | No current cross-owner producer for the supported MI contract | `ds.vertMI`, `ds.vert.mi`: categorical MCAR marginal, joint-pair or conditional-star completion summaries | Same-owner only: cross categorical exclusion semantics do not meet MI's strict missingness contract; chained/continuous MI and Rubin inference unavailable |
| Survival curves and contrasts | No cross-owner survival Synopsis producer | `ds.vertDPSurvival`, Kaplan–Meier, Nelson–Aalen, cumulative incidence, RMST/RMTL, survival/RMST contrasts, log-rank and survival quantile/median post-processors | Time/event/entry inputs must share an owner; the existing producer rejects split ownership |
| Epidemiology from supplied aggregates | `ds.vertEpi2x2`, `ds.vertMantelHaenszel`, `ds.vertDirectStandardization`, `ds.vertIndirectStandardization` | Client-only calculations on already-authorized tables, regardless of upstream ownership | Arbitrary matrices carry no DataSHIELD provenance; these helpers do not acquire cross data or establish a DP claim |

# dsVertClient 1.4.1

* Address the public content-equality channel in Count, Frequency and Synopsis
  identified in isglobal-brge/dsVert#25 with the coordinated dsVert 1.4.1
  provenance protocol. Validate complete signed authorization epoch vectors,
  Synopsis dependency closures, provenance commitments and stable receipts.
* Reject mixed server/client provenance protocols before private
  materialization. Existing analyst function arguments and sampler calibration
  are unchanged; session signatures remain operational evidence.
* Legacy generic aligned imports require one custodian migration before use:
  `dsVert::dsvertAuthorizeSource(data = aligned, descriptor = getOption("dsvert.dp.datasets")$aligned, event_id = "migration-1.4.1", kind = "dataset", patient_column = "id")`.
  The approved descriptor must match the frame. Registered sources and answers
  remain frozen until explicit reauthorization; see the provenance workflow.

# dsVertClient 1.4.0

* Run the seven-family statistical battery against the active production Go
  sampler by default, using its actual signed-plan parameters and implementation
  allowance. Keep `--ideal-sampler` for comparison and write synthetic replay
  inputs, peer seeds and released coordinates with every new result.
* Accept the v4 unbounded exact discrete-Laplace fallback and zero mechanism
  delta under ideal independent bits, with keyed replay under the documented
  pseudorandomness assumption. Validate its positive representability/wrap
  certificate separately from privacy delta; retain v3 artifact readers.
* Read the exact v4 plan's rational rate for accuracy calculations and preserve
  the fixed signed Ring128 decoding and public clamp after modular addition.

# dsVertClient 1.3.0

* Provide cross-owner finite signed-grid DP release paths for Gaussian linear
  (`gaussian`), logistic (`binomial`) and Poisson GLMs, and the ten extension
  families: `nb`, `lasso`, `multinomial`, `ordinal`, `lmm`, `binomial_glmm`,
  `poisson_glmm`, `binomial_gee`, `poisson_gee` and `cox`. The GEE fixed-rho
  lane uses signed analyst-specified working correlation; Cox retains its
  admitted Breslow scope.

* Combine two-authority joint DP noise with a deterministic discrete-Laplace
  fallback when the certified discrete-Gaussian support does not admit the
  public plan. Signed bounds, integer arithmetic and privacy parameters bind
  the complete release workload.

* Preserve sticky byte-identical replay and restart/resume replay identity
  through authenticated durable release state and family-bound transport.

* Include oracle-bitwise validation against the independent Go oracle, with
  cold replay, interruption/recovery and tamper checks for the signed release
  paths.


* Corrected the same-owner NB2 grid loss oracle and signed caps to include
  `y * log(theta + mu)`. The client now requires
  `negative_binomial_grid_v2` and
  `bounded-negative-binomial-likelihood-grid-v2`, with recalculated lattice
  maxima and DP sensitivities. Defective v1 releases are sealed historical
  artifacts and are rejected rather than migrated or relabelled. See
  `inst/docs/negative_binomial_grid_v2.md` for the sensitivity derivation.

# dsVertClient 1.2.1

### Fixes

* `ds.vertGEE()`'s Gaussian exchangeable adapter no longer refuses a released
  random-intercept artifact whose noise-floored residual variance places the
  derived intra-cluster correlation on the closed boundary `alpha = 1`, where
  the exchangeable working model is singular. The working correlation is now
  projected into the open interval (ceiling `1 - 2^-16`) and the projection is
  disclosed through the new `working_correlation_raw` and
  `working_correlation_clamped` result fields. The projection is deterministic
  client-side post-processing of already-released values and costs no privacy;
  non-finite or out-of-range derived correlations are still refused. Found by
  the run-at-pin validation campaign (random-intercept LMM Rock E2E block,
  K = 2).

* The Rock E2E Poisson random-intercept negative-path assertion now routes its
  mismatched `random_slopes` request through the fixture dispatch, as the
  random-slope blocks already did, so the artifact-mismatch guard is reached
  deterministically instead of the transport-security guard firing first
  against the synthetic test connections. Test-only change; the release path
  always failed closed. Found by the same campaign.

# dsVertClient 1.2.0

### Estimators

* `ds.vertLASSOIter()` admits its Gaussian variant when an explicit
  `dp_analysis_id` selects a matching signed same-owner Gaussian Synopsis,
  and binomial/Poisson finite paths when `analysis_id` selects a matching
  signed candidate-path artifact. The latter release bounded likelihoods for
  every signed beta/lambda candidate and accept only exact signed lambda
  levels; neither route falls back to the retired score-MPC optimiser.

* `ds.vertDPFrequency()` now uses the canonical fixed-domain sticky Frequency
  protocol rather than the biomedical capsule. It requires an explicit source
  owner, compiles one signed contract across K peers, executes only on the
  source and one pinned secondary noise authority, and returns one authenticated
  Ring128 release. Confidence-specific mechanism and sampling regions are O(d)
  client post-processing and make no further server call or privacy release.
* `ds.vertLMM` now dispatches on K internally (K=2 exact closed-form, K>=3
  variance-ratio profile), matching every other method; it previously used only
  the first peer at K>=3, silently producing an incomplete fit. `ds.vertLMM.k3`
  is retained as a deprecated passthrough, and the `ds.vert.lmm` alias forwards
  to `ds.vertLMM` for every K.
* Gaussian K=2 GLM is solved in one exact Gram step instead of the iterative
  L-BFGS loop (~11x faster, exact); `options(dsvert.gaussian_oneshot = FALSE)`
  restores the loop.

### Security

* Expected cold misses for the joint-DP allocation, result and release replay
  phases now cross DSI under one fixed `phase_not_ready` tag. The client
  reconstructs a non-retryable sanitized condition and advances a prerequisite
  phase only when every relevant failure carries that tag; mixed, untyped,
  poisoned, capacity and deadline failures remain terminal. A fetched tagged
  async result is terminal and consumed, so Opal or Armadillo sessions are not
  poisoned merely because a replay phase has not yet been committed.

* `ds.vertDPStatus()` now accepts only joint-DP capsule status v5 and prints the
  fixed per-capsule parameters, lifetime maximum, burned reservations,
  publications and remaining distinct-capsule units. Exact validation requires
  `N * epsilon <= 8` and `N * delta < 1`, so a vacuous delta state is rejected
  rather than warned about. `ds.vertSecurityStatus()` does not reinterpret
  exhaustion as consortium unreadiness. New capsule reservation is an
  operation/history gate, while `request_limit` is false and exact replay of
  the same capsule/release instance remains unlimited post-processing.

* Capsule-backed public DP results carry `dsvert-capsule-security-claim-v3`.
  The independent `ds.vertDPCount()` route instead returns one canonical
  current-snapshot artifact with per-artifact epsilon/delta, identity-seeded
  sticky replay, no lifetime accountant and no finite global composition
  claim; fixed-cohort Count is exact public K-consensus with zero sensitivity.
  The capsule claim binds the
  exact field
  `authenticated_history_retention_assumption=at_least_one_noncolluding_designated_noise_peer_retains_and_uses_complete_authenticated_monotonic_history`
  and
  `privacy_accountant_namespace_assumption=one_stable_unique_namespace_across_domain_cohort_policy_pinset_and_ledger_reconfiguration_per_protected_privacy_universe`.
  The namespace condition is a custodial deployment assumption, not client or
  server enforcement and not automatic accounting migration. The claim states
  explicitly that simultaneous rollback of both designated histories is not
  protected without an external linearizable CAS. The client recognizes the
  fixed, non-retryable,
  detail-free `[dsvert_dp_lifetime_budget_exhausted:v1]` condition and never
  treats it as a reason to issue another release attempt. The token is an
  opaque terminal union of global `N` exhaustion and a requested capsule whose
  irrevocable instance claim/publication binding prevents the exact instance
  from safely continuing or replaying; it does not imply
  `remaining_distinct_capsules == 0`, and separate tokens would reveal state.

* Froze the biomedical vector ABI as a pre-release baseline: signed PREPARE
  receipts are v6; signed START, RESULT, RELEASE and ACK receipts are v5; the
  authenticated STORE schema is v6; the claim row and authenticated claim-set
  state are `dsvert-joint-dp-vector-instance-claim-v1` and
  `dsvert-joint-dp-vector-instance-claim-state-v1`; replay is v4. Every signed
  receipt and replay response must attest exactly `history_gate=TRUE`,
  `request_limit=FALSE`, and `operation_limit=TRUE`. Neither package migrates or
  re-signs legacy v4/v5 stores automatically: rollout requires empty DP capsule
  state or a future audited offline migration, and legacy state fails closed.
  Earlier Opal deployments had `POLICY_READY=FALSE`, published no DP capsules,
  and used ephemeral local K-site state.
  Exact COMMIT/RELEASE and sticky replay in a live session are O(1). A cold
  end-to-end reconstruction after restart instead returns through
  AllocationProof and audits the complete O(N) allocator journal before the
  proof; it still consumes no lifetime unit, noise draw or protected data.
  The baseline also fixes `dsvert-joint-dp-control-v3` and
  `dsvert-joint-dp-capsule-identity-v3`, both binding the lifetime fields and
  biomedical workload v7. Their v2 artifacts are legacy, receive no automatic
  migration or re-signing, and fail closed; rollout requires empty DP capsule
  state or a future audited offline migration.

* The client now accepts only the v7 biomedical workload lifecycle contract:
  the signed manifest must bind every included coordinate to the registered
  secret-sharing, encrypted transport, joint sampler, confidential finalizer
  and durable replay path. It rejects missing, downgraded or internally
  contradictory lifecycle attestations before source transport. This does not
  assert that a live Opal or Armadillo deployment has executed successfully;
  connector availability remains a runtime preflight. Raw source tickets and
  ciphertext envelopes remain explicitly non-releasable.

* Repeated capsule consumers now keep a four-entry, 64 MiB in-process LRU of
  validated public DP vectors. Every call still refreshes pinned status and
  rebuilds the authoritative manifest; the cache key also binds its
  `manifest_sha256` and `capsule_id`, so a changed snapshot or workload cannot
  serve stale numbers. Hits omit only source sharing, sampling and vector
  replay. Connection handles and failures are never retained, and eviction
  cannot gate an operation or reroll sticky noise.

* Large capsule sources now relay consecutive authenticated encrypted chunks in
  a byte-bounded window over the existing DSI methods. The outer
  chunk and acknowledgement framing is not independently signed; every inner
  ticket/summary wrapper, ciphertext envelope and acknowledgement retains its
  existing signature and complete binding. A legacy scalar ticket is
  obtained first; capability negotiation is public and synchronous, and the
  client uses a window only after both designated recipients and every source
  owner attest the adaptive v2 contract. Within one synchronized DSV1 package
  generation, the adaptive v1 negotiation remains byte-exact and enforces its
  original 768 KiB/1 MiB caps; peers without adaptive v2 use the scalar route
  after a terminal application rejection, without poisoning an Armadillo
  session. DSV1 is a deliberate lockstep wire change, so client and server
  packages must be upgraded together; a mixed package generation fails at the
  first framed, data-free manifest phase before protected data access. A
  safe staged rollout is server-first with release traffic paused: deploy,
  reconcile and attest every server, verify the data-free framing boundary,
  and only then deploy the paired client. The intermediate mixed state is
  deliberate fail-closed downtime, not backward compatibility. A
  transport failure whose post-`execute`
  state cannot be proven terminal marks the affected authenticated handles
  unusable and requires fresh login connections rather than issuing a scalar
  request against an ambiguous singleton result lifecycle. This
  reduces DSI round trips while leaving ciphertexts, DP distribution and the
  no-request-quota contract unchanged.

* Capsule-source windows now derive their effective width from three separate
  public limits: the source node's data-free response probe, each designated
  recipient's independently observed request/expression geometry, and fixed
  8 MiB application caps with explicit response and framing headroom. The v1
  request probe remains byte-identical; an optional response-padding extension
  contains no protected data or protocol state. HTTP 413 descends only the
  public candidate ladder, reconnects re-probe the exact session handle, and
  an ambiguous singleton-result lifecycle poisons that handle. A server that
  lacks the extension within that synchronized DSV1 generation, or advertises
  the signed adaptive v1 768 KiB capability, uses the byte-identical scalar
  route. At one million coordinates, the
  committed data-free benchmark records `W=8` reducing source data phases from
  492 to 64 for two sources, 738 to 96 for three, and 1,230 to 160 for five;
  inner signed artifacts and their hashes are unchanged.

* Server-side capsule-source admission now accounts for the authenticated
  receipt retained for every source-by-chunk pair. The public capacity bound
  therefore scales with consortium size and applies byte backpressure before
  mutation. Recipient key/ticket rows receive a separate atomic reservation,
  with idempotent replay, authenticated migration and compaction release. Both
  bounds remain independent of the number of questions, sessions or releases.

* Remote-surface readiness now uses one connector-neutral custodian token over
  the exact alias-free dsVert method map. Opal stores it in the reconciled
  server profile; Armadillo/Rock may receive the same token only through the
  server/container environment after a native administrative inventory check.
  The client sends only the zero-argument profile query and cannot inject an
  option, environment value or attestation. Missing, malformed, conflicting or
  stale server assertions fail closed; no installed package auto-attests.

* Opal provisioning now uses a disabled, restricted, non-default `dsvert`
  profile; removes the complete prior aggregate/assign inventory; registers
  and re-verifies exactly the staged server tarball's alias-free allowlist; and
  stores its deterministic surface attestation before enablement. TLS
  verification and administrator/runner separation are mandatory. Provisioning
  resolves and validates the profile's actual Rock cluster, installs the server
  tarball's declared imports through the custodian-configured repository, and
  verifies package removal/installation against Rock inventory rather than an
  empty HTTP 200 response; a valid zero-row ACL inventory is handled explicitly.
  The runner
  receives only profile use plus Opal's DataSHIELD-capable dictionary/summary
  table permission, never individual-value, edit or administrative access.
  `ds.vertSecurityStatus()` cannot report ready when any server's custodian
  attestation is missing or stale, even if the joint-DP handshake succeeds.
  Its typed route map now separates biomedical joint-DP surface eligibility
  from runtime policy/consortium readiness and reports formal GLM and Cox as
  not ready, preventing the legacy eligibility flag from being read as a
  blanket model-readiness claim.

* Release evidence now distinguishes topology coverage from connector
  execution. `K=2`, `K=3` and `K=5` for the promoted Count and PSI routes,
  and for provisional capsule routes, denote
  unit, adversarial and isolated-process/DSLite coverage unless a current live
  harness artifact is cited explicitly. Analytical calls are constructed
  through DSI; Opal method reconciliation and Armadillo TLS/session inspection
  are deployment and lifecycle safeguards, not analytical protocol
  dependencies. Local S4/httpuv Armadillo smoke and cached Opal results are not
  current-artifact live E2E claims; artifact-exact Opal and Armadillo/Rock
  smoke remains a release gate.

* Removed the `allow_unattested_numeric` compatibility route from
  `ds.vertGLM()` and `ds.vertNumericPreflight()`. GLM now authenticates and
  validates every custodian numeric policy before schema discovery, row-count
  access, alignment inspection, or MPC setup; options and environment
  variables cannot restore an unattested certificate.

* `ds.vertSecurityStatus()` now accepts only the server's versioned single
  `disclosure_safe` profile and its joint-capsule readiness handshake. The
  former mode selector and `require_strict_ready` terminology were removed;
  `require_ready` controls only whether an unavailable consortium dependency
  is returned as status or raised as an error, never whether exact methods are
  enabled.

* Made `ds.vertDPCalibrate()` an honest client-only utility preview: both
  Laplace and fixed-work dyadic discrete-Gaussian backends are recognised as
  deployed, while the exact signed server plan remains the sole mechanism
  selection authority. Its retired `decay`, `release_indices`,
  `composition_partitions`, `total_epsilon` and `total_delta` arguments were
  removed so the public API cannot imply a request quota or let the analyst
  select the server-owned lifetime bound.

* The two remaining internal consumers of legacy correlation statistics are
  closed. Binomial/Poisson `ds.vertLASSOIter()` uses an explicit signed finite
  candidate path and never reads legacy correlation statistics; its retired
  score route remains typed-unavailable. Multinomial slope models require
  `multinomial_design_grams`. Neither route substitutes `ds.vertCor`, pairwise
  statistics, or same-owner local moments whose clipping, mask, snapshot,
  scaling and design order are not bound to the score MPC.

* Joint-DP status and release-instance validation now include each designated
  peer's independent public release domain. Normal retries remain
  byte-identical; surviving authenticated release receipts and chunks restore
  missing domain metadata and replay the original vector without another
  sampler execution. PREPARE candidates may coexist, but the first valid START
  at each designated peer atomically and irrevocably claims one instance before
  local staged-source access or sampling. A release domain may select another
  candidate only before that claim. Afterwards only the claimed instance may
  progress, restore or replay. Matching bilateral receipts prevent split
  sibling claims from becoming a release. Once a capsule has one public release
  instance, irrecoverable loss must restore and replay that exact instance or
  fail closed; a fresh domain can never resample or publish a second instance
  for the capsule.

* `DSMolgenisArmadillo` 3.0.2 HTTPS connections are now validated directly
  from their real S4 handle and need no dsVert attestation option or extra
  client input. Remote HTTP, global curl verification downgrades, and present
  but uninspectable `httr_config` values fail closed. The real connector's
  aggregate/poll/fetch/keepalive S4 lifecycle is covered by regression tests.
* An asynchronous DSI timeout no longer implies nonexistent job cancellation.
  Because DSI has no portable cancellation primitive, a connection with an
  unresolved job is marked unusable and the retry must use a fresh login
  connection; this prevents Armadillo's singleton last-result lifecycle from
  being associated with a later request. No implicit `dsDisconnect()` occurs.
* Immutable DSI frame/exchange calls now launch and poll through DSI's public
  job primitives, avoiding repeated deparsing of large expressions while
  preserving named fan-out, keepalive and fail-closed callbacks. A warmed,
  order-balanced four-pair DSLite replay/reconnect benchmark recorded 28.0%
  lower median wall time with byte-identical submissions and terminal hashes;
  this is local evidence rather than an Opal/Armadillo speed guarantee.
* Request-size negotiation reuses only a connector-profile probe-order hint and
  revalidates it after reconnect. The exactly measured DSLite 1.4.1 path starts
  at its portable ceiling, reducing cold public padding from five candidates
  (15.625 MiB) to one (0.625 MiB). Unknown versions continue through an
  extended ladder down to 16 KiB, and failure of every candidate now stops
  before any opaque payload instead of applying an unverified fallback. These
  public, stateless probes run synchronously so an oversized candidate rejected
  by a remote parser cannot leave an ambiguous async job that blocks descent;
  statistical and MPC phases retain named asynchronous fan-out.
* Per-site assignments now use DSI's expression-assignment API and require one
  success callback for every named site. Direct asynchronous aggregate polling
  has a monotonic availability deadline instead of an unbounded connector
  poll; an unresolved job poisons that authenticated session because DSI does
  not expose portable cancellation.
* Reciprocal exact-GC validity receipts now share one named DSI fan-out per
  multiplication chunk, removing one sequential round trip while retaining
  target-specific peer blobs and fail-closed partial-result handling.
* Exact-GC serializes each authenticated outbound envelope once and reuses the
  frozen JSON for every ambiguous DSI retry until acknowledgement, avoiding a
  payload-sized allocation and parse preparation on every polling cycle.
* The exact-GC client now accepts the server's certified dynamic Ring63--4096
  contract, including 1024/2048/4096-bit wire containers and the matching
  64/16/4/1 direct-multiplication chunk limits. Oversized circuit shapes still
  fail before transport; the former hard Ring512 client ceiling no longer
  disables the multiprecision fallback.
* Producer-spooled streaming no longer writes a second payload-sized file at
  the analyst. The recipient's complete hash and pinned signed receipt remain
  mandatory and producer-verified, reducing client disk from O(payload) to
  O(frame) and avoiding two payload lengths of redundant integrity I/O.
* Producer-spooled transfers now pipeline recipient commit of frame `i` with
  producer read of frame `i+1` in one named two-site DSI fan-out. A partial
  reply replays the identical pair and advances neither cursor, covering both
  lost-read and lost-store ACKs while reducing a healthy `F`-frame transfer
  from `2F + 1` transport phases to `F + 2`.

* Added the internal client relay for the provisional global-DP control plane.
  It verifies the complete K-peer policy, derives the exact two
  custodian-designated noise peers, verifies their Ed25519 receipts and safely
  retries only byte-identical durable control phases after a missing ACK. No
  statistical method is promoted and payload delivery remains unavailable.
* The relay now accepts only v2 joint-DP result receipts carrying an opaque
  server-keyed HMAC commitment. Enumerable v1 public payload hashes fail
  closed, and lost result acknowledgements replay the exact durable receipt.
* NB full-regression and LMM K>=3 flows register the identity-verified peer set
  so their recipient-pinned share seals hold across all K.

### Differentially private statistical validity

* Added `ds.vertDPPrevalenceRatio()` and
  `ds.vertDPPrevalenceRatioInference()` as strict zero-call cross-sectional
  naming views of the existing DP 2-by-2 epidemiology results. Exposed and
  prevalent orientations are mandatory; points, regions, coverage, DP
  provenance, number-needed boundaries and zero-cost metadata are inherited
  without recalculation or narrowing. The result records that study design is
  caller-declared and cannot be inferred from the released table.
* Added `ds.vertDPFrequency()` for a signed fixed-domain categorical marginal
  from the reusable sticky capsule and `ds.vertDPFrequencyInference()` for
  zero-call conservative population-proportion regions. The latter combines
  the simultaneous DP count-box event with Bonferroni exact
  Clopper--Pearson intervals, validates capsule/owner/domain provenance, and
  adds neither a server call nor another privacy release.
* Added `ds.vertDPEpi2x2Inference()`,
  `ds.vertDPDiagnostic2x2Inference()` and
  `ds.vertDPDirectStandardizationInference()` as zero-call post-processing
  that combines the signed simultaneous DP count-box event with conservative
  exact-binomial sampling regions. Empty integer mechanism boxes return the
  full parameter space instead of a misleading narrow interval.
* Added `ds.vertDPCausalStandardization()` and its inference companion for a
  saturated public-stratum g-formula over one already-authorised
  stratum-by-treatment-by-outcome DP table and fixed public target weights.
  The output states consistency, conditional exchangeability, positivity, no
  interference and mapping/target-population assumptions explicitly; it does
  not claim propensity estimation or double robustness. Exhaustive integer-box
  tests and the reproducible 1,000-replicate statistical harness cover its
  identities, mechanism regions and boundary states.
* Fixed-work discrete-Gaussian releases now support arbitrary requested
  confidence levels from the signed rational variance, vector total-variation
  allowance and finite support. The published signed 95% radius remains the
  exact authority at 0.95; higher-confidence requests can never return a
  smaller radius, and an exhausted tail-transfer allowance falls back to the
  unconditional signed support bound.
* Added `ds.vertMantelHaenszel()` for a common odds ratio and explicitly
  conditional classical MH inference from already-authorised stratified 2x2
  aggregates. Added `ds.vertDPMantelHaenszel()` as zero-call, zero-additional-
  privacy-cost post-processing of one fixed strata-by-four-cells capsule. Its
  simultaneous mechanism region is exhaustively box-validated, types finite,
  zero, infinite and non-estimable boundaries, and never reports a classical
  CMH p-value for DP-noised counts.

* `ds.vertDPContingency()` and `ds.vertChisqCross()` now use the signed
  cross-owner categorical capsule artifact. The client relays only pinned
  allocation proofs and opaque fixed-shape transport, then performs the same
  DP-aware chi-square or conditional 2-by-2 plug-in bootstrap from one sticky
  release. The legacy exact-table, one-hot discovery, and classical Fisher
  routes are no longer reachable from these APIs.

* Added `ds.vertDPQuantile()` and `ds.vertDPMedian()` as zero-cost,
  release-only post-processing of one validated `ds.vertDPDescribe` capsule.
  They return a fixed public bin and interval plus a simultaneous mechanism
  region; they do not claim an exact sample quantile or interpolate within a
  bin, and issue no DSI calls.
* Added `ds.vertDPIndirectStandardization()` for zero-cost SMR/SIR-style
  observed-to-expected post-processing of one authorised DP strata table and
  public expected rates. It returns simultaneous mechanism-noise regions and
  never substitutes a classical Garwood interval on noisy counts.
* Added `ds.vertDPIndirectStandardizationInference()` as a separate zero-call
  Poisson/Garwood inference companion. It envelopes the exact interval over
  the signed integer DP count box, combines sampling and mechanism failure by
  union bound, preserves source provenance, and returns `[0, Inf]` when the
  integer box is empty or the expected denominator may be zero. It draws no
  randomness, creates no release, and makes no p-value or causal claim.
* Added `ds.vertDPRMST()` as zero-cost client-side post-processing of one DP
  survival release. It integrates the left-continuous product-limit curve on
  the public grid and propagates the simultaneous mechanism band without
  presenting it as sampling inference or continuous-time grid accuracy.
* Added `ds.vertDPRMTL()` as the exact zero-call complement of that RMST over
  the public release interval. It uses
  `(tau - time_lower_bound) - RMST`, reverses the existing mechanism limits
  without recalibration, preserves release provenance, and makes no sampling
  or continuous-time grid claim.
* Added `ds.vertDPSurvivalQuantile()` and `ds.vertDPMedianSurvival()` as
  zero-call inversion of the validated fixed-grid Kaplan--Meier curve and its
  simultaneous DP-mechanism band. Targets beyond the signed public horizon
  are represented by explicit estimability states rather than extrapolation;
  sampling uncertainty and continuous-time grid error remain excluded.
* Added pure post-processing `ds.vertDPDiagnostic2x2()` for sensitivity,
  specificity, PPV/VPP, NPV/VPN, prevalence, accuracy, balanced accuracy,
  F1, LR+, LR−, and diagnostic odds ratio. Disease-row and test-column
  orientation is explicit;
  simultaneous count-box regions type attainable zero, infinity, and
  non-estimability without continuity corrections or classical p-values.
* Added `ds.vertDPROC()` as zero-cost post-processing of one ordered
  disease-status by score-bin DP table. It reports the complete threshold ROC
  curve, tie-adjusted finite-snapshot AUC, and conservative simultaneous
  mechanism-noise regions without presenting them as population confidence
  bands.
* Added `ds.vertDPCapsulePlan()` as a signed, data-free dry-run of the
  server-authoritative capsule workload, coordinate/sensitivity cost and
  selected mechanism. It never materialises protected data or creates a DP
  release.
* DP contingency releases now validate and expose the sole custodian-owned
  `consistent_cell_else_exclude_v1` repeated-record rule and fail closed on
  protocol/payload drift; conflict or exclusion counts remain unreleased.
* `ds.vertDPDescribe()` now reports conservative simultaneous mean/variance
  regions obtained from the certified count/sum/sumsq noise box, bounded-moment
  geometry, and deterministic per-unit quantisation error. They are explicitly
  labelled as mechanism/grid regions rather than sampling confidence intervals.
* `ds.vertDPEpi2x2()` retains each individually estimable noisy-table effect
  when another group is empty, and high-confidence Laplace regions avoid
  cancellation by working directly with tail probabilities.
* Client survival validation now matches the server's distinct invalid-bin
  semantics with and without delayed entry.
* Added `inst/docs/dp_statistical_validity_20260801.md`, including the supported
  finite-snapshot estimands, non-claims, missing joint mechanisms, and legacy
  exact routes that cannot meet the DP reconstruction objective.

### Beaver preprocessing

* Reuse IKNP base-OT state within a DataSHIELD session for each sender,
  receiver and ring tuple. Each multiplication batch still uses a unique
  extension transcript key, which the server runtime uses for domain-separated
  PRG seeds.
* Added an OT-aware K>=3 LMM profile mode. Under IKNP preprocessing,
  `ds.vert.lmm()` avoids the repeated weighted-GLS
  golden-section profile and uses the protected moment + cluster-mean GLS
  route instead; set `options(dsvert.lmm_k3.profile_mode = "profile")` to
  force the exhaustive profile path.
* IKNP OT-extension is the sole product backend: dealer preprocessing has been
  removed because a participating-party dealer can reconstruct peer operands.

### Cleanup

* Removed generated package tarballs, vignette HTML, vignette caches,
  `demo.html`, and TeX logs from version control. Rmd sources remain as the
  editable validation documentation.
* Updated README and DESCRIPTION to describe the current product routes and
  the removed-route policy.
* Added `inst/docs/product_surface.md`, the K=2 / K>=3 route matrix used to
  distinguish product estimators from discarded historical paths.
* Removed disclosive or materially suboptimal user routes: Cox rank/K3
  prototypes, negative-binomial per-patient eta transport, multinomial OVR
  final estimator, ordinal patient-level reconstruction, and GLMM EM.
  Joint multinomial/ordinal routes still use non-exported warm starts
  internally.
* Made source installation instructions version-agnostic so they do not point
  at stale local tarball names.

## dsVertClient 1.1.0

Companion release to dsVert 1.1.0. Closes the v2 follow-up list (5/5
items shipped) and brings the client API to the J-BHI submission
state.

### New federated estimators

* **`ds.vertCox`** — federated Cox proportional-hazards regression
  (reverse-cumsum reformulation, Allison 1982 / Andreux 2020). Supports
  left-truncation (`tstart_col`), stratification (`strata_col`),
  Path B damped fixed-Fisher refinement, and `ring = 63 | 127`. Defaults
  to Ring127 (5/5 STRICT on Pima synthetic; ~2× faster Path B).
* Historical K=3 Cox Poisson-trick prototype with offset + baseline dummies
  was evaluated, then removed from the product API in favour of the
  non-disclosive profile route.
* **`ds.vertCoxDiscreteNonDisclosive`** — K=2 discrete-time
  pooled-logistic Cox with Aliasgari-Blanton 2013 share-mask gating.
* **`ds.vertMultinom`** — K-class one-vs-rest multinomial logistic.
* **`ds.vertMultinomJoint`** — compatibility wrapper for the joint Newton
  softmax route.
* **`ds.vertMultinomJointNewton`** — full softmax Newton via Ring127
  Chebyshev exp + reciprocal + Beaver vecmul on per-patient eta_k /
  mu_k shares (paper §V.A row, Bohning-bounded).
* **`ds.vertOrdinal`** — proportional-odds via cumulative-binomial
  BLUE pool + threshold correction (McCullagh-Agresti).
* **`ds.vertOrdinalJointNewton`** — Tutz 1990 §3.2 block-diagonal
  joint Newton with McCullagh §2.5 closed-form H_θθ + post-Newton
  refinement; sub-noise close-well at L2 K=2.
* **`ds.vertNB`** — negative binomial GLM via two-stage Poisson β + θ
  Newton-Raphson; `joint = TRUE` re-Poisson-fits with theta-adjusted
  weights.
* **`ds.vertNBMoMTheta`** — closed-form Method-of-Moments theta
  (Anscombe 1950 / Saha-Paul 2005), psi-free.
* **`ds.vertNBFullRegTheta`** — first-order corrected full-regression
  theta with Ring127 NR-LOG share-domain primitive (Goldschmidt 1964 +
  Pugh 2004); SUB-NOISE on K=2 (105×–109× σ-probe ratio).
* **`ds.vertLMM`** — Laird-Ware GLS closed-form with REML; supports
  random intercept + slopes via `random_slopes`; `ring = ring127`
  pipeline for STRICT closure on dense Gram matrices.
* **`ds.vertLMM.k3`** — REML 1-D profile LMM for K=3.
* **`ds.vertGLMM`** — aggregate GLMM-PQL binomial mixed model (single
  random intercept) with guarded share-domain cluster sufficient
  statistics; **`ds.vertGLMMLaplace`** / **`ds.vert.glmer`** provide the
  supported Laplace route against the `glmer(nAGQ = 1)` target.
* **`ds.vertIPW`** — propensity fit plus protected weighted outcome GLM
  using a server-side IPW column that is consumed but not returned.
* **`ds.vertLASSOProximal`** — proper LASSO via client-side
  proximal-gradient (FISTA-accelerated by default) on the normal
  equations; 4–10× tighter coefficient agreement vs post-hoc
  soft-threshold.
* **`ds.vertLASSOIter`** — standardized L1 path for Gaussian, binomial,
  and Poisson GLMs; binomial uses aggregate-score FISTA with a
  LASSO-specific 200-interval secure sigmoid, and Poisson uses
  aggregate score/Hessian prox-Newton.
* **`ds.vertLASSO1Step`** + **`ds.vertLASSOCV`** — one-step
  quadratic-surrogate LASSO with AIC / BIC / EBIC information-criterion
  λ selector.
* **`ds.vertGEE`** — generalised estimating equations (working
  exchangeable / AR1 correlation, sandwich SE) with per-call
  `binomial_sigmoid_intervals` precision control for protected binomial
  sigmoid evaluations.
* **`ds.vertMI`** — multiple-imputation wrapper with Rubin pooling.
* **`ds.vertChisq`** — two-way contingency χ² via Beaver dot product
  on one-hot shares.
* **`ds.vertDesc`** — descriptive aggregates (mean / SD / min / max /
  histogram-based quantiles).
* **`ds.vertDPCor`** — explicit same-owner, pairwise-complete bounded Pearson
  correlation from one signed sticky DP capsule vector. It is retained for
  research use but is marked ineligible for PCA.
* **`ds.vertCor` / `ds.vertPCA`** — joint complete-case correlation and
  client-only PCA from one signed `gaussian_models` artifact, including the
  cross-owner exact-GC artifact. There is no silent pairwise fallback, no
  individual score release, and no legacy Ring63 correlation route.
* **`ds.vertContrast`**, **`ds.vertWald`**, **`ds.vertConfint`**,
  **`ds.vertLR`** — inferential scaffolding (multivariate Wald,
  likelihood-ratio, contrast tests; CI helper).

### API changes to `ds.vertGLM`

* New args: `offset`, `weights` (column-name based), `ring = 63 | 127`,
  `binomial_sigmoid_intervals` (per-call binomial secure-sigmoid precision),
  `keep_session = TRUE` (session reuse for downstream LMM / GEE / Cox),
  `no_intercept`, `std_mode = "full" | "x_only"`, `data_name`, `y_var`
  (back-compat aliases).
* Auto-detects predictor → server mapping when `x_vars = NULL` (calls
  `dsvertColNamesDS` once).

### Documentation / quality

* All Rd warnings cleared: bracket-link traps, loose LaTeX macros,
  Rd parser END_OF_INPUT (`2\%`, `\%s_leq`), missing `\link{}` targets.
* All R sources ASCII-only (Greek / math symbols replaced).
* `call(name = "fn", ...)` adopted across 490 sites in 29 files
  (eliminates partial-arg-match NOTE).
* `R/zzz.R` adds `@importFrom stats / utils` for previously
  hidden-binding functions.
* LICENSE switched to DCF stub; full MIT in `LICENSE.md`
  (Rbuildignored).
* `.Rbuildignore` excludes vignette caches, scripts, docs.
* DESCRIPTION drops unused `digest` import.

### Testing

* Extended the reproducible DP statistical harness to Gaussian regression,
  complete-case correlation and PCA, including 1,000-replicate fidelity,
  mechanism-region and spectral-identity gates without inventing coefficient
  or loading confidence intervals.
* 184 client-side `testthat` checks PASS, 15 SKIP (require live DSI
  mocks or DSLite extensions covered by L3 opal-demo probes).
* `quick_impl_check.sh`: 8/8 L1 probes + Go test PASS in <3 min.
* `continuous_validation.sh fast`: L1 7/7 OK in 24 s.
* `continuous_validation.sh medium`: L1 7/7 + L2 3/3 OK (~33 min).
* Local DSLite K=2 smoke (Pima, n=132): max|Δβ| = 3.18e-04 vs lm
  (binomial GLM); max|Δβ| = 8.09e-05 vs `survival::coxph` (Cox PH);
  max|Δβ| = 8.32e-06 (Cox in LMM+Cox combined harness).

### R CMD check

* `Status: OK` (0 ERRORs, 0 WARNINGs, 0 NOTEs).

## dsVertClient 1.0.0

Initial public release.
