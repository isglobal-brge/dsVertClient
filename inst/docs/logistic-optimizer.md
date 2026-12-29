# Logistic optimization and final acceptance

The two-owner logistic fit requests the full admitted Gram once, including
cross-owner predictor products. The former score-base path omitted those
products; their cost must be included in the comparison. BFGS starts from
`inverse(X' W X) / (mean(y) * (1 - mean(y)))`. This is the initial Hessian when
the predictor is constant. With offsets it is only a positive preconditioner.

Without offsets, the constant-start score follows from the released first
moments and response cross-products. Offset null models still need their own
fit, because the constant-start identity does not apply to them.

Trial passes request sigmoid factors and gradient totals only. For the convex
negative log likelihood, let `phi(t) = L(beta + t*d)`. Its derivative is
nondecreasing, so `phi(a)-phi(0) <= a*phi'(a)`. The slope-only line search
accepts only if an upper bound on the endpoint derivative is at most
`0.0001*phi'(0) < 0`. The bound includes the returned gradient approximation
and accumulation error plus dot-product rounding. A positive endpoint slope
alone never authorizes acceptance. Unaccepted steps are halved. A terminal trial whose residual is small, or
limited by its error bound, proceeds directly to the final certificate; only
that certificate can authorize returning it.

The BFGS inverse proposes when to request final information; it is not an
error certificate. Only the existing information perturbation certificate can
authorize a result. An inadequate optimizer residual resumes optimization;
an inadequate approximation or accumulation bound triggers refinement.
Softplus and deviance are evaluated at the final point. The existing numerical
scope remains explicit: local moment arithmetic is not fully certified.

The deterministic fixtures in `tests/step2k-logistic-fixture.R` include the
independent benchmark and an AR(1) correlation of 0.7 with alternating owners,
a binary column, a skewed column and an outcome rate of 10.08% at 10,000 rows.
Plaintext optimizer comparisons are numerical checks, separate from the
installed strict-DSLite measurements and from cryptographic review.
