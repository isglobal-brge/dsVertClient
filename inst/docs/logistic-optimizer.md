# Logistic optimization and final acceptance

The two-owner logistic fit requests the full admitted Gram once, including
cross-owner predictor products. The former score-base path omitted those
products; their cost must be included in the comparison. BFGS starts from
`inverse(X' W X) / (mean(y) * (1 - mean(y)))`. This is the initial Hessian when
the predictor is constant. With offsets it is only a positive preconditioner.

Without offsets, the constant-start score follows from the released first
moments and response cross-products. The shortcut is used only for the local
moment path; other moment paths evaluate the initial score normally. Offset
null models still need their own fit, because the constant-start identity does
not apply to them.

Trial passes request sigmoid factors and gradient totals only. For the convex
negative log likelihood, let `phi(t) = L(beta + t*d)`. Its derivative is
nondecreasing, so `phi(a)-phi(0) <= a*phi'(a)`. The slope-only line search
accepts if an upper bound on the endpoint derivative is at most
`0.0001*phi'(0) < 0`. The bound includes the returned gradient approximation
and accumulation error plus dot-product rounding. A positive endpoint slope
alone never authorizes acceptance. A second acceptance rule requires the
trial's upper bound on the fixed scaled score norm to be at most half the
current point's lower bound. Both include the gradient's error intervals;
the scale is fixed for the optimization. This rule normally applies near a
root (current upper norm at most 1e-3). Complete three-owner logistic fits
without an offset or IPW can use this certified contraction at any magnitude
when they use the ordinary moment path. It avoids halving a useful step just
because that step slightly crosses the optimum. `test-score-optimizer.R`
checks both the useful overshoot and refusal when uncertainty prevents a
proved contraction. Unaccepted steps are halved. A terminal trial whose residual is small, or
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

At 10,000 rows, 20 predictors, two owners and one CPU, the independent fixture
took 485.8 seconds and 2.961 GB of serialized traffic on both relay legs,
compared with the historical step 2i result of 647.8 seconds and 3.496 GB.
The new fit used seven paid score evaluations and one information pass.
Its coefficient and standard-error differences from tight-tolerance R were
below 3.16e-11 and 2.03e-12. These results miss the 240-second, 1.5-GB target.

Lossless raw reply experiments reduced traffic to 2.592 GB but took 561.4 to
602.4 seconds. Upload batching reduced calls from 3,354 to 3,118 but took
520.0 seconds against a matched unbatched control of 506.1 seconds. Neither
transport experiment was retained. The control also illustrates timing
variation; the traffic difference is more stable. Raw replies were exercised
only in DSLite, not in Opal or Armadillo. Cryptographic parameter reductions
and combined checks were not evaluated or implemented.

For three-owner benchmarks that exceed a command deadline,
`tests/catalogue-row3-continue.R` runs the same ordinary-start synthetic fit
in bounded segments. Its header gives the invocation. Each segment repeats
admission and uses the saved alignment through the public reuse interface.
Only completed, verified public passes or complete-cohort information batches
are saved. Reuse requires the exact synthetic data, request, moments and
implementation fingerprint. Series and band responses are likewise tied to
their request. A changed implementation requires a new cache.

This is a test runner, not an analyst-facing resume API. It does not cache
ephemeral keys or unfinished protocol state, clear incidents, or authorize a
fit without the ordinary final certificate and R comparison. Use an external
deadline and resource monitor. Sum the actual `segment.json` metrics across
invocations and retain any interrupted invocation's progress; the final
invocation's `result.csv` alone is not a full-fit timing. Information-piece
records distinguish reused batches from newly measured ones.

## Shared information errors

Let `H` be the returned symmetric information matrix, `A` its computed
inverse, and `H + Delta` the exact information at these coefficients. The
existing inverse-residual calculation bounds `||H^-1||_2 <= a` and
`||H^-1 - A||_2 <= u`. The unchanged information enclosure gives
`||Delta||_2 <= d`, with `a*d < 1` required for acceptance.

For three owners the link approximation contributes
`Delta_link = X' W diag(delta) X`, where `|delta_i| <= e`. Therefore
`||A Delta_link A'||_2 <= e * ||A G A'||_2`, with `G = X' W X`.
The full admitted Gram, its original quantization bounds and matrix-product
rounding bounds enclose this sandwich. An entrywise quantization enclosure
`Q` contributes at most `|| |A| Q |A|' ||_infinity`.

Writing their sum as `f`, the resolvent expansion gives the same-point bound

```
|| (H + Delta)^-1 - A ||_2
  <= f + (2*||A||_2*u + u^2)*d + a^3*d^2/(1-a*d) + u.
```

The second term replaces the computed inverse by the exact inverse in the
first-order term; the third bounds every higher-order term. The code takes
the smaller of this enclosure and the previous norm-only enclosure, with
outward floating-point allowances. Missing complete Gram bounds retain the
previous enclosure. This does not change any acceptance threshold.

If the coefficient radius is `r`, every row norm is at most `B`, and the
relative weight enclosure is `w < 1`, information varies in Loewner order
by factors between `(1-w)*exp(-B*r)` and `(1+w)*exp(B*r)`. Hence an
additional covariance enclosure is
`same + (expm1(B*r)+w)/(1-w) * (||A||_2+same)`.
Coordinate transforms still propagate this operator enclosure to uncentred
reported coefficients and covariance. The independent lower-curvature,
contraction, coefficient, SE and deviance conditions all remain required.

The Gram sandwich also proposes an information approximation tolerance in
inverse coordinates. It is only a cost proposal: returned errors must satisfy
the full certificate. The first score proposes a `1e-5` series budget for
precise three-owner fits (`1e-6` otherwise); subsequent
precision follows the measured residual. An unresolved score refines under
the same rules; a coarse score cannot authorize termination. IPW retains precise
local arithmetic and its tighter propensity coefficient goal. Its outcome
starts at the ordinary three-owner precision and refines whenever required.

Released score moments can be reused after fresh owner preparation, current
disclosure checks and, for private cohorts, fresh joint admission. The cache
binds revisions, alignment, owner keys, the full plan, definitions, coordinates,
cohort and exact precision. It holds at most 16 MiB of public moments and no
native protocol state. Each reused retained model still starts fresh sessions.
Information requests group at most 48 outputs; existing native tile, branch
and memory checks remain unchanged. The end-to-end local-arithmetic
certification limitation stated above remains.

For eligible three-owner binomial IPW score moments, the admitted raw-moment
layout now uses the existing protected row graph. The graph shares repeated
weight factors and design columns across outputs, in batches of 24.
Larger moment batches exceeded the benchmark scratch allowance; information
retains its separate 48-output schedule.
Single-owner moment products precede cross-owner products, so batches share
the same admitted weight terms. Returned values retain their original labels.
Already released local totals are added once. Every owner's private cohort
mask remains a factor. External weights, cross-owner components and columns
with multiple factors retain the original product-chain implementation.
The output is exactly the same requested aggregate, with no component totals
added to the release. The usual product quantization telescope is augmented
by `gamma_16 = 16*eps/(1-16*eps)` times the absolute factor bands for local
products, so cancellation does not erase their rounding allowance.
These rank-one moments place the largest local column block at the final
owner, using only the admitted public column locations to choose the order.
Unlike link-series passes, their rank has no predictor-rectangle dependence.

Unweighted moments retain their cheaper original chain schedule. The IPW
propensity pass starts at 52 fractional bits and a `1e-13` series
tolerance; its `3e-12` coefficient goal is unchanged and failed certificates
still refine automatically. Three-owner intermediate scores may keep their
current precision while the gradient exceeds twice its error norm. An
unresolved gradient cannot authorize convergence. It may propose one tiny
correction, evaluated at full score precision, for the existing final
certificate. The correction's predictor displacement is at most `1e-4`.
If that proposal fails, the original point is refined before the ordinary
line search resumes. No coarse score authorizes a line-search acceptance or
a returned fit.
The existing first-two-owner ordering heuristic also applies to IPW scores
and objectives; the input owner stays fixed. For unequal blocks of local
columns, IPW information puts the smallest block at the middle owner and the
largest at the input owner. Equal blocks and columns spanning owners keep the
original order. Every owner verifies the reordered series and graph, and the
actual resulting enclosure must pass the same final certificate.

For at least 8,192 aligned rows, information requests contain at most 24
outputs, one middle-owner product family, and six combination/recipient
pairs. Totals with the same first-owner pre-product and recipient stay
together so they share a forwarded protected row. This grouping uses public column
ownership and symbolic column indices, including intercept identities; it
does not inspect rows. Every original matrix total still appears exactly
once and is restored to its original position with its actual component
bound. Function bounds take the maximum across requests. Smaller cohorts
retain the existing grouping. For the balanced 20-predictor fixture, the
schedule uses 15 requests and reduces forwarded combination/recipient pairs
from 73 to 28. Distinct input-owner column products are not a count of uploads;
those columns are evaluated locally after the combination reaches its recipient.

The initial information-budget proposal uses a fourfold allowance for
ordinary three-owner fits and eightfold for both precise IPW fits. Acceptance for both owner counts explicitly checks the reported
covariance enclosure against `1e-8` as well. A larger propensity proposal
failed that check and was discarded. The weighted
outcome starts at 48 fractional bits and a `1e-10` link-series tolerance.
These are work-scheduling proposals only: the full
coefficient, reported-coordinate SE, covariance and deviance certificates
are evaluated on the returned bounds, with the original refinement fallback.

For three-owner precise fits without offsets, information may also certify
one Newton correction without a further protected score. This is separate
from the optimizer's earlier full-score terminal proposal. A relaxed work
threshold proposes when to buy information; the returned correction must
still pass the complete certificate, including the propensity's normalized
goal. Near that point a propensity score buys its full precision before the
information request. The weighted information proposal is tighter than the
earlier sixteenfold experiment to reserve error for transporting its point.

Let `d` be the proposed displacement and let `r` contain every `|x_i'd|`.
The logistic derivative satisfies `|mu''| <= 1/(6*sqrt(3)) < 1/10`, since
`108 > 100`. Taylor's remainder in each row's mean is therefore at most
`r^2/20`, and its information weight changes by at most `r/10`.
Suppose the existing score has shared row error `e_g` and quantization box
`q_g`, and information has shared derivative error `e_H` and entrywise box
`Q_H`. The transported score `g + H*d` has shared error
`e_g + e_H*r + r^2/20` and box `q_g + Q_H*|d|`. The retained information
matrix has shared error `e_H + r/10` and the original quantization box.

The implementation additionally encloses floating-point matrix products,
addition, and the difference between the returned double coefficients and
the original point. It uses upper raw-moment enclosures for absolute score
scales. The existing admitted-model predictor bands, including their input
error, may tighten the row-norm displacement bound. Propensity uncertainty
and affine coordinate transport remain in the full certificate. A rejected
correction restores the original point and stopping requirement; no
uncertified transported estimate enters the ordinary search. Tests compare
the transported score, full matrix, root and covariance with independent
pooled calculations for weighted/private and uncentred cases, and exercise
that fallback.

For uncertain IPW weights, the shared score enclosure also keeps the known
inverse-times-score direction. Write `a = ||A||`, let `s` bound the difference
between `A` and the inverse information under the used weights, and let
`e < 1` be the existing relative weight enclosure. The exact weighted
information lies between `(1-e)*H_used` and `H_used/(1-e)` in Loewner order.
Thus its inverse differs from `A` by at most
`s_w = s + e/(1-e)*(a+s)`. If `t` bounds the unknown weight-score shift,
the Newton displacement is bounded by the existing shared-score enclosure
plus `a*t + s_w*g`, where `g` bounds the complete score norm.

For twice this displacement, `r`, the fixed-point contraction is bounded by
`expm1(B*r)*U/((1-e)*L)`: `B` is the row-norm bound, `U` the used-information
upper bound and `L` the existing exact-weight lower bound. Only contraction
at most one half permits the sharper root ball. Covariance still includes
the original weight and coefficient-ball transport. No acceptance threshold
changes; two-owner weighted fits retain their original score enclosure.

The synthetic continuation runners substitute an exact data-and-installed-
build digest for random per-login revision labels in their test-only cache
signature. Production retains all revision labels. Both runners still repeat
fresh preparation and admission, and retain only completed public results.
This substitution is valid only for their fully specified synthetic data;
it is not a production resume mechanism.
