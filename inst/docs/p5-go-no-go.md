# Phase 5 partial cost ledger and gate

Milestone 3b is incomplete. These are reporting statuses, not family exclusions.
The gate is a cold n=100,000, p=20 fit: 3,600 seconds, 100 GB decimal DSI traffic,
and 2 GB decimal process-tree RSS on one CPU. Unknown work is not zero.

No complete current-snapshot family estimate or measured lower bound supports
go/no-go yet. Existing catalogue implementations are retained; their earlier
measurements are not silently re-keyed to this snapshot.

| Family / public workload | Two owners | Three owners |
| --- | --- | --- |
| cox-breslow-E100 | undecided | undecided |
| cox-breslow-E1000 | undecided | undecided |
| cox-breslow-E10000 | undecided | undecided |
| cox-efron-D30000 | undecided | undecided |
| cox-exact | undecided | undecided |
| gee-independence-size5 | undecided | undecided |
| gee-exchangeable-size5 | undecided | undecided |
| gee-ar1-size5 | undecided | undecided |
| gee-unstructured-size5 | undecided | undecided |
| glmer-size5 | undecided | undecided |
| glmmPQL-size5 | undecided | undecided |
| gee-independence-size100 | undecided | undecided |
| gee-exchangeable-size100 | undecided | undecided |
| gee-ar1-size100 | undecided | undecided |
| gee-unstructured-size100 | undecided | undecided |
| glmer-size100 | undecided | undecided |
| glmmPQL-size100 | undecided | undecided |
| multinom-3 | undecided | undecided |
| multinom-4 | undecided | undecided |
| gaussian | undecided | undecided |
| poisson | undecided | undecided |
| binomial | undecided | undecided |
| negative-binomial | undecided | undecided |
| ordinal | undecided | undecided |
| ipw | undecided | undecided |
| gaussian-lasso | undecided | undecided |
| binomial-lasso | undecided | undecided |
| poisson-lasso | undecided | undecided |
| lasso-cv | undecided | undecided |
| discrete-time-survival | undecided | undecided |
| lmer | undecided | undecided |
| gaussian-gee-independence | undecided | undecided |
| gaussian-gee-exchangeable | undecided | undecided |
| chisq | undecided | undecided |
| fisher | undecided | undecided |
| mantel-haenszel | undecided | undecided |
| epi2x2 | undecided | undecided |
| standardisation | undecided | undecided |
| inference | undecided | undecided |
| predict | undecided | undecided |

The JSON ledger retains public reduction counts, assumptions, and missing work
at n=1,000/10,000/100,000/1,000,000. Pass counts are declared budgets, not universal
convergence bounds. Cox exact ties await actual risk-set/tie sizes and derivatives.
AR1/unstructured GEE, PQL and full GLMM/multinomial graphs remain unspecified or
unimplemented. The reduction counts are not a flattened, implemented circuit.

Native unit measurements (median of three fresh sessions; no DSLite price):

| Owners | Labels per directed pair | Workers | Core us/label | Extension batch ms | Base OT ms | Raw extension bytes/label |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1 | 1 | 580.500 | 1.160 | 54.425 | 160.0000 |
| 2 | 1 | 2 | 488.500 | 0.562 | 19.480 | 160.0000 |
| 2 | 64 | 1 | 8.117 | 1.039 | 34.585 | 16.5000 |
| 2 | 64 | 2 | 9.367 | 0.611 | 18.274 | 16.5000 |
| 2 | 1024 | 1 | 1.920 | 3.933 | 34.896 | 16.0312 |
| 2 | 1024 | 2 | 2.082 | 2.224 | 18.340 | 16.0312 |
| 2 | 16384 | 1 | 1.645 | 53.891 | 34.649 | 16.0020 |
| 2 | 16384 | 2 | 1.865 | 33.499 | 25.087 | 16.0020 |
| 3 | 1 | 1 | 608.667 | 3.650 | 183.637 | 160.0000 |
| 3 | 1 | 2 | 390.833 | 1.259 | 57.891 | 160.0000 |
| 3 | 64 | 1 | 6.891 | 2.645 | 137.048 | 16.5000 |
| 3 | 64 | 2 | 8.742 | 1.920 | 68.201 | 16.5000 |
| 3 | 1024 | 1 | 1.911 | 11.744 | 103.164 | 16.0312 |
| 3 | 1024 | 2 | 2.500 | 8.516 | 70.471 | 16.0312 |
| 3 | 16384 | 1 | 1.650 | 162.216 | 102.295 | 16.0020 |
| 3 | 16384 | 2 | 2.057 | 105.342 | 69.663 | 16.0020 |

All ordered pairs are actually executed for each roster. Raw bytes cover U/check
only: base-OT framing, application ciphertexts, authenticated envelopes and DSI
requests/replies are absent. They cannot price a usable triple or an MPC fit.

| Speed lever | Evidence / status |
| --- | --- |
| Batch 1/64/1,024/16,384 | Native checked-label measurements above; three fresh sessions each |
| Workers 1/2 | Paired native measurements, same correlation fixtures and parameters; four is outside the unchanged runtime cap |
| Base-seed reuse | First/reused extension timings recorded separately in mpc-costs.json; domains differ within each fresh session |
| Preprocess ahead | Unmeasured: MASCOT queues have no generator yet |
| Silent OT/VOLE | Unmeasured: no specified approved backend |
| CRT LowGear | Unimplemented pending reviewer specification |
| Dropped-bit truncation | Unimplemented pending reviewer specification |
| Warm reciprocal / damping | Unmeasured: reciprocal engine and fixed schedule absent |
| Recorded time grouping | E=100/1,000/10,000 reduction counts retained; complete protected fits unavailable |
| Free Cox first pass | Functional beta=0 reference uses zero reciprocals; no protected-fit speed claim |

Missing usable-triple, bit, input-mask, width-specific edaBit, signed truncation,
comparison, reciprocal step/completion and entry prices are explicit nulls in
mpc-costs.json. Production entry is unavailable. Cold/reused fit estimates,
serialized DSI bytes, dependency rounds and memory are unknown. No family is go.
