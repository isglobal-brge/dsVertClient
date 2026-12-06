These are synthetic DSLite measurements for issues #27–#30 and #36. Revisions
and binary hashes are in `revisions.json`. The matrix installations are frozen and predate the final packed-string and
resident Gaussian changes. Later checkpoint results are identified separately.

`before-matrix.csv` and `after-matrix.csv` use the same 120-second cap for each
case. Status 124 means the entire process group was stopped at the deadline;
status 1 is a recorded failure, not convergence. Phase summaries distinguish
completed phases from lower bounds. Command totals include pending-call counts.
Byte and cycle totals on censored cases are not costs per completed fit.

Worker bytes are exact framed R/Go bytes. DataSHIELD request bytes are a
conservative expression-size bound and response bytes are R serialized size;
these are not network-wire measurements. Times for nested operations overlap.
Cycles count aggregate invocations; assignment, login and logout are excluded.
The machine was shared, so these single runs do not establish stable speedups.

`worker-phases.csv` isolates 20 local Ring127 additions and an aggregate at each
shape. All outputs have identical aggregate bytes against an independent direct
conversion. These local measurements are independent of fitting-route migration. The final
checkpoint enables handles only for Gaussian/isolated pair-Gram sessions. Separate `worker-*.csv` files
retain the original timing results.

Only aggregate metrics and public configuration are copied here. Raw events,
private custodian fixtures, test/check logs and the full implementation report
remain in `/workspace/dsvert-perf/astra/results-3` and `astra-report-3.md`.

`resident-gaussian-oracles.csv` and `resident-{small,large,three}-*.csv`
record the final limited Gram/OT migration. All three corrected fits converge
and meet the 1e-6 coefficient/SE tolerance. `resident-initial-failure-*` retains
the earlier empty-object OT setup failure, fixed in server commit 1455bd7;
that run is not a successful fit. The frozen original n=1,000/p=5 Gaussian
positive-definite guard failure in `gaussian-oracles.csv` remains unexplained.

`packed-strings.csv` contains three repeats of a synthetic 65,536-string codec
probe. Identical strings and local timings do not establish PSI performance.
See the repository `STATUS.md` for final checks, scope and release blockers.
