The fixtures use real registered DSLite methods and the Go protocol, with
independent custodian keys. `matrix.py` runs the requested GLM shapes sequentially
and kills each process group at the configured wall-clock cap (at most 1,440 s).
Set `--rscript`, `--library` and `--binary` to an isolated installation to freeze
the measured revision. Run from the dsVertClient checkout.

`events.csv` is flushed after every event, including starts. `matrix.csv` records
timeouts as status 124, not completed fits. `run.R` additionally records actual
convergence and joined-R coefficient/SE errors for completed fits. A pending
primitive at the deadline is not a measured complete primitive duration.

Worker byte counts are exact framed R/Go request and response lengths. DSLite
does not have HTTP wire bytes: the DataSHIELD request counter is the existing
conservative expression-size bound; replies count their R serialized size.
Cycles count aggregate fan-out invocations and site calls count individual
aggregate submissions. Assignment, login and logout calls are outside these
counters; alignment time includes its final assignment.
Phase, primitive, worker and DataSHIELD times overlap and must not be added.
Instrumentation adds overhead; compare runs with the same instrumentation.
No expression, record, private share, key or handle is logged.

Run `python3 bench/federation/summarize.py /persistent/results/before` to produce
`phases.csv` and `commands.csv`. A phase without an end event has `complete=False`;
its observed duration is a lower bound. Command durations include only returned
calls, and pending calls are counted separately. Nested times overlap.

Example: `python3 bench/federation/matrix.py --output /persistent/results/before
--rscript /path/to/Rscript --library /path/to/library --binary /path/to/dsvert-mpc
--seconds 1200`. New evidence must use a new output directory.

Real Opal/Rock measurements require a provisioned deployment and its administrator
connection configuration. These local fixtures do not establish network timings.

`worker.R OUTPUT plain|resident` measures 20 local Ring127 additions at each
matrix shape and checks the final aggregate bits against an independent direct
conversion. Run it with the same `R_LIBS` and `DSVERT_MPC_BINARY` settings as the
federation fixtures. It isolates local transport overhead; it is not evidence of
complete family parity or a federation speedup.
