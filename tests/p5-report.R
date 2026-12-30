# Rebuild the public ledger/grid and its gate table from the committed prices.
# Rscript tests/p5-report.R OUTPUT_JSON OUTPUT_MARKDOWN
args <- commandArgs(TRUE)
source("R/mpc_cost.R")
prices <- jsonlite::fromJSON("inst/extdata/mpc-costs.json", simplifyVector = FALSE)
grid <- list()
for (n in c(1000L, 10000L, 100000L, 1000000L)) for (owners in 2:3) {
  workloads <- .vert_mpc_workloads(n = n, owners = owners, include_catalogue = TRUE)
  for (workload in workloads) grid[[length(grid)+1L]] <- .vert_mpc_cost(workload, prices, print = FALSE)
}
encoded <- vapply(grid, function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE,
  na = "null", null = "null")), character(1))
writeLines(c("[", paste(encoded, collapse = ",\n"), "]"), args[1])
lines <- c("# Phase 5 partial cost ledger and gate", "",
  "Milestone 3b is incomplete. These are reporting statuses, not family exclusions.",
  "The gate is a cold n=100,000, p=20 fit: 3,600 seconds, 100 GB decimal DSI traffic,",
  "and 2 GB decimal process-tree RSS on one CPU. Unknown work is not zero.", "",
  "No complete current-snapshot family estimate or measured lower bound supports",
  "go/no-go yet. Existing catalogue implementations are retained; their earlier",
  "measurements are not silently re-keyed to this snapshot.", "",
  "| Family / public workload | Two owners | Three owners |",
  "| --- | --- | --- |")
selected <- Filter(function(x) x$n == 100000L, grid)
for (family in unique(vapply(selected, `[[`, character(1), "family"))) {
  w <- Filter(function(x) x$family == family, selected)
  lines <- c(lines, sprintf("| %s | %s | %s |", family, w[[1]]$status, w[[2]]$status))
}
lines <- c(lines, "", "The JSON ledger retains public reduction counts, assumptions, and missing work",
  "at n=1,000/10,000/100,000/1,000,000. Pass counts are declared budgets, not universal",
  "convergence bounds. Cox exact ties await actual risk-set/tie sizes and derivatives.",
  "AR1/unstructured GEE, PQL and full GLMM/multinomial graphs remain unspecified or",
  "unimplemented. The reduction counts are not a flattened, implemented circuit.", "",
  "Native unit measurements (median of three fresh sessions; no DSLite price):", "",
  "| Owners | Labels per directed pair | Workers | Core us/label | Extension batch ms | Base OT ms | Raw extension bytes/label |",
  "| --- | --- | --- | --- | --- | --- | --- |")
for (s in prices$native_summaries) lines <- c(lines, sprintf("| %d | %d | %d | %.3f | %.3f | %.3f | %.4f |",
  s$owners, s$batch, s$workers, 1e6*s$extension_core_seconds_per_label,
  1e3*s$extension_batch_wall_seconds, 1e3*s$base_ot_wall_seconds, s$raw_extension_bytes_per_label))
lines <- c(lines, "", "All ordered pairs are actually executed for each roster. Raw bytes cover U/check",
  "only: base-OT framing, application ciphertexts, authenticated envelopes and DSI",
  "requests/replies are absent. They cannot price a usable triple or an MPC fit.", "",
  "| Speed lever | Evidence / status |", "| --- | --- |",
  "| Batch 1/64/1,024/16,384 | Native checked-label measurements above; three fresh sessions each |",
  "| Workers 1/2 | Paired native measurements, same correlation fixtures and parameters; four is outside the unchanged runtime cap |",
  "| Base-seed reuse | First/reused extension timings recorded separately in mpc-costs.json; domains differ within each fresh session |",
  "| Preprocess ahead | Unmeasured: MASCOT queues have no generator yet |",
  "| Silent OT/VOLE | Unmeasured: no specified approved backend |",
  "| CRT LowGear | Unimplemented pending reviewer specification |",
  "| Dropped-bit truncation | Unimplemented pending reviewer specification |",
  "| Warm reciprocal / damping | Unmeasured: reciprocal engine and fixed schedule absent |",
  "| Recorded time grouping | E=100/1,000/10,000 reduction counts retained; complete protected fits unavailable |",
  "| Free Cox first pass | Functional beta=0 reference uses zero reciprocals; no protected-fit speed claim |", "",
  "Missing usable-triple, bit, input-mask, width-specific edaBit, signed truncation,",
  "comparison, reciprocal step/completion and entry prices are explicit nulls in",
  "mpc-costs.json. Production entry is unavailable. Cold/reused fit estimates,",
  "serialized DSI bytes, dependency rounds and memory are unknown. No family is go.")
writeLines(lines, args[2])
