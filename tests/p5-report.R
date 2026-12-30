# Rebuild the public ledger/grid and its gate table from committed observations.
# Rscript tests/p5-report.R OUTPUT_JSON OUTPUT_MARKDOWN
args <- commandArgs(TRUE)
source("R/mpc_cost.R")
prices <- jsonlite::fromJSON("inst/extdata/mpc-costs.json", simplifyVector = FALSE)
grid <- list()
for (n in c(1000L, 10000L, 100000L, 1000000L)) for (owners in 2:3) {
  workloads <- .vert_mpc_workloads(n=n,owners=owners,include_catalogue=TRUE)
  for(w in workloads)grid[[length(grid)+1L]] <- .vert_mpc_cost(w,prices,print=FALSE)
}
encoded <- vapply(grid,function(x)as.character(jsonlite::toJSON(x,auto_unbox=TRUE,na="null",null="null")),character(1))
writeLines(c("[",paste(encoded,collapse=",\n"),"]"),args[1])
lines <- c("# Phase 5 engine measurements and workload gate", "",
  "Milestones 3b and 4 remain incomplete. No phase-5 real-data endpoint is registered.",
  "The cold n=100,000, p=20 target is 3,600 seconds, 100 GB decimal DSI traffic and",
  "2 GB decimal process-tree RSS on one CPU. Statuses apply to this implementation",
  "and public workload; no catalogue family is removed. Unknown work is not zero.", "",
  "No family has a complete current certificate or cost, so none is go. The no-go",
  "rows below follow a derived traffic floor for the literal final outer products:",
  "C*p*(p+1)/2 for GEE's sandwich and E*p*(p+1)/2 for Breslow's final information.",
  "The profile is MASCOT tau=4, 256-bit field, 128-bit checked OT; both relay legs",
  "carry base64. Per product the floor is nOwners*(nOwners-1)*(4*128*256+9*256^2)/8*8/3",
  "bytes, from MASCOT section 7.1. Actual completed product traffic exceeds this floor.",
  "Input masks, checks, encoding overhead and all other fit work are omitted from",
  "the floor. Exact public synthetic shapes are used; a private 5% band is not an exact count.", "",
  "| Family / public workload | Two owners | Three owners | Traffic floor GB (2 / 3) |",
  "| --- | --- | --- | --- |")
selected <- Filter(function(x)x$n==100000L,grid)
for(family in unique(vapply(selected,`[[`,character(1),"family"))) {
  w <- Filter(function(x)x$family==family,selected)
  floor <- if(w[[1]]$derived_lower_bytes>0)sprintf("%.3f / %.3f",w[[1]]$derived_lower_bytes/1e9,w[[2]]$derived_lower_bytes/1e9) else "unknown"
  lines <- c(lines,sprintf("| %s | %s | %s | %s |",family,w[[1]]$status,w[[2]]$status,floor))
}
lines <- c(lines,"","The JSON ledger retains the four row sizes and both owner rosters. Pass counts",
  "are declared budgets, not universal convergence bounds. Draft-2 family reductions",
  "are recorded; complete implemented operation graphs and production entry are absent.","",
  "## Independent owner workers through strict DSLite", "",
  "All numbers below are inclusive synthetic primitive measurements, not fitted-model",
  "prices. CPU covers the process tree; DSI bytes cover serialized requests and replies",
  "on both relay legs. Primitive wall time excludes service/federation/dealer setup;")
lines <- c(lines,
  "resource CPU/RSS includes harness startup. Medians use only completed trials with",
  "the same compiled-fixture hash and relay profile. Trial counts below three are provisional observations.",
  "Each owner has one Go thread; CPUs=2 permits owner processes to overlap. New runs",
  "use nice=10 and an immutable R harness. Whole-process CPU allocations stay within",
  "half the container allowance; the per-owner runtime worker cap is unchanged.","",
  "| Primitive | Backend | Owners | Batch | CPUs | Working MiB/owner | Change | Trials | CPU s/unit | DSI MB/unit | Batch wall s | Rounds/batch | Peak MB | Binary hash / relay |",
  "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
for(s in prices$engine_summaries)lines <- c(lines,sprintf("| %s | %s | %d | %d | %d | %d | %d | %d | %.5f | %.5f | %.3f | %d | %.1f | %s |",
  s$primitive,s$backend,s$owners,s$batch,s$workers,s$working_memory_bytes/2^20,s$denominator_change,s$trials,s$seconds_per_unit,s$dsi_bytes_per_unit/1e6,
  s$online_wall_seconds,s$relay_rounds,s$process_tree_peak_rss_bytes/1e6,paste(substr(s$version,1,10),s$relay_profile,sep=" / ")))
lines <- c(lines,"","Instrumented reciprocal stages (nested within the inclusive results above):","",
  "| Backend | Owners | Fixture | Stage | Working MiB/owner | Change | Trials | DSI MB | Owner CPU s | Max owner-observed wall s | Binary hash / relay |",
  "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
for(s in prices$reciprocal_stage_summaries)lines <- c(lines,sprintf("| %s | %d | %s | %s | %d | %d | %d | %.4f | %.4f | %.4f | %s |",
  s$backend,s$owners,s$fixture,s$stage,s$working_memory_bytes/2^20,s$denominator_change,s$trials,s$dsi_bytes/1e6,s$owner_core_seconds,s$max_owner_wall_seconds,paste(substr(s$version,1,10),s$relay_profile,sep=" / ")))
lines <- c(lines,"","Common input setup and the final echo/MAC/release remain separately recorded in",
  "reciprocal_stage_records. Owner CPU omits client work. These nested stages must not",
  "be added to their primitive totals or underlying preprocessing prices.","",
  "Products use x=-13,y=7; cold reciprocals use d=13/8 and four Goldschmidt steps.",
  "Warm fixtures include that cold seed and the scheduled Newton steps. Change is the",
  "log2 ratio of new/old denominators. Zero uses one step at f=40/field=256; nonzero",
  "bands 1/4 use 11/19 steps at f=64/field=521. Signed truncation/comparison and",
  "both reciprocal schedules are checked against exact functional references before pricing.",
  "The current baseline uses arithmetic PRandBit/PRandM, not Escudero edaBits.","",
  "The payload-last relay profile follows the merged model-call encoder: the opaque",
  "literal ends the named-argument list, reducing strict parsing work. The original",
  "profile and its prices remain separate. The single-literal profile mirrors the",
  "later model envelope: an eight-digit header length, routing header and opaque",
  "payload in one literal. Protocol messages and checks are identical in all profiles.","",
  "Component observations in engine_components retain usable-triple and input-mask",
  "DSI bytes, owner CPU and idle-to-ready intervals where instrumented. Component CPU",
  "does not include every R encoding operation, so no complete flattened CPU price is",
  "inferred. Inclusive arithmetic-bit/reciprocal work is never billed again as triples.","",
  "Failures/censors are retained separately. Checkpoint bytes are partial observations,",
  "not final totals or completed unit prices:","","| Trial | Status | Wall s | Peak MB | Last checkpoint DSI MB |","| --- | --- | --- | --- | --- |")
for(r in prices$engine_records)if(r$status!="completed")lines <- c(lines,sprintf("| %s | %s | %.2f | %.1f | %s |",
  r$id,r$status,r$process_tree_wall_seconds,r$process_tree_peak_rss_bytes/1e6,
  if(is.null(r$last_checkpoint))"unavailable" else sprintf("%.3f",(as.numeric(r$last_checkpoint$request_bytes)+as.numeric(r$last_checkpoint$reply_bytes))/1e6)))
lines <- c(lines,"","The first 1,024-item MASCOT batch exceeded the memory watchdog. Later binaries",
  "tile generation before filling a one-use queue; the working reservation is not a",
  "whole-runtime memory proof. The 256/512 MiB per-owner profiles use the same 2 GB",
  "process-tree watchdog. The first three-owner cold reciprocal saved a validated",
  "result before an R script-tail editing error; it is excluded from completed medians.",
  "Four large dealer fixtures failed before online execution because their socket",
  "paths exceeded the platform limit. Fresh fixtures use short process-local sockets.","",
  "## Native checked-OT measurements", "",
  "These are medians of three fresh sessions and cannot price a usable MPC primitive.","",
  "| Owners | Labels/pair | CPUs | Core us/label | Extension ms | Base OT ms | Raw bytes/label |",
  "| --- | --- | --- | --- | --- | --- | --- |")
for(s in prices$native_summaries)lines <- c(lines,sprintf("| %d | %d | %d | %.3f | %.3f | %.3f | %.4f |",
  s$owners,s$batch,s$workers,1e6*s$extension_core_seconds_per_label,1e3*s$extension_batch_wall_seconds,
  1e3*s$base_ot_wall_seconds,s$raw_extension_bytes_per_label))
lines <- c(lines,"","All ordered pairs execute. Native bytes cover U/check only, excluding base-OT",
  "framing, field correlations, federation envelopes and DSI requests/replies.","",
  "| Speed lever | Evidence / status |","| --- | --- |",
  "| Batch 1/64/1,024/16,384 | Full native grid; DSI completed/censored points above, without extrapolating censored trials |",
  "| Working memory | Per-owner generation allowances remain separate from sampled whole-process RSS. The larger-budget experiment retains the same decimal 2 GB watchdog |",
  "| Numerical product levels | Independent carry-tree/reciprocal products share a preprocessing batch, with sacrifice unchanged. The two-owner comparison baseline used 3,005 rounds; batched fixtures use 345. Binary hashes keep their prices separate |",
  "| Opaque payload last | Relay profiles distinguish the merged strict-parser improvement from the original argument order; counts and checks are unchanged |",
  "| Single-literal relay envelope | Separate profile for the later merged operation envelope; measured independently, without changing native messages |",
  "| Process-tree CPUs 1/2/4 | DSI product observations above; each owner has one thread, so four CPUs permit client plus three owners to overlap. Native per-owner kernels remain capped at two |",
  "| Base-seed reuse | First/reused native timings and MASCOT same-session COPE/ROT setup; never reused across sessions |",
  "| Preprocess ahead | In-session triple prefill measured as idle-to-ready; later fetch consumes each item once; total bytes remain charged |",
  "| Warm reciprocal / damping | Exact two/three-owner functional bounds; DSI rows distinguish zero change from bands 1/4 and identify dealer versus MASCOT preprocessing |",
  "| Recorded time grouping | E=100/1,000/10,000 reductions and gate floors; complete protected-fit timing awaits entry |",
  "| Free Cox first pass | Eligible beta-zero reference has zero reciprocals; no protected-fit speed claim |",
  "| Silent OT/VOLE | No specified approved backend; unmeasured |",
  "| CRT LowGear | Unpublished variant awaits reviewer specification; unimplemented |",
  "| Dropped-bit truncation | Reviewer-specified variant unavailable; baseline authenticates the full mask |","",
  "## Remaining completion dependencies", "",
  "Escudero edaBits need a selected authenticated binary backend and ConvertB2A/daBit",
  "contract. Production entry is explicitly unpublished. Field-to-integer-chain exit",
  "and group release contracts remain pending. The full exp/log range-reduction graph",
  "and whole-fit numerical certificates remain incomplete. Public exact fixed-point",
  "bounds, adaptive reciprocal planning, normalized-kernel proofs and a linear",
  "conditioning certificate do not close those gaps. M stays inside the engine.","",
  "The installed cost helper prints after admission and before model uploads, including",
  "cached fits. options(dsvert.cost.only=TRUE) stops there. Full cold/reused estimates,",
  "owner memory preflight and full-fit actual-versus-estimated accounting remain unknown.")
writeLines(lines,args[2])
