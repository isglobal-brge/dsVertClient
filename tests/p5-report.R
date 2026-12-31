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
  "Milestones 3b, 4, 5 and 6 remain incomplete. No phase-5 real-data endpoint is registered.",
  "The cold n=100,000, p=20 target is 3,600 seconds, 100 GB decimal DSI traffic and",
  "2 GB decimal process-tree RSS on one CPU. Statuses apply to this implementation",
  "and public workload; no catalogue family is removed. Unknown work is not zero.", "",
  "The n=100,000 gate has no complete current fitted-model price, so none is go.",
  "Piece C is implemented in tests for both owner rosters: GEE converts cluster",
  "scores to lane shares, then uses local terms and ordinary pair cross sums.",
  "Cox's score uses zero engine aggregation products; final means use E*p.",
  "Piece B provides checked field-to-integer exits. Piece A is unimplemented.",
  "Small two-/three-owner Cox and nonlinear independence GEE fits have numerical certificates",
  "and R parity; production admission/entry, general fit coverage and full-scale prices",
  "remain unknown. The range-sized MASCOT floor uses tau=4, a minimum 128-bit",
  "field and checked OT. Both base64 relay legs are counted:",
  "owners*(owners-1)*(4*128*128+9*128^2)/8*8/3 bytes/product.",
  "Actual complete-graph field sizes and all remaining work stay unpriced.", "",
  "| Family / public workload | Two owners | Three owners | Traffic floor GB (2 / 3) |",
  "| --- | --- | --- | --- |")
selected <- Filter(function(x)x$n==100000L,grid)
for(family in unique(vapply(selected,`[[`,character(1),"family"))) {
  w <- Filter(function(x)x$family==family,selected)
  floor <- paste(vapply(w,function(x)if(x$derived_lower_bytes>0)sprintf("%.3f",x$derived_lower_bytes/1e9) else "unknown",character(1)),collapse=" / ")
  lines <- c(lines,sprintf("| %s | %s | %s | %s |",family,w[[1]]$status,w[[2]]$status,floor))
}
lines <- c(lines,"","The JSON ledger retains the four row sizes and both owner rosters. Pass counts",
  "are declared budgets, not universal convergence bounds. Draft-2 family reductions",
  "are recorded; complete implemented operation graphs and production entry are absent.","",
  "Historical engine-only sandwich and E*p*(p+1)/2 floors no longer apply to",
  "the piece-C candidate. Their removal is not a measured full-fit saving.",
  "Piece A is deferred; the C/B composition remains tests-only pending outside review.","",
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
  "| Primitive | Backend | Owners | Batch | CPUs | Working MiB/owner | Change | Field bits / bit backend | Trials | CPU s/unit | DSI MB/unit | Batch wall s | Rounds/batch | Peak MB | Binary hash / relay |",
  "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
for(s in prices$engine_summaries)lines <- c(lines,sprintf("| %s | %s | %d | %d | %d | %d | %d | %s | %d | %.5f | %.5f | %.3f | %d | %.1f | %s |",
  s$primitive,s$backend,s$owners,s$batch,s$workers,s$working_memory_bytes/2^20,s$denominator_change,paste(s$field_bits,if(is.null(s$bit_backend))"arithmetic" else s$bit_backend,sep=" / "),s$trials,s$seconds_per_unit,s$dsi_bytes_per_unit/1e6,
  s$online_wall_seconds,s$relay_rounds,s$process_tree_peak_rss_bytes/1e6,paste(substr(s$version,1,10),s$relay_profile,sep=" / ")))
lines <- c(lines,"","Current step-C native binary measurements are separate from DSI prices:","",
  "| Owners | AND batch | Native peer MB | Rounds | Whole-process CPU s | Wall s | Peak MB |",
  "| --- | --- | --- | --- | --- | --- | --- |")
for(r in prices$native_binary_records)lines <- c(lines,sprintf("| %d | %d | %.3f | %d | %.3f | %.3f | %.1f |",
  r$owners,r$batch,r$raw_peer_bytes/1e6,r$rounds,r$process_tree_core_seconds,r$process_tree_wall_seconds,r$process_tree_peak_rss_bytes/1e6))
lines <- c(lines,"","Each row includes fresh binary authentication/triple preprocessing and checked ANDs.",
  "CPU covers native arithmetic-session setup too; peer bytes exclude that setup and all",
  "federation/R/DSI encoding. These single observations cannot price a fitted model.","",
  "The real two-owner 1,024-item, 3-bit edaBit generation fixture passes natively.",
  "The cold two-owner truncation with real edaBits exceeded the DSLite time limit:",
  "its partial traffic is a censor, not a completed or amortized truncation price.")
lines <- c(lines,"","## Steps D/E: actual 1,024-item requests", "",
  "Each request pays for real MASCOT, Tinier and checked daBits at both mask widths.",
  "A censored batch has no per-unit price; its partial bytes are not divided by 1,024.",
  "The matched step-C arithmetic baseline at two owners is 39.541 MB/truncation",
  "(152 bits, median 30.17 s, 94 rounds) and 38.428 MB/comparison (128 bits,",
  "median 29.04 s, 310 rounds). Those are completed single-request prices.","",
  "| DSI batch | Status | Wall s/unit if complete | MB/unit if complete | Rounds/batch if complete |",
  "| --- | --- | --- | --- | --- |")
for(r in Filter(function(r)grepl("^bench-[de]-",r$id),prices$engine_records)) {
  completed <- identical(r$status,"completed")
  lines <- c(lines,sprintf("| %s, %d owners, N=%d | %s | %s | %s | %s |",
    r$primitive,r$owners,r$batch,r$status,
    if(completed)sprintf("%.4f",r$wall_seconds_per_unit) else "unknown",
    if(completed)sprintf("%.4f",r$dsi_bytes_per_unit/1e6) else "unknown",
    if(completed)as.character(r$relay_rounds) else "unknown"))
}
lines <- c(lines,"","Native batches omit federation and DSI encoding; they cannot establish a DSI saving.","",
  "| Native batch | Status | CPUs | Field bits | Wall s/unit if complete | Peer MB/unit if complete | Rounds/batch if complete |",
  "| --- | --- | --- | --- | --- | --- | --- |")
for(r in prices$native_integer_records) {
  completed <- identical(r$status,"completed")
  lines <- c(lines,sprintf("| %s, %d owners, N=%d | %s | %d | %s | %s | %s | %s |",
    r$primitive,r$owners,r$batch,r$status,r$workers,if(is.null(r$field_bits))"unknown" else as.character(r$field_bits),
    if(completed)sprintf("%.4f",r$wall_seconds_per_unit) else "unknown",
    if(completed)sprintf("%.4f",r$raw_bytes_per_unit/1e6) else "unknown",
    if(completed)as.character(r$rounds) else "unknown"))
}
lines <- c(lines,"","CPU, peak RSS, hashes, affinities and host contention remain in the JSON observations.",
  "Native and DSI trials used recorded CPU allocations on a shared host. Their wall times",
  "are not a controlled comparison with the earlier baseline. Measured two-owner f=40 profiles with at least 1,024 requests now select edaBits; other profiles retain arithmetic bits.")
lines <- c(lines,"","## Step F: native numerical-fit observations", "",
  "These are complete numerical-stage prices only when the watchdog and the R",
  "reference/certificate checks both finish. Real MASCOT rows include every engine",
  "preprocessing operation except the expressly retained step-11 test dealer.",
  "Dealer rows remain distinct. GEE independence polynomials need no engine product.",
  "Production admission and entry remain absent. Completed GEE rows distinguish real",
  "MASCOT guards from dealer guards; neither makes a production or n=100,000 price.",
  "Native serialized chain plus peer bytes omit federation/DSI encoding.", "",
  "| Trial | Status | CPUs | Native MB if complete | Native rounds if complete | Wall s | CPU s | Peak MB |",
  "| --- | --- | --- | --- | --- | --- | --- | --- |")
for(r in prices$native_fit_records) {
  completed <- identical(r$status,"completed")
  lines <- c(lines,sprintf("| %s | %s | %d | %s | %s | %.2f | %.2f | %.1f |",
    r$id,r$status,r$workers,
    if(completed)sprintf("%.3f",r$native_serialized_bytes/1e6) else "unknown",
    if(completed)as.character(r$native_scheduled_rounds) else "unknown",
    r$process_tree_wall_seconds,r$process_tree_core_seconds,r$process_tree_peak_rss_bytes/1e6))
}
lines <- c(lines,"","The ledger retains binary/harness/watchdog hashes, affinity, host contention,",
  "certificate bounds and R discrepancies. Censored work never earns a unit price.",
  "All 320 gate rows remain undecided. GEE now checks start-band coverage and",
  "current weights before final output. The guard contracts fourth moments and tests",
  "the largest k-1 leverages in its standalone fallback. The GEE public schedules",
  "require the stronger aggregate predicate and omit unused fallback work. M stays",
  "inside and only one bit exits per guard. Exact-tie trial status is retained above.")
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
  "The historical baseline uses arithmetic PRandBit/PRandM. The measured two-owner batch profiles now default to edaBits.","",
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
  "These step-B medians predate the 192-row padding repair. They cannot price the current extension or a usable MPC primitive.","",
  "| Owners | Labels/pair | CPUs | Core us/label | Extension ms | Base OT ms | Raw bytes/label |",
  "| --- | --- | --- | --- | --- | --- | --- |")
for(s in prices$native_summaries)lines <- c(lines,sprintf("| %d | %d | %d | %.3f | %.3f | %.3f | %.4f |",
  s$owners,s$batch,s$workers,1e6*s$extension_core_seconds_per_label,1e3*s$extension_batch_wall_seconds,
  1e3*s$base_ot_wall_seconds,s$raw_extension_bytes_per_label))
lines <- c(lines,"","All ordered pairs execute. Native bytes cover U/check only, excluding base-OT",
  "framing, field correlations, federation envelopes and DSI requests/replies.","",
  "| Speed lever | Evidence / status |","| --- | --- |",
  "| Batch 1/64/1,024/16,384 | Full native grid; DSI completed/censored points above, without extrapolating censored trials |",
  "| Range-sized field | Complete public intermediate and mask bounds select the prime; measured product fixtures use 128 bits, truncation 152, comparison 128. No complete fit is assumed to fit 128 bits |",
  "| Tinier / edaBits | Literal batch 1,024 at each width, with full checks. Completed native batches yield native amortized prices only. Strict DSI censors remain unpriced; edaBits are default only for completed two-owner native profiles |",
  "| Working memory | Per-owner generation allowances remain separate from sampled whole-process RSS. The larger-budget experiment retains the same decimal 2 GB watchdog |",
  "| Numerical product levels | Independent carry-tree/reciprocal products share a preprocessing batch, with sacrifice unchanged. The two-owner comparison baseline used 3,005 rounds; batched fixtures use 345. Binary hashes keep their prices separate |",
  "| Opaque payload last | Relay profiles distinguish the merged strict-parser improvement from the original argument order; counts and checks are unchanged |",
  "| Single-literal relay envelope | Separate profile for the later merged operation envelope; measured independently, without changing native messages |",
  "| Process-tree CPUs 1/2/4 | DSI product observations above; each owner has one thread, so four CPUs permit client plus three owners to overlap. Native per-owner kernels remain capped at two |",
  "| Base-seed reuse | First/reused native timings and MASCOT same-session COPE/ROT setup; never reused across sessions |",
  "| Preprocess ahead | In-session triple prefill measured as idle-to-ready; later fetch consumes each item once; total bytes remain charged |",
  "| Warm reciprocal / damping | Exact two/three-owner functional bounds; DSI rows distinguish zero change from bands 1/4 and identify dealer versus MASCOT preprocessing |",
  "| Recorded time grouping | E=100/1,000/10,000 reductions and gate floors; complete protected-fit timing awaits entry |",
  "| Free Cox first pass | The synthetic two-owner protected fit starts at beta zero with owner-supplied risk-count reciprocals; zero cold engine reciprocals. Test-dealer timings are not MASCOT fit prices |",
  "| Silent OT/VOLE | No specified approved backend; unmeasured |",
  "| CRT LowGear | Unpublished variant awaits reviewer specification; unimplemented |",
  "| Dropped-bit truncation | Reviewer-specified variant unavailable; baseline authenticates the full mask |","",
  "## Remaining completion dependencies", "",
  "Tinier, checked daBits and Escudero edaBits are implemented. Completed native",
  "batches and all strict-DSLite observations are listed separately above.",
  "Piece C passes synthetic GEE sandwich and Cox moment comparisons for two",
  "and three owners; piece B exits satisfy the declared range condition.",
  "The two-owner Breslow Cox fixtures compose MASCOT reciprocals, protected",
  "means/logs and chain releases with whole-fit numerical certificates. Entry",
  "retains the test dealer. GEE includes protected start and final guards.",
  "Its scope is small unit-weight, zero-offset synthetic fixtures with ties and",
  "strata. Production entry, general family and guard",
  "composition, packed-scale cost and outside review remain completion dependencies.",
  "No phase-5 real-data endpoint is registered. M stays inside the engine.", "",
  "The installed cost helper is silent by default and retains the estimate attribute,",
  "including cached fits. options(dsvert.cost.show=TRUE) displays a short summary;",
  "options(dsvert.cost.only=TRUE) displays it and stops before model uploads. Full cold/reused estimates,",
  "owner memory preflight and full-fit actual-versus-estimated accounting remain unknown.")
writeLines(lines,args[2])
