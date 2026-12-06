# Local worker microbenchmark, not a federation or family validation. Public
# synthetic inputs allow an exact byte comparison of the two arithmetic paths.
args <- commandArgs(TRUE)
out <- normalizePath(args[[1L]], mustWork = FALSE)
resident <- identical(args[[2L]], "resident")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
library(dsVert)
library(dsVertClient)
options(dsvert.mpc_binary = Sys.getenv("DSVERT_MPC_BINARY"), dsvert.mpc.worker = TRUE)
source("bench/federation/metrics.R")
metric <- benchmark_metrics(file.path(out, "events.csv"))
get_internal <- function(name) get(name, envir = asNamespace("dsVert"))
call_mpc <- get_internal(".callMpcTool")
results <- list()
for (n in c(1000L, 10000L)) for (p in c(5L, 20L)) {
  ss <- new.env(parent = emptyenv()); ss$.session_id <- paste("worker-bench", n, p, sep = "-")
  values <- rep(c(-.25, .125, .5, -.125), length.out = n*p)
  t <- proc.time()[[3L]]
  convert <- list(values = values, frac_bits = 50L, ring = "ring127")
  metric("phase", paste(n,p,sep="-"), "start")
  invoke <- if (resident) function(command, input) get_internal(".dsvert_share_call")(ss, command, input) else call_mpc
  initial <- invoke("k2-float-to-fp", convert)$fp_data
  result <- initial
  for (iteration in seq_len(20L))
    result <- invoke("k2-fp-add", list(a = result, b = initial, ring = "ring127", frac_bits = 50L))$result
  observed <- invoke("k2-fp-sum", list(fp_data = result, ring = "ring127"))$sum_fp
  elapsed <- proc.time()[[3L]] - t
  metric("phase", paste(n,p,sep="-"), "end", elapsed)
  expected <- call_mpc("k2-float-to-fp", list(values = I(sum(values)*21), frac_bits = 50L, ring = "ring127"))$fp_data
  row <- data.frame(n, p, iterations = 20L, resident, elapsed, identical_bits = identical(observed, expected))
  if (resident) get_internal(".dsvert_share_request")(ss, "close")
  stopifnot(row$identical_bits)
  print(row); results[[length(results)+1L]] <- row
  write.csv(do.call(rbind, results), file.path(out, "worker.csv"), row.names = FALSE)
}
get_internal(".dsvert_mpc_worker_stop")(get_internal(".session_storage")())
