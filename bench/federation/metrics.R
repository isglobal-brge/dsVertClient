# Opt-in benchmark instrumentation. No data, expressions, handles or keys are
# logged. Events are flushed individually so an external timeout retains work.
benchmark_metrics <- function(path) {
  epoch <- proc.time()[[3L]]
  emit <- function(kind, name, event, seconds = NA_real_, request_bytes = 0,
                   response_bytes = 0, cycles = 0, sites = 0) {
    row <- data.frame(kind, name, event, elapsed = proc.time()[[3L]] - epoch,
      seconds, request_bytes, response_bytes, cycles, sites)
    write.table(row, path, append = file.exists(path), sep = ",",
      row.names = FALSE, col.names = !file.exists(path), quote = TRUE)
    invisible(NULL)
  }
  options(dsvert.bench.emit = emit)
  trace(".dsvert_mpc_worker_call", where = asNamespace("dsVert"), print = FALSE,
    tracer = quote({
      .bench_started <- proc.time()[[3L]]
      getOption("dsvert.bench.emit")("worker", command, "start")
    }), exit = quote({
      getOption("dsvert.bench.emit")("worker", command, "end",
        proc.time()[[3L]] - .bench_started,
        if (exists("request", inherits = FALSE)) length(request) + 4 else 0,
        if (exists("response", inherits = FALSE)) length(response) + 4 else 0)
    }))
  trace(".dsvert_dsi_direct_aggregate", where = asNamespace("dsVertClient"),
    print = FALSE, tracer = quote({
      .bench_started <- proc.time()[[3L]]
      .bench_calls <- if (is.call(expr)) rep(list(expr), length(conns)) else expr
      .bench_name <- paste(unique(vapply(.bench_calls,
        function(x) as.character(x[[1L]]), character(1L))), collapse = "+")
      # This is the existing conservative expression-size bound. DSLite has
      # no HTTP wire; do not describe this counter as measured network bytes.
      .bench_request <- sum(vapply(.bench_calls,
        .dsvert_dsi_expression_bytes, numeric(1L)))
      getOption("dsvert.bench.emit")("datashield", .bench_name, "start",
        request_bytes = .bench_request, cycles = 1, sites = length(conns))
    }), exit = quote({
      getOption("dsvert.bench.emit")("datashield", .bench_name, "end",
        proc.time()[[3L]] - .bench_started,
        response_bytes = length(serialize(returnValue(), NULL, version = 3)))
    }))
  for (name in c(".dsvert_shared_product", ".ring127_vecmul",
                 ".dsvert_glm_information")) {
    if (!exists(name, asNamespace("dsVertClient"), inherits = FALSE)) next
    trace(name, where = asNamespace("dsVertClient"), print = FALSE,
      tracer = substitute({
        .bench_started <- proc.time()[[3L]]
        getOption("dsvert.bench.emit")("primitive", NAME, "start")
      }, list(NAME = name)), exit = substitute({
        getOption("dsvert.bench.emit")("primitive", NAME, "end",
          proc.time()[[3L]] - .bench_started)
      }, list(NAME = name)))
  }
  emit
}
