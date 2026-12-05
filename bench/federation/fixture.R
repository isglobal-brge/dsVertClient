# Admin-side fixture provisioning. Each DSLite session has an independent key,
# pinset, source descriptor, and private filesystem root. No protocol is mocked.
provision_federation <- function(parts, directory, binary, worker = TRUE) {
  stopifnot(is.list(parts), length(parts) >= 2L, !is.null(names(parts)))
  dir.create(directory, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  options(dsvert.mpc_binary = binary, dsvert.mpc.worker = worker)
  roots <- file.path(directory, names(parts))
  keys <- lapply(roots, function(root) {
    dir.create(root, recursive = TRUE, showWarnings = FALSE, mode = "0700")
    path <- file.path(root, "identity.seed")
    if (!file.exists(path)) {
      writeLines(jsonlite::base64_enc(openssl::rand_bytes(32L)), path)
      Sys.chmod(path, "0600")
    }
    options(dsvert.identity_seed_path = path, dsvert.state_dir = root)
    dsVert:::.get_identity_keypair()$identity_pk
  })
  names(keys) <- names(parts)
  descriptors <- lapply(parts, function(data) dsVert::dsvertPSISourceDescriptor(
    data, "id", id = "validation", version = "1"))
  opts <- lapply(seq_along(parts), function(i) list(
    dsvert.peer_name = names(parts)[[i]], dsvert.state_dir = roots[[i]],
    dsvert.identity_seed_path = file.path(roots[[i]], "identity.seed"),
    dsvert.trusted_peers = keys[-i],
    dsvert.psi.authorized_sources = list(D = descriptors[[i]])))
  names(opts) <- names(parts)
  config <- DSLite::defaultDSConfiguration(include = "dsVert")
  config$options <- list()
  server <- DSLite::newDSLiteServer(tables = parts, config = config, strict = TRUE)
  assign("dsvert_benchmark_server", server, envir = .GlobalEnv)
  builder <- DSI::newDSLoginBuilder()
  for (site in names(parts)) builder$append(server = site,
    url = "dsvert_benchmark_server", table = site, driver = "DSLiteDriver")
  conns <- DSI::datashield.login(builder$build(), assign = TRUE, symbol = "D")
  # In-process DSLite emulates several custodians in one R worker. Supply each
  # node's administrator options at the connector boundary, never as arguments
  # controlled by the analyst. All DS code, signatures and MPC remain real.
  original_aggregate <- DSI::dsAggregate
  original_assign <- DSI::dsAssignExpr
  diagnostics <- new.env(parent = emptyenv())
  diagnostics$errors <- character()
  site_options <- function(conn) {
    site <- names(conns)[vapply(conns, identical, logical(1L), y = conn)]
    if (length(site) != 1L) stop("Unknown fixture connection")
    opts[[site]]
  }
  testthat::local_mocked_bindings(
    dsAggregate = function(conn, expr, async = TRUE) {
      withr::with_options(site_options(conn),
        withCallingHandlers(original_aggregate(conn, expr, async = async),
          error = function(e) {
            diagnostics$errors <- c(diagnostics$errors, conditionMessage(e))
            message("Custodian fixture: ", conditionMessage(e))
            message("Call path: ", paste(vapply(sys.calls(), function(x)
              if (is.function(x[[1L]])) "<function>" else
                paste(deparse(x[[1L]]), collapse = ""), character(1L)), collapse = " -> "))
          }))
    },
    dsAssignExpr = function(conn, symbol, expr, async = TRUE) {
      withr::with_options(site_options(conn),
        withCallingHandlers(original_assign(conn, symbol, expr, async = async),
          error = function(e) {
            diagnostics$errors <- c(diagnostics$errors, conditionMessage(e))
            message("Custodian assignment fixture: ", conditionMessage(e))
          }))
    }, .package = "DSI", .env = parent.frame())
  list(conns = conns, server = server, options = opts, diagnostics = diagnostics)
}

# A successful transport run is insufficient: require numerical parity and
# convergence before the fixture returns a successful process status.
validate_comparison <- function(row, tolerance, check_se = TRUE) {
  row$tolerance <- tolerance
  errors <- row$coefficient_error
  if (isTRUE(check_se)) errors <- c(errors, row$se_error)
  if (identical(row$status, "ok") &&
      (!isTRUE(row$converged) || any(!is.finite(errors)) ||
       any(errors > tolerance))) row$status <- "reference tolerance or convergence not met"
  row
}
