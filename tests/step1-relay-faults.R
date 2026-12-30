# Relay faults in the server match (hello, bind, confirm). The analyst's client relays every message between servers, so
# each fault below must stop the session before any identifier is processed, or be harmless. Run from the package root:
#   DSVERT_TEST_ROOT=$(mktemp -d) Rscript tests/step1-relay-faults.R
source("tests/step1-fixture.R")
tok <- dsVertClient:::.vert_token; untok <- dsVertClient:::.vert_untoken; req <- dsVertClient:::.vert_request
parts <- list(A = data.frame(id = 1:10), B = data.frame(id = 1:10), C = data.frame(id = 1:10))
root <- Sys.getenv("DSVERT_TEST_ROOT"); stopifnot(nzchar(root))
results <- character(); failed <- 0L
check <- function(label, value, expect) {   # expect: "ok", or a regular expression that the refusal must match
  got <- if (inherits(value, "error")) gsub("\\s+", " ", conditionMessage(value)) else "ok"
  pass <- if (identical(expect, "ok")) identical(got, "ok") else !identical(got, "ok") && grepl(expect, got)
  if (!pass) failed <<- failed + 1L
  results[[label]] <<- sprintf("%s  %-60s %s", if (pass) "PASS" else "FAIL", label, substr(got, 1, 120))
}
attempt <- function(expr) tryCatch({ force(expr); "ok" }, error = identity)
new_session <- function() paste0("align-", paste(format(openssl::rand_bytes(16)), collapse = ""))
hello <- function(fx, sites, session = new_session()) {
  h <- req(fx$conns[sites], setNames(lapply(sites, function(s) call("vertHelloDS", data = "D", id = "id", session = session)), sites))
  list(session = session, sites = sites, hello = lapply(h, `[[`, "hello"), key = vapply(h, `[[`, "", "key"))
}
plan_of <- function(st, sites = st$sites, label = identity) list(purpose = "alignment", open = "common-count",
  members = lapply(sites, function(s) list(key = st$key[[s]], connection = label(s), data = "D", id = "id")))
bind <- function(fx, st, site, hellos = unname(st$hello[st$sites]), plan = plan_of(st))
  req(fx$conns[site], setNames(list(call("vertBindDS", session = st$session, hellos = tok(hellos), plan = tok(plan))), site))[[site]]
inbox <- function(st, bound, to) { from <- setdiff(names(bound), to)
  setNames(lapply(from, function(s) bound[[s]]$messages[[st$key[[to]]]]), st$key[from]) }
confirm <- function(fx, st, site, messages)
  req(fx$conns[site], setNames(list(call("vertConfirmDS", session = st$session, messages = tok(messages))), site))[[site]]
bind_all <- function(fx, st) setNames(lapply(st$sites, function(s) bind(fx, st, s)), st$sites)
confirm_all <- function(fx, st, bound, tamper = function(to, m) m)
  for (s in st$sites) confirm(fx, st, s, tamper(s, inbox(st, bound, s)))
match_people <- function(fx, st, site)
  req(fx$conns[site], setNames(list(call("vertAlignDS", session = st$session, value = tok(list(Action = "prepare")))), site))
close_all <- function(fx, st) invisible(req(fx$conns[st$sites], setNames(lapply(st$sites, function(s)
  call("vertCloseDS", session = st$session)), st$sites)))
flip <- function(token) { i <- nchar(token) %/% 2; ch <- substr(token, i, i)
  substr(token, i, i) <- if (ch == "A") "B" else "A"; token }

# A refusal ends that server's runtime for the login (a fresh login is required), so every case gets its own login.
all3 <- c("A", "B", "C"); n_case <- 0L
case <- function(label, expect, body) {
  n_case <<- n_case + 1L; fx <- step1_fixture(parts, file.path(root, sprintf("case%02d", n_case)))
  check(label, attempt(body(fx)), expect); fx$cleanup() }
after <- function(fx, st, fault) { try(fault, silent = TRUE); match_people(fx, st, "B") }   # does another server go on?

case("honest session with three servers, then matching", "ok", function(fx) {
  st <- hello(fx, all3); confirm_all(fx, st, bind_all(fx, st)); match_people(fx, st, "A") })
case("hellos decoded and re-encoded unchanged (control)", "ok", function(fx) {
  st <- hello(fx, all3); st$hello <- lapply(st$hello, function(h) tok(untok(h))); confirm_all(fx, st, bind_all(fx, st)) })
case("a hello changed on the way", "could not confirm its identity", function(fx) {
  st <- hello(fx, all3); h <- untok(st$hello$C); h$body$data <- "E"; st$hello$C <- tok(h); bind(fx, st, "A") })
case("a known public key presented without its private key", "could not confirm its identity", function(fx) {
  st <- hello(fx, all3); h <- untok(st$hello$C); h$body$key <- st$key[["A"]]; st$hello$C <- tok(h); bind(fx, st, "B") })
case("a hello taken from another session", "could not confirm its identity", function(fx) {
  st <- hello(fx, all3); st$hello$C <- hello(fx, "C")$hello$C; bind(fx, st, "A") })
case("the same server listed twice", "appears more than once", function(fx) {
  st <- hello(fx, all3); bind(fx, st, "A", unname(st$hello[c("A", "B", "C", "C")]), plan_of(st, c("A", "B", "C", "C"))) })
case("the plan names another table for one server", "does not match the servers' hellos", function(fx) {
  st <- hello(fx, all3); p <- plan_of(st); p$members[[3]]$data <- "E"; bind(fx, st, "A", plan = p) })
case("the plan asks to open something else", "Invalid alignment plan", function(fx) {
  st <- hello(fx, all3); p <- plan_of(st); p$open <- "rows"; bind(fx, st, "A", plan = p) })
case("a hello without its place in the plan", "Invalid alignment plan", function(fx) {
  st <- hello(fx, all3); bind(fx, st, "A", plan = plan_of(st, c("A", "B"))) })
case("a confirmation dropped on the way", "must confirm this session", function(fx) {
  st <- hello(fx, all3); confirm_all(fx, st, bind_all(fx, st), function(to, m) if (to == "A") m[1] else m) })
# Binary packets put the routing fields first: a character changed halfway lands in them.
case("a confirmation changed on the way", "does not belong to the expected server, step or number", function(fx) {
  st <- hello(fx, all3); confirm_all(fx, st, bind_all(fx, st), function(to, m) { if (to == "A") m[[1]] <- flip(m[[1]]); m }) })
case("a confirmation delivered to the wrong server", "does not belong to the expected server", function(fx) {
  st <- hello(fx, all3); bound <- bind_all(fx, st)
  confirm_all(fx, st, bound, function(to, m) { if (to == "A") m[[st$key[["B"]]]] <- bound$B$messages[[st$key[["C"]]]]; m }) })
case("other servers refuse matching after that fault", "Confirm every server", function(fx) {
  st <- hello(fx, all3); bound <- bind_all(fx, st)
  after(fx, st, confirm_all(fx, st, bound, function(to, m) { if (to == "A") m[[st$key[["B"]]]] <- bound$B$messages[[st$key[["C"]]]]; m })) })
case("a confirmation replayed in the same session", "does not belong to the expected server, step or number", function(fx) {
  st <- hello(fx, all3); bound <- bind_all(fx, st); confirm_all(fx, st, bound); confirm(fx, st, "A", inbox(st, bound, "A")) })
case("confirmations of one session delivered in another", "different session hellos or plans, or a message was changed", function(fx) {
  s1 <- hello(fx, all3); s2 <- hello(fx, all3); b1 <- bind_all(fx, s1); bind_all(fx, s2); confirm(fx, s2, "A", inbox(s1, b1, "A")) })
case("servers shown different plans (split view)", "different session hellos or plans, or a message was changed", function(fx) {
  st <- hello(fx, all3)
  bound <- list(A = bind(fx, st, "A"), B = bind(fx, st, "B", plan = plan_of(st, label = function(s) paste0(s, "2"))), C = bind(fx, st, "C"))
  confirm_all(fx, st, bound) })
case("one server shown a federation without the third", "different session hellos or plans, or a message was changed", function(fx) {
  st <- hello(fx, all3)
  bound <- list(A = bind(fx, st, "A"), B = bind(fx, st, "B", unname(st$hello[c("A", "B")]), plan_of(st, c("A", "B"))), C = bind(fx, st, "C"))
  confirm(fx, st, "A", inbox(st, bound, "A")) })
replay <- function(fx) {   # an absent server, replayed from an earlier session that had the same name
  old <- hello(fx, all3); old_bound <- bind_all(fx, old); confirm_all(fx, old, old_bound); close_all(fx, old)
  st <- hello(fx, c("A", "B"), old$session); st$sites <- all3; st$hello$C <- old$hello$C; st$key[["C"]] <- old$key[["C"]]
  bound <- list(A = bind(fx, st, "A"), B = bind(fx, st, "B"), C = list(messages = old_bound$C$messages))
  list(st = st, bound = bound) }
case("an absent server replayed from an earlier session with the same name", "different session hellos or plans, or a message was changed",
  function(fx) { r <- replay(fx); confirm(fx, r$st, "A", inbox(r$st, r$bound, "A")) })
case("other servers refuse matching after that replay", "Confirm every server", function(fx) {
  r <- replay(fx); after(fx, r$st, confirm(fx, r$st, "A", inbox(r$st, r$bound, "A"))) })

# The lists, one fresh login each, changed before the first dsVert call of the session pins them.
with_lists <- function(name, change, expect, label) {
  f <- step1_fixture(parts, file.path(root, name)); change(f)
  check(label, attempt(dsVertClient:::.vert_start("D", "id", f$conns)), expect); f$cleanup() }
with_lists("unlisted", function(f) f$policy$trusted$A <- setdiff(f$policy$trusted$A, f$keys[["C"]]),
  "Connection 'C'.*not recognised", "a server that one other server does not list")
with_lists("oneway", function(f) f$policy$trusted$B <- setdiff(f$policy$trusted$B, f$keys[["A"]]),
  "Connection 'A'.*not recognised", "recognition in one direction only")
with_lists("own", function(f) f$policy$trusted$A <- c(f$policy$trusted$A, f$keys[["A"]]), "ok", "a server's own key in its list (harmless)")
with_lists("twice", function(f) f$policy$trusted$A <- c(f$policy$trusted$A, f$keys[["B"]]), "ok", "a key listed twice (harmless)")
with_lists("onefolder", function(f) { e <- environment(f$cleanup); r <- get("roots", e); r[["B"]] <- r[["A"]]; assign("roots", r, envir = e) },
  "appears more than once", "two connections to one server identity")

cat(results, sep = "\n"); cat(sprintf("\n%d of %d cases as expected\n", length(results) - failed, length(results)))
if (failed) quit(status = 1)
