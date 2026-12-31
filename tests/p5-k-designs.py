"""Import step-K evidence without promoting kernels to complete model fits.

Usage: python3 tests/p5-k-designs.py SCRATCH SERVER_LEDGER GATE SCENARIOS
Historical ledgers and all workload decisions remain unchanged.
"""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import sys


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate(result, kind):
    if result.get("production_release") is not False:
        raise ValueError("a numerical fixture cannot authorize production")
    if result.get("owners") not in (2, 3) or not 100 <= result.get("n", 0) <= 500:
        raise ValueError("outside the small two/three-owner scope")
    errors = result.get("reference_errors", {})
    expected = {
        "working": {"working_coefficient", "working_covariance"},
        "gee-equation": {"score", "bread", "meat", "pearson_pairs", "pearson_square"},
        "cox": {"coefficient", "se", "loglik"},
        "multinom": {"coefficient", "se", "loglik"},
    }[kind]
    if set(errors) != expected or not result.get("reference_method"):
        raise ValueError("incomplete independent R comparison")
    for key, value in errors.items():
        tolerance = 1e-8 * max(1, abs(result["loglik"])) if key == "loglik" else 1e-8
        if not math.isfinite(value) or not 0 <= value < tolerance:
            raise ValueError("R discrepancy exceeds tolerance")
    if kind in ("working", "gee-equation"):
        if result.get("whole_fit_certificate") is not False or result.get("guard_integrated") is not False:
            raise ValueError("conditional kernel promoted to a complete or guarded fit")
        if not result.get("numerical_certificate_scope"):
            raise ValueError("missing conditional certificate scope")
        size = 2 * result["p"] if kind == "working" else sum(len(result[k]) for k in ("score", "bread", "meat", "pearson_pairs")) + 1
        bounds = result.get("absolute_error_bounds", [])
        if len(bounds) != size or any(not 0 <= Fraction(v) < Fraction(1, 100000000) for v in bounds):
            raise ValueError("incomplete kernel error enclosure")
        if kind == "working" and result.get("released_group_values") is not False:
            raise ValueError("nonlinear group release")
        if kind == "gee-equation" and (result.get("released_cluster_values") is not False or result.get("public_structure") is not True):
            raise ValueError("unexpected GEE structure or cluster release")
        return
    cert = result.get("certificate", {})
    if result.get("whole_fit_certificate") is not True or cert.get("Pass") is not True or cert.get("Complete") is not True:
        raise ValueError("incomplete whole-fit certificate")
    for key in ("Coefficient", "StandardError", "Objective"):
        bound = Fraction(cert[key])
        tolerance = Fraction(1, 100000000)
        if key == "Objective":
            tolerance *= max(Fraction(1), abs(Fraction(result["loglik"])) - bound)
        if not 0 <= bound <= tolerance:
            raise ValueError("fit bound exceeds tolerance")
    root = result["root_certificate"]
    if not 0 <= Fraction(root["Contraction"]) < 1 or not 0 <= Fraction(root["Coefficient"]) <= Fraction(root["Radius"]):
        raise ValueError("invalid root certificate")
    if kind == "cox" and result.get("guard_integrated") not in (False, True):
        raise ValueError("missing Cox guard state")
    if kind == "multinom":
        if result.get("classes") not in (3, 4) or result.get("admitted") is not True or result.get("guard_integrated") is not True or result.get("M_released") is not False:
            raise ValueError("private multinomial composition incomplete")
    if kind == "multinom" or result.get("guard_integrated") is True:
        if result.get("admitted") is not True or result.get("M_released") is not False:
            raise ValueError("incomplete guarded fit")
        if result.get("guard_k") != 5 or result.get("guard_tau") != "1/2":
            raise ValueError("guard threshold changed")
        if not result.get("iterations") or any(v.get("guard_pass") is not True or v.get("guard_released_bits") != 1 or v.get("M_released") is not False for v in result["iterations"]):
            raise ValueError("missing per-iterate guard")


def record(root):
    resource = json.loads((root / "resources.json").read_text())
    if resource["wall_seconds"] >= 900 or resource["workers"] != 1 or resource["nice"] != 10 or len(resource["affinity"]) != 1:
        raise ValueError("command exceeds the time/CPU contract")
    if resource["peak_rss_bytes"] > 2_000_000_000 and resource["status"] == "completed":
        raise ValueError("completed trial exceeds memory contract")
    item = {key: resource[key] for key in ("status", "wall_seconds", "core_seconds", "peak_rss_bytes", "workers", "nice", "affinity", "contention", "watchdog_sha256", "script_sha256")}
    item.update(id=root.name, scope="diagnostic-only", fit_price=None, kernel_cost=None)
    if (root / "cancel-note.json").exists():
        item.update(status="cancelled-superseded", note=json.loads((root / "cancel-note.json").read_text())["reason"])
        return item
    if resource["status"] != "completed":
        note = root / "failure-note.json"
        if note.exists():
            item["note"] = json.loads(note.read_text())["reason"]
        return item
    refusal = root / "fixture" / "refusal.json"
    if refusal.exists():
        value = json.loads(refusal.read_text())
        if value.get("admitted") is not False or any(k in value for k in ("coefficients", "se", "loglik")):
            raise ValueError("refusal has fitted output")
        item.update(scope="functional-refusal", result=value)
        return item
    candidates = [(kind, root / "fixture" / (kind + "-results.json")) for kind in ("working", "gee-equation", "cox", "multinom")]
    found = [(kind, path) for kind, path in candidates if path.exists()]
    if len(found) != 1:
        raise ValueError("expected one qualified result")
    kind, path = found[0]
    value = json.loads(path.read_text())
    validate(value, kind)
    binary = root / "binary.json"
    if not binary.exists():
        # Versioned binaries are immutable. Never infer a missing historical
        # binary hash from a different build or from the current source tree.
        binary_path = Path(resource["command"][2])
        if not binary_path.is_file():
            raise ValueError("missing immutable binary evidence")
        binary.write_text(json.dumps({"binary_sha256": sha(binary_path)}) + "\n")
    engines = value.get("iterations", [value.get("engine", {})])
    cost = dict(native_serialized_bytes=value["chain"]["serialized_payload_bytes"] + sum(v["engine_peer_bytes"] for v in engines),
                scheduled_rounds=value["chain"]["scheduled_rounds"] + sum(v["engine_rounds"] for v in engines),
                excludes=["production admission/entry", "real preprocessing", "DSI encoding"])
    scope = "native-conditional-kernel" if kind in ("working", "gee-equation") else "native-numerical-fit"
    if kind == "cox" and not value["guard_integrated"]:
        cost["excludes"].append("integrated Cox guard")
    item.update(scope=scope, kind=kind, result=value, binary_sha256=json.loads(binary.read_text())["binary_sha256"],
                input_sha256=sha(root / "fixture" / "input.json"), result_sha256=sha(path))
    item["kernel_cost" if scope == "native-conditional-kernel" else "fit_price"] = cost
    return item


def family_state(records):
    fits = [r for r in records if r["scope"] == "native-numerical-fit"]
    multi = {(r["result"]["classes"], r["result"]["owners"]) for r in fits if r["kind"] == "multinom"}
    full_multi = {(k, o) for k in (3, 4) for o in (2, 3)} <= multi
    cox = {r["result"]["owners"] for r in fits if r["kind"] == "cox" and r["result"]["guard_integrated"]}
    working = {(r["result"]["family"], r["result"]["scenario"], r["result"]["owners"]) for r in records if r.get("kind") == "working"}
    gee = {(r["result"]["family"], r["result"]["correlation"], r["result"]["owners"]) for r in records if r.get("kind") == "gee-equation"}
    working_state = "all 12 conditional binomial/Poisson working-design cases complete" if len(working) == 12 else "conditional binomial/Poisson general working systems only"
    gee_state = "all 12 public-structure conditional GEE cases complete" if len(gee) == 12 else "public-structure conditional exchangeable/AR1/unstructured equations and sandwich kernels"
    return {
        "GLMM": working_state + "; outer Laplace fitting and conditional-mode certificates pending",
        "PQL": working_state + "; estimated covariance, finite PQL sequence and whole-fit certificate pending",
        "Multinomial": ("small private-cohort covariate fits with per-iterate person guard, three/four classes and both rosters complete" if full_multi else "private-cohort covariate/guard compiler added; all four certified R comparisons not yet complete"),
        "Cox": ("small general-covariate fits with the specified per-iterate weighted-row guard complete for both rosters; production admission and further tie/entry cases pending" if cox == {2, 3} else "general-covariate numerical fits; both certified R comparisons with the integrated guard not yet complete"),
        "Nonlinear GEE": gee_state + "; fitted correlation and whole-fit certificate pending",
    }


def coverage(records):
    groups = {
        "conditional_working": ("working", ("family", "scenario", "owners"), {(f, d, o) for f in ("binomial", "poisson") for d in ("slope", "crossed", "incomplete") for o in (2, 3)}),
        "conditional_gee": ("gee-equation", ("family", "correlation", "owners"), {(f, c, o) for f in ("binomial", "poisson") for c in ("exchangeable", "ar1", "unstructured") for o in (2, 3)}),
        "guarded_multinomial": ("multinom", ("classes", "owners"), {(k, o) for k in (3, 4) for o in (2, 3)}),
        "guarded_cox": ("cox", ("owners",), {(2,), (3,)}),
    }
    result = {}
    for name, (kind, keys, expected) in groups.items():
        found = {tuple(r["result"][key] for key in keys) for r in records
                 if r.get("kind") == kind and (not name.startswith("guarded") or r["result"]["guard_integrated"])}
        result[name] = dict(columns=keys, completed=sorted(found), missing=sorted(expected-found), required=len(expected))
    return result


def main(args):
    scratch, ledger, gate_path, scenarios_path = map(Path, args)
    records = [record(p.parent) for p in sorted(scratch.glob("k-*/resources.json"))]
    state = family_state(records)
    covered = coverage(records)
    ledger.write_text(json.dumps(dict(scope="step-K partial nonlinear generalisation; conditional kernels separated from fits", production_release=False,
                                     piece_a="deferred", entry="unchanged test dealer", family_state=state, coverage=covered, records=records), indent=2) + "\n")
    heading = "## Step K nonlinear general-design state"
    lines = [heading, "", "Step K remains partial. Everything remains unregistered and tests-only; entry retains the test dealer and piece A remains deferred.",
             "No production accepted case changes. All 320 workload decisions remain undecided.",
             "Conditional kernels have no fit price and cannot establish a full GLMM, PQL or correlated GEE fit.",
             "Small-case coverage: " + "; ".join(f"{name.replace('_', ' ')} {len(v['completed'])}/{v['required']}" for name,v in covered.items()) + ".", "",
             "| Family | State |", "| --- | --- |"]
    lines += [f"| {family} | {status} |" for family, status in state.items()]
    lines += ["", "| Trial | Evidence | Status | Native MB | Rounds | Wall s | CPU s | Peak MB |", "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in records:
        cost = r["fit_price"] or r["kernel_cost"]
        size = "—" if cost is None else f'{cost["native_serialized_bytes"]/1e6:.3f}'
        rounds = "—" if cost is None else str(cost["scheduled_rounds"])
        lines.append(f'| {r["id"]} | {r["scope"]} | {r["status"]} | {size} | {rounds} | {r["wall_seconds"]:.2f} | {r["core_seconds"]:.2f} | {r["peak_rss_bytes"]/1e6:.1f} |')
    gate_path.write_text(gate_path.read_text().split(heading)[0].rstrip() + "\n\n" + "\n".join(lines) + "\n")
    heading = "## Phase 5 K: nonlinear general designs, partial"
    lines = [heading, "", "`p5-k-designs.json` records actual completed, failed and cancelled trials; a kernel is not a fitted model.",
             "All additions remain unregistered and tests-only. Entry keeps the dealer; piece A remains deferred.", "",
             "| Family | State and evidence |", "| --- | --- |"]
    tests = dict(GLMM="test-general-working.R", PQL="test-general-working.R", Multinomial="test-general-multinom.R", Cox="test-general-cox.R", **{"Nonlinear GEE": "test-general-gee.R"})
    lines += [f"| {family} | {status}. `tests/p5/{tests[family]}`; completed coverage is in the ledger |" for family, status in state.items()]
    lines += ["| Protected dense inverse and guard fallback | `TestGeneralMatrixInverse` and `TestGeneralGuardInverse` check rational enclosures; `TestGeneralPersonGuardBoundary` checks ordinary values, strict threshold equality and rare-class refusal for both rosters, with no fitted output on refusal |",
              "| Mislabelled evidence | `test-p5-k-designs.py` rejects kernel-to-fit promotion, missing R comparisons, incomplete bounds and missing per-iterate private multinomial guards |"]
    scenarios_path.write_text(scenarios_path.read_text().split(heading)[0].rstrip() + "\n\n" + "\n".join(lines) + "\n")
    print(f"Recorded {len(records)} trials; {sum(r['scope']=='native-numerical-fit' for r in records)} numerical fits, {sum(r['scope']=='native-conditional-kernel' for r in records)} conditional kernels. Workload gates unchanged.")


if __name__ == "__main__":
    main(sys.argv[1:])
