"""Import small step-J design checks without changing any workload gate decision.

Usage: python3 tests/p5-j-designs.py SCRATCH SERVER_LEDGER GATE
Only completed R comparisons with complete numerical certificates are evidence.
Interrupted or failed attempts retain diagnostics and never gain a fit price.
"""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_result(result):
    if result.get("family") not in ("gaussian-general-slope", "gaussian-general-crossed"):
        raise ValueError("unimplemented step-J family")
    if result.get("production_release") is not False or result.get("whole_fit_certificate") is not True:
        raise ValueError("expected a tests-only whole-fit certificate")
    if result.get("owners") not in (2, 3) or not 100 <= result.get("n", 0) <= 500:
        raise ValueError("design check outside the small two/three-owner scope")
    cert = result.get("certificate", {})
    if cert.get("Pass") is not True or cert.get("Complete") is not True:
        raise ValueError("incomplete numerical certificate")
    errors = result.get("reference_errors", {})
    if set(errors) != {"coefficient", "variance", "se", "loglik"}:
        raise ValueError("missing R reference component")
    objective = result["loglik"]
    if not math.isfinite(objective):
        raise ValueError("nonfinite likelihood")
    for key, value in errors.items():
        tolerance = 1e-8 * max(1, abs(objective)) if key == "loglik" else 1e-8
        if not math.isfinite(value) or not 0 <= value < tolerance:
            raise ValueError("R discrepancy exceeds tolerance")
    for key in ("Coefficient", "StandardError", "Objective"):
        value = Fraction(cert[key])
        tolerance = Fraction(1, 100000000)
        if key == "Objective":
            tolerance *= max(Fraction(1), abs(Fraction(objective)) - value)
        if not 0 <= value <= tolerance:
            raise ValueError("numerical bound exceeds tolerance")
    root = result.get("root_certificate", {})
    if not 0 <= Fraction(root["Contraction"]) < 1:
        raise ValueError("unproved contraction")
    if not 0 <= Fraction(root["Coefficient"]) <= Fraction(root["Radius"]):
        raise ValueError("root leaves certified ball")
    if not result.get("reference_method") or not result.get("unrefined_lmer_errors"):
        raise ValueError("qualified R reference must retain raw discrepancies")


def read_record(root):
    resource = json.loads((root / "resources.json").read_text())
    if resource["wall_seconds"] >= 900 or resource["workers"] != 1 or resource["nice"] != 10 or len(resource["affinity"]) != 1:
        raise ValueError("design check exceeds command or CPU contract")
    if resource["peak_rss_bytes"] > 2_000_000_000:
        raise ValueError("design check exceeds memory contract")
    record = {key: resource[key] for key in (
        "status", "wall_seconds", "core_seconds", "peak_rss_bytes", "workers", "nice",
        "watchdog_sha256", "script_sha256", "affinity", "available_cpus", "contention")}
    record.update(id=root.name, scope="diagnostic-only", price=None)
    note = root / "cancel-note.json"
    if note.exists():
        record.update(status="cancelled-superseded", note=json.loads(note.read_text())["reason"])
        return record
    if resource["status"] != "completed":
        return record
    if (root / "fixture" / "refusal.json").exists():
        record.update(scope="functional-refusal", result=json.loads((root / "fixture" / "refusal.json").read_text()))
        return record
    path = root / "fixture" / "mixed-results.json"
    result = json.loads(path.read_text())
    check_result(result)
    record.update(scope="native-numerical-fit", result=result,
                  input_sha256=digest(root / "fixture" / "input.json"), result_sha256=digest(path),
                  binary_sha256=json.loads((root / "binary.json").read_text())["binary_sha256"],
                  price=dict(native_serialized_bytes=result["chain"]["serialized_payload_bytes"],
                             scheduled_rounds=result["chain"]["scheduled_rounds"],
                             excludes=["production admission/entry", "integrated influence guard", "DSI encoding"]))
    return record


def main(args):
    scratch, ledger, gate_path = map(Path, args)
    records = [read_record(p.parent) for p in sorted(scratch.glob("j-*/resources.json"))]
    complete = [r for r in records if r["scope"] == "native-numerical-fit"]
    coverage = {(r["result"].get("scenario"), r["result"]["owners"]) for r in complete}
    required = {(s, o) for s in ("slope", "crossed", "unbalanced") for o in (2, 3)}
    if not required <= coverage:
        raise ValueError("general Gaussian milestone requires all six R/certificate checks")
    state = {
        "GLMM": "partial: general Gaussian fixed designs, correlated slopes, unbalanced and incomplete crossings; nonlinear generalisation pending",
        "PQL": "restricted step-I paired signed design only; arbitrary designs pending",
        "Multinomial": "private intercept fixture and separate covariate fixtures; combined private guard/covariates for three/four classes pending",
        "Cox": "restricted two-column certified fixtures; arbitrary covariates and integrated guard pending",
        "Nonlinear GEE": "independence fixture only; exchangeable, public-structure AR1 and unstructured fits pending",
    }
    ledger.write_text(json.dumps(dict(scope="step-J tests-only partial family generalisation", family_state=state,
                                     production_release=False, piece_a="deferred", entry="unchanged test dealer",
                                     records=records), indent=2) + "\n")
    heading = "## Step J general-design state"
    gate = gate_path.read_text().split(heading)[0].rstrip()
    lines = [heading, "", "Step J remains partial. No endpoint is registered and no production accepted case changes.",
             "Entry keeps the test dealer; piece A remains deferred. All 320 workload decisions remain undecided.",
             "These small numerical checks do not price or extrapolate an n=100,000 fit.", "",
             "| Family | Two and three owners |", "| --- | --- |"]
    lines += [f"| {family} | {status} |" for family, status in state.items()]
    lines += ["", "Gaussian references independently refine lmer's own REML deviance. Raw discrepancies remain in the ledger.",
              "Certificates enclose interior stationary fits; variance boundaries, small-cell protected fitting and the integrated guard remain pending.",
              "", "| Trial | Status | Native MB | Rounds | Wall s | CPU s | Peak MB |",
              "| --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in records:
        price = r["price"]
        size = "—" if price is None else f'{price["native_serialized_bytes"]/1e6:.3f}'
        rounds = "—" if price is None else str(price["scheduled_rounds"])
        lines.append(f'| {r["id"]} | {r["status"]} | {size} | {rounds} | {r["wall_seconds"]:.2f} | {r["core_seconds"]:.2f} | {r["peak_rss_bytes"]/1e6:.1f} |')
    gate_path.write_text(gate + "\n\n" + "\n".join(lines) + "\n")
    print(f"Recorded {len(records)} trials, {len(complete)} certified R comparisons; all five family states remain explicit.")


if __name__ == "__main__":
    main(sys.argv[1:])
