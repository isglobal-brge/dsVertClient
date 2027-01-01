"""Import completed step-L comparisons and keep unfinished work explicit.

Usage: python3 tests/p5-l-fits.py SCRATCH LEDGER GATE SCENARIOS
No workload decision, registration or accepted production case is changed.
"""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reference_completion(root, resource):
    """Complete an R-only retry without concealing or rerunning the native fit."""
    path = root / "reference" / "resources.json"
    if not path.exists():
        return resource
    retry = json.loads(path.read_text())
    if retry["status"] != "completed":
        return resource
    source = json.loads((root / "reference-source.json").read_text())
    expected = {"resources.json", "fixture/input.json", "fixture/output.json", "fixture/native.log"}
    if set(source) != expected or any(digest(root / p) != h for p, h in source.items()):
        raise ValueError("reference retry changed its native evidence")
    if retry["command"][-1] != "reference-only" or retry["command"][2:-1] != resource["command"][2:]:
        raise ValueError("reference retry used a different fixture or binary")
    if retry["workers"] != 1 or retry["nice"] != 10 or retry["affinity"] != resource["affinity"] or retry["peak_rss_bytes"] > 2_000_000_000:
        raise ValueError("reference retry exceeds resource contract")
    if "\nPASS\n" not in (root / "fixture" / "native.log").read_text():
        raise ValueError("reference retry has no completed native test")
    combined = resource.copy()
    combined["original_status"] = resource["status"]
    combined["reference_retry"] = {k: retry[k] for k in ("status", "wall_seconds", "core_seconds", "peak_rss_bytes", "watchdog_sha256", "script_sha256")}
    combined["reference_source_sha256"] = digest(root / "reference-source.json")
    combined["status"] = "completed"
    for key in ("wall_seconds", "core_seconds"):
        combined[key] += retry[key]
    combined["peak_rss_bytes"] = max(resource["peak_rss_bytes"], retry["peak_rss_bytes"])
    return combined


def validate(value, kind):
    if value.get("production_release") is not False or value.get("owners") not in (2, 3) or not 100 <= value.get("n", 0) <= 500:
        raise ValueError("outside the unregistered small-fit scope")
    if value.get("whole_fit_certificate") is not True:
        raise ValueError("conditional work is not a complete fit")
    cert = value.get("certificate", {})
    if cert.get("Pass") is not True or cert.get("Complete") is not True:
        raise ValueError("incomplete fit certificate")
    for key in ("Coefficient", "StandardError", "Objective"):
        tolerance = Fraction(1, 100000000)
        bound = Fraction(cert[key])
        if value.get("objective_defined", True) and value.get("loglik") is not None and key == "Objective":
            tolerance *= max(Fraction(1), abs(Fraction(value["loglik"])) - bound)
        if not 0 <= bound <= tolerance:
            raise ValueError("certificate bound exceeds tolerance")
    errors = {("scale" if k.startswith("scale.") else k): v for k, v in value.get("reference_errors", {}).items()}
    expected = {
        "fitted-gee": {"coefficient", "alpha", "scale", "se"},
        "outer-glmm": {"coefficient", "variance", "se", "variance_component_se", "loglik"},
        "outer-pql": {"coefficient", "variance", "se"},
    }[kind]
    if set(errors) != expected or not value.get("reference_method"):
        raise ValueError("incomplete independent R comparison")
    for key, error in errors.items():
        tolerance = 1e-8 * max(1, abs(value["loglik"])) if key == "loglik" else 1e-8
        if not math.isfinite(error) or not 0 <= error < tolerance:
            raise ValueError("R discrepancy exceeds tolerance")
    if kind == "fitted-gee":
        if value.get("released_cluster_values") is not False or value.get("public_structure") is not True:
            raise ValueError("unexpected GEE disclosure scope")
        if "alpha" not in value or "scale" not in value or value.get("objective_defined") is not False:
            raise ValueError("missing correlation, dispersion, or objective scope")
    elif value.get("released_group_values") is not False:
        raise ValueError("nonlinear group release")
    if kind in ("fitted-gee", "outer-glmm"):
        root = value.get("root_certificate", {})
        if not 0 <= Fraction(root["Contraction"]) < 1 or not 0 <= Fraction(root["Coefficient"]) <= Fraction(root["Radius"]):
            raise ValueError("invalid whole-fit root enclosure")
    if kind == "outer-glmm" and (value.get("conditional_mode_certificate") is not True or
                                any(v.get("conditional_mode_certificate") is not True for v in value.get("iterations", []))):
        raise ValueError("missing conditional-mode convergence certificates")
    if kind == "outer-pql" and (value.get("sequence_certificate") is not True or not value.get("iterations") or
                               any(v.get("working_fit_certificate") is not True or v.get("stopping_decision_certified") is not True for v in value["iterations"])):
        raise ValueError("incomplete finite PQL sequence")


    if kind == "outer-pql":
        initial = value.get("initial_glm_certificate", {})
        if not initial or not value.get("initial_coefficients") or not math.isfinite(value.get("initial_reference_error", math.inf)) or not 0 <= value["initial_reference_error"] < 1e-8:
            raise ValueError("missing initial PQL GLM evidence")
        if not 0 <= Fraction(initial["Contraction"]) < 1 or not 0 <= Fraction(initial["Coefficient"]) <= Fraction(initial["Radius"]):
            raise ValueError("invalid initial PQL GLM enclosure")
        sequence_errors = value.get("sequence_reference_errors", {})
        if set(sequence_errors) != {"coefficient", "variance", "criterion"} or any(not math.isfinite(e) or not 0 <= e < 1e-8 for e in sequence_errors.values()):
            raise ValueError("incomplete independent PQL sequence comparison")
        for index, step in enumerate(value["iterations"]):
            root = step.get("root_certificate", {})
            if not 0 <= Fraction(root["Contraction"]) < 1 or not 0 <= Fraction(root["Coefficient"]) <= Fraction(root["Radius"]):
                raise ValueError("invalid PQL working-fit root enclosure")
            lo, hi = Fraction(step["criterion_lower"]), Fraction(step["criterion_upper"])
            if lo > hi or lo <= 0 <= hi or step.get("stopped") != (hi < 0) or (index < len(value["iterations"])-1 and step.get("stopped")):
                raise ValueError("uncertified PQL stopping sequence")
        if value["iterations"][-1].get("stopped") is not True:
            raise ValueError("PQL iteration cap is not convergence")


def record(root):
    resource = json.loads((root / "resources.json").read_text())
    resource = reference_completion(root, resource)
    if resource["wall_seconds"] >= 900 or resource["workers"] != 1 or resource["nice"] != 10 or len(resource["affinity"]) != 1:
        raise ValueError("command exceeds the time/CPU contract")
    if resource["status"] == "completed" and resource["peak_rss_bytes"] > 2_000_000_000:
        raise ValueError("completed command exceeds memory contract")
    result = {k: resource[k] for k in ("status", "wall_seconds", "core_seconds", "peak_rss_bytes", "workers", "nice", "affinity", "contention", "watchdog_sha256", "script_sha256")}
    result.update(id=root.name, scope="diagnostic-only", fit_price=None)
    if "reference_retry" in resource:
        result.update(original_status=resource["original_status"], reference_retry=resource["reference_retry"],
                      reference_source_sha256=resource["reference_source_sha256"],
                      note="Native evidence preserved; independent R retry included in total cost.")
        if (root / "failure-note.json").exists():
            result["original_failure_note"] = json.loads((root / "failure-note.json").read_text())["reason"]
    if (root / "cancel-note.json").exists():
        result.update(status="cancelled-superseded", note=json.loads((root / "cancel-note.json").read_text())["reason"])
        return result
    if resource["status"] != "completed":
        note = root / "failure-note.json"
        if note.exists():
            result["note"] = json.loads(note.read_text())["reason"]
        return result
    paths = [(k, root / "fixture" / (k + "-results.json")) for k in ("fitted-gee", "outer-glmm", "outer-pql")]
    found = [(k, p) for k, p in paths if p.exists()]
    if not found and (root / "fixture" / "mode-results.json").exists():
        value = json.loads((root / "fixture" / "mode-results.json").read_text())
        if value.get("whole_fit_certificate") is not False or value.get("production_release") is not False:
            raise ValueError("conditional-mode result promoted to a fit")
        result.update(scope="native-conditional-mode", result=value)
        return result
    if len(found) != 1:
        raise ValueError("expected exactly one qualified fit result")
    kind, path = found[0]
    value = json.loads(path.read_text())
    validate(value, kind)
    binary = root / "binary.json"
    if not binary.exists():
        binary.write_text(json.dumps({"binary_sha256": digest(Path(resource["command"][2]))}) + "\n")
    engines = value["iterations"] if kind == "fitted-gee" else [value]
    cost = dict(native_serialized_bytes=value["chain"]["serialized_payload_bytes"] + sum(v["engine_peer_bytes"] for v in engines),
                scheduled_rounds=value["chain"]["scheduled_rounds"] + sum(v["engine_rounds"] for v in engines),
                excludes=["production admission/entry", "integrated influence guard", "real preprocessing", "DSI encoding"])
    result.update(kind=kind, result=value, scope="native-numerical-fit", fit_price=cost,
                  binary_sha256=json.loads(binary.read_text())["binary_sha256"], input_sha256=digest(root / "fixture" / "input.json"), result_sha256=digest(path))
    return result


def state(records):
    fits = [r for r in records if r["scope"] == "native-numerical-fit"]
    covered = {}
    for kind in ("outer-glmm", "outer-pql", "fitted-gee"):
        axis = "correlation" if kind == "fitted-gee" else "structure"
        choices = ("exchangeable", "ar1", "unstructured") if kind == "fitted-gee" else ("slope", "crossed")
        expected = {(f, c, o) for f in ("binomial", "poisson") for c in choices for o in (2, 3)}
        found = {(r["result"]["family"], r["result"][axis], r["result"]["owners"]) for r in fits if r["kind"] == kind}
        covered[kind] = dict(columns=["family", axis, "owners"], completed=sorted(found), missing=sorted(expected - found), required=len(expected))
    return covered


def main(args):
    scratch, ledger, gate, scenarios = map(Path, args)
    records = [record(p.parent) for p in sorted(scratch.glob("l-*/resources.json"))]
    coverage = state(records)
    ledger.write_text(json.dumps(dict(scope="step-L outer nonlinear fitting; actual evidence only", production_release=False,
                                     entry="unchanged test dealer", piece_a="deferred", coverage=coverage, records=records), indent=2) + "\n")
    states = {}
    for family, kind in (("GLMM", "outer-glmm"), ("PQL", "outer-pql"), ("Nonlinear GEE", "fitted-gee")):
        c = coverage[kind]
        states[family] = f"{len(c['completed'])}/{c['required']} small certified R comparisons complete" + ("; remaining combinations pending" if c["missing"] else "; both rosters complete in the recorded numerical scope")
    common = ["All additions remain unregistered and tests-only. Entry keeps the test dealer; piece A remains deferred.",
              "No production accepted case changes. All 320 workload decisions remain undecided.",
              "Conditional convergence work has no full-fit price. Only a passing complete certificate and independent R comparison count.",
              "GLMM uses refined glmer deviance; PQL uses the independently refined glmmPQL/nlme ML sequence. Unrefined discrepancies remain in the ledger.", "",
              "| Family | State |", "| --- | --- |"] + [f"| {f} | {s} |" for f, s in states.items()]
    heading = "## Step L outer nonlinear fit state"
    lines = [heading, "", *common, "", "| Trial | Evidence | Status | Native MB | Rounds | Wall s | CPU s | Peak MB |", "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in records:
        price = r["fit_price"]
        size = "—" if price is None else f'{price["native_serialized_bytes"]/1e6:.3f}'
        rounds = "—" if price is None else str(price["scheduled_rounds"])
        lines.append(f'| {r["id"]} | {r["scope"]} | {r["status"]} | {size} | {rounds} | {r["wall_seconds"]:.2f} | {r["core_seconds"]:.2f} | {r["peak_rss_bytes"]/1e6:.1f} |')
    gate.write_text(gate.read_text().split(heading)[0].rstrip() + "\n\n" + "\n".join(lines) + "\n")
    heading = "## Phase 5 L: outer nonlinear fits"
    lines = [heading, "", *common, "", "`p5-l-fits.json` records completed and failed trials, exact coverage, reference errors and certificates.",
             "`tests/p5/test-fitted-gee.R` checks fitted correlation and scale against geeglm, plus robust coefficient SEs.",
             "`tests/p5/test-outer-fit.R` separates conditional-only checks, Laplace fits and the complete PQL sequence.",
             "`tests/test-p5-l-fits.py` rejects incomplete, mislabelled or out-of-tolerance evidence."]
    scenarios.write_text(scenarios.read_text().split(heading)[0].rstrip() + "\n\n" + "\n".join(lines) + "\n")
    print(f"Recorded {len(records)} trials; {sum(r['scope']=='native-numerical-fit' for r in records)} qualified fits.")


if __name__ == "__main__":
    main(sys.argv[1:])
