"""Import only completed draft-3 evidence; never infer full-suite coverage.

Usage: python3 tests/p5-o-evidence.py SCRATCH SERVER OUTPUT
"""
import hashlib
from collections import defaultdict
import json
from pathlib import Path
import sys
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resource(root):
    r = json.loads((root / "resources.json").read_text())
    if r["status"] != "completed" or r["exit_code"] or r["workers"] != 1 or r["nice"] != 10:
        raise ValueError(f"unqualified execution: {root.name}")
    if r["wall_seconds"] >= 900 or r["peak_rss_bytes"] > 2_000_000_000:
        raise ValueError("resource rule exceeded")
    keys = ("wall_seconds", "core_seconds", "peak_rss_bytes", "workers", "nice",
            "watchdog_sha256", "contention")
    return {k: r[k] for k in keys}


def main(scratch, server, output):
    client = Path(__file__).resolve().parents[1]
    implementation_commit = "c29dc60"
    native_sources = ["inst/dsvert-mpc/internal/guard/circuit_test.go",
                      "inst/dsvert-mpc/internal/guard/draft3_test.go",
                      "inst/dsvert-mpc/internal/cross/guard_fixture.go",
                      "inst/dsvert-mpc/internal/cross/chain_budget.go",
                      "inst/dsvert-mpc/internal/cross/sharing.go",
                      "inst/dsvert-mpc/internal/cross/standard.go",
                      "inst/dsvert-mpc/internal/ot/api.go", "inst/dsvert-mpc/go.mod",
                      "inst/dsvert-mpc/go.sum"]
    for name in native_sources:
        pinned = subprocess.check_output(["git", "show", f"{implementation_commit}:{name}"], cwd=server)
        if pinned != (server / name).read_bytes():
            raise ValueError("native implementation changed since qualified binary")
    prices = []
    for n in (10000, 11361):
        root = scratch / f"final-price-{n}"
        r, = json.loads((scratch / f"final-price-{n}-result.json").read_text())
        if r["n"] != n or r["p"] != 20 or r["owners"] != 2 or not r["domain_assertions"]:
            raise ValueError("guard price shape")
        if r["pass"] != [True] or not r["protected_arithmetic"] or r["production_release"]:
            raise ValueError("guard price did not complete successfully")
        if sorted(r["column_owners"]).count(0) != 10 or sorted(r["column_owners"]).count(1) != 10:
            raise ValueError("guard price is not the 10+10 split")
        r["native_payload_bytes"] = r["arithmetic"]["native_payload_bytes"] + r["circuits"][0]["native_payload_bytes"]
        r["relay_payload_bytes"] = 2 * r["native_payload_bytes"]
        r["scheduled_rounds"] = r["arithmetic"]["scheduled_rounds"] + r["circuits"][0]["scheduled_rounds"]
        prices.append(dict(result=r, resources=resource(root)))
    models = []
    for line in (scratch / "certificate-final/run.log").read_text().splitlines():
        if line.startswith("P5_GUARD_COST_MODEL "):
            models.append(json.loads(line.split(" ", 1)[1]))
    for price in prices:
        model, = [m for m in models if m["n"] == price["result"]["n"]]
        if model["native_payload_bytes"] != price["result"]["native_payload_bytes"]:
            raise ValueError("derived wire count does not match an executed price")
    requests = json.loads((scratch / "fixtures.json").read_text())
    fixtures = json.loads((scratch / "fixtures-final-result.json").read_text())
    if len(fixtures) != 9:
        raise ValueError("incomplete functional fixtures")
    refusals = {"isolating", "two_people", "near_isolating", "tiny_perturbation", "duplicate_1e-05"}
    for r, q in zip(fixtures, requests):
        want = r["name"] not in refusals
        if r["name"] != q["Name"] or r["pass"] != [want, want] or not r["domain_assertions"]:
            raise ValueError("functional fixture mismatch")
    old = json.loads((server / "inst/docs/p5-m-results.json").read_text())
    shapes = {(r["n"], r["p"], r["design"]) for r in old["false_refusals"] if r["owners"] == 2}
    expected = {f"{n}/{p}/{family}/{rep}" for n, p, family in shapes for rep in range(1, 201)}
    if len(expected) != 12600:
        raise ValueError("reference suite changed")
    rows, seen, batches = [], set(), []
    binary = sha(scratch / "guard-final.test")
    for path in sorted(scratch.glob("suite-*/fixture/batch.json")):
        data = json.loads(path.read_text())
        names = {r["name"] for r in data["designs"]}
        bands = {(r["name"], r["rho"]) for r in data["designs"]}
        if len(data["designs"]) != 2 * data["count"] or bands != {(name, rho) for name in names for rho in (1, 4)}:
            raise ValueError("incomplete or duplicated band coverage")
        if data["binary_sha256"] != binary or len(names) != data["count"] or seen & names or not names <= expected:
            raise ValueError("duplicate or incompatible suite coverage")
        if any(r["passed"] and not r["exact"] for r in data["designs"]):
            raise ValueError("unexpected protected pass")
        seen |= names
        rows.extend(data["designs"])
        batches.append(dict(name=path.parent.parent.name, resources=resource(path.parent.parent),
                            input_sha256=data["input_sha256"], result_sha256=sha(path)))
    cells = defaultdict(list)
    for row in rows:
        n, p, family, _ = row["name"].split("/")
        cells[(int(n), int(p), family, row["rho"])].append(row)
    reference = {(r["n"], r["p"], r["design"], r["rho"]): r
                 for r in old["false_refusals"] if r["owners"] == 2}
    verified_cells = 0
    for key, cell in cells.items():
        if len(cell) == 200:
            if sum(r["exact"] for r in cell) != reference[key]["exact_joint_pass"] or sum(not r["local"] for r in cell) != reference[key]["layer_one_refused"]:
                raise ValueError("full-cell reference denominator or layer one changed")
            verified_cells += 1
    checks = []
    for name in ("certificate-final", "truncation-final", "component-final", "concurrent-final",
                 "production-isolation-final", "production-compile", "vet-final", "identity", "correlated", "j9-boundary", "generator-check"):
        root = scratch / name
        checks.append(dict(name=name, resources=resource(root), log_sha256=sha(root / "run.log")))
    files = {
        "dsVert": (server, ["inst/dsvert-mpc/internal/guard/circuit_test.go",
                            "inst/dsvert-mpc/internal/guard/draft3_test.go",
                            "inst/dsvert-mpc/internal/guard/budget_boundary_test.go",
                            "inst/dsvert-mpc/internal/cross/guard_fixture.go",
                            "inst/dsvert-mpc/internal/cross/guard_fixture_test.go",
                            "inst/dsvert-mpc/internal/cross/chain_budget.go",
                            "inst/dsvert-mpc/internal/cross/sharing.go",
                            "inst/dsvert-mpc/internal/cross/standard.go",
                            "inst/dsvert-mpc/internal/ot/api.go", "inst/dsvert-mpc/go.mod",
                            "inst/dsvert-mpc/go.sum",
                            "R/modelLeverage.R", "bench/leverage/refusals.R",
                            "tests/p5/exact-guard-reference.R", "tests/p5/joint-guard-reference.R",
                            "tests/p5/protected-guard.R", "tests/p5/protected-guard-suite.R",
                            "tests/p5/protected-guard-fixtures.R", "tests/p5/test-protected-guard.R"]),
        "dsVertClient": (client, ["tests/p5-o-evidence.py", "tests/p5-o-batch.py", "tests/p5-run.py", "tests/p5-m-isolation.R"])}
    report = dict(status="tests-only; protected implementation; suite incomplete" if seen != expected else "tests-only; protected suite complete; outside review pending",
                  production_release=False, three_owner_layer_two="refused; no folding",
                  protected_H3_H6=True, suite_complete=seen == expected, suite_designs_required=len(expected),
                  suite_designs_completed=len(seen), suite_designs_remaining=len(expected - seen),
                  suite_band_evaluations=len(rows), suite_rows=rows, suite_batches=batches,
                  complete_reference_cells_verified=verified_cells,
                  fixtures=fixtures, fixture_resources=resource(scratch / "fixtures-final"),
                  complete_guard_prices=prices, cost_models=models, checks=checks,
                  preparation_resources=resource(scratch / "prepare-prices"),
                  price_scope="serialized native public-key/ciphertext/circuit payloads; relay counted twice; envelopes and platform calls excluded",
                  largest_n_scope="materialized circuit allocation preflight, not a physical or protocol maximum",
                  native_implementation_commit=implementation_commit, binary_sha256=binary,
                  source_sha256={f"{repo}/{name}": sha(base / name) for repo, (base, names) in files.items() for name in names})
    text = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if "/workspace/" in text:
        raise ValueError("local path in committed evidence")
    output.write_text(text)
    print(f"Imported {len(seen)}/12600 protected suite designs; complete={seen == expected}")


if __name__ == "__main__":
    main(*(Path(x).resolve() for x in sys.argv[1:]))
