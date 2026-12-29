"""Collect installed step-2f measurements without treating missing runs as passes.

Usage: python3 tests/step2f-results.py /path/to/scratch/step2f
The coverage table describes the named final snapshots of this experiment.
It is not a dynamic capability registry for later package versions.
"""
import argparse
import csv
import hashlib
import itertools
import json
import pathlib

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("root", type=pathlib.Path)
parser.add_argument("--final-prefixes", nargs="+", default=[
    "current-gram-two", "current-gram-three", "current-poisson",
    "inference-logistic", "inference-large"],
    help="Explicit final snapshot directories; other measurements remain attempts only")
parser.add_argument("--chain-families", nargs="*", choices=("poisson", "binomial"), default=[],
    help="Explicit chain integrations present in the selected installed snapshots")
args = parser.parse_args()
root = args.root.resolve(strict=True)


def is_superseded(case):
    # A queue can be stopped before its next case produces resources. Its
    # directory marker applies to every case in that abandoned snapshot.
    return any((path / "superseded.json").exists()
               for path in (case, *case.parents) if path != root and root in path.parents)


def write(name, records):
    if not records:
        return
    keys = list(dict.fromkeys(key for record in records for key in record))
    with (root / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(records)


measurements, attempts = [], []
for path in sorted(root.glob("**/resources.json")):
    resource = json.loads(path.read_text())
    case = path.parent
    record = {"case": str(case.relative_to(root)), **resource}
    record["superseded"] = is_superseded(case)
    result = case / "results.csv"
    if result.exists():
        with result.open(newline="") as stream:
            measurements.extend({**record, **row} for row in csv.DictReader(stream))
    attempts.append(record)
write("measurements.csv", measurements)
write("attempts.csv", attempts)

snapshots = {}
for library in sorted(root.glob("*lib")):
    files = ("dsVert/R/dsVert.rdb", "dsVertClient/R/dsVertClient.rdb",
             "dsVert/bin/linux-amd64/dsvert-mpc", "dsVert/libs/dsVert.so")
    snapshots[library.name] = {
        name: hashlib.sha256((library / name).read_bytes()).hexdigest()
        for name in files if (library / name).exists()
    }
(root / "snapshots.json").write_text(json.dumps(snapshots, indent=2))

final_prefixes = tuple(args.final_prefixes)
final = [row for row in measurements if row["case"].split("/")[0] in final_prefixes and not row["superseded"]]
indexed = {}
for row in final:
    key = (row["model"], int(row["n"]), int(row["p"]), int(row["owners"]))
    if key in indexed:
        raise ValueError(f"Ambiguous final measurement for {key}")
    indexed[key] = row

coverage = []
grid = itertools.product(("gaussian", "poisson", "binomial", "nb", "ordinal", "gee"),
                         (1000, 10000, 100000), (5, 20), (2, 3))
fields = ("case", "seconds", "bytes", "peak_rss_bytes", "coefficient_error", "se_error")
for model, n, p, owners in grid:
    row = indexed.get((model, n, p, owners))
    out = dict(model=model, n=n, p=p, owners=owners, status="not_measured",
               **dict.fromkeys(fields, ""), reason="")
    if model in ("nb", "ordinal", "gee"):
        out.update(status="unavailable", reason="Public family endpoint requires the new computation core; tested in missing-families.csv.")
    elif model in ("poisson", "binomial") and owners == 3 and model not in args.chain_families:
        out.update(status="unavailable", reason="Separate-key iterative chain is not integrated; installed refusal evidence is retained with the snapshot.")
    elif row:
        out.update({field: row.get(field, "") for field in fields})
        out["status"] = "passed" if row["exit_code"] == 0 and not row["superseded"] else "failed"
    else:
        name = "gram" if model == "gaussian" else model
        for prefix in final_prefixes:
            case = root / prefix / f"{name}-{n}-{p}-{owners}"
            if not case.is_dir() or is_superseded(case):
                continue
            finished = (case / "resources.json").exists()
            out.update(case=str(case.relative_to(root)), status="failed" if finished else "running")
            if finished:
                resource = json.loads((case / "resources.json").read_text())
                out["peak_rss_bytes"] = resource.get("peak_rss_bytes", "")
                if resource.get("stopped"):
                    out["reason"] = "Process-tree memory watchdog stopped the fit."
                else:
                    out["reason"] = f"Process exited with code {resource.get('exit_code')}; no completed fit result."
            failure = case / "failure.csv"
            if failure.exists():
                with failure.open(newline="") as stream:
                    out["reason"] = next(csv.DictReader(stream))["error"]
    coverage.append(out)
write("coverage.csv", coverage)
print(f"{len(measurements)} measurement rows, {len(attempts)} attempts")
print({status: sum(row["status"] == status for row in coverage)
       for status in sorted({row["status"] for row in coverage})})
