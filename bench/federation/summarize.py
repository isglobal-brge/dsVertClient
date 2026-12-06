#!/usr/bin/env python3
"""Summarize flushed events without treating a timeout as a completed phase."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("directory", type=Path)
args = parser.parse_args()
directory = args.directory
with (directory / "matrix.csv").open() as stream:
    cases = list(csv.DictReader(stream))
phases, commands = [], []


def number(value):
    return 0.0 if value in ("", "NA") else float(value)


def counters(events):
    return dict(
        ds_cycles=sum(number(e["cycles"]) for e in events),
        ds_site_calls=sum(number(e["sites"]) for e in events),
        worker_request_bytes=sum(number(e["request_bytes"]) for e in events if e["kind"] == "worker"),
        worker_response_bytes=sum(number(e["response_bytes"]) for e in events if e["kind"] == "worker"),
        ds_request_upper_bytes=sum(number(e["request_bytes"]) for e in events if e["kind"] == "datashield"),
        ds_response_r_serialized_bytes=sum(number(e["response_bytes"]) for e in events if e["kind"] == "datashield"))


for case in cases:
    shape = {k: case[k] for k in ("family", "n", "p", "servers")}
    path = directory / "{family}-{n}-{p}-{servers}".format(**shape) / "events.csv"
    if not path.exists():
        continue
    with path.open() as stream:
        events = list(csv.DictReader(stream))
    for index, event in enumerate(events):
        if event["kind"] != "phase" or event["event"] != "start":
            continue
        end = next((i for i in range(index + 1, len(events))
            if events[i]["kind"] == "phase" and events[i]["name"] == event["name"]
            and events[i]["event"] == "end"), None)
        selected = events[index:len(events) if end is None else end + 1]
        duration = (number(selected[-1]["elapsed"]) - number(event["elapsed"])) if end is None else number(events[end]["seconds"])
        phases.append(dict(**shape, phase=event["name"], complete=end is not None,
            observed_seconds=round(duration, 6), process_status=case["status"], **counters(selected)))
    grouped = defaultdict(list)
    for event in events:
        if event["kind"] != "phase":
            grouped[event["kind"], event["name"]].append(event)
    for (kind, name), selected in sorted(grouped.items()):
        starts = sum(e["event"] == "start" for e in selected)
        ends = sum(e["event"] == "end" for e in selected)
        commands.append(dict(**shape, kind=kind, name=name, started=starts,
            completed=ends, pending=starts-ends,
            completed_seconds=round(sum(number(e["seconds"]) for e in selected if e["event"] == "end"), 6),
            **counters(selected)))

for filename, rows in (("phases.csv", phases), ("commands.csv", commands)):
    if rows:
        with (directory / filename).open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
