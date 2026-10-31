#!/usr/bin/env python3
"""Extract a fixed small endpoint-only input from the archived FSI trace."""
import argparse
import hashlib
import json
import math
from pathlib import Path

TRACE_SHA256 = "68ec67676621a6b7f79913f7a8c4f123cc32c43afda66dfcdd6134d4c878faab"
NAMES = ("pressure-1e-8", "pressure-1e-9", "pressure-1e-11")
LEVELS = (2, 4, 8, 16)


def extract(trace_bytes):
    if hashlib.sha256(trace_bytes).hexdigest() != TRACE_SHA256:
        raise ValueError("unexpected archived trace digest")
    trace = json.loads(trace_bytes)
    if not trace["completed"] or trace["duration_s"] != 0.01:
        raise ValueError("incomplete or mismatched fixture")
    if tuple(c["name"] for c in trace["cases"]) != NAMES:
        raise ValueError("unexpected profile order")
    cases = []
    for case in trace["cases"]:
        by_steps = {x["steps"]: x for x in case["series"]}
        if len(by_steps) != 5 or set(by_steps) != {1, *LEVELS}:
            raise ValueError("unexpected timestep levels")
        levels = []
        for n in LEVELS:
            level = by_steps[n]
            records = level["step_records"]
            if len(records) != n or len(level["pressure"]) != 64:
                raise ValueError("incomplete endpoint trajectory")
            dt = trace["duration_s"] / n
            pressures = []
            for i, record in enumerate(records):
                p = record["pressure"]
                if len(p) != 64 or not all(math.isfinite(x) for x in p):
                    raise ValueError("invalid pressure")
                if abs(record["dt_s"] - dt) > 1e-15 or abs(record["time_start_s"] - i * dt) > 1e-15:
                    raise ValueError("invalid stage time")
                pressures.append(p)
            if pressures[-1] != level["pressure"]:
                raise ValueError("endpoint record differs from trajectory")
            levels.append({"steps": n, "dt_s": dt, "endpoint_pressures_pa": pressures})
        cases.append({"name": case["name"], "levels": levels})
    return {"schema": "heart-midpoint-pressure-estimate-input-v1", "source_trace_sha256": TRACE_SHA256, "initial_pressure_pa": [0.0] * 64, "cases": cases}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("trace", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    value = extract(args.trace.read_bytes())
    with args.output.open("x") as f:
        json.dump(value, f, sort_keys=True, separators=(",", ":"), allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
