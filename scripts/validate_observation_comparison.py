#!/usr/bin/env python3
"""Generate a synthetic R-RCR exact trace and independently audit compare-data.

The synthetic trace is not patient data or clinical validation. Use a private
output directory; even this example follows the same local-only workflow.
"""
import argparse
import bisect
import csv
import hashlib
import json
import math
from pathlib import Path


def generate(case_path, output):
    case = json.loads(case_path.read_text())
    outlet = next(x for x in case["boundary_conditions"] if x["bc_name"] == "OUT")
    vessel = case["vessels"]
    if (outlet["bc_type"] != "RCR" or outlet["bc_values"] != {"C": 0.0001, "Pd": 0.0, "Rd": 1000.0, "Rp": 1000.0}
            or len(vessel) != 1 or vessel[0]["vessel_name"] != "branch0_seg0"
            or vessel[0]["zero_d_element_values"] != {"R_poiseuille": 100.0}):
        raise ValueError("case is not the expected R-RCR model")
    inlet = next(x for x in case["boundary_conditions"] if x["bc_name"] == "INFLOW")["bc_values"]
    ts, qs = inlet["t"], inlet["Q"]
    if len(ts) != 101 or any(abs(t - i / 100) > 1e-12 for i, t in enumerate(ts)) or qs[0] != qs[-1]:
        raise ValueError("expected the 101-point periodic R-RCR waveform")
    pressure = 1000.0 * qs[0]
    with output.open("x", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["time", "value", "stddev"])
        for i in range(4001):
            segment, sub = divmod(i, 4)
            k = segment % 100
            flow = qs[k] + (qs[k + 1] - qs[k]) * sub / 4
            # Milliseconds and an arbitrary five-unit observation uncertainty.
            w.writerow([format(5000 + 1000 * i / 400, ".17g"), format(pressure + 1100 * flow, ".17g"), "5"])
            if i < 4000:
                next_flow = qs[k] + (qs[k + 1] - qs[k]) * (sub + 1) / 4
                dt, tau, resistance = 1 / 400, 0.1, 1000.0
                slope = (next_flow - flow) / dt
                pressure = resistance * (next_flow - slope * tau) + (pressure - resistance * (flow - slope * tau)) * math.exp(-dt / tau)


def audit(run, observations, report):
    with (run / "output.csv").open(newline="") as f:
        field = [r for r in csv.DictReader(f) if r["name"] == "pressure:INFLOW:branch0_seg0"]
    times = [1000 * float(r["time"]) + 5000 for r in field]
    values = [float(r["y"]) for r in field]
    with observations.open(newline="") as f:
        data = list(csv.DictReader(f))
    result = json.loads(report.read_text())
    assert result["observation_sha256"] == hashlib.sha256(observations.read_bytes()).hexdigest()
    assert len(times) == 2001 and len(data) == 4001 and result["result"]["sample_count"] == len(data)
    errors = []
    maximum_pair_error = 0.0
    for row, pair in zip(data, result["result"]["pairs"]):
        t, actual, sigma = float(row["time"]), float(row["value"]), float(row["stddev"])
        upper = bisect.bisect_left(times, t)
        if times[upper] == t:
            pred = values[upper]
        else:
            lower = upper - 1
            frac = (t - times[lower]) / (times[upper] - times[lower])
            pred = values[lower] + frac * (values[upper] - values[lower])
        error = pred - actual
        errors.append(error)
        maximum_pair_error = max(maximum_pair_error, abs(pair["prediction"] - pred), abs(pair["residual"] - error), abs(pair["standardized_residual"] - error / sigma))
    n = len(errors)
    expected = {"bias": math.fsum(errors) / n, "mean_absolute_error": math.fsum(map(abs, errors)) / n,
                "root_mean_square_error": math.sqrt(math.fsum(e * e for e in errors) / n),
                "max_absolute_error": max(map(abs, errors)),
                "standardized_rmse": math.sqrt(math.fsum((e / 5) ** 2 for e in errors) / n)}
    for key, value in expected.items():
        assert math.isclose(result["result"][key], value, rel_tol=1e-10, abs_tol=1e-10), (key, value, result["result"][key])
    assert maximum_pair_error < 1e-10
    print(json.dumps({"samples":n,"max_pair_arithmetic_difference":maximum_pair_error,"independent_metrics":expected}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    gen = sub.add_parser("generate")
    gen.add_argument("case", type=Path)
    gen.add_argument("output", type=Path)
    check = sub.add_parser("audit")
    check.add_argument("run", type=Path)
    check.add_argument("observations", type=Path)
    check.add_argument("report", type=Path)
    args = parser.parse_args()
    if args.action == "generate":
        generate(args.case, args.output)
    else:
        audit(args.run, args.observations, args.report)
