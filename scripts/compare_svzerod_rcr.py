#!/usr/bin/env python3
"""Reproduce and compare the pinned svZeroDSolver R-RCR regression case.

The source tree and binary are provided separately; no third-party code is
vendored. The output is a numerical research comparison, not clinical evidence.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

SOURCE_HASH = "36d62747437da0a0f62d154dee44b755f86537ba484798a500039b6d8c7ac062"
REFERENCE_HASH = "8a773da94f3e475b999746e6ac911bf52a25cca2a22c24f090c7009166cfba5b"
WHEEL_MODULE_HASH = "d95df5599ad50a3862a8b344524c006506b9eb5558d4f47814895cc305310eae"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require_hash(path, expected):
    actual = digest(path)
    if actual != expected:
        raise ValueError(f"unexpected SHA-256 for {path}: {actual}")


def exact_step(pc, q0, q1, dt):
    """Exact capacitor pressure for a linearly interpolated flow segment."""
    tau, resistance = 0.1, 1000.0
    slope = (q1 - q0) / dt
    return (resistance * (q1 - slope * tau)
            + (pc - resistance * (q0 - slope * tau)) * math.exp(-dt / tau))


def metrics(actual, expected):
    if len(actual) != len(expected) or not actual:
        raise ValueError("missing or mismatched results")
    errors = [abs(a - b) for a, b in zip(actual, expected)]
    if any(not math.isfinite(x) for x in actual + expected):
        raise ValueError("nonfinite result")
    return {"max_abs": max(errors),
            "rms": math.sqrt(sum(e * e for e in errors) / len(errors))}


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def compare(source, module, heart, output):
    case_path = source / "tests/cases/pulsatileFlow_R_RCR.json"
    reference_path = source / "tests/cases/results/result_pulsatileFlow_R_RCR.json"
    require_hash(case_path, SOURCE_HASH)
    require_hash(reference_path, REFERENCE_HASH)
    require_hash(module, WHEEL_MODULE_HASH)
    case = json.loads(case_path.read_text())
    reference = json.loads(reference_path.read_text())
    inlet = case["boundary_conditions"][0]["bc_values"]
    ts, qs = inlet["t"], inlet["Q"]
    if len(ts) != 101 or ts[0] != 0 or ts[-1] != 1 or qs[0] != qs[-1]:
        raise ValueError("unexpected source waveform")
    data = "".join(f"{t:.17g},{q:.17g}\n" for t, q in zip(ts, qs))
    env = dict(os.environ, PYTHONPATH=str(module.parent))
    result = {"scope": "synthetic R-RCR numerical comparison; not clinical validation",
              "source_commit": "62aecfece16302879257dc4b6a8a93ea19ebf19d",
              "source_case_sha256": SOURCE_HASH,
              "source_reference_sha256": REFERENCE_HASH,
              "svzerod_module_sha256": WHEEL_MODULE_HASH,
              "heart_binary_sha256": digest(heart),
              "heart_example_sha256": digest(Path(__file__).resolve().parents[1] /
                  "crates/hemo-solver-0d/examples/svzerod_rcr_reference.rs"),
              "comparison_script_sha256": digest(Path(__file__).resolve()),
              "python_version": sys.version.split()[0], "runs": []}
    with tempfile.TemporaryDirectory(prefix="heart-svzerod-") as tmp:
        tmp = Path(tmp)
        for intervals in (200, 400, 800, 1600):
            config = json.loads(json.dumps(case))
            config["simulation_parameters"]["number_of_time_pts_per_cardiac_cycle"] = intervals + 1
            config_path, csv_path = tmp / "case.json", tmp / "external.csv"
            config_path.write_text(json.dumps(config))
            subprocess.run(["python3", "-c", "import svzerod; svzerod.run_simulation_cli()",
                            str(config_path), str(csv_path)], env=env, check=True)
            external = read_csv(csv_path)
            proc = subprocess.run([str(heart), str(intervals)], input=data,
                                  text=True, check=True, capture_output=True)
            local = list(csv.DictReader(proc.stdout.splitlines()))
            n = 10 * intervals + 1
            if len(external) != n or len(local) != n:
                raise ValueError("unexpected number of samples")
            for i, (a, b) in enumerate(zip(external, local)):
                t = i / intervals
                if (a["name"] != "branch0_seg0" or abs(float(a["time"]) - t) > 1e-12
                        or abs(float(b["time"]) - t) > 1e-12):
                    raise ValueError("unexpected node or sample time")
            exact_in, exact_out, expected_flow = [], [], []
            pc = qs[0] * 1000.0
            subdivision = intervals // 100
            for i in range(n):
                segment, sub = divmod(i, subdivision)
                k = segment % 100
                q = qs[k] + (qs[k + 1] - qs[k]) * sub / subdivision
                expected_flow.append(q)
                exact_in.append(pc + 1100.0 * q)
                exact_out.append(pc + 1000.0 * q)
                if i + 1 < n:
                    qnext = qs[k] + (qs[k + 1] - qs[k]) * (sub + 1) / subdivision
                    pc = exact_step(pc, q, qnext, 1.0 / intervals)
            record = {"intervals_per_cycle": intervals, "samples": n}
            record["source_flow_vs_waveform"] = {
                field: metrics([float(x[field]) for x in external], expected_flow)
                for field in ("flow_in", "flow_out")}
            for field, exact in (("pressure_in", exact_in), ("pressure_out", exact_out)):
                ext = [float(x[field]) for x in external]
                loc = [float(x[field]) for x in local]
                record[field] = {"heart_vs_external": metrics(loc, ext),
                                 "heart_vs_exact": metrics(loc, exact),
                                 "external_vs_exact": metrics(ext, exact)}
            if intervals == 200:
                record["upstream_published_regression"] = {
                    field: metrics([float(x[field]) for x in external],
                                   [float(reference[field][str(i)]) for i in range(n)])
                    for field in ("time", "flow_in", "flow_out", "pressure_in", "pressure_out")}
            result["runs"].append(record)
    # Diagnostic thresholds were chosen after the first run, so this is not a
    # preregistered acceptance gate. Retain the output even when a check fails.
    runs = result["runs"]
    result["diagnostic_checks_posthoc"] = {
        "published_reference_reproduced": all(
            value["max_abs"] < (1e-9 if field in ("time", "flow_in", "flow_out") else 1e-7)
            for field, value in runs[0]["upstream_published_regression"].items()),
        "source_flow_matches_input": all(
            metric["max_abs"] < 1e-8 for run in runs
            for metric in run["source_flow_vs_waveform"].values()),
        "heart_exact_pressure_error_below_1e-6": all(
            run[field]["heart_vs_exact"]["max_abs"] < 1e-6
            for run in runs for field in ("pressure_in", "pressure_out")),
        "external_error_decreases_with_refinement": all(
            3.8 < previous["pressure_out"]["external_vs_exact"]["max_abs"] /
            current["pressure_out"]["external_vs_exact"]["max_abs"] < 4.2
            for previous, current in zip(runs, runs[1:])),
    }
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    if not all(result["diagnostic_checks_posthoc"].values()):
        raise SystemExit("diagnostic checks failed; see output")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("module", type=Path)
    parser.add_argument("heart", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit("refusing to overwrite output")
    compare(args.source.resolve(), args.module.resolve(), args.heart.resolve(), args.output)
