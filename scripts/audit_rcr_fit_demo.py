#!/usr/bin/env python3
"""Independently audit the synthetic RCR finite-grid fit and holdout scores."""
import bisect
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit("usage: python3 audit_rcr_fit_demo.py OBS_DIR FIT_DIR HOLDOUT_DIR")
obs_dir, fit_dir, holdout_dir = map(Path, sys.argv[1:])
def read_json(path):
    return json.loads(path.read_bytes())
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def observations(path):
    with path.open(newline="") as f:
        return [(float(r["time"]), float(r["value"]), float(r["stddev"])) for r in csv.DictReader(f)]
def pressure(path):
    with path.open(newline="") as f:
        rows = [(float(r["time"]), float(r["y"])) for r in csv.DictReader(f) if r["name"] == "pressure:INFLOW:branch0_seg0"]
    if len(rows) < 2 or any(a[0] >= b[0] for a, b in zip(rows, rows[1:])):
        raise ValueError("invalid solver pressure time grid")
    return rows
def score(rows, obs):
    times = [r[0] for r in rows]
    errors = []
    for time, value, sigma in obs:
        upper = bisect.bisect_left(times, time)
        if upper == len(times) or time < times[0] or sigma <= 0:
            raise ValueError("invalid observation time or uncertainty")
        if times[upper] == time:
            prediction = rows[upper][1]
        else:
            lo = upper-1
            fraction = (time-times[lo])/(times[upper]-times[lo])
            prediction = (1-fraction)*rows[lo][1]+fraction*rows[upper][1]
        errors.append((prediction-value)/sigma)
    if not errors or not all(math.isfinite(x) for x in errors):
        raise ValueError("invalid errors")
    return math.sqrt(sum(x*x for x in errors)/len(errors))
fit = read_json(fit_dir / "fit.json")
config = read_json(fit_dir / "config.json")
cal = observations(obs_dir / "calibration.csv")
hold = observations(obs_dir / "holdout.csv")
if {o[0] for o in cal} & {o[0] for o in hold}:
    raise ValueError("calibration and holdout times overlap")
if fit["status"] != "completed" or fit["observations_sha256"] != sha(obs_dir / "calibration.csv") or fit["config_sha256"] != sha(fit_dir / "config.json"):
    raise ValueError("fit input hashes differ")
if config["objective"] != "standardized_rmse" or [config[x] for x in ("time_scale", "time_offset", "value_scale", "value_offset")] != [1,0,1,0]:
    raise ValueError("unexpected demo objective or transforms")
results = []
for record in fit["candidate_results"]:
    directory = fit_dir / record["directory"]
    run = read_json(directory / "execution.json")
    if (record["comparison_sha256"] != sha(directory / "fit-comparison.json") or
        record["run_receipt_sha256"] != sha(directory / "execution.json") or
        run["result"]["csv_sha256"] != sha(directory / "output.csv") or
        run["source_sha256"] != fit["source_sha256"] or
        run["solver_sha256"] != fit["solver_sha256"]):
        raise ValueError("candidate provenance mismatch")
    actual = score(pressure(directory / "output.csv"), cal)
    if not math.isclose(actual, record["score"], rel_tol=1e-11, abs_tol=1e-11):
        raise ValueError("candidate score mismatch")
    results.append((record["parameter_value"], actual))
if [x[0] for x in results] != [80,90,100,110,120] or min(results, key=lambda x:x[1])[0] != 100 or fit["best_value"] != 100 or fit["exact_ties"] != 1:
    raise ValueError("candidate ranking failed")
validation = read_json(holdout_dir / "comparison.json")
best_rows = pressure(fit_dir / "candidate-002" / "output.csv")
hold_score = score(best_rows, hold)
if validation["observation_sha256"] != sha(obs_dir / "holdout.csv") or validation["run_receipt_sha256"] != sha(fit_dir / "candidate-002" / "execution.json") or not math.isclose(validation["result"]["standardized_rmse"], hold_score, rel_tol=1e-11, abs_tol=1e-11):
    raise ValueError("holdout score or provenance mismatch")
if results[2][1] >= 0.2 or hold_score >= 0.2:
    raise ValueError("predeclared synthetic RMSE bound failed")
print(json.dumps({"status":"passed","scope":"synthetic RCR inverse test; same exact mathematical model generates calibration and holdout; no patient or clinical validation","calibration_count":len(cal),"holdout_count":len(hold),"candidate_standardized_rmse":results,"best_value":100,"holdout_standardized_rmse":hold_score,"calibration_sha256":sha(obs_dir / "calibration.csv"),"holdout_sha256":sha(obs_dir / "holdout.csv"),"fit_receipt_sha256":sha(fit_dir / "fit.json"),"holdout_receipt_sha256":sha(holdout_dir / "comparison.json")},indent=2))
