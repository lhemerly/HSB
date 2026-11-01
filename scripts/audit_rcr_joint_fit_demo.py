#!/usr/bin/env python3
"""Audit the synthetic RCR joint-fit score band and second-field checks."""
import bisect
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

if len(sys.argv) != 5:
    raise SystemExit("usage: python3 audit_rcr_joint_fit_demo.py OBS_DIR FIT_DIR TRUE_HOLDOUT_DIR COMPENSATING_HOLDOUT_DIR")
obs_dir, fit_dir, true_dir, other_dir = map(Path, sys.argv[1:])
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):
    return json.loads(path.read_bytes())
def obs(path):
    with path.open(newline="") as f:
        return [(float(r["time"]), float(r["value"]), float(r["stddev"])) for r in csv.DictReader(f)]
def score(path, field, observations):
    with path.open(newline="") as f:
        rows = [(float(r["time"]), float(r["y"])) for r in csv.DictReader(f) if r["name"] == field]
    if len(rows) < 2 or any(a[0] >= b[0] for a,b in zip(rows,rows[1:])):
        raise ValueError("invalid solver grid")
    times = [r[0] for r in rows]
    errors = []
    for time,value,sigma in observations:
        upper = bisect.bisect_left(times,time)
        if upper == len(rows) or time < times[0] or sigma <= 0:
            raise ValueError("invalid observation")
        if times[upper] == time:
            pred = rows[upper][1]
        else:
            lower = upper-1
            fraction = (time-times[lower])/(times[upper]-times[lower])
            pred = (1-fraction)*rows[lower][1]+fraction*rows[upper][1]
        errors.append((pred-value)/sigma)
    if not errors or any(not math.isfinite(x) for x in errors):
        raise ValueError("invalid residual")
    return math.sqrt(sum(x*x for x in errors)/len(errors))
fit = read(fit_dir/"fit.json")
cfg = read(fit_dir/"config.json")
cal = obs(obs_dir/"calibration.csv")
hold = obs(obs_dir/"holdout-outlet.csv")
if {x[0] for x in cal} & {x[0] for x in hold}:
    raise ValueError("overlapping fit and holdout times")
if (fit["schema"] != "heart-svzerod-grid-fit-result-v2" or fit["status"] != "completed" or
    fit["config_sha256"] != sha(fit_dir/"config.json") or
    fit["observations_sha256"] != sha(obs_dir/"calibration.csv") or
    cfg["objective"] != "standardized_rmse" or
    [cfg[x] for x in ("time_scale","time_offset","value_scale","value_offset")] != [1,0,1,0]):
    raise ValueError("unexpected fit inputs")
results = []
for i,row in enumerate(fit["candidate_results"]):
    directory = fit_dir/f"candidate-{i:03}"
    run = read(directory/"execution.json")
    changes = run["changes"]
    if (row["directory"] != directory.name or row["candidate_index"] != i or
        row["run_receipt_sha256"] != sha(directory/"execution.json") or
        row["comparison_sha256"] != sha(directory/"fit-comparison.json") or
        run["result"]["csv_sha256"] != sha(directory/"output.csv") or
        run["source_sha256"] != fit["source_sha256"] or run["solver_sha256"] != fit["solver_sha256"] or
        [(c["pointer"],c["replacement"]) for c in changes] != [(cfg["pointer"],row["parameter_value"]),(cfg["second_parameter"]["pointer"],row["second_parameter_value"])]):
        raise ValueError("candidate identity mismatch")
    actual = score(directory/"output.csv",cfg["field"],cal)
    if not math.isclose(actual,row["score"],rel_tol=1e-11,abs_tol=1e-11):
        raise ValueError("candidate score mismatch")
    results.append((row["parameter_value"],row["second_parameter_value"],actual))
expected = [(a,b) for a in [80,90,100,110,120] for b in [980,990,1000,1010,1020]]
if [(x[0],x[1]) for x in results] != expected:
    raise ValueError("incorrect grid order")
minimum = min(x[2] for x in results)
selected = [i for i,x in enumerate(results) if x[2]-minimum <= cfg["near_best_score_delta"]]
if selected != [4,8,12,16,20] or fit["near_best"]["candidate_indices"] != selected:
    raise ValueError("near-best combinations differ")
ranges = fit["near_best"]["parameter_ranges"]
if [(r["minimum"],r["maximum"]) for r in ranges] != [(80,120),(980,1020)]:
    raise ValueError("near-best ranges differ")
hold_scores = []
for index,directory in [(12,true_dir),(4,other_dir)]:
    comparison = read(directory/"comparison.json")
    run_dir = fit_dir/f"candidate-{index:03}"
    calculated = score(run_dir/"output.csv","pressure:branch0_seg0:OUT",hold)
    if (comparison["observation_sha256"] != sha(obs_dir/"holdout-outlet.csv") or
        comparison["run_receipt_sha256"] != sha(run_dir/"execution.json") or
        not math.isclose(calculated,comparison["result"]["standardized_rmse"],rel_tol=1e-11,abs_tol=1e-11)):
        raise ValueError("holdout mismatch")
    hold_scores.append(calculated)
if hold_scores[0] >= 0.2 or hold_scores[1] <= 20:
    raise ValueError("holdout gates failed")
print(json.dumps({"status":"passed","scope":"synthetic same-model numerical ambiguity check, not a confidence interval or clinical validation","candidate_count":len(results),"near_best_score_delta":cfg["near_best_score_delta"],"near_best_indices":selected,"near_best_pairs":[results[i][:2] for i in selected],"near_best_scores":[results[i][2] for i in selected],"reported_best_pair":[fit["best_value"],fit["best_second_value"]],"true_pair_outlet_standardized_rmse":hold_scores[0],"compensating_pair_outlet_standardized_rmse":hold_scores[1],"fit_receipt_sha256":sha(fit_dir/"fit.json"),"calibration_sha256":sha(obs_dir/"calibration.csv"),"holdout_sha256":sha(obs_dir/"holdout-outlet.csv"),"true_holdout_receipt_sha256":sha(true_dir/"comparison.json"),"compensating_holdout_receipt_sha256":sha(other_dir/"comparison.json")},indent=2))
