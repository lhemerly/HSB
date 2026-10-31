#!/usr/bin/env python3
"""Post-hoc stage extrapolation; no solver or acceptance state is changed."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def analyze(raw):
    data = json.loads(raw)
    if data["schema"] != "heart-midpoint-pressure-estimate-input-v1":
        raise ValueError("unexpected input")
    cases = []
    outputs = {}
    max_reconstruction_error = 0.0
    for case in data["cases"]:
        original, estimated = [], []
        for level in case["levels"]:
            values = np.asarray([data["initial_pressure_pa"], *level["endpoint_pressures_pa"]], dtype=np.float64)
            if values.shape != (level["steps"] + 1, 64) or not np.isfinite(values).all():
                raise ValueError("invalid endpoint trajectory")
            stages = 0.5 * (values[:-1] + values[1:])
            max_reconstruction_error = max(max_reconstruction_error, float(np.max(np.abs(2 * stages - values[:-1] - values[1:]))))
            estimate = stages[-1] + 0.5 * (stages[-1] - stages[-2])
            original.append(values[-1]); estimated.append(estimate)
        def metrics(fields):
            diffs = [float(np.linalg.norm(b-a)) for a,b in zip(fields,fields[1:])]
            return {"adjacent_l2_pa":diffs,"successive_ratios":[b/a if a else None for a,b in zip(diffs,diffs[1:])]}
        outputs[case["name"]] = {"recursive": original[-1], "two_stage": estimated[-1]}
        cases.append({"name":case["name"],"levels":[x["steps"] for x in case["levels"]],"recursive":metrics(original),"two_stage":metrics(estimated),"final_estimate_pa":estimated[-1].tolist()})
    sensitivities = []
    for a,b in zip(cases,cases[1:]):
        sensitivities.append({"profiles":[a["name"],b["name"]], **{kind:float(np.linalg.norm(outputs[a["name"]][kind]-outputs[b["name"]][kind])) for kind in ("recursive","two_stage")}})
    return {"schema":"heart-midpoint-pressure-estimate-result-v1","input_sha256":hashlib.sha256(raw).hexdigest(),"max_stage_reconstruction_error_pa":max_reconstruction_error,"cases":cases,"sensitivities":sensitivities}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("input",type=Path);parser.add_argument("output",type=Path);args=parser.parse_args()
    result=analyze(args.input.read_bytes())
    with args.output.open("x") as f:json.dump(result,f,sort_keys=True,indent=2,allow_nan=False);f.write("\n")


if __name__=="__main__":main()
