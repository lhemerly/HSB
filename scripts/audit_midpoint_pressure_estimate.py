#!/usr/bin/env python3
"""Independently verify the extracted trace and the post-hoc estimate."""
import argparse
import hashlib
import json
import math
from pathlib import Path

EXPECTED_TRACE = "68ec67676621a6b7f79913f7a8c4f123cc32c43afda66dfcdd6134d4c878faab"
NAMES = ("pressure-1e-8", "pressure-1e-9", "pressure-1e-11")
LEVELS = (2, 4, 8, 16)


def near(a,b):
    if not math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-16):
        raise ValueError(f"independent calculation mismatch: {a} != {b}")


def norm(a,b):
    return math.sqrt(math.fsum((x-y)**2 for x,y in zip(a,b)))


def audit(trace_bytes, input_bytes, result_bytes):
    if hashlib.sha256(trace_bytes).hexdigest()!=EXPECTED_TRACE:raise ValueError("trace digest")
    trace=json.loads(trace_bytes);data=json.loads(input_bytes);result=json.loads(result_bytes)
    if data["source_trace_sha256"]!=EXPECTED_TRACE or result["input_sha256"]!=hashlib.sha256(input_bytes).hexdigest():raise ValueError("provenance")
    if tuple(c["name"] for c in data["cases"])!=NAMES or tuple(c["name"] for c in result["cases"])!=NAMES:raise ValueError("profiles")
    if data["initial_pressure_pa"]!=[0.0]*64 or not trace["completed"] or trace["duration_s"]!=0.01:raise ValueError("fixture")
    raw_cases={c["name"]:c for c in trace["cases"]};calculated={};max_roundoff=0.0
    for case,report in zip(data["cases"],result["cases"]):
        if tuple(x["steps"] for x in case["levels"])!=LEVELS or tuple(report["levels"])!=LEVELS:raise ValueError("levels")
        originals=[];estimates=[]
        source={s["steps"]:s for s in raw_cases[case["name"]]["series"]}
        for level in case["levels"]:
            n=level["steps"];raw=source[n];records=raw["step_records"];p=level["endpoint_pressures_pa"]
            if len(records)!=n or len(p)!=n or any(len(x)!=64 for x in p):raise ValueError("shape")
            if p!=[x["pressure"] for x in records] or raw["pressure"]!=p[-1]:raise ValueError("extraction")
            dt=0.01/n;near(level["dt_s"],dt)
            for i,record in enumerate(records):near(record["dt_s"],dt);near(record["time_start_s"],i*dt)
            seq=[data["initial_pressure_pa"],*p];stages=[]
            for a,b in zip(seq,seq[1:]):
                if not all(math.isfinite(v) for v in a+b):raise ValueError("nonfinite")
                stage=[(x+y)*0.5 for x,y in zip(a,b)];stages.append(stage)
                max_roundoff=max(max_roundoff,max(abs(2*z-x-y) for x,y,z in zip(a,b,stage)))
            estimate=[1.5*x-0.5*y for x,y in zip(stages[-1],stages[-2])]
            originals.append(p[-1]);estimates.append(estimate)
        for actual,expected in zip(report["final_estimate_pa"],estimates[-1]):near(actual,expected)
        if len(report["final_estimate_pa"])!=64:raise ValueError("result shape")
        for key,fields in (("recursive",originals),("two_stage",estimates)):
            ds=[norm(a,b) for a,b in zip(fields,fields[1:])]
            if len(report[key]["adjacent_l2_pa"])!=3 or len(report[key]["successive_ratios"])!=2:raise ValueError("metric shape")
            for a,b in zip(report[key]["adjacent_l2_pa"],ds):near(a,b)
            for a,b,c in zip(report[key]["successive_ratios"],ds,ds[1:]):
                if b==0:raise ValueError("undefined ratio")
                near(a,c/b)
        calculated[case["name"]]={"recursive":originals[-1],"two_stage":estimates[-1]}
    near(result["max_stage_reconstruction_error_pa"],max_roundoff)
    if len(result["sensitivities"])!=2:raise ValueError("sensitivity count")
    for pair,a,b in zip(result["sensitivities"],NAMES,NAMES[1:]):
        if pair["profiles"]!=[a,b]:raise ValueError("profile pair")
        for key in ("recursive","two_stage"):near(pair[key],norm(calculated[a][key],calculated[b][key]))
    return {"schema":"heart-midpoint-pressure-estimate-audit-v1","input_sha256":hashlib.sha256(input_bytes).hexdigest(),"result_sha256":hashlib.sha256(result_bytes).hexdigest(),"source_trace_sha256":EXPECTED_TRACE,"verified":True,"cases":3,"levels_per_case":4,"nodes":64}


def main():
    p=argparse.ArgumentParser();p.add_argument("trace",type=Path);p.add_argument("input",type=Path);p.add_argument("result",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    report=audit(a.trace.read_bytes(),a.input.read_bytes(),a.result.read_bytes())
    with a.output.open("x") as f:json.dump(report,f,sort_keys=True,indent=2);f.write("\n")


if __name__=="__main__":main()
