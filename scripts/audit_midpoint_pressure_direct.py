#!/usr/bin/env python3
"""Compare newly observed midpoint stages against the archived endpoints."""
import argparse
import hashlib
import json
import math
from pathlib import Path

BASE_SHA="68ec67676621a6b7f79913f7a8c4f123cc32c43afda66dfcdd6134d4c878faab"
NAMES=("pressure-1e-8","pressure-1e-9","pressure-1e-11")
LEVELS=(1,2,4,8,16)
TOL=1e-12


def audit(baseline_bytes, replay_bytes):
    if hashlib.sha256(baseline_bytes).hexdigest()!=BASE_SHA:raise ValueError("archived trace digest")
    base=json.loads(baseline_bytes);replay=json.loads(replay_bytes)
    if not base["completed"] or not replay["completed"] or base["duration_s"]!=0.01 or replay["duration_s"]!=0.01:raise ValueError("incomplete trace")
    if tuple(c["name"] for c in base["cases"])!=NAMES or tuple(c["name"] for c in replay["cases"])!=NAMES:raise ValueError("case identities")
    worst_endpoint=worst_stage=worst_estimate=0.0;steps_checked=0
    for a,b in zip(base["cases"],replay["cases"]):
        if tuple(s["steps"] for s in a["series"])!=LEVELS or tuple(s["steps"] for s in b["series"])!=LEVELS:raise ValueError("level identities")
        for x,y in zip(a["series"],b["series"]):
            n=x["steps"];old=[0.0]*64;stages=[]
            if len(x["step_records"])!=n or len(y["step_records"])!=n:raise ValueError("step count")
            for i,(old_record,new_record) in enumerate(zip(x["step_records"],y["step_records"])):
                p=old_record["pressure"];q=new_record["pressure"];stage=new_record["stage_pressure"]
                if any(len(v)!=64 for v in (p,q,stage)) or not all(math.isfinite(v) for v in p+q+stage):raise ValueError("stage shape")
                if abs(new_record["dt_s"]-0.01/n)>1e-15 or abs(new_record["time_start_s"]-i*0.01/n)>1e-15:raise ValueError("stage time")
                worst_endpoint=max(worst_endpoint,max(abs(v-w) for v,w in zip(p,q)))
                worst_stage=max(worst_stage,max(abs(2*s-o-v) for o,s,v in zip(old,stage,q)))
                stages.append(stage);old=q;steps_checked+=1
            if n>1:
                prev=y["step_records"][-2]["pressure"];prevprev=[0.0]*64 if n==2 else y["step_records"][-3]["pressure"];curr=y["step_records"][-1]["pressure"]
                reconprev=[(a+b)*0.5 for a,b in zip(prevprev,prev)];reconcurr=[(a+b)*0.5 for a,b in zip(prev,curr)]
                for p,q,r,s in zip(stages[-2],stages[-1],reconprev,reconcurr):
                    worst_estimate=max(worst_estimate,abs((q+0.5*(q-p))-(s+0.5*(s-r))))
    if max(worst_endpoint,worst_stage,worst_estimate)>TOL:raise ValueError("replay or stage reconstruction exceeded tolerance")
    return {"schema":"heart-midpoint-pressure-direct-audit-v1","source_trace_sha256":BASE_SHA,"replay_sha256":hashlib.sha256(replay_bytes).hexdigest(),"steps_checked":steps_checked,"maximum_endpoint_difference_pa":worst_endpoint,"maximum_stage_identity_residual_pa":worst_stage,"maximum_estimate_reconstruction_difference_pa":worst_estimate,"tolerance_pa":TOL,"verified":True}


def main():
    p=argparse.ArgumentParser();p.add_argument("baseline",type=Path);p.add_argument("replay",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    result=audit(a.baseline.read_bytes(),a.replay.read_bytes())
    with a.output.open("x") as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")


if __name__=="__main__":main()
