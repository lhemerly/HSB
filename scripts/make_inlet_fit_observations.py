#!/usr/bin/env python3
"""Exact synthetic RCR pressure samples for a prepared periodic inlet."""
import hashlib
import json
import math
import sys
from pathlib import Path
if len(sys.argv)!=3:
    raise SystemExit("usage: python3 make_inlet_fit_observations.py INLET_DIR NEW_DIRECTORY")
inlet_dir,out=map(Path,sys.argv[1:])
case_bytes=(inlet_dir/"case.json").read_bytes()
case=json.loads(case_bytes); report=json.loads((inlet_dir/"inlet-preparation.json").read_bytes())
if hashlib.sha256(case_bytes).hexdigest()!=report["case_sha256"]:
    raise SystemExit("inlet case hash mismatch")
r=case["vessels"][0]["zero_d_element_values"]["R_poiseuille"]
bc=case["boundary_conditions"][1]["bc_values"]
if not math.isfinite(r) or r<=0 or bc!={"C":0.0001,"Pd":0.0,"Rd":1000.0,"Rp":1000.0}:
    raise SystemExit("unexpected synthetic RCR case")
w=case["boundary_conditions"][0]["bc_values"]
if w["t"]!=[0,0.25,0.5,0.75,1] or w["Q"]!=[10,30,10,-5,10]:
    raise SystemExit("unexpected synthetic inlet waveform")
def flow(i):
    k=(i//50)%4; x=(i%50)/50
    return w["Q"][k]+x*(w["Q"][k+1]-w["Q"][k])
header="time,value,stddev\n";cal_in=[header];cal_out=[header];hold_in=[header];hold_out=[header]
pc=1000.0*flow(0); dt=0.005; tau=0.1
for i in range(2001):
    q=flow(i)
    if 1800<=i<2000:
        p_in=f"{i*dt:.17g},{pc+(1000+r)*q:.17g},10\n"
        p_out=f"{i*dt:.17g},{pc+1000*q:.17g},10\n"
        if i%10==5: cal_in.append(p_in)
        if i%10==0: cal_out.append(p_out)
        if i%10==2: hold_in.append(p_in);hold_out.append(p_out)
    if i<2000:
        q_next=flow(i+1); slope=(q_next-q)/dt
        pc=1000*(q_next-slope*tau)+(pc-1000*(q-slope*tau))*math.exp(-dt/tau)
out.mkdir(mode=0o700)
for name,lines in (("calibration-inlet.csv",cal_in),("calibration-outlet.csv",cal_out),("holdout-inlet.csv",hold_in),("holdout-outlet.csv",hold_out)):
    p=out/name
    with p.open("x") as f:f.writelines(lines)
    p.chmod(0o600)
