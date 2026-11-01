#!/usr/bin/env python3
"""Synthetic exact RCR observations using a surface-prepared vessel resistance."""
import hashlib
import json
import math
import sys
from pathlib import Path
if len(sys.argv) != 3:
    raise SystemExit("usage: python3 make_imaging_fit_observations.py PREPARED_DIR NEW_DIRECTORY")
prepared, out = map(Path, sys.argv[1:])
case_bytes = (prepared / "case.json").read_bytes()
case, geometry = json.loads(case_bytes), json.loads((prepared / "geometry.json").read_bytes())
if hashlib.sha256(case_bytes).hexdigest() != geometry["prepared_case_sha256"]:
    raise SystemExit("prepared case hash mismatch")
resistance = case["vessels"][0]["zero_d_element_values"]["R_poiseuille"]
if not math.isfinite(resistance) or resistance <= 0 or resistance != geometry["resistance_in_case_units"]:
    raise SystemExit("expected the geometry-derived vessel resistance")
if case["boundary_conditions"][1]["bc_values"] != {"C":0.0001,"Pd":0.0,"Rd":1000.0,"Rp":1000.0}:
    raise SystemExit("expected the synthetic RCR parameters")
bc=case["boundary_conditions"][0]["bc_values"]
ts,qs=bc["t"],bc["Q"]
if len(ts)!=101 or len(qs)!=101 or ts[0]!=0 or ts[-1]!=1 or qs[0]!=qs[-1] or any(abs(t-i/100)>1e-12 for i,t in enumerate(ts)):
    raise SystemExit("expected the 101-point synthetic periodic waveform")
header="time,value,stddev\n"
inlet=[header]; outlet=[header]; hold_inlet=[header]; hold_outlet=[header]
pc=1000.0*qs[0]; dt=0.005; tau=0.1
for i in range(2001):
    k,half=(i//2)%100,i%2
    q=qs[k]+(qs[k+1]-qs[k])*half/2
    if 1800<=i<2000:
        pin=f"{i*dt:.17g},{pc+(1000+resistance)*q:.17g},1\n"
        pout=f"{i*dt:.17g},{pc+1000*q:.17g},1\n"
        if i%10==5: inlet.append(pin)
        if i%10==0: outlet.append(pout)
        if i%10==2: hold_inlet.append(pin); hold_outlet.append(pout)
    if i<2000:
        qnext=qs[k]+(qs[k+1]-qs[k])*(half+1)/2
        slope=(qnext-q)/dt
        pc=1000*(qnext-slope*tau)+(pc-1000*(q-slope*tau))*math.exp(-dt/tau)
out.mkdir(mode=0o700)
for name,lines in (("calibration-inlet.csv",inlet),("calibration-outlet.csv",outlet),("holdout-inlet.csv",hold_inlet),("holdout-outlet.csv",hold_outlet)):
    path=out/name
    with path.open("x") as f: f.writelines(lines)
    path.chmod(0o600)
