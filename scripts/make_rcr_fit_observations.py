#!/usr/bin/env python3
"""Generate disjoint exact RCR calibration/holdout observations; synthetic only."""
import json
import math
import sys
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit("usage: python3 make_rcr_fit_observations.py RCR_CASE.json NEW_DIRECTORY")
case = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])
bc = case["boundary_conditions"][0]["bc_values"]
ts, qs = bc["t"], bc["Q"]
if case["boundary_conditions"][1]["bc_values"] != {"C": 0.0001, "Pd": 0.0, "Rd": 1000.0, "Rp": 1000.0} or case["vessels"][0]["zero_d_element_values"]["R_poiseuille"] != 100.0:
    raise SystemExit("expected the published synthetic RCR parameters")
if len(ts) != 101 or len(qs) != 101 or ts[0] != 0 or ts[-1] != 1 or qs[0] != qs[-1]:
    raise SystemExit("expected the published 101-point periodic RCR waveform")
if any(abs(t-i/100) > 1e-12 for i,t in enumerate(ts)):
    raise SystemExit("unexpected waveform grid")
cal, holdout, holdout_outlet = ["time,value,stddev\n"], ["time,value,stddev\n"], ["time,value,stddev\n"]
joint_holdout_inlet = ["time,value,stddev\n"]
joint_holdout_outlet = ["time,value,stddev\n"]
pc = 1000.0 * qs[0]
dt, tau = 0.005, 0.1
for i in range(2001):
    k, half = (i // 2) % 100, i % 2
    q = qs[k] + (qs[k+1]-qs[k]) * half / 2
    if i >= 1800 and i < 2000 and i % 5 == 0:
        line = f"{i*dt:.17g},{pc + 1100*q:.17g},1\n"
        if (i//5) % 2 == 1:
            cal.append(line)
        else:
            holdout.append(line)
            holdout_outlet.append(f"{i*dt:.17g},{pc + 1000*q:.17g},1\n")
    if 1800 <= i < 2000 and i % 10 == 2:
        joint_holdout_inlet.append(f"{i*dt:.17g},{pc + 1100*q:.17g},1\n")
        joint_holdout_outlet.append(f"{i*dt:.17g},{pc + 1000*q:.17g},1\n")
    if i < 2000:
        qnext = qs[k] + (qs[k+1]-qs[k]) * (half+1) / 2
        slope = (qnext-q)/dt
        pc = 1000*(qnext-slope*tau)+(pc-1000*(q-slope*tau))*math.exp(-dt/tau)
out.mkdir(mode=0o700)
for name, lines in (("calibration.csv", cal), ("holdout.csv", holdout), ("holdout-outlet.csv", holdout_outlet), ("calibration-outlet.csv", holdout_outlet), ("joint-holdout-inlet.csv", joint_holdout_inlet), ("joint-holdout-outlet.csv", joint_holdout_outlet)):
    path = out / name
    with path.open("x") as f:
        f.writelines(lines)
    path.chmod(0o600)
