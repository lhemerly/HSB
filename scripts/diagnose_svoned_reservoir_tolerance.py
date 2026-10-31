#!/usr/bin/env python3
"""Trace the informed tighter-tolerance control at the second window."""
import hashlib
import json
import math
from pathlib import Path
import sys
import svoned_rcr_transaction as native
import svoned_reservoir_coupling as coupling

worker,lib,fixture=map(lambda x:Path(x).resolve(),sys.argv[1:4]);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
with native.Transaction(worker,lib,fixture,worker_sha256=sha(worker),library_sha256=sha(lib),window_seconds=0.0005,timeout=10.) as ext:
    system=coupling.ReservoirCoupling(ext,flow_tolerance=1e-8)
    inp=lambda i:5*math.sin(math.pi*(i*0.0005)/0.2)**2
    first=system.advance(inp(1));p0=first.p1;u0=first.input1;q0=first.native1[1];u1=inp(2)
    original=ext.trial
    def trace(q):
        t=original(q);p1=p0+0.0005/(2*0.001)*(u0-q0+u1-q)
        residual=q-max(0.,(p1-t.pressure_dyn_cm2)/1000.)
        print('TOLERANCE_TRIAL '+json.dumps({'flow':q,'pressure':t.pressure_dyn_cm2,'residual':residual},allow_nan=False),flush=True)
        return t
    ext.trial=trace
    try:system.advance(u1)
    except Exception as e:
        print('TOLERANCE_FAILURE '+json.dumps({'error':str(e),'time':ext.state()[0]},allow_nan=False),flush=True)
        raise
