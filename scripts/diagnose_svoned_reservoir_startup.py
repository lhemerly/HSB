#!/usr/bin/env python3
"""Record startup trial inputs and responses for the synthetic coupled run."""
import hashlib
import json
import math
from pathlib import Path
import sys
import svoned_rcr_transaction as native
import svoned_reservoir_coupling as coupling

worker,lib,fixture=map(lambda x:Path(x).resolve(),sys.argv[1:4]);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
with native.Transaction(worker,lib,fixture,worker_sha256=sha(worker),library_sha256=sha(lib),timeout=10.) as ext:
    original=ext.trial
    def trace(q):
        print('STARTUP_TRIAL '+json.dumps({'flow':q},allow_nan=False),flush=True)
        try:t=original(q)
        except Exception as e:
            print('STARTUP_ERROR '+json.dumps({'flow':q,'error':str(e)},allow_nan=False),flush=True);raise
        print('STARTUP_PRESSURE '+json.dumps({'flow':q,'pressure':t.pressure_dyn_cm2},allow_nan=False),flush=True)
        return t
    ext.trial=trace
    try:
        coupling.ReservoirCoupling(ext).advance(5*math.sin(math.pi*0.002/0.2)**2)
    except Exception:
        print('STARTUP_STATE '+json.dumps({'time':ext.state()[0],'flow':ext.state()[1]},allow_nan=False),flush=True)
        raise
