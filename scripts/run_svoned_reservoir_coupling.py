#!/usr/bin/env python3
"""Run and retain a synthetic reservoir / external 1D pulse trace."""
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import sys
import svoned_rcr_transaction as native
import svoned_reservoir_coupling as coupling


def main():
    worker,lib,fixture=map(lambda x:Path(x).resolve(),sys.argv[1:4])
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    print('COUPLED_CONFIG '+json.dumps({'fixture_sha256':sha(fixture)},allow_nan=False),flush=True)
    with native.Transaction(worker,lib,fixture,worker_sha256=sha(worker),library_sha256=sha(lib),timeout=10.) as external:
        system=coupling.ReservoirCoupling(external)
        for i in range(100):
            t=(i+1)*0.002;inflow=5*math.sin(math.pi*t/0.2)**2
            try:
                w=system.advance(inflow)
            except Exception as e:
                print('COUPLED_FAILURE '+json.dumps({'step':i+1,'error':str(e)},allow_nan=False),flush=True)
                raise
            print('COUPLED_WINDOW '+json.dumps({'step':i+1,**asdict(w)},allow_nan=False,separators=(',',':')),flush=True)
        print('COUPLED_SUMMARY '+json.dumps({'windows':100,'time':system.state()[2][0],
               'reservoir_pressure':system.state()[0]},allow_nan=False),flush=True)

if __name__=='__main__':main()
