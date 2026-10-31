#!/usr/bin/env python3
"""Run and retain a synthetic reservoir / external 1D pulse trace."""
from dataclasses import asdict
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import svoned_rcr_transaction as native
import svoned_reservoir_coupling as coupling


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('worker',type=Path);parser.add_argument('library',type=Path);parser.add_argument('fixture',type=Path)
    parser.add_argument('--windows',type=int,choices=(100,200,400),default=100)
    parser.add_argument('--flow-tolerance',type=float,choices=(1e-6,1e-8),default=1e-6)
    args=parser.parse_args();worker=args.worker.resolve();lib=args.library.resolve();fixture=args.fixture.resolve()
    dt=0.2/args.windows;sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    print('COUPLED_CONFIG '+json.dumps({'fixture_sha256':sha(fixture),'windows':args.windows,'dt':dt,'flow_tolerance':args.flow_tolerance},allow_nan=False),flush=True)
    with native.Transaction(worker,lib,fixture,worker_sha256=sha(worker),library_sha256=sha(lib),timeout=10.,window_seconds=dt) as external:
        system=coupling.ReservoirCoupling(external,flow_tolerance=args.flow_tolerance)
        for i in range(args.windows):
            t=(i+1)*dt;inflow=5*math.sin(math.pi*t/0.2)**2
            try:
                w=system.advance(inflow)
            except Exception as e:
                print('COUPLED_FAILURE '+json.dumps({'step':i+1,'error':str(e)},allow_nan=False),flush=True)
                raise
            print('COUPLED_WINDOW '+json.dumps({'step':i+1,**asdict(w)},allow_nan=False,separators=(',',':')),flush=True)
        print('COUPLED_SUMMARY '+json.dumps({'windows':args.windows,'time':system.state()[2][0],
               'reservoir_pressure':system.state()[0]},allow_nan=False),flush=True)

if __name__=='__main__':main()
