#!/usr/bin/env python3
"""Derive fixed-grid bifurcation controls with explicit upstream solver settings."""
import sys
from pathlib import Path
from derive_svoned_bifurcation_refinement import derive
from derive_svoned_bifurcation_separation import variant

def make(raw,mode):
    if mode=='20standard':data=derive(raw)
    elif mode in ('20fine','40standard','40fine'):data=variant(raw,mode)
    else:raise ValueError('unknown control')
    old=b'PULS_FLOW FLOW 1.0e-8 1 1';new=b'PULS_FLOW FLOW 1.0e-10 1 0'
    if data.count(old)!=1:raise ValueError('unexpected solver settings')
    return data.replace(old,new,1)
if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: derive_svoned_bifurcation_nostab.py INPUT MODE NEW_OUTPUT')
    with Path(sys.argv[3]).open('xb') as f:f.write(make(Path(sys.argv[1]).read_bytes(),sys.argv[2]))
