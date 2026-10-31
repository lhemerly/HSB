#!/usr/bin/env python3
"""Derive the predeclared 20-element/4000-step svOneDSolver control input."""
import hashlib,sys
from pathlib import Path
EXPECTED='1474ef28a4932b2d243b150bb0411d264bc365447747c7406a27028fb6029048'
def derive(raw):
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:raise ValueError('unexpected upstream case digest')
    changes=[(b'SEGMENT seg0 0 8.6 10 ',b'SEGMENT seg0 0 8.6 20 '),(b'SEGMENT seg1 1 8.5 10 ',b'SEGMENT seg1 1 8.5 20 '),(b'SEGMENT seg2 2 8.5 10 ',b'SEGMENT seg2 2 8.5 20 '),(b'SOLVEROPTIONS 0.001087 10 2000 ',b'SOLVEROPTIONS 0.0005435 20 4000 ')]
    for old,new in changes:
        if raw.count(old)!=1:raise ValueError('upstream card mismatch')
        raw=raw.replace(old,new,1)
    return raw
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: derive_svoned_bifurcation_refinement.py INPUT NEW_OUTPUT')
    with Path(sys.argv[2]).open('xb') as out:out.write(derive(Path(sys.argv[1]).read_bytes()))
