#!/usr/bin/env python3
"""Derive two deeper, fixed-mesh native time-step controls."""
import sys
from pathlib import Path
from derive_svoned_bifurcation_nostab import make

def variant(raw,mode):
    data=make(raw,'40fine');old=b'SOLVEROPTIONS 0.00027175 40 8000 '
    targets={'ultra':b'SOLVEROPTIONS 0.000135875 80 16000 ','deep':b'SOLVEROPTIONS 0.0000679375 160 32000 '}
    if mode not in targets or data.count(old)!=1:raise ValueError('invalid deep control')
    return data.replace(old,targets[mode],1)
if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: derive_svoned_bifurcation_nostab_deeper.py INPUT ultra|deep NEW_OUTPUT')
    with Path(sys.argv[3]).open('xb') as f:f.write(variant(Path(sys.argv[1]).read_bytes(),sys.argv[2]))
