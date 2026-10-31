#!/usr/bin/env python3
"""Derive fixed-mesh/time-step controls from the pinned bifurcation input."""
import sys
from pathlib import Path
from derive_svoned_bifurcation_refinement import derive

def variant(original,mode):
    if mode not in ('20fine','40standard','40fine'):raise ValueError('unknown control')
    result=derive(original)
    if mode.startswith('40'):
        for old,new in [(b'SEGMENT seg0 0 8.6 20 ',b'SEGMENT seg0 0 8.6 40 '),(b'SEGMENT seg1 1 8.5 20 ',b'SEGMENT seg1 1 8.5 40 '),(b'SEGMENT seg2 2 8.5 20 ',b'SEGMENT seg2 2 8.5 40 ')]:
            if result.count(old)!=1:raise ValueError('unexpected segment card')
            result=result.replace(old,new,1)
    if mode.endswith('fine'):
        old=b'SOLVEROPTIONS 0.0005435 20 4000 ';new=b'SOLVEROPTIONS 0.00027175 40 8000 '
        if result.count(old)!=1:raise ValueError('unexpected solver card')
        result=result.replace(old,new,1)
    return result
if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: derive_svoned_bifurcation_separation.py INPUT 20fine|40standard|40fine NEW_OUTPUT')
    with Path(sys.argv[3]).open('xb') as f:f.write(variant(Path(sys.argv[1]).read_bytes(),sys.argv[2]))
