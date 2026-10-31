#!/usr/bin/env python3
"""Analyze a captured row-scaled fluid system and its singular modes."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: audit_active_cycle_matrix.py MATRIX_TXT_OR_GZ PRESSURE_OFFSET REPORT_JSON')
    path=Path(sys.argv[1]);raw=gzip.open(path,'rb').read() if path.suffix=='.gz' else path.read_bytes()
    lines=raw.decode('ascii').splitlines();n=int(lines[0]);offset=int(sys.argv[2])
    assert 0<n<=512 and 0<offset<n and len(lines)==n+2
    b=np.fromstring(lines[1],sep=' ');a=np.array([np.fromstring(line,sep=' ') for line in lines[2:]])
    assert a.shape==(n,n) and b.shape==(n,) and np.isfinite(a).all() and np.isfinite(b).all()
    bnorm=float(np.linalg.norm(b));assert bnorm>0 and np.isfinite(bnorm)
    u,s,vt=np.linalg.svd(a);threshold=float(np.finfo(float).eps*n*s[0]);rank=int(np.sum(s>threshold));nullity=n-rank
    assert s[0]>0 and nullity>0
    z=vt[-1];left=u[:,rank:];best=np.linalg.lstsq(a,b,rcond=None)[0]
    residual=float(np.linalg.norm(a@best-b)/bnorm)
    projected=float(np.linalg.norm(left.T@b)/bnorm)
    report={'schema':'heart-active-cycle-matrix-diagnostic-v1','matrix_sha256':hashlib.sha256(raw).hexdigest(),
        'numpy_version':np.__version__,'dimension':n,'pressure_offset':offset,'rhs_l2_norm':bnorm,
        'largest_singular_value':float(s[0]),'smallest_singular_values':[float(x) for x in s[-min(12,n):]],
        'svd_rank_tolerance':threshold,'numerical_rank':rank,'nullity':nullity,
        'smallest_right_vector_pressure_fraction':float(np.linalg.norm(z[offset:])/np.linalg.norm(z)),
        'right_null_residual_l2':float(np.linalg.norm(a@z)),
        'left_null_rhs_fraction':projected,'least_squares_relative_residual':residual,
        'scope':'Numerical SVD of one captured row-scaled constrained linear system in an instrumented synthetic replay; rank and residual do not generalize to other meshes or establish clinical accuracy.'}
    with Path(sys.argv[3]).open('x') as out:json.dump(report,out,indent=2,sort_keys=True,allow_nan=False);out.write('\n')
    print('captured active-cycle linear system analyzed')


if __name__=='__main__':main()
