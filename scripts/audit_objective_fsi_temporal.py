#!/usr/bin/env python3
"""Independently recompute adjacent synthetic FSI time-step differences."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=3: raise SystemExit('usage: audit_objective_fsi_temporal.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw);series=d['series'];assert d['steps']==[1,2,4,8] and len(series)==4
    result={}
    for field,key in [('velocity','velocity_adjacent_l2'),('pressure','pressure_adjacent_l2'),('displacement','displacement_adjacent_l2')]:
        values=[np.asarray(s[field],dtype=float) for s in series];assert all(np.isfinite(v).all() and v.shape==values[0].shape for v in values)
        differences=[float(np.linalg.norm(a-b)) for a,b in zip(values,values[1:])]
        assert np.allclose(differences,d[key],rtol=1e-12,atol=1e-20)
        result[field+'_adjacent_l2']=differences;result[field+'_strictly_decreasing']=all(a>b for a,b in zip(differences,differences[1:]))
    assert all(np.isfinite(s['max_power']) and np.isfinite(s['max_wall']) and s['iterations']>0 for s in series)
    result.update({'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'steps':d['steps'],'duration_s':d['duration_s'],'max_power_w':max(s['max_power'] for s in series),'max_wall_m_s':max(s['max_wall'] for s in series),'scope':'One synthetic curved-interface Stokes FSI startup, four fixed step counts. Adjacent differences are not exact errors and do not establish full-cycle, spatial, anatomical or clinical convergence.'})
    Path(sys.argv[2]).write_text(json.dumps(result,sort_keys=True,indent=2)+'\n');print('independent objective FSI time-refinement audit passed')


if __name__=='__main__':main()
