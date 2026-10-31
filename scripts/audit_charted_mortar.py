#!/usr/bin/env python3
"""Independently reconstruct a synthetic common-chart mortar projection and transpose."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_charted_mortar.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes(); d=json.loads(raw)
    fluid=np.asarray(d['fluid_points']); solid=np.asarray(d['solid_points'])
    fluid_faces={int(i):np.asarray(ids,dtype=int) for i,ids in d['fluid_faces']}
    solid_faces=[np.asarray(ids,dtype=int) for ids in d['solid_faces']]
    nodes=d['fluid_nodes']; index={node:i for i,node in enumerate(nodes)}
    values=np.asarray(d['solid_values']); projected=np.asarray(d['projected']); forces=np.asarray(d['fluid_forces']); actual=np.asarray(d['solid_forces'])
    n=len(nodes); mass=np.zeros((n,n)); rhs=np.zeros((n,3)); covered={i:0. for i in fluid_faces}
    for ids in fluid_faces.values():
        p=fluid[ids]; area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2
        loc=[index[int(v)] for v in ids]
        mass[np.ix_(loc,loc)] += area/12*(np.ones((3,3))+np.eye(3))
    rows=[]; gaps=[]; oppositions=[]
    for sample in d['samples']:
        face=sample['face']; ids=fluid_faces[face]; bary=np.asarray(sample['bary']); pos=np.asarray(sample['position']); area=sample['area']
        assert area>0 and abs(bary.sum()-1)<1e-12 and np.linalg.norm(bary@fluid[ids]-pos)<1e-12
        covered[face]+=area
        candidates=[]
        for sf in solid_faces:
            matrix=np.vstack((solid[sf,:2].T,np.ones(3)))
            weights=np.linalg.lstsq(matrix,np.r_[pos[:2],1.],rcond=None)[0]
            if np.linalg.norm(matrix@weights-np.r_[pos[:2],1.])<1e-11 and np.min(weights)>-1e-10 and np.max(weights)<1+1e-10:
                candidates.append((sf,weights))
        assert candidates
        expected=candidates[0][1] @ values[candidates[0][0]]
        for sf,w in candidates[1:]: assert np.linalg.norm(w@values[sf]-expected)<1e-9
        sf,w=candidates[0]; loc=[index[int(v)] for v in ids]
        for a,i in enumerate(loc): rhs[i]+=area*bary[a]*expected
        rows.append((loc,bary,area,sf,w))
        gaps.append(pos-w@solid[sf])
        fp=fluid[ids]; sp=solid[sf]
        nf=np.cross(fp[1]-fp[0],fp[2]-fp[0]); ns=np.cross(sp[1]-sp[0],sp[2]-sp[0])
        oppositions.append(float(-np.dot(nf,ns)/(np.linalg.norm(nf)*np.linalg.norm(ns))))
    for face,ids in fluid_faces.items():
        p=fluid[ids]; area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2
        assert abs(covered[face]-area)<1e-12
    assert len(gaps)%3==0
    maximum_gap=0.
    for start in range(0,len(gaps),3):
        tri=np.asarray(gaps[start:start+3]); vertices=2*tri-tri.mean(axis=0)
        maximum_gap=max(maximum_gap,float(np.max(np.linalg.norm(vertices,axis=1))))
    minimum_opposition=min(oppositions)
    assert abs(maximum_gap-d['reference_gap_m'])<1e-12
    assert abs(minimum_opposition-d['minimum_opposition_cos'])<1e-12
    expected_projection=np.linalg.solve(mass,rhs)
    projection_error=float(np.max(np.abs(expected_projection-projected))); assert projection_error<1e-10
    dual=np.linalg.solve(mass,forces); expected_force=np.zeros_like(actual)
    for loc,bary,area,sf,w in rows:
        at_sample=bary@dual[loc]
        for i,node in enumerate(sf): expected_force[node]+=area*w[i]*at_sample
    force_error=float(np.max(np.abs(expected_force-actual))); assert force_error<1e-10
    force_balance=float(np.max(np.abs(forces.sum(axis=0)-actual.sum(axis=0))))
    moment_error=float(np.max(np.abs(np.cross(fluid[nodes],forces).sum(axis=0)-np.cross(solid,actual).sum(axis=0))))
    work_error=float(abs(np.sum(forces*projected)-np.sum(actual*values)))
    assert max(force_balance,work_error)<1e-9
    assert np.isfinite(moment_error)
    result={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'fluid_nodes':n,'fluid_faces':len(fluid_faces),'solid_faces':len(solid_faces),'quadrature_samples':len(rows),'reference_gap_m':maximum_gap,'minimum_opposition_cos':minimum_opposition,'projection_max_error':projection_error,'transpose_max_error':force_error,'force_balance_error':force_balance,'moment_error':moment_error,'work_error':work_error,'scope':'One synthetic curved nonmatching interface using the supplied xy chart. Independent physical mass assembly, chart interpolation and dense solves. Physical moment mismatch is reported because the surfaces are separated. No global self-intersection, anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('independent charted mortar audit passed')


if __name__=='__main__': main()
