#!/usr/bin/env python3
"""Reconstruct per-cell affine RT0 coefficients by independent face equations."""
import json,sys
from pathlib import Path
import numpy as np

def main():
    data=json.loads(Path(sys.argv[1]).read_text());out=Path(sys.argv[2]);assert data['schema']=='rt-face-velocity-fixture-v1' and data['projection_iterations']>0
    points=np.array(data['vertices'],dtype=float);cells=data['cells'];faces=data['faces'];rows=[[] for _ in cells];max_geometry=0.;max_trace=0.;max_velocity=0.;max_divergence=0.;max_balance=0.
    for face in faces:
        ids=face['vertices'];v=points[ids];cross=np.cross(v[1]-v[0],v[2]-v[0]);length=np.linalg.norm(cross);area=.5*length;normal=cross/length
        owner=face['owner'];owner_other=next(v for v in cells[owner] if v not in ids)
        if np.dot(normal,points[owner_other]-v[0])>0:normal=-normal
        max_geometry=max(max_geometry,abs(area-face['area']),np.max(np.abs(normal-np.asarray(face['normal']))))
        for cell,sign in ((owner,1.),(face['neighbour'],-1.)):
            if cell is not None:rows[cell].append((normal*sign,area,face['flow']*sign,np.mean(v,axis=0),ids))
    for i,cell in enumerate(cells):
        vertices=points[cell];origin=np.mean(vertices,axis=0);volume=abs(np.linalg.det(np.stack([vertices[j]-vertices[0] for j in (1,2,3)],axis=1)))/6
        assert len(rows[i])==4 and volume>0
        matrix=np.array([[*n,np.dot(n,c-origin)] for n,area,q,c,ids in rows[i]])
        right=np.array([q/area for n,area,q,c,ids in rows[i]])
        coeff=np.linalg.solve(matrix,right);qsum=sum(q for n,area,q,c,ids in rows[i]);max_balance=max(max_balance,abs(qsum));assert abs(qsum)<=data['tolerance']+1e-25
        max_divergence=max(max_divergence,abs(3*coeff[3]-data['reconstructed'][i]['divergence']))
        for j,w in enumerate(data['weights']):
            pos=np.asarray(w)@vertices;expected=coeff[:3]+coeff[3]*(pos-origin);actual=np.asarray(data['samples'][i][j]);max_velocity=max(max_velocity,float(np.max(np.abs(expected-actual))))
        for n,area,q,c,ids in rows[i]:
            anchor=np.asarray(data['weights'][0])@vertices;u0=np.asarray(data['samples'][i][0]);slope=data['reconstructed'][i]['divergence']/3
            for p in points[ids]:
                max_trace=max(max_trace,abs(float(np.dot(n,u0+slope*(p-anchor))*area-q)))
    checks={'geometry':bool(max_geometry<=1e-11),'velocity':bool(max_velocity<=1e-10),'face_trace':bool(max_trace<=1e-14),'divergence':bool(max_divergence<=1e-7),'balance':bool(max_balance<=data['tolerance']+1e-25)}
    result={'schema':'rt-face-velocity-audit-v1','status':'passed' if all(checks.values()) else 'failed','checks':checks,'cells':len(cells),'faces':len(faces),'maximum_geometry_difference':max_geometry,'maximum_velocity_difference_m_s':max_velocity,'maximum_face_flow_difference_m3_s':max_trace,'maximum_divergence_difference_per_s':max_divergence,'maximum_cell_balance_m3_s':max_balance,'limitations':'Small synthetic mesh and dense per-cell constraint solve; not momentum, pressure, no-slip, WSS, FSI or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return 0 if result['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
