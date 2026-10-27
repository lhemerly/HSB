#!/usr/bin/env python3
"""Independent sampled tetrahedron and connectivity audit of mapped public case."""
from collections import deque
import hashlib,json,resource,time
from pathlib import Path
from vtk_stream_reference import StreamVtk
import numpy as np
ROOT=Path('data/coronary-healthy-validation');PREP=ROOT/'prepared-v5';STUDY=ROOT/'tetra-voxel-study-v2';OUT=ROOT/'tetra-voxel-audit-v5';REPORT=Path('docs/evidence/tetra-voxel-reference-study-v2.json')
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def components(mask,n,allow_diagonal=False):
    visited=np.zeros(len(mask),dtype=bool);counts=[]
    for start in np.flatnonzero(mask):
        if visited[start]:continue
        visited[start]=True;q=deque([int(start)]);size=0
        while q:
            i=q.popleft();size+=1;x=i%n;y=(i//n)%n;z=i//(n*n)
            for dz in [-1,0,1]:
                for dy in [-1,0,1]:
                    for dx in [-1,0,1]:
                        distance=abs(dx)+abs(dy)+abs(dz)
                        if distance==0 or distance>(2 if allow_diagonal else 1):continue
                        xx=x+dx;yy=y+dy;zz=z+dz
                        if 0<=xx<n and 0<=yy<n and 0<=zz<n:
                            j=(zz*n+yy)*n+xx
                            if mask[j] and not visited[j]:visited[j]=True;q.append(j)
        counts.append(size)
    return sorted(counts,reverse=True)
def main():
    start=time.monotonic();OUT.mkdir(parents=True,exist_ok=False);study=json.loads(REPORT.read_text());prep=json.loads((PREP/'preparation.json').read_text());assert sha(STUDY/'study.json')==sha(REPORT) and study['exit_code']==0 and study['resource_limits_met'] and study['source_preparation_sha256']==sha(PREP/'preparation.json') and study['source_vtu_sha256']==sha(PREP/'native-source.vtu')
    for name,h in study['artifact_sha256'].items():assert sha(STUDY/name)==h
    for name in ['mesh.npz','witness-fields.npz']:assert sha(PREP/name)==prep['output_sha256'][name]
    with np.load(PREP/'mesh.npz',allow_pickle=False) as d:p=d['positions']*.01
    geometry=PREP/'result-geometry.vtu';assert sha(geometry)==prep['output_sha256']['result-geometry.vtu']
    with geometry.open('rb') as stream:
        reader=StreamVtk(stream,geometry.stat().st_size);key=reader.key('Cells','connectivity');values=dict(reader.arrays([key]));reader.finish();cells=values[key].reshape(-1,4).astype(np.uint32)
    assert cells.shape==(3831813,4) and np.all(cells<len(p))
    with np.load(PREP/'witness-fields.npz',allow_pickle=False) as d:pressure=d['pressure_10020'];velocity=d['velocity_10020']
    queries=[];runs=[];rng=np.random.default_rng(20261027)
    for row in study['native_report']['runs']:
        assert row['status']=='completed';n=row['n'];path=STUDY/'data'/f'grid-{n}';mask=np.fromfile(path/'mask.u8','u1');owners=np.fromfile(path/'owner.u32','<u4');bary=np.fromfile(path/'bary.f64','<f8').reshape(-1,4);fields=np.fromfile(path/'fields.f64','<f8').reshape(-1,4)
        assert len(mask)==len(owners)==len(bary)==len(fields)==n**3 and np.isin(mask,[0,1]).all() and np.isfinite(bary).all() and np.isfinite(fields).all() and int(mask.sum())==row['fluid_centers'] and (owners[mask==0]==np.uint32(2**32-1)).all() and (owners[mask==1]<len(cells)).all() and (bary[mask==0]==0).all() and (fields[mask==0]==0).all()
        mask3=mask.reshape(n,n,n);faces=[mask3[:,:,0],mask3[:,:,-1],mask3[:,0,:],mask3[:,-1,:],mask3[0,:,:],mask3[-1,:,:]];assert [int(v.sum()) for v in faces]==row['outer_face_fluid_counts']
        counts=components(mask,n);diagonal=components(mask,n,True);runs.append({'n':n,'fluid_centers':int(mask.sum()),'components_6_neighbour':len(counts),'largest_component_6':counts[0] if counts else 0,'largest_component_6_fraction':counts[0]/int(mask.sum()),'component_sizes_6':counts,'components_18_neighbour':len(diagonal),'largest_component_18':diagonal[0] if diagonal else 0,'largest_component_18_fraction':diagonal[0]/int(mask.sum()),'component_sizes_18':diagonal,'sampled_volume_relative_error':row['sampled_volume_m3_under_declared_scale']/row['source_volume_m3_under_declared_scale']-1})
        for state in [0,1]:
            choices=np.flatnonzero(mask==state);assert len(choices)>=6
            for index in rng.choice(choices,size=6,replace=False):
                index=int(index);xyz=np.array([index%n,(index//n)%n,index//(n*n)]);center=np.asarray(row['origin_m'])+(xyz+.5)*row['spacing_m'];queries.append({'n':n,'index':index,'center':center,'mask':state,'owner':int(owners[index]),'bary':bary[index].copy(),'field':fields[index].copy(),'matches':[]})
    # Search every tetrahedron independently for the 36 selected points.
    centers=np.stack([x['center'] for x in queries]);chunk=20000
    for start_cell in range(0,len(cells),chunk):
        c=cells[start_cell:start_cell+chunk];xyz=p[c];lo=xyz.min(axis=1);hi=xyz.max(axis=1);padding=(hi-lo)*1e-6+1e-14;lo-=padding;hi+=padding
        for qi,center in enumerate(centers):
            candidates=np.flatnonzero(np.all((center>=lo)&(center<=hi),axis=1))
            for j in candidates:
                tetra=xyz[j];matrix=(tetra[1:]-tetra[0]).T
                b=np.linalg.solve(matrix,center-tetra[0]);w=np.array([1-b.sum(),*b]);
                if np.all(w>=-1e-10) and np.all(w<=1+1e-10):queries[qi]['matches'].append((start_cell+int(j),w))
    checks=[];max_bary=0.;max_field=0.
    for x in queries:
        matches=x['matches'];assert bool(matches)==bool(x['mask'])
        if matches:
            owner,w=min(matches,key=lambda pair:pair[0]);assert x['owner']==owner;max_bary=max(max_bary,float(np.max(abs(w-x['bary']))));ids=cells[owner];expected=np.r_[w@velocity[ids],w@pressure[ids]];max_field=max(max_field,float(np.max(abs(expected-x['field']))));assert np.allclose(w,x['bary'],rtol=0,atol=1e-9) and np.allclose(expected,x['field'],rtol=1e-10,atol=1e-8), (x['n'],x['index'],owner,w,x['bary'],expected,x['field'])
        checks.append({'n':x['n'],'index':x['index'],'mask':x['mask'],'independent_matches':len(matches),'owner':x['owner'] if matches else None})
    assert len(queries)==36
    result={'schema':'tetra-voxel-reference-audit-v1','passed':True,'study_sha256':sha(REPORT),'audit_script_sha256':sha(__file__),'post_study_plan_sha256':sha('docs/tetra-voxel-map-plan.md'),'sampled_centers':checks,'selected_centers_per_grid':{'fluid':6,'solid':6},'max_barycentric_absolute_difference':max_bary,'max_field_absolute_difference_source_units':max_field,'runs':runs,'physical_units_verified':False,'timestamps_verified':False,'anatomical_flow_accepted':False,'clinical_validation':False,'reserved_evaluation_loaded':False,'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    with (OUT/'audit.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    with Path('docs/evidence/tetra-voxel-reference-audit-v3.json').open('xb') as f:f.write((OUT/'audit.json').read_bytes())
    print(json.dumps({'passed':True,'selected':len(queries),'runs':runs,'max_bary':max_bary,'max_field':max_field,'wall_seconds':result['wall_seconds'],'peak_rss_kib':result['peak_rss_kib']}))
if __name__=='__main__':main()
