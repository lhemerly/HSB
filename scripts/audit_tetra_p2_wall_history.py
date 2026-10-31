#!/usr/bin/env python3
"""Audit every accepted moving-mesh P2 shear frame and its sampled history."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_wall_shear import sample

FIELDS=('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_volumes_m3','circuit_pressures_pa')

def audit(path,reference):
    d=json.loads(path.read_text());old=json.loads(reference.read_text()) if reference is not None else None;initial=d['initial'];final=d['final'];wall=d['wall_shear'];frames=wall['history_frames'];metrics=wall['history_metrics'];samples=wall['samples'];steps=d['steps']
    if len(frames)!=len(steps)+1 or len(metrics)!=len(samples):raise ValueError('frame count')
    if old is not None:
        if any(final[k]!=old['final'][k] for k in FIELDS):raise ValueError('observation changed final state')
        if d['steps']!=old['steps']:raise ValueError('observation changed step records')
    t=np.array([x['time_s'] for x in frames]);expected=np.array([0.]+[x['time_s'] for x in steps])
    if not np.array_equal(t,expected) or np.any(np.diff(t)<=0):raise ValueError('frame times')
    if frames[0]['vertices_m']!=initial['vertices'] or frames[0]['velocity_m_s']!=initial['velocity'] or frames[-1]['vertices_m']!=final['fluid_vertices_m'] or frames[-1]['velocity_m_s']!=final['fluid_velocity_m_s']:raise ValueError('endpoint data')
    cells=np.asarray(initial['cells']);nodes=np.asarray(initial['cell_nodes']);faces=initial['boundary_faces'];mu=initial['mu'];values=[];max_shear_error=0.
    for frame in frames:
        xyz=np.asarray(frame['vertices_m']);u=np.asarray(frame['velocity_m_s']);got=np.asarray(frame['shear_pa']);computed=[]
        for row in samples:
            _,_,_,s=sample(xyz,cells,nodes,u,faces[row['face']]['vertices'],np.asarray(row['barycentric']),mu);computed.append(s)
        computed=np.asarray(computed)
        if got.shape!=computed.shape or not np.allclose(got,computed,atol=1e-11,rtol=1e-9):raise ValueError('independent shear mismatch')
        max_shear_error=max(max_shear_error,float(np.max(abs(got-computed))));values.append(computed)
    values=np.asarray(values);magnitudes=np.linalg.norm(values,axis=2);dt=np.diff(t)[:,None]
    avg=np.sum(dt*(magnitudes[:-1]+magnitudes[1:])/2,axis=0)/(t[-1]-t[0]);vector=np.sum(dt[:,:,None]*(values[:-1]+values[1:])/2,axis=0)/(t[-1]-t[0]);peak=np.max(magnitudes,axis=0)
    for i,row in enumerate(metrics):
        if row['face']!=samples[i]['face'] or row['barycentric']!=samples[i]['barycentric']:raise ValueError('sample identity')
        osi=None if avg[i]==0 else float(np.clip(.5*(1-np.linalg.norm(vector[i])/avg[i]),0,.5))
        if not np.isclose(row['tawss_pa'],avg[i],atol=1e-11,rtol=1e-9) or not np.isclose(row['sampled_peak_pa'],peak[i],atol=1e-11,rtol=1e-9):raise ValueError('history magnitude')
        if osi is None:
            if row['osi'] is not None:raise ValueError('undefined OSI')
        elif not np.isclose(row['osi'],osi,atol=1e-10,rtol=1e-9):raise ValueError('history OSI')
    return {'steps':len(steps),'duration_s':float(t[-1]-t[0]),'frames':len(frames),'samples_per_frame':len(samples),'maximum_shear_reconstruction_error_pa':max_shear_error,'maximum_sampled_shear_pa':float(peak.max()),'tawss_pa':avg.tolist(),'osi':[x['osi'] for x in metrics],'peak_pa':peak.tolist(),'solver_state_and_records_match_prior':True if old is not None else None}

def main():
    cases,ref,out=map(Path,sys.argv[1:4]);ns=[int(x) for x in sys.argv[4:]]
    if len(ns)<2 or len(set(ns))!=len(ns):raise ValueError('distinct refinements required')
    results=[audit(cases/f'case-{n}.json',ref/f'case-{n}.json') for n in ns]
    if any(r['steps']!=n or abs(r['duration_s']-results[0]['duration_s'])>1e-12 for n,r in zip(ns,results)):raise ValueError('unequal duration or steps')
    diffs={k:[float(np.max(np.abs(np.asarray(b[k])-np.asarray(a[k])))) for a,b in zip(results,results[1:])] for k in ('tawss_pa','peak_pa')}
    # OSI can be undefined at a zero-shear sample; do not manufacture a value.
    output={'checks_passed':True,'cases':results,'successive_maximum_differences':diffs,'scope':'short synthetic coupled startup; sampled world-frame metrics, not exact errors or clinical values'}
    with out.open('x') as f:json.dump(output,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(output))
if __name__=='__main__':main()
