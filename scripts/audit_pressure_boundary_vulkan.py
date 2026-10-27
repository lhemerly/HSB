#!/usr/bin/env python3
"""Independently audit GPU pressure-plane arrays, ledgers and CPU comparisons."""
import argparse
import json
from pathlib import Path

import numpy as np
import audit_pressure_boundary as audit

CPU=Path('data/direct-flow-validation/pressure-boundary-v2')
CPU_AUDIT=Path('data/direct-flow-validation/pressure-boundary-audit-v2.json')


def main(root):
    path=root/'results.json';result=json.loads(path.read_text());old=json.loads((CPU/'results.json').read_text());previous=json.loads(CPU_AUDIT.read_text())
    issues=[];rows=[];fields={}
    if not result['passed'] or not old['passed'] or not previous['passed']:issues.append('campaign status')
    if result['cpu_results_sha256']!=audit.sha(CPU/'results.json') or result['cpu_audit_sha256']!=audit.sha(CPU_AUDIT):issues.append('CPU evidence hashes')
    if previous['script_sha256']!=audit.sha(Path('scripts/audit_pressure_boundary.py')):issues.append('independent preflight source')
    if result['binary_sha256']!=audit.sha(root/'pressure-boundary-vulkan'):issues.append('GPU binary hash')
    for path,digest in result['source_sha256'].items():
        if audit.sha(root/'sources'/path)!=digest or audit.sha(Path(path))!=digest:issues.append('source '+path)
    pre=result['preflight'];pr=dict(pre['report']);led=np.fromfile(root/'preflight/ledger.f32',dtype='<f4').astype('f8').reshape(pr['steps'],pr['groups_per_step'],4).sum(axis=(0,1))
    pr.update({'inward_left_total_lattice':float(led[0]),'inward_right_total_lattice':float(led[1]),'collision_change_total_lattice':float(led[2])})
    precheck=audit.preflight(root,{'preflight':{'report':pr}})
    precheck['checks']={'population':precheck['max_population_error']<=2e-7,
        'left':abs(precheck['left_error'])<=1e-5,'right':abs(precheck['right_error'])<=1e-5,
        'collision':abs(precheck['collision_error'])<=1e-5}
    if not all(precheck['checks'].values()):issues.append('preflight')
    if audit.sha(root/'preflight/initial.f32')!=audit.sha(CPU/'preflight/initial.f32'):issues.append('preflight input')
    for name,digest in pre['files'].items():
        if audit.sha(root/'preflight'/name)!=digest:issues.append('preflight file '+name)
    old_by_name={r['name']:r for r in old['runs']}
    for run in result['runs']:
        name=run['name'];r=run['report'];n=r['n'];s=r['steps'];directory=root/name;cpu=old_by_name[name]
        for filename,digest in run['files'].items():
            if audit.sha(directory/filename)!=digest:issues.append('file '+name+'/'+filename)
        original=audit.arrays(directory/'initial.f32',n)+audit.W;final=audit.arrays(directory/'final.f32',n)+audit.W
        cpu_f=audit.arrays(CPU/name/'final.f32',n)+audit.W
        rho=final.sum(axis=-1);moment=np.einsum('...q,qa->...a',final,audit.V);u=moment/rho[...,None]*(r['spacing_m']/r['timestep_s'])
        cr=cpu_f.sum(axis=-1);cu=np.einsum('...q,qa->...a',cpu_f,audit.V)/cr[...,None]*(r['spacing_m']/r['timestep_s'])
        vel=u[:,:,1:-1];cu=cu[:,:,1:-1];p=1060.*(r['spacing_m']/r['timestep_s'])**2/3*(rho[:,:,1:-1]-1)
        cp=1060.*(r['spacing_m']/r['timestep_s'])**2/3*(cr[:,:,1:-1]-1)
        profile,flow=audit.reference(n);axial=np.broadcast_to(profile[None,:,None],(n,n,n-2));target=np.zeros_like(vel);target[...,0]=axial;un=np.linalg.norm(target)
        expected=np.broadcast_to(50*(n-1-2*np.arange(1,n-1))*r['spacing_m'],p.shape);pn=np.linalg.norm(expected)
        ledger=np.fromfile(directory/'ledger.f32',dtype='<f4').astype('f8').reshape(s,r['groups_per_step'],4)
        total=ledger[:,:,:3].sum(axis=(0,1));last=ledger[-1,:,:3].sum(axis=0);scale=r['spacing_m']**3/r['timestep_s']
        mass0=float(original[:,:,1:-1].sum());mass1=float(final[:,:,1:-1].sum());balance=float(abs(mass1-mass0-total.sum())/mass0)
        qin=float(last[0]*scale);qout=float(-last[1]*scale);m=result['metrics'][name]
        v=float(np.linalg.norm(vel-target)/un);pe=float(np.linalg.norm(p-expected)/pn);trans=float(np.linalg.norm(vel[...,1:])/un)
        dv=float(np.linalg.norm(vel-cu)/un);dmax=float(np.max(abs(vel-cu)));dp=float(np.linalg.norm(p-cp)/pn)
        qiv=float(abs(qin-cpu['metrics']['inlet_flow_m3_s'])/flow);qov=float(abs(qout-cpu['metrics']['outlet_flow_m3_s'])/flow)
        expected_metrics={'velocity_l2':v,'pressure_l2':pe,'transverse_l2':trans,'velocity_vs_cpu':dv,
            'velocity_max_vs_cpu_m_s':dmax,'pressure_vs_cpu':dp,'inlet_vs_cpu':qiv,'outlet_vs_cpu':qov,'mass_balance_relative':balance}
        differences={k:abs(m[k]-value) for k,value in expected_metrics.items()}
        checks={'metrics':max(differences.values())<=1e-10,'input':audit.sha(directory/'initial.f32')==audit.sha(CPU/name/'initial.f32'),
           'finite':bool(np.isfinite(final).all() and np.isfinite(ledger).all() and np.min(final)>0 and np.min(rho)>0),
           'ledger':balance<=1e-8,'mass':abs(mass0-r['initial_interior_mass_lattice'])<=1e-8 and abs(mass1-r['final_interior_mass_lattice'])<=1e-8,
           'mach':r['maximum_mach']<=.15,'parity':dv<=.005 and dmax<=1e-4 and dp<=.01 and qiv<=.005 and qov<=.005,
           'resources':run['resource_passed'],'headroom':run['total_vram_bytes']-run['peak_sampled_device_wide_vram_bytes']>=1024**3}
        if not all(checks.values()):issues.append('case '+name)
        fields[(n,s)]=vel;rows.append({'name':name,'checks':checks,'velocity_l2':v,'pressure_l2':pe,'transverse_l2':trans,'mass_balance_relative':balance,
            'velocity_vs_cpu':dv,'pressure_vs_cpu':dp,'inlet_m3_s':qin,'outlet_m3_s':qout,
            'inlet_flow_relative_error':abs(qin-flow)/flow,'outlet_flow_relative_error':abs(qout-flow)/flow,'metric_differences':differences})
    if len(rows)==5:
        v=[r['velocity_l2'] for r in rows[:3]];p=[r['pressure_l2'] for r in rows[:3]]
        profile,_=audit.reference(16);norm=np.linalg.norm(np.broadcast_to(profile[None,:,None],(16,16,14)))
        d=[float(np.linalg.norm(fields[(16,a)]-fields[(16,b)])/norm) for a,b in ((363,726),(726,1452))]
        if not(v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2]
          and v[-1]<=.05 and p[-1]<=.1 and rows[2]['transverse_l2']<=.01
          and rows[2]['inlet_flow_relative_error']<=.1 and rows[2]['outlet_flow_relative_error']<=.1
          and d[1]<=.02 and d[1]<=d[0]):issues.append('refinement')
    else:issues.append('incomplete runs');d=[]
    return {'schema':'pressure-boundary-vulkan-independent-audit-v1','passed':not issues,'issues':issues,'preflight':precheck,'runs':rows,
        'time_differences':d,'results_sha256':audit.sha(root/'results.json'),'cpu_results_sha256':audit.sha(CPU/'results.json'),
        'script_sha256':audit.sha(Path(__file__)),'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    r=main(args.input);args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':r['passed'],'issues':r['issues'],'preflight':r['preflight']}),flush=True)
    raise SystemExit(0 if r['passed'] else 2)
