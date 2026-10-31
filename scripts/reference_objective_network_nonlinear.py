#!/usr/bin/env python3
"""Nonlinear staggered-grid continuum reference for the objective fixture."""
import hashlib
import json
import math
import sys
import time
from pathlib import Path
import numpy as np
from objective_nonlinear_staggered import rk4, stage

np.seterr(over='raise',invalid='raise',divide='raise')


def main():
    if len(sys.argv)!=3:raise SystemExit('usage: reference_objective_network_nonlinear.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw);v=d['vessel'];comp=d['compartments'];rows=d['observations']
    assert d['schema']=='objective-active-synthetic-v1' and len(rows)==d['steps'] and v['cells']%8==0
    L=v['length_m'];a0=v['reference_area_m2'];k=v['stiffness_pa'];rho=v['density_kg_m3'];R=v['resistance_pa_s_m3'];pref=v['reference_pressure_pa'];period=d['period_s']
    compliance=2*a0/k;inertance=rho/a0;speed=1/math.sqrt(compliance*inertance);base=np.asarray(v['initial_cells']);initial_vol=np.asarray(d['initial_compartment_volumes_m3'])
    assert base.shape==(v['cells'],2) and np.max(np.abs(base[:,0]-a0))==0 and np.max(np.abs(base[:,1]))==0 and len(initial_vol)==2
    sources=[(np.asarray(r['source_start_m3_s']),np.asarray(r['source_end_m3_s'])) for r in rows]
    def comp_pressure(t,vol):
        phase=(t/period)%1.;fraction=comp['active_fraction'];activation=math.sin(math.pi*phase/fraction)**2 if phase<fraction else 0.
        return np.array([(comp['chamber_min_pa_m3']+(comp['chamber_max_pa_m3']-comp['chamber_min_pa_m3'])*activation)*(vol[0]-comp['unstressed_m3'][0]),
                         (vol[1]-comp['unstressed_m3'][1])/comp['vascular_compliance_m3_pa']])
    group=v['cells']//8
    actual_p=np.asarray([[pref+k*(math.sqrt(a/a0)-1) for a,_ in r['vessel_cells']] for r in rows]).reshape(len(rows),8,group).mean(axis=2)
    actual_q=np.asarray([[q for _,q in r['vessel_cells']] for r in rows]).reshape(len(rows),8,group).mean(axis=2)
    actual={'p':actual_p,'q':actual_q,'volume':np.asarray([r['compartment_volumes_m3'] for r in rows]),'compartment_pressure':np.asarray([r['compartment_pressures_pa'] for r in rows])}
    observed_strain=max(abs(math.sqrt(a/a0)-1) for row in rows for a,_ in row['vessel_cells'])
    observed_mach=max(abs(q/a)/(speed*math.sqrt(math.sqrt(a/a0))) for row in rows for a,q in row['vessel_cells'])
    def run(n,divisor=1):
        assert n%8==0;dx=L/n;hmax=.4*min(dx/speed,R*compliance*dx)/divisor;m=n//8
        y=np.empty(2+n+n-1);y[:2]=initial_vol;y[2:2+n]=pref;y[2+n:]=0.;initial_total=float(np.sum(initial_vol)+L*a0);source_total=0.;mass_error=0.;total_steps=0
        equilibrium=float(np.max(np.abs(stage(0.,y,np.zeros(2),n,v,comp_pressure))))
        samples={'p':[],'q':[],'volume':[],'compartment_pressure':[]};max_strain=0.;max_mach=0.;previous=0.
        for row,(s0,s1) in zip(rows,sources):
            target=row['time_s'];interval=target-previous;assert interval>0;count=math.ceil(interval/hmax);h=interval/count
            for j in range(count):
                f=j/count;t=previous+j*h;source0=s0+f*(s1-s0);sourcem=s0+(f+.5/count)*(s1-s0);source1=s0+(f+1/count)*(s1-s0)
                y=rk4(t,y,h,source0,sourcem,source1,n,v,comp_pressure)
            total_steps+=count;source_total+=.5*interval*float(np.sum(s0+s1));vol=y[:2];p=y[2:2+n];q=y[2+n:];pc=comp_pressure(target,vol)
            assert np.isfinite(y).all() and np.all(vol>0);root=1+(p-pref)/k;assert np.all(root>0);area=a0*root*root
            edges=np.r_[(pc[0]-p[0])/R,q,(p[-1]-pc[1])/R];qcenter=.5*(edges[:-1]+edges[1:]);max_strain=max(max_strain,float(np.max(np.abs(root-1))))
            max_mach=max(max_mach,float(np.max(np.abs(qcenter/area)/(speed*np.sqrt(root)))))
            samples['p'].append(p.reshape(8,m).mean(axis=1));samples['q'].append(qcenter.reshape(8,m).mean(axis=1));samples['volume'].append(vol.copy());samples['compartment_pressure'].append(pc)
            total=float(np.sum(vol)+dx*np.sum(area));mass_error=max(mass_error,abs(total-initial_total-source_total));previous=target
        return {'cells':n,'substep_divisor':divisor,'substeps':total_steps,'maximum_step_s':hmax,'mass_error_m3':mass_error,'equilibrium_max_derivative':equilibrium,
                'sampled_reference_pressure_strain':max_strain,'sampled_reference_mach':max_mach,**{key:np.asarray(value) for key,value in samples.items()}}
    begin=time.monotonic();runs=[run(n) for n in (128,256,512,1024,2048)];half=run(2048,2)
    scales={'p':float(np.max(np.abs(half['p']-pref))),'q':float(np.max(np.abs(half['q']))),'volume':float(np.max(np.abs(half['volume']))),'compartment_pressure':float(np.max(np.abs(half['compartment_pressure'])))}
    assert all(math.isfinite(x) and x>0 for x in scales.values())
    def compare(a,b):
        return {key:{'maximum_absolute_difference':float(np.max(np.abs(a[key]-b[key]))),'difference_over_finest_scale':float(np.max(np.abs(a[key]-b[key])))/scales[key]} for key in scales}
    spatial=[{'coarse':a['cells'],'fine':b['cells'],'fields':compare(a,b)} for a,b in zip(runs,runs[1:])];temporal=compare(runs[-1],half);production=compare(actual,half)
    checks={'reference_mass':max(r['mass_error_m3'] for r in [*runs,half])<1e-20,'reference_equilibrium':max(r['equilibrium_max_derivative'] for r in [*runs,half])<1e-12,
            'reference_spatial_0_5_percent':all(x['difference_over_finest_scale']<=.005 for x in spatial[-1]['fields'].values()),
            'reference_temporal_0_1_percent':all(x['difference_over_finest_scale']<=.001 for x in temporal.values())}
    def pack(x):return {key:(value.tolist() if isinstance(value,np.ndarray) else value) for key,value in x.items()}
    result={'schema':'objective-network-nonlinear-continuum-reference-v1','source_sha256':hashlib.sha256(raw).hexdigest(),'production_cells':v['cells'],
      'status':'qualified' if all(checks.values()) else 'unqualified','checks':checks,'elapsed_seconds':time.monotonic()-begin,'vessel_wave_speed_m_s':speed,
      'maximum_observed_pressure_strain':observed_strain,'maximum_observed_mach':observed_mach,
      'field_scales':scales,'runs':[pack(x) for x in runs],'half_step':pack(half),'spatial_comparisons':spatial,'temporal_comparison':temporal,'production_comparison':production,
      'scope':'Nonlinear staggered-grid vessel continuum with the recorded FSI source waveform and time-varying compartments. Not an independent FSI model, physical-unit provenance check, anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'status':result['status'],'checks':checks,'production':production},sort_keys=True));return 0 if result['status']=='qualified' else 1


if __name__=='__main__':raise SystemExit(main())
