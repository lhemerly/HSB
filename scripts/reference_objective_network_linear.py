#!/usr/bin/env python3
"""Independent linearized staggered-grid continuum reference for the objective fixture.

This solves linearized 1D mass and momentum equations coupled to the two
nonlinear-in-time compartment laws, with recorded piecewise-linear 3D sources.
It does not reuse the production network solver or its substep durations.
"""
import hashlib
import json
import math
import sys
import time
from pathlib import Path
import numpy as np

np.seterr(over='raise', invalid='raise', divide='raise')


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: reference_objective_network_linear.py TRACE_JSON OUTPUT_JSON')
    raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw);v=d['vessel'];comp=d['compartments'];rows=d['observations']
    assert d['schema']=='objective-active-synthetic-v1' and len(rows)==d['steps'] and v['cells']%8==0
    L=v['length_m'];area0=v['reference_area_m2'];k=v['stiffness_pa'];rho=v['density_kg_m3'];mu=v['viscosity_pa_s'];R=v['resistance_pa_s_m3'];p_ref=v['reference_pressure_pa'];period=d['period_s']
    compliance_per_length=2*area0/k;inertance_per_length=rho/area0;friction=8*math.pi*mu/(rho*area0)
    speed=1/math.sqrt(compliance_per_length*inertance_per_length); base_cells=np.asarray(v['initial_cells'])
    assert base_cells.shape==(v['cells'],2) and np.max(np.abs(base_cells[:,0]-area0))==0 and np.max(np.abs(base_cells[:,1]))==0
    assert len(d['initial_compartment_volumes_m3'])==2 and R>0 and compliance_per_length>0 and inertance_per_length>0
    initial_vol=np.asarray(d['initial_compartment_volumes_m3'],dtype=float)
    sources=[(np.asarray(r['source_start_m3_s'],dtype=float),np.asarray(r['source_end_m3_s'],dtype=float)) for r in rows]
    times=np.array([r['time_s'] for r in rows]);assert np.all(np.diff(np.r_[0.,times])>0)
    group=v['cells']//8
    actual_p=np.asarray([[p_ref+k*(math.sqrt(a/area0)-1) for a,_ in r['vessel_cells']] for r in rows]).reshape(len(rows),8,group).mean(axis=2)
    actual_q=np.asarray([[q for _,q in r['vessel_cells']] for r in rows]).reshape(len(rows),8,group).mean(axis=2)
    actual_vol=np.asarray([r['compartment_volumes_m3'] for r in rows]);actual_comp=np.asarray([r['compartment_pressures_pa'] for r in rows])
    actual_mach=max(abs(q/a)/math.sqrt(k/(2*rho)*math.sqrt(a/area0)) for r in rows for a,q in r['vessel_cells'])
    actual_strain=max(abs(math.sqrt(a/area0)-1) for r in rows for a,_ in r['vessel_cells'])
    def comp_pressure(t,vol):
        phase=(t/period)%1.; fraction=comp['active_fraction'];act=math.sin(math.pi*phase/fraction)**2 if phase<fraction else 0.
        return np.array([(comp['chamber_min_pa_m3']+(comp['chamber_max_pa_m3']-comp['chamber_min_pa_m3'])*act)*(vol[0]-comp['unstressed_m3'][0]),
                         (vol[1]-comp['unstressed_m3'][1])/comp['vascular_compliance_m3_pa']])
    def run(n,substep_divisor=1):
        assert n%8==0;dx=L/n;hmax=.4*min(dx/speed,R*compliance_per_length*dx)/substep_divisor
        # y contains compartment volumes, cell pressure, and interior face flows.
        y=np.empty(2+n+n-1);y[:2]=initial_vol;y[2:2+n]=p_ref;y[2+n:]=0.
        initial_total=float(np.sum(initial_vol)+L*area0);source_total=0.;mass_error=0.;total_substeps=0
        sampled_pressure_strain=0.;sampled_mach=0.
        samples_p=[];samples_q=[];samples_vol=[];samples_comp=[];m=n//8
        def rhs(t,y,source):
            vol=y[:2];pressure=y[2:2+n];interior=y[2+n:];pcomp=comp_pressure(t,vol)
            edge=np.empty(n+1);edge[0]=(pcomp[0]-pressure[0])/R;edge[1:n]=interior;edge[n]=(pressure[-1]-pcomp[1])/R
            out=np.empty_like(y);out[0]=source[0]-edge[0];out[1]=source[1]+edge[n]
            out[2:2+n]=(edge[:-1]-edge[1:])/(compliance_per_length*dx)
            out[2+n:]=-(pressure[1:]-pressure[:-1])/(inertance_per_length*dx)-friction*interior
            return out
        equilibrium=np.empty_like(y);equilibrium[:2]=initial_vol;equilibrium[2:2+n]=p_ref;equilibrium[2+n:]=0.
        equilibrium_residual=float(np.max(np.abs(rhs(0.,equilibrium,np.zeros(2)))))
        previous=0.
        for row,(s0,s1) in zip(rows,sources):
            target=row['time_s'];interval=target-previous;count=math.ceil(interval/hmax);h=interval/count
            for j in range(count):
                frac=j/count;tm=previous+j*h;src0=s0+frac*(s1-s0);srcm=s0+(frac+0.5/count)*(s1-s0);src1=s0+(frac+1/count)*(s1-s0)
                a=rhs(tm,y,src0);b=rhs(tm+h/2,y+h*a/2,srcm);c=rhs(tm+h/2,y+h*b/2,srcm);e=rhs(tm+h,y+h*c,src1)
                y=y+h*(a+2*b+2*c+e)/6
            total_substeps+=count;source_total+=.5*interval*float(np.sum(s0+s1))
            vol=y[:2];p=y[2:2+n];q=y[2+n:];pc=comp_pressure(target,vol);edges=np.r_[(pc[0]-p[0])/R,q,(p[-1]-pc[1])/R]
            assert np.all(vol>0) and np.isfinite(y).all()
            sampled_pressure_strain=max(sampled_pressure_strain,float(np.max(np.abs(p-p_ref)))/k)
            sampled_mach=max(sampled_mach,float(np.max(np.abs(edges)))/(area0*speed))
            coarsep=p.reshape(8,m).mean(axis=1);coarseq=(.5*(edges[:-1]+edges[1:])).reshape(8,m).mean(axis=1)
            samples_p.append(coarsep);samples_q.append(coarseq);samples_vol.append(vol.copy());samples_comp.append(pc)
            total=float(np.sum(vol)+L*area0+compliance_per_length*dx*np.sum(p-p_ref));mass_error=max(mass_error,abs(total-initial_total-source_total));previous=target
        return {'cells':n,'substep_divisor':substep_divisor,'substeps':total_substeps,'maximum_step_s':hmax,'mass_error_m3':mass_error,'equilibrium_max_derivative':equilibrium_residual,
                'sampled_reference_pressure_strain':sampled_pressure_strain,'sampled_reference_mach':sampled_mach,
                'p':np.asarray(samples_p),'q':np.asarray(samples_q),'volume':np.asarray(samples_vol),'compartment_pressure':np.asarray(samples_comp)}
    begin=time.monotonic();runs=[run(n) for n in (128,256,512,1024,2048)];half=run(2048,2);finest=half
    scales={'p':float(np.max(np.abs(finest['p']-p_ref))),'q':float(np.max(np.abs(finest['q']))),
            'volume':float(np.max(np.abs(finest['volume']))),'compartment_pressure':float(np.max(np.abs(finest['compartment_pressure'])))}
    assert all(math.isfinite(s) and s>0 for s in scales.values())
    def compare(a,b):
        return {key:{'maximum_absolute_difference':float(np.max(np.abs(a[key]-b[key]))),
                     'difference_over_finest_scale':float(np.max(np.abs(a[key]-b[key])))/scales[key]} for key in scales}
    spatial=[{'coarse':a['cells'],'fine':b['cells'],'fields':compare(a,b)} for a,b in zip(runs,runs[1:])];temporal=compare(runs[-1],half)
    physical={'p':actual_p,'q':actual_q,'volume':actual_vol,'compartment_pressure':actual_comp};production=compare(physical,finest)
    checks={'reference_mass':max(r['mass_error_m3'] for r in [*runs,half])<1e-20,
            'reference_equilibrium':max(r['equilibrium_max_derivative'] for r in [*runs,half])<1e-12,
            'reference_spatial_0_5_percent':all(v['difference_over_finest_scale']<=0.005 for v in spatial[-1]['fields'].values()),
            'reference_temporal_0_1_percent':all(v['difference_over_finest_scale']<=0.001 for v in temporal.values())}
    def pack(r):
        return {key:(value.tolist() if isinstance(value,np.ndarray) else value) for key,value in r.items()}
    output={'schema':'objective-network-linear-continuum-reference-v1','source_sha256':hashlib.sha256(raw).hexdigest(),
            'status':'qualified' if all(checks.values()) else 'unqualified','checks':checks,'elapsed_seconds':time.monotonic()-begin,
            'production_cells':v['cells'],'vessel_wave_speed_m_s':speed,'maximum_observed_pressure_strain':actual_strain,'maximum_observed_mach':actual_mach,
            'field_scales':scales,'runs':[pack(x) for x in runs],'half_step':pack(half),'spatial_comparisons':spatial,
            'temporal_comparison':temporal,'production_comparison':production,
            'scope':'Linearized staggered-grid vessel continuum with time-varying compartment laws and the recorded FSI source waveform. Not a nonlinear reference, independent FSI model, unit-provenance check or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(output,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'status':output['status'],'checks':checks,'spatial':spatial[-1]['fields'],'temporal':temporal,'production':production},sort_keys=True))
    return 0 if output['status']=='qualified' else 1


if __name__=='__main__':raise SystemExit(main())
