#!/usr/bin/env python3
"""Replay the fixture's 0D/1D stages with independently bisected boundaries.

This checks the recorded discrete integration, not continuum accuracy. The
one-vessel/two-compartment model and piecewise-linear sources are specific to
the synthetic objective cycle fixture. Root solves use tighter bisection than
the recorded solver's pressure tolerance.
"""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_objective_network_replay.py TRACE_JSON AUDIT_JSON')
    raw = Path(sys.argv[1]).read_bytes(); d = json.loads(raw); v = d['vessel']; rows = d['observations']
    assert d['schema'] in ('objective-active-synthetic-v1', 'hyperelastic-objective-active-synthetic-v1', 'active-matching-cycle-synthetic-v1') and len(rows) == d['steps']
    n = v['cells']; scheme = v.get('spatial_scheme','maccormack'); length = v['length_m']; a0 = v['reference_area_m2']; pref = v['reference_pressure_pa']
    assert scheme in ('maccormack','minmod','mc')
    stiffness = v['stiffness_pa']; rho = v['density_kg_m3']; mu = v['viscosity_pa_s']; resistance = v['resistance_pa_s_m3']
    cfl = v['cfl']; max_step = d['network_maximum_step_s']; circuit_step = d['network_effective_circuit_maximum_step_s']; period = d['period_s']; comp = d['compartments']
    dx = length / n; friction_k = 8 * math.pi * mu / rho
    assert 8 <= n <= 128 and len(v['initial_cells']) == n and resistance > 0 and cfl > 0

    def speed(area): return math.sqrt(stiffness / (2*rho) * math.sqrt(area/a0))
    def flux(x):
        a,q = x
        return np.array([q, q*q/a + stiffness*a*math.sqrt(a/a0)/(3*rho)])
    def pressure_at(t, volume):
        phase = (t / period) % 1.; fraction = comp['active_fraction']
        active = math.sin(math.pi * phase / fraction)**2 if phase < fraction else 0.
        return np.array([(comp['chamber_min_pa_m3'] + (comp['chamber_max_pa_m3']-comp['chamber_min_pa_m3'])*active)*(volume[0]-comp['unstressed_m3'][0]),
                         (volume[1]-comp['unstressed_m3'][1])/comp['vascular_compliance_m3_pa']])
    def boundary(cells, vol, time):
        pressures=pressure_at(time,vol); bounds=[]; out=[]; max_root_res=0.
        for index,sign in ((0,-1.),(-1,1.)):
            interior=cells[index]; adjacent=cells[1 if index==0 else -2]
            ai,qi=interior; ci=speed(ai)
            assert ai > 0 and abs(qi / ai) < ci
            w=1.5*(qi/ai+sign*4*ci)-0.5*(adjacent[1]/adjacent[0]+sign*4*speed(adjacent[0]))
            invariant=sign*w
            lo=invariant/5*(1+1e-5); hi=invariant/3*(1-1e-5)
            def evaluate(c):
                area=ai*(c/ci)**4; outward=area*(invariant-4*c)
                pres=pref+stiffness*(math.sqrt(area/a0)-1)
                return pres-resistance*outward-pressures[0 if index==0 else 1], area, outward
            assert evaluate(lo)[0] <= 0 <= evaluate(hi)[0]
            for _ in range(100):
                mid=0.5*(lo+hi)
                if mid == lo or mid == hi: break
                if evaluate(mid)[0] < 0: lo=mid
                else: hi=mid
            res,area,outward=evaluate(0.5*(lo+hi)); max_root_res=max(max_root_res,abs(res))
            bounds.append(np.array([area,sign*outward]));out.append(outward)
        return bounds,np.array(out),max_root_res
    def limited_fluxes(cells,bounds):
        def minmod(a,b):
            return np.where(a*b>0,np.sign(a)*np.minimum(np.abs(a),np.abs(b)),0.)
        slopes=np.zeros_like(cells);left=cells[1:-1]-cells[:-2];right=cells[2:]-cells[1:-1]
        slopes[1:-1]=minmod(left,right) if scheme=='minmod' else minmod(.5*(left+right),minmod(2*left,2*right))
        lf=cells[:-1]+.5*slopes[:-1];rf=cells[1:]-.5*slopes[1:]
        assert np.all(lf[:,0]>0) and np.all(rf[:,0]>0)
        waves=np.array([max(abs(a[1]/a[0])+speed(a[0]),abs(b[1]/b[0])+speed(b[0])) for a,b in zip(lf,rf)])
        internal=np.asarray([.5*(flux(a)+flux(b)-wave*(b-a)) for a,b,wave in zip(lf,rf,waves)])
        return np.vstack((flux(bounds[0]),internal,flux(bounds[1]))),float(np.max(waves))
    def stage_limit(cells,bounds):
        all_states=list(cells)+bounds
        vmax=max(abs(x[1]/x[0])+speed(x[0]) for x in all_states)
        fr=max(friction_k/x[0] for x in all_states)
        limit=min(cfl*dx/vmax,0.5/fr,max_step)
        if scheme!='maccormack':
            _,reconstructed_speed=limited_fluxes(cells,bounds)
            limit=min(limit,cfl*dx/reconstructed_speed)
        return limit
    def advance(cells,vol,t0,dt,source0,source1,durations):
        t=t0; root_max=0.; margin=0.
        for h in durations:
            assert np.isfinite(cells).all() and np.isfinite(vol).all() and np.all(cells[:,0] > 0) and np.all(vol > 0)
            bounds,out,err=boundary(cells,vol,t); root_max=max(root_max,err)
            first_limit=stage_limit(cells,bounds)
            src=source0+(t-t0)/dt*(source1-source0); rhs=out+src
            if scheme=='maccormack':
                old_flux=np.asarray([flux(x) for x in cells]);right=np.vstack((old_flux[1:],flux(bounds[1])))
                pred=cells-h/dx*(right-old_flux)
            else:
                old_faces,_=limited_fluxes(cells,bounds);pred=cells-h/dx*(old_faces[1:]-old_faces[:-1])
            pred[:,1]-=h*friction_k*cells[:,1]/cells[:,0]
            predvol=vol+h*rhs
            assert np.isfinite(pred).all() and np.isfinite(predvol).all() and np.all(pred[:,0] > 0) and np.all(predvol > 0)
            next_bounds,next_out,err=boundary(pred,predvol,t+h); root_max=max(root_max,err)
            src1=source0+(t+h-t0)/dt*(source1-source0);rhs1=next_out+src1
            if scheme=='maccormack':
                pred_flux=np.asarray([flux(x) for x in pred]);left=np.vstack((flux(next_bounds[0]),pred_flux[:-1]))
                nex=0.5*(cells+pred-h/dx*(pred_flux-left));nex[:,1]-=0.5*h*friction_k*pred[:,1]/pred[:,0]
                # Replace the one-sided stencil with physical boundary fluxes.
                nex[0]+=h/dx*(0.5*(flux(bounds[0])+flux(next_bounds[0]))-0.5*(old_flux[0]+flux(next_bounds[0])))
                nex[-1]-=h/dx*(0.5*(flux(bounds[1])+flux(next_bounds[1]))-0.5*(flux(bounds[1])+pred_flux[-1]))
            else:
                pred_faces,_=limited_fluxes(pred,next_bounds)
                corrected=pred-h/dx*(pred_faces[1:]-pred_faces[:-1]);corrected[:,1]-=h*friction_k*pred[:,1]/pred[:,0]
                nex=.5*(cells+corrected)
            vol=vol+0.5*h*(rhs+rhs1);cells=nex
            assert np.isfinite(cells).all() and np.isfinite(vol).all() and np.all(cells[:,0] > 0) and np.all(vol > 0)
            limit=min(first_limit,stage_limit(pred,next_bounds))
            margin=max(margin,h/limit);t+=h
        return cells,vol,t,root_max,margin

    old_cells=np.asarray(v['initial_cells'],dtype=float);old_vol=np.asarray(d['initial_compartment_volumes_m3'],dtype=float)
    replay_cells=old_cells.copy();replay_vol=old_vol.copy();t=0.;results=[]
    for row in rows:
        dt=row['dt_s']; rep=row['accepted_network_advance']; durations=rep['accepted_step_durations_seconds']
        assert durations is not None and len(durations)==rep['steps'] and len(durations)>0
        assert abs(sum(durations)-dt)<2e-15 and all(0<h<=min(max_step,circuit_step)*(1+1e-12) for h in durations)
        start=np.asarray(row['source_start_m3_s']); end=np.asarray(row['source_end_m3_s'])
        target_cells=np.asarray(row['vessel_cells']);target_vol=np.asarray(row['compartment_volumes_m3'])
        local_c,local_v,endtime,root_res,cfl_ratio=advance(old_cells.copy(),old_vol.copy(),t,dt,start,end,durations)
        replay_cells,replay_vol,_,global_root,_=advance(replay_cells,replay_vol,t,dt,start,end,durations)
        assert abs(endtime-row['time_s'])<2e-13 and cfl_ratio<=1+1e-12
        local=local_c-target_cells;global_error=replay_cells-target_cells
        results.append({'time_s':row['time_s'],'local_area_error_m2':float(np.max(np.abs(local[:,0]))),
          'local_flow_error_m3_s':float(np.max(np.abs(local[:,1]))),'local_volume_error_m3':float(np.max(np.abs(local_v-target_vol))),
          'global_area_error_m2':float(np.max(np.abs(global_error[:,0]))),'global_flow_error_m3_s':float(np.max(np.abs(global_error[:,1]))),
          'global_volume_error_m3':float(np.max(np.abs(replay_vol-target_vol))),'reference_boundary_residual_pa':max(root_res,global_root),
          'predictor_cfl_ratio':cfl_ratio,'substeps':len(durations)})
        old_cells=target_cells;old_vol=target_vol;t=row['time_s']
    maxima={key:max(r[key] for r in results) for key in results[0] if key not in ('time_s','substeps')}
    # Bounds are fixture-specific comparison tolerances, not physical accuracy claims.
    assert maxima['local_area_error_m2'] < 5e-15 and maxima['local_flow_error_m3_s'] < 5e-16
    assert maxima['local_volume_error_m3'] < 2e-18 and maxima['global_volume_error_m3'] < 2e-18
    assert maxima['global_area_error_m2'] < 5e-15 and maxima['global_flow_error_m3_s'] < 5e-16
    assert maxima['reference_boundary_residual_pa'] < 3e-12
    report={'trace_sha256':hashlib.sha256(raw).hexdigest(),'accepted_steps':len(rows),'total_substeps':sum(r['substeps'] for r in results),
       'spatial_scheme':scheme,'reference_boundary_method':'bisection to floating-point bracket, independent of the solver Newton stopping rule',
       'solver_boundary_tolerance_pa':v['root_pressure_tolerance_pa'],'maxima':maxima,'states':results,
       'scope':'Independent arithmetic replay of the fixture discrete vessel scheme and coupled Heun update using recorded substep durations and sources. Not an independent continuum solver, physical-unit verification, anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print('independent 0D/1D discrete replay passed')


if __name__ == '__main__':main()
