#!/usr/bin/env python3
"""Recompute compact 3D/0D/1D case ledgers and fixed reference gates."""
import hashlib
import json
import math
import sys
from pathlib import Path
from audit_sparse_reservoir_reference import interior_mass

CASES=((12,123),(24,492),(24,984),(24,1968))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def main():
    if len(sys.argv)!=3:raise ValueError('usage: audit_sparse_multiscale_reference.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);manifest=json.loads((root/'run.json').read_text());refpath=root/'reference.json';ref=json.loads(refpath.read_text());check=json.loads((root/'reference-check.json').read_text())
    if not ref['passed'] or not check['passed'] or sha(refpath)!=manifest['reference_sha256'] or check['reference_sha256']!=manifest['reference_sha256'] or sha(root/'reference-check.json')!=manifest['reference_check_sha256']:
        raise ValueError('reference identity')
    refs={(r['n'],r['steps']):r for r in ref['cases']};results={};incomplete=[]
    for n,steps in CASES:
        tag=f'n{n}-{steps}';job=manifest['jobs'][tag];case=root/tag
        if job['exit_code']!=0 or job['stop_reason'] is not None:
            incomplete.append({'case':tag,'process':job,'failure_sha256':sha(case/'failure.json') if (case/'failure.json').exists() else None});continue
        report=json.loads((case/'report.json').read_text());records=report['records'];reference=refs[n,steps]
        if report['schema']!='sparse-multiscale-reference-case-v1' or report['clinical_validation'] or report['n']!=n or report['steps']!=steps or len(records)!=steps or not reference['passed']:raise ValueError('case report '+tag)
        h=.0036/n;dt=.12/steps;initial=interior_mass(case/'initial.f32',n,h);final=interior_mass(case/'final.f32',n,h)
        if abs(initial-report['initial_interior_mass_kg'])>1e-12*initial:raise ValueError('initial mass '+tag)
        previous_volumes=report['initial_circuit_volume_m3'];previous_vessel=report['initial_vessel_volume_m3'];previous_circ=sum(previous_volumes)+previous_vessel;previous_mass=initial
        total0=initial+1060.*previous_circ;absolute_source=0.;net_source=0.;peak={'interior_ledger_kg':0.,'global_ledger_kg':0.,'source_residual_m3':0.,'network_ledger_m3':0.,'pressure_pa':0.,'port_resistance_pa':0.,'mach':0.}
        for i,x in enumerate(records):
            if len(x['volume_m3'])!=2 or len(x['pressure_pa'])!=2 or len(x['port_mass_kg'])!=2 or len(x['port_nominal_m3_s'])!=2 or len(x['ports'])!=2:raise ValueError('record port count')
            if any(not math.isfinite(v) or v<=0 for v in x['volume_m3']) or abs(x['time_s']-(i+1)*dt)>1e-13:raise ValueError('record values')
            dm=x['final_interior_mass_kg']-x['initial_interior_mass_kg'];transfer=sum(x['port_mass_kg']);collision=x['collision_mass_change_kg'];absolute_source+=abs(collision);net_source+=collision
            if abs(previous_mass-x['initial_interior_mass_kg'])>1e-12*initial:raise ValueError('interior mass continuity')
            previous_mass=x['final_interior_mass_kg'];new_circ=sum(x['volume_m3'])+x['final_vessel_volume_m3']
            if abs(x['initial_circulation_volume_m3']-previous_circ)>1e-18 or abs(x['final_circulation_volume_m3']-new_circ)>1e-18 or abs(x['final_circuit_volume_m3']-sum(x['volume_m3']))>1e-18:raise ValueError('circulation storage')
            source=new_circ-previous_circ-transfer/1060.;glob=dm+1060.*(new_circ-previous_circ)-collision;interior=dm+transfer-collision
            network=x['final_vessel_volume_m3']-previous_vessel-x['network_external_volume_in_m3']
            peak['interior_ledger_kg']=max(peak['interior_ledger_kg'],abs(interior-x['interior_mass_residual_kg']))
            peak['global_ledger_kg']=max(peak['global_ledger_kg'],abs(glob-x['global_mass_residual_kg']))
            peak['source_residual_m3']=max(peak['source_residual_m3'],abs(source-x['circulation_source_residual_m3']))
            peak['network_ledger_m3']=max(peak['network_ledger_m3'],abs(network-x['network_volume_balance_error_m3']))
            if abs(interior)/x['initial_interior_mass_kg']>1e-8 or abs(glob)/total0>1e-9 or x['pressure_residual_pa']>1e-5 or x['probe_transfer_max_difference_kg']>1e-13 or x['maximum_mach']>.15:raise ValueError('per-step acceptance')
            peak['mach']=max(peak['mach'],x['maximum_mach'])
            for j,c in enumerate((3.5e-7,7.5e-7)):
                pressure=(x['volume_m3'][j]-1e-4)/c;peak['pressure_pa']=max(peak['pressure_pa'],abs(pressure-x['pressure_pa'][j]))
                port=x['ports'][j]
                if port['node']!=j or port['compartment']!=j or port['blocked'] or abs(port['compartment_pressure_pa']-x['pressure_pa'][j])>1e-12:raise ValueError('port identity')
                peak['port_resistance_pa']=max(peak['port_resistance_pa'],abs(port['vessel_pressure_pa']-port['compartment_pressure_pa']-1e6*port['outward_flow_m3_s']))
                if abs(x['port_nominal_m3_s'][j]-x['port_mass_kg'][j]/1060./dt)>1e-20:raise ValueError('nominal transfer')
            if x['network_steps']<=0 or x['network_attempts']<x['network_steps']:raise ValueError('network progress')
            previous_volumes=x['volume_m3'];previous_vessel=x['final_vessel_volume_m3'];previous_circ=new_circ
        if abs(final-previous_mass)>1e-12*initial or absolute_source/initial>1e-8 or abs(absolute_source/initial-report['relative_absolute_collision_source'])>1e-14:raise ValueError('final field/collision')
        global_net=final-initial+1060.*(previous_circ-(sum(report['initial_circuit_volume_m3'])+report['initial_vessel_volume_m3']))-net_source
        cells=report['final_cells'];vessel=sum(c['area_m2'] for c in cells)*.01/16
        if len(cells)!=16 or any(not math.isfinite(c['area_m2']) or c['area_m2']<=0 or not math.isfinite(c['flow_m3_s']) for c in cells) or abs(vessel-previous_vessel)>1e-18:raise ValueError('final vessel')
        if peak['interior_ledger_kg']>1e-15 or peak['global_ledger_kg']>1e-15 or peak['source_residual_m3']>1e-18 or peak['network_ledger_m3']>1e-18 or peak['pressure_pa']>1e-10 or peak['port_resistance_pa']>1e-6 or abs(global_net)/total0>1e-9:raise ValueError('ledger audit')
        ps=reference['pressure_scale_pa'];qs=reference['flow_scale_m3_s'];samples=[]
        for refphase in reference['samples']:
            x=records[refphase['step']-1];left,right=x['pressure_pa'];qin=-x['port_nominal_m3_s'][0];qout=x['port_nominal_m3_s'][1];v=[p['outward_flow_m3_s'] for p in x['ports']]
            samples.append({'pressure_difference_pa':left-right,'channel_outlet_m3_s':qout,
                'pressure_error':max(abs(left-refphase['pressure_pa'][0]),abs(right-refphase['pressure_pa'][1]),abs(left-right-refphase['pressure_difference_pa']))/ps,
                'channel_flow_error':max(abs(qin-refphase['channel_flow_m3_s']),abs(qout-refphase['channel_flow_m3_s']))/qs,
                'vessel_flow_error':max(abs(v[j]-refphase['vessel_outward_flow_m3_s'][j]) for j in (0,1))/qs})
        p=max(x['pressure_error'] for x in samples);q=max(x['channel_flow_error'] for x in samples);v=max(x['vessel_flow_error'] for x in samples)
        results[tag]={'pressure_error':p,'channel_flow_error':q,'vessel_flow_error':v,'per_case_reference_gate':max(p,q,v)<=.05,'relative_absolute_collision_source':absolute_source/initial,'net_global_residual_kg':global_net,'peak':peak,'samples':samples,
                      'report_sha256':sha(case/'report.json'),'initial_sha256':sha(case/'initial.f32'),'final_sha256':sha(case/'final.f32')}
    gates={'complete':not incomplete and len(results)==4};differences={}
    if gates['complete']:
        a=results['n12-123'];b=results['n24-492'];ps=refs[24,492]['pressure_scale_pa'];qs=1e-7
        def final(s):return results[f'n24-{s}']['samples'][-1]
        dp=[abs(final(a)['pressure_difference_pa']-final(b)['pressure_difference_pa'])/ps for a,b in ((492,984),(984,1968))]
        dq=[abs(final(a)['channel_outlet_m3_s']-final(b)['channel_outlet_m3_s'])/qs for a,b in ((492,984),(984,1968))]
        differences={'pressure':dp,'outlet_flow':dq};gates.update({'per_case_accuracy':all(x['per_case_reference_gate'] for x in results.values()),'pressure_refinement':b['pressure_error']<a['pressure_error'],'channel_flow_refinement':b['channel_flow_error']<a['channel_flow_error'],
             'pressure_sensitivity':dp[1]<=.02 and dp[1]<=dp[0],'flow_sensitivity':dq[1]<=.02 and dq[1]<=dq[0]})
    result={'schema':'sparse-multiscale-reference-audit-v1','audit_passed':True,'scientific_passed':all(gates.values()),'gates':gates,'time_differences':differences,'cases':results,'incomplete':incomplete,'reference_sha256':sha(refpath),
            'limitations':'Previously observed aligned synthetic family; linearized mathematical reference, not nonlinear experiment. Per-step channel populations are not independently reconstructed; no GPU, coronary or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'audit_passed':True,'scientific_passed':result['scientific_passed'],'gates':gates},allow_nan=False),flush=True)
if __name__=='__main__':main()
