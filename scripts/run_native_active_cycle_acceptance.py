#!/usr/bin/env python3
"""Prescribed periodic stress versus independent nonlinear dynamics and forces."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
from audit_native_solid_patch import load, sha
from audit_native_transient_balance import audit as balance_audit
from audit_native_cycle_nonlinear import audit as modal_audit

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ['heart','native-config','output']:p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();heart=a.heart.resolve(strict=True);cfg=load(a.native_config)
    os.umask(0o077);a.output.mkdir(mode=0o700);out=a.output.resolve()
    path=ROOT/'docs/evidence/native-active-cycle-protocol-v2.json';protocol=load(path)
    bp=ROOT/'docs/evidence/native-active-balance-protocol.json';balance=load(bp)
    for source in [path,bp]:shutil.copyfile(source,out/source.name)
    records=[];checks={};gates=protocol['gates']
    for n in protocol['meshes_divisions']:
        current=[]
        for dt in protocol['time_steps_s']:
            label=f'n{n}-dt{dt:g}';case_dir=out/(label+'-case');run=out/(label+'-run')
            with (out/(label+'-prepare.log')).open('x') as log:
                subprocess.run([str(heart),'prepare-solid-demo','--divisions',str(n),'--output',str(case_dir)],stdout=log,stderr=subprocess.STDOUT,timeout=30,check=True)
            case=load(case_dir/'case.json');case['schema']='heart-native-active-transient-solid-case-v1'
            case['young_modulus_pa']=protocol['young_modulus_pa'];case['poisson_ratio']=protocol['poisson_ratio']
            case['boundaries']=[b for b in case['boundaries'] if b['type']=='zero_displacement']
            case['dynamics']={'density_kg_m3':protocol['density_kg_m3'],'time_step_seconds':dt,'number_of_steps':round(protocol['duration_s']/dt),'output_interval_steps':protocol['output_interval_steps'],'pressure_ramp_seconds':protocol['cycle_period_seconds']}
            case['dynamics']['nonlinear_relative_tolerance']=protocol['nonlinear_relative_tolerance']
            case['active_fiber_stress']={'peak_second_piola_stress_pa':protocol['peak_second_piola_stress_pa'],'cycle_period_seconds':protocol['cycle_period_seconds'],'fibers':{'type':'uniform_lps','direction':[1,0,0]}}
            (case_dir/'case.json').write_text(json.dumps(case,indent=2)+'\n')
            command=[str(heart),'solid-3d','--case',str(case_dir/'case.json'),'--solver',cfg['solver'],'--build-record',cfg['build_record'],'--runtime-prefix',cfg['runtime_prefix'],'--linear-backend','petsc-gamg','--output',str(run)]
            for lib in cfg['library_directories']:command.extend(['--library-dir',lib])
            with (out/(label+'-native.log')).open('x') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,timeout=180,check=True)
            b=balance_audit(run,balance);report=modal_audit(run,protocol)
            for name,value in [('balance',b),('modal',report)]:
                (out/(label+'-'+name+'.json')).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
            record={'case':label,'mesh_divisions':n,'time_step_seconds':dt,'errors':report['errors'],'linear_limit_errors':report['linear_limit_errors'],'nonlinear_reference':report['nonlinear_reference'],'saved_frames':report['saved_frames'],'comparison_samples':report['comparison_samples'],'active_fiber_binding_verified':b['active_fiber_binding_verified'],'all_step_balance_passed':b['passed'],'execution_sha256':b['execution_sha256']}
            records.append(record);current.append(record);print(json.dumps(record),flush=True)
        for field in ['displacement','velocity','acceleration']:
            key=field+'_relative_l2';checks[f'n{n}_finest_{field}']=current[-1]['errors'][key]<=gates['finest_'+key]
            if field!='acceleration':
                for i in range(1,len(current)):checks[f'n{n}_{field}_refinement_{i}']=current[i]['errors'][key]<=gates['displacement_velocity_refinement_factor']*current[i-1]['errors'][key]+gates['refinement_relative_floor']
    result={'schema':'heart-native-active-cycle-acceptance-v1','scope':protocol['scope'],'passed':all(checks.values()) and all(r['all_step_balance_passed'] for r in records),'cases':records,'checks':checks,'protocol_sha256':sha(path.read_bytes()),'balance_protocol_sha256':sha(bp.read_bytes()),'runner_sha256':sha(heart.read_bytes())}
    (out/'acceptance.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'cases':len(records)}));raise SystemExit(0 if result['passed'] else 1)


if __name__=='__main__':main()
