#!/usr/bin/env python3
"""Run the declared transient modal-reference and time-refinement controls."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
from audit_native_solid_patch import load, sha
from audit_native_transient_solid import audit

ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['heart','native-config','output']:parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--protocol',type=Path,default=ROOT/'docs/evidence/native-transient-solid-protocol-v4.json')
    args=parser.parse_args();heart=args.heart.resolve(strict=True);cfg=load(args.native_config)
    os.umask(0o077);args.output.mkdir(mode=0o700);out=args.output.resolve()
    protocol_path=args.protocol.resolve(strict=True);protocol=load(protocol_path)
    shutil.copyfile(protocol_path,out/'protocol.json');records=[];refinements=[]
    for divisions in protocol['meshes_divisions']:
        group=[]
        for dt in protocol['time_steps_s']:
            label=f'n{divisions}-dt{dt:g}';case_dir=out/(label+'-case');run_dir=out/(label+'-run')
            with (out/(label+'-prepare.log')).open('x') as log:
                subprocess.run([str(heart),'prepare-solid-demo','--divisions',str(divisions),'--young-modulus-pa',str(protocol['young_modulus_pa']),'--traction-pa',str(protocol['outward_traction_pa']),'--output',str(case_dir)],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=30)
            case=load(case_dir/'case.json');case['schema']='heart-native-transient-neo-hookean-solid-case-v1';case['poisson_ratio']=protocol['poisson_ratio']
            case['dynamics']={'density_kg_m3':protocol['density_kg_m3'],'time_step_seconds':dt,'number_of_steps':round(protocol['duration_s']/dt),'output_interval_steps':round(protocol['sample_interval_s']/dt),'pressure_ramp_seconds':protocol['pressure_ramp_seconds']}
            for boundary in case['boundaries']:
                if boundary['type']=='normal_traction':boundary['type']='follower_pressure';boundary['pressure_pa']=-boundary.pop('outward_pa')
            (case_dir/'case.json').write_text(json.dumps(case,indent=2)+'\n')
            command=[str(heart),'solid-3d','--case',str(case_dir/'case.json'),'--solver',cfg['solver'],'--build-record',cfg['build_record'],'--runtime-prefix',cfg['runtime_prefix'],'--linear-backend','petsc-gamg','--output',str(run_dir)]
            for library in cfg['library_directories']:command.extend(['--library-dir',library])
            with (out/(label+'-run.log')).open('x') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180)
            result=audit(run_dir,protocol);(out/(label+'-audit.json')).write_text(json.dumps(result,indent=2)+'\n')
            record={'case':label,'time_step_seconds':dt,'steps':case['dynamics']['number_of_steps'],'errors':result['errors'],'vertices':result['vertices'],'tetrahedra':result['tetrahedra'],'saved_frames':result['saved_frames'],'integrity_geometry_time_fields_and_kinetic_passed':result['geometry_fields_time_report_and_kinetic_checks_passed'],'execution_sha256':result['execution_sha256']}
            records.append(record);group.append(record);print(json.dumps(record),flush=True)
        gates=protocol['gates'];checks={}
        for field in ['displacement','velocity','acceleration']:
            key=field+'_relative_l2';checks['finest_'+field]=group[-1]['errors'][key]<=gates['finest_'+key]
            if field in ['displacement','velocity']:
                for i in range(1,len(group)):checks[field+f'_refinement_{i}']=group[i]['errors'][key]<=gates['displacement_velocity_refinement_factor']*group[i-1]['errors'][key]+gates['refinement_relative_floor']
        refinements.append({'divisions':divisions,'checks':checks,'passed':all(checks.values())})
    result={'schema':'heart-native-transient-solid-acceptance-v1','passed':all(r['passed'] for r in refinements),'scope':protocol['scope'],'cases':records,'time_refinement':refinements,'protocol_sha256':sha(protocol_path.read_bytes()),'runner_sha256':sha(heart.read_bytes()),'auditor_sha256':sha((ROOT/'scripts/audit_native_transient_solid.py').read_bytes())}
    (out/'acceptance.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'cases':len(records)}));raise SystemExit(0 if result['passed'] else 1)


if __name__=='__main__':main()
