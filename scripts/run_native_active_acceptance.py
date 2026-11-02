#!/usr/bin/env python3
"""Native prescribed-fiber contraction, spatial-field and temporal controls."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import xml.etree.ElementTree as ET
import numpy as np
from audit_native_solid_patch import load, sha, source_mesh
from audit_native_transient_balance import audit as balance_audit
from audit_native_transient_solid import audit as modal_audit
from native_active_fiber_reference import held_stretches
from vtk_inline_reference import InlineVtk

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['heart','native-config','output']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();heart=a.heart.resolve(strict=True);cfg=load(a.native_config)
    os.umask(0o077);a.output.mkdir(mode=0o700);out=a.output.resolve()
    held_path=ROOT/'docs/evidence/native-active-fiber-protocol-v2.json';held=load(held_path)
    temporal_path=ROOT/'docs/evidence/native-active-temporal-protocol.json';temporal=load(temporal_path)
    balance_path=ROOT/'docs/evidence/native-active-balance-protocol.json';balance=load(balance_path)
    for path in [held_path,temporal_path,balance_path]:shutil.copyfile(path,out/path.name)
    records=[];uniform_n4=None

    def run(label,n,axis,tension,dt,steps,every,ramp,poisson,spatial=False):
        case_dir=out/(label+'-case');run_dir=out/(label+'-run')
        with (out/(label+'-prepare.log')).open('x') as log:
            subprocess.run([str(heart),'prepare-solid-demo','--divisions',str(n),'--output',str(case_dir)],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=30)
        case=load(case_dir/'case.json');case['schema']='heart-native-active-transient-solid-case-v1';case['poisson_ratio']=poisson
        case['boundaries']=[b for b in case['boundaries'] if b['type']=='zero_displacement']
        case['dynamics']={'density_kg_m3':1000,'time_step_seconds':dt,'number_of_steps':steps,'output_interval_steps':every,'pressure_ramp_seconds':ramp}
        direction=[0.,0.,0.];direction[axis]=1.
        case['active_fiber_stress']={'peak_second_piola_stress_pa':tension,'ramp_seconds':ramp,'fibers':{'type':'uniform_lps','direction':direction}}
        points,cells=source_mesh((case_dir/'mesh.vtu').read_bytes())
        if spatial:
            vectors=np.zeros((len(cells),3));left=points[cells].mean(1)[:,0]<.005;vectors[left,0]=1.;vectors[~left,1]=1.
            xml=ET.fromstring((case_dir/'mesh.vtu').read_bytes());data=xml.find('./UnstructuredGrid/Piece/CellData')
            ET.SubElement(data,'DataArray',type='Float64',Name='TEST_CELL_FIBERS',NumberOfComponents='3',format='ascii').text=' '.join(str(float(v)) for v in vectors.ravel())
            ET.ElementTree(xml).write(case_dir/'mesh.vtu',encoding='utf-8',xml_declaration=True)
            case['active_fiber_stress']['fibers']={'type':'mesh_cell_data_lps','array':'TEST_CELL_FIBERS'}
        (case_dir/'case.json').write_text(json.dumps(case,indent=2)+'\n')
        command=[str(heart),'solid-3d','--case',str(case_dir/'case.json'),'--solver',cfg['solver'],'--build-record',cfg['build_record'],'--runtime-prefix',cfg['runtime_prefix'],'--linear-backend','petsc-gamg','--output',str(run_dir)]
        for lib in cfg['library_directories']:command.extend(['--library-dir',lib])
        with (out/(label+'-native.log')).open('x') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,timeout=180,check=True)
        return case,points,cells,run_dir

    tests=[(n,axis,held['peak_second_piola_stress_pa']) for n in held['meshes_divisions'] for axis in held['fiber_axes']]
    tests += [(held['additional_large_stress_divisions'],axis,held['additional_large_stress_pa']) for axis in held['fiber_axes']]
    for n,axis,tension in tests:
        label=f'held-n{n}-axis{axis}-T{tension:g}'
        case,points,cells,run_dir=run(label,n,axis,tension,held['time_step_seconds'],held['number_of_steps'],held['output_interval_steps'],held['active_ramp_seconds'],held['poisson_ratio'])
        b=balance_audit(run_dir,balance);(out/(label+'-balance.json')).write_text(json.dumps(b,indent=2)+'\n')
        stretches=held_stretches(tension,held['young_modulus_pa'],held['poisson_ratio'],axis);target=points*(stretches-1)
        rd=InlineVtk((run_dir/f"native/1-procs/result_{held['number_of_steps']:03}.vtu").read_bytes());u=rd.array('PointData','Displacement')
        error=float(np.max(np.abs(u-target)));limit=held['gates']['final_analytical_displacement_absolute_m']+held['gates']['final_analytical_displacement_relative']*float(np.max(np.abs(target)))
        record={'case':label,'kind':'held_load','vertices':len(points),'tetrahedra':len(cells),'stretches':stretches.tolist(),'maximum_component_error_m':error,'component_limit_m':limit,'independent_all_step_balance_passed':b['passed'],'fiber_binding_verified':b['active_fiber_binding_verified'],'passed':error<=limit and b['passed'],'execution_sha256':b['execution_sha256']}
        records.append(record);print(json.dumps(record),flush=True)
        if n==4 and axis==0 and tension==held['peak_second_piola_stress_pa']:uniform_n4=(points,cells,u)
    label='spatial-two-zone-n4'
    case,points,cells,run_dir=run(label,4,0,held['peak_second_piola_stress_pa'],held['time_step_seconds'],held['number_of_steps'],1,held['active_ramp_seconds'],held['poisson_ratio'],spatial=True)
    b=balance_audit(run_dir,balance);(out/(label+'-balance.json')).write_text(json.dumps(b,indent=2)+'\n')
    assert uniform_n4 is not None and np.array_equal(points,uniform_n4[0]) and np.array_equal(cells,uniform_n4[1])
    u=InlineVtk((run_dir/f"native/1-procs/result_{held['number_of_steps']:03}.vtu").read_bytes()).array('PointData','Displacement');difference=float(np.linalg.norm(u-uniform_n4[2]))
    records.append({'case':label,'kind':'spatial_cell_field','independent_all_step_balance_passed':b['passed'],'fiber_binding_verified':b['active_fiber_binding_verified'],'uniform_vs_spatial_displacement_difference_l2_m':difference,'passed':b['passed'] and difference>held['gates']['nonuniform_vs_uniform_displacement_difference_l2_min_m'],'execution_sha256':b['execution_sha256']});print(json.dumps(records[-1]),flush=True)
    temporal_records=[]
    for dt in temporal['time_steps_s']:
        label=f'temporal-n2-dt{dt:g}'
        case,points,cells,run_dir=run(label,2,0,temporal['outward_traction_pa'],dt,round(temporal['duration_s']/dt),round(temporal['sample_interval_s']/dt),temporal['pressure_ramp_seconds'],temporal['poisson_ratio'])
        report=modal_audit(run_dir,temporal);(out/(label+'-modal.json')).write_text(json.dumps(report,indent=2)+'\n')
        temporal_records.append({'case':label,'time_step_seconds':dt,'errors':report['errors'],'saved_frames':report['saved_frames'],'execution_sha256':report['execution_sha256']});print(json.dumps(temporal_records[-1]),flush=True)
    gates=temporal['gates'];checks={}
    for field in ['displacement','velocity','acceleration']:
        key=field+'_relative_l2';checks['finest_'+field]=temporal_records[-1]['errors'][key]<=gates['finest_'+key]
        if field in ['displacement','velocity']:
            for i in range(1,len(temporal_records)):checks[field+f'_refinement_{i}']=temporal_records[i]['errors'][key]<=gates['displacement_velocity_refinement_factor']*temporal_records[i-1]['errors'][key]+gates['refinement_relative_floor']
    result={'schema':'heart-native-active-fiber-acceptance-v1','passed':all(r['passed'] for r in records) and all(checks.values()),'scope':held['scope'],'held_and_spatial_cases':records,'temporal_cases':temporal_records,'temporal_checks':checks,'protocol_sha256':{p.name:sha(p.read_bytes()) for p in [held_path,temporal_path,balance_path]},'runner_sha256':sha(heart.read_bytes())}
    (out/'acceptance.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'held_spatial_cases':len(records),'temporal_cases':len(temporal_records)}));raise SystemExit(0 if result['passed'] else 1)


if __name__=='__main__':main()
