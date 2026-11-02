#!/usr/bin/env python3
"""Run the pinned published active-LV case with an unchanged native solver."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from build_svmultiphysics_pinned import ROOT, SVMP_MANIFEST
from verify_upstream_build_source import verify

MANIFEST=ROOT/'docs/evidence/svmultiphysics-active-lv-reference.json'
MIXED_MANIFEST=ROOT/'docs/evidence/svmultiphysics-active-lv-mixed-reference.json'
LOADING_REFERENCE=ROOT/'docs/evidence/active-lv-loading-reference.json'
PUBLISHED_LOADS=ROOT/'examples/svmultiphysics-active-lv/published-loads'


def petsc_configuration(text, backend):
    """Change only the linear algebra interface; retain tissue/load/tolerance data."""
    old='<Linear_algebra type="fsils" >\n         <Preconditioner> fsils </Preconditioner> \n      </Linear_algebra>'
    assert text.count(old)==1
    new='<Linear_algebra type="petsc" >\n         <Preconditioner> petsc-rcs </Preconditioner>\n         <Assembly> fsils </Assembly>\n      </Linear_algebra>'
    # FSILS Max_iterations counts restart cycles, each with 100 Krylov steps.
    # PETSc counts individual Krylov steps. Preserve the original work ceiling;
    # CPU/wall limits independently bound the experiment. Abort on PETSc errors
    # because this pinned native bridge does not consistently check return codes.
    options='-ksp_view\n-ksp_converged_reason\n-ksp_error_if_not_converged\n-on_error_abort\n-ksp_gmres_restart 100\n-ksp_max_it 100000\n-ksp_rtol 1e-12\n-ksp_atol 1e-12\n-ksp_orthogonalization mgs\n-pc_type jacobi\n'
    if backend=='petsc-opencl':
        options+='-vec_type viennacl\n-mat_type aijviennacl\n-viennacl_backend opencl\n-viennacl_opencl_device_type gpu\n-viennacl_view\n'
    else:
        assert backend=='petsc-cpu'
        options+='-vec_type standard\n-mat_type aij\n'
    return text.replace(old,new),options


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def case_inputs(source,manifest_path=MANIFEST):
    manifest=json.loads(manifest_path.read_bytes());items=[]
    for name,item in manifest['files'].items():
        assert not Path(name).is_absolute() and '..' not in Path(name).parts
        p=source/name;assert p.stat().st_size==item['size'] and sha(p)==item['sha256'];items.append((name,p.read_bytes()))
    assert len(items)==11 and sum(len(b) for _,b in items)<6000000
    return items


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['native_build','runtime_baseline','case_input','new_output']:p.add_argument(name,type=Path)
    p.add_argument('--steps',type=int,choices=[1,200,1000],default=1)
    p.add_argument('--formulation',choices=['displacement','mixed'],default='displacement')
    p.add_argument('--linear-backend',choices=['fsils','petsc-cpu','petsc-opencl'],default='fsils',help='PETSc profiles are development experiments; OpenCL explicitly requires a GPU')
    p.add_argument('--loading-profile',choices=['upstream','published-ode'],default='upstream');a=p.parse_args()
    dt=.005 if a.steps==200 else .001
    manifest_path=MIXED_MANIFEST if a.formulation=='mixed' else MANIFEST
    build=a.native_build.resolve();record=json.loads((build/'build.json').read_bytes());assert record['schema']=='heart-svmultiphysics-source-build-v1' and record['status']=='completed'
    assert verify(SVMP_MANIFEST,build/'source')==record['source']==record['source_after_build']
    solver=build/record['binary_relative_path'];assert sha(solver)==record['solver_sha256']
    if a.linear_backend!='fsils':
        assert a.formulation=='mixed','PETSc development profile currently binds the mixed LV case'
        from build_svmultiphysics_pinned import petsc_identity
        assert petsc_identity(Path(record['petsc']['prefix_asserted']))==record['petsc']
        if a.linear_backend=='petsc-opencl':
            assert record['petsc']['opencl_compiled'] and record['petsc']['viennacl_compiled']
    inputs=case_inputs(a.case_input.resolve(),manifest_path);runtime=json.loads((a.runtime_baseline/'execution.json').read_bytes())
    env={'PATH':'/usr/bin:/bin','LC_ALL':'C','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','OPAL_PREFIX':runtime['runtime_prefix_asserted'],'PMIX_PREFIX':runtime['runtime_prefix_asserted'],'PRTE_PREFIX':runtime['runtime_prefix_asserted'],'LD_LIBRARY_PATH':':'.join(runtime['library_directories_asserted'])}
    libraries=list(runtime['library_directories_asserted'])
    if a.linear_backend!='fsils':
        libraries.append(str(Path(record['petsc']['prefix_asserted'])/'lib'))
        env['LD_LIBRARY_PATH']=':'.join(libraries)
    if 'HOME' in os.environ:env['HOME']=os.environ['HOME']
    if a.steps>1:assert shutil.disk_usage(a.new_output.parent).free>8_000_000_000
    os.umask(0o077);out=a.new_output.resolve();out.mkdir();cwd=out/'case';cwd.mkdir();original=out/'original-case';original.mkdir()
    for name,b in inputs:
        for destination in [cwd,original]:
            q=destination/name;q.parent.mkdir(parents=True,exist_ok=True);q.write_bytes(b)
    expected_inputs=dict(inputs)
    if a.loading_profile=='published-ode':
        reference=json.loads(LOADING_REFERENCE.read_bytes())
        for name in ['LV_stress.dat','pressure.dat']:
            raw=(PUBLISHED_LOADS/name).read_bytes();entry=reference['loads'][name]
            assert len(raw)==entry['size'] and hashlib.sha256(raw).hexdigest()==entry['sha256']
            (cwd/name).write_bytes(raw);expected_inputs[name]=raw
        shutil.copyfile(LOADING_REFERENCE,out/'loading-reference.json')
    cfg=cwd/'solver.xml';text=cfg.read_text();old='<Number_of_time_steps> 1 </Number_of_time_steps>';assert text.count(old)==1
    cfg.write_text(text.replace(old,f'<Number_of_time_steps> {a.steps} </Number_of_time_steps>'))
    if dt!=.001:
        text=cfg.read_text();old='<Time_step_size> 1e-3 </Time_step_size>';assert text.count(old)==1
        cfg.write_text(text.replace(old,'<Time_step_size> 0.005 </Time_step_size>'))
    if a.linear_backend!='fsils':
        text,options=petsc_configuration(cfg.read_text(),a.linear_backend)
        cfg.write_text(text);(cwd/'petsc-options.inp').write_text(options)
        # The pinned XML parser accepts Configuration_file but never copies it
        # into ls.config. PETSc itself supports this controlled options-file
        # environment entry, avoiding a change to the upstream solver source.
        env['PETSC_OPTIONS']='-options_file petsc-options.inp'
    shutil.copyfile(build/'build.json',out/'build-record.json')
    shutil.copyfile(Path(__file__),out/'runner-source.py')
    cpu=(10800 if a.formulation=='mixed' else 5400) if a.steps==1000 else (3600 if a.formulation=='mixed' else 1800) if a.steps>1 else 90
    wall=cpu+300 if a.steps>1 else 120
    receipt={'schema':'heart-native-active-lv-run-v1','status':'running','steps':a.steps,'time_step_s':dt,'duration_s':a.steps*dt,'case_manifest_sha256':sha(MANIFEST),'solver_sha256':sha(solver),'native_build_record_sha256':sha(out/'build-record.json'),'runner_sha256':sha(Path(__file__)),'runtime_prefix_asserted':runtime['runtime_prefix_asserted'],'library_directories_asserted':runtime['library_directories_asserted'],'effective_xml_sha256':sha(cfg),'limits':{'cpu_s':cpu,'wall_s':wall,'address_space_bytes':8589934592,'per_file_bytes':134217728},'scope':'published idealized anisotropic active-tension LV with prescribed nonphysiological pressure and Robin support; no electrical/circuit/patient coupling or medical acceptance'}
    receipt['loading_profile']=a.loading_profile
    receipt['formulation']=a.formulation
    receipt['linear_backend']=a.linear_backend
    receipt['library_directories_asserted']=libraries
    receipt['gpu_execution_verified']=False
    if a.linear_backend!='fsils':
        receipt['petsc_options_sha256']=sha(cwd/'petsc-options.inp')
        receipt['petsc_options_profile']='fsils-restart-cap-v2'
        receipt['petsc_options_delivery']={'PETSC_OPTIONS':'-options_file petsc-options.inp'}
    receipt['case_manifest_sha256']=sha(manifest_path)
    receipt['effective_inputs']=[{'file':name,'sha256':sha(cwd/name)} for name,_ in inputs]
    if a.loading_profile=='published-ode':receipt['loading_reference_sha256']=sha(out/'loading-reference.json')
    (out/'execution.json').write_text(json.dumps(receipt,indent=2)+'\n');start=time.monotonic()
    try:
        if a.linear_backend=='petsc-opencl':
            from check_gpu_runtime import inspect
            gpu=inspect();(out/'gpu-preflight.json').write_text(json.dumps(gpu,indent=2,sort_keys=True)+'\n')
            receipt['gpu_preflight_sha256']=sha(out/'gpu-preflight.json')
            receipt['native_launch_attempted']=False
            if not gpu['opencl_gpus']:
                raise ValueError('No OpenCL GPU is visible; native GPU launch was not attempted. Use a GPU-enabled session.')
            if not all(device['double_fp_config'] for device in gpu['opencl_gpus']):
                raise ValueError('Visible OpenCL GPU list includes a device without double precision; select and verify a suitable device before launch.')
            receipt['native_launch_attempted']=True
        with (out/'solver.log').open('x') as log:r=subprocess.run(['nice','-n','10','prlimit',f'--cpu={cpu}','--as=8589934592','--fsize=134217728','--core=0','--',str(solver),'solver.xml'],cwd=cwd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=wall)
        receipt.update(exit_code=r.returncode,elapsed_s=time.monotonic()-start,solver_log_sha256=sha(out/'solver.log'));assert r.returncode==0
        case_inputs(original,manifest_path)
        for name,b in expected_inputs.items():
            if name!='solver.xml':assert (cwd/name).read_bytes()==b
        assert sha(cfg)==receipt['effective_xml_sha256'] and sha(solver)==record['solver_sha256']
        if a.linear_backend!='fsils':assert sha(cwd/'petsc-options.inp')==receipt['petsc_options_sha256']
        assert verify(SVMP_MANIFEST,build/'source')==record['source']
        artifacts=[]
        for step in range(1,a.steps+1):
            q=cwd/f'1-procs/result_{step:03}.vtu';assert 0<q.stat().st_size<5_000_000
            artifacts.append({'step':step,'file':str(q.relative_to(out)),'bytes':q.stat().st_size,'sha256':sha(q)})
        receipt.update(status='completed_unvalidated',results=artifacts)
    except (AssertionError,OSError,ValueError,subprocess.TimeoutExpired) as e:receipt.update(status='failed',error=str(e),elapsed_s=time.monotonic()-start)
    (out/'execution.json').write_text(json.dumps(receipt,indent=2,sort_keys=True,allow_nan=False)+'\n');print(json.dumps({'status':receipt['status'],'steps':a.steps,'elapsed_s':receipt['elapsed_s']}))
    if receipt['status']=='failed':raise SystemExit(1)


if __name__=='__main__':main()
