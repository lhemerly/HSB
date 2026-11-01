#!/usr/bin/env python3
"""Clean diagnostic-only svMultiPhysics derivative; pristine builds stay separate."""
import argparse
import copy
import difflib
import hashlib
import json
import os
from pathlib import Path

from build_svmultiphysics_pinned import ROOT,SVMP_MANIFEST,checkpoint,execute,sha
from svmp_force_diagnostics import instrument
from verify_upstream_build_source import verify


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pristine_source',type=Path);p.add_argument('pristine_build_record',type=Path)
    p.add_argument('new_output',type=Path);p.add_argument('--jobs',type=int,default=3)
    a=p.parse_args();assert 1<=a.jobs<=8
    pristine=verify(SVMP_MANIFEST,a.pristine_source)
    parent=json.loads(a.pristine_build_record.read_bytes());assert parent['status']=='completed' and parent['source']==pristine==parent['source_after_build']
    mpi=Path(parent['mpi_prefix_asserted']);vtk=Path(parent['vtk_prefix_asserted'])
    os.umask(0o077);out=a.new_output.resolve();out.mkdir()
    verify(SVMP_MANIFEST,a.pristine_source,out/'source')
    changes=instrument(out/'source')
    patch=''.join(''.join(difflib.unified_diff(old.splitlines(True),new.splitlines(True),fromfile='pristine/'+name,tofile='diagnostic/'+name)) for name,(old,new) in changes.items())
    (out/'observations-only.patch').write_text(patch)
    manifest=copy.deepcopy(json.loads(SVMP_MANIFEST.read_bytes()))
    manifest.update(repository='Heart local diagnostic derivative of SimVascular/svMultiPhysics',revision='heart-force-diagnostics-v1',
        base_revision=pristine['revision'],base_manifest_sha256=sha(SVMP_MANIFEST),diagnostic_patch_sha256=sha(out/'observations-only.patch'))
    for item in manifest['files']:
        if item['path'] in changes:
            raw=(out/'source'/item['path']).read_bytes();item.update(size=len(raw),git_blob_sha1=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest())
    profile=out/'diagnostic-source-manifest.json';profile.write_text(json.dumps(manifest,sort_keys=True,separators=(',',':'))+'\n')
    verified=verify(profile,out/'source')
    record={'schema':'heart-svmp-force-diagnostic-build-v1','status':'preparing','scope':'observation-only local derivative; not a pristine or production solver build',
        'base_source':pristine,'base_build_record_sha256':sha(a.pristine_build_record),'diagnostic_source':verified,'diagnostic_patch_sha256':sha(out/'observations-only.patch'),
        'builder_sha256':sha(Path(__file__)),'instrumentation_sha256':sha(ROOT/'scripts/svmp_force_diagnostics.py'),
        'stages':[],'limits':{'parallel_jobs':a.jobs,'wall_seconds_per_stage':900},'activation':'HEART_FORCE_DIAGNOSTICS=1; singleton FSILS GMRES structural solve without coupled Neumann faces only',
        'identity_limits':'source/build hashes bind this local instrumented derivative; no authenticated dependency or physical-accuracy claim'}
    checkpoint(out,record)
    env={'PATH':'/usr/bin:/bin','LC_ALL':'C','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','OPAL_PREFIX':str(mpi),'PMIX_PREFIX':str(mpi),'PRTE_PREFIX':str(mpi),
         'LD_LIBRARY_PATH':str(mpi/'lib')+':'+str(vtk/'lib')}
    if 'HOME' in os.environ:env['HOME']=os.environ['HOME']
    build=out/'build'
    try:
        command=['cmake','-S',out/'source/Code','-B',build,'-G','Unix Makefiles','-DCMAKE_BUILD_TYPE=Release','-DSV_USE_TRILINOS=OFF','-DSV_PETSC_DIR:STRING=',
            '-DENABLE_UNIT_TEST=OFF','-DENABLE_COVERAGE=OFF','-DCMAKE_DISABLE_FIND_PACKAGE_Doxygen=TRUE','-DSV_LOCAL_VTK_PATH:PATH='+str(vtk),'-DMPI_HOME:PATH='+str(mpi),
            '-DMPI_C_COMPILER:FILEPATH='+str(mpi/'bin/mpicc'),'-DMPI_CXX_COMPILER:FILEPATH='+str(mpi/'bin/mpicxx')]
        execute(out,record,'configure',command,env,120)
        execute(out,record,'compile',['cmake','--build',build,'--parallel',str(a.jobs)],env,900)
        record['diagnostic_source_after_build']=verify(profile,out/'source')
        assert record['diagnostic_source_after_build']==verified
        record.update(status='completed',solver_sha256=sha(build/'bin/svmultiphysics'),binary_relative_path='build/bin/svmultiphysics')
    except Exception as exc:
        record.update(status='failed',error=str(exc));checkpoint(out,record);raise
    checkpoint(out,record);print(json.dumps({'status':record['status'],'solver_sha256':record['solver_sha256']}))


if __name__=='__main__':main()
