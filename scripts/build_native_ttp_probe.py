#!/usr/bin/env python3
"""Relink a model probe with retained native objects; no production source edits."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import time

from build_svmultiphysics_pinned import ROOT, SVMP_MANIFEST, sha
from verify_upstream_build_source import verify


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('native_build',type=Path);p.add_argument('new_output',type=Path);a=p.parse_args()
    parent=a.native_build.resolve();record=json.loads((parent/'build.json').read_bytes());source=verify(SVMP_MANIFEST,parent/'source')
    assert record['schema']=='heart-svmultiphysics-source-build-v1' and record['status']=='completed'
    assert source==record['source']==record['source_after_build'] and sha(parent/record['binary_relative_path'])==record['solver_sha256']
    linkroot=parent/'build/Source/solver';metadata=linkroot/'CMakeFiles/svmultiphysics.dir'
    flags=dict(line.split(' = ',1) for line in (metadata/'flags.make').read_text().splitlines() if line.startswith('CXX_') and ' = ' in line)
    command=shlex.split((metadata/'link.txt').read_text());assert command[0]=='/usr/bin/c++'
    objects=[x for x in command if x.endswith('.o')];assert len(objects)>50 and objects.count('CMakeFiles/svmultiphysics.dir/main.cpp.o')==1
    identities={name:sha(linkroot/name) for name in objects}
    os.umask(0o077);out=a.new_output.resolve();out.mkdir();shutil.copyfile(ROOT/'scripts/native_ttp_probe.cpp',out/'probe.cpp')
    env={'PATH':'/usr/bin:/bin','LC_ALL':'C','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','LD_LIBRARY_PATH':record['mpi_prefix_asserted']+'/lib:'+record['vtk_prefix_asserted']+'/lib'}
    if 'HOME' in os.environ:env['HOME']=os.environ['HOME']
    compile_command=['/usr/bin/c++',*shlex.split(flags['CXX_DEFINES']),*shlex.split(flags['CXX_INCLUDES']),*shlex.split(flags['CXX_FLAGS']),'-c',str(out/'probe.cpp'),'-o',str(out/'probe.o')]
    command[command.index('CMakeFiles/svmultiphysics.dir/main.cpp.o')]=str(out/'probe.o');command[command.index('-o')+1]=str(out/'ttp-probe')
    result={'schema':'heart-native-ttp-probe-build-v1','status':'building','native_build_record_sha256':sha(parent/'build.json'),'source':source,'native_solver_sha256':record['solver_sha256'],'retained_object_sha256':identities,'probe_source_sha256':sha(out/'probe.cpp'),'builder_sha256':sha(Path(__file__)),'stages':[],
            'scope':'development entrypoint relinked with retained native objects, not a pristine/production solver; source profile and object hashes are local assertions, not authenticated compiler/dependency provenance'}
    try:
        for name,argv in [('compile',compile_command),('link',command)]:
            start=time.monotonic()
            with (out/(name+'.log')).open('x') as f:r=subprocess.run(['timeout','120',*argv],cwd=linkroot,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=130)
            result['stages'].append({'stage':name,'command':argv,'cwd':str(linkroot),'exit_code':r.returncode,'elapsed_s':time.monotonic()-start,'log_sha256':sha(out/(name+'.log'))});assert r.returncode==0
        assert identities=={name:sha(linkroot/name) for name in objects}
        assert source==verify(SVMP_MANIFEST,parent/'source') and sha(parent/record['binary_relative_path'])==record['solver_sha256']
        result.update(status='completed',probe_sha256=sha(out/'ttp-probe'),source_after_build=source)
    except Exception as e:result.update(status='failed',error=str(e));raise
    finally:(out/'build.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'probe_sha256':result['probe_sha256']}))


if __name__=='__main__':main()
