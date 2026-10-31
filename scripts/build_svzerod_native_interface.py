#!/usr/bin/env python3
"""Build the pinned upstream native 0D interface using supplied dependencies."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile

ARCHIVE_SHA256='0fc612fa7bbf299876dd79fa900490e03ddf40aa973b12d4e5acae88941a5330'
JSON_HEADER_SHA256='665fa14b8af3837966949e8eb0052d583e2ac105d3438baba9951785512cf921'
PREFIX='svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d/'
MODEL='''ActivationFunction SphereMaterial BloodVesselRC Block BloodVessel BloodVesselCRL
BloodVesselJunction ChamberSphere ChamberElastanceInductor ChamberElastanceInductorExponential
ClosedLoopCoronaryBC ClosedLoopCoronaryLeftBC ClosedLoopCoronaryRightBC ClosedLoopHeartPulmonary
ClosedLoopRCRBC DOFHandler FlowReferenceBC Junction Model Node OpenLoopCoronaryBC
OpenLoopCoronaryVarResBC Parameter PressureReferenceBC ResistanceBC ResistiveJunction
ValveTanh WindkesselBC LinearElastanceChamber PiecewiseValve'''.split()
FILES=(['src/algebra/'+x+'.cpp' for x in ('Integrator','SparseSystem','State')]+
       ['src/model/'+x+'.cpp' for x in MODEL]+
       ['src/solve/'+x+'.cpp' for x in ('csv_writer','SimulationParameters','Solver')]+
       ['src/interface/interface.cpp'])


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def source_manifest(archive,source):
    if digest(archive)!=ARCHIVE_SHA256:raise ValueError('upstream archive hash mismatch')
    expected={}
    with tarfile.open(archive,'r:gz') as f:
        for member in f.getmembers():
            if member.isfile() and member.name.startswith(PREFIX+'src/') and member.name.endswith(('.h','.hpp','.cpp')):
                relative=member.name[len(PREFIX):]
                data=f.extractfile(member).read()
                expected[relative]=hashlib.sha256(data).hexdigest()
    actual={p.relative_to(source).as_posix():digest(p) for p in (source/'src').rglob('*')
            if p.is_file() and p.suffix in ('.h','.hpp','.cpp')}
    if not expected or actual!=expected or not set(FILES).issubset(expected):
        raise ValueError('source tree differs from archive')
    return expected


def dependency_manifest(eigen):
    macros=(eigen/'Eigen/src/Core/util/Macros.h').read_text()
    for line in ('#define EIGEN_WORLD_VERSION 3','#define EIGEN_MAJOR_VERSION 4','#define EIGEN_MINOR_VERSION 0'):
        if line not in macros:raise ValueError('expected Eigen 3.4.0')
    paths=sorted(p for p in eigen.rglob('*') if p.is_file())
    if not paths or any(p.is_symlink() for p in paths):raise ValueError('invalid Eigen tree')
    return {p.relative_to(eigen).as_posix():digest(p) for p in paths}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path);p.add_argument('source',type=Path);p.add_argument('eigen',type=Path)
    p.add_argument('json_include',type=Path);p.add_argument('new_output_directory',type=Path)
    args=p.parse_args();source=args.source.resolve();eigen=args.eigen.resolve();inc=args.json_include.resolve()
    sources=source_manifest(args.archive,source);dependencies=dependency_manifest(eigen)
    if digest(inc/'nlohmann/json.hpp')!=JSON_HEADER_SHA256:raise ValueError('nlohmann JSON header hash mismatch')
    out=args.new_output_directory.resolve();out.mkdir();project=out/'project';project.mkdir()
    quoted=lambda value:json.dumps(str(value))
    cmake='cmake_minimum_required(VERSION 3.18)\nproject(heart_svzero_interface LANGUAGES CXX)\nset(CMAKE_CXX_STANDARD 17)\nset(CMAKE_POSITION_INDEPENDENT_CODE ON)\n'
    cmake+='add_library(svzero_interface SHARED\n'+''.join('  '+quoted(source/f)+'\n' for f in FILES)+')\n'
    includes=[source/'src/algebra',source/'src/model',source/'src/solve',source/'src/interface',eigen,inc]
    cmake+='target_include_directories(svzero_interface PRIVATE\n'+''.join('  '+quoted(x)+'\n' for x in includes)+')\n'
    (project/'CMakeLists.txt').write_text(cmake)
    result={'schema':'heart-svzerod-native-interface-build-v1','status':'failed',
            'scope':'upstream C++ interface build; not coupled Heart or clinical validation',
            'archive_sha256':ARCHIVE_SHA256,'json_header_sha256':JSON_HEADER_SHA256,
            'source_sha256':sources,'eigen_file_sha256':dependencies,'eigen_version':'3.4.0',
            'builder_sha256':digest(Path(__file__)),'cmake_project_sha256':digest(project/'CMakeLists.txt')}
    try:
        with (out/'build.log').open('w') as log:
            subprocess.run(['cmake','-S',str(project),'-B',str(out/'build'),'-DCMAKE_BUILD_TYPE=Release'],
                           stdout=log,stderr=subprocess.STDOUT,check=True,timeout=180)
            subprocess.run(['cmake','--build',str(out/'build'),'--parallel','2'],
                           stdout=log,stderr=subprocess.STDOUT,check=True,timeout=900)
        library=out/'build/libsvzero_interface.so'
        result['library_sha256']=digest(library);result['status']='passed'
    except (OSError,subprocess.CalledProcessError,subprocess.TimeoutExpired) as exc:
        result['error']=str(exc)
    result['build_log_sha256']=digest(out/'build.log') if (out/'build.log').exists() else None
    with (out/'build.json').open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'status':result['status'],'library_sha256':result.get('library_sha256')}))
    if result['status']!='passed':raise SystemExit('interface build failed; inspect build.log')


if __name__=='__main__':main()
