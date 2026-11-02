#!/usr/bin/env python3
"""Offline source-pinned svMultiPhysics build; development tool, not a runtime solver."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from verify_upstream_build_source import verify


ROOT = Path(__file__).resolve().parents[1]
SVMP_MANIFEST = ROOT / 'docs/evidence/svmultiphysics-build-source-manifest.json'
VTK_MANIFEST = ROOT / 'docs/evidence/vtk-build-source-manifest.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checkpoint(output, record):
    path = output / 'build.next.json'
    with path.open('x') as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
        stream.write('\n')
    path.replace(output / 'build.json')


def execute(output, record, name, arguments, environment, wall):
    record['status'] = name
    checkpoint(output, record)
    start = time.monotonic()
    log = output / (name + '.log')
    command = ['nice', '-n', '10', 'timeout', '--signal=TERM', '--kill-after=30s',
               str(wall) + 's', *map(str, arguments)]
    with log.open('x') as stream:
        process = subprocess.run(command, env=environment, stdin=subprocess.DEVNULL,
                                 stdout=stream, stderr=subprocess.STDOUT)
    record['stages'].append({'stage': name, 'command': command,
                             'exit_code': process.returncode,
                             'elapsed_seconds': time.monotonic() - start,
                             'log_sha256': sha(log)})
    checkpoint(output, record)
    if process.returncode:
        raise RuntimeError(name + ' failed; inspect ' + str(log))


def vtk_configuration(source, build, install):
    values = {'CMAKE_BUILD_TYPE': 'Release', 'CMAKE_INSTALL_PREFIX': str(install),
              'BUILD_SHARED_LIBS': 'ON', 'VTK_BUILD_TESTING': 'OFF',
              'VTK_BUILD_EXAMPLES': 'OFF', 'VTK_BUILD_DOCUMENTATION': 'OFF',
              'VTK_ENABLE_WRAPPING': 'OFF', 'VTK_WRAP_PYTHON': 'OFF',
              'VTK_WRAP_JAVA': 'OFF', 'VTK_ENABLE_REMOTE_MODULES': 'OFF',
              'VTK_ENABLE_LOGGING': 'OFF', 'VTK_SMP_IMPLEMENTATION_TYPE': 'Sequential',
              'CMAKE_POLICY_VERSION_MINIMUM': '3.5', 'VTK_GIT_DESCRIBE': 'v9.3.1'}
    for group in ['StandAlone', 'Rendering', 'Imaging', 'Views', 'Web']:
        values['VTK_GROUP_ENABLE_' + group] = 'DONT_WANT'
    for module in ['CommonCore', 'CommonDataModel', 'CommonMisc', 'FiltersGeometry', 'IOXML']:
        values['VTK_MODULE_ENABLE_VTK_' + module] = 'YES'
    return ['cmake', '-S', source, '-B', build, '-G', 'Unix Makefiles',
            *['-D' + key + '=' + value for key, value in values.items()]]


def petsc_identity(prefix):
    config = prefix / 'include/petscconf.h'
    text = config.read_text()
    if ('#define PETSC_USE_REAL_DOUBLE 1' not in text or
            '#define PETSC_USE_COMPLEX 1' in text or
            '#define PETSC_USE_64BIT_INDICES 1' in text or
            '#define PETSC_HAVE_MPIUNI 1' in text):
        raise ValueError('svMultiPhysics requires real double PETSc, 32-bit indices and MPI')
    library = (prefix / 'lib/libpetsc.so').resolve(strict=True)
    return {'prefix_asserted': str(prefix), 'config_sha256': sha(config),
            'library_path': str(library), 'library_sha256': sha(library),
            'opencl_compiled': '#define PETSC_HAVE_OPENCL 1' in text,
            'viennacl_compiled': '#define PETSC_HAVE_VIENNACL 1' in text,
            'gpu_execution_verified': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path, help='upstream source at the pinned revision')
    parser.add_argument('mpi_prefix', type=Path, help='trusted OpenMPI installation')
    parser.add_argument('output', type=Path, help='new private build directory')
    vtk = parser.add_mutually_exclusive_group(required=True)
    vtk.add_argument('--vtk-source', type=Path, help='build the pinned VTK 9.3.1 source selection')
    vtk.add_argument('--vtk-prefix', type=Path, help='use a trusted existing VTK development installation')
    parser.add_argument('--petsc-prefix', type=Path, help='optional trusted real-double PETSc installation; records build capability, not GPU execution')
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--wall-seconds', type=int, default=1800, help='limit per build stage')
    args = parser.parse_args()
    if not sys.platform.startswith('linux') or not 1 <= args.jobs <= 8 or not 1 <= args.wall_seconds <= 7200:
        parser.error('Linux, 1-8 jobs and 1-7200 wall seconds per stage required')
    for tool in ['cmake', 'make', 'c++', 'cc', 'nice', 'timeout']:
        if not shutil.which(tool):
            parser.error('required build tool missing: ' + tool)
    mpi = args.mpi_prefix.resolve(strict=True)
    for name in ['mpicc', 'mpicxx']:
        if not os.access(mpi / 'bin' / name, os.X_OK):
            parser.error('MPI wrapper missing: ' + name)
    source_check = verify(SVMP_MANIFEST, args.source)
    petsc_prefix = args.petsc_prefix.resolve(strict=True) if args.petsc_prefix else None
    petsc = petsc_identity(petsc_prefix) if petsc_prefix else None
    vtk_check = verify(VTK_MANIFEST, args.vtk_source) if args.vtk_source else None
    if args.vtk_prefix:
        vtk_prefix = args.vtk_prefix.resolve(strict=True)
        if not list(vtk_prefix.glob('lib*/cmake/vtk-*/vtk-config.cmake')):
            parser.error('VTK installation configuration not found under lib*/cmake/vtk-*')
    os.umask(0o077)
    args.output.mkdir(mode=0o700)
    output = args.output.resolve()
    environment = {'PATH': '/usr/bin:/bin', 'LC_ALL': 'C', 'OMP_NUM_THREADS': '1',
                   'OPENBLAS_NUM_THREADS': '1', 'OPAL_PREFIX': str(mpi),
                   'PMIX_PREFIX': str(mpi), 'PRTE_PREFIX': str(mpi)}
    if 'HOME' in os.environ:
        environment['HOME'] = os.environ['HOME']
    record = {'schema': 'heart-svmultiphysics-source-build-v1', 'status': 'preparing',
              'scope': 'source identity and native build; no simulation or clinical acceptance',
              'source': source_check, 'vtk_source': vtk_check, 'mpi_prefix_asserted': str(mpi),
              'stages': [], 'limits': {'parallel_jobs': args.jobs, 'wall_seconds_per_stage': args.wall_seconds},
              'identity_limits': 'build records and hashes are not authenticated; external library source and actual runtime loading require separate evidence'}
    if petsc is not None:
        record['petsc'] = petsc
    checkpoint(output, record)
    try:
        record['tool_versions'] = {
            tool: subprocess.check_output([tool, '--version'], env=environment,
                                          stderr=subprocess.STDOUT, text=True,
                                          timeout=10).splitlines()[:3]
            for tool in ['cmake', 'cc', 'c++', 'make']
        }
        source = output / 'source'
        verify(SVMP_MANIFEST, args.source, source)
        if args.vtk_source:
            vtk_source, vtk_build, vtk_prefix = [output / name for name in ['vtk-source', 'vtk-build', 'vtk-install']]
            verify(VTK_MANIFEST, args.vtk_source, vtk_source)
            environment['LD_LIBRARY_PATH'] = str(mpi / 'lib')
            execute(output, record, 'vtk-configure', vtk_configuration(vtk_source, vtk_build, vtk_prefix), environment, 120)
            execute(output, record, 'vtk-build', ['cmake', '--build', vtk_build, '--parallel', str(args.jobs)], environment, args.wall_seconds)
            execute(output, record, 'vtk-install', ['cmake', '--install', vtk_build], environment, 120)
            record['vtk_source_after_build'] = verify(VTK_MANIFEST, vtk_source)
        record['vtk_prefix_asserted'] = str(vtk_prefix)
        library_dirs = [p for p in [mpi / 'lib', mpi / 'lib64', vtk_prefix / 'lib', vtk_prefix / 'lib64'] if p.is_dir()]
        if petsc_prefix:
            library_dirs.append(petsc_prefix / 'lib')
        environment['LD_LIBRARY_PATH'] = ':'.join(map(str, library_dirs))
        build = output / 'build'
        command = ['cmake', '-S', source / 'Code', '-B', build, '-G', 'Unix Makefiles',
                   '-DCMAKE_BUILD_TYPE=Release', '-DSV_USE_TRILINOS=OFF',
                   '-DSV_PETSC_DIR:STRING=' + (str(petsc_prefix) if petsc_prefix else ''),
                   '-DENABLE_UNIT_TEST=OFF', '-DENABLE_COVERAGE=OFF',
                   '-DCMAKE_DISABLE_FIND_PACKAGE_Doxygen=TRUE',
                   '-DSV_LOCAL_VTK_PATH:PATH=' + str(vtk_prefix), '-DMPI_HOME:PATH=' + str(mpi),
                   '-DMPI_C_COMPILER:FILEPATH=' + str(mpi / 'bin/mpicc'),
                   '-DMPI_CXX_COMPILER:FILEPATH=' + str(mpi / 'bin/mpicxx')]
        execute(output, record, 'solver-configure', command, environment, 120)
        execute(output, record, 'solver-build', ['cmake', '--build', build, '--parallel', str(args.jobs)], environment, args.wall_seconds)
        record['source_after_build'] = verify(SVMP_MANIFEST, source)
        if petsc_prefix and petsc_identity(petsc_prefix) != petsc:
            raise RuntimeError('PETSc installation identity changed during solver build')
        binary = build / 'bin/svmultiphysics'
        if not os.access(binary, os.X_OK):
            raise RuntimeError('native executable missing after build')
        record.update(status='completed', binary_relative_path=str(binary.relative_to(output)),
                      solver_sha256=sha(binary), cmake_cache_sha256=sha(build / 'CMakeCache.txt'))
    except Exception as error:
        record.update(status='failed', error=str(error))
        checkpoint(output, record)
        raise
    checkpoint(output, record)
    print(json.dumps({'status': record['status'], 'solver': str(binary),
                      'solver_sha256': record['solver_sha256'],
                      'source_revision': record['source']['revision']}))


if __name__ == '__main__':
    main()
