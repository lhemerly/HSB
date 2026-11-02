#!/usr/bin/env python3
"""Build a pinned PETSc/OpenCL dependency offline; no GPU execution acceptance."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys
import tarfile

from build_svmultiphysics_pinned import checkpoint, execute, sha


SOURCES = {
    'petsc': {
        'sha256': 'a4dc46c1b4403545ac2274741ce10801366c4a9a7b2683b678d18f6663b93496',
        'root': 'petsc-3.26.1',
        'url': 'https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.26.1.tar.gz',
    },
    'viennacl': {
        'sha256': 'e736dd858b91d8edc740d6471e03b06a682f12b3f136fb3ab08d2201518e7f57',
        'root': 'viennacl-dev-dc552a8d4bba2bb028a346dc611deea0c67e3eed',
        'url': 'https://codeload.github.com/viennacl/viennacl-dev/tar.gz/dc552a8d4bba2bb028a346dc611deea0c67e3eed',
    },
    'opencl_headers': {
        'sha256': 'fa754f59be79a59e2870712c21619803259b03008c1d82e5eaaa74a3e36b0b72',
        'root': 'OpenCL-Headers-4ea6df132107e3b4b9407f903204b5522fdffcd6',
        'url': 'https://codeload.github.com/KhronosGroup/OpenCL-Headers/tar.gz/4ea6df132107e3b4b9407f903204b5522fdffcd6',
    },
}


def unpack(archive, destination, descriptor):
    if archive.stat().st_size > 40_000_000 or sha(archive) != descriptor['sha256']:
        raise ValueError('archive does not match pinned identity: ' + str(archive))
    with tarfile.open(archive) as stream:
        members = stream.getmembers()
        if len(members) > 25000 or sum(m.size for m in members) > 300_000_000:
            raise ValueError('source archive exceeds extraction bounds')
        for member in members:
            if not (member.name == descriptor['root'] or
                    member.name.startswith(descriptor['root'] + '/')):
                raise ValueError('unexpected source archive root')
        stream.extractall(destination, filter='data')
    root = destination / descriptor['root']
    identities = {str(p.relative_to(root)): sha(p)
                  for p in root.rglob('*') if p.is_file() and not p.is_symlink()}
    return root, identities


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['petsc', 'viennacl', 'opencl_headers']:
        parser.add_argument('--' + name.replace('_', '-') + '-archive', type=Path, required=True)
    parser.add_argument('--mpi-prefix', type=Path, required=True)
    parser.add_argument('--opencl-library', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True, help='new build directory')
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    if not sys.platform.startswith('linux') or not 1 <= args.jobs <= 8:
        parser.error('Linux and 1-8 parallel jobs required')
    if shutil.disk_usage(args.output.parent).free < 2_000_000_000:
        parser.error('at least 2 GB free space required')
    mpi = args.mpi_prefix.resolve(strict=True)
    for name in ['mpicc', 'mpicxx', 'mpiexec']:
        if not os.access(mpi / 'bin' / name, os.X_OK):
            parser.error('MPI installation missing executable: ' + name)
    opencl = args.opencl_library.resolve(strict=True)
    os.umask(0o077)
    args.output.mkdir(mode=0o700)
    output = args.output.resolve()
    record = {'schema': 'heart-petsc-opencl-build-v1', 'status': 'preparing', 'stages': [],
              'builder_sha256': sha(Path(__file__)),
              'sources': SOURCES, 'mpi_prefix_asserted': str(mpi),
              'opencl_loader': {'path': str(opencl), 'sha256': sha(opencl)},
              'gpu_execution_verified': False,
              'scope': 'Offline dependency build with an OpenCL backend; no GPU enumeration, numerical execution, CPU/GPU parity or performance acceptance.'}
    checkpoint(output, record)
    shutil.copyfile(__file__, output / 'builder.py')
    try:
        source_paths = {}
        source_identities = {}
        for name, descriptor in SOURCES.items():
            path, identities = unpack(getattr(args, name + '_archive'), output, descriptor)
            source_paths[name], source_identities[name] = path, identities
        record['original_source_files'] = source_identities
        checkpoint(output, record)
        install = output / 'install'
        environment = {'PATH': '/usr/bin:/bin', 'LC_ALL': 'C', 'OMP_NUM_THREADS': '1',
                       'OPENBLAS_NUM_THREADS': '1', 'OPAL_PREFIX': str(mpi),
                       'PMIX_PREFIX': str(mpi), 'PRTE_PREFIX': str(mpi),
                       'LD_LIBRARY_PATH': str(mpi / 'lib')}
        if 'HOME' in os.environ:
            environment['HOME'] = os.environ['HOME']
        petsc = source_paths['petsc']
        # Absolute --prefix plus an in-source PETSC_ARCH leaves original files
        # intact. Configure/build tools are development dependencies only.
        configure = [sys.executable, str(petsc / 'configure'),
                     'PETSC_ARCH=arch-heart-opencl', '--prefix=' + str(install),
                     '--with-cc=' + str(mpi / 'bin/mpicc'),
                     '--with-cxx=' + str(mpi / 'bin/mpicxx'), '--with-fc=0',
                     '--with-debugging=0', '--with-shared-libraries=1',
                     '--with-scalar-type=real', '--with-precision=double',
                     '--with-64-bit-indices=0', '--with-x=0',
                     '--with-blaslapack-lib=[/usr/lib/liblapack.so,/usr/lib/libblas.so]',
                     '--with-opencl=1', '--with-opencl-lib=' + str(opencl),
                     '--with-opencl-include=' + str(source_paths['opencl_headers']),
                     '--with-viennacl=1', '--with-viennacl-include=' + str(source_paths['viennacl']),
                     '--with-make-np=' + str(args.jobs), 'COPTFLAGS=-O2', 'CXXOPTFLAGS=-O2']
        # PETSc configure determines its root from cwd, not just argv[0].
        previous = Path.cwd()
        try:
            os.chdir(petsc)
            execute(output, record, 'petsc-configure', configure, environment, 300)
            execute(output, record, 'petsc-build', ['make', 'PETSC_ARCH=arch-heart-opencl',
                    '-j' + str(args.jobs), 'all'], environment, 1800)
            execute(output, record, 'petsc-install', ['make', 'PETSC_ARCH=arch-heart-opencl',
                    'install'], environment, 180)
        finally:
            os.chdir(previous)
        for name, identities in source_identities.items():
            if any(sha(source_paths[name] / p) != identity for p, identity in identities.items()):
                raise RuntimeError('build modified original source: ' + name)
        config = install / 'include/petscconf.h'
        text = config.read_text()
        for flag in ['PETSC_HAVE_OPENCL', 'PETSC_HAVE_VIENNACL']:
            if '#define ' + flag + ' 1' not in text:
                raise RuntimeError('installed configuration missing ' + flag)
        library = (install / 'lib/libpetsc.so').resolve(strict=True)
        record.update(status='completed', original_sources_unchanged=True,
                      install_prefix=str(install), petsc_config_sha256=sha(config),
                      petsc_library={'path': str(library), 'sha256': sha(library)})
    except Exception as error:
        record.update(status='failed', error=str(error))
        checkpoint(output, record)
        raise
    checkpoint(output, record)
    print(json.dumps({k: record[k] for k in ['status', 'install_prefix', 'gpu_execution_verified']}))


if __name__ == '__main__':
    main()
