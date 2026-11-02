#!/usr/bin/env python3
"""Assemble a local Linux research preview; native 3D remains an external dependency."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import tarfile

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    with path.open('x') as stream:
        stream.write(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n')


def copy(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, target)
    target.chmod(0o644)


def rust_notices(output, source):
    tree = subprocess.check_output(
        ['cargo', 'tree', '-p', 'hemo-sim', '-p', 'hemo-viewer', '-p', 'hemo-api', '--locked',
         '--offline', '--edges', 'normal', '--prefix', 'none'], cwd=source, text=True)
    used = set()
    for line in tree.splitlines():
        match = re.match(r'(\S+) v(\S+)', line)
        if match:
            used.add(match.groups())
    metadata = json.loads(subprocess.check_output(
        ['cargo', 'metadata', '--locked', '--offline', '--format-version', '1'], cwd=source))
    inventory = []
    for package in metadata['packages']:
        if (package['name'], package['version']) not in used or package['source'] is None:
            continue
        source = Path(package['manifest_path']).parent
        name = package['name'] + '-' + package['version']
        destination = output / 'NOTICES/rust' / name
        notices = [p for p in source.iterdir() if p.is_file() and
                   any(word in p.name.upper() for word in
                       ['LICENSE', 'LICENCE', 'COPYING', 'COPYRIGHT', 'NOTICE'])]
        for path in [source / 'Cargo.toml', *notices]:
            copy(path, destination / path.name)
        for filename in ['README.md', '.cargo_vcs_info.json']:
            path = source / filename
            if path.is_file():
                copy(path, destination / filename)
        if not notices and (source / 'lib.rs').is_file():
            # Preserve embedded copyright/public-domain notices for the old
            # encoding table crates, whose archives omit a separate text.
            text = (source / 'lib.rs').read_text()
            header = []
            for line in text.splitlines():
                if not line.strip() or line.startswith('//'):
                    header.append(line)
                else:
                    break
            (destination / 'SOURCE-NOTICE.txt').write_text('\n'.join(header) + '\n')
        inventory.append({'package': name, 'license_expression': package.get('license'),
                          'repository': package.get('repository'),
                          'cargo_manifest_sha256': sha(source / 'Cargo.toml'),
                          'separate_notice_files': [p.name for p in notices],
                          'separate_notice_text_missing_from_crate': not bool(notices)})
    write_json(output / 'NOTICES/rust-dependencies.json', inventory)
    return inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native-dir', type=Path, required=True,
                        help='trusted directory with the recorded 0D/1D binaries and libsvzero_interface.so')
    parser.add_argument('--source-base-commit', required=True)
    parser.add_argument('--source-root', type=Path, default=ROOT, help='runtime source snapshot; packaging scripts/docs remain those beside this builder')
    parser.add_argument('--source-verification', type=Path, help='optional independently checked source-file/Git-tree receipt to retain')
    parser.add_argument('--target-dir', type=Path, help='optional shared Cargo target directory')
    parser.add_argument('--output', type=Path, required=True, help='new package directory; sibling .tar.gz also created')
    args = parser.parse_args()
    source_root = args.source_root.resolve(strict=True)
    target_dir = (args.target_dir or source_root / 'target').resolve()
    build_environment = dict(os.environ, CARGO_TARGET_DIR=str(target_dir))
    source_record = None
    if args.source_verification:
        source_record = json.loads(args.source_verification.read_bytes())
        if source_record['commit'] != args.source_base_commit:
            parser.error('source verification commit differs from supplied source base')
        for file in source_record['files']:
            relative = Path(file['path'])
            if relative.is_absolute() or '..' in relative.parts or sha(source_root / relative) != file['sha256']:
                parser.error('source snapshot differs from verification receipt')
    if platform.system() != 'Linux' or platform.machine() != 'x86_64':
        parser.error('this build profile requires Linux x86-64')
    if not re.fullmatch('[0-9a-f]{40}', args.source_base_commit):
        parser.error('source base must be a full commit identity')
    output = args.output.absolute()
    archive = Path(str(output) + '.tar.gz')
    if output.exists() or archive.exists():
        parser.error('package and archive destinations must both be new')
    if shutil.disk_usage(output.parent).free < 200_000_000:
        parser.error('at least 200 MB free space required')
    native = args.native_dir.resolve(strict=True)
    evidence = json.loads((ROOT / 'docs/evidence/circulation-workbench.json').read_bytes())
    for name, key in [('svzerodsolver', 'solver_0d_sha256'), ('OneDSolver', 'solver_1d_sha256')]:
        if sha(native / name) != evidence[key]:
            parser.error('native binary differs from the observed workbench profile: ' + name)
    os.umask(0o077)
    output.mkdir(mode=0o700)
    with (output / 'rust-build.log').open('x') as log:
        subprocess.run(['cargo', 'build', '--release', '-p', 'hemo-sim', '-p', 'hemo-viewer', '-p', 'hemo-api',
                        '--locked', '--offline'], cwd=source_root, stdout=log, env=build_environment,
                       stderr=subprocess.STDOUT, timeout=600, check=True)
    for name in ['hemo-sim', 'hemo-viewer', 'hemo-api']:
        copy(target_dir / 'release' / name, output / 'bin' / name)
        (output / 'bin' / name).chmod(0o755)
    for name in ['svzerodsolver', 'OneDSolver', 'libsvzero_interface.so']:
        copy(native / name, output / 'bin' / name)
        (output / 'bin' / name).chmod(0o755)
    copy(ROOT / 'scripts/preview-launcher.sh', output / 'heart')
    (output / 'heart').chmod(0o755)
    copy(ROOT / 'LICENSE', output / 'LICENSE')
    copy(source_root / 'Cargo.lock', output / 'build-inputs/Cargo.lock')
    if source_record is not None:
        copy(args.source_verification, output / 'build-inputs/application-source.json')
    for name in ['circulation-workbench.md', 'dicom-viewer.md', 'active-lv-benchmark.md',
                 'svmultiphysics-source-build.md', 'gpu-execution.md', 'linux-preview.md',
                 'api.md', 'workbench.md', 'exam-api.md', 'exam-anatomy-api.md', 'exam-solid-api.md',
                 'dicom-cine.md', 'label-interface-pressure.md', 'anatomy-solid.md', 'native-solid.md',
                 'sunnybrook-human-anatomy.md', 'exam-to-simulation-api.md', 'anatomy-meshing.md', 'exam-meshing-api.md',
                 'exam-reconstruction-api.md', 'automatic-ct-simulation-api.md',
                 'native-passive-solid.md', 'native-transient-solid.md',
                 'native-active-solid.md', 'native-active-cycle.md', 'openapi.json']:
        copy(ROOT / 'docs' / name, output / 'docs' / name)
    for name in ['exam-reconstruction-api.json', 'exam-mr-reconstruction-api.json',
                 'exam-whole-mr-reconstruction-api.json', 'image-grid-anatomy-meshing.json',
                 'automatic-ct-native-api.json', 'native-passive-solid-balance-protocol.json',
                 'native-passive-analytical-acceptance.json', 'native-passive-ct-api.json']:
        copy(ROOT / 'docs/evidence' / name, output / 'docs/evidence' / name)
    for path in sorted((ROOT / 'docs/evidence').glob('native-*.json')):
        if path.name.startswith(('native-transient-', 'native-active-')):
            copy(path, output / 'docs/evidence' / path.name)
    worker_files = {}
    for profile in ['totalsegmentator', 'nnunet_acdc', 'linflonet']:
        for path in sorted((source_root / 'integrations' / profile).iterdir()):
            if path.is_file() and path.suffix in ('.py', '.txt', '.json', '.md'):
                relative = path.relative_to(source_root)
                copy(path, output / relative)
                worker_files[str(relative)] = sha(output / relative)
    for name in ['ct-myocardium-unit-load-setup.json', 'ct-myocardium-passive-setup.json',
                 'ct-myocardium-transient-setup.json', 'ct-myocardium-active-ramp-setup.json',
                 'mr-myocardium-active-cycle-setup.json', 'mr-myocardium-active-cycle-setup.sha256']:
        copy(source_root / 'examples/native-solid' / name, output / 'examples/native-solid' / name)
    passive_audits = {}
    for name in ['audit_native_passive_solid.py', 'run_native_passive_acceptance.py',
                 'test_native_passive_solid_audit.py', 'audit_native_solid_patch.py',
                 'audit_label_interface_case.py', 'vtk_inline_reference.py',
                 'vtk_stream_reference.py', 'verify_upstream_build_source.py']:
        copy(source_root / 'scripts' / name, output / 'scripts' / name)
        passive_audits[name] = sha(output / 'scripts' / name)
    motion_audits = {}
    for name in ['audit_native_transient_solid.py', 'audit_native_transient_balance.py',
                 'native_active_fiber_reference.py', 'audit_native_cycle_nonlinear.py',
                 'run_native_transient_acceptance.py', 'test_native_transient_solid.py',
                 'run_native_active_acceptance.py', 'run_native_active_cycle_acceptance.py']:
        copy(source_root / 'scripts' / name, output / 'scripts' / name)
        motion_audits[name] = sha(output / 'scripts' / name)
    source = source_root / 'examples/svmultiphysics-active-lv'
    shutil.copytree(source, output / 'examples/svmultiphysics-active-lv')
    for name in ['svZeroDSolver-BSD-3-Clause.txt', 'LICENSE-svOneDSolver.txt',
                 'Eigen-MPL-2.0.txt', 'nlohmann-json-MIT.txt']:
        copy(native / 'licenses' / name, output / 'NOTICES' / name)
    dependencies = rust_notices(output, source_root)
    readme = (ROOT / 'docs/linux-preview.md').read_text()
    (output / 'README.txt').write_text(readme)
    binaries = {name: sha(output / 'bin' / name) for name in
                ['hemo-sim', 'hemo-viewer', 'hemo-api', 'svzerodsolver', 'OneDSolver', 'libsvzero_interface.so']}
    record = {'schema': 'heart-local-linux-preview-v2', 'status': 'assembled_unverified',
              'application_source_base_commit_asserted': args.source_base_commit,
              'builder_sha256': sha(Path(__file__)), 'launcher_sha256': sha(output / 'heart'),
              'cargo_lock_sha256': sha(source_root / 'Cargo.lock'), 'binaries_sha256': binaries,
              'source_verification_sha256': sha(args.source_verification) if source_record is not None else None,
              'source_files_verified_in_receipt': len(source_record['files']) if source_record is not None else 0,
              'source_files_rechecked_after_build': source_record is not None,
              'optional_reconstruction_adapters_sha256': worker_files,
              'optional_passive_auditors_sha256': passive_audits,
              'optional_transient_active_auditors_sha256': motion_audits,
              'motion_runtime_scope': 'Explicit passive inertia, ramped or periodic prescribed fiber stress, caller fibers and operator anatomy budgets; Rust plus separately installed svMultiPhysics. Independent transient/active development checks require NumPy; nonlinear cycle references additionally require SciPy.',
              'passive_runtime_scope': 'Explicit neo-Hookean/ST91 and follower pressure in Rust plus separately installed svMultiPhysics; packaged independent development checks require NumPy.',
              'reconstruction_runtime_scope': 'Adapters/configuration examples only; install Python environments, vendor packages and pinned weights separately.',
              'host': {'system': platform.system(), 'machine': platform.machine(),
                       'libc': platform.libc_ver()},
              'rustc': subprocess.check_output(['rustc', '--version'], text=True).strip(),
              'native_sources': {key: evidence[key] for key in ['solver_0d_source', 'solver_1d_source']},
              'notice_inventory_packages': len(dependencies),
              'dependencies_without_separate_notice_text_in_crate':
                  [d['package'] for d in dependencies if d['separate_notice_text_missing_from_crate']],
              'limits': ['Local research candidate; no public release or complete redistribution audit.',
                         'Source-base identity is asserted; package hashes do not authenticate the build source.',
                         'System C/C++ libraries and prlimit remain external dependencies.',
                         'Native 3D binary/runtime are not included; their dependency terms require separate review.',
                         'No GPU execution, patient or medical acceptance.']}
    if source_record is not None:
        for file in source_record['files']:
            if sha(source_root / file['path']) != file['sha256']:
                raise ValueError('source snapshot changed during build')
    write_json(output / 'release-manifest.json', record)
    files = sorted(p for p in output.rglob('*') if p.is_file())
    (output / 'SHA256SUMS').write_text(''.join(sha(p) + '  ' + str(p.relative_to(output)) + '\n' for p in files))
    with tarfile.open(archive, 'w:gz') as stream:
        def normalize(info):
            info.uid = info.gid = 0
            info.uname = info.gname = ''
            info.mtime = 0
            return info
        stream.add(output, arcname=output.name, filter=normalize)
    print(json.dumps({'package': str(output), 'archive': str(archive),
                      'archive_bytes': archive.stat().st_size, 'archive_sha256': sha(archive),
                      'status': 'assembled_unverified'}))


if __name__ == '__main__':
    main()
