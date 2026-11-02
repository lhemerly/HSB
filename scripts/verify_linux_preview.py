#!/usr/bin/env python3
"""Run an extracted local preview and audit its artifacts; no clinical acceptance."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_files(package):
    records = []
    for line in (package / 'SHA256SUMS').read_text().splitlines():
        identity, name = line.split('  ', 1)
        assert re.fullmatch('[0-9a-f]{64}', identity)
        relative = Path(name)
        assert not relative.is_absolute() and '..' not in relative.parts
        assert sha(package / relative) == identity, name
        records.append(name)
    assert len(records) == len(set(records))
    actual = {str(p.relative_to(package)) for p in package.rglob('*') if p.is_file()}
    assert actual == set(records) | {'SHA256SUMS'}
    return len(records)


def plot_audit(suite):
    native = suite / 'bifurcation'
    html = (native / 'plot.html').read_text()
    scripts = re.findall(r'<script[^>]*type="application/json"[^>]*>(.*?)</script>', html, re.S)
    assert len(scripts) == 1
    data = json.loads(scripts[0])
    with (native / 'results.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    lookup = {(r['segment'], int(r['node_index']), int(r['saved_index'])): r for r in rows}
    assert len(lookup) == len(rows)
    checked = 0
    for field in data['fields']:
        match = re.fullmatch(r'(\S+) node (\d+) (pressure|flow|area)', field['name'])
        assert match
        segment, node, name = match.groups()
        assert len(field['values']) == len(data['times']) == 201
        for i, value in enumerate(field['values']):
            assert data['times'][i] == i
            assert value == float(lookup[(segment, int(node), i)][name])
            checked += 1
    assert len(data['fields']) == 18 and checked == 3618
    return checked


def check_3d_arguments(package, output, environment):
    """An argv-capturing stub checks shell quoting only, not 3D execution."""
    stub = output / 'argument check with spaces'
    (stub / 'bin').mkdir(parents=True)
    shutil.copyfile(package / 'heart', stub / 'heart')
    (stub / 'heart').chmod(0o755)
    executable = stub / 'bin/hemo-sim'
    executable.write_text('#!/bin/sh\nprintf \'%s\\0\' "$@"\n')
    executable.chmod(0o755)
    build, mpi, vtk = [str(output / name) for name in ['native build', 'MPI prefix', 'VTK prefix']]
    env = dict(environment, HEART_3D_BUILD=build, HEART_MPI_PREFIX=mpi, HEART_VTK_PREFIX=vtk)
    target = str(output / 'contraction output')
    result = subprocess.run([str(stub / 'heart'), 'contract-lv', target, '--active-scale', '1.25'],
                            env=env, capture_output=True, timeout=10, check=True)
    actual = result.stdout.decode().split('\0')
    assert actual.pop() == ''
    expected = ['contract-lv', '--solver', build + '/build/bin/svmultiphysics',
                '--build-record', build + '/build.json', '--case-dir',
                str(stub / 'examples/svmultiphysics-active-lv/mixed-input'),
                '--runtime-prefix', mpi, '--library-dir', mpi + '/lib',
                '--library-dir', vtk + '/lib', '--formulation', 'mixed',
                '--loading-profile', 'published-ode', '--output', target, '--active-scale', '1.25']
    assert actual == expected
    return {'passed': True, 'scope': 'Argument forwarding and quoting with a stub; no native 3D simulation.'}


def check_workbench_arguments(package, output, environment):
    """Check package relocation and exact host environment without opening a listener."""
    stub = output / 'workbench argument check with spaces'
    (stub / 'bin').mkdir(parents=True)
    shutil.copyfile(package / 'heart', stub / 'heart')
    (stub / 'heart').chmod(0o755)
    executable = stub / 'bin/hemo-api'
    variables = ['HEMO_DATA_DIRECTORY', 'HEMO_OWNER_ID', 'HEMO_BIND_ADDRESS',
                 'HEMO_EXAM_NATIVE_CONFIG', 'HEMO_EXAM_MESH_CONFIG',
                 'HEMO_EXAM_RECONSTRUCTION_CONFIG', 'HEMO_EXAM_MR_RECONSTRUCTION_CONFIG',
                 'HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG']
    executable.write_text('#!/bin/sh\nprintf \'%s\\0\' ' +
                          ' '.join('"$' + name + '"' for name in variables) + ' "$@"\n')
    executable.chmod(0o755)
    values = [str(output / 'private exam storage'), '00000000-0000-4000-8000-000000000001',
              '127.0.0.1:3187', str(output / 'external native config.json'),
              str(output / 'external mesher config.json'), str(output / 'CT model config.json'),
              str(output / 'cine MR model config.json'), str(output / 'whole MR model config.json')]
    env = dict(environment, HEMO_API_TOKEN='test-only-credential-aaaaaaaaaaaaaaaa',
               **dict(zip(variables, values)))
    for command in ['api', 'workbench']:
        result = subprocess.run([str(stub / 'heart'), command], env=env, capture_output=True, timeout=10, check=True)
        actual = result.stdout.decode().split('\0'); assert actual.pop() == ''
        assert actual == values
    return {'passed': True, 'commands': ['api', 'workbench'], 'variables': variables,
            'scope': 'Exact API host environment/argv forwarding through relocated API and legacy launcher aliases; stub only, no listener/browser acceptance.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('new_verification', type=Path, help='new directory retaining extraction and test outputs')
    parser.add_argument('--native-solid-config', type=Path,
                        help='optional trusted external native runtime; run all 12 packaged passive analytical controls')
    parser.add_argument('--native-motion-controls', action='store_true',
                        help='with native-solid-config and NumPy/SciPy, also run packaged passive transient, active ramp and nonlinear cycle studies')
    args = parser.parse_args()
    if args.native_motion_controls and not args.native_solid_config:
        parser.error('native motion controls require native-solid-config')
    if shutil.disk_usage(args.new_verification.parent).free < 250_000_000:
        parser.error('at least 250 MB free space required')
    os.umask(0o077)
    args.new_verification.mkdir(mode=0o700)
    output = args.new_verification.resolve()
    extracted = output / 'relocated package with spaces'
    extracted.mkdir()
    with tarfile.open(args.archive) as stream:
        members = stream.getmembers()
        assert len(members) < 3000 and sum(m.size for m in members) < 150_000_000
        assert all(m.isfile() or m.isdir() for m in members)
        assert all(not Path(m.name).is_absolute() and '..' not in Path(m.name).parts for m in members)
        prefixes = {Path(m.name).parts[0] for m in members}
        assert len(prefixes) == 1
        stream.extractall(extracted, filter='data')
    package = extracted / prefixes.pop()
    file_count = verify_files(package)
    license_path = package / 'LICENSE'
    original_license = license_path.read_bytes()
    try:
        license_path.write_bytes(original_license + b'\nchanged checksum control\n')
        try:
            verify_files(package)
        except AssertionError:
            pass
        else:
            raise AssertionError('modified package was accepted')
    finally:
        license_path.write_bytes(original_license)
    assert verify_files(package) == file_count
    manifest = json.loads((package / 'release-manifest.json').read_bytes())
    for name, identity in manifest['binaries_sha256'].items():
        assert sha(package / 'bin' / name) == identity
    workers = manifest.get('optional_reconstruction_adapters_sha256', {})
    for profile in ['totalsegmentator', 'nnunet_acdc', 'linflonet']:
        assert 'integrations/' + profile + '/predict_heart.py' in workers
        assert 'integrations/' + profile + '/requirements.txt' in workers
    for relative, identity in workers.items():
        assert sha(package / relative) == identity
    assert (package / 'examples/native-solid/ct-myocardium-unit-load-setup.json').is_file()
    environment = {'PATH': '/usr/bin:/bin', 'LC_ALL': 'C', 'PYTHONDONTWRITEBYTECODE': '1',
                   'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'}
    if 'HOME' in os.environ:
        environment['HOME'] = os.environ['HOME']
    arguments = check_3d_arguments(package, output, environment)
    workbench_arguments = check_workbench_arguments(package, output, environment)
    commands = []

    def run(arguments, label, success=True, wall=180):
        result = subprocess.run(list(map(str, arguments)), cwd=output, env=environment,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                timeout=wall, text=True)
        log = output / (label + '.log')
        log.write_text(result.stdout)
        assert (result.returncode == 0) == success, (label, result.returncode, result.stdout[-2000:])
        commands.append({'test': label, 'exit_code': result.returncode, 'log_sha256': sha(log)})

    heart = package / 'heart'
    run([heart, '--help'], 'launcher-help')
    run([heart, 'hemo-sim', 'mesh-anatomy', '--help'], 'meshing-help')
    run([heart, 'workbench', '--help'], 'workbench-help')
    run([heart, 'api', '--help'], 'api-help')
    run([heart, 'hemo-api', '--version'], 'api-version')
    run([heart, 'hemo-api', '--print-openapi'], 'api-openapi')
    contract = json.loads((output / 'api-openapi.log').read_text())
    assert contract == json.loads((package / 'docs/openapi.json').read_text())
    assert '/workbench' in contract['paths'] and '/v1/exams' in contract['paths']
    assert '/v1/exams/{id}/meshes' in contract['paths']
    assert '/v1/exams/{id}/reconstructions' in contract['paths']
    assert contract['components']['schemas']['ExamReconstructionProfile']['enum'] == [
        'ct_whole_heart', 'mr_cine_ventricles', 'mr_3d_whole_heart']
    for variable in ['HEMO_EXAM_MESH_CONFIG', 'HEMO_EXAM_RECONSTRUCTION_CONFIG',
                     'HEMO_EXAM_MR_RECONSTRUCTION_CONFIG', 'HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG']:
        assert variable in (output / 'api-help.log').read_text()
    assert any('solid-models' in path for path in contract['paths'])
    run([heart, 'hemo-sim', 'solid-3d', '--help'], 'passive-solid-help')
    assert 'neo-Hookean/ST91' in (output / 'passive-solid-help.log').read_text()
    assert 'follower_pressure' in (output / 'passive-solid-help.log').read_text()
    passive_setup = json.loads((package / 'examples/native-solid/ct-myocardium-passive-setup.json').read_bytes())
    assert passive_setup['constitutive_model'] == 'neo_hookean_st91'
    assert passive_setup['boundaries'][0]['condition'] == {'type': 'follower_pressure', 'pressure_pa': 1000}
    passive_files = manifest['optional_passive_auditors_sha256']
    assert len(passive_files) == 8
    for name, identity in passive_files.items():
        assert sha(package / 'scripts' / name) == identity
    run([sys.executable, package / 'scripts/test_native_passive_solid_audit.py'], 'packaged-passive-auditor-unit')
    motion_files = manifest.get('optional_transient_active_auditors_sha256', {})
    if motion_files:
        assert len(motion_files) == 8
        for name, identity in motion_files.items():
            assert sha(package / 'scripts' / name) == identity
        for name in ['ct-myocardium-transient-setup.json', 'ct-myocardium-active-ramp-setup.json',
                     'mr-myocardium-active-cycle-setup.json']:
            assert (package / 'examples/native-solid' / name).is_file()
        assert 'raised-cosine cycle' in (output / 'passive-solid-help.log').read_text()
        assert '--cpu-seconds' in (output / 'passive-solid-help.log').read_text()
        run([sys.executable, package / 'scripts/test_native_transient_solid.py'], 'packaged-transient-reference-unit')
    elif args.native_motion_controls:
        raise ValueError('archive predates the transient/active feature bundle')
    passive_acceptance = None
    if args.native_solid_config:
        run([sys.executable, package / 'scripts/run_native_passive_acceptance.py',
             '--heart', package / 'bin/hemo-sim', '--native-config', args.native_solid_config.resolve(strict=True),
             '--output', output / 'passive analytical controls'], 'packaged-passive-native-controls')
        passive_acceptance = json.loads((output / 'passive analytical controls/acceptance.json').read_bytes())
        assert passive_acceptance['passed'] and len(passive_acceptance['cases']) == 12
        assert passive_acceptance['runner_sha256'] == manifest['binaries_sha256']['hemo-sim']
    motion_acceptance = {}
    if args.native_motion_controls:
        studies = [('transient', 'run_native_transient_acceptance.py', 8),
                   ('active-ramp', 'run_native_active_acceptance.py', 17),
                   ('active-cycle', 'run_native_active_cycle_acceptance.py', 8)]
        for label, script, expected in studies:
            destination = output / ('packaged ' + label + ' controls')
            run([sys.executable, package / 'scripts' / script, '--heart', package / 'bin/hemo-sim',
                 '--native-config', args.native_solid_config.resolve(strict=True),
                 '--output', destination], 'packaged-' + label + '-native-controls')
            acceptance = json.loads((destination / 'acceptance.json').read_bytes())
            cases = acceptance.get('cases', acceptance.get('held_and_spatial_cases', []) + acceptance.get('temporal_cases', []))
            assert acceptance['passed'] and len(cases) == expected
            assert acceptance['runner_sha256'] == manifest['binaries_sha256']['hemo-sim']
            motion_acceptance[label] = acceptance
    run([heart, 'workbench'], 'workbench-missing-config', success=False)
    run([heart, 'api'], 'api-missing-config', success=False)
    run([heart, 'workbench', '--unknown'], 'workbench-unknown-argument', success=False)
    run([heart, 'api', '--unknown'], 'api-unknown-argument', success=False)
    run([heart, 'hemo-api', '--unknown'], 'api-unknown-argument', success=False)
    assert not (output / 'data').exists()
    run([heart, 'contract-lv', '--help'], 'contraction-help')
    run([heart, 'contract-lv', output / 'missing-backend'], 'missing-backend', success=False)
    assert not (output / 'missing-backend').exists()
    image = output / 'synthetic image.html'
    run([heart, 'dicom-demo', image], 'imaging')
    image_hash = sha(image)
    assert image.stat().st_size > 1000 and b'<html' in image.read_bytes()
    run([heart, 'dicom-demo', image], 'refuse-existing-image', success=False)
    assert sha(image) == image_hash
    suite = output / 'circulation demo'
    run([heart, 'circulation-demo', suite], 'circulation')
    data = json.loads((suite / 'suite.json').read_bytes())
    assert data['status'] == 'completed'
    assert [s['id'] for s in data['stages']] == ['baseline', 'candidate', 'comparison', 'cycle', 'balance', 'bifurcation']
    assert all(s['status'] == 'completed' for s in data['stages'])
    for artifact in data['artifacts']:
        path = suite / artifact['path']
        assert path.stat().st_size == artifact['bytes'] and sha(path) == artifact['sha256']
    run([sys.executable, ROOT / 'scripts/audit_four_chamber_cycle.py', suite / 'baseline', suite / 'cycle'], 'cycle-audit')
    run([sys.executable, ROOT / 'scripts/audit_cardiac_balance_demo.py', suite / 'baseline', suite / 'cycle', suite / 'balance'], 'balance-audit')
    values = plot_audit(suite)
    suite_hash = sha(suite / 'suite.json')
    run([heart, 'circulation-demo', suite], 'refuse-existing-suite', success=False)
    assert sha(suite / 'suite.json') == suite_hash
    assert verify_files(package) == file_count
    record = {'schema': 'heart-local-linux-preview-verification-v2', 'passed': True,
              'archive_bytes': args.archive.stat().st_size, 'archive_sha256': sha(args.archive),
              'files_verified': file_count, 'manifest_sha256': sha(package / 'release-manifest.json'),
              'commands': commands, 'suite_artifacts_verified': len(data['artifacts']),
              'one_d_plotted_values_checked': values, 'synthetic_image_sha256': image_hash,
              'modified_package_checksum_rejected': True, 'external_3d_arguments': arguments,
              'workbench_arguments': workbench_arguments, 'packaged_api_contract_matches': True,
              'optional_reconstruction_adapter_files_verified': len(workers),
              'optional_passive_auditor_files_verified': len(passive_files),
              'packaged_passive_auditor_unit_passed': True,
              'packaged_passive_native_acceptance': passive_acceptance,
              'optional_transient_active_auditor_files_verified': len(motion_files),
              'packaged_transient_reference_unit_passed': bool(motion_files),
              'packaged_motion_native_acceptance': motion_acceptance,
              'server_network_acceptance_verified': False, 'browser_rendering_verified': False,
              'scope': 'Archive extraction to a path with spaces, all package digests, packaged API metadata/contract and launcher forwarding, native six-stage circulation execution, independent cycle/balance and 1D plot arithmetic, imaging file generation and overwrite refusal. Packaged passive auditor unit always runs; native passive analytical controls run only when explicitly recorded above. No server/network/browser appearance, anatomical 3D execution, portability, redistribution or medical acceptance.'}
    (output / 'verification.json').write_text(json.dumps(record, indent=2, sort_keys=True) + '\n')
    print(json.dumps(record, indent=2))


if __name__ == '__main__':
    main()
