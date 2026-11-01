#!/usr/bin/env python3
"""Bind native observation controls without changing their failed stopping gates."""
import argparse
import csv
import difflib
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile

from build_svmultiphysics_pinned import SVMP_MANIFEST
from compare_svmultiphysics_electromechanics import compare
from fetch_electromechanics_case import MANIFEST, verify as verify_case
from svmp_force_diagnostics import instrument, SOLVE, INTEGRATOR
from verify_upstream_build_source import verify as verify_source

MODELS = ('Regazzoni', 'NashPanfilov', 'LandNiederer')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def near(a, b, relative=1e-12, absolute=1e-30):
    assert math.isclose(a, b, rel_tol=relative, abs_tol=absolute), (a, b)


def checked_rows(path, name, retained):
    source = path/'case/electromechanics/slab'/name
    assert sha(source) == retained['sha256']
    with source.open() as f:
        rows = list(csv.DictReader(f))
    assert rows == retained['rows'] and rows
    values = [{k: float(v) for k, v in row.items()} for row in rows]
    assert all(math.isfinite(v) for row in values for v in row.values())
    return values


def check_run(path, build):
    receipt = json.loads((path/'execution.json').read_bytes())
    assert receipt['schema'] == 'heart-svmp-force-diagnostic-run-v1'
    assert receipt['status'] == 'completed_unvalidated' and receipt['exit_code'] == 0
    model = receipt['model']; assert model in MODELS
    assert receipt['solver_sha256'] == build['solver_sha256']
    assert sha(path/'diagnostic-build-record.json') == receipt['diagnostic_build_record_sha256']
    assert json.loads((path/'diagnostic-build-record.json').read_bytes()) == build
    assert sha(path/'solver.log') == receipt['solver_log_sha256']
    verified = verify_case(path/'original-case')
    assert verified['case_manifest_sha256'] == receipt['case_manifest_sha256']
    original = path/'original-case/electromechanics/slab'/f'solver_{model}.xml'
    cfg = path/'case/electromechanics/slab'/f'solver_{model}.xml'
    expected = original.read_text()
    if receipt['iterations'] != 6:
        old = '<Max_iterations> 6 </Max_iterations>'; assert expected.count(old) == 1
        expected = expected.replace(old, f"<Max_iterations> {receipt['iterations']} </Max_iterations>")
    if receipt['linear_absolute'] is not None:
        old = '<Absolute_tolerance> 1e-14 </Absolute_tolerance>'; assert expected.count(old) == 1
        expected = expected.replace(old, f"<Absolute_tolerance> {receipt['linear_absolute']} </Absolute_tolerance>")
    assert cfg.read_text() == expected and sha(cfg) == receipt['effective_xml_sha256']
    for name, item in json.loads(MANIFEST.read_bytes())['files'].items():
        actual = path/'case'/name
        if actual != cfg:
            assert actual.stat().st_size == item['size'] and sha(actual) == item['sha256']
    output = path/'case/electromechanics/slab/1-procs/result_001.vtu'
    assert receipt['result']['file'] == str(output.relative_to(path))
    assert output.stat().st_size == receipt['result']['bytes'] and sha(output) == receipt['result']['sha256']
    comparison = compare(model, (path/'original-case/electromechanics/slab'/f'result_{model}_001.vtu').read_bytes(),
                         output.read_bytes(), (path/'solver.log').read_bytes(), maximum_iterations=receipt['iterations'])
    assert comparison == json.loads((path/'comparison.json').read_bytes())
    assert comparison['reference_fields_passed'] and not comparison['structural_convergence_passed']
    result = {'execution': receipt, 'execution_sha256': sha(path/'execution.json'),
              'comparison_sha256': sha(path/'comparison.json'),
              'reference_fields_passed': True, 'structural_convergence_passed': False,
              'structural_log': comparison['structural_log']}
    if not receipt['observations_enabled']:
        assert not any((cfg.parent/name).exists() for name in ['heart-force-residual.csv', 'heart-corrections.csv'])
        return result
    retained = json.loads((path/'diagnostics.json').read_bytes())
    force = checked_rows(path, 'heart-force-residual.csv', retained['heart-force-residual.csv'])
    correction = checked_rows(path, 'heart-corrections.csv', retained['heart-corrections.csv'])
    assert len(force) == len(correction) == comparison['structural_log']['steps'][0]['iteration']
    printed = [line.replace('[', ' ').replace(']', ' ').replace('!', ' ').split()
               for line in (path/'solver.log').read_text().splitlines() if re.match(r'^\s*ST\s', line)]
    assert len(printed) == len(force)
    for i, (f, u, line) in enumerate(zip(force, correction, printed), 1):
        assert f['call'] == u['iteration'] == i and u['step'] == 1
        assert f['free_dofs'] == 12600 and 0 < f['diagonal_min'] <= f['diagonal_max']
        assert all(v >= 0 for v in f.values()) and all(v >= 0 for v in u.values())
        near(f['preconditioned_rhs_l2'], f['solver_initial_norm'])
        # Keep the independently evaluated sparse K*x-b norm as a measurement.
        # A recurrence-based GMRES norm can differ near cancellation; do not
        # silently identify it with the true residual or add an acceptance gate.
        if u['correction_inf'] == 0:
            near(f['linear_residual_l2'], f['preconditioned_rhs_l2'])
            near(f['unscaled_linear_residual_l2'], f['free_rhs_l2'])
        near(u['delta_displacement_inf'], u['correction_inf']*u['beta']*u['dt']**2)
        near(float(line[4]), f['solver_initial_norm']/force[0]['solver_initial_norm'], relative=6e-4)
    result.update(diagnostics_sha256=sha(path/'diagnostics.json'), diagnostics=retained,
                  final_force_l2_N=force[-1]['free_rhs_l2'],
                  final_displacement_correction_m=correction[-1]['delta_displacement_inf']*.001,
                  final_unscaled_force_ratio=force[-1]['free_rhs_l2']/force[0]['free_rhs_l2'],
                  max_linear_norm_absolute_difference=max(abs(f['linear_residual_l2']-f['solver_final_norm']) for f in force))
    return result


def audit(validation):
    diagnostic = validation/'svmultiphysics-force-diagnostic-build-v1'
    pristine = validation/'svmultiphysics-source-build-v1'
    build = json.loads((diagnostic/'build.json').read_bytes())
    assert build['schema'] == 'heart-svmp-force-diagnostic-build-v1' and build['status'] == 'completed'
    base = verify_source(SVMP_MANIFEST, pristine/'source')
    parent = json.loads((pristine/'build.json').read_bytes())
    assert base == parent['source'] == parent['source_after_build'] == build['base_source']
    assert sha(pristine/'build.json') == build['base_build_record_sha256']
    assert sha(pristine/parent['binary_relative_path']) == parent['solver_sha256']
    assert verify_source(diagnostic/'diagnostic-source-manifest.json', diagnostic/'source') == build['diagnostic_source'] == build['diagnostic_source_after_build']
    assert sha(diagnostic/build['binary_relative_path']) == build['solver_sha256']
    assert sha(diagnostic/'observations-only.patch') == build['diagnostic_patch_sha256']
    # Independently reproduce the exact derivative from the two pristine files.
    with tempfile.TemporaryDirectory(prefix='heart-force-patch-') as temp:
        root = Path(temp)
        for name in [SOLVE, INTEGRATOR]:
            destination = root/name; destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes((pristine/'source'/name).read_bytes())
        changes = instrument(root)
        patch = ''.join(''.join(difflib.unified_diff(old.splitlines(True), new.splitlines(True), fromfile='pristine/'+name,
                        tofile='diagnostic/'+name)) for name, (old, new) in changes.items())
        assert patch == (diagnostic/'observations-only.patch').read_text()
        for name in changes:
            assert (root/name).read_bytes() == (diagnostic/'source'/name).read_bytes()
    runs = {}; parity = {}
    for model in MODELS:
        for suffix in ['', '-strict']:
            key = model+suffix
            run = validation/f'em-force-diagnostic-{key}-v1'
            runs[key] = check_run(run, build)
            receipt = runs[key]['execution']
            assert receipt['model'] == model and receipt['observations_enabled']
            assert receipt['iterations'] == (20 if suffix else 6)
            assert receipt['linear_absolute'] == (1e-18 if suffix else None)
        original = validation/f'electromechanics-native-v1/{model}/case/electromechanics/slab/1-procs/result_001.vtu'
        assert sha(original) == runs[model]['execution']['result']['sha256']
        parity[model] = {'pristine_output_sha256': sha(original), 'diagnostic_byte_identical': True}
    disabled = validation/'em-force-diagnostic-Regazzoni-disabled-v1'
    runs['Regazzoni-disabled'] = check_run(disabled, build)
    assert not runs['Regazzoni-disabled']['execution']['observations_enabled']
    assert runs['Regazzoni-disabled']['execution']['result'] == runs['Regazzoni']['execution']['result']
    return {'schema': 'heart-native-electromechanics-force-diagnostic-v1',
            'scope': 'observation-only native assembly/linear-solve diagnostic of three one-step slabs; no new mechanical or medical acceptance',
            'diagnostic_build': build, 'diagnostic_build_record_sha256': sha(diagnostic/'build.json'),
            'pristine_source_and_binary_unchanged': True, 'pristine_output_parity': parity,
            'observation_switch_output_byte_identical': True, 'runs': runs,
            'interpretation': 'Default absolute linear tolerance stops corrections; tighter solves reach nonzero assembled-force stagnation with tiny displacement corrections. A floating-point assembly limit is plausible but not proved. Original nonlinear gates remain failed.',
            'limitations': 'Raw RHS comes from the same native assembly, not an independent continuum force-balance derivation. Fixed-face residuals are reported separately. Local digests bind files, not authenticated compiler/dependency provenance.',
            'auditor_sha256': sha(Path(__file__)),
            'instrumentation_sha256': sha(Path(__file__).with_name('svmp_force_diagnostics.py'))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('validation_root', type=Path); p.add_argument('new_report', type=Path)
    a = p.parse_args(); result = audit(a.validation_root.resolve())
    with a.new_report.open('x') as f:
        f.write(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+'\n')
    print(json.dumps({'controls': len(result['runs']), 'all_reference_gates_pass': True,
                      'all_original_structural_gates_pass': False, 'observations_only_parity_passed': True}))


if __name__ == '__main__':
    main()
