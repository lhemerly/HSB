#!/usr/bin/env python3
"""Exercise real diagnostic controls and reject corrupted residual evidence."""
import csv
import json
from pathlib import Path
import shutil
import sys
import tempfile

from audit_svmp_force_floor import audit, check_run, sha


def rejected(fn):
    try:
        fn()
    except (AssertionError, ValueError, KeyError):
        return
    raise AssertionError('changed force diagnostic accepted')


def main():
    validation = Path(sys.argv[1]).resolve()
    result = audit(validation)
    build = result['diagnostic_build']
    with tempfile.TemporaryDirectory(prefix='heart-force-controls-') as temporary:
        root = Path(temporary)
        original = validation/'em-force-diagnostic-Regazzoni-v1'
        def modified(name):
            destination = root/name
            shutil.copytree(original, destination)
            return destination
        for name, field, value in [('nonfinite', 'free_rhs_l2', 'nan'),
                                   ('negative', 'free_rhs_l2', '-1'),
                                   ('scaled-norm', 'solver_initial_norm', '1'),
                                   ('free-dofs', 'free_dofs', '12915')]:
            path = modified(name); source = path/'case/electromechanics/slab/heart-force-residual.csv'
            with source.open() as f:
                reader = csv.DictReader(f); fields = reader.fieldnames; rows = list(reader)
            rows[-1][field] = value
            with source.open('w') as f:
                writer = csv.DictWriter(f, fieldnames=fields); writer.writeheader(); writer.writerows(rows)
            # Rebind both retained row data and its hash: arithmetic checks
            # must reject these changes even after simple hash rebinding.
            retained = json.loads((path/'diagnostics.json').read_bytes())
            retained['heart-force-residual.csv'] = {'rows': rows, 'sha256': sha(source)}
            (path/'diagnostics.json').write_text(json.dumps(retained))
            rejected(lambda: check_run(path, build))
        path = modified('stale-csv'); source = path/'case/electromechanics/slab/heart-force-residual.csv'
        source.write_bytes(source.read_bytes()+b'\n')
        rejected(lambda: check_run(path, build))
        path = modified('wrong-correction'); source = path/'case/electromechanics/slab/heart-corrections.csv'
        with source.open() as f:
            reader = csv.DictReader(f); fields = reader.fieldnames; rows = list(reader)
        rows[-1]['delta_displacement_inf'] = '1'
        with source.open('w') as f:
            writer = csv.DictWriter(f, fieldnames=fields); writer.writeheader(); writer.writerows(rows)
        retained = json.loads((path/'diagnostics.json').read_bytes())
        retained['heart-corrections.csv'] = {'rows': rows, 'sha256': sha(source)}
        (path/'diagnostics.json').write_text(json.dumps(retained))
        rejected(lambda: check_run(path, build))
        path = modified('false-convergence'); source = path/'comparison.json'
        report = json.loads(source.read_bytes()); report['structural_convergence_passed'] = True
        source.write_text(json.dumps(report))
        rejected(lambda: check_run(path, build))
        path = modified('changed-configuration'); source = path/'case/electromechanics/slab/solver_Regazzoni.xml'
        source.write_bytes(source.read_bytes()+b'\n')
        receipt = json.loads((path/'execution.json').read_bytes()); receipt['effective_xml_sha256'] = sha(source)
        (path/'execution.json').write_text(json.dumps(receipt))
        rejected(lambda: check_run(path, build))
    print('Seven real controls retain failed nonlinear gates; pristine/observation-switch output parity passes. Eight changed CSV, nonfinite, negative, norm, DOF, correction, convergence and rebound-configuration controls reject.')


if __name__ == '__main__':
    main()
