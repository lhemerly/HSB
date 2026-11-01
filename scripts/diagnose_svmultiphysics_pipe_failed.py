#!/usr/bin/env python3
"""Compare a known failed 3D pipe trace while preserving its failed status.

Usage: python3 scripts/diagnose_svmultiphysics_pipe_failed.py MAP FLUID SOLID TRACE CONTINUITY_AUDIT STEP_RESULT SEQUENCE_RESULT NEW_REPORT
Scale 1 is a numerical convention, not evidence of physical units. This is a
retrospective diagnostic; it cannot produce cross-solver validation.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

if len(sys.argv) != 9 or not __debug__:
    raise SystemExit(__doc__)
mapping, fluid, solid, trace, continuity, step_result, sequence, output = map(Path, sys.argv[1:])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
audit = json.loads(continuity.read_text())
completion = json.loads(sequence.read_text())
step = json.loads(step_result.read_text())
if (audit.get('schema') != 'heart-pipe-fsi-continuity-audit-v1'
        or audit.get('checks_passed') is not False
        or not isinstance(audit.get('failed_row_count'), int)
        or audit['failed_row_count'] <= 0
        or audit.get('trace_sha256') != sha(trace)
        or audit.get('fluid_sha256') != sha(fluid)):
    raise ValueError('expected a failed continuity audit linked to the exact trace and fluid mesh')
if (completion.get('schema') != 'heart-svmultiphysics-pipe-sequence-completion-result-v1'
        or completion.get('solver_exit_code') != 0
        or completion.get('sequence_audit_exit_code') != 1):
    raise ValueError('expected the archived solver-completed, independently rejected sequence')
if (step.get('schema') != 'heart-svmultiphysics-pipe-sequence-step-result-v1'
        or step.get('step') != 5 or step.get('solver_status') != 'accepted'
        or step.get('trace_sha256') != audit['trace_sha256']
        or step.get('continuity_audit_sha256') != sha(continuity)
        or step.get('solver_source_commit') != completion.get('solver_source_commit')
        or not str(step.get('independent_coupled_audit','')).startswith('failed:')):
    raise ValueError('step receipt does not bind the failed trace and sequence')
if output.exists():
    raise FileExistsError(output)
with tempfile.TemporaryDirectory(prefix='heart-pipe-comparison-') as tmp:
    raw = Path(tmp)/'diagnostic.json'
    command = [sys.executable, str(Path(__file__).with_name('compare_svmultiphysics_pipe_reference.py')),
        str(mapping),str(fluid),str(solid),str(trace),str(raw),
        '--length-m','1','--mass-kg','1','--time-s','1']
    subprocess.run(command, check=True)
    comparison = json.loads(raw.read_text())
    if comparison['heart_trace_sha256'] != audit['trace_sha256'] or comparison['scientific_acceptance'] is not False:
        raise ValueError('comparison did not retain failed trace or diagnostic-only scope')
    report = {'schema':'heart-failed-pipe-reference-diagnostic-v1',
        'status':'not_accepted', 'scientific_acceptance':False, 'clinical_validation':False,
        'continuity_audit_sha256':sha(continuity), 'step_result_sha256':sha(step_result), 'sequence_result_sha256':sha(sequence),
        'independent_continuity_checks_passed':False, 'continuity_failed_rows':audit['failed_row_count'],
        'continuity_maximum_row_limit_ratio':audit['maximum_row_limit_ratio'],
        'independent_sequence_audit_exit_code':completion['sequence_audit_exit_code'],
        'comparison':comparison,
        'limitations':'Retrospective comparison of a failed Heart run to stored svMultiPhysics output. Different mesh elements, fluid and mesh motion equations, boundary conditions and time methods; source physical units unknown. Numerical scale 1 is an assumption. The upstream solver was not executed here and its reference has no TimeValue metadata; time is inferred from its input and filename. No root cause, accepted cross-solver benchmark, physiological or clinical claim.'}
    with output.open('x') as stream:
        json.dump(report,stream,sort_keys=True,indent=2,allow_nan=False)
        stream.write('\n')
print('Diagnostic written with independently failed status:', output)
