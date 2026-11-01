"""Check image-fit failure receipts with a retained synthetic segmentation.

Usage: python3 scripts/check_image_fit_failure_paths.py BINARY SEG VESSEL_CONFIG CASE LINE DATA FIT_CONFIG
The deliberately absent solver must never run in these failure controls.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
if len(sys.argv) != 8 or not __debug__:
    raise SystemExit(__doc__)
binary, seg, vessel, case, line, data, fit = [Path(s).resolve() for s in sys.argv[1:]]
with tempfile.TemporaryDirectory(prefix='heart-image-fit-guards-') as tmp:
    root = Path(tmp)
    solver = root/'missing-solver'
    def call(name, *, vessel_config=vessel, data_path=data, extra=()):
        output = root/name
        cmd = [binary,'image-fit','--segmentation',seg,'--vessel-config',vessel_config,'--case',case,'--solver',solver,'--fit-config',fit,'--data',data_path,'--centerline',line,'--output',output,*extra]
        return subprocess.run(cmd,capture_output=True,text=True),output
    result, out = call('unknown',extra=('--unknown','x'))
    assert result.returncode != 0 and not out.exists()
    result, out = call('half-inlet',extra=('--inlet-data',data))
    assert result.returncode != 0 and not out.exists()
    result, out = call('duplicate',extra=('--case',case))
    assert result.returncode != 0 and not out.exists()
    result, out = call('vessel-fail',vessel_config=fit)
    assert result.returncode != 0 and json.loads((out/'workflow-failure.json').read_text())['stage']=='vessel'
    assert not (out/'workflow.json').exists()
    result, out = call('inlet-fail',extra=('--inlet-data',data,'--inlet-config',fit))
    assert result.returncode != 0 and json.loads((out/'workflow-failure.json').read_text())['stage']=='inlet'
    assert (out/'vessel/geometry.json').is_file() and not (out/'workflow.json').exists()
    result, out = call('fit-fail',data_path=root/'missing.csv')
    assert result.returncode != 0 and json.loads((out/'workflow-failure.json').read_text())['stage']=='fit'
    assert (out/'vessel/geometry.json').is_file() and not (out/'workflow.json').exists()
    existing = root/'existing'
    existing.mkdir()
    (existing/'sentinel').write_text('unchanged')
    result, _ = call('existing')
    assert result.returncode != 0 and (existing/'sentinel').read_text() == 'unchanged'
    assert not (existing/'workflow.json').exists()
    print('invalid options rejected; vessel, inlet and fit failures retain failed receipts; existing output unchanged')
