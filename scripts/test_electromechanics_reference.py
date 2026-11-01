#!/usr/bin/env python3
"""Real-case regressions and independent active-model corruption controls."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from audit_rdq20_slab import audit
from compare_svmultiphysics_electromechanics import compare,hexahedral_fields,LIMITS,sha
from test_svmultiphysics_lv import rewrite
from vtk_inline_reference import InlineVtk


def rejected(fn):
    try:fn()
    except (AssertionError,ValueError,KeyError):return
    raise AssertionError('changed electromechanics evidence accepted')


def main():
    native_root,reference_build,node_audit=[Path(p).resolve() for p in sys.argv[1:4]]
    for model in ['Regazzoni','NashPanfilov','LandNiederer']:
        run=native_root/model
        result=compare(model,(run/f'original-case/electromechanics/slab/result_{model}_001.vtu').read_bytes(),
            (run/'case/electromechanics/slab/1-procs/result_001.vtu').read_bytes(),(run/'solver.log').read_bytes())
        assert result['reference_fields_passed'] and not result['structural_convergence_passed']
    run=native_root/'Regazzoni'
    original=(run/'original-case/electromechanics/slab/result_Regazzoni_001.vtu').read_bytes()
    raw=(run/'case/electromechanics/slab/1-procs/result_001.vtu').read_bytes()
    log=(run/'solver.log').read_bytes()
    for field in LIMITS:
        def changed(a):a.flat[0]+=1;return a
        result=compare('Regazzoni',original,rewrite(raw,field,changed),log)
        assert not result['reference_fields_passed'],field
    assert not compare('Regazzoni',original,rewrite(raw,'TimeValue',lambda a:np.full_like(a,1000)),log)['reference_fields_passed']
    reader=InlineVtk(raw)
    points=reader.array('Points').astype(float);cells=reader.array('Cells','connectivity').reshape(-1,8)
    geometry,_=hexahedral_fields(points,cells,-2*points)
    assert not geometry['positive_at_eight_gauss_points']
    checked=json.loads((node_audit/'comparison.json').read_text())
    assert checked['passed'] and checked['nodes']==4305
    observed=sum(reader.array('PointData',f) for f in ['Active_tension_fibers','Active_tension_sheets','Active_tension_normal'])
    author=np.loadtxt(node_audit/'outputs.txt')[:,1]
    allowed=1e-8+1e-10*abs(author*1000)
    assert np.all(abs(observed*1e6-author*1000)<=allowed)
    assert not np.all(abs(observed-author*1000)<=allowed)  # MPa treated as Pa
    assert not np.all(abs(observed*1e6-author)<=allowed)  # kPa treated as Pa
    with tempfile.TemporaryDirectory(prefix='heart-active-reference-') as temporary:
        root=Path(temporary)
        inputs=np.loadtxt(node_audit/'inputs.txt');inputs[:,1]/=1000
        np.savetxt(root/'wrong-calcium.txt',inputs,fmt=['%d','%.17g','%.17g','%.17g','%.17g','%.17g'])
        subprocess.run([str(reference_build/'point_probe'),str(reference_build/'original/params/params_RDQ20-MF_human_body-temperature.json'),str(root/'wrong-calcium.txt'),str(root/'wrong-calcium-output.txt')],check=True,timeout=30)
        wrong=np.loadtxt(root/'wrong-calcium-output.txt')[:,1]*1000
        assert not np.all(abs(observed*1e6-wrong)<=allowed)
        changed_reference=root/'reference';shutil.copytree(reference_build,changed_reference)
        p=changed_reference/'effective/model_RDQ20_MF.cpp';p.write_bytes(p.read_bytes()+b'\n')
        rejected(lambda:audit(run,changed_reference,root/'bad-reference-result'))
        changed_native=root/'native';shutil.copytree(run,changed_native)
        p=changed_native/'case/electromechanics/slab/1-procs/result_001.vtu'
        def changed_tension(a):a.flat[0]*=2;return a
        p.write_bytes(rewrite(p.read_bytes(),'Active_tension_fibers',changed_tension))
        record=json.loads((changed_native/'execution.json').read_bytes())
        record['result'].update(sha256=sha(p.read_bytes()),bytes=p.stat().st_size)
        (changed_native/'execution.json').write_text(json.dumps(record))
        result=audit(changed_native,reference_build,root/'changed-native-result')
        assert not result['passed']
    print('Three actual 13-field regressions pass; all three structural failures stay failed. All field/time/inversion, calcium/stress unit, changed reference-source and hash-rebound native-tension controls reject; originals untouched.')


if __name__=='__main__':main()
