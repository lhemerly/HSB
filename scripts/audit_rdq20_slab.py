#!/usr/bin/env python3
"""Check every native Regazzoni node against the authors' separate C++ model."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from build_rdq20_reference import MANIFEST,JSON_HEADER_SHA256,adapt_json_reader
from compare_svmultiphysics_electromechanics import hexahedral_fields,sha
from compare_svmultiphysics_lv import timing
from compare_svmultiphysics_upstream_run import native_build_context
from vtk_inline_reference import InlineVtk


def audit(native_run,reference_build,out):
    record=json.loads((reference_build/'build.json').read_bytes())
    assert record['schema']=='heart-rdq20-reference-build-v1' and record['status']=='completed'
    assert record['source_manifest_sha256']==sha(MANIFEST.read_bytes())
    assert record['json_header_sha256']==JSON_HEADER_SHA256 and record['numerical_model_functions_byte_identical'] is True
    assert record['native_header_source']==record['native_header_source_after_build']
    assert sha((reference_build/'point_probe').read_bytes())==record['binary_sha256']
    for item in json.loads(MANIFEST.read_bytes())['files']:
        raw=(reference_build/'original'/item['path']).read_bytes()
        assert len(raw)==item['size'] and sha(raw)==item['sha256']
    original=(reference_build/'original/models_cpp/model_RDQ20_MF.cpp').read_text()
    assert (reference_build/'effective/model_RDQ20_MF.cpp').read_text()==adapt_json_reader(original)
    assert len(record['effective_source_sha256'])==4
    for name,expected in record['effective_source_sha256'].items():
        assert sha((reference_build/'effective'/name).read_bytes())==expected
    assert sha((reference_build/'effective/model_RDQ20_MF.cpp').read_bytes())==record['effective_model_cpp_sha256']
    assert sha((reference_build/'point_probe.cpp').read_bytes())==record['bridge_sha256']
    assert sha((reference_build/'json-reader-only.patch').read_bytes())==record['json_reader_patch_sha256']
    raw=(native_run/'case/electromechanics/slab/1-procs/result_001.vtu').read_bytes()
    context=native_build_context(native_run/'execution.json',raw,case_manifest_filename='svmultiphysics-electromechanics-reference.json',
        run_schema='heart-native-electromechanics-run-v1',input_directory='original-case',reference_name=None)
    run=json.loads((native_run/'execution.json').read_bytes());assert run['model']=='Regazzoni' and run['steps']==1
    reader=InlineVtk(raw,maximum_input_bytes=2_000_000,maximum_decoded_bytes=64_000_000)
    assert timing(reader,1.)['passed']
    reference_geometry=InlineVtk((native_run/'original-case/electromechanics/slab/result_Regazzoni_001.vtu').read_bytes(),maximum_input_bytes=2_000_000,maximum_decoded_bytes=64_000_000)
    for section,name in [('Points','Points'),('Cells','connectivity'),('Cells','types'),('Cells','offsets')]:
        assert np.array_equal(reader.array(section,name),reference_geometry.array(section,name))
    xyz=reader.array('Points').astype(float);cells=reader.array('Cells','connectivity').reshape(-1,8)
    jacobian,stretch=hexahedral_fields(xyz,cells,reader.array('PointData','Displacement'))
    assert jacobian['positive_at_eight_gauss_points']
    calcium=reader.array('PointData','Calcium')
    values=np.column_stack([np.arange(len(xyz)),calcium*1000,np.full(len(xyz),2.2),np.zeros(len(xyz)),stretch*2.2,np.full(len(xyz),.001)])
    out.mkdir()
    np.savetxt(out/'inputs.txt',values,fmt=['%d','%.17g','%.17g','%.17g','%.17g','%.17g'])
    parameters=reference_build/'original/params/params_RDQ20-MF_human_body-temperature.json'
    subprocess.run(['prlimit','--cpu=90','--as=1073741824','--fsize=134217728','--core=0','--',str(reference_build/'point_probe'),str(parameters),str(out/'inputs.txt'),str(out/'outputs.txt')],check=True,timeout=120)
    reference=np.loadtxt(out/'outputs.txt')
    assert reference.shape==(4305,2) and np.isfinite(reference).all() and np.array_equal(reference[:,0],np.arange(4305))
    expected_pa=reference[:,1]*1000
    fields={name:reader.array('PointData',name)*1e6 for name in ['Active_tension_fibers','Active_tension_sheets','Active_tension_normal']}
    observed_pa=sum(fields.values())
    difference=np.abs(observed_pa-expected_pa)
    relative=difference/np.abs(expected_pa)
    allowed=1e-8+1e-10*np.abs(expected_pa)
    scalar_passed=bool(np.all(difference<=allowed))
    directional={}
    for (name,actual),weight in zip(fields.items(),[.7,.2,.1]):
        d=np.abs(actual-weight*expected_pa)
        directional[name]={'max_absolute_difference_pa':float(d.max()),'passed':bool(np.all(d<=allowed))}
    result={'schema':'heart-rdq20-node-comparison-v1','passed':scalar_passed and all(v['passed'] for v in directional.values()),
        'nodes':4305,'native_output_sha256':sha(raw),'native_source_build':context,
        'reference_build_record_sha256':sha((reference_build/'build.json').read_bytes()),'reference_binary_sha256':record['binary_sha256'],
        'source_revision':record['source_revision'],'reference_source_manifest_sha256':record['source_manifest_sha256'],
        'probe_inputs_sha256':sha((out/'inputs.txt').read_bytes()),'probe_outputs_sha256':sha((out/'outputs.txt').read_bytes()),
        'maximum_relative_difference':float(relative.max()),'rms_relative_difference':float(np.sqrt(np.mean(relative**2))),
        'maximum_absolute_difference_pa':float(difference.max()),'absolute_tolerance_pa':1e-8,'relative_tolerance':1e-10,
        'native_total_tension_pa_range':[float(observed_pa.min()),float(observed_pa.max())],
        'directional_fields':directional,'reconstructed_fiber_stretch_range':[float(stretch.min()),float(stretch.max())],
        'unit_mapping':'native Ca mM x1000 to author uM; native dt1ms -> author0.001s; a_XB22.894MPa equals22894kPa; native tensionMPa x1e6 and author tensionkPa x1000 yieldPa',
        'state_mapping':'one cold-start step; explicit-state coupling uses initial fiber stretch1 and zero strain rate; output overlap factor uses current stretch projected from eight H8 Gauss points',
        'scope':'local RDQ20-MF constitutive calculation using native calcium/displacement inputs; same stepping scheme and shared Eigen library; not independent electrical, continuum, contraction-cycle or medical validation'}
    (out/'comparison.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native_run',type=Path);p.add_argument('reference_build',type=Path);p.add_argument('new_output',type=Path)
    a=p.parse_args();result=audit(a.native_run.resolve(),a.reference_build.resolve(),a.new_output.resolve())
    print(json.dumps({'passed':result['passed'],'nodes':result['nodes'],'maximum_relative_difference':result['maximum_relative_difference']}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__=='__main__':main()
