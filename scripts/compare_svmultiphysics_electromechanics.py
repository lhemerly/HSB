#!/usr/bin/env python3
"""Separate coupled-slab reference agreement from nonlinear convergence."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np

from compare_svmultiphysics_upstream_run import field_metrics
from compare_svmultiphysics_lv import timing
from vtk_inline_reference import InlineVtk

REFERENCES = {
    'Regazzoni': ('7fc5f9fa247860346783ef5ac147f1adc0072b744281d4aa85e87251d4f98867', 1476088),
    'NashPanfilov': ('21118d35f6feef67ca5def7ec4b963216841cfd434d7471fedc3de8707ff8627', 1447264),
    'LandNiederer': ('804a6ecf2b5bacb1a8e55392a6302138652e58f883a17ee10c99e4397cad334d', 1470461)}
LIMITS = {'Membrane_potential': 1e-10, 'Calcium': 1e-10, 'Cauchy_stress': 1e-4,
          'Def_grad': 1e-10, 'Displacement': 1e-10, 'Jacobian': 1e-10,
          'Stress': 1e-4, 'Strain': 1e-10, 'Velocity': 1e-7, 'VonMises_stress': 1e-3,
          'Active_tension_fibers': 1e-10, 'Active_tension_sheets': 1e-10, 'Active_tension_normal': 1e-10}
SIGNS = np.array([[-1,-1,-1], [1,-1,-1], [1,1,-1], [-1,1,-1],
                  [-1,-1,1], [1,-1,1], [1,1,1], [-1,1,1]], dtype=float)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def hexahedral_fields(points, cells, displacement):
    assert points.shape == displacement.shape == (4305, 3) and cells.shape == (3360, 8)
    assert np.isfinite(points).all() and np.isfinite(displacement).all()
    assert cells.min() >= 0 and cells.max() < len(points)
    assert np.all(np.diff(np.sort(cells, axis=1), axis=1) > 0)
    mass, projected = np.zeros(len(points)), np.zeros(len(points))
    minimum, maximum = math.inf, -math.inf
    for xi in SIGNS/np.sqrt(3):
        factors = 1+SIGNS*xi
        shape = np.prod(factors, axis=1)/8
        gradient = np.array([SIGNS[:,j]*np.prod(np.delete(factors,j,axis=1),axis=1)/8 for j in range(3)]).T
        mapping = np.einsum('eai,aj->eij', points[cells], gradient)
        determinant = np.linalg.det(mapping)
        assert np.all(determinant > 0)
        physical_gradient = np.einsum('aj,eji->eai', gradient, np.linalg.inv(mapping))
        deformation = np.eye(3)+np.einsum('eai,eaj->eij', displacement[cells], physical_gradient)
        jacobian = np.linalg.det(deformation)
        assert np.isfinite(jacobian).all()
        minimum, maximum = min(minimum,float(jacobian.min())), max(maximum,float(jacobian.max()))
        stretch = np.linalg.norm(deformation[:,:,0], axis=1)
        np.add.at(mass,cells.ravel(),(determinant[:,None]*shape).ravel())
        np.add.at(projected,cells.ravel(),(determinant[:,None]*shape*stretch[:,None]).ravel())
    assert np.all(mass > 0)
    return {'minimum': minimum, 'maximum': maximum, 'positive_at_eight_gauss_points': minimum > 0}, projected/mass


def structural_log(raw, steps=1, maximum_iterations=6):
    rows = {}
    warnings = []
    for line in raw.decode().splitlines():
        if 'WARNING' in line:
            warnings.append(line.strip())
        if not re.match(r'^\s*ST\s', line):
            continue
        tokens = line.replace('[',' [ ').replace(']',' ] ').replace('!',' ! ').split()
        assert len(tokens) >= 14
        step, iteration = map(int, tokens[1].rstrip('s').split('-'))
        ratios = [float(tokens[5]),float(tokens[6])]
        assert all(math.isfinite(v) and v >= 0 for v in ratios)
        assert 1 <= step <= steps and 1 <= iteration <= maximum_iterations
        entries = rows.setdefault(step, [])
        assert len(entries)+1 == iteration and not any(x['saved'] for x in entries)
        entries.append({'iteration': iteration, 'minimum_printed_relative_residual': min(ratios),
                        'saved': tokens[1].endswith('s'), 'linear_success_flag': tokens[9] == '['})
    assert sorted(rows) == list(range(1,steps+1))
    finals = [rows[i][-1] for i in range(1,steps+1)]
    passed = all(f['minimum_printed_relative_residual'] < 1e-12 for f in finals)
    return {'structural_convergence_passed': passed, 'declared_relative_tolerance': 1e-12,
            'steps': [{'step': i, **f} for i,f in enumerate(finals,1)], 'warnings': warnings,
            'scope': 'printed native structural stopping criterion; not independent momentum balance or proof of linear-solve accuracy'}


def compare(model, reference_raw, actual_raw, native_log, maximum_iterations=6):
    expected_sha, expected_size = REFERENCES[model]
    assert len(reference_raw) == expected_size and sha(reference_raw) == expected_sha
    reference = InlineVtk(reference_raw,maximum_input_bytes=2_000_000,maximum_decoded_bytes=64_000_000)
    actual = InlineVtk(actual_raw,maximum_input_bytes=2_000_000,maximum_decoded_bytes=64_000_000)
    for section,name in [('Points','Points'),('Cells','connectivity'),('Cells','offsets'),('Cells','types')]:
        assert np.array_equal(reference.array(section,name),actual.array(section,name))
    assert np.all(actual.array('Cells','types') == 12)
    assert np.array_equal(actual.array('Cells','offsets'),np.arange(1,3361)*8)
    fields = {name: field_metrics(actual.array('PointData',name),reference.array('PointData',name),limit) for name,limit in LIMITS.items()}
    geometry,_ = hexahedral_fields(actual.array('Points').astype(float),actual.array('Cells','connectivity').reshape(-1,8),actual.array('PointData','Displacement'))
    # The native case uses milliseconds; raw TimeValue=1 means 0.001 seconds.
    time = {({'observed_s':'observed_ms','expected_s':'expected_ms'}.get(k,k)):v
            for k,v in timing(actual,1.).items()}
    stopped = structural_log(native_log,maximum_iterations=maximum_iterations)
    reference_passed = all(f['failed_components'] == 0 for f in fields.values()) and time['passed'] and geometry['positive_at_eight_gauss_points']
    return {'schema': 'heart-native-electromechanics-comparison-v1', 'model': model,
            'reference_fields_passed': reference_passed, 'structural_convergence_passed': stopped['structural_convergence_passed'],
            'reference_sha256': sha(reference_raw), 'native_output_sha256': sha(actual_raw), 'native_log_sha256': sha(native_log),
            'vertices':4305,'hexahedra':3360,'fields':fields,'time_metadata_native_ms':time,'physical_time_s':.001,
            'reconstructed_jacobians':geometry,'structural_log':stopped,
            'scope':'one 1ms TTP/active-stress/Holzapfel-Ogden slab startup; reference agreement is separate from nonlinear, transient, spatial or medical acceptance'}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('model',choices=REFERENCES)
    p.add_argument('reference',type=Path);p.add_argument('actual',type=Path)
    p.add_argument('native_log',type=Path);p.add_argument('new_report',type=Path)
    args=p.parse_args()
    result=compare(args.model,args.reference.read_bytes(),args.actual.read_bytes(),args.native_log.read_bytes())
    encoded=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n'
    with args.new_report.open('x') as f:f.write(encoded)
    print(json.dumps({'reference_fields_passed':result['reference_fields_passed'],'structural_convergence_passed':result['structural_convergence_passed']}))
    raise SystemExit(0 if result['reference_fields_passed'] and result['structural_convergence_passed'] else 1)


if __name__=='__main__':
    main()
