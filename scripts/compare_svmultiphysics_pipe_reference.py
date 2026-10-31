#!/usr/bin/env python3
"""Guarded, unweighted original-node comparison with the pinned pipe reference."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output

MAPPING_SHA = '6b0143e424499ab39e9222aadc01b9924c0d988d5c4bf1c5e255e687b54cbe5f'


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def field(value, shape):
    array = np.asarray(value, dtype=float)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError('malformed or nonfinite comparison field')
    return array


def metrics(actual, reference):
    difference = actual - reference
    if difference.ndim == 2:
        magnitude = np.linalg.norm(difference, axis=1)
        reference_magnitude = np.linalg.norm(reference, axis=1)
    else:
        magnitude = np.abs(difference)
        reference_magnitude = np.abs(reference)
    rms = float(np.sqrt(np.mean(magnitude*magnitude)))
    reference_rms = float(np.sqrt(np.mean(reference_magnitude*reference_magnitude)))
    if not np.isfinite([rms, reference_rms]).all():
        raise ValueError('comparison metric overflow')
    return {'rms':rms, 'maximum':float(np.max(magnitude)), 'reference_rms':reference_rms,
            'relative_rms':rms/reference_rms if reference_rms > 0 else None}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('mapping', type=Path)
    parser.add_argument('fluid_tetra', type=Path)
    parser.add_argument('solid_tetra', type=Path)
    parser.add_argument('heart_trace', type=Path)
    parser.add_argument('new_comparison', type=Path)
    parser.add_argument('--length-m', type=float, required=True)
    parser.add_argument('--mass-kg', type=float, required=True)
    parser.add_argument('--time-s', type=float, required=True)
    args = parser.parse_args()
    scales = np.asarray([args.length_m, args.mass_kg, args.time_s])
    if not np.isfinite(scales).all() or np.any(scales <= 0):
        raise ValueError('unit scales must be finite and positive')
    length, mass, time = map(float, scales)
    velocity_scale = length/time
    pressure_scale = mass/(length*time*time)
    density_scale = mass/(length**3)
    if not np.isfinite([velocity_scale,pressure_scale,density_scale]).all():
        raise ValueError('unit-scale overflow')
    mapping_raw = args.mapping.read_bytes()
    if sha(mapping_raw) != MAPPING_SHA:
        raise ValueError('mapping does not match pinned reference artifact')
    mapping = json.loads(mapping_raw)
    fluid_ref, solid_ref = mapping['domains']['fluid'], mapping['domains']['solid']
    fluid_raw, solid_raw = args.fluid_tetra.read_bytes(), args.solid_tetra.read_bytes()
    if sha(fluid_raw) != fluid_ref['converted_mesh_sha256'] or sha(solid_raw) != solid_ref['converted_mesh_sha256']:
        raise ValueError('converted mesh hash mismatch')
    fluid_points, _ = read_output(args.fluid_tetra)
    solid_points, _ = read_output(args.solid_tetra)
    trace_raw = args.heart_trace.read_bytes()
    trace = json.loads(trace_raw)
    if (trace.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1'
            or trace.get('completed') is not True or trace.get('solid_vertices') != len(solid_points)
            or trace.get('fluid_vertices') != len(fluid_points)
            or not np.isclose(trace.get('solid_time',float('nan')),5e-4*time,rtol=1e-12,atol=0)
            or not np.isclose(trace.get('dt',float('nan')),1e-4*time,rtol=1e-12,atol=0)
            or not np.isclose(trace.get('density',float('nan')),density_scale,rtol=1e-12,atol=0)
            or not np.isclose(trace.get('young_modulus',float('nan')),1e7*pressure_scale,rtol=1e-12,atol=0)
            or trace.get('poisson_ratio') != 0.3):
        raise ValueError('Heart time, material or trace metadata does not match')
    positions = field(trace['solid_points'], (len(solid_points),3))
    if not np.allclose(positions,solid_points*length,rtol=1e-12,atol=1e-14*length):
        raise ValueError('Heart solid reference coordinates do not match')
    n_fluid, n_solid = len(fluid_ref['points']), len(solid_ref['points'])
    if (not np.array_equal(fluid_points[:n_fluid], np.asarray(fluid_ref['points']))
            or not np.array_equal(solid_points[:n_solid], np.asarray(solid_ref['points']))):
        raise ValueError('reference node ordering mismatch')
    velocity = field(trace['fluid_velocity'], (trace['fluid_nodes'],3))
    pressure = field(trace['fluid_pressure'], (len(fluid_points),))
    displacement = field(trace['solid_displacement'], (len(solid_points),3))
    if len(velocity) < len(fluid_points):
        raise ValueError('insufficient P2 velocity nodes')
    ref_velocity = field(fluid_ref['fields']['Velocity'], (n_fluid,3))*velocity_scale
    ref_pressure = field(fluid_ref['fields']['Pressure'], (n_fluid,))*pressure_scale
    ref_displacement = field(solid_ref['fields']['FS_Displacement'], (n_solid,3))*length
    raw_pressure = metrics(pressure[:n_fluid],ref_pressure)
    offset = float(np.mean(pressure[:n_fluid]-ref_pressure))
    if not np.isfinite(offset):
        raise ValueError('pressure offset overflow')
    result = {'schema':'heart-svmultiphysics-pipe-comparison-v1',
        'mapping_sha256':sha(mapping_raw),'heart_trace_sha256':sha(trace_raw),
        'unit_scales':{'length_m':length,'mass_kg':mass,'time_s':time},
        'source_time':5e-4,'heart_time_s':trace['solid_time'],
        'fluid_velocity':metrics(velocity[:n_fluid],ref_velocity),
        'fluid_pressure_raw':raw_pressure,'pressure_mean_offset':offset,
        'fluid_pressure_offset_adjusted':metrics(pressure[:n_fluid],ref_pressure+offset),
        'solid_displacement':metrics(displacement[:n_solid],ref_displacement),
        'weighting':'unweighted original nodes',
        'limitations':'Diagnostic only: fluid and mesh equations, boundary conditions, time method, source units and trace provenance are not independently established.',
        'scientific_acceptance':False,'clinical_validation':False}
    with args.new_comparison.open('x') as out:
        json.dump(result,out,indent=2,sort_keys=True,allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
