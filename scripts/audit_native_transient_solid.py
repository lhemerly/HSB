#!/usr/bin/env python3
"""Independent P1 consistent-mass modal reference for small-amplitude dynamics."""
import argparse
import json
from pathlib import Path
import numpy as np
from audit_native_solid_patch import load, sha, source_mesh
from audit_native_passive_solid import geometry, exterior, boundaries
from vtk_inline_reference import InlineVtk
from native_active_fiber_reference import binding_audit


def linear_modes(points, cells, case, active_fibers=None):
    """Assemble M u'' + K u = f r(t); no native or Heart assembly calls."""
    assert len(points) <= 1000, 'dense development reference budget'
    gradients, volumes = geometry(points, cells)
    fixed, loads = boundaries(points, cells, case, exterior(points, cells),allow_unloaded=active_fibers is not None)
    size = points.size
    stiffness, mass, force = np.zeros((size, size)), np.zeros((size, size)), np.zeros_like(points)
    modulus, poisson = case['young_modulus_pa'], case['poisson_ratio']
    mu = modulus / (2 * (1 + poisson))
    lam = modulus * poisson / ((1 + poisson) * (1 - 2 * poisson))
    density = case['dynamics']['density_kg_m3']
    for cell, g, volume in zip(cells, gradients, volumes):
        for a, va in enumerate(cell):
            for b, vb in enumerate(cell):
                block = volume * (lam * np.outer(g[a], g[b]) + mu * (g[a] @ g[b]) * np.eye(3) + mu * np.outer(g[b], g[a]))
                stiffness[3*va:3*va+3, 3*vb:3*vb+3] += block
                mass[3*va:3*va+3, 3*vb:3*vb+3] += np.eye(3) * density * volume / 20 * (1 + (a == b))
    for faces, orientation, pressure in loads:
        xyz = points[faces]
        area = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]) / 2 * orientation[:, None]
        np.add.at(force, faces.ravel(), np.repeat(-pressure * area / 3, 3, axis=0))
    if active_fibers is not None:
        assert not loads, 'this modal reference separates pure active loading'
        tension=case['active_fiber_stress']['peak_second_piola_stress_pa']
        nodal=-tension*volumes[:,None,None]*active_fibers[:,None,:]*np.einsum('eai,ei->ea',gradients,active_fibers)[:,:,None]
        np.add.at(force,cells.ravel(),nodal.reshape(-1,3))
    free = ~fixed.ravel()
    k, m = stiffness[np.ix_(free, free)], mass[np.ix_(free, free)]
    assert np.allclose(k, k.T, rtol=1e-13, atol=1e-12)
    lower = np.linalg.cholesky(m)
    matrix = np.linalg.solve(lower, k)
    matrix = np.linalg.solve(lower, matrix.T).T
    squared, eigenvectors = np.linalg.eigh((matrix + matrix.T) / 2)
    assert np.isfinite(squared).all() and np.all(squared > 0)
    modes = np.linalg.solve(lower.T, eigenvectors)
    assert np.max(np.abs(modes.T @ m @ modes - np.eye(len(squared)))) < 1e-10
    coefficients = modes.T @ force.ravel()[free]
    return free, np.sqrt(squared), modes, coefficients, mass


def modal_response(points, cells, case, times, active_fibers=None):
    free, omega, modes, force, mass = linear_modes(points, cells, case,active_fibers)
    if active_fibers is not None and 'cycle_period_seconds' in case['active_fiber_stress']:
        drive=2*np.pi/case['active_fiber_stress']['cycle_period_seconds'];t=np.asarray(times)[:,None]
        w=omega[None,:];denom=w*w-drive*drive;resonant=np.isclose(denom,0,rtol=0,atol=1e-10*drive*drive)
        safe=np.where(resonant,1.,denom)
        b=(np.cos(drive*t)-np.cos(w*t))/safe
        bv=(-drive*np.sin(drive*t)+w*np.sin(w*t))/safe
        ba=(-drive*drive*np.cos(drive*t)+w*w*np.cos(w*t))/safe
        b=np.where(resonant,t*np.sin(w*t)/(2*w),b)
        bv=np.where(resonant,np.sin(w*t)/(2*w)+t*np.cos(w*t)/2,bv)
        ba=np.where(resonant,np.cos(w*t)-w*t*np.sin(w*t)/2,ba)
        values=[.5*force*((1-np.cos(w*t))/(w*w)-b),.5*force*(np.sin(w*t)/w-bv),.5*force*(np.cos(w*t)-ba)]
        result=[]
        for q in values:
            full=np.zeros((len(t),points.size));full[:,free]=q@modes.T;result.append(full.reshape(len(t),len(points),3))
        return result,mass
    ramp = case['active_fiber_stress']['ramp_seconds'] if active_fibers is not None else case['dynamics']['pressure_ramp_seconds']
    times = np.asarray(times)
    t = times[:, None]
    after = t >= ramp
    sine = np.sin(t * omega) - np.where(after, np.sin((t - ramp) * omega), 0)
    u = (np.minimum(t / ramp, 1) - sine / (omega * ramp)) * force / omega**2
    v = (np.where(after, 0, 1) - np.cos(t * omega) + np.where(after, np.cos((t-ramp)*omega), 0)) * force / (omega**2 * ramp)
    a = sine * force / (omega * ramp)
    result = []
    for q in [u, v, a]:
        full = np.zeros((len(times), points.size))
        full[:, free] = q @ modes.T
        result.append(full.reshape(len(times), len(points), 3))
    return result, mass


def audit(run, protocol):
    assert protocol['schema'] == 'heart-native-transient-solid-protocol-v1'
    case = load(run / 'case.json', maximum_bytes=100_000_000)
    record = load(run / 'execution.json')
    assert case['schema'] in ('heart-native-transient-neo-hookean-solid-case-v1','heart-native-active-transient-solid-case-v1')
    assert record['status'] == 'completed_unvalidated' and record['nonlinear_stopping']['status'] == 'converged'
    assert sha((run / 'case.json').read_bytes()) == record['case_sha256']
    raw = (run / 'source.vtu').read_bytes()
    assert sha(raw) == record['source_mesh_sha256']
    points, cells = source_mesh(raw)
    active_fibers=binding_audit(run,case,record,points,cells) if case.get('active_fiber_stress') is not None else None
    dynamics = case['dynamics']
    steps = list(range(dynamics['output_interval_steps'], dynamics['number_of_steps'] + 1, dynamics['output_interval_steps']))
    assert len(record['results']) == len(steps)
    values, times, measures = [[], [], []], [], []
    gradients, _ = geometry(points, cells)
    dm = np.transpose(points[cells[:, 1:]] - points[cells[:, :1]], (0, 2, 1))
    expected = cells.copy()
    positive = np.linalg.det(dm) > 0
    expected[positive] = expected[positive][:, [1, 0, 2, 3]]
    for step, retained in zip(steps, record['results']):
        name = f'native/1-procs/result_{step:03}.vtu'
        assert retained['file'] == name
        raw = (run / name).read_bytes()
        assert retained['sha256'] == sha(raw) and retained['bytes'] == len(raw)
        reader = InlineVtk(raw)
        xyz = reader.array('Points')
        assert np.array_equal(xyz, points) or np.array_equal(xyz, points.astype(np.float32).astype(float))
        assert np.array_equal(reader.array('Cells', 'connectivity').reshape(-1, 4), expected)
        assert np.array_equal(reader.array('Cells', 'offsets'), np.arange(1, len(cells)+1)*4)
        assert np.all(reader.array('Cells', 'types') == 10)
        node = [n for n in reader.root.findall('./UnstructuredGrid/FieldData/DataArray') if n.get('Name') == 'TimeValue']
        assert len(node) == 1
        time = float(reader.array_node(node[0])[0])
        target_time = step * dynamics['time_step_seconds']
        assert abs(time-target_time) <= 8*np.finfo(float).eps*step*max(target_time,dynamics['time_step_seconds'])
        assert abs(retained['time_seconds']-time) <= 0
        times.append(time)
        arrays = [reader.array('PointData', field) for field in ['Displacement','Velocity','Acceleration']]
        for destination, value in zip(values, arrays):
            assert value.shape == points.shape and np.isfinite(value).all()
            destination.append(value)
        f = np.eye(3) + np.einsum('eai,eaj->eij', arrays[0][cells], gradients)
        jacobian = np.linalg.det(f)
        assert np.all(jacobian > protocol['gates']['minimum_deformed_jacobian'])
        measures.append({'step':step,'time_seconds':time,'minimum_deformed_relative_jacobian':float(jacobian.min())})
    references, mass = modal_response(points, cells, case, times,active_fibers)
    samples=np.ones(len(times),dtype=bool)
    if 'comparison_sample_interval_s' in protocol:
        ratio=np.asarray(times)/protocol['comparison_sample_interval_s']
        samples=np.abs(ratio-np.rint(ratio))<1e-7
        assert samples.any()
    errors = {}
    for name, value, reference in zip(['displacement','velocity','acceleration'], values, references):
        errors[name+'_relative_l2'] = float(np.linalg.norm((np.asarray(value)-reference)[samples]) / np.linalg.norm(reference[samples]))
    report_raw = (run / 'displacement.json').read_bytes()
    assert sha(report_raw) == record['displacement_json_sha256']
    report = load(run / 'displacement.json', maximum_bytes=100_000_000)
    assert report['frames'] == record['results']
    assert np.array_equal(report['positions'], points) and np.array_equal(report['displacement'], values[0][-1])
    for retained, velocity in zip(record['results'], values[1]):
        kinetic = float(velocity.ravel() @ mass @ velocity.ravel() / 2)
        assert np.isclose(retained['reference_consistent_mass_kinetic_energy_j'],kinetic,rtol=1e-12,atol=1e-25)
    return {'schema':'heart-native-transient-solid-audit-v1','scope':protocol['scope'],
            'errors':errors,'saved_frames':len(steps),'comparison_samples':int(samples.sum()),'vertices':len(points),'tetrahedra':len(cells),
            'all_saved_jacobians_positive':True,'measurements':measures,'geometry_fields_time_report_and_kinetic_checks_passed':True,
            'execution_sha256':sha((run/'execution.json').read_bytes()),'auditor_sha256':sha(Path(__file__).read_bytes())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['run','protocol','output']: parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    result=audit(args.run,load(args.protocol))
    with args.output.open('x') as stream: json.dump(result,stream,indent=2,allow_nan=False);stream.write('\n')
    print(json.dumps(result['errors']))


if __name__ == '__main__': main()
