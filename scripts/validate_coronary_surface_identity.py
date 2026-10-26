#!/usr/bin/env python3
"""Authored topology, exact-witness and displaced-coordinate identity checks."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from coronary_surface_identity import SurfaceIdentity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=False)
    points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 0., -1.]])
    ids = np.array([10, 20, 30, 40, 50])
    faces = np.array([[0, 1, 3], [0, 1, 4], [0, 2, 3], [0, 2, 4], [1, 2, 3], [1, 2, 4]])
    owners = np.array([11, 22, 11, 22, 11, 22])
    checks = []

    def reject(name, call):
        try:
            call()
        except (AssertionError, KeyError):
            checks.append(name)
        else:
            raise AssertionError('accepted invalid surface identity: '+name)

    def create():
        return SurfaceIdentity(points, ids, faces, owners)

    reader = create()
    reject('labels_before_solver_witness', lambda: reader.resolve(points, faces, ids, owners))
    perturbed = points.copy(); perturbed[0, 0] += 1e-5
    reject('inexact_solver_coordinates', lambda: create().bind_solver_boundary(perturbed, faces, ids, owners))
    reject('incomplete_solver_faces', lambda: create().bind_solver_boundary(points, faces[:-1], ids, owners[:-1]))
    duplicated = faces.copy(); duplicated[-1] = duplicated[0]
    reject('duplicate_solver_faces', lambda: create().bind_solver_boundary(points, duplicated, ids, owners))
    wrong_owners = owners.copy(); wrong_owners[0] = 22
    reject('wrong_solver_owner', lambda: create().bind_solver_boundary(points, faces, ids, wrong_owners))
    witness = reader.bind_solver_boundary(points, faces[::-1, ::-1], ids, owners[::-1])
    assert witness['complete_boundary_faces'] == 6 and witness['coordinates_exact']
    checks.append('complete_reordered_solver_witness')
    reject('repeated_solver_binding', lambda: reader.bind_solver_boundary(points, faces, ids, owners))
    mapped, selected, report = reader.resolve(points, faces, ids, owners)
    np.testing.assert_array_equal(mapped, np.arange(5)); np.testing.assert_array_equal(selected, np.arange(6))
    assert report['surface_coordinates_exact']; checks.append('exact_surface_identity')
    mapped, selected, report = reader.resolve(perturbed, faces[::-1, ::-1], ids, owners[::-1])
    np.testing.assert_array_equal(mapped, np.arange(5)); np.testing.assert_array_equal(selected, np.arange(6)[::-1])
    np.testing.assert_array_equal(reader.points, points)
    assert not report['surface_coordinates_exact'] and report['surface_nodes_with_different_coordinates'] == 1
    assert report['maximum_displacement_over_nearest_volume_vertex_spacing'] == 1e-5
    checks.append('displaced_label_coordinates_never_replace_volume')
    for label, amount in [('at_half_spacing', .5), ('past_half_spacing', .5001), ('far_from_volume', -1000.)]:
        altered = points.copy(); altered[0, 0] = amount
        reject(label, lambda altered=altered: reader.resolve(altered, faces, ids, owners))
    bad_ids = ids.copy(); bad_ids[0] = 999
    reject('unknown_node_id', lambda: reader.resolve(points, faces, bad_ids, owners))
    bad_ids = ids.copy(); bad_ids[0] = bad_ids[1]
    reject('duplicate_node_ids', lambda: reader.resolve(points, faces, bad_ids, owners))
    interior_face = faces.copy(); interior_face[0] = [0, 1, 2]
    reject('interior_face_not_in_boundary', lambda: reader.resolve(points, interior_face, ids, owners))
    reject('wrong_surface_owner', lambda: reader.resolve(points, faces, ids, wrong_owners))
    altered = points.copy(); altered[0, 0] = np.nan
    reject('nonfinite_coordinates', lambda: reader.resolve(altered, faces, ids, owners))
    saved = points.copy(); independent = create(); points[0, 0] = 99
    np.testing.assert_array_equal(independent.points, saved); points[:] = saved
    assert not independent.points.flags.writeable; checks.append('immutable_volume_snapshot')
    record = {'passed': True, 'checks': checks, 'sources_sha256': {
        str(p): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in [Path(__file__), Path(__file__).with_name('coronary_surface_identity.py')]},
        'scientific_acceptance': False}
    (out/'checks.json').write_text(json.dumps(record, indent=2)+'\n')
    print(json.dumps({'passed': True, 'checks': len(checks)}))


if __name__ == '__main__':
    main()
