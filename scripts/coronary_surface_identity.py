#!/usr/bin/env python3
"""Resolve project surface labels by IDs against an exact solver boundary witness.

Surface coordinates never replace volume coordinates. A displaced label surface
must remain inside the disjoint half-nearest-vertex ball of each ID-selected
volume node. This corroborates identity; it does not certify surface accuracy.
The caller must first admit the volume and construct its complete boundary.
"""
import numpy as np
from scipy.spatial import cKDTree


def frozen(value):
    result = np.array(value, copy=True)
    result.flags.writeable = False
    return result


class SurfaceIdentity:
    def __init__(self, points, node_ids, boundary_faces, owner_element_ids):
        self.points, self.ids = frozen(points), frozen(node_ids)
        self.faces, self.owners = frozen(boundary_faces), frozen(owner_element_ids)
        assert self.points.ndim == 2 and self.points.shape[1] == 3
        assert 0 < len(self.points) <= 1_000_000 and np.isfinite(self.points).all()
        assert self.ids.shape == (len(self.points),) and self.ids.dtype.kind in 'iu'
        assert len(np.unique(self.ids)) == len(self.ids)
        assert self.faces.ndim == 2 and self.faces.shape[1] == 3 and self.faces.dtype.kind in 'iu'
        assert 0 < len(self.faces) <= 2_000_000
        assert np.all(self.faces >= 0) and np.all(self.faces < len(self.points))
        assert np.all(np.diff(self.faces.astype(np.int64), axis=1) > 0)
        assert len(np.unique(self.faces, axis=0)) == len(self.faces)
        assert self.owners.shape == (len(self.faces),) and self.owners.dtype.kind in 'iu'
        self.node_lookup = {int(value): i for i, value in enumerate(self.ids)}
        self.face_lookup = {tuple(map(int, face)): i for i, face in enumerate(self.faces)}
        self.bound = False
        self.tree = None

    def _topology(self, points, triangles, node_ids, owner_ids):
        assert points.ndim == 2 and points.shape[1] == 3 and np.isfinite(points).all()
        assert 0 < len(points) <= len(self.points)
        assert node_ids.shape == (len(points),) and node_ids.dtype.kind in 'iu'
        assert len(np.unique(node_ids)) == len(node_ids)
        assert triangles.ndim == 2 and triangles.shape[1] == 3 and triangles.dtype.kind in 'iu'
        assert 0 < len(triangles) <= len(self.faces)
        assert np.all(triangles >= 0) and np.all(triangles < len(points))
        assert owner_ids.shape == (len(triangles),) and owner_ids.dtype.kind in 'iu'
        mapped = np.array([self.node_lookup[int(value)] for value in node_ids], dtype=np.int64)
        selected = np.array([self.face_lookup[tuple(map(int, face))]
                             for face in np.sort(mapped[triangles], axis=1)], dtype=np.int64)
        assert len(np.unique(selected)) == len(selected)
        assert np.array_equal(self.owners[selected], owner_ids)
        return mapped, selected

    def bind_solver_boundary(self, points, triangles, node_ids, owner_ids):
        assert not self.bound
        mapped, selected = self._topology(points, triangles, node_ids, owner_ids)
        assert len(selected) == len(self.faces)
        assert np.array_equal(self.points[mapped], points)
        self.bound = True
        return {'complete_boundary_faces': len(selected), 'source_node_ids_exact': True,
                'owner_element_ids_exact': True, 'coordinates_exact': True}

    def resolve(self, points, triangles, node_ids, owner_ids):
        assert self.bound, 'exact solver boundary witness required before surface labels'
        mapped, selected = self._topology(points, triangles, node_ids, owner_ids)
        displacement = np.linalg.norm(points-self.points[mapped], axis=1)
        changed = displacement != 0
        maximum_fraction = 0.
        if np.any(changed):
            if self.tree is None:
                self.tree = cKDTree(self.points)
            distances, indices = self.tree.query(self.points[mapped[changed]], k=2, workers=4)
            assert np.array_equal(indices[:, 0], mapped[changed]) and np.all(distances[:, 1] > 0)
            spacing = distances[:, 1]
            assert np.all(2*displacement[changed] < spacing), 'surface ID coordinate corroboration failed'
            maximum_fraction = float(np.max(displacement[changed]/spacing))
        return mapped, selected, {
            'correspondence': 'exact_node_ids_face_vertices_and_owner_element_ids',
            'solver_boundary_witness_required': True,
            'coordinates_used_for_calculation': 'unchanged_admitted_volume',
            'surface_coordinates_exact': not bool(np.any(changed)),
            'surface_nodes_with_different_coordinates': int(np.count_nonzero(changed)),
            'maximum_coordinate_displacement_source': float(displacement.max()),
            'maximum_displacement_over_nearest_volume_vertex_spacing': maximum_fraction,
            'displaced_coordinates_inside_disjoint_half_spacing_balls': True,
            'surface_accuracy_certified': False,
        }
