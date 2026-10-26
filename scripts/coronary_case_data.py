"""Validated research data interface: geometry/conditions separate from targets.

Arrays use declared SI scales, which this module does not certify. Geometry
becomes the existing response operator's input contract without changing its
frozen implementations or old datasets. No target is accepted by build_inputs.
"""
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np

SCHEMA = 'hemo-coronary-case-data-v1'
GEOMETRY_KEYS = {'positions_m', 'volume_node_ids', 'mesh_edges', 'integration_weight_m3',
                 'port_labels', 'port_positions_m', 'port_normals', 'port_area_m2',
                 'port_is_inlet', 'port_distance_m', 'port_gradient_direction',
                 'nearest_wall_vertex_distance_m', 'nearest_wall_vertex_direction',
                 'source_step_interval'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


@dataclass(frozen=True)
class Geometry:
    arrays: dict

    def __post_init__(self):
        require(set(self.arrays) == GEOMETRY_KEYS, 'geometry schema')
        a = {k: np.array(v, copy=True) for k, v in self.arrays.items()}
        n = len(a['positions_m']); ports = len(a['port_labels'])
        require(1 <= n <= 8192 and 2 <= ports <= 32, 'geometry capacity')
        shapes = {'positions_m': (n, 3), 'volume_node_ids': (n,), 'integration_weight_m3': (n,),
                  'port_labels': (ports,), 'port_positions_m': (ports, 3), 'port_normals': (ports, 3),
                  'port_area_m2': (ports,), 'port_is_inlet': (ports,), 'port_distance_m': (n, ports),
                  'port_gradient_direction': (n, ports, 3), 'nearest_wall_vertex_distance_m': (n,),
                  'nearest_wall_vertex_direction': (n, 3), 'source_step_interval': ()}
        require(all(a[k].shape == shape for k, shape in shapes.items()), 'geometry array shape')
        for k in ['volume_node_ids', 'port_labels']:
            require(a[k].dtype.kind in 'iu' and np.all(a[k] >= 0)
                    and np.all(a[k][1:] > a[k][:-1]), 'geometry ordered identifiers')
        require(a['port_is_inlet'].dtype.kind == 'b' and np.sum(a['port_is_inlet']) == 1,
                'exactly one inlet')
        for k in set(a)-{'volume_node_ids', 'port_labels', 'port_is_inlet', 'mesh_edges'}:
            require(a[k].dtype.kind == 'f' and np.isfinite(a[k]).all(), 'finite floating geometry')
        for k in ['integration_weight_m3', 'port_area_m2', 'port_distance_m',
                  'nearest_wall_vertex_distance_m', 'source_step_interval']:
            require(np.all(a[k] > 0), 'positive geometry scalar')
        for k in ['port_normals', 'nearest_wall_vertex_direction']:
            require(np.allclose(np.linalg.norm(a[k], axis=-1), 1, rtol=0, atol=1e-10),
                    'unit geometric direction')
        magnitude = np.linalg.norm(a['port_gradient_direction'], axis=-1)
        require(np.all((magnitude == 0) | (np.abs(magnitude-1) < 1e-10)), 'gradient direction norm')
        edges = a['mesh_edges']
        require(edges.ndim == 2 and edges.shape[1] == 2 and len(edges) <= 1_000_000
                and edges.dtype.kind in 'iu' and np.all(edges >= 0) and np.all(edges < n), 'mesh edges')
        keys = edges[:, 0].astype(np.int64)*n+edges[:, 1]
        require(np.all(edges[:, 0] != edges[:, 1]) and np.all(keys[1:] > keys[:-1])
                and np.array_equal(keys, np.sort(edges[:, 1].astype(np.int64)*n+edges[:, 0])),
                'symmetric unique sorted mesh edges')
        for value in a.values():
            value.flags.writeable = False
        # The mapping is private through a read-only view, as are the copied arrays.
        from types import MappingProxyType
        object.__setattr__(self, 'arrays', MappingProxyType(a))


def build_inputs(geometry, conditions, case_id, split='train'):
    require(isinstance(geometry, Geometry), 'validated geometry required')
    require(split in ['train', 'validation'] and isinstance(case_id, str) and 0 < len(case_id) <= 80,
            'case provenance')
    require(set(conditions) == {'inlet_outward_flow_m3_s', 'outlet_pressure_pa',
                                'outlet_labels', 'source_steps'}, 'condition schema')
    a = geometry.arrays
    inlet = int(np.flatnonzero(a['port_is_inlet'])[0]); outlets = np.flatnonzero(~a['port_is_inlet'])
    pressure = np.array(conditions['outlet_pressure_pa'], dtype=np.float64, copy=True)
    flow = np.array(conditions['inlet_outward_flow_m3_s'], dtype=np.float64, copy=True)
    steps = np.array(conditions['source_steps'], copy=True)
    require(steps.ndim == 1 and 3 <= len(steps) <= 4096 and steps.dtype.kind in 'iu'
            and np.all(steps >= 0) and np.all(steps[1:] > steps[:-1])
            and np.all(np.diff(steps) == steps[1]-steps[0]), 'regular source steps')
    require(flow.shape == (len(steps),) and pressure.shape == (len(steps), len(outlets))
            and np.isfinite(flow).all() and np.isfinite(pressure).all(), 'condition shape or range')
    require(np.array_equal(conditions['outlet_labels'], a['port_labels'][outlets]), 'condition port identity')
    axial = -a['port_normals'][inlet]; axial = axial/np.linalg.norm(axial)
    displacement = a['port_positions_m'][outlets]-a['port_positions_m'][inlet]
    transverse = displacement-(displacement@axial)[:, None]*axial
    chosen = transverse[int(np.argmax(np.linalg.norm(transverse, axis=1)*a['port_area_m2'][outlets]))]
    require(np.linalg.norm(chosen) > 1e-12, 'degenerate geometric frame')
    secondary = chosen/np.linalg.norm(chosen)
    basis = np.column_stack([axial, secondary, np.cross(axial, secondary)])
    require(np.allclose(basis.T@basis, np.eye(3), rtol=0, atol=1e-12)
            and np.linalg.det(basis) > 0, 'geometric frame')
    distance = a['port_distance_m'][:, outlets]
    blend = (distance.min(axis=1, keepdims=True)/distance)**2
    blend /= blend.sum(axis=1, keepdims=True)
    reference = np.average(pressure, axis=1, weights=a['port_area_m2'][outlets])
    # Convert only at the existing research operator's legacy source-unit boundary.
    g = {'positions_source': a['positions_m']/.01, 'volume_node_ids': a['volume_node_ids'],
         'mesh_edges': a['mesh_edges'], 'port_distance_source': a['port_distance_m']/.01,
         'wall_distance_source': a['nearest_wall_vertex_distance_m']/.01,
         'nodal_volume_source_cubed': a['integration_weight_m3']/1e-6,
         'port_area_source_squared': a['port_area_m2']/1e-4,
         'port_centroids_source': a['port_positions_m']@basis/.01,
         'port_normals': a['port_normals']@basis, 'port_is_inlet': a['port_is_inlet'],
         'source_steps': steps, 'source_step_interval': float(a['source_step_interval'])}
    return {'case': case_id, 'split': split, 'geometry': g, 'basis': basis, 'frame': 'inlet_outlet',
            'positions': a['positions_m']@basis, 'inlet': inlet, 'outlets': outlets,
            'area': a['port_area_m2'].copy(), 'outlet_pressure': pressure,
            'speed': -flow/a['port_area_m2'][inlet], 'p_ref': reference, 'p_base': pressure@blend.T,
            'weights': a['integration_weight_m3']/a['integration_weight_m3'].sum(),
            'directions': np.concatenate([a['port_gradient_direction'][:, inlet]@basis,
                                         a['nearest_wall_vertex_direction']@basis], axis=1),
            'port_directions': a['port_gradient_direction']@basis,
            'frames': list(range(2, len(steps))), 'source_sha256': {},
            'physical_units_verified': False, 'timestamps_verified': False}


def attach_targets(case, fields, source_steps, volume_node_ids, regional_weights, region_names, selection_sha256):
    require(case['split'] == 'train', 'training target attachment only')
    fields = np.array(fields, dtype=np.float64, copy=True)
    n, times = len(case['positions']), len(case['geometry']['source_steps'])
    require(fields.shape == (times, n, 4) and np.isfinite(fields).all(), 'target shape or range')
    require(np.array_equal(source_steps, case['geometry']['source_steps'])
            and np.array_equal(volume_node_ids, case['geometry']['volume_node_ids']), 'target identity')
    weights = np.array(regional_weights, dtype=np.float64, copy=True)
    require(1 <= len(region_names) <= 31 and len(set(region_names)) == len(region_names)
            and all(isinstance(name, str) and 0 < len(name) <= 100 for name in region_names)
            and weights.shape == (len(region_names), n)
            and np.isfinite(weights).all() and np.all(weights >= 0)
            and np.all(weights.sum(axis=1) > 0), 'regional weight contract')
    result = dict(case)
    result['source_truth'] = fields.copy()
    fields[:, :, :3] = fields[:, :, :3]@case['basis']
    result['truth'] = fields
    result['regions'] = [{'name': name, 'weights': row/row.sum(), 'selection_sha256': selection_sha256}
                         for name, row in zip(region_names, weights, strict=True)]
    return result


def load_case(directory, *, with_training_targets=False):
    directory = Path(directory)
    record = json.loads((directory/'preparation.json').read_text())
    require(record['schema'] == SCHEMA and record['split'] == 'train'
            and record['source_units_status'] == 'declared_unverified', 'case package schema')
    names = ['geometry.npz', 'conditions.npz']
    if with_training_targets:
        names += ['targets.npz', 'regions.npz']
    arrays, hashes = {}, {}
    for name in names:
        hashes[name] = sha(directory/name)
        require(hashes[name] == record['output_sha256'][name], 'case artifact digest')
        with np.load(directory/name, allow_pickle=False) as data:
            arrays[name] = {key: data[key] for key in data.files}
    result = build_inputs(Geometry(arrays['geometry.npz']), arrays['conditions.npz'], record['case'])
    if with_training_targets:
        t, r = arrays['targets.npz'], arrays['regions.npz']
        require(set(t) == {'fields_declared_si', 'source_steps', 'volume_node_ids'}
                and set(r) == {'weights', 'names', 'volume_node_ids'}
                and np.array_equal(r['volume_node_ids'], t['volume_node_ids']), 'target/region schema')
        result = attach_targets(result, t['fields_declared_si'], t['source_steps'], t['volume_node_ids'],
                                r['weights'], r['names'].tolist(), hashes['regions.npz'])
    result['source_sha256'] = hashes | {'preparation.json': sha(directory/'preparation.json')}
    return result
