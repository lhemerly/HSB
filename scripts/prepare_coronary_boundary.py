#!/usr/bin/env python3
"""Prepare frozen coronary geometry splits and boundary-conditioned samples.

All conditioning traces are reduced from boundary faces only. Interior labels
are kept separately. Uses exact source IDs and actual tetrahedral connectivity;
the coarse graph is a mesh-geodesic Voronoi quotient, not Euclidean proximity.
Physical scales/time interpretation remain explicitly declared and unverified.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import posixpath
import re
import shutil
import subprocess
import time
import zipfile
import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from prepare_coronary_reference import VtkReference, sha

MANIFEST = Path(__file__).with_name('coronary-boundary-assets.json')
SEED = 20261026


def member(archive, name):
    info = archive.getinfo(name)
    assert info.file_size < 1_000_000_000
    value = archive.read(info)
    assert len(value) == info.file_size
    return value


def decoder(raw):
    return VtkReference(raw, maximum_input_bytes=1_000_000_000, maximum_decoded_bytes=2_000_000_000)


def save(path, value):
    with path.open('x') as f:
        json.dump(value, f, indent=2, allow_nan=False); f.write('\n')


def prepare(item, root, acquisition, count):
    started = time.monotonic(); case = item['case']; out = root/'prepared'/case
    assert item['split'] != 'evaluation_reserved' and not out.exists()
    out.mkdir(parents=True)
    receipts = {x['kind']: x for x in acquisition['assets'] if x['case'] == case}
    for receipt in receipts.values():
        assert sha(receipt['path']) == receipt['sha256']
    with zipfile.ZipFile(receipts['result']['path']) as archive:
        candidates = [x.filename for x in archive.infolist() if x.filename.endswith('.vtu')]
        assert len(candidates) == 1, candidates
        result_member = candidates[0]; raw = member(archive, result_member)
    result_sha = hashlib.sha256(raw).hexdigest()
    # Admit geometry before decoding any pressure/velocity target arrays.
    # The temporary VTU is reconstructed from the retained source archive.
    temporary = out/'admission-input.vtu';temporary.write_bytes(raw)
    binary = Path('target/release/examples/coronary_boundary_reference')
    command=[str(binary),'admit',str(temporary),'0.01',str(out/'admission.json')]
    try:
        with (out/'admission.log').open('x') as log:
            admitted=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
    finally:
        temporary.unlink()
    assert admitted.returncode==0, ('native geometry admission rejected',case)
    admission={'command':command,'exit_code':admitted.returncode,'binary_sha256':sha(binary),
               'report_sha256':sha(out/'admission.json'),'log_sha256':sha(out/'admission.log'),
               'pressure_velocity_arrays_decoded_before_admission':False}
    result = decoder(raw)
    p, t, ids, element_ids = result.geometry()
    assert len(p) <= 600_000 and len(t) <= 4_000_000
    assert len(np.unique(element_ids)) == len(element_ids)
    names = [x.get('Name') for x in result.piece.findall('PointData/DataArray')]
    suffixes = sorted(re.fullmatch(r'velocity_(\d+)', n).group(1) for n in names if re.fullmatch(r'velocity_(\d+)', n))
    assert 3 <= len(suffixes) <= 100 and len(set(suffixes)) == len(suffixes)
    assert all('pressure_'+s in names for s in suffixes)
    steps = np.array([int(s) for s in suffixes], dtype=np.int64)
    assert np.all(np.diff(steps) == steps[1]-steps[0]) and steps[1] > steps[0]
    all_faces = np.concatenate([t[:, [j for j in range(4) if j != i]] for i in range(4)])
    owners = np.tile(np.arange(len(t)), 4); opposite = np.concatenate([t[:, i] for i in range(4)])
    all_faces.sort(axis=1)
    unique, first, incidence = np.unique(all_faces, axis=0, return_index=True, return_counts=True)
    assert np.all(incidence <= 2)
    boundary = unique[incidence == 1]; bowner = owners[first[incidence == 1]]; bopp = opposite[first[incidence == 1]]
    del all_faces, unique, first, incidence, owners, opposite
    av = np.cross(p[boundary[:, 1]]-p[boundary[:, 0]], p[boundary[:, 2]]-p[boundary[:, 0]])/2
    side = np.einsum('ij,ij->i', av, p[bopp]-p[boundary[:, 0]])
    assert np.all(side != 0); av[side > 0] *= -1
    area = np.linalg.norm(av, axis=1)
    node_lookup = {int(v): i for i, v in enumerate(ids)}
    face_lookup = {tuple(f): i for i, f in enumerate(boundary)}
    labels = np.zeros(len(boundary), dtype=np.int32); ports = []; port_nodes = []
    with zipfile.ZipFile(receipts['project']['path']) as archive:
        prefix = case+'/Meshes/'
        project = decoder(member(archive, prefix+'mesh-complete/mesh-complete.mesh.vtu'))
        pp, pc, pn, pe = project.geometry()
        point_order = np.array([node_lookup[int(v)] for v in pn])
        assert len(pp) == len(p) and np.array_equal(pp, p[point_order])
        ar, ap = np.argsort(element_ids), np.argsort(pe)
        assert np.array_equal(element_ids[ar], pe[ap])
        assert np.array_equal(np.sort(ids[t[ar]], axis=1), np.sort(pn[pc[ap]], axis=1))
        del project, pp, pc, pn, pe, point_order, ar, ap
        svpre = member(archive, prefix+item['legacy']+'.svpre').decode()
        selections = re.findall(r'^set_surface_id_vtp (\S+) (\d+)\s*$', svpre, re.M)
        assert 3 <= len(selections) <= 32
        def surface_indices(path):
            actual = posixpath.normpath(prefix+path)
            assert actual.startswith(prefix)
            surface = decoder(member(archive, actual))
            sp, sc, sn, se = surface.geometry()
            mapped = np.array([node_lookup[int(v)] for v in sn])
            assert np.array_equal(p[mapped], sp)
            selected = np.array([face_lookup[tuple(f)] for f in np.sort(mapped[sc], axis=1)])
            assert len(np.unique(selected)) == len(selected)
            assert np.array_equal(element_ids[bowner[selected]], se)
            return mapped, selected
        noslip = re.findall(r'^noslip_vtp (\S+)\s*$', svpre, re.M)
        assert len(noslip) == 1
        wall_nodes, wall_faces = surface_indices(noslip[0])
        is_wall_face = np.zeros(len(boundary), dtype=bool); is_wall_face[wall_faces] = True
        assigned_port = np.zeros(len(boundary), dtype=bool)
        for path, label in selections:
            label = int(label); name = Path(path).stem
            mapped, selected = surface_indices(path)
            # svPre permits a complete-exterior default followed by cap-specific
            # overrides. Preserve command order and certify the final partition
            # against the separately declared no-slip wall.
            if len(selected) == len(boundary):
                assert not np.any(labels)
                labels[selected] = label
                continue
            labels[selected] = label
            if np.all(is_wall_face[selected]):
                assert len(selected) == len(wall_faces)
            else:
                assert not np.any(is_wall_face[selected]) and not np.any(assigned_port[selected])
                assigned_port[selected] = True
                port_area = float(area[selected].sum())
                center = np.average(p[boundary[selected]].mean(axis=1), axis=0, weights=area[selected])
                normal = av[selected].sum(axis=0); normal /= np.linalg.norm(normal)
                ports.append({'label': label, 'name': name, 'is_inlet': name == 'inflow',
                              'area_source_squared': port_area, 'centroid_source': center.tolist(),
                              'normal': normal.tolist(), 'faces': len(selected), 'vertices': len(mapped)})
                port_nodes.append(mapped)
        assert np.all(labels != 0) and sum(x['is_inlet'] for x in ports) == 1
        assert np.array_equal(~assigned_port, is_wall_face)
        wall_labels = np.unique(labels[wall_faces]); assert len(wall_labels) == 1
        wall_label = int(wall_labels[0]); assert wall_label not in [x['label'] for x in ports]
        for name in ['LICENSE', prefix+item['legacy']+'.svpre', case+'/Simulations/Rigid/solver.inp', case+'/Simulations/Rigid/coronaryModel.txt']:
            actual = name if name in archive.namelist() else case+'/'+name
            (out/Path(name).name).write_bytes(member(archive, actual))
    solver = (out/'solver.inp').read_text()
    time_step = float(re.search(r'^Time Step Size:\s*([^\s]+)', solver, re.M).group(1))
    viscosity = float(re.search(r'^Viscosity:\s*([^\s]+)', solver, re.M).group(1))
    density = float(re.search(r'^Density:\s*([^\s]+)', solver, re.M).group(1))
    assert time_step > 0 and viscosity == 0.04 and density == 1.06
    step_interval = float((steps[1]-steps[0])*time_step)
    # Choose interior nodes only. Boundary pressure/velocity values do not enter
    # held-out error metrics as nominally predicted samples.
    is_boundary = np.zeros(len(p), dtype=bool); is_boundary[np.unique(boundary)] = True
    interior = np.flatnonzero(~is_boundary)
    assert len(interior) > count
    selected = np.sort(np.random.default_rng(SEED+int(case[:4])).choice(interior, count, replace=False))
    # Actual mesh-edge lengths form a symmetric sparse graph.
    pairs = np.concatenate([t[:, [i, j]] for i in range(4) for j in range(i+1, 4)])
    pairs.sort(axis=1); pairs = np.unique(pairs, axis=0)
    lengths = np.linalg.norm(p[pairs[:, 0]]-p[pairs[:, 1]], axis=1)
    assert np.all(lengths > 0)
    graph = sparse.csr_matrix((np.tile(lengths, 2), (np.concatenate([pairs[:, 0],pairs[:, 1]]), np.concatenate([pairs[:, 1],pairs[:, 0]]))), shape=(len(p),len(p)))
    distances, _, sources = dijkstra(graph, directed=True, indices=selected, min_only=True, return_predecessors=True)
    assert np.isfinite(distances).all() and np.all(sources >= 0)
    nearest = np.searchsorted(selected, sources); assert np.array_equal(selected[nearest], sources)
    coarse = nearest[pairs]; coarse.sort(axis=1); coarse = np.unique(coarse[coarse[:, 0] != coarse[:, 1]], axis=0)
    mesh_edges = np.concatenate([coarse, coarse[:, ::-1]])
    mesh_edges = mesh_edges[np.lexsort((mesh_edges[:, 1],mesh_edges[:, 0]))].astype(np.int64)
    port_distance = []
    for nodes in port_nodes:
        d = dijkstra(graph, directed=True, indices=nodes, min_only=True)
        assert np.isfinite(d).all(); port_distance.append(d[selected])
    port_distance = np.stack(port_distance, axis=1)
    wall_distance, _ = cKDTree(p[wall_nodes]).query(p[selected], k=1, workers=1)
    volume = np.abs(np.linalg.det(p[t[:, 1:]]-p[t[:, :1]]))/6
    assert np.all(volume > 0) and np.isfinite(volume).all()
    nodal_volume = np.zeros(len(p)); np.add.at(nodal_volume, t.ravel(), np.repeat(volume/4, 4))
    geometry = {'positions_source': p[selected], 'volume_node_ids': selected.astype(np.int64),
                'global_node_ids': ids[selected], 'mesh_edges': mesh_edges,
                'port_distance_source': port_distance, 'wall_distance_source': wall_distance,
                'nodal_volume_source_cubed': nodal_volume[selected],
                'port_area_source_squared': np.array([x['area_source_squared'] for x in ports]),
                'port_centroids_source': np.array([x['centroid_source'] for x in ports]),
                'port_normals': np.array([x['normal'] for x in ports]),
                'port_is_inlet': np.array([x['is_inlet'] for x in ports]),
                'source_steps': steps, 'source_step_interval': np.array(step_interval)}
    np.savez_compressed(out/'geometry.npz', **geometry)
    # Full topology and label correspondence are retained separately; raw full
    # snapshots remain in the checksummed source archive for reconstruction.
    np.savez_compressed(out/'mesh.npz', positions=p, cells=t, global_node_ids=ids, global_element_ids=element_ids,
                        boundary_faces=boundary, boundary_labels=labels, boundary_owner_cells=bowner)
    fields = []; traces = []; diagnostics = []
    for suffix in suffixes:
        velocity = result.array('PointData', 'velocity_'+suffix).astype(np.float64)
        pressure = result.array('PointData', 'pressure_'+suffix).astype(np.float64)
        assert velocity.shape == (len(p),3) and pressure.shape == (len(p),)
        fields.append(np.column_stack((velocity[selected],pressure[selected])))
        flux = np.einsum('ij,ij->i', velocity[boundary].mean(axis=1), av)
        face_pressure = pressure[boundary].mean(axis=1)
        values = []
        for port in ports:
            mask = labels == port['label']
            values.append([float(flux[mask].sum()), float(np.average(face_pressure[mask],weights=area[mask]))])
        traces.append(values)
        diagnostics.append({'source_step':int(suffix),'wall_peak_speed_source':float(np.linalg.norm(velocity[wall_nodes],axis=1).max()),
                            'net_boundary_flux_source':float(flux.sum()),'pressure_range_source':[float(pressure.min()),float(pressure.max())]})
    np.savez_compressed(out/'targets.npz', fields_source=np.stack(fields))
    # The conditioning file stores only allowed inlet Q and outlet P. Inlet P
    # and outlet Q remain diagnostics, never features in this experiment.
    traces = np.array(traces); inlet = int(np.flatnonzero(geometry['port_is_inlet'])[0])
    np.savez_compressed(out/'conditions.npz', inlet_outward_flow_source=traces[:,inlet,0],
                        outlet_pressure_source=np.delete(traces[:,:,1],inlet,axis=1))
    np.savez_compressed(out/'boundary_diagnostics.npz', outward_flow_source=traces[:,:,0],mean_pressure_source=traces[:,:,1])
    report = {'schema':'hemo-coronary-boundary-prepared-v1','case':case,'split':item['split'],
              'manifest_sha256':sha(MANIFEST),'source_archives':receipts,'result_member':result_member,'result_member_sha256':result_sha,
              'points':len(p),'tetrahedra':len(t),'boundary_faces':len(boundary),'sampled_interior_nodes':count,'mesh_edges':len(mesh_edges),
              'snapshots':len(suffixes),'source_step_interval':step_interval,'solver_density_source':density,'solver_viscosity_source':viscosity,
              'ports':ports,'wall_label':wall_label,'diagnostics':diagnostics,
              'sampling':'uniform deterministic interior-node sample; volume weights are sampled lumped nodal tetrahedral volumes',
              'connectivity':'mesh-geodesic Voronoi quotient of actual tetrahedral vertex adjacency; symmetric directed edges',
              'boundary_identity_and_project_result_geometry_exact':True,'interior_boundary_node_overlap':0,
              'native_geometry_admission':admission,
              'physical_units_verified':False,'timestamps_verified':False,'evaluation_case_loaded':False,
              'script_sha256':sha(__file__),'decoder_sha256':sha(Path(__file__).with_name('prepare_coronary_reference.py')),
              'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
              'output_sha256':{p.name:sha(p) for p in out.iterdir() if p.is_file()},'wall_seconds':time.monotonic()-started}
    save(out/'preparation.json',report)
    print(json.dumps({k:report[k] for k in ['case','split','points','tetrahedra','snapshots','sampled_interior_nodes','mesh_edges','wall_seconds']}),flush=True)


def main():
    global MANIFEST
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--nodes',type=int,default=2048);parser.add_argument('--case')
    parser.add_argument('--manifest',type=Path,default=MANIFEST)
    args=parser.parse_args();MANIFEST=args.manifest;assert 128 <= args.nodes <= 8192
    manifest=json.loads(MANIFEST.read_text());root=Path(manifest['output_root']);acquisition=json.loads((root/'acquisition.json').read_text())
    assert acquisition['manifest_sha256']==sha(MANIFEST) and not acquisition['evaluation_assets_acquired']
    selected=[x for x in manifest['cases'] if x['split']!='evaluation_reserved' and (args.case is None or args.case==x['case'])]
    assert selected
    saved=root/'prepare_script.py'
    if saved.exists():assert sha(saved)==sha(__file__)
    else:shutil.copyfile(__file__,saved)
    for item in selected:prepare(item,root,acquisition,args.nodes)


if __name__=='__main__':main()
