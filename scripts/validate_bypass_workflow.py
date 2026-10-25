#!/usr/bin/env python3
"""Validate the release spline/CSG bypass primitive on an explicit synthetic host.

Build: cargo build --release -p hemo-intervene --no-default-features --example graft_demo --locked
Uses NumPy/Matplotlib for independent arithmetic and a scientific preview.
No clinical case, remote service or external publication.
"""
import argparse
import collections
import datetime
import hashlib
import json
from pathlib import Path
import platform
import resource
import struct
import subprocess
import time
import uuid
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def topology(mesh, closed):
    vertices = np.array(mesh['vertices_m'], dtype=np.float64)
    faces = np.array(mesh['triangles'], dtype=np.int64)
    assert np.isfinite(vertices).all() and faces.min() >= 0 and faces.max() < len(vertices)
    assert set(faces.ravel()) == set(range(len(vertices)))
    edges = collections.defaultdict(list)
    adjacency = [set() for _ in vertices]
    for face, (a, b, c) in enumerate(faces):
        for x, y in [(a, b), (b, c), (c, a)]:
            edges[min(x, y), max(x, y)].append((x, y, face))
            adjacency[x].add(y)
            adjacency[y].add(x)
    assert all(len(e) in ([2] if closed else [1, 2]) for e in edges.values())
    assert all(len(e) != 2 or e[0][:2] == e[1][:2][::-1] for e in edges.values())
    pending, seen = [0], set()
    while pending:
        v = pending.pop()
        if v in seen:
            continue
        seen.add(v)
        pending.extend(adjacency[v] - seen)
    assert len(seen) == len(vertices)
    if closed:
        shifted = vertices - vertices[0]
        volume = np.einsum('ij,ij->i', shifted[faces[:, 0]],
                           np.cross(shifted[faces[:, 1]], shifted[faces[:, 2]])).sum() / 6
    else:
        volume = None
    return {'vertices': len(vertices), 'triangles': len(faces), 'edges': len(edges),
            'euler': len(vertices) - len(edges) + len(faces),
            'boundary_edges': sum(len(e) == 1 for e in edges.values()), 'volume_m3': volume}, edges


def winding(mesh, points):
    vertices = np.array(mesh['vertices_m'])
    faces = np.array(mesh['triangles'])
    results = []
    for point in points:
        t = vertices[faces] - point
        a, b, c = t[:, 0], t[:, 1], t[:, 2]
        la, lb, lc = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1), np.linalg.norm(c, axis=1)
        dot = lambda x, y: np.einsum('ij,ij->i', x, y)
        angles = 2 * np.arctan2(dot(a, np.cross(b, c)), la*lb*lc + dot(a,b)*lc + dot(b,c)*la + dot(c,a)*lb)
        results.append(float(angles.sum()/(4*np.pi)))
    return results


def glb(path, mesh):
    data = path.read_bytes()
    assert struct.unpack_from('<4sII', data) == (b'glTF', 2, len(data))
    length, kind = struct.unpack_from('<II', data, 12)
    assert kind == 0x4E4F534A
    document = json.loads(data[20:20+length])
    offset = 20+length
    binary_length, kind = struct.unpack_from('<II', data, offset)
    assert kind == 0x004E4942
    binary = data[offset+8:offset+8+binary_length]
    primitive = document['meshes'][0]['primitives'][0]
    assert set(primitive['attributes']) == {'POSITION'}
    def accessor(index):
        item = document['accessors'][index]
        view = document['bufferViews'][item['bufferView']]
        dtype = {5126:'<f4',5125:'<u4'}[item['componentType']]
        size = {'VEC3':3,'SCALAR':1}[item['type']]
        start = view.get('byteOffset',0)+item.get('byteOffset',0)
        return np.frombuffer(binary,dtype=dtype,count=item['count']*size,offset=start).reshape(-1,size)
    positions = accessor(primitive['attributes']['POSITION'])
    indices = accessor(primitive['indices']).reshape(-1,3)
    original = np.array(mesh['vertices_m'])
    assert positions.shape == original.shape and np.array_equal(indices,np.array(mesh['triangles']))
    error = float(np.max(np.abs(positions-original)))
    assert error < 1e-8
    return {'bytes':len(data),'sha256':sha(path),'maximum_coordinate_error_m':error}


def preview(example, path):
    figure = plt.figure(figsize=(12,6), layout='constrained')
    for number, (title, mesh) in enumerate([('Original synthetic lumen',example['input']['host']),
                                          ('Spline graft after union and smoothing',example['output']['surface'])],1):
        axis = figure.add_subplot(1,2,number,projection='3d')
        vertices = np.array(mesh['vertices_m'])*1000
        faces = np.array(mesh['triangles'])
        colors = ['#608ea3']*len(faces) if number == 1 else [('#e4a24f' if s=='graft' else '#608ea3') for s in example['output']['face_support_operands']]
        surface = Poly3DCollection(vertices[faces],facecolors=colors,edgecolors='#243b45',linewidths=0.08,alpha=0.9)
        axis.add_collection3d(surface)
        axis.set(xlim=(-3,11),ylim=(-4,4),zlim=(0,40),xlabel='x (mm)',ylabel='y (mm)',zlabel='z (mm)',title=title)
        axis.set_xticks([-2,2,6,10]);axis.set_yticks([-4,0,4])
        axis.xaxis.labelpad=8;axis.yaxis.labelpad=8;axis.zaxis.labelpad=14
        axis.set_box_aspect((14,8,40));axis.view_init(elev=12,azim=-75)
    figure.suptitle('Geometry only · one bypass loop · original ports preserved',fontsize=13)
    path.parent.mkdir(parents=True,exist_ok=True)
    figure.savefig(path,dpi=180,bbox_inches='tight',pad_inches=0.25)
    plt.close(figure)


def graph_correspondence(example):
    original = {'nodes': example['input']['centerline_nodes'],
                'branches': example['input']['centerline_branches']}
    result = example['graph_topology']
    graph = result['graph']
    assert graph['nodes'][:len(original['nodes'])] == original['nodes']

    def inspect(value):
        neighbors = [set() for _ in value['nodes']]
        degree = [0] * len(neighbors)
        edges = 0
        assert len({b['id'] for b in value['branches']}) == len(value['branches'])
        for branch in value['branches']:
            assert len(branch['nodes']) >= 2 and len(set(branch['nodes'])) == len(branch['nodes'])
            for a, b in zip(branch['nodes'], branch['nodes'][1:]):
                neighbors[a].add(b); neighbors[b].add(a)
                degree[a] += 1; degree[b] += 1; edges += 1
        seen, pending = set(), [0]
        while pending:
            node = pending.pop()
            if node not in seen:
                seen.add(node); pending.extend(neighbors[node] - seen)
        assert len(seen) == len(neighbors)
        return {'nodes': len(neighbors), 'branches': len(value['branches']),
                'cycle_rank': edges - len(neighbors) + 1,
                'terminals': [i for i, d in enumerate(degree) if d == 1]}

    before, after = inspect(original), inspect(graph)
    assert after['cycle_rank'] == before['cycle_rank'] + 1
    assert after['terminals'] == before['terminals']
    old_branches = {b['id']: b for b in original['branches']}
    branches = {b['id']: b for b in graph['branches']}

    def sample(value, branch, s):
        nodes = [value['nodes'][i] for i in branch['nodes']]
        positions = np.array([n['position_m'] for n in nodes])
        radii = np.array([n['radius_m'] for n in nodes])
        lengths = np.r_[0, np.cumsum(np.linalg.norm(np.diff(positions, axis=0), axis=1))]
        assert np.all(np.diff(lengths) > 0) and np.all(radii > 0)
        distance = s * lengths[-1]
        i = min(max(int(np.searchsorted(lengths, distance)), 1), len(nodes)-1)
        t = (distance-lengths[i-1]) / (lengths[i]-lengths[i-1])
        return positions[i-1]*(1-t)+positions[i]*t, radii[i-1]*(1-t)+radii[i]*t

    pieces = result['correspondence']['pieces']
    assert set(map(int, pieces)) == set(old_branches)
    descendants, position_error, radius_error = [], 0.0, 0.0
    for source, spans in pieces.items():
        source = int(source)
        assert spans[0]['source_start_s'] == 0 and spans[-1]['source_end_s'] == 1
        assert spans[0]['branch_id'] == source
        assert all(a['source_end_s'] == b['source_start_s'] for a, b in zip(spans, spans[1:]))
        for p in spans:
            assert p['source_branch_id'] == source and p['source_start_s'] < p['source_end_s']
            descendants.append(p['branch_id'])
            for s in np.linspace(0, 1, 17):
                old_s = p['source_start_s'] + s*(p['source_end_s']-p['source_start_s'])
                a, ar = sample(original, old_branches[source], old_s)
                b, br = sample(graph, branches[p['branch_id']], s)
                position_error = max(position_error, float(np.linalg.norm(a-b)))
                radius_error = max(radius_error, float(abs(ar-br)))
    assert position_error < 1e-14 and radius_error < 1e-14
    assert len(descendants) == len(set(descendants))
    assert set(branches) == set(descendants) | {result['graft_branch_id']}
    assert result['graft_branch_id'] not in descendants
    graft = branches[result['graft_branch_id']]
    assert [graft['nodes'][0], graft['nodes'][-1]] == result['attachment_nodes']
    assert len(graft['nodes']) == len(example['output']['graft_samples'])
    assert all(np.linalg.norm(np.array(graph['nodes'][n]['position_m'])-s['position_m']) < 1e-9
               for n, s in zip(graft['nodes'], example['output']['graft_samples']))
    for port in result['port_mapping']:
        old = old_branches[port['source_branch_id']]
        assert branches[port['start_branch_id']]['nodes'][0] == old['nodes'][0]
        assert branches[port['end_branch_id']]['nodes'][-1] == old['nodes'][-1]
    interval = result['example_interval']
    expected = []
    for p in pieces[str(interval['source_branch_id'])]:
        a, b = max(interval['start_s'], p['source_start_s']), min(interval['end_s'], p['source_end_s'])
        if a < b:
            expected.append((p['branch_id'], a, b))
    assert [(m['branch_id'], m['source_start_s'], m['source_end_s']) for m in interval['mapped']] == expected
    for m in interval['mapped']:
        for old_s, new_s in [(m['source_start_s'], m['start_s']), (m['source_end_s'], m['end_s'])]:
            a, _ = sample(original, old_branches[interval['source_branch_id']], old_s)
            b, _ = sample(graph, branches[m['branch_id']], new_s)
            assert np.linalg.norm(a-b) < 1e-14
    return {'original': before, 'result': after, 'mapped_interval_pieces': len(expected),
            'maximum_host_position_error_m': position_error,
            'maximum_host_radius_error_m': radius_error,
            'radius_provenance': result['radius_provenance']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('data/bypass-validation/workflow.json'))
    parser.add_argument('--figure',type=Path,default=Path('data/bypass-validation/preview.png'))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root/'target/release/examples/graft_demo'
    assert binary.is_file(), 'build the release example first'
    sources = [root/'Cargo.toml',root/'Cargo.lock',Path(__file__).resolve()]
    for crate in (root/'crates').iterdir():
        sources.append(crate/'Cargo.toml')
        for folder in ['src','tests','examples']:
            for suffix in ['*.rs','*.wgsl','*.json','*.stl']:
                sources.extend((crate/folder).rglob(suffix))
    hashes = {str(p.relative_to(root)):sha(p) for p in sorted(set(sources))}
    binary_hash = sha(binary)
    directory = root/'data/bypass-validation/runs'/str(uuid.uuid4())
    directory.mkdir(parents=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()
    result = subprocess.run([str(binary),str(directory)],cwd=root,capture_output=True,text=True,timeout=180)
    wall = time.monotonic()-start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    (directory/'stdout.json').write_text(result.stdout)
    (directory/'stderr.log').write_text(result.stderr)
    assert result.returncode == 0, result.stderr
    example = json.loads(result.stdout)
    assert example['data_kind']=='synthetic' and not example['external_publication']
    output = example['output']
    base,_ = topology(output['closed_baseline'],True)
    closed,_ = topology(output['closed_surface'],True)
    opened,edges = topology(output['surface'],False)
    assert base['euler']==2 and closed['euler']==0 and opened['euler']==-2
    assert closed['volume_m3']>base['volume_m3']
    assert abs(closed['volume_m3']/output['bypass_volume_m3']-1)<1e-12
    assert abs(base['volume_m3']/output['baseline_volume_m3']-1)<1e-12
    for i,j in enumerate(output['boundary_mapping']):
        expected = [tuple(example['input']['host']['vertices_m'][v]) for v in example['input']['host']['boundary_loops'][i]]
        actual = [tuple(output['surface']['vertices_m'][v]) for v in output['surface']['boundary_loops'][j]]
        assert len(expected)==len(actual) and set(expected)==set(actual)
        start_index = expected.index(actual[0])
        assert all(expected[(start_index+k)%len(expected)]==v for k,v in enumerate(actual))
    seams = collections.defaultdict(set)
    for pair in edges.values():
        if len(pair)==2 and output['face_support_operands'][pair[0][2]]!=output['face_support_operands'][pair[1][2]]:
            a,b,_ = pair[0];seams[a].add(b);seams[b].add(a)
    assert set(seams)==set(output['junction_vertices']) and all(len(ns)==2 for ns in seams.values())
    unseen=set(seams);components=[]
    while unseen:
        pending=[next(iter(unseen))];component=[]
        while pending:
            v=pending.pop()
            if v in unseen:
                unseen.remove(v);component.append(v);pending.extend(seams[v])
        components.append(len(component))
    assert len(components)==2
    curve_winding = winding(output['closed_surface'],[s['position_m'] for s in output['graft_samples']])
    assert max(abs(w-1) for w in curve_winding)<1e-8
    hole_winding = winding(output['closed_surface'],[[0.004,0,0.02]])[0]
    assert abs(hole_winding)<1e-8
    exports = {name:glb(directory/name,mesh) for name,mesh in [('baseline.glb',example['input']['host']),('bypass.glb',output['surface'])]}
    correspondence = graph_correspondence(example)
    figure = args.figure if args.figure.is_absolute() else root/args.figure
    preview(example,figure)
    assert all(sha(root/p)==h for p,h in hashes.items()) and sha(binary)==binary_hash
    record = {'schema':'hemo-bypass-geometry-workflow-v1','recorded_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'data_kind':'synthetic','external_publication':False,'source_sha256':hashes,'binary_sha256':binary_hash,'example':example,
              'independent_checks':{'baseline':base,'closed_bypass':closed,'open_bypass':opened,'junction_loop_vertex_counts':components,
                  'maximum_graft_centerline_winding_error':max(abs(w-1) for w in curve_winding),'hole_winding':hole_winding,'glb':exports,
                  'graph_correspondence':correspondence},
              'local_run_directory':str(directory.relative_to(root)),'figure':{'path':str(figure.relative_to(root)),'sha256':sha(figure)},
              'raw_stdout_sha256':sha(directory/'stdout.json'),'stderr_sha256':sha(directory/'stderr.log'),
              'process':{'exit_code':result.returncode,'wall_seconds':wall,'user_cpu_seconds':after.ru_utime-before.ru_utime,'system_cpu_seconds':after.ru_stime-before.ru_stime,'maximum_resident_bytes':after.ru_maxrss*1024},
              'host':{'platform':platform.platform(),'python':platform.python_version(),'numpy':np.__version__,'matplotlib':matplotlib.__version__},
              'limitations':['Independent arithmetic/topology/export checks, not an independent boolean engine or exact-arithmetic intersection oracle.',
                  'Synthetic geometry only; no patient-based accuracy, material/branch revision integration, hemodynamic result or full sub-10 ms acceptance.']}
    target = args.output if args.output.is_absolute() else root/args.output
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({'output':str(target),'closed':closed,'junction_loop_vertex_counts':components,'operation_seconds':example['operation_seconds']},indent=2))
if __name__=='__main__':
    main()
