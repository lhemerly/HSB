#!/usr/bin/env python3
"""Independent arithmetic checks for known-path resection topology.

Build: cargo build --release -p hemo-intervene --no-default-features --example resection_demo --locked
Uses the existing synthetic bypass fixture. No clinical data or publication.
"""
import argparse
import collections
import datetime
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import time
import uuid
import numpy as np
from validate_bypass_revision import clearance
from validate_bypass_workflow import winding


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def curve(graph, branch):
    nodes = [graph['nodes'][i] for i in branch['nodes']]
    points = np.array([n['position_m'] for n in nodes])
    radii = np.array([n['radius_m'] for n in nodes])
    arcs = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    return points, radii, arcs


def sample(graph, branch, s):
    points, radii, arcs = curve(graph, branch)
    d = s * arcs[-1]
    return np.array([np.interp(d, arcs, points[:, i]) for i in range(3)]), np.interp(d, arcs, radii)


def retained_intervals(graph, branch, planes):
    # Independently split each segment at ALL plane intersections, classify
    # each interval midpoint, then merge adjacent retained spans. The Rust
    # implementation instead intersects per-segment parameter bounds.
    points, _, arcs = curve(graph, branch)
    retained = []
    for i, (a, b) in enumerate(zip(points, points[1:])):
        parameters = [0.0, 1.0]
        for plane in planes:
            normal, origin = np.array(plane['normal']), np.array(plane['point_m'])
            da, db = (a-origin) @ normal, (b-origin) @ normal
            if da != db:
                t = da/(da-db)
                if 0 < t < 1:
                    parameters.append(t)
        parameters = sorted(set(parameters))
        for lo, hi in zip(parameters, parameters[1:]):
            middle = a + (b-a)*(lo+hi)/2
            if all((middle-np.array(p['point_m'])) @ np.array(p['normal']) <= 0 for p in planes):
                start, end = (arcs[i]+(arcs[i+1]-arcs[i])*t for t in [lo, hi])
                if retained and abs(start-retained[-1][1]) < 1e-14:
                    retained[-1][1] = end
                else:
                    retained.append([start, end])
    return np.array(retained).reshape(-1, 2) / arcs[-1]


def graph_components(graph):
    neighbors = [set() for _ in graph['nodes']]
    owners = [set() for _ in graph['nodes']]
    edges = 0
    for b in graph['branches']:
        for n in b['nodes']:
            owners[n].add(b['id'])
        for a, z in zip(b['nodes'], b['nodes'][1:]):
            neighbors[a].add(z); neighbors[z].add(a); edges += 1
    seen, result = set(), []
    for start in range(len(neighbors)):
        if start in seen:
            continue
        pending, ids = [start], set()
        while pending:
            n = pending.pop()
            if n in seen:
                continue
            seen.add(n); ids.update(owners[n]); pending.extend(neighbors[n]-seen)
        result.append(sorted(ids))
    return sorted(result), [len(n) for n in neighbors], edges-len(neighbors)+len(result)


def mesh_components(mesh, closed):
    points = np.array(mesh['vertices_m']); faces = np.array(mesh['triangles'])
    assert np.isfinite(points).all() and set(faces.ravel()) == set(range(len(points)))
    edges = collections.defaultdict(list)
    neighbors = [set() for _ in faces]
    for f, (a, b, c) in enumerate(faces):
        for x, y in [(a,b), (b,c), (c,a)]:
            edges[min(x,y),max(x,y)].append((x,y,f))
    assert all(len(e) in ([2] if closed else [1,2]) for e in edges.values())
    for edge in edges.values():
        if len(edge) == 2:
            assert edge[0][:2] == edge[1][:2][::-1]
            a,b = edge[0][2], edge[1][2]
            neighbors[a].add(b); neighbors[b].add(a)
    seen, components = set(), []
    for start in range(len(faces)):
        if start in seen:
            continue
        pending, component = [start], []
        while pending:
            f = pending.pop()
            if f in seen:
                continue
            seen.add(f); component.append(f); pending.extend(neighbors[f]-seen)
        component = np.array(component)
        shifted = points-points[faces[component[0],0]]
        volume = float(np.einsum('ij,ij->i',shifted[faces[component,0]],
            np.cross(shifted[faces[component,1]],shifted[faces[component,2]])).sum()/6) if closed else None
        if closed:
            assert volume > 0
        components.append({'triangles':len(component),'volume_m3':volume})
    return {'components':components,'euler':len(points)-len(edges)+len(faces),
        'boundary_edges':sum(len(e)==1 for e in edges.values())}


def check_case(source, case):
    graph, planes = case['graph'], case['planes']
    measured = case['measured_graph']
    branches = {b['id']:b for b in graph['branches']}
    used_ids = {b['id'] for b in source['branches']}
    max_position_error = max_radius_error = 0.0
    removed = 0
    for branch in sorted(source['branches'], key=lambda b:b['id']):
        expected = retained_intervals(source, branch, planes)
        actual = case['correspondence']['pieces'][str(branch['id'])]
        assert len(actual) == len(expected)
        removed += not len(actual)
        ports = next(p for p in case['port_mapping'] if p['source_branch_id']==branch['id'])
        intervals = next(p for p in case['mapped_intervals'] if p['source_branch_id']==branch['id'])['mapped']
        overlap = []
        for i, (piece, (lo,hi)) in enumerate(zip(actual, expected)):
            assert abs(piece['source_start_s']-lo)<1e-12 and abs(piece['source_end_s']-hi)<1e-12
            wanted_id = branch['id'] if i==0 else next(n for n in range(len(used_ids)+1) if n not in used_ids)
            assert piece['branch_id']==wanted_id
            used_ids.add(wanted_id)
            for s in np.linspace(0,1,33):
                p,r = sample(source,branch,lo+(hi-lo)*s)
                q,t = sample(graph,branches[wanted_id],s)
                max_position_error=max(max_position_error,float(np.linalg.norm(p-q)))
                max_radius_error=max(max_radius_error,float(abs(r-t)))
            a,b=max(lo,0.1),min(hi,0.9)
            if a<b:
                overlap.append((wanted_id,a,b,(a-lo)/(hi-lo),(b-lo)/(hi-lo)))
        assert len(overlap)==len(intervals)
        for (id_,a,b,c,d), row in zip(overlap,intervals):
            assert row['branch_id']==id_
            assert np.max(np.abs(np.array([row['source_start_s'],row['source_end_s'],row['start_s'],row['end_s']])-[a,b,c,d]))<1e-12
        assert ports['start']==(actual[0]['branch_id'] if len(expected) and expected[0][0]==0 else None)
        assert ports['end']==(actual[-1]['branch_id'] if len(expected) and expected[-1][1]==1 else None)
    assert max_position_error<1e-12 and max_radius_error<1e-12
    components,degree,cycles=graph_components(graph)
    assert components==case['components'] and cycles==0
    assert len(components)==case['diagnostics']['components']
    assert removed==case['diagnostics']['removed_branches']
    assert len(branches)==case['diagnostics']['retained_pieces']
    assert measured['branches']==graph['branches']
    positions=np.array([n['position_m'] for n in graph['nodes']])
    assert np.array_equal(positions,np.array([n['position_m'] for n in measured['nodes']]))
    error=float(np.max(np.abs(clearance(positions,case['wall_surface'])-[n['radius_m'] for n in measured['nodes']])))
    assert error<1e-12
    full_mesh=mesh_components(case['closed_surface'],True)
    wall_mesh=mesh_components(case['wall_surface'],False)
    capped_mesh=mesh_components(case['capped_cuts_surface'],False)
    assert len(full_mesh['components'])==len(components)==case['mesh_components']
    assert full_mesh['euler']==2*len(components)
    cap_points=np.array(case['capped_cuts_surface']['vertices_m'])
    cap_faces=np.array(case['capped_cuts_surface']['triangles'])
    for terminal in case['cut_terminals']:
        node=terminal['node'];b=branches[terminal['branch_id']]
        assert b['nodes'][-1 if terminal['at_end'] else 0]==node and degree[node]==1
        on_plane=[]
        for i,p in enumerate(planes):
            normal,origin=np.array(p['normal']),np.array(p['point_m'])
            if abs((positions[node]-origin)@normal)<1e-9:
                on_plane.append(i)
                selection=np.all(np.abs((cap_points[cap_faces]-origin)@normal)<1e-9,axis=1)
                caps={'vertices_m':cap_points.tolist(),'triangles':cap_faces[selection].tolist()}
                assert len(caps['triangles']) and clearance([positions[node]],caps)[0]<1e-10
        assert on_plane==terminal['planes']
    assert len(case['cut_terminals'])==case['diagnostics']['cut_terminals']
    midpoints=[(positions[a]+positions[b])/2 for branch in graph['branches'] for a,b in zip(branch['nodes'],branch['nodes'][1:])]
    assert max(abs(x-1) for x in winding(case['closed_surface'],midpoints))<1e-8
    length=sum(curve(graph,b)[2][-1] for b in graph['branches'])
    assert abs(length-case['diagnostics']['retained_length_m'])<1e-12
    return {'label':case['label'],'graph_components':components,'cycle_rank':cycles,
        'cut_terminals':len(case['cut_terminals']),'maximum_ancestry_position_error_m':max_position_error,
        'maximum_interpolated_radius_error_m':max_radius_error,'maximum_wall_clearance_error_m':error,
        'closed_mesh':full_mesh,'wall_mesh':wall_mesh,'capped_cuts_mesh':capped_mesh}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('docs/evidence/resection-topology-workflow.json'))
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    binary=root/'target/release/examples/resection_demo'
    sources=[root/'Cargo.toml',root/'Cargo.lock',*list((root/'scripts').glob('*.py'))]
    sources.extend(p for p in (root/'crates').rglob('*') if p.is_file() and
        (p.suffix in ('.rs','.wgsl','.json','.stl') or p.name=='Cargo.toml'))
    hashes={str(p.relative_to(root)):sha(p) for p in sorted(set(sources))};binary_hash=sha(binary)
    directory=root/'data/resection-topology-validation/runs'/str(uuid.uuid4());directory.mkdir(parents=True)
    start=time.monotonic();usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    process=subprocess.run([str(binary)],cwd=root,capture_output=True,text=True,timeout=180)
    elapsed=time.monotonic()-start;after=resource.getrusage(resource.RUSAGE_CHILDREN)
    (directory/'stdout.json').write_text(process.stdout);(directory/'stderr.log').write_text(process.stderr)
    assert process.returncode==0,process.stderr
    example=json.loads(process.stdout)
    assert example['data_kind']=='synthetic' and not example['external_publication']
    checks=[check_case(example['source']['graph'],c) for c in example['cases']]
    baseline=root/'docs/evidence/bypass-topology-workflow.json'
    prior=json.loads(baseline.read_text())['example']
    assert prior['output']['surface']==example['source']['surface']
    assert prior['graph_topology']['graph']==example['source']['graph']
    assert sha(binary)==binary_hash and all(sha(root/p)==h for p,h in hashes.items())
    record={'schema':'hemo-resection-topology-validation-v1','recorded_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'data_kind':'synthetic','external_publication':False,'source_sha256':hashes,'binary_sha256':binary_hash,
        'example':example,'independent_checks':checks,'local_run_directory':str(directory.relative_to(root)),
        'stdout_sha256':sha(directory/'stdout.json'),'stderr_sha256':sha(directory/'stderr.log'),
        'process':{'wall_seconds':elapsed,'user_cpu_seconds':after.ru_utime-usage.ru_utime,
                   'system_cpu_seconds':after.ru_stime-usage.ru_stime,'peak_child_rss_bytes':after.ru_maxrss*1024},
        'frozen_baseline':{'path':str(baseline.relative_to(root)),'sha256':sha(baseline),
            'comparison':'Exact source surface and graph arrays match the preceding synthetic bypass topology workflow. Reused fixture, not an independent patient comparison.'},
        'limitations':example['limitations']+['Independent arithmetic and mesh/graph correspondence on three cuts; not independent CFD, clinical outcomes or a general cap correspondence proof.']}
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({'output':str(args.output),'independent_checks':checks},indent=2))


if __name__=='__main__':
    main()
