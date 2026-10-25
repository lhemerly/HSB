#!/usr/bin/env python3
"""Check tagged resection geometry, cap/terminal matching and wall clearances.

Build: cargo build --release -p hemo-intervene --no-default-features --example resection_geometry --locked
All data are synthetic and local. NumPy performs independent arithmetic.
"""
import argparse, collections, datetime, hashlib, json, resource, subprocess, time, uuid
from pathlib import Path
import numpy as np
from validate_bypass_revision import clearance
from validate_bypass_workflow import winding
from validate_resection_topology import sample, retained_intervals, graph_components, mesh_components

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def triangles(mesh):return np.array(mesh['vertices_m'])[np.array(mesh['triangles'])]
def role_key(role):
    kind,value=next(iter(role.items()))
    return kind,next(iter(value.values()))

def face_groups(mesh):
    edges=collections.defaultdict(list)
    for f,t in enumerate(mesh['triangles']):
        for a,b in zip(t,t[1:]+t[:1]):edges[min(a,b),max(a,b)].append((f,a,b))
    adjacency=[set() for _ in mesh['triangles']]
    for incident in edges.values():
        assert len(incident)==2
        a,b=incident[0][0],incident[1][0]
        adjacency[a].add(b);adjacency[b].add(a)
    return adjacency,edges

def connected(adjacency,selected):
    unseen=set(selected);groups=[]
    while unseen:
        pending=[min(unseen)];group=[]
        while pending:
            f=pending.pop()
            if f not in unseen:continue
            unseen.remove(f);group.append(f);pending.extend(adjacency[f]&unseen)
        groups.append(sorted(group))
    return groups

def check_case(case):
    before,out=case['input'],case['output'];source=before['graph'];graph=out['graph']
    lumen=out['lumen'];solid=lumen['solid'];roles=lumen['face_roles'];patches=lumen['patches']
    t=triangles(solid);positions=np.array([n['position_m'] for n in graph['nodes']])
    assert len(roles)==len(t)
    # Face provenance is checked against its declared input parent, or a newly
    # specified plane, rather than against another Rust topology result.
    source_groups=collections.defaultdict(list)
    for i,r in enumerate(before['lumen']['face_roles']):source_groups[role_key(r)].append(i)
    planes=dict(zip(out['plane_ids'],case['planes']))
    maximum_support_error=0.0
    groups=collections.defaultdict(list)
    for i,r in enumerate(roles):groups[role_key(r)].append(i)
    for (kind,id_),indices in groups.items():
        points=t[indices].reshape(-1,3)
        if kind=='CutPlane' and id_ in planes:
            p=planes[id_];n=np.array(p['normal']);origin=np.array(p['point_m'])
            error=float(np.max(np.abs((points-origin)@n)))
            normals=np.cross(t[indices,1]-t[indices,0],t[indices,2]-t[indices,0])
            assert np.all(normals@n>0)
        else:
            assert (kind,id_) in source_groups
            parent={'vertices_m':before['lumen']['solid']['vertices_m'],
                'triangles':[before['lumen']['solid']['triangles'][i] for i in source_groups[kind,id_]]}
            error=float(np.max(clearance(points,parent)))
        maximum_support_error=max(maximum_support_error,error)
    assert maximum_support_error<1e-10
    wall_ids=[i for i,r in enumerate(roles) if 'Wall' in r]
    display_ids=[i for i,r in enumerate(roles) if 'OriginalPort' not in r]
    assert np.array_equal(t[wall_ids],triangles(lumen['wall']))
    assert np.array_equal(t[display_ids],triangles(lumen['display']))
    topology=mesh_components(solid,True);display_topology=mesh_components(lumen['display'],False)
    adjacency,edges=face_groups(solid)
    expected=[]
    for key in sorted({role_key(r) if 'OriginalPort' in r else ('Cut',-1)
                       for r in roles if 'Wall' not in r}):
        selection=[i for i,r in enumerate(roles) if (role_key(r) if 'OriginalPort' in r else ('Cut',-1))==key and 'Wall' not in r]
        expected.extend(connected(adjacency,selection))
    expected=sorted(expected,key=lambda g:g[0])
    assert [p['faces'] for p in patches]==expected
    for patch in patches:
        members=set(patch['faces']);rim=[]
        for incident in edges.values():
            selected=[(a,b) for f,a,b in incident if f in members]
            if len(selected)==1:rim.append(list(selected[0]))
        assert sorted(rim)==patch['rim_edges']
        provenance={role_key(roles[f]) for f in members}
        if next(iter(provenance))[0]=='OriginalPort':
            assert len(provenance)==1 and patch['kind']=={'OriginalPort':{'boundary':next(iter(provenance))[1]}}
        else:
            assert patch['kind']=={'Cut':{'planes':sorted(id_ for kind,id_ in provenance)}}
    components,degree,cycles=graph_components(graph)
    assert components==out['components'] and len(components)==len(topology['components'])
    shell_groups=connected(adjacency,range(len(t)));shell_handles=[]
    for group in shell_groups:
        faces=np.array(solid['triangles'])[group]
        edge_set={tuple(sorted((int(a),int(b)))) for tri in faces for a,b in zip(tri,np.roll(tri,-1))}
        euler=len(set(faces.ravel()))-len(edge_set)+len(faces)
        shell_handles.append((2-euler)//2)
    branches={b['id']:b for b in graph['branches']};used_shells=set()
    for component in components:
        members=[branches[id_] for id_ in component]
        points=[(positions[a]+positions[b])/2 for branch in members for a,b in zip(branch['nodes'],branch['nodes'][1:])]
        owners=[]
        for i,faces in enumerate(shell_groups):
            shell={'vertices_m':solid['vertices_m'],'triangles':[solid['triangles'][f] for f in faces]}
            values=winding(shell,points)
            if max(abs(x-1) for x in values)<1e-8:owners.append(i)
            else:assert max(abs(x) for x in values)<1e-8
        assert len(owners)==1 and owners[0] not in used_shells;used_shells.update(owners)
        node_ids={n for b in members for n in b['nodes']}
        rank=sum(len(b['nodes'])-1 for b in members)+1-len(node_ids)
        assert rank==shell_handles[owners[0]]
    bound_nodes=set();bound_patches=set()
    for binding in out['terminals']:
        n=binding['node'];patch=patches[binding['patch']];b=branches[binding['branch_id']]
        assert n==b['nodes'][-1 if binding['at_end'] else 0] and degree[n]==1
        assert n not in bound_nodes and binding['patch'] not in bound_patches
        bound_nodes.add(n);bound_patches.add(binding['patch'])
        cap={'vertices_m':solid['vertices_m'],'triangles':[solid['triangles'][f] for f in patch['faces']]}
        assert clearance([positions[n]],cap)[0]<1e-10
        for a,b in patch['rim_edges']:
            a,b=np.array(solid['vertices_m'][a]),np.array(solid['vertices_m'][b]);d=b-a
            fraction=np.clip((positions[n]-a)@d/(d@d),0,1)
            assert np.linalg.norm(positions[n]-a-fraction*d)>1e-8
    assert bound_nodes=={i for i,d in enumerate(degree) if d==1} and bound_patches==set(range(len(patches)))
    max_position_error=0.0
    for b in source['branches']:
        expected=retained_intervals(source,b,case['planes'])
        actual=out['correspondence']['pieces'][str(b['id'])]
        assert len(actual)==len(expected)
        for p,(lo,hi) in zip(actual,expected):
            assert abs(p['source_start_s']-lo)<1e-12 and abs(p['source_end_s']-hi)<1e-12
            for s in np.linspace(0,1,25):
                a,_=sample(source,b,lo+(hi-lo)*s);z,_=sample(graph,branches[p['branch_id']],s)
                max_position_error=max(max_position_error,float(np.linalg.norm(a-z)))
    assert max_position_error<1e-12
    radius_error=float(np.max(np.abs(clearance(positions,lumen['wall'])-[n['radius_m'] for n in graph['nodes']])))
    assert radius_error<1e-12 and min(n['radius_m'] for n in graph['nodes'])>1e-6
    return {'label':case['label'],'components':len(components),'cycle_rank':cycles,'boundary_patches':len(patches),
        'cut_patch_planes':[p['kind']['Cut']['planes'] for p in patches if 'Cut' in p['kind']],
        'maximum_face_support_error_m':maximum_support_error,'maximum_ancestry_position_error_m':max_position_error,
        'maximum_wall_radius_error_m':radius_error,'closed_mesh':topology,'display_mesh':display_topology}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('docs/evidence/resection-geometry-workflow.json'))
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    binary=root/'target/release/examples/resection_geometry'
    sources=[root/'Cargo.toml',root/'Cargo.lock',*list((root/'scripts').glob('*.py'))]
    sources.extend(p for p in (root/'crates').rglob('*') if p.is_file() and
        (p.suffix in ('.rs','.wgsl','.json','.stl') or p.name=='Cargo.toml'))
    hashes={str(p.relative_to(root)):sha(p) for p in sorted(set(sources))};binary_hash=sha(binary)
    directory=root/'data/resection-geometry-validation/runs'/str(uuid.uuid4());directory.mkdir(parents=True)
    start=time.monotonic();usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    process=subprocess.run([str(binary)],cwd=root,capture_output=True,text=True,timeout=180)
    elapsed=time.monotonic()-start;after=resource.getrusage(resource.RUSAGE_CHILDREN)
    (directory/'stdout.json').write_text(process.stdout);(directory/'stderr.log').write_text(process.stderr)
    assert process.returncode==0,process.stderr
    example=json.loads(process.stdout);assert example['data_kind']=='synthetic' and not example['external_publication']
    assert [c['label'] for c in example['cases']]==['distal_resection','middle_slab',
        'bypass_middle_removed','intersecting_planes','repeated_resection','terminal_on_plane_intersection']
    checks=[check_case(c) for c in example['cases']]
    for row,expected_planes,expected_volume in zip(checks[3:],[[0,1],[2],[0,1]],[9.975e-8,8.4e-8,9.9e-8]):
        assert row['cut_patch_planes']==[expected_planes]
        assert abs(sum(c['volume_m3'] for c in row['closed_mesh']['components'])-expected_volume)<1e-18

    baseline=root/'docs/evidence/resection-topology-workflow.json';prior=json.loads(baseline.read_text())
    assert example['frozen_graft_source']==prior['example']['source']
    for old,new in zip(prior['example']['cases'],example['cases'][:3]):
        assert old['label']==new['label']
        assert old['measured_graph']['branches']==new['output']['graph']['branches']
        assert [n['position_m'] for n in old['measured_graph']['nodes']]==[n['position_m'] for n in new['output']['graph']['nodes']]
        assert max(abs(a['radius_m']-b['radius_m']) for a,b in zip(old['measured_graph']['nodes'],new['output']['graph']['nodes']))<1e-12
    assert sha(binary)==binary_hash and all(sha(root/p)==h for p,h in hashes.items())
    record={'schema':'hemo-resection-geometry-validation-v1','recorded_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'data_kind':'synthetic','external_publication':False,'source_sha256':hashes,'binary_sha256':binary_hash,
        'example':example,'independent_checks':checks,'local_run_directory':str(directory.relative_to(root)),
        'stdout_sha256':sha(directory/'stdout.json'),'stderr_sha256':sha(directory/'stderr.log'),
        'process':{'wall_seconds':elapsed,'user_cpu_seconds':after.ru_utime-usage.ru_utime,
            'system_cpu_seconds':after.ru_stime-usage.ru_stime,'peak_child_rss_bytes':after.ru_maxrss*1024},
        'frozen_baseline':{'path':str(baseline.relative_to(root)),'sha256':sha(baseline),
            'comparison':'Source surface/graph arrays match exactly. The three earlier cuts retain identical graph positions and branch arrays; wall radii match within 1e-12 m. Reused synthetic fixture, not independent patient evidence.'},
        'limitations':example['limitations']+['Independent arithmetic on six cases; not independent CFD or a general embedding proof.']}
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({'output':str(args.output),'checks':checks},indent=2))

if __name__=='__main__':main()
