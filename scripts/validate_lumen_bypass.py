#!/usr/bin/env python3
"""Check native tagged-lumen bypass geometry on three synthetic cases.

Build: cargo build --release -p hemo-intervene --example lumen_bypass --no-default-features --locked
No clinical data or publication. NumPy performs independent geometry arithmetic.
"""
import argparse,datetime,hashlib,json,resource,subprocess,time,uuid
from pathlib import Path
import numpy as np
from validate_bypass_revision import clearance
from validate_bypass_workflow import winding
from validate_resection_topology import graph_components,mesh_components,sample
from validate_resection_geometry import face_groups,connected,role_key

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def mesh(lumen):return {'vertices_m':lumen['solid']['vertices'],'triangles':lumen['solid']['triangles']}
def patches(lumen):
    m=mesh(lumen);roles=lumen['face_roles'];adjacency,edges=face_groups(m)
    keys={role_key(r) if 'OriginalPort' in r else ('Cut',-1) for r in roles if 'Wall' not in r}
    groups=[]
    for key in sorted(keys):
        ids=[i for i,r in enumerate(roles) if 'Wall' not in r and (role_key(r) if 'OriginalPort' in r else ('Cut',-1))==key]
        groups.extend(connected(adjacency,ids))
    groups.sort(key=lambda g:g[0])
    if 'patches' in lumen: assert groups==[p['faces'] for p in lumen['patches']]
    result=[];points=np.array(m['vertices_m']);triangles=points[np.array(m['triangles'])]
    for g in groups:
        members=set(g);rim=[]
        for incident in edges.values():
            selected=[(a,b) for f,a,b in incident if f in members]
            if len(selected)==1:rim.append(selected[0])
        coordinates={tuple(sorted((tuple(points[a]),tuple(points[b])))) for a,b in rim}
        by_role={}
        for key in {role_key(roles[i]) for i in g}:
            t=triangles[[i for i in g if role_key(roles[i])==key]]
            by_role[key]=float(np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2)
        result.append((coordinates,by_role))
    return result

def verify(case):
    before,after=case['before'],case['after'];old,new=before['lumen'],after['lumen'];a,b=mesh(old),mesh(new)
    topology_a,topology_b=mesh_components(a,True),mesh_components(b,True)
    old_components,old_degree,old_cycles=graph_components(before['graph']);new_components,new_degree,new_cycles=graph_components(after['graph'])
    join=case['joins_components'];assert len(new_components)==len(old_components)-int(join)
    assert new_cycles==old_cycles+int(not join)
    assert len(topology_a['components'])==len(old_components) and len(topology_b['components'])==len(new_components)
    assert topology_b['euler']==topology_a['euler']-2
    graph=after['graph'];old_graph=before['graph'];nodes=np.array([n['position_m'] for n in graph['nodes']])
    assert np.array_equal(nodes[:len(old_graph['nodes'])],np.array([n['position_m'] for n in old_graph['nodes']]))
    assert {i for i,d in enumerate(old_degree) if d==1}=={i for i,d in enumerate(new_degree) if d==1}
    roles=new['face_roles'];wall={'vertices_m':b['vertices_m'],'triangles':[t for t,r in zip(b['triangles'],roles) if 'Wall' in r]}
    error=float(np.max(np.abs(clearance(nodes,wall)-[n['radius_m'] for n in graph['nodes']])))
    assert error<1e-12
    # Interior points have unit winding; cap terminals are tested against the
    # original boundary geometry below instead of a surface-side convention.
    interior=nodes[[i for i,d in enumerate(new_degree) if d!=1]]
    winds=winding(b,interior);assert np.all(np.abs(winds)>0.999999)
    old_patches,new_patches=patches(old),patches(new);mapping=case['boundaries']['patch_mapping']
    assert sorted(mapping)==list(range(len(new_patches))) and len(mapping)==len(old_patches)
    cap_area_error=0.0
    for i,j in enumerate(mapping):
        oa,ob=old_patches[i],new_patches[j]
        assert oa[0]==ob[0] and set(oa[1])==set(ob[1])
        if 'patches' in old and 'patches' in new: assert old['patches'][i]['kind']==new['patches'][j]['kind']
        cap_area_error=max(cap_area_error,max(abs(oa[1][k]-ob[1][k]) for k in oa[1]))
    assert cap_area_error<1e-16
    def cap_vertices(l):
        m=mesh(l);return {tuple(m['vertices_m'][i]) for t,r in zip(m['triangles'],l['face_roles']) if 'Wall' not in r for i in t}
    assert cap_vertices(old)==cap_vertices(new)
    # Source intervals independently reproduce every retained host path.
    by_id={v['id']:v for v in graph['branches']};position_error=0.0
    for branch in old_graph['branches']:
        pieces=case['correspondence']['pieces'][str(branch['id'])]
        assert pieces[0]['source_start_s']==0 and pieces[-1]['source_end_s']==1
        assert all(a['source_end_s']==b['source_start_s'] for a,b in zip(pieces,pieces[1:]))
        for piece in pieces:
            for s in np.linspace(0,1,17):
                p,_=sample(old_graph,branch,piece['source_start_s']+(piece['source_end_s']-piece['source_start_s'])*s)
                q,_=sample(graph,by_id[piece['branch_id']],s);position_error=max(position_error,float(np.linalg.norm(p-q)))
    assert position_error<1e-12
    assert case['smoothing']['moved_vertices']>0 and case['smoothing']['maximum_displacement_m']<=1e-4
    return dict(name=case['name'],input_components=len(old_components),output_components=len(new_components),cycle_rank=new_cycles,
        cap_patches=len(new_patches),exact_cap_vertices=len(cap_vertices(old)),maximum_cap_area_error_m2=cap_area_error,
        maximum_wall_radius_error_m=error,maximum_host_position_error_m=position_error,geometry_seconds=case['geometry_seconds'])

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,default=Path('docs/evidence/lumen-bypass-workflow.json'));args=parser.parse_args()
    root=Path(__file__).resolve().parents[1];binary=root/'target/release/examples/lumen_bypass'
    paths=[root/'Cargo.toml',root/'Cargo.lock',*list((root/'scripts').glob('*.py'))]
    paths.extend(p for p in (root/'crates').rglob('*') if p.is_file() and (p.suffix in ('.rs','.wgsl','.json','.stl') or p.name=='Cargo.toml'))
    hashes={str(p.relative_to(root)):sha(p) for p in sorted(set(paths))};binary_hash=sha(binary)
    directory=root/'data/lumen-bypass-validation/runs'/str(uuid.uuid4());directory.mkdir(parents=True)
    before=resource.getrusage(resource.RUSAGE_CHILDREN);started=time.monotonic()
    process=subprocess.run([str(binary)],cwd=root,capture_output=True,text=True,timeout=180)
    elapsed=time.monotonic()-started;after=resource.getrusage(resource.RUSAGE_CHILDREN)
    (directory/'stdout.json').write_text(process.stdout);(directory/'stderr.log').write_text(process.stderr)
    assert process.returncode==0,process.stderr
    example=json.loads(process.stdout);assert example['data_kind']=='synthetic' and example['external_publication'] is False
    checks=[verify(c) for c in example['cases']]
    assert all(sha(root/p)==h for p,h in hashes.items()) and sha(binary)==binary_hash
    record=dict(schema='hemo-lumen-bypass-validation-v1',recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),source_sha256=hashes,binary_sha256=binary_hash,
        example=example,independent_checks=checks,local_run_directory=str(directory.relative_to(root)),stdout_sha256=sha(directory/'stdout.json'),stderr_sha256=sha(directory/'stderr.log'),
        process=dict(wall_seconds=elapsed,user_cpu_seconds=after.ru_utime-before.ru_utime,system_cpu_seconds=after.ru_stime-before.ru_stime,peak_rss_bytes=after.ru_maxrss*1024),
        limitations=['Synthetic geometry and known-path graph validation, not patient or independent CFD evidence.',
            'This geometry-only workflow does not exercise revision, flow or transport integration. No external publication.',
            'The pinned boolean backend can produce unresolved edge contacts; the existing 1 nm embedding guard rejects them without input mutation.',
            'Geometry timings exclude graph attachment/refit; no new latency guarantee or change to the accepted ordinary bypass baseline.'])
    output=args.output if args.output.is_absolute() else root/args.output;output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(checks,indent=2));print('Saved',output)
if __name__=='__main__':main()
