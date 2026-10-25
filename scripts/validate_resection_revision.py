#!/usr/bin/env python3
"""Check synthetic native resection revisions, flow and local case publication.

Build: cargo build --release -p hemo-lifecycle --example resection_workflow --locked
NumPy checks geometry, ancestry, conservation and retained-value rounding.
"""
import argparse, datetime, hashlib, json, subprocess, time, uuid
from pathlib import Path
import numpy as np
from validate_bypass_revision import clearance, profile, quantize
from validate_resection_topology import graph_components, retained_intervals, sample
from validate_lumen_bypass import verify as verify_bypass_geometry

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verify(example, directory, baseline):
    assert example['data_kind']=='synthetic' and not example['external_publication']
    before,after=example['before'],example['after']
    for field in ['surface','graph']:
        assert before[field]==baseline['after'][field],field
        assert before[field]==example['restored'][field]
    assert before['conditions']==example['restored']['conditions']
    assert before['terminals']==example['restored']['terminals']
    assert after==example['selected']
    cut=example.get('after_resection',after)
    assert cut['parent']==before['id'] and cut['root']==before['root']
    final=after
    after=example.get('after_resection',after)
    source,graph=before['graph'],after['graph']
    branches=sorted(graph['branches'],key=lambda b:b['id']);by_id={b['id']:b for b in branches}
    ids={b['id']:i for i,b in enumerate(branches)}
    last=after['history'][-1];d=last['resection'];planes=last['action']['Resection']['planes']
    assert last['applied_interval'] is None
    components,degree,cycles=graph_components(graph)
    assert components==d['components'] and cycles==0
    correspondence=d['branch_correspondence']['pieces'];position_error=0.0
    for branch in source['branches']:
        expected=retained_intervals(source,branch,planes);actual=correspondence[str(branch['id'])]
        assert len(actual)==len(expected)
        for piece,(lo,hi) in zip(actual,expected):
            assert abs(piece['source_start_s']-lo)<1e-12 and abs(piece['source_end_s']-hi)<1e-12
            for s in np.linspace(0,1,25):
                a,_=sample(source,branch,lo+(hi-lo)*s);b,_=sample(graph,by_id[piece['branch_id']],s)
                position_error=max(position_error,float(np.linalg.norm(a-b)))
    assert position_error<1e-12
    solid=after['lumen']['solid'];roles=after['lumen']['face_roles']
    wall={'vertices_m':solid['vertices'],'triangles':[t for t,r in zip(solid['triangles'],roles) if 'Wall' in r]}
    radius_error=float(np.max(np.abs(clearance([n['position_m'] for n in graph['nodes']],wall)-[n['radius_m'] for n in graph['nodes']])))
    assert radius_error<1e-12
    original={t['id']:t for t in before['terminals']};surviving={t['id']:t for t in after['terminals']}
    conditions={(p['branch_id'],p['at_end']):p for p in after['conditions']}
    previous={(p['branch_id'],p['at_end']):p for p in before['conditions']}
    terminal_nodes=set()
    for terminal in after['terminals']:
        b=by_id[terminal['branch_id']];n=b['nodes'][-1 if terminal['at_end'] else 0]
        assert degree[n]==1 and n not in terminal_nodes
        terminal_nodes.add(n);condition=conditions[terminal['branch_id'],terminal['at_end']]
        if terminal['sealed']:
            assert condition['closed'] and terminal['id'] not in original
        else:
            old=original[terminal['id']]
            assert terminal['at_end']==old['at_end']
            assert condition['condition']==previous[old['branch_id'],old['at_end']]['condition']
    assert terminal_nodes=={i for i,d in enumerate(degree) if d==1}
    for old in original.values():
        pieces=correspondence[str(old['branch_id'])]
        retained=next((p for p in pieces if p['source_end_s' if old['at_end'] else 'source_start_s']==(1 if old['at_end'] else 0)),None)
        assert (old['id'] in surviving)==(retained is not None)
        if retained:assert surviving[old['id']]['branch_id']==retained['branch_id']
    # Each old material/history interval is intersected with retained ancestry.
    for old,current in zip(before['history'],after['history']):
        expected=[]
        for location in old['locations']:
            interval=location['interval']
            for p in correspondence[str(interval['branch_id'])]:
                lo=max(interval['start_s'],p['source_start_s']);hi=min(interval['end_s'],p['source_end_s'])
                if lo<hi:
                    length=p['source_end_s']-p['source_start_s']
                    expected.append((p['branch_id'],(lo-p['source_start_s'])/length,(hi-p['source_start_s'])/length))
        actual=[(l['interval']['branch_id'],l['interval']['start_s'],l['interval']['end_s']) for l in current['locations']]
        assert len(expected)==len(actual)
        assert np.allclose(np.array(expected).reshape(-1,3),np.array(actual).reshape(-1,3),rtol=0,atol=1e-12)
    expansion_checks=[]
    for stage in example.get('expansion_stages',[]):
        assert stage['parent']==after['id'] and stage['root']==after['root']
        assert stage['terminals']==after['terminals'] and stage['conditions']==after['conditions']
        a,b=after['lumen'],stage['lumen']
        assert a['face_roles']==b['face_roles'] and a['solid']['triangles']==b['solid']['triangles']
        fixed={v for t,r in zip(a['solid']['triangles'],a['face_roles']) if 'Wall' not in r for v in t}
        assert all(a['solid']['vertices'][i]==b['solid']['vertices'][i] for i in fixed)
        old,new=after['graph'],stage['graph'];old_by={v['id']:v for v in old['branches']};new_by={v['id']:v for v in new['branches']}
        assert set(old_by)==set(new_by)
        for id_,branch in old_by.items():
            for end in [0,-1]:assert old['nodes'][branch['nodes'][end]]['position_m']==new['nodes'][new_by[id_]['nodes'][end]]['position_m']
        assert graph_components(old)[0]==graph_components(new)[0]
        wall={'vertices_m':b['solid']['vertices'],'triangles':[t for t,r in zip(b['solid']['triangles'],b['face_roles']) if 'Wall' in r]}
        error=float(np.max(np.abs(clearance([n['position_m'] for n in new['nodes']],wall)-[n['radius_m'] for n in new['nodes']])))
        assert error<1e-12
        last=stage['history'][-1];assert last['deformation']['moved_vertices']>0 and last['centerline_refresh']['topology']['extraction']['voronoi_edges']>0
        action=next(iter(last['action']));branch_id=last['applied_interval']['branch_id']
        increase=profile(new,new_by[branch_id],0.5)[1]-profile(old,old_by[branch_id],0.5)[1]
        assert increase>1e-5,(action,increase)
        expansion_checks.append(dict(action=action,maximum_wall_radius_error_m=error,fixed_vertices=len(fixed),midpoint_radius_increase_m=increase,
            deformation=last['deformation'],refresh=last['centerline_refresh']))
        after=stage
    bypass_checks=[]
    for stage in example.get('bypass_stages',[]):
        assert stage['parent']==after['id'] and stage['root']==after['root']
        d=stage['history'][-1]['bypass'];tagged=d['tagged']
        geometry_case=dict(name=example['mode'],before=after,after=stage,
            joins_components=tagged['joins_components'],boundaries=tagged['boundaries'],
            correspondence=d['branch_correspondence'],smoothing=d['smoothing'],geometry_seconds=d['elapsed_seconds'])
        check=verify_bypass_geometry(geometry_case)
        check['revision_bypass_seconds']=check.pop('geometry_seconds')
        old={t['id']:t for t in after['terminals']};new={t['id']:t for t in stage['terminals']}
        assert set(old)==set(new)
        old_laws={(t['branch_id'],t['at_end']):t for t in after['conditions']}
        new_laws={(t['branch_id'],t['at_end']):t for t in stage['conditions']}
        for id_,t in old.items():
            n=new[id_];assert t['sealed']==n['sealed'] and t['at_end']==n['at_end']
            assert old_laws[t['branch_id'],t['at_end']]['condition']==new_laws[n['branch_id'],n['at_end']]['condition']
        # Every prior action's retained location is split with its branch.
        for prior,current in zip(after['history'],stage['history'][:-1]):
            expected=[]
            for loc in prior['locations']:
                interval=loc['interval']
                for piece in d['branch_correspondence']['pieces'][str(interval['branch_id'])]:
                    lo=max(interval['start_s'],piece['source_start_s']);hi=min(interval['end_s'],piece['source_end_s'])
                    if lo<hi:
                        width=piece['source_end_s']-piece['source_start_s']
                        expected.append((piece['branch_id'],(lo-piece['source_start_s'])/width,(hi-piece['source_start_s'])/width))
            actual=[(x['interval']['branch_id'],x['interval']['start_s'],x['interval']['end_s']) for x in current['locations']]
            assert np.allclose(np.array(expected).reshape(-1,3),np.array(actual).reshape(-1,3),rtol=0,atol=1e-12)
        bypass_checks.append(check);after=stage
    components,_,_=graph_components(after['graph'])
    conditions={(p['branch_id'],p['at_end']):p for p in after['conditions']}
    assert after==final
    graph=after['graph'];branches=sorted(graph['branches'],key=lambda b:b['id']);by_id={b['id']:b for b in branches};ids={b['id']:i for i,b in enumerate(branches)}
    run=example['run'];assert run['anatomy_revision']==after['id'] and run['accepted_steps']>0
    residual=run['final_stored_volume_m3']-after['initial_stored_volume_m3']-run['external_volume_in_m3']+run['distal_volume_out_m3']
    assert abs(residual)<1e-17 and abs(residual-run['volume_balance_error_m3'])<1e-17
    if example['mode']=='middle':
        assert len(components)==(1 if bypass_checks else 2) and len(conditions)==4 and all(p['closed'] for p in conditions.values())
        assert run['external_volume_in_m3']==0 and run['distal_volume_out_m3']==0
        assert abs(run['final_stored_volume_m3']-after['initial_stored_volume_m3'])<1e-18
    else:
        assert len(components)==1 and run['external_volume_in_m3']>0
    case,receipt=example['case'],example['receipt'];path=directory/'retained/dataset'/f"{receipt['case_id']}.json"
    stored=path.read_bytes();assert json.loads(stored)==case and sha(path)==receipt['sha256'] and len(stored)==receipt['bytes']
    assert len(case['vessels'])==len(branches) and len(case['simulations'])==1
    junctions={}
    for i,b in enumerate(branches):
        vessel=case['vessels'][i];length,_=profile(graph,b,0)
        assert vessel['length_mm']==quantize(length*1000,2,2,500)
        assert vessel['radius_profile_um']==[quantize(profile(graph,b,s)[1]*1e6,250,250,30000) for s in np.linspace(0,1,16)]
        for key,node in [('start_junction',b['nodes'][0]),('end_junction',b['nodes'][-1])]:
            junctions.setdefault(node,len(junctions));assert vessel[key]==junctions[node]
    annotations=[]
    for h in after['history']:
        kind={'BypassGraft':'bypass_graft','Stent':'stent','Resection':'resection','Angioplasty':'angioplasty'}[next(iter(h['action']))]
        for l in h['locations']:
            v=l['interval'];annotations.append((kind,ids[v['branch_id']],quantize(v['start_s']*100,5,0,100),quantize(v['end_s']*100,5,0,100)))
    assert [(a['kind'],a['branch_index'],a['start_percent'],a['end_percent']) for a in case['interventions']]==annotations
    frames=run['frames'];assert len(frames)==6 and frames[0]['time_seconds']==0
    simulation=case['simulations'][0];assert simulation['solver']=='wave1d' and not simulation['hyperemic']
    for b in branches:
        integrals=np.zeros(3)
        for a,z in zip(frames,frames[1:]):
            dt=z['time_seconds']-a['time_seconds'];assert dt>0
            ab=next(v for v in a['branches'] if v['branch_id']==b['id']);zb=next(v for v in z['branches'] if v['branch_id']==b['id'])
            for j,k in enumerate(['inlet_pressure_pa','outlet_pressure_pa','inlet_flow_m3_s']):integrals[j]+=0.5*dt*(ab[k]+zb[k])
        means=integrals/(frames[-1]['time_seconds']-frames[0]['time_seconds']);published=simulation['branch_results'][ids[b['id']]]
        assert published['mean_inlet_pressure_mmhg']==quantize(means[0]/133.322387415,5,-20,300)
        assert published['mean_outlet_pressure_mmhg']==quantize(means[1]/133.322387415,5,-20,300)
        assert published['mean_flow_ml_s']==quantize(means[2]*1e6,0.5,-500,500)
    text=stored.decode()
    for key in ['point_m','normal','planes','vertices','triangles','position_m','terminal_id','boundary_patches']:
        assert key not in text,key
    for id_ in list(original)+list(surviving)+[before['id'],after['id'],after['root'],example['published_run']]:assert id_ not in text
    assert example['old_job_rejected'] and example['checkpoint_equals_final'] and example['reopened_case_identical']
    for sub in ['checkpoints','outbox']:assert not list((directory/'retained'/sub).glob('*.json'))
    return {'expansion_checks':expansion_checks,'bypass_checks':bypass_checks,'components':len(components),'terminals':len(conditions),'sealed_terminals':sum(t['sealed'] for t in after['terminals']),
        'maximum_ancestry_position_error_m':position_error,'maximum_wall_radius_error_m':radius_error,
        'volume_ledger_residual_m3':residual,'retained_case_sha256':sha(path)}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('docs/evidence/resection-revision-workflow.json'))
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--expand',action='store_true')
    modes.add_argument('--bypass',action='store_true')
    modes.add_argument('--bypass-contact',action='store_true')
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    binary=root/'target/release/examples/resection_workflow'
    sources=[root/'Cargo.toml',root/'Cargo.lock',*list((root/'scripts').glob('*.py'))]
    sources.extend(p for p in (root/'crates').rglob('*') if p.is_file() and (p.suffix in ('.rs','.wgsl','.json','.stl') or p.name=='Cargo.toml'))
    hashes={str(p.relative_to(root)):sha(p) for p in sorted(set(sources))};binary_hash=sha(binary)
    baseline=root/'docs/evidence/bypass-revision-workflow.json';frozen=json.loads(baseline.read_text())['example']
    runs=[]
    for mode in ['distal','middle','graft']:
        directory=root/'data/resection-revision-validation/runs'/str(uuid.uuid4());directory.mkdir(parents=True)
        start=time.monotonic();process=subprocess.run([str(binary),str(directory/'retained'),mode]+(['--expand'] if args.expand else ['--bypass-contact'] if args.bypass_contact else ['--bypass'] if args.bypass else []),cwd=root,capture_output=True,text=True,timeout=180)
        elapsed=time.monotonic()-start
        (directory/'stdout.json').write_text(process.stdout);(directory/'stderr.log').write_text(process.stderr)
        assert process.returncode==0,process.stderr
        example=json.loads(process.stdout);checks=verify(example,directory,frozen)
        if args.bypass_contact and mode=='middle':
            assert example['bypass_contact_fixture']
            assert example['after']['history'][-1]['bypass']['boolean']['repair']['flips']>0
        runs.append({'example':example,'checks':checks,'process_wall_seconds':elapsed,'local_run_directory':str(directory.relative_to(root)),
            'stdout_sha256':sha(directory/'stdout.json'),'stderr_sha256':sha(directory/'stderr.log')})
        print(json.dumps({'mode':mode,**checks}),flush=True)
    assert all(sha(root/p)==h for p,h in hashes.items()) and sha(binary)==binary_hash
    record={'schema':'hemo-resection-revision-validation-v1','recorded_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'source_sha256':hashes,'binary_sha256':binary_hash,'frozen_baseline':{'path':str(baseline.relative_to(root)),'sha256':sha(baseline)},'runs':runs,
        'limitations':['Reused synthetic bypass fixtures; independent arithmetic checks are not independent patient or CFD validation.',
            'Local individual-case publication only; external dataset hosting remains pending.',
            'The pinned Boolean backend can reject unresolved edge contacts; no validator tolerances were relaxed.']}
    output=args.output if args.output.is_absolute() else root/args.output
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(record,indent=2)+'\n')
    print('Saved',output)

if __name__=='__main__':main()
