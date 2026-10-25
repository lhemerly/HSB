#!/usr/bin/env python3
"""Check a release bypass revision, flow run and retained individual case.

Build: cargo build --release -p hemo-lifecycle --example bypass_workflow --locked
Synthetic local data only. NumPy is used for independent mesh-distance arithmetic.
"""
import argparse, datetime, hashlib, json, math, subprocess, time, uuid
from pathlib import Path
import numpy as np
from validate_bypass_workflow import topology

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def quantize(x,q,lo,hi):
    x=min(max(x,lo),hi)/q
    return math.copysign(math.floor(abs(x)+0.5),x)*q

def profile(graph, branch, s):
    points=np.array([graph['nodes'][i]['position_m'] for i in branch['nodes']])
    radii=np.array([graph['nodes'][i]['radius_m'] for i in branch['nodes']])
    distances=np.r_[0,np.cumsum(np.linalg.norm(np.diff(points,axis=0),axis=1))]
    d=s*distances[-1];i=min(max(int(np.searchsorted(distances,d)),1),len(distances)-1)
    f=(d-distances[i-1])/(distances[i]-distances[i-1])
    return distances[-1],float(radii[i-1]*(1-f)+radii[i]*f)

def clearance(points,mesh):
    vertices=np.array(mesh['vertices_m']);faces=np.array(mesh['triangles'])
    a,b,c=vertices[faces[:,0]],vertices[faces[:,1]],vertices[faces[:,2]]
    ab,ac=b-a,c-a;normal=np.cross(ab,ac);nn=np.einsum('ij,ij->i',normal,normal)
    dot=lambda x,y:np.einsum('ij,ij->i',x,y)
    aa,bb,cc=dot(ab,ab),dot(ab,ac),dot(ac,ac);den=aa*cc-bb*bb
    assert np.all(nn>0) and np.all(den>0)
    result=[]
    for point in points:
        ap=point-a;u=(dot(ap,ab)*cc-dot(ap,ac)*bb)/den;v=(dot(ap,ac)*aa-dot(ap,ab)*bb)/den
        plane=dot(ap,normal)**2/nn
        best=np.where((u>=0)&(v>=0)&(u+v<=1),plane,np.inf)
        for x,y in [(a,b),(b,c),(c,a)]:
            edge=y-x;t=np.clip(dot(point-x,edge)/dot(edge,edge),0,1)
            delta=point-x-t[:,None]*edge
            best=np.minimum(best,dot(delta,delta))
        result.append(float(np.sqrt(best.min())))
    return np.array(result)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('docs/evidence/bypass-revision-workflow.json'))
    parser.add_argument('--post-bypass', action='store_true')
    args=parser.parse_args();root=Path(__file__).resolve().parents[1]
    binary=root/'target/release/examples/bypass_workflow'
    sources=[root/'Cargo.toml',root/'Cargo.lock',*list((root/'scripts').glob('*.py'))]
    for p in (root/'crates').rglob('*'):
        if p.is_file() and (p.suffix in ('.rs','.wgsl','.json','.stl') or p.name=='Cargo.toml'):sources.append(p)
    hashes={str(p.relative_to(root)):sha(p) for p in sorted(set(sources))};binary_hash=sha(binary)
    directory=root/'data/bypass-revision-validation/runs'/str(uuid.uuid4());directory.mkdir(parents=True)
    start=time.monotonic();process=subprocess.run([str(binary),str(directory/'retained')]+(['--post-bypass'] if args.post_bypass else []),cwd=root,capture_output=True,text=True,timeout=180)
    elapsed=time.monotonic()-start
    (directory/'stdout.json').write_text(process.stdout);(directory/'stderr.log').write_text(process.stderr)
    assert process.returncode==0,process.stderr
    example=json.loads(process.stdout);assert example['data_kind']=='synthetic' and not example['external_publication']
    before,after=example['before'],example['after'];graph=after['graph'];branches=sorted(graph['branches'],key=lambda b:b['id'])
    ids={b['id']:i for i,b in enumerate(branches)}
    assert after['parent']==(example['expansion_stages'][-1]['before']['id'] if args.post_bypass else before['id']) and after['root']==example['root']['id']
    btop,_=topology(before['surface'],False);atop,_=topology(after['surface'],False)
    assert btop['euler']==0 and atop['euler']==-2
    for ring in before['surface']['boundary_loops']:
        expected={tuple(before['surface']['vertices_m'][i]) for i in ring}
        matches=[r for r in after['surface']['boundary_loops'] if {tuple(after['surface']['vertices_m'][i]) for i in r}==expected]
        assert len(matches)==1
    neighbors=[set() for _ in graph['nodes']];edges=0
    for b in branches:
        for a,z in zip(b['nodes'],b['nodes'][1:]):neighbors[a].add(z);neighbors[z].add(a);edges+=1
    seen=set();pending=[0]
    while pending:
        n=pending.pop()
        if n not in seen:seen.add(n);pending.extend(neighbors[n]-seen)
    assert len(seen)==len(neighbors) and edges-len(neighbors)+1==1
    points=np.array([n['position_m'] for n in graph['nodes']]);radii=np.array([n['radius_m'] for n in graph['nodes']])
    measured=clearance(points,after['surface']);error=float(np.max(np.abs(measured-radii)))
    assert error<1e-12 and np.min(measured)>=1e-6
    assert len(after['history'])==(4 if args.post_bypass else 2) and len(after['history'][0]['locations'])==3
    graft=after['history'][1]['bypass']['graft_branch_id']
    for p in after['terminals']:
        branch=next(b for b in branches if b['id']==p['branch_id']);node=branch['nodes'][-1 if p['at_end'] else 0]
        assert len(neighbors[node])==1
    ledgers={};resting_flows={}
    for label,anatomy in [('baseline',before),('revised',after)]:
        run=example[label];frames=run['frames'];assert run['anatomy_revision']==anatomy['id'] and frames[0]['time_seconds']==0
        resting_flows[label]=max(abs(b[k]) for b in frames[0]['branches'] for k in ['inlet_flow_m3_s','outlet_flow_m3_s'])
        assert resting_flows[label]<1e-16  # characteristic-junction arithmetic at rest
        residual=example[label+'_final_stored_volume_m3']-anatomy['initial_stored_volume_m3']-run['external_volume_in_m3']+run['distal_volume_out_m3']
        assert abs(residual)<1e-17 and abs(residual-run['volume_balance_error_m3'])<1e-17
        ledgers[label]=residual
    frames=example['revised']['frames'];assert all(len(f['branches'])==4 for f in frames)
    graft_flows=[next(b['inlet_flow_m3_s'] for b in f['branches'] if b['branch_id']==graft) for f in frames]
    assert max(map(abs,graft_flows))>1e-14
    stages=example['expansion_stages'];assert len(stages)==(2 if args.post_bypass else 0)
    for stage in stages:
        old,new=stage['before'],stage['after'];g=new['graph'];history=new['history'][-1]
        assert history['deformation']['moved_vertices']>0 and history['centerline_refresh']['topology'] is not None
        assert topology(new['surface'],False)[0]['euler']==-2
        assert new['surface']['boundary_loops']==old['surface']['boundary_loops']
        old_points=np.array(old['surface']['vertices_m']);new_points=np.array(new['surface']['vertices_m'])
        for ring in old['surface']['boundary_loops']:assert np.array_equal(old_points[ring],new_points[ring])
        points=np.array([n['position_m'] for n in g['nodes']]);radii=np.array([n['radius_m'] for n in g['nodes']])
        assert np.max(np.abs(clearance(points,new['surface'])-radii))<1e-12
        old_branches={b['id']:b for b in old['graph']['branches']}
        for b in g['branches']:
            prior=old_branches[b['id']]
            for i in [0,-1]:assert g['nodes'][b['nodes'][i]]['position_m']==old['graph']['nodes'][prior['nodes'][i]]['position_m']
        assert new['terminals']==old['terminals']
        # Compare the treated branch midpoint at each step, independently of diagnostics.
        branch=graft if 'Stent' in stage['action'] else stage['action']['Angioplasty']['branch_id']
        new_b=next(b for b in g['branches'] if b['id']==branch)
        assert profile(g,new_b,0.5)[1]>1.15*profile(old['graph'],old_branches[branch],0.5)[1]
    case=example['case'];receipt=example['receipt'];casepath=directory/'retained/dataset'/f"{receipt['case_id']}.json"
    stored=casepath.read_bytes();assert json.loads(stored)==case and sha(casepath)==receipt['sha256'] and len(stored)==receipt['bytes']
    assert case['case_id'] not in [after['id'],after['parent'],after['root']]
    assert len(case['vessels'])==4 and len(case['interventions'])==(6 if args.post_bypass else 4) and len(case['simulations'])==1
    junctions={}
    for i,b in enumerate(branches):
        vessel=case['vessels'][i];length,_=profile(graph,b,0)
        assert vessel['length_mm']==quantize(length*1000,2,2,500)
        expected=[quantize(profile(graph,b,s)[1]*1e6,250,250,30000) for s in np.linspace(0,1,16)]
        assert vessel['radius_profile_um']==expected
        for key,node in [('start_junction',b['nodes'][0]),('end_junction',b['nodes'][-1])]:
            junctions.setdefault(node,len(junctions));assert vessel[key]==junctions[node]
    annotations=[]
    for h in after['history']:
        kind=next(name for key,name in [('BypassGraft','bypass_graft'),('Stent','stent'),('Angioplasty','angioplasty')] if key in h['action'])
        for l in h['locations']:
            interval=l['interval'];annotations.append((kind,ids[interval['branch_id']],quantize(interval['start_s']*100,5,0,100),quantize(interval['end_s']*100,5,0,100)))
    assert [(a['kind'],a['branch_index'],a['start_percent'],a['end_percent']) for a in case['interventions']]==annotations
    simulation=case['simulations'][0];assert simulation['solver']=='wave1d' and not simulation['hyperemic']
    duration=frames[-1]['time_seconds']-frames[0]['time_seconds']
    for b in branches:
        integrals=np.zeros(3)
        for a,z in zip(frames,frames[1:]):
            dt=z['time_seconds']-a['time_seconds'];assert dt>0
            ab=next(v for v in a['branches'] if v['branch_id']==b['id']);zb=next(v for v in z['branches'] if v['branch_id']==b['id'])
            for j,k in enumerate(['inlet_pressure_pa','outlet_pressure_pa','inlet_flow_m3_s']):integrals[j]+=0.5*dt*(ab[k]+zb[k])
        means=integrals/duration;published=simulation['branch_results'][ids[b['id']]]
        assert published['branch_index']==ids[b['id']]
        assert published['mean_inlet_pressure_mmhg']==quantize(means[0]/133.322387415,5,-20,300)
        assert published['mean_outlet_pressure_mmhg']==quantize(means[1]/133.322387415,5,-20,300)
        assert published['mean_flow_ml_s']==quantize(means[2]*1e6,0.5,-500,500)
    assert example['old_job_rejected'] and example['checkpoint_equals_final'] and example['reopened_case_identical']
    assert not list((directory/'retained/checkpoints').glob('*.json')) and not list((directory/'retained/outbox').glob('*.json'))
    assert all(sha(root/p)==h for p,h in hashes.items()) and sha(binary)==binary_hash
    record={'schema':'hemo-bypass-revision-validation-v1','recorded_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'data_kind':'synthetic','external_publication':False,'source_sha256':hashes,'binary_sha256':binary_hash,'example':example,
        'independent_checks':{'before_mesh':btop,'after_mesh':atop,'graph_cycle_rank':1,'maximum_node_radius_error_m':error,
            'volume_ledger_residual_m3':ledgers,'maximum_resting_port_flow_m3_s':resting_flows,'graft_inlet_flow_range_m3_s':[min(graft_flows),max(graft_flows)],'retained_case_sha256':sha(casepath)},
        'local_run_directory':str(directory.relative_to(root)),'process_wall_seconds':elapsed,'stdout_sha256':sha(directory/'stdout.json'),'stderr_sha256':sha(directory/'stderr.log'),
        'limitations':['Independent arithmetic/topology/retained-value checks; not independent CFD, patient validation or public hosting.','REST/MCP adapters are verified separately; guided refresh holds prior junction positions fixed.']}
    output=args.output if args.output.is_absolute() else root/args.output;output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({'output':str(output),'checks':record['independent_checks'],'intervention_seconds':example['intervention_seconds']},indent=2))
if __name__=='__main__':main()
