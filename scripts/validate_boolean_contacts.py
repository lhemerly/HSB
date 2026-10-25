#!/usr/bin/env python3
"""Verify bounded planar recovery on preserved synthetic Boolean contacts.

Build: cargo build --release -p hemo-intervene --example boolean_contacts --no-default-features --locked
NumPy independently checks coordinates, topology, sampled surface agreement,
source support and union membership. One unresolved contact must remain rejected.
"""
import argparse, datetime, hashlib, json, resource, subprocess, time, uuid
from pathlib import Path
import numpy as np
from validate_bypass_workflow import winding
from validate_lumen_bypass import verify as verify_lumen
from validate_resection_topology import mesh_components

ROOT = Path(__file__).resolve().parents[1]
CONTACT = 'invalid input: self-intersecting or touching surface triangles'
NAMES = ['aligned_three_remnants', 'round_contact', 'round_offset_contact',
         *[f'native_plan_{i}' for i in range(7)],
         'api_distal_contact_0', 'api_distal_contact_1']

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def mesh(m): return dict(vertices_m=m['vertices'], triangles=m['triangles'])
def triangles(m): return np.asarray(m['vertices_m'])[np.asarray(m['triangles'])]
def dot(a,b): return np.einsum('...i,...i->...',a,b)

def paired_distance(points, t):
    """Distance to corresponding triangles, using cross products for barycentrics.

    This avoids subtracting nearly equal Gram products on needle triangles.
    """
    a,b,c=t[:,0],t[:,1],t[:,2];ab,ac=b-a,c-a;n=np.cross(ab,ac);nn=dot(n,n)
    assert np.all(nn>0)
    ap=points-a;u=dot(np.cross(ap,ac),n)/nn;v=dot(np.cross(ab,ap),n)/nn
    best=np.where((u>=0)&(v>=0)&(u+v<=1),dot(ap,n)**2/nn,np.inf)
    for x,y in [(a,b),(b,c),(c,a)]:
        edge=y-x;fraction=np.clip(dot(points-x,edge)/dot(edge,edge),0,1)
        delta=points-x-fraction[:,None]*edge
        best=np.minimum(best,dot(delta,delta))
    return np.sqrt(best)

def clearance(points,m):
    t=triangles(m)
    return np.array([paired_distance(p,t).min() for p in points])

def area(m):
    t=triangles(m)
    return float(np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2)

def verify(row):
    case,backend=row['case'],row['backend'];name=case['name']
    raw=mesh(backend['raw']);raw_top=mesh_components(raw,True)
    if name=='native_plan_1':
        assert case['error']==backend['without_recovery_error']==backend['recovery_error']==CONTACT
        assert backend['raw_embedding_error']==CONTACT
        assert backend['repaired'] is None and backend['diagnostics'] is None and 'after' not in case
        return dict(name=name,outcome='unresolved_contact_rejected',raw_topology=raw_top)
    assert 'error' not in case and backend['recovery_error'] is None
    improved=mesh(backend['repaired']);top=mesh_components(improved,True)
    assert raw['vertices_m']==improved['vertices_m']
    assert len(raw['triangles'])==len(improved['triangles'])
    assert top['euler']==raw_top['euler'] and top['boundary_edges']==raw_top['boundary_edges']==0
    assert len(top['components'])==len(raw_top['components'])
    av=sum(c['volume_m3'] for c in raw_top['components']);bv=sum(c['volume_m3'] for c in top['components'])
    volume_error=abs(av-bv);area_error=abs(area(raw)-area(improved))
    assert volume_error < 1e-12*abs(av) and area_error < 1e-12*area(raw)
    changed=np.flatnonzero(np.any(np.asarray(raw['triangles'])!=np.asarray(improved['triangles']),axis=1))
    repair=backend['diagnostics'].get('repair')
    if name=='native_plan_6':
        assert backend['raw_embedding_error'] is None and backend['without_recovery_error'] is None
        assert backend['repaired']==backend['without_recovery_surface']==backend['raw']
        assert repair is None and len(changed)==0
    else:
        assert backend['raw_embedding_error']==backend['without_recovery_error']==CONTACT
        assert repair['flips']>0 and len(changed)>0
        assert 0<=repair['maximum_plane_residual_m']<=repair['surface_deviation_bound_m']<=1e-10
        assert backend['diagnostics']['validation_work']>=20_000_000
        assert repair['work']+backend['diagnostics']['validation_work']<=22_000_000
    # All unchanged triangles agree exactly. Sample each changed triangle on a
    # degree-four barycentric lattice, in both directions; this is not a proof
    # of the continuous Hausdorff bound recorded by the Rust operation.
    weights=np.array([(i/4,j/4,1-(i+j)/4) for i in range(5) for j in range(5-i)])
    deviation=0.0
    if len(changed):
        for a,b in [(raw,improved),(improved,raw)]:
            samples=np.einsum('wk,fkc->fwc',weights,triangles(a)[changed]).reshape(-1,3)
            deviation=max(deviation,float(clearance(samples,b).max()))
        assert deviation<=repair['surface_deviation_bound_m']+1e-16
    # Verify the recorded source supports independently, including every face
    # vertex's plane distance and the centroid's triangle distance.
    out=triangles(improved);supports=[]
    for source in backend['sources']:
        operand=backend['left' if source['operand']=='Left' else 'right']
        supports.append(np.asarray(operand['vertices'])[operand['triangles'][source['triangle']]])
    supports=np.asarray(supports);n=np.cross(supports[:,1]-supports[:,0],supports[:,2]-supports[:,0])
    n/=np.linalg.norm(n,axis=1)[:,None]
    out_n=np.cross(out[:,1]-out[:,0],out[:,2]-out[:,0]);out_n/=np.linalg.norm(out_n,axis=1)[:,None]
    plane=float(np.abs(dot(out-supports[:,0,None,:],n[:,None,:])).max())
    support=float(paired_distance(out.mean(axis=1),supports).max())
    assert plane<=1e-9 and support<=1e-9 and np.min(dot(n,out_n))>1-1e-8
    # Uniform volume probes plus near-surface probes from BOTH operands cover
    # their union, exterior and overlap. Exclude numerically unresolved points.
    left,right=mesh(backend['left']),mesh(backend['right'])
    points=np.asarray(raw['vertices_m']);lo,hi=points.min(axis=0),points.max(axis=0)
    rng=np.random.default_rng(401);samples=[rng.uniform(lo,hi,size=(512,3))]
    for m in [left,right]:
        t=triangles(m);t=t[np.linspace(0,len(t)-1,50,dtype=int)]
        n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);n/=np.linalg.norm(n,axis=1)[:,None]
        samples.extend([t.mean(axis=1)+n*1e-6,t.mean(axis=1)-n*1e-6])
    samples=np.vstack(samples)
    safe=np.minimum.reduce([clearance(samples,m) for m in [left,right,raw,improved]])>32e-9
    samples=samples[safe];assert len(samples)>600
    inside=[np.abs(winding(m,samples))>0.5 for m in [left,right,raw,improved]]
    assert np.array_equal(inside[0]|inside[1],inside[3]) and np.array_equal(inside[2],inside[3])
    assert inside[0].sum()>20 and inside[1].sum()>20 and (~inside[3]).sum()>20
    return dict(name=name,outcome='recovered' if repair else 'unchanged_valid_control',repair=repair,
        exact_vertices=len(points),changed_triangles=len(changed),topology=top,
        area_difference_m2=area_error,volume_difference_m3=volume_error,
        bidirectional_sampled_surface_distance_m=deviation,source_centroid_distance_m=support,
        source_plane_distance_m=plane,union_membership_probes=len(samples),
        union_interior_probes=int(inside[3].sum()),lumen_and_centerlines=verify_lumen(case))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'docs/evidence/boolean-contact-workflow.json')
    args=parser.parse_args();binary=ROOT/'target/release/examples/boolean_contacts'
    paths=[ROOT/'Cargo.toml',ROOT/'Cargo.lock',*list((ROOT/'scripts').glob('*.py'))]
    paths.extend(p for p in (ROOT/'crates').rglob('*') if p.is_file() and (p.suffix in ('.rs','.wgsl','.json','.stl') or p.name=='Cargo.toml'))
    hashes={str(p.relative_to(ROOT)):sha(p) for p in sorted(set(paths))};binary_hash=sha(binary)
    directory=ROOT/'data/boolean-repair-validation/runs'/str(uuid.uuid4());directory.mkdir(parents=True)
    usage=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.monotonic()
    process=subprocess.run([str(binary)],cwd=ROOT,capture_output=True,text=True,timeout=180)
    elapsed=time.monotonic()-start;after=resource.getrusage(resource.RUSAGE_CHILDREN)
    (directory/'stdout.json').write_text(process.stdout);(directory/'stderr.log').write_text(process.stderr)
    assert process.returncode==0,process.stderr
    example=json.loads(process.stdout)
    assert example['data_kind']=='synthetic' and not example['external_publication']
    assert [r['case']['name'] for r in example['cases']]==NAMES
    checks=[]
    for row in example['cases']:
        check=verify(row);checks.append(check);print(json.dumps(check),flush=True)
    assert [sum(c['outcome']==v for c in checks) for v in ['recovered','unchanged_valid_control','unresolved_contact_rejected']]==[10,1,1]
    assert all(sha(ROOT/p)==h for p,h in hashes.items()) and sha(binary)==binary_hash
    record=dict(schema='hemo-boolean-contact-validation-v1',recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        source_sha256=hashes,binary_sha256=binary_hash,example=example,independent_checks=checks,
        local_run_directory=str(directory.relative_to(ROOT)),stdout_sha256=sha(directory/'stdout.json'),stderr_sha256=sha(directory/'stderr.log'),
        process=dict(wall_seconds=elapsed,user_cpu_seconds=after.ru_utime-usage.ru_utime,system_cpu_seconds=after.ru_stime-usage.ru_stime,peak_rss_bytes=after.ru_maxrss*1024),
        limitations=['Preserved synthetic fixtures; no patient, independent CFD or universal Boolean robustness claim.',
            'Sampled two-way distances and membership are independent numerical checks, not exact continuous certificates.',
            'One unresolved native contact remains rejected. Healthy outputs bypass the recovery pass.',
            'Diagnostic example performs extra backend calls; timings do not measure ordinary bypass latency.',
            'This geometry/revision workflow does not simulate flow or publish cases; separate native/adapter workflows cover those paths.'])
    output=args.output if args.output.is_absolute() else ROOT/args.output
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(record,indent=2)+'\n')
    print('Saved',output)

if __name__=='__main__': main()
