#!/usr/bin/env python3
"""Independent all-triangle audit of selected public-case voxel links."""
import hashlib, json, resource, sys, time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'data/coronary-healthy-validation'/ (sys.argv[1] if len(sys.argv)>1 else 'tetra-voxel-links-v3')
PREP=ROOT/'data/coronary-healthy-validation/prepared-v5'
OUT=ROOT/'data/coronary-healthy-validation'/ (sys.argv[2] if len(sys.argv)>2 else 'tetra-voxel-links-audit-v2')
assert BASE.parent == OUT.parent == ROOT/'data/coronary-healthy-validation'
assert BASE.name.startswith('tetra-voxel-links-') and OUT.name.startswith('tetra-voxel-links-audit-')

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()

def main():
    OUT.mkdir(); start=time.monotonic()
    run=json.loads((BASE/'run.json').read_text()); report=json.loads((BASE/'data/report.json').read_text())
    assert run['exit_code']==0 and run['mask_matches_previous']
    for rel, digest in run['inputs'].items(): assert sha(ROOT/rel)==digest
    for name,digest in run['outputs'].items(): assert sha(BASE/'data'/name)==digest
    mesh=np.load(PREP/'mesh.npz'); vertices=mesh['positions']*0.01; faces=mesh['boundary_faces']; labels=mesh['boundary_labels']
    records=np.fromfile(BASE/'face-labels.u32',dtype='<u4').reshape(-1,4)
    assert np.array_equal(records[:,:3],faces) and np.array_equal(records[:,3],labels)
    raw=(BASE/'data/links.jsonl').read_text().splitlines(); links=[json.loads(x) for x in raw]
    assert len(links)==report['links']
    mask=np.fromfile(BASE/'data/mask.u8',dtype='u1').reshape((48,48,48))
    # Independently enumerate every nonzero lattice offset with one or two axes.
    offsets=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if 1<=abs(x)+abs(y)+abs(z)<=2]
    expected=set()
    for z,y,x in np.argwhere(mask==1):
        for dx,dy,dz in offsets:
            a,b,c=int(x+dx),int(y+dy),int(z+dz)
            if not (0<=a<48 and 0<=b<48 and 0<=c<48) or mask[c,b,a]==0:
                expected.add(((int(z)*48+int(y))*48+int(x),(dx,dy,dz)))
    got={(l['voxel'],tuple(l['direction'])) for l in links}
    assert len(got)==len(links) and got==expected
    counts={}
    for l in links: counts[l['classification']]=counts.get(l['classification'],0)+1
    assert counts==report['counts']
    # One sample of each resolved port, six walls and every multi-crossing link.
    rng=np.random.default_rng(20261027)
    samples=[]
    for status in sorted(counts):
        candidates=[l for l in links if l['classification']==status]
        n=min(len(candidates),6 if status=='wall' else (len(candidates) if status=='multiple_crossings' else 1))
        samples.extend(candidates[i] for i in rng.choice(len(candidates),size=n,replace=False))
    a=vertices[faces[:,0]]; b=vertices[faces[:,1]]; c=vertices[faces[:,2]]
    e1=b-a; e2=c-a; norm1=np.linalg.norm(e1,axis=1); norm2=np.linalg.norm(e2,axis=1)
    lo=np.minimum(np.minimum(a,b),c); hi=np.maximum(np.maximum(a,b),c); eps=1e-10
    observations=[]; max_fraction_error=0.
    for link in samples:
        i=link['voxel']; xyz=np.array([i%48,(i//48)%48,i//(48*48)])
        origin=np.array(report['origin_m']); h=report['spacing_m']; startp=origin+(xyz+0.5)*h
        d=np.array(link['direction'],dtype=float)*h; end=startp+d; length=np.linalg.norm(d)
        # Vectorized all-face Moller-Trumbore: no spatial index or solver query.
        pv=np.cross(np.broadcast_to(d,e2.shape),e2); det=np.einsum('ij,ij->i',e1,pv)
        parallel=np.abs(det)<=1e-12*length*norm1*norm2
        tvec=startp-a; q=np.cross(tvec,e1)
        safe=np.where(parallel,1.,det)
        u=np.einsum('ij,ij->i',tvec,pv)/safe
        v=np.einsum('j,ij->i',d,q)/safe
        t=np.einsum('ij,ij->i',e2,q)/safe
        selected=np.flatnonzero(~parallel & (u>=-eps) & (v>=-eps) & (u+v<=1+eps) & (t>=-eps) & (t<=1+eps))
        selected=sorted(selected,key=lambda j:(t[j],int(j)))
        # Conservative possible parallel-plane intersection, independently evaluated.
        pad=3*eps*(length+np.linalg.norm(hi-lo,axis=1))
        segment_lo=np.minimum(startp,end);segment_hi=np.maximum(startp,end)
        bbox=np.all((segment_hi>=lo-pad[:,None]) & (segment_lo<=hi+pad[:,None]),axis=1)
        normal=np.cross(e1,e2); s0=np.einsum('ij,ij->i',normal,tvec); s1=s0+np.einsum('ij,j->i',normal,d)
        plane_eps=np.linalg.norm(normal,axis=1)*(eps*(length+norm1+norm2)+32*np.finfo(float).eps*(np.linalg.norm(tvec,axis=1)+length))
        uncertain=np.any(parallel & bbox & (np.minimum(s0,s1)<=plane_eps) & (np.maximum(s0,s1)>=-plane_eps))
        if uncertain: status='parallel'
        elif not selected: status='no_hit'
        elif any(t[j]<=eps or t[j]>=1-eps for j in selected): status='endpoint'
        elif any(abs(t[j]-t[selected[0]])>eps for j in selected): status='multiple_crossings'
        elif any(labels[j]!=labels[selected[0]] for j in selected): status='conflicting_labels'
        else: status='wall' if labels[selected[0]]==1 else f'port_{labels[selected[0]]}'
        assert status==link['classification'],(link,status,selected[:10])
        if link['face'] is not None:
            face=min(selected); assert link['face']==face
            error=abs(t[face]-link['fraction']);max_fraction_error=max(max_fraction_error,error)
            assert error<1e-9
        observations.append({'voxel':i,'direction':link['direction'],'classification':status,'all_triangle_hits':len(selected),'parallel_uncertainty':bool(uncertain)})
    result={'status':'passed','all_links_enumerated':len(links),'triangle_count':len(faces),'samples':observations,'seed':20261027,'maximum_fraction_difference':max_fraction_error,'mask_sha256':sha(BASE/'data/mask.u8'),'links_sha256':sha(BASE/'data/links.jsonl'),'mesh_sha256':sha(PREP/'mesh.npz'),'script_sha256':sha(Path(__file__)),'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'limits':'No clinical, physical-unit, port-coverage or solver validation is established.'}
    (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'all_links':len(links),'sampled':len(samples),'max_fraction_difference':max_fraction_error,'wall_seconds':result['wall_seconds']}))
if __name__=='__main__': main()
