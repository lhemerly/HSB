#!/usr/bin/env python3
"""Independent exhaustive graph/enumeration plus sampled all-face segment audit."""
import hashlib, json, resource, time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'data/coronary-healthy-validation/tetra-voxel-connectivity-v2'
PREP=ROOT/'data/coronary-healthy-validation/prepared-v5'
OUT=ROOT/'data/coronary-healthy-validation/tetra-voxel-connectivity-audit-v2'
resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3))
resource.setrlimit(resource.RLIMIT_CPU,(180,181))

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()

class DSU:
    def __init__(self,n):self.parent=list(range(n));self.size=[1]*n
    def root(self,i):
        while self.parent[i]!=i:
            self.parent[i]=self.parent[self.parent[i]];i=self.parent[i]
        return i
    def add(self,a,b):
        a=self.root(a);b=self.root(b)
        if a==b:return
        if self.size[a]<self.size[b]:a,b=b,a
        self.parent[b]=a;self.size[a]+=self.size[b]
    def summary(self):
        sizes=[self.size[i] for i in range(len(self.parent)) if self.parent[i]==i]
        return {'components':len(sizes),'largest_component':max(sizes,default=0),'singleton_components':sum(s==1 for s in sizes)}

def main():
    OUT.mkdir();start=time.monotonic();run=json.loads((BASE/'run.json').read_text());assert len(run['grids'])==4
    for p,h in run['inputs'].items():assert sha(ROOT/p)==h
    for p,h in run['source_sha256'].items():assert sha(BASE/'sources'/p)==h
    mesh=np.load(PREP/'mesh.npz');points=mesh['positions']*.01;faces=mesh['boundary_faces'];labels=mesh['boundary_labels']
    old=ROOT/'data/coronary-healthy-validation/tetra-voxel-links-v3/face-labels.u32'
    keys=np.fromfile(old,dtype='<u4').reshape(-1,4);assert np.array_equal(keys[:,:3],faces) and np.array_equal(keys[:,3],labels)
    a=points[faces[:,0]];b=points[faces[:,1]];c=points[faces[:,2]];e1=b-a;e2=c-a
    norm1=np.linalg.norm(e1,axis=1);norm2=np.linalg.norm(e2,axis=1)
    normal=np.cross(e1,e2);normn=np.linalg.norm(normal,axis=1);lo=np.minimum(np.minimum(a,b),c);hi=np.maximum(np.maximum(a,b),c);extent=np.linalg.norm(hi-lo,axis=1)
    all_offsets=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if 1<=abs(x)+abs(y)+abs(z)<=2]
    canonical=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)]
    btype=np.dtype([('voxel','<u4'),('direction','i1',(3,)),('class','u1'),('face','<u4'),('fraction','<f8')]);ftype=np.dtype([('voxel','<u4'),('direction','i1',(3,)),('class','u1')])
    rng=np.random.default_rng(20261028);grids={}
    for ns,row in run['grids'].items():
        assert row['exit_code']==0 and not row['timeout'];n=int(ns);path=BASE/f'grid-{n}';report=row['report']
        for f,h in row['output_sha256'].items():assert sha(path/f)==h
        mask=np.fromfile(path/'mask.u8',dtype='u1'); assert mask.size==n**3 and set(np.unique(mask))=={0,1}
        fluid=np.fromfile(path/'fluid.bin',dtype=ftype);boundary=np.fromfile(path/'boundary.bin',dtype=btype)
        assert sum(report['fluid_counts'])==len(fluid) and sum(report['boundary_counts'].values())==len(boundary)
        assert all(np.count_nonzero(fluid['class']==i)==v for i,v in enumerate(report['fluid_counts']))
        assert {str(int(k)):int(v) for k,v in zip(*np.unique(boundary['class'],return_counts=True))}==report['boundary_counts']
        centers=np.flatnonzero(mask);assert len(centers)==report['fluid_centers']
        coords=np.stack((centers%n,(centers//n)%n,centers//(n*n)),axis=1)
        assert np.all(coords>0) and np.all(coords<n-1), 'study assumes a solid outer collar'
        # Full independent enumeration from mask and coordinate arithmetic.
        expected_f=[];expected_b=[]
        for k,d in enumerate(canonical):
            shift=d[0]+n*d[1]+n*n*d[2];targets=centers+shift
            expected_f.extend((centers[mask[targets]==1]*9+k).tolist())
        for k,d in enumerate(all_offsets):
            shift=d[0]+n*d[1]+n*n*d[2];targets=centers+shift
            expected_b.extend((centers[mask[targets]==0]*18+k).tolist())
        def actual_keys(records,offsets):
            codes=np.full(len(records),-1,dtype=np.int16)
            for k,d in enumerate(offsets):codes[np.all(records['direction']==d,axis=1)]=k
            assert np.all(codes>=0)
            return records['voxel'].astype(np.int64)*len(offsets)+codes
        assert np.array_equal(np.sort(actual_keys(fluid,canonical)),np.sort(expected_f))
        assert np.array_equal(np.sort(actual_keys(boundary,all_offsets)),np.sort(expected_b))
        # DSU operates on compressed fluid centers and is independent of Rust tracing.
        inverse=np.full(n**3,-1,dtype=np.int32);inverse[centers]=np.arange(len(centers))
        d=fluid['direction'].astype(np.int64);starts=fluid['voxel'].astype(np.int64)
        ends=starts+d[:,0]+n*d[:,1]+n*n*d[:,2]
        assert np.all(mask[starts]==1) and np.all(mask[ends]==1) and not np.any(fluid['class']==4)
        aa=inverse[starts].tolist();bb=inverse[ends].tolist();classes=fluid['class'].tolist()
        raw=DSU(len(centers));clear=DSU(len(centers))
        for x,y,kind in zip(aa,bb,classes):
            raw.add(x,y)
            if kind==0:clear.add(x,y)
        # Six clear, six intersecting links where available; six wall and six
        # port links, plus one from every non-label boundary class.
        picks=[]
        def choose(records,indices,count,kind):
            if len(indices):
                for i in rng.choice(indices,size=min(count,len(indices)),replace=False):picks.append((kind,records[i]))
        choose(fluid,np.flatnonzero(fluid['class']==0),6,'fluid')
        for code in range(1,5):choose(fluid,np.flatnonzero(fluid['class']==code),6,'fluid')
        choose(boundary,np.flatnonzero(boundary['class']==1),6,'boundary')
        choose(boundary,np.flatnonzero((boundary['class']>=2)&(boundary['class']<=27)),6,'boundary')
        for code in range(28,35):choose(boundary,np.flatnonzero(boundary['class']==code),1,'boundary')
        observations=[];maxerr=0.;eps=1e-10;origin=np.array(report['origin_m']);h=report['spacing_m']
        for kind,record in picks:
            i=int(record['voxel']);xyz=np.array([i%n,(i//n)%n,i//(n*n)]);startp=origin+(xyz+.5)*h
            direction=record['direction'].astype(float)*h;end=startp+direction;length=np.linalg.norm(direction)
            pv=np.cross(np.broadcast_to(direction,e2.shape),e2);det=np.einsum('ij,ij->i',e1,pv)
            parallel=np.abs(det)<=1e-12*length*norm1*norm2;tvec=startp-a;q=np.cross(tvec,e1);safe=np.where(parallel,1.,det)
            u=np.einsum('ij,ij->i',tvec,pv)/safe;v=np.einsum('j,ij->i',direction,q)/safe;t=np.einsum('ij,ij->i',e2,q)/safe
            selected=np.flatnonzero(~parallel & (u>=-eps)&(v>=-eps)&(u+v<=1+eps)&(t>=-eps)&(t<=1+eps))
            selected=sorted(selected,key=lambda x:(t[x],int(x)))
            pad=3*eps*(length+extent);bbox=np.all((np.maximum(startp,end)>=lo-pad[:,None])&(np.minimum(startp,end)<=hi+pad[:,None]),axis=1)
            s0=np.einsum('ij,ij->i',normal,tvec);s1=s0+np.einsum('ij,j->i',normal,direction)
            plane=normn*(eps*(length+norm1+norm2)+32*np.finfo(float).eps*(np.linalg.norm(tvec,axis=1)+length))
            uncertain=np.any(parallel & bbox & (np.minimum(s0,s1)<=plane) & (np.maximum(s0,s1)>=-plane))
            endpoint=bool(selected and any(t[j]<=eps or t[j]>=1-eps for j in selected))
            if kind=='fluid':
                expected=3 if uncertain else 0 if not selected else 2 if endpoint else 1
            else:
                expected=29 if uncertain else 28 if not selected else 30 if endpoint else 32 if any(abs(t[j]-t[selected[0]])>eps for j in selected) else 31 if any(labels[j]!=labels[selected[0]] for j in selected) else int(labels[selected[0]])
            assert int(record['class'])==expected,(n,kind,i,record['direction'],int(record['class']),expected)
            if kind=='boundary' and expected<=27:
                face=min(selected);assert int(record['face'])==face
                err=abs(t[face]-float(record['fraction']));assert err<1e-9;maxerr=max(maxerr,err)
            observations.append({'kind':kind,'voxel':i,'direction':record['direction'].tolist(),'class':int(record['class']),'all_triangle_hits':len(selected)})
        grids[ns]={'all_fluid_links_enumerated':len(fluid),'all_boundary_links_enumerated':len(boundary),'all_link_graph':raw.summary(),'clear_link_graph':clear.summary(),'sampled':observations,'maximum_fraction_difference':maxerr,'absent_port_labels':[k for k in range(2,28) if str(k) not in report['boundary_counts']]}
        print(json.dumps({'grid':n,'fluid_links':len(fluid),'boundary_links':len(boundary),'sampled':len(observations),'raw':grids[ns]['all_link_graph'],'clear':grids[ns]['clear_link_graph']}),flush=True)
    result={'status':'passed','seed':20261028,'triangle_count':len(faces),'grids':grids,'audit_limits':{'address_space_bytes':6*1024**3,'cpu_seconds':180},'audit_script_sha256':sha(Path(__file__)),'mesh_sha256':sha(PREP/'mesh.npz'),'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scope':'Geometric diagnostic; sampled surface intersections do not certify anatomy, physics or clinical behavior.'}
    (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
