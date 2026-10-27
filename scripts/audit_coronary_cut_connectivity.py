#!/usr/bin/env python3
"""Audit every shared face, interface and witness of an exclusion graph."""
import argparse
import array
import json
import resource
import time
from pathlib import Path

import numpy as np

from coronary_cut_section import ROOT, sha


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--run',type=Path,required=True);args=parser.parse_args();start=time.monotonic()
    run=json.loads((args.run/'run.json').read_text());request=json.loads((args.run/'request.json').read_text());out=args.run/'result';report=json.loads((out/'report.json').read_text())
    assert run['exit_code']==0 and not run['timeout'] and not run['rss_exceeded']
    for path,h in {**run['source_sha256'],**run['input_sha256']}.items():assert sha(path)==h
    for name,h in run['outputs'].items():assert sha(out/name)==h
    assert sha(args.run/'request.json')==run['request_sha256'] and sha(run['command'][0])==run['binary_sha256']
    assert sha(args.run/'native.stdout')==run['stdout_sha256'] and sha(args.run/'native.stderr')==run['stderr_sha256']
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as f:cells=f['cells'];faces=f['boundary_faces'];labels=f['boundary_labels'];owners=f['boundary_owner_cells']
    n=len(cells);excluded=np.zeros(n,dtype=bool);ex=np.asarray(request['excluded_cells'],dtype=np.int64)
    assert len(ex)==len(np.unique(ex))==3580 and np.all((0<=ex)&(ex<n));excluded[ex]=True
    rfaces=np.asarray(request['boundary_faces']);np.testing.assert_array_equal(rfaces[:,:3],faces);np.testing.assert_array_equal(rfaces[:,3],labels)
    mapping=np.fromfile(out/'components.u32',dtype='<u4');witness=np.fromfile(out/'witnesses.u32',dtype='<u4').reshape(-1,2);exposed=np.fromfile(out/'exposed.u32',dtype='<u4').reshape(-1,5)
    k=len(report['components']);assert len(mapping)==n and np.array_equal(mapping==np.uint32(0xffffffff),excluded)
    assert len(witness)==n-len(ex)-k==report['witness_edges'] and len(exposed)==report['exposed_faces']
    for i in range(0,len(witness),100000):
        e=witness[i:i+100000];assert np.all(e<n) and np.all(~excluded[e]) and np.all(mapping[e[:,0]]==mapping[e[:,1]])
        a=cells[e[:,0]];b=cells[e[:,1]];assert np.all((a[:,:,None]==b[:,None,:]).any(axis=2).sum(axis=1)==3)
    parent=array.array('I',range(n));size=array.array('I',[1])*n
    def root(x):
        while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
        return x
    for edge in witness:
        a=root(int(edge[0]));b=root(int(edge[1]));assert a!=b
        if size[a]<size[b]:a,b=b,a
        parent[b]=a;size[a]+=size[b]
    roots={};reverse={}
    for i,c in enumerate(mapping):
        if excluded[i]:continue
        r=root(i);c=int(c)
        if c in roots:assert roots[c]==r
        else:roots[c]=r
        if r in reverse:assert reverse[r]==c
        else:reverse[r]=c
    assert len(roots)==len(reverse)==k
    # Exhaustive grouping of all original tetrahedral faces, independent of the forest.
    bits=int(int(cells.max()).bit_length());assert 3*bits<=63
    keys=np.empty(n*4,dtype=np.uint64)
    for omit in range(4):
        f=np.sort(np.delete(cells,omit,axis=1).astype(np.uint64),axis=1)
        keys[omit*n:(omit+1)*n]=(f[:,0]<<(2*bits))|(f[:,1]<<bits)|f[:,2]
    order=np.argsort(keys,kind='stable');ordered=keys[order];assert not np.any(ordered[2:]==ordered[:-2])
    equal=ordered[1:]==ordered[:-1];indices=np.flatnonzero(equal);left=order[indices]%n;right=order[indices+1]%n
    both=~excluded[left]&~excluded[right];assert np.all(mapping[left[both]]==mapping[right[both]])
    cross=excluded[left]^excluded[right];crosskeys=ordered[indices[cross]];crossa=left[cross];crossb=right[cross]
    expected_active=np.where(excluded[crossa],crossb,crossa);expected_excluded=np.where(excluded[crossa],crossa,crossb)
    ev=exposed[:,:3].astype(np.uint64);ek=(ev[:,0]<<(2*bits))|(ev[:,1]<<bits)|ev[:,2]
    assert np.array_equal(ek,crosskeys) and np.array_equal(exposed[:,3],expected_active) and np.array_equal(exposed[:,4],expected_excluded)
    single=np.ones(len(ordered),dtype=bool);single[:-1]&=~equal;single[1:]&=~equal;singlekeys=ordered[single];singleowners=order[single]%n
    f=np.sort(faces.astype(np.uint64),axis=1);boundarykeys=(f[:,0]<<(2*bits))|(f[:,1]<<bits)|f[:,2];sort=np.argsort(boundarykeys)
    assert np.array_equal(singlekeys,boundarykeys[sort]) and np.array_equal(singleowners,owners[sort])
    counts=np.bincount(mapping[~excluded].astype(np.int64),minlength=k); components=[];ports=[]
    for c in range(k):
        first=int(np.flatnonzero(mapping==c)[0]);touch=[]
        for p in request['ports']:
            count=int(np.count_nonzero((labels==p)&(mapping[owners]==c)))
            if count:touch.append({'id':p,'faces':count})
        components.append({'first_cell':first,'cells':int(counts[c]),'ports':touch})
    for p in sorted(request['ports']):
        mask=(labels==p)&~excluded[owners];ports.append({'id':p,'components':sorted(set(mapping[owners[mask]].tolist())),'faces':int(np.count_nonzero(mask))})
    assert report['components']==components and report['ports']==ports
    lost={str(p):int(np.count_nonzero((labels==p)&excluded[owners])) for p in request['ports']};lost={p:c for p,c in lost.items() if c}
    assert report['excluded_boundary_faces']==int(np.count_nonzero(excluded[owners])) and report['excluded_port_faces']==lost
    observed=sorted([tuple(x['id'] for x in c['ports']) for c in components]);expected=sorted([(2,3),tuple(range(4,21)),tuple(range(21,28))])
    hypothesis=bool(len(ex)==3580 and len(components)==3 and observed==expected and not lost)
    result={'schema':'coronary-cut-connectivity-audit-v1','audit_integrity':'passed','hypothesis_passed':hypothesis,'run_sha256':sha(args.run/'run.json'),
            'script_sha256':sha(__file__),'cells':n,'excluded_cells':len(ex),'components':components,'excluded_port_faces':lost,
            'witness_edges_verified':len(witness),'shared_faces_verified':int(len(indices)),'active_shared_faces_verified':int(np.count_nonzero(both)),
            'exposed_faces_verified':len(exposed),'external_faces_verified':len(singlekeys),'field_arrays_decoded':False,
            'physical_units_verified':False,'timestamps_verified':False,'closed_subdomain_constructed':False,'clinical_validation':False,'reserved_evaluation_loaded':False,
            'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.run/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'audit_integrity':'passed','hypothesis_passed':hypothesis,'component_count':k,'excluded_port_faces':lost,'exposed_faces':len(exposed),'wall_seconds':result['wall_seconds'],'peak_rss_kib':result['peak_rss_kib']}))


if __name__=='__main__':main()
