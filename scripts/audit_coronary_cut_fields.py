#!/usr/bin/env python3
"""Independent centroid-fan, Gaussian-quadrature audit of section fields."""
import argparse
import collections
import json
import resource
import time
from pathlib import Path

import numpy as np

from coronary_cut_fields import ROOT, SECTION, SECTION_AUDIT, PLAN, sha


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--run',type=Path,required=True); args=parser.parse_args()
    start=time.monotonic(); report=json.loads((args.run/'result.json').read_text())
    assert sha(PLAN)==report['plan_sha256'] and sha('scripts/coronary_cut_fields.py')==report['script_sha256']
    assert sha(SECTION)==report['section_sha256'] and sha(SECTION_AUDIT)==report['section_audit_sha256']
    for path,digest in report['input_sha256'].items(): assert sha(path)==digest
    geometry=json.loads(SECTION.read_text()); prep=json.loads((ROOT/'preparation.json').read_text()); ports=prep['ports']
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as d: points,cells=d['positions'],d['cells']
    with np.load(ROOT/'witness-fields.npz',allow_pickle=False) as d:
        velocity=np.stack([d[f'velocity_{t}'] for t in (10020,10520,11020)])
        pressure=np.stack([d[f'pressure_{t}'] for t in (10020,10520,11020)])
    with np.load(ROOT/'boundary_diagnostics.npz',allow_pickle=False) as d: outward=d['outward_flow_source']
    checked=[]; maximum=0.
    for result in report['cases']:
        cut=next(x for x in geometry['cases'] if x['name']==result['name']); loop=cut['loops'][cut['selected_loop']]
        center=np.asarray(cut['center_source']); normal=np.asarray(cut['normal']); signed=(points-center)@normal
        topology=collections.Counter(); quadrature=[]; selected_cells=set(); area=0.; flux=np.zeros(3); psum=np.zeros(3)
        for item in result['polygons']:
            cell=item['cell']; assert cell not in selected_cells; selected_cells.add(cell); ids=cells[cell]
            expected=set()
            for i in range(4):
                for j in range(i+1,4):
                    a,b=int(ids[i]),int(ids[j])
                    if signed[a]*signed[b]<0:expected.add(tuple(sorted((a,b))))
            keys=[tuple(e) for e in item['edges']]; assert len(keys) in (3,4) and len(set(keys))==len(keys) and set(keys)==expected
            xyz=[]; vv=[]; pp=[]
            for a,b in keys:
                t=float(signed[a]/(signed[a]-signed[b]))
                xyz.append((1-t)*points[a]+t*points[b]);vv.append((1-t)*velocity[:,a,:]+t*velocity[:,b,:]);pp.append((1-t)*pressure[:,a]+t*pressure[:,b])
            xyz=np.array(xyz);vv=np.stack(vv,axis=1);pp=np.stack(pp,axis=1)
            assert np.max(np.abs((xyz-center)@normal))<1e-9
            assert np.max(np.linalg.norm(xyz-center,axis=1))<=cut['selection_radius_source']
            for a,b in zip(keys,keys[1:]+keys[:1],strict=True):topology[tuple(sorted((a,b)))]+=1
            xc=xyz.mean(axis=0);vc=vv.mean(axis=1);pc=pp.mean(axis=1)
            for i in range(len(keys)):
                j=(i+1)%len(keys); qxyz=np.stack([xc,xyz[i],xyz[j]])
                a=float(np.linalg.norm(np.cross(qxyz[1]-qxyz[0],qxyz[2]-qxyz[0]))/2);assert a>0
                v3=np.stack([vc,vv[:,i,:],vv[:,j,:]],axis=1);p3=np.stack([pc,pp[:,i],pp[:,j]],axis=1)
                area+=a;flux+=a*np.mean(v3@normal,axis=1);psum+=a*np.mean(p3,axis=1)
                # Three-point Gaussian rule is exact through degree two.
                bary=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
                quadrature.append((a,np.einsum('qj,tjk->tqk',bary,v3),np.einsum('qj,tj->tq',bary,p3)))
        expected=[tuple(x) for x in loop['edge_keys']]
        boundary={tuple(sorted((a,b))) for a,b in zip(expected,expected[1:]+expected[:1],strict=True)}
        assert max(topology.values())==2 and {e for e,n in topology.items() if n==1}==boundary
        np.testing.assert_allclose(area,loop['area_source_squared'],rtol=1e-9,atol=1e-12)
        means=psum/area;v0=vdiff=p0=pdiff=0.
        for a,vq,pq in quadrature:
            v0+=a/3*np.sum(vq[0]**2);vdiff+=a/3*np.sum((vq[2]-vq[0])**2)
            p0+=a/3*np.sum((pq[0]-means[0])**2);pdiff+=a/3*np.sum(((pq[2]-means[2])-(pq[0]-means[0]))**2)
        assert v0>0 and p0>0
        relv=float(np.sqrt(vdiff/v0));relp=float(np.sqrt(pdiff/p0))
        names=('LAD','LCX') if cut['name']=='LAD' else ('RCA',)
        indices=[i for i,p in enumerate(ports) if not p['is_inlet'] and p['name'].startswith(names)]
        assert [ports[i]['label'] for i in indices]==result['outlet_labels']
        out=outward[np.ix_([0,100,200],indices)];total=out.sum(axis=1);den=np.maximum(np.abs(flux),np.abs(out).sum(axis=1));flowrel=np.abs(flux-total)/den
        checks={'velocity_endpoint':relv<=.01,'pressure_endpoint':relp<=.01,'all_three_fluxes':bool(np.all(flowrel<=.01))}
        assert checks==result['gates']
        np.testing.assert_allclose([area,*flux,*means,relv,relp,*flowrel],
                                   [result['section_area_source_squared'],*result['flow_source'],*result['mean_pressure_source'],result['velocity_endpoint_relative_l2'],result['pressure_endpoint_mean_free_relative_l2'],*result['flow_mismatch_relative']],rtol=1e-7,atol=1e-10)
        maximum=max(maximum,abs(relv-result['velocity_endpoint_relative_l2']),abs(relp-result['pressure_endpoint_mean_free_relative_l2']))
        checked.append({'name':cut['name'],'polygons':len(selected_cells),'area':area,'flow_source':flux.tolist(),
                        'velocity_endpoint_relative_l2':relv,'pressure_endpoint_mean_free_relative_l2':relp,
                        'flow_mismatch_relative':flowrel.tolist(),'gates':checks})
    result={'schema':'coronary-cut-fields-audit-v1','passed':True,'diagnostic_sha256':sha(args.run/'result.json'),
            'audit_script_sha256':sha(__file__),'cases':checked,'max_absolute_endpoint_error_difference':maximum,
            'physical_units_verified':False,'timestamps_verified':False,'closed_subdomain_constructed':False,
            'clinical_validation':False,'reserved_evaluation_loaded':False,
            'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.run/'audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result))


if __name__=='__main__':main()
