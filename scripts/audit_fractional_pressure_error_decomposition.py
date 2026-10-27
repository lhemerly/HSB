#!/usr/bin/env python3
"""Independently rebuild pressure components from archived populations."""
import json,sys
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import W
from fractional_pressure_error_decomposition import inputs

def main():
 if len(sys.argv)!=4:raise SystemExit('usage: audit_fractional_pressure_error_decomposition ROOT RESULTS_JSON NEW_DIR')
 root=Path(sys.argv[1]);output=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir();saved=json.loads(output.read_text())['cases'];d=root/'data/direct-flow-validation';ha=json.loads((d/'fractional-angle-holdout-audit-v1/audit.json').read_text());ta=json.loads((d/'fractional-angle-timestep-audit-v1/audit.json').read_text());ba=json.loads((d/'fractional-bound-sensitivity-audit-v1/audit.json').read_text());assert len(saved)==18;max_component_difference=0.;max_density_difference=0.;failures=[]
 for name,path in inputs(root):
  row=saved[name];r=json.loads((path/'report.json').read_text());nx,ny,_=r['dimensions'];h=r['spacing_m'];dt=r['timestep_s'];idx=np.fromfile(path/'indices.u32','<u4');orig=np.fromfile(path/'original.u8','u1');nodes=np.fromfile(path/'nodes.u32','<u4').reshape(-1,3);fr=np.fromfile(path/'fractions.f64','<f8').reshape(-1,2);pop=np.fromfile(path/'final.f32','<f4').reshape(-1,19).astype('f8');stored=np.fromfile(path/'fields.f64','<f8').reshape(-1,4);assert len(idx)==len(pop)==len(stored)
  rho=(pop+W).sum(axis=1)*r['density_kg_m3'];max_density_difference=max(max_density_difference,float(np.max(abs(rho-stored[:,0]))));assert np.max(abs(rho-stored[:,0]))<=1e-9;pressure=(rho-r['density_kg_m3'])*(h/dt)**2/3
  xyz=idx.astype('i8');x=(xyz%nx+.5-nx/2+.17)*h;y=(xyz//nx%ny+.5-ny/2-.23)*h;ss=x*r['cos']+y*r['sin']+.008;selected=(orig[idx]>0)&(ss>=.004)&(ss<=.012);ref=100*(.008-ss[selected]);p=pressure[selected];e=p-ref;design=np.column_stack((np.ones(len(e)),ref-ref.mean()));coefs=np.linalg.lstsq(design,e,rcond=None)[0];res=e-design@coefs;total=float(e@e);norm=float(ref@ref);terms=[len(e)*coefs[0]**2,coefs[1]**2*float(design[:,1]@design[:,1]),float(res@res)];assert abs(sum(terms)-total)<=1e-11*max(total,1e-20);expected={'mean_pressure_error_pa':float(coefs[0]),'axial_profile_slope':float(1+coefs[1]),'raw_relative_error':float(np.sqrt(total/norm)),'mean_free_relative_error':float(np.linalg.norm(e-e.mean())/np.sqrt(norm))};
  for k,v in expected.items():max_component_difference=max(max_component_difference,abs(row[k]-v));assert np.isclose(row[k],v,rtol=1e-8,atol=1e-9)
  for k,v in zip(('constant','axial','residual'),terms):assert np.isclose(row['squared_error_shares'][k],v/total if total else 0.,rtol=1e-8,atol=1e-9)
  policy,factor,backend=name.split('-');oldkey=(f'fractional-16-{backend}' if factor=='1x' else f'fractional-16-{factor}-{backend}') if policy=='floor25' else f'{policy}-16-{factor}-{backend}';prior=(ha if factor=='1x' else ta) if policy=='floor25' else ba;assert np.isclose(row['raw_relative_error'],prior['results'][oldkey]['pressure_error'],rtol=1e-8,atol=1e-9)
  where=np.searchsorted(idx,nodes[:,0]);inside=np.searchsorted(idx,nodes[:,1]);assert np.array_equal(idx[where],nodes[:,0]) and np.array_equal(idx[inside],nodes[:,1]);cap_s=np.where(nodes[:,2]==1,0.,.016);allxyz=nodes[:,:2].astype('i8');xx=(allxyz%nx+.5-nx/2+.17)*h;yy=(allxyz//nx%ny+.5-ny/2-.23)*h;node_s=xx*r['cos']+yy*r['sin']+.008;true=(cap_s-node_s[:,1])/(node_s[:,0]-node_s[:,1]);assert np.allclose(fr[:,0],true,rtol=0,atol=1e-12);target=np.asarray(r['pressure_pa'])[nodes[:,2]-1];effective=fr[:,1].astype('f4').astype('f8');assert row['clamped_nodes']==r['clamped_nodes'] and row['cap_nodes']==len(nodes)
  max_effective=0.
  for cap in (1,2):
   select=nodes[:,2]==cap
   for label,alpha in [('effective',effective),('true_linear_proxy',true)]:
    error=(pressure[inside]+alpha*(pressure[where]-pressure[inside])-target)[select];values={'mean_error_pa':float(error.mean()),'rms_error_pa':float(np.sqrt(np.mean(error**2))),'max_abs_error_pa':float(np.max(abs(error)))}
    for k,v in values.items():assert np.isclose(row['caps'][str(cap)][label][k],v,rtol=1e-8,atol=1e-9)
    if label=='effective':max_effective=max(max_effective,values['max_abs_error_pa'])
  assert row['effective_cap_check_passed']==(max_effective<=1e-4)
  if max_effective>1e-4:failures.append(name)
 result={'status':'passed' if not failures else 'failed','cases_checked':len(saved),'effective_cap_failures':failures,'maximum_density_difference_kg_m3':max_density_difference,'maximum_component_difference':max_component_difference,'scope':'Post-hoc pressure decomposition and linear link proxy on archived N=16 synthetic fields; not physical cap validation.'};(out/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
if __name__=='__main__':main()
