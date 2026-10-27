#!/usr/bin/env python3
"""Post-hoc pressure error components and linkwise cap interpolation."""
import json,sys
from pathlib import Path
import numpy as np

def inputs(root):
 d=root/'data/direct-flow-validation';hold=d/'fractional-angle-holdout-v1';timed=d/'fractional-angle-timestep-v1';bound=d/'fractional-bound-sensitivity-v1'
 for policy in ('floor25','floor50','uniform'):
  for factor in (1,2,4):
   for backend in ('cpu','vulkan'):
    if policy=='floor25':
     path=hold/f'fractional-16-{backend}' if factor==1 else timed/f'fractional-16-{factor}x-{backend}'
    else:path=bound/f'{policy}-16-{factor}x-{backend}'
    yield f'{policy}-{factor}x-{backend}',path

def main():
 if len(sys.argv)!=3:raise SystemExit('usage: fractional_pressure_error_decomposition ROOT NEW_OUTPUT_DIR')
 root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir();results={}
 for name,path in inputs(root):
  r=json.loads((path/'report.json').read_text());n=r['n'];assert n==16 and r['orientation']=='holdout' and r['steps'] in (363,726,1452);h=r['spacing_m'];dt=r['timestep_s'];nx,ny,_=r['dimensions'];idx=np.fromfile(path/'indices.u32','<u4');original=np.fromfile(path/'original.u8','u1');nodes=np.fromfile(path/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(path/'fractions.f64','<f8').reshape(-1,2);fields=np.fromfile(path/'fields.f64','<f8').reshape(-1,4);assert len(idx)==len(fields) and len(nodes)==len(fractions)
  ix=idx%nx;iy=idx//nx%ny;x=(ix.astype('f8')+.5-nx/2+.17)*h;y=(iy.astype('f8')+.5-ny/2-.23)*h;ss=x*r['cos']+y*r['sin']+.008;select=(original[idx]!=0)&(ss>=.004)&(ss<=.012);reference=100*(.008-ss[select]);p=(fields[:,0]-r['density_kg_m3'])*(h/dt)**2/3;error=p[select]-reference;mean=float(error.mean());center=reference-reference.mean();den=float(center@center);beta=float((error@center)/den);linear=beta*center;residual=error-mean-linear;norm=float(reference@reference);total=float(error@error);squares={'constant':len(error)*mean**2,'axial':float(linear@linear),'residual':float(residual@residual)};assert abs(sum(squares.values())-total)<=1e-11*max(total,1e-20);caps={}
  at=np.searchsorted(idx,nodes[:,0]);inside=np.searchsorted(idx,nodes[:,1]);assert np.array_equal(idx[at],nodes[:,0]) and np.array_equal(idx[inside],nodes[:,1]);target=np.asarray(r['pressure_pa'])[nodes[:,2]-1];effective=fractions[:,1].astype('f4').astype('f8');true=fractions[:,0];
  for cap in (1,2):
   sel=nodes[:,2]==cap;caps[str(cap)]={}
   for label,alpha in [('effective',effective),('true_linear_proxy',true)]:
    deviation=(p[inside]+alpha*(p[at]-p[inside])-target)[sel];caps[str(cap)][label]={'mean_error_pa':float(deviation.mean()),'rms_error_pa':float(np.sqrt(np.mean(deviation**2))),'max_abs_error_pa':float(np.max(abs(deviation)))}
  maximum=max(v['effective']['max_abs_error_pa'] for v in caps.values());results[name]={'region_cells':len(error),'mean_pressure_error_pa':mean,'axial_profile_slope':1+beta,'raw_relative_error':float(np.sqrt(total/norm)),'mean_free_relative_error':float(np.linalg.norm(error-mean)/np.sqrt(norm)),'squared_error_shares':{k:float(v/total) if total else 0. for k,v in squares.items()},'cap_nodes':len(nodes),'clamped_nodes':r['clamped_nodes'],'caps':caps,'effective_cap_check_passed':bool(maximum<=1e-4)}
 (out/'results.json').write_text(json.dumps({'schema':'fractional-pressure-error-decomposition-v1','cases':results},indent=2)+'\n');print(json.dumps({'cases':len(results),'effective_cap_failures':[k for k,v in results.items() if not v['effective_cap_check_passed']]}))
if __name__=='__main__':main()
