#!/usr/bin/env python3
"""Exact rational cap/wall ordering and saved corner-source audit."""
from array import array
from collections import Counter
from fractions import Fraction as F
import hashlib,json,resource,shutil,sys,time
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';BASE=DATA/'pressure-cap-wall-phase-v1';SWEEP=DATA/'pressure-cap-wall-phase-audit-v1/audit.json';LINKS=DATA/'pressure-wall-phase-fields-audit-v1/audit.json';F64=DATA/'pressure-corner-link-f64-v1';F64_AUDIT=DATA/'pressure-corner-link-f64-audit-v2/audit.json';OUT=DATA/'pressure-corner-intersections-v1'
C=[(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),(1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),(0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)]
OP=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def read_array(path,kind):
 assert sys.byteorder=='little';a=array(kind);a.frombytes(path.read_bytes());return a
def crossing(x,y,dx,dy):
 assert 0<x<64 and 0<y<16
 events=[]
 if dx<0:events.append((-x/dx,'cap1'))
 if dx>0:events.append(((64-x)/dx,'cap2'))
 if dy<0:events.append((-y/dy,'wall'))
 if dy>0:events.append(((16-y)/dy,'wall'))
 events=[(t,s) for t,s in events if 0<t<=1];assert events
 t=min(v[0] for v in events);kinds=[kind for v,kind in events if v==t]
 label='tie' if len(kinds)>1 else kinds[0]
 return label,t,events
def load(case,run):
 path=BASE/case;row=run['runs'][case]
 for f in ('report.json','original.u8','mask.u8','indices.u32','sources.u32','nodes.u32','fractions.f64'):
  assert sha(path/f)==row['outputs'][f]
 report=json.loads((path/'report.json').read_text());idx=read_array(path/'indices.u32','I');src=read_array(path/'sources.u32','I');flat=read_array(path/'nodes.u32','I');nodes={int(flat[i]):(int(flat[i+1]),int(flat[i+2])) for i in range(0,len(flat),3)};orig=(path/'original.u8').read_bytes();pos={int(v):i for i,v in enumerate(idx)};assert len(src)==19*len(idx) and len(nodes)*3==len(flat)
 return report,idx,src,nodes,orig,pos
def main():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2));OUT.mkdir();start=time.monotonic()
 files=['docs/pressure-corner-intersection-plan.md','scripts/audit_pressure_corner_intersections.py','crates/hemo-solver-3d/examples/pressure_cap_wall_phase.rs'];sources={}
 for f in files:
  dst=OUT/'sources'/f;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,dst);sources[f]=sha(dst)
 run=json.loads((BASE/'run.json').read_text());sweep=json.loads(SWEEP.read_text());links=json.loads(LINKS.read_text());f64run=json.loads((F64/'run.json').read_text());f64audit=json.loads(F64_AUDIT.read_text())
 assert sweep['status']=='failed' and sweep['audit_integrity']=='passed' and sweep['run_sha256']==sha(BASE/'run.json') and links['integrity_passed'] and links['run_sha256']==sha(BASE/'run.json') and f64audit['status']=='passed' and f64audit['audit_integrity']=='passed' and f64audit['run_sha256']==sha(F64/'run.json')
 # Three hand-derived cases independently exercise cap, exact tie, and wall order.
 assert crossing(F(1,2),F(1527,100),-1,1)[0]=='cap1'
 assert crossing(F(1,2),F(31,2),-1,1)[0]=='tie'
 assert crossing(F(6367,100),F(27,100),1,-1)[0]=='wall'
 rows=[];counts=Counter();counterfactual_conflicts=0
 for cap,px in [('x0',F(0)),('x17',F(17,100))]:
  cache={}
  for phase,py in [('y0',F(0)),('ym23',F(-23,100))]:
   name=f'{cap}_{phase}-1x-cpu';a=load(name,run);cache[phase]=a
   for factor in (1,2,4):
    for backend in ('cpu','vulkan'):
     other=f'{cap}_{phase}-{factor}x-{backend}';b=load(other,run);assert b[0]['phase_x_h']==float(px) and b[0]['phase_y_h']==float(py) and b[0]['time_factor']==factor and b[0]['backend']==backend
     for f in ('original.u8','mask.u8','indices.u32','sources.u32','nodes.u32','fractions.f64'):assert run['runs'][name]['outputs'][f]==run['runs'][other]['outputs'][f]
  changes=links['checks'][cap]['changed_links'];assert len(changes)==8
  for change in changes:
   cell=change['cell'];q=change['incoming_direction_index'];dx,dy,dz=(-z for z in C[q]);assert dz==0 and abs(dx)==abs(dy)==1
   observations={}
   for phase,py in [('y0',F(0)),('ym23',F(-23,100))]:
    r,idx,src,nodes,original,pos=cache[phase];nx,ny,_=r['dimensions'];dense=(cell[2]*ny+cell[1])*nx+cell[0];assert original[dense] and dense in pos
    # Fixture coordinates, expressed exactly in cell spacings.
    x=F(2*cell[0]+1-nx,2)+px+32;y=F(2*cell[1]+1-ny,2)+py+8
    kind,t,events=crossing(x,y,dx,dy);value=src[19*pos[dense]+q];source_dense=int(idx[value//19]);source_q=int(value%19);source_xyz=[source_dense%nx,(source_dense//nx)%ny,source_dense//(nx*ny)];saved=change['unshifted_source' if phase=='y0' else 'shifted_source'];assert source_xyz+[source_q]==saved
    actual='bounce' if source_dense==dense and source_q==OP[q] else ('cap'+str(nodes[source_dense][1]) if source_dense in nodes and source_q==q else 'other')
    expected='bounce' if kind in ('wall','tie') else kind;consistent=actual==expected;counts[f'{cap}_{phase}_{kind}_{actual}']+=1
    observations[phase]={'physical_x_cells':str(x),'physical_y_cells':str(y),'crossings':[{'fraction':str(t0),'boundary':kind0} for t0,kind0 in events],'first_fraction':str(t),'first_boundary':kind,'saved_source':source_xyz+[source_q],'saved_behavior':actual,'matches_fixture_convention':consistent}
   if cap=='x0' and observations['ym23']['first_boundary'].startswith('cap') and observations['y0']['saved_behavior']=='bounce':counterfactual_conflicts+=1
   rows.append({'cap_phase':cap,'cell':cell,'incoming_direction_index':q,'observations':observations})
 assert all(o['matches_fixture_convention'] for row in rows for o in row['observations'].values())
 for factor in (1,2,4):
  for mode in ('unchanged','rerouted'):
   name=f'{factor}x-{mode}';p=F64/name;row=f64run['cases'][name];assert sha(p/'report.json')==row['outputs']['report.json'];record=json.loads((p/'report.json').read_text());assert len(record['changed_links'])==8
   reference_report=json.loads((BASE/f'x0_ym23-{factor}x-cpu'/'report.json').read_text());nx,ny,_=reference_report['dimensions'];expected=[]
   for v in links['checks']['x0']['changed_links']:
    dense=lambda p:(p[2]*ny+p[1])*nx+p[0];old=v['shifted_source'];new=v['unshifted_source'];expected.append([dense(v['cell']),v['incoming_direction_index'],dense(old[:3]),old[3],dense(new[:3]),new[3]])
   assert sorted(record['changed_links'])==sorted(expected)
 out={'schema':'pressure-corner-intersections-v1','input_run_sha256':sha(BASE/'run.json'),'sweep_audit_sha256':sha(SWEEP),'link_audit_sha256':sha(LINKS),'f64_run_sha256':sha(F64/'run.json'),'f64_audit_sha256':sha(F64_AUDIT),'source_sha256':sources,'classification_counts':dict(counts),'x0_counterfactual_cap_first_redirected_to_bounce':counterfactual_conflicts,'rows':rows,'integrity_passed':True,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (OUT/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'integrity_passed':True,'counts':dict(counts),'x0_cap_first_reroutes':counterfactual_conflicts}))
if __name__=='__main__':main()
