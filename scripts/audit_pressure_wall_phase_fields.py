#!/usr/bin/env python3
"""Scalar source-link and field-norm audit of saved wall-phase comparisons."""
from array import array
import hashlib,json,math,resource,shutil,sys,time
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';BASE=DATA/'pressure-cap-wall-phase-v1';ANALYSIS=DATA/'pressure-wall-phase-fields-v1';OUT=DATA/'pressure-wall-phase-fields-audit-v1'
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def read_array(path,kind):
 assert sys.byteorder=='little';a=array(kind);a.frombytes(path.read_bytes());return a
def poiseuille(y):
 h=.004;grad=100.;mu=.004;rho=1060.;t=.2
 terms=(math.sin(k*math.pi*y/h)*math.exp(-(mu/rho)*(k*math.pi/h)**2*t)/k**3 for k in range(1,4000,2))
 return grad*y*(h-y)/(2*mu)-4*grad*h*h/(mu*math.pi**3)*math.fsum(terms)
def position(i,nx,ny):return [i%nx,(i//nx)%ny,i//(nx*ny)]
def load(case,run):
 p=BASE/case;row=run['runs'][case]
 for f in ('original.u8','indices.u32','sources.u32','nodes.u32','fields.f64','report.json'):assert sha(p/f)==row['outputs'][f]
 r=json.loads((p/'report.json').read_text());idx=read_array(p/'indices.u32','I');src=read_array(p/'sources.u32','I');nodes=read_array(p/'nodes.u32','I');fields=read_array(p/'fields.f64','d');orig=(p/'original.u8').read_bytes();assert len(fields)==4*len(idx) and len(src)==19*len(idx) and len(nodes)%3==0
 return r,idx,src,nodes,fields,orig,{int(d):i for i,d in enumerate(idx)}
def main():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
 OUT.mkdir();start=time.monotonic();shutil.copyfile(ROOT/'scripts/audit_pressure_wall_phase_fields.py',OUT/'audit-script.py')
 result=json.loads((ANALYSIS/'results.json').read_text());run=json.loads((BASE/'run.json').read_text());assert result['integrity_passed'] and sha(BASE/'run.json')==result['input_run_sha256'] and len(run['runs'])==24
 for name,h in result['source_sha256'].items():assert sha(ANALYSIS/'sources'/name)==h
 checks={}
 for cap in ('x0','x17'):
  a=load(f'{cap}_y0-4x-cpu',run);b=load(f'{cap}_ym23-4x-cpu',run);r,idx,src,nodes,fields,orig,positions=a;rb,idxb,srcb,nodesb,fieldsb,origb,posb=b;assert orig==origb and r['dimensions']==rb['dimensions'] and r['phase_x_h']==rb['phase_x_h'] and r['phase_y_h']==0 and rb['phase_y_h']==-.23
  nx,ny,nz=r['dimensions'];dense=[i for i,v in enumerate(orig) if v];xcoord=lambda i:((i%nx)+.5-nx/2+r['phase_x_h'])*r['spacing_m']+.008
  central=[i for i in dense if .004<=xcoord(i)<=.012];assert len(central)==2048
  ycoord=lambda i:(((i//nx)%ny)+.5-ny/2)*r['spacing_m']+.002
  lookup={y:poiseuille(y) for y in {ycoord(i) for i in central}}
  norm=math.sqrt(math.fsum(lookup[ycoord(i)]**2 for i in central));pnorm=math.sqrt(math.fsum((100*(.008-xcoord(i)))**2 for i in central));scale=(r['spacing_m']/r['timestep_s'])**2/3
  velocity=math.sqrt(math.fsum((fields[4*positions[i]+q]-fieldsb[4*posb[i]+q])**2 for i in central for q in (1,2,3)))/norm
  pressure=math.sqrt(math.fsum(((fields[4*positions[i]]-fieldsb[4*posb[i]])*scale)**2 for i in central))/pnorm
  row=next(v for v in result['rows'] if v['cap_phase']==cap and v['factor']==4 and v['backend']=='cpu');assert abs(velocity-row['velocity_difference_common_reference_norm'])<1e-11 and abs(pressure-row['pressure_difference_common_reference_norm'])<1e-11
  differences=[]
  for i in dense:
   ia=positions[i];ib=posb[i]
   for q in range(19):
    va=src[19*ia+q];vb=srcb[19*ib+q];sa=(idx[va//19],va%19);sb=(idxb[vb//19],vb%19)
    if sa!=sb:differences.append({'cell':position(i,nx,ny),'incoming_direction_index':q,'unshifted_source':[*position(sa[0],nx,ny),sa[1]],'shifted_source':[*position(sb[0],nx,ny),sb[1]]})
  na={tuple(nodes[i:i+3]) for i in range(0,len(nodes),3)};nb={tuple(nodesb[i:i+3]) for i in range(0,len(nodesb),3)}
  assert len(differences)==result['topology'][cap]['changed_link_count'] and len(na-nb)==result['topology'][cap]['nodes_only_unshifted'] and len(nb-na)==result['topology'][cap]['nodes_only_shifted']
  checks[cap]={'velocity_difference_common_reference_norm':velocity,'pressure_difference_common_reference_norm':pressure,'changed_links':differences,'nodes_only_unshifted':[list(x) for x in sorted(na-nb)],'nodes_only_shifted':[list(x) for x in sorted(nb-na)]}
 out={'schema':'pressure-wall-phase-fields-audit-v1','analysis_sha256':sha(ANALYSIS/'results.json'),'run_sha256':sha(BASE/'run.json'),'audit_script_sha256':sha(OUT/'audit-script.py'),'checks':checks,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'integrity_passed':True,'clinical_validation':False}
 (OUT/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'integrity_passed':True,'wall_s':out['wall_s'],'link_counts':{k:len(v['changed_links']) for k,v in checks.items()}}))
if __name__=='__main__':main()
