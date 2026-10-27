#!/usr/bin/env python3
"""Scalar recheck of saved-mode localization, topology and similarities."""
from collections import deque
import gzip,json,math,resource,time
import numpy as np
from audit_pressure_oblique_wall_velocity_f64 import ratios
from audit_sparse_pressure_replay import W
from analyze_pressure_oblique_mode_localization import ROOT,DATA,MODES,MODE_AUDIT,GROWTH,GROWTH_AUDIT,TIMED,OUT as RUN,sha
DEST=DATA/'pressure-oblique-mode-localization-audit-v1'
def gz(path,columns):
 with gzip.open(path,'rb') as f:return np.frombuffer(f.read(),dtype='<f8').reshape(-1,columns)
def main():
 DEST.mkdir();start=time.monotonic();result=json.loads((RUN/'results.json').read_text());mr=json.loads((MODES/'run.json').read_text());ma=json.loads(MODE_AUDIT.read_text());gr=json.loads((GROWTH/'run.json').read_text());ga=json.loads(GROWTH_AUDIT.read_text());tr=json.loads((TIMED/'run.json').read_text());assert result['integrity_passed'] and ma['status']=='passed' and ma['run_sha256']==sha(MODES/'run.json')==result['mode_run_sha256'] and sha(MODE_AUDIT)==result['mode_audit_sha256'] and ga['status']=='passed' and ga['run_sha256']==sha(GROWTH/'run.json')==result['growth_run_sha256'] and sha(GROWTH_AUDIT)==result['growth_audit_sha256'] and sha(TIMED/'run.json')==result['timed_run_sha256']
 for f,h in result['source_sha256'].items():
  assert sha(RUN/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_mode_localization.py':assert sha(ROOT/f)==h
 records={};vectors={};bases={}
 for factor in (2,4):
  name=f'{factor}x-wall_velocity';m=MODES/name;grow=GROWTH/f'{factor}x';source=TIMED/f'fractional-16-{factor}x-cpu';assert ma['results'][name]['verified_amplifying_mode'] and ma['results'][name]['selected_mode']['independent_fd_residual']<=1e-6
  for base,key,record in ((m,name,mr),(grow,f'{factor}x',gr),(source,source.name,tr)):
   for f,h in record['cases' if record is not tr else 'runs'][key]['outputs'].items():assert sha(base/f)==h
  report=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);nx,ny,nz=report['dimensions'];plane=nx*ny;base=idx[idx<plane];lookup={int(d):i for i,d in enumerate(base)};vec=gz(m/'eigenvector.f64.gz',2);assert len(vec)==len(base)*19
  applied,scaled,_=ratios(nodes,report,'wall_velocity');scaled0={int(d%plane) for d in scaled};ghosts={int(d%plane) for d in nodes[:,0]};assert len(scaled0)==1
  energies=[math.fsum(float(vec[i*19+q,0])**2+float(vec[i*19+q,1])**2 for q in range(19)) for i in range(len(base))];total=math.fsum(energies);assert abs(total-1)<1e-10
  groups={'scaled_ghost_norm_fraction':math.fsum(energies[i] for i,d in enumerate(base) if int(d) in scaled0),'other_ghost_norm_fraction':math.fsum(energies[i] for i,d in enumerate(base) if int(d) in ghosts and int(d) not in scaled0),'interior_norm_fraction':math.fsum(energies[i] for i,d in enumerate(base) if int(d) not in ghosts)}
  graph=[set() for _ in base]
  for i,raw in enumerate(src[idx<plane]):
   for v in raw:
    j=lookup[int(idx[int(v)//19]%plane)];graph[i].add(j);graph[j].add(i)
  distance=[-1]*len(base);queue=deque([lookup[next(iter(scaled0))]]);distance[queue[0]]=0
  while queue:
   i=queue.popleft()
   for j in graph[i]:
    if distance[j]<0:distance[j]=distance[i]+1;queue.append(j)
  cumulative={str(k):math.fsum(energies[i] for i,d in enumerate(distance) if 0<=d<=k) for k in (0,1,2,4,8)};stored=result['results'][name];errors=[abs(groups[k]-stored[k]) for k in groups]+[abs(cumulative[k]-stored['within_graph_hops'][k]) for k in cumulative]+[abs(math.fsum(energies[i] for i,d in enumerate(distance) if d<0)-stored['unreachable_norm_fraction'])]
  for top in stored['top_cells']:
   i=lookup[top['dense']];errors.append(abs(energies[i]-top['population_norm_fraction']));assert distance[i]==top['graph_distance']
  similarities={}
  for point in ('before-mach','mach'):
   a=gz(grow/('baseline-'+point+'.f64.gz'),19);b=gz(grow/('candidate-'+point+'.f64.gz'),19);assert np.isfinite(a).all() and np.isfinite(b).all() and np.all(a+W>0) and np.all(b+W>0)
   delta=(b[idx<plane]-a[idx<plane]).reshape(-1);norm=math.sqrt(math.fsum(float(d)**2 for d in delta));real=math.fsum(float(vec[i,0])*float(d) for i,d in enumerate(delta));imag=math.fsum(float(vec[i,1])*float(d) for i,d in enumerate(delta));cosine=math.hypot(real,imag)/norm;v=stored['trajectory_difference'][point];errors.extend((abs(norm-v['population_difference_norm']),abs(cosine-v['absolute_right_mode_cosine'])));similarities[point]=cosine
  assert max(errors)<1e-12
  records[name]={'maximum_scalar_discrepancy':max(errors),'trajectory_cosines':similarities,'scaled_ghost_norm_fraction':groups['scaled_ghost_norm_fraction'],'verified':True};vectors[factor]=vec;bases[factor]=base
 assert np.array_equal(bases[2],bases[4]);a=vectors[2];b=vectors[4];real=math.fsum(float(x[0])*float(y[0])+float(x[1])*float(y[1]) for x,y in zip(a,b));imag=math.fsum(float(x[0])*float(y[1])-float(x[1])*float(y[0]) for x,y in zip(a,b));overlap=math.hypot(real,imag);assert abs(overlap-result['mode_overlap_magnitude'])<1e-12
 out={'schema':'pressure-oblique-mode-localization-audit-v1','status':'passed','audit_integrity':'passed','analysis_sha256':sha(RUN/'results.json'),'audit_script_sha256':sha(ROOT/'scripts/audit_pressure_oblique_mode_localization.py'),'results':records,'mode_overlap_magnitude':overlap,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':'passed','overlap':overlap,'results':records}))
if __name__=='__main__':main()
