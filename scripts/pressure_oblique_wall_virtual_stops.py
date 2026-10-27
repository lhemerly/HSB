#!/usr/bin/env python3
"""Localize the first saved nonpositive wall-virtual populations."""
import gzip,json,math,sys
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import C,W
from run_pressure_oblique_blend_diagnostic import ROOT,sha

def read(path):
 with gzip.open(path,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,19)
def main():
 runroot=Path(sys.argv[1]);out=Path(sys.argv[2]);assert sha(runroot/'run.json')==sys.argv[3];run=json.loads((runroot/'run.json').read_text());cases={};offset=float(np.float32(W.sum()-1.))
 for key in ('n16-2x-virtual','n16-4x-virtual'):
  meta=run['cases'][key];source=ROOT/meta['source'];case=runroot/key;rec=json.loads((case/'report.json').read_text());assert rec['stopped_reason']=='nonpositive' and sha(runroot/(key+'.stdout'))==meta['stdout_sha256'] and rec==json.loads((runroot/(key+'.stdout')).read_text())
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  for f in ('before.f64.gz','terminal.f64.gz'):assert sha(case/f)==rec['outputs'][f]
  r=json.loads((source/'report.json').read_text());plane=r['dimensions'][0]*r['dimensions'][1];idx=np.fromfile(source/'indices.u32','<u4');base=idx[idx<plane];original=np.fromfile(source/'original.u8','u1');physical=original[base].astype(bool);virtual={v['cell'] for v in rec['virtual_links']};caps={v['cell'] for v in rec['cap_links']};walls={v['cell'] for v in rec['wall_links']}
  def evaluate(state):
   assert len(state)==len(base) and np.isfinite(state[physical]).all();least=(math.inf,None,None);max_mach=0.;above=0;bad=[]
   for row in np.flatnonzero(physical):
    values=state[row];density=1+offset+math.fsum(float(v) for v in values);assert density!=0.;u=[math.fsum(float(values[q])*int(C[q,k]) for q in range(19))/density for k in range(3)];mach=math.sqrt(3*sum(v*v for v in u));max_mach=max(max_mach,mach);above+=mach>.15
    for q in range(19):
     v=float(values[q])+float(W[q]);cell=int(base[row])
     if v<least[0]:least=(v,cell,q)
     if v<=0:bad.append({'cell':cell,'direction':q,'population':v,'virtual_pressure_cell':cell in virtual,'pressure_link_cell':cell in caps,'interpolated_wall_cell':cell in walls})
   return {'minimum_population':least[0],'minimum_cell':least[1],'minimum_direction':least[2],'maximum_mach':max_mach,'over_mach_cells':above,'nonpositive':bad}
  before=evaluate(read(case/'before.f64.gz'));terminal=evaluate(read(case/'terminal.f64.gz'));assert not before['nonpositive'] and before['maximum_mach']<=.15 and terminal['nonpositive'] and abs(terminal['maximum_mach']-rec['terminal_mach'])<=1e-12
  cases[key]={'steps_completed':rec['steps_completed'],'steps_requested':rec['steps_requested'],'before':before,'terminal':terminal}
 result={'schema':'pressure-oblique-wall-virtual-stop-v1','run_sha256':sha(runroot/'run.json'),'script_sha256':sha(Path(__file__)),'plan_sha256':sha(ROOT/'docs/pressure-oblique-wall-virtual-stop-plan.md'),'cases':cases}
 with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(cases,indent=2))
if __name__=='__main__':main()
