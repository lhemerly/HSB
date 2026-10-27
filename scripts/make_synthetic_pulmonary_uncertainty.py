#!/usr/bin/env python3
"""Create the fixed factorial toy shunt manifest, without patient inputs."""
import argparse,copy,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'examples/synthetic-circuit-http-manifest.json'
PVR=[('p05',0.5),('p4',4.),('p10',10.)]
RV=[('r05',0.5),('r1',1.),('r15',1.5)]
def build(refined=False):
 raw=SOURCE.read_bytes();base=json.loads(raw);nominal=next(s for s in base['scenarios'] if s['id']=='nominal')
 out=copy.deepcopy(base);out['case_id']='synthetic-pulmonary-rv-factorial';out['source_description']='Uncalibrated synthetic toy shunt with declared pulmonary resistance and right ventricular elastance factors; no patient data.'
 out['source_revision']='synthetic-source-sha256:'+hashlib.sha256(raw).hexdigest();out['include_directional_transfers']=True;out['scenarios']=[]
 for pn,p in PVR:
  for rn,r in RV:
   s=copy.deepcopy(nominal);s['id']=f'{pn}_{rn}'
   for d in ('forward_resistance_pa_s_per_m3','reverse_resistance_pa_s_per_m3'):s['connections'][5][d]*=p
   s['compartments'][4]['pressure_law']['maximum_elastance_pa_per_m3']*=r
   out['scenarios'].append(s)
 cfg=out['plan']['integrator'];cfg['maximum_attempts']=1_000_000
 if refined:cfg.update({'maximum_step_s':.002,'relative_tolerance':1e-9,'absolute_tolerance_m3':1e-15})
 return out
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--refined',action='store_true');a=p.parse_args()
 with a.output.open('x') as f:json.dump(build(a.refined),f,indent=2,allow_nan=False);f.write('\n')
