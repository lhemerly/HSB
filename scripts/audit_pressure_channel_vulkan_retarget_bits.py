#!/usr/bin/env python3
"""Bit-level audit of every stored f64 trajectory value and final cell."""
import hashlib,json,struct
from pathlib import Path
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-vulkan-retarget-v1';OLD=ROOT/'pressure-channel-circulation-spatial-v1'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def compare(a,b,path):
 if type(a)!=type(b):return path+': type mismatch'
 if isinstance(a,float):return None if struct.pack('<d',a)==struct.pack('<d',b) else path+': f64 bits differ'
 if isinstance(a,dict):
  if a.keys()!=b.keys():return path+': keys differ'
  for k in a:
   bad=compare(a[k],b[k],path+'.'+k)
   if bad:return bad
  return None
 if isinstance(a,list):
  if len(a)!=len(b):return path+': length differs'
  for i,(x,y) in enumerate(zip(a,b)):
   bad=compare(x,y,f'{path}[{i}]')
   if bad:return bad
  return None
 return None if a==b else path+': value differs'
def main():
 run=json.loads((RUN/'results.json').read_text());old=json.loads((OLD/'results.json').read_text());oldrows={r['name']:r for r in old['rows']};cases={}
 for row in run['rows']:
  name=row['name'];case=row['case'];backend=row['backend'];archive=OLD/(case+'-'+backend);folder=RUN/name;prior=oldrows[case+'-'+backend];base=json.loads((archive/'report.json').read_text());rep=json.loads((folder/'report.json').read_text());errors=[]
  for key in ('records','final_cells','initial_circuit_volume_m3','initial_vessel_volume_m3','initial_pressure_pa','collision_source_reference_mass_kg','collision_source_accumulated_kg'):
   bad=compare(rep[key],base[key],key)
   if bad:errors.append(bad)
  checks={'numeric_bits':not errors,'report_hash':sha(folder/'report.json')==row['files']['report.json'],'prior_report_hash':sha(archive/'report.json')==prior['files']['report.json'],'initial_field':sha(folder/'initial.f32')==prior['files']['initial.f32'],'final_field':sha(folder/'final.f32')==prior['files']['final.f32']};cases[name]={'passed':all(checks.values()),'checks':checks,'first_differences':errors[:8]}
 result={'schema':'pressure-channel-vulkan-retarget-bit-audit-v1','passed':len(cases)==10 and all(x['passed'] for x in cases.values()),'cases':cases,'campaign_sha256':sha(RUN/'results.json'),'prior_campaign_sha256':sha(OLD/'results.json'),'audit_sha256':sha(Path(__file__))};Path('docs/evidence/pressure-channel-vulkan-retarget-bit-audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
