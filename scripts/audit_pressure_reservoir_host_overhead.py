#!/usr/bin/env python3
"""Audit exact trajectories, resource measurements and paired timings."""
import hashlib,json,statistics
from pathlib import Path
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-reservoir-host-overhead-v1';FROZEN=ROOT/'pressure-reservoir-vulkan-refinement-v1'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def main():
    run=json.loads((RUN/'results.json').read_text());old=json.loads((FROZEN/'results.json').read_text());prior={r['name']:r for r in old['rows']};issues=[];timings={}
    checks={'frozen_campaign':old['passed'] and sha(FROZEN/'results.json')==run['frozen_results_sha256'],
      'source_snapshot':all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items()),
      'current_source':all(sha(Path(p))==h for p,h in run['source_sha256'].items()),
      'binaries':sha(RUN/'baseline')==old['binary_sha256']==run['baseline_binary_sha256'] and sha(RUN/'candidate')==run['candidate_binary_sha256'],
      'build':run['build']['exit_code']==0 and run['build']['resource_passed'],'row_count':len(run['rows'])==16}
    for row in run['rows']:
        name=row['name'];f=prior[name];before=FROZEN/name;directory=RUN/row['directory'];p=directory/name
        if row['status']!='completed' or not row['resource_passed'] or not row['passed']:
            issues.append('run '+row['directory']);continue
        r=json.loads((p/'report.json').read_text());previous=json.loads((before/'report.json').read_text())
        if any(sha(before/k)!=h for k,h in f['files'].items()) or any(sha(p/k)!=h for k,h in row['files'].items()) or r!=row['report']:
            issues.append('file '+row['directory'])
        if sha(directory/(name+'.stdout'))!=row['stdout_sha256'] or sha(directory/(name+'.stderr'))!=row['stderr_sha256']:
            issues.append('log '+row['directory'])
        if r['records']!=previous['records'] or r['collision_source_accumulated_kg']!=previous['collision_source_accumulated_kg'] or sha(p/'initial.f32')!=f['files']['initial.f32'] or sha(p/'final.f32')!=f['files']['final.f32']:
            issues.append('trajectory '+row['directory'])
        if row['wall_s']>120 or row['peak_rss_kib']>2*1024**2 or row['timed_out'] or row['headroom_violation'] or row['rss_violation']:
            issues.append('limits '+row['directory'])
        if row['backend']=='vulkan' and (row['vram_samples']<=0 or row['total_vram_bytes']-row['peak_vram_bytes']<1024**3 or r['timing']['max_gpu_buffer_bytes']>128*1024**2 or r['backend']['backend']!='Vulkan' or r['backend']['device_type'] not in ('DiscreteGpu','IntegratedGpu') or r['timing']['channel_trials']!=2*r['steps']):
            issues.append('GPU '+row['directory'])
        timings.setdefault(name,{}).setdefault(row['variant'],[]).append(row['wall_s'])
    for name,variants in timings.items():
        if set(variants)!={'baseline','candidate'} or any(len(v)!=2 for v in variants.values()):issues.append('samples '+name);continue
        ratio=statistics.median(variants['candidate'])/statistics.median(variants['baseline'])
        if abs(ratio-run['timings'][name]['ratio'])>1e-12:issues.append('timing '+name)
    checks.update({'full_matrix':set(timings)=={'reversed-cpu','reversed-vulkan','reversed-492-cpu','reversed-492-vulkan'},'no_issues':not issues,'campaign':run['passed']})
    result={'schema':'pressure-reservoir-host-overhead-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'independent_timings':timings,
       'campaign_sha256':sha(RUN/'results.json'),'audit_sha256':sha(Path(__file__)),'clinical_acceptance':False}
    Path('docs/evidence/pressure-reservoir-host-overhead-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
