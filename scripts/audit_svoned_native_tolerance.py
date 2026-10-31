#!/usr/bin/env python3
"""Audit the informed native-tolerance follow-up and its two-window diagnostic."""
import argparse
import json
import math
from pathlib import Path
import re
import audit_svoned_reservoir_coupling as pulse
import audit_svoned_reservoir_replay as replay
import audit_svoned_reservoir_tolerance as tolerance

FIXTURE='50818bc5bce86308d948914fd330c4989244fd11ddf044e382a59018564485fe'


def audit(base,control,old_diagnostic,replay_log,protocol,native_log):
    _,_,_,base_configs=pulse.read(base)
    if len(base_configs)!=1 or base_configs[0]['fixture_sha256']!='5d56593ac78b06670d928fced161da42c186e10c651406799e771f89489e05f4':raise ValueError('wrong baseline fixture')
    windows,failures,summaries,configs=pulse.read(control)
    if len(configs)!=1 or configs[0]['fixture_sha256']!=FIXTURE or configs[0]['windows']!=400 or float(configs[0]['flow_tolerance'])!=1e-8:raise ValueError('wrong control configuration')
    comparison=tolerance.audit(base,control,old_diagnostic)
    if comparison['status']!='passed':raise ValueError('control did not pass')
    fresh=replay.audit(control,replay_log)
    if not fresh['exact']:raise ValueError('fresh replay mismatch')
    lines=protocol.read_text().splitlines();types=[l.split()[0] for l in lines if l.strip()]
    if types.count('READY')!=1 or types.count('TRIAL')!=32 or types.count('OK')!=32 or types.count('STATE')!=1 or 'FAIL' in types:raise ValueError('diagnostic protocol')
    state=next(l for l in lines if l.startswith('STATE ')).split()
    if len(state)!=106:raise ValueError('diagnostic state')
    vals=[float(x) for x in state[1:]]
    if not all(math.isfinite(x) for x in vals):raise ValueError('nonfinite diagnostic state')
    expected=windows[1]['native1']
    exact=vals[:3]==list(map(float,expected[:3])) and vals[3:]==list(map(float,expected[3]))
    text=native_log.read_text()
    if 'Newton not converged' in text or 'transaction worker:' in text:raise ValueError('diagnostic native failure')
    groups=[];current=[]
    for m in re.finditer(r'iter: (\d+) normf: ([\d.eE+-]+) norms: ([\d.eE+-]+)',text):
        i=int(m[1]);pair=(float(m[2]),float(m[3]))
        if not all(math.isfinite(x) for x in pair):raise ValueError('nonfinite residual')
        if i==0 and current:groups.append(current);current=[]
        current.append((i,*pair))
    if current:groups.append(current)
    if len(groups)!=64:raise ValueError('incomplete native iteration history')
    flow=max(g[-1][1] for g in groups);area=max(g[-1][2] for g in groups)
    checks={'state_exact':exact,'fresh_replay_exact':fresh['exact'],'comparison':comparison['status']=='passed',
            'all_recorded_native_residuals_below_threshold':all(g[-1][1]<1e-10 and g[-1][2]<1e-10 for g in groups)}
    return {'checks':checks,'native_substeps':len(groups),'max_final_native_flow_residual':flow,
            'max_final_native_area_residual':area,'comparison':comparison,'fresh_replay':fresh}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('baseline','control','old_diagnostic','replay','protocol','native_log','new_report'):p.add_argument(name,type=Path)
    a=p.parse_args();result=audit(a.baseline,a.control,a.old_diagnostic,a.replay,a.protocol,a.native_log)
    with a.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result,sort_keys=True))
    if not all(result['checks'].values()):raise SystemExit('native tolerance audit failed')

if __name__=='__main__':main()
