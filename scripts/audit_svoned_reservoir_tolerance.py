#!/usr/bin/env python3
"""Record tolerance-control outcome, including incomplete runs."""
import argparse
import json
from pathlib import Path
import audit_svoned_reservoir_coupling as pulse
import audit_svoned_reservoir_temporal as temporal


def audit(baseline_path,tight_path,diagnostic_path):
    base,_,_,bc=pulse.read(baseline_path);br=pulse.audit(*pulse.read(baseline_path))
    tw,tf,ts,tc=pulse.read(tight_path);tr=pulse.audit(tw,tf,ts,tc)
    if not bc or bc[0].get('windows')!=400 or float(bc[0].get('flow_tolerance',1e-6))!=1e-6 or not all(br['checks'].values()):raise ValueError('invalid baseline')
    if not tc or tc[0].get('windows')!=400 or float(tc[0].get('flow_tolerance',0))!=1e-8:raise ValueError('invalid tight configuration')
    lines=diagnostic_path.read_text().splitlines()
    diag=[json.loads(l.split('TOLERANCE_TRIAL ',1)[1]) for l in lines if 'TOLERANCE_TRIAL ' in l]
    fail=[json.loads(l.split('TOLERANCE_FAILURE ',1)[1]) for l in lines if 'TOLERANCE_FAILURE ' in l]
    if tr['status']=='complete':
        groups={0:temporal.samples(base,400,400),1:temporal.samples(tw,400,400)}
        diff={key:float(max(abs(x[key]-y[key])/scale for x,y in zip(groups[0],groups[1])) ) for key,scale in temporal.SCALES.items()}
        passed=all(v<0.002 for v in diff.values()) and all(tr['checks'].values())
        return {'status':'passed' if passed else 'failed','tight_audit':tr,'differences':diff}
    if len(tf)!=1 or len(fail)!=1 or len(diag)!=32 or fail[0]['time']!=0.0005:raise ValueError('incomplete diagnostic')
    if tf[0]['step']!=2 or 'did not converge' not in fail[0]['error']:raise ValueError('unexpected failure')
    return {'status':'incomplete','accepted_windows':len(tw),'failure':tf[0],
            'trials':len(diag),'best_absolute_residual_cm3_s':min(abs(x['residual']) for x in diag),
            'last_trial':diag[-1],'tight_audit':tr,'differences':None}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('baseline',type=Path);p.add_argument('tight',type=Path);p.add_argument('diagnostic',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();r=audit(a.baseline,a.tight,a.diagnostic)
    with a.new_report.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(r,sort_keys=True))
    if r['status']!='passed':raise SystemExit('tolerance control failed or incomplete')

if __name__=='__main__':main()
