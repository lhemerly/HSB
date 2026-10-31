#!/usr/bin/env python3
"""Audit deeper unmodified non-stabilized bifurcation time controls."""
import hashlib,json,sys
from pathlib import Path
import audit_svoned_bifurcation_native as base
import audit_svoned_bifurcation_advection as common
import audit_svoned_bifurcation_nostab as previous_audit
import derive_svoned_bifurcation_nostab_deeper as derive
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();DT=.01087

def main(manifest,out):
    m=json.loads(manifest.read_text());source=Path(m['input']);raw=source.read_bytes();heart=Path(m['heart']);prior_path=Path(m['prior']);prior=json.loads(prior_path.read_text());exits=json.loads(Path(m['exits']).read_text());ev=json.loads(Path('docs/evidence/svoned-bifurcation-olufsen.json').read_text());wave=base.table(source)
    if sha(source)!=base.INPUT_HASH or sha(heart)!=ev['local_artifacts_sha256']['svoned-bifurcation-olufsen-heart-80-0.125-v1.json'] or prior.get('status')!='failed' or prior.get('nostab_status')!='passed' or not all(prior['checks'].values()):raise ValueError('prior qualification mismatch')
    baseline=Path(m['baseline']);old=prior['runs']['40fine'];data0,check0=common.load(baseline,40,8000,wave)
    if old['log_sha256']!=check0['log_sha256'] or old['files_sha256']!=check0['files_sha256'] or not all(check0['checks'].values()) or old['balance']!=previous_audit.balance(data0,40):raise ValueError('retained baseline mismatch')
    runs={};data={'fine':data0};checks={}
    for name,steps in [('ultra',16000),('deep',32000)]:
        item=m['runs'][name];inp=Path(item['input']);d=Path(item['directory']);
        if inp.read_bytes()!=derive.variant(raw,name) or not isinstance(exits.get(name),int):raise ValueError('new input/exit mismatch')
        entry={'exit_code':exits[name],'input_sha256':sha(inp),'log_sha256':sha(d/'oned.log')};valid=exits[name]==0
        if valid:
            try:
                arr,details=common.load(d,40,steps,wave);entry.update(details);bal=previous_audit.balance(arr,40);entry['balance']=bal;valid=all(details['checks'].values()) and bal['window_max_cm3']<.05 and abs(bal['cumulative_residual_cm3'])<.1
                if valid:data[name]=arr
            except (ValueError,OSError,IndexError,ZeroDivisionError) as e:entry['failure']=str(e);valid=False
        else:entry['failure']='process exit nonzero'
        checks[f'{name}-qualified']=valid;runs[name]=entry
    if not all(checks.values()):r={'status':'failed','deep_status':'withheld','checks':checks,'runs':runs,'prior_sha256':sha(prior_path),'manifest_sha256':sha(manifest),'limitations':'Required runs failed; deeper comparison withheld.'}
    else:
        temporal={}
        for field,scale,limit1,limit2 in [('pressure',.1,25.,12.5),('flow',1e-6,5e-7,2.5e-7)]:
            for name,a,b,limit in [('fine-ultra','fine','ultra',limit1),('ultra-deep','ultra','deep',limit2)]:
                z=max((abs(data[a][field,seg][i][j]-data[b][field,seg][i][j])*scale,seg,i,j) for seg in range(3) for i in range(41) for j in range(101,201));key=f'{name}-{field}';temporal[key]={'max_abs':z[0],'segment':z[1],'node':z[2],'time_s':z[3]*DT};checks[key]=z[0]<limit
        h=json.loads(heart.read_text());comp={}
        if h.get('wall_law')!='olufsen' or h.get('cells')!=80 or h.get('cfl')!=.125:raise ValueError('Heart metadata mismatch')
        for field,name,scale,limit in [('pressure_pa','pressure',.1,20.),('flow_m3_s','flow',1e-6,1.8e-5)]:
            vals=[]
            for j in range(101,201):
                for seg in range(3):
                    s=h['samples'][j]['segments'][seg]
                    for node in range(41):
                        if node==0:x=s['start'][field]
                        elif node==40:x=s['end'][field]
                        else:k=2*node;x=.5*(s['cells'][k-1][field]+s['cells'][k][field])
                        err=x-data['deep'][name,seg][node][j]*scale;vals.append((abs(err),seg,node,j,err))
            z=max(vals);comp[field]={'max_abs':z[0],'segment':z[1],'node':z[2],'time_s':z[3]*DT,'signed_error':z[4]};checks[f'heart-{field}']=z[0]<limit
        r={'status':'failed','deep_status':'passed' if all(checks.values()) else 'failed','checks':checks,'runs':runs,'temporal':temporal,'heart_comparison':comp,'prior_sha256':sha(prior_path),'manifest_sha256':sha(manifest),'limitations':'Informed non-stabilized case; prior failed gates retained; no clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in r if k!='runs'}))
    if r['status']!='passed':raise SystemExit('prior failed gates retained or deeper checks failed; report written')
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: audit_svoned_bifurcation_nostab_deeper.py MANIFEST NEW_REPORT')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
