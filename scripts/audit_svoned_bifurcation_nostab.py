#!/usr/bin/env python3
"""Audit informed non-stabilized bifurcation space/time controls."""
import hashlib,json,math,re,sys
from pathlib import Path
import audit_svoned_bifurcation_native as base
import audit_svoned_bifurcation_advection as prior_audit
import derive_svoned_bifurcation_nostab as derive
import derive_svoned_bifurcation_separation as separation
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();DT=.01087

def balance(data,n):
    volumes=[];net=[]
    for j in range(201):
        volume=0.
        for seg,length in enumerate((8.6,8.5,8.5)):
            a=data['area',seg];volume+=length/n*(.5*a[0][j]+sum(a[i][j] for i in range(1,n))+.5*a[n][j])
        volumes.append(volume);net.append(data['flow',0][0][j]-data['flow',1][-1][j]-data['flow',2][-1][j])
    residuals=[volumes[j]-volumes[j-1]-.5*DT*(net[j-1]+net[j]) for j in range(1,201)]
    return {'window_max_cm3':max(map(abs,residuals)),'cumulative_residual_cm3':sum(residuals)}

def main(manifest,out):
    m=json.loads(manifest.read_text());source=Path(m['input']);raw=source.read_bytes();heart_path=Path(m['heart']);previous=Path(m['prior']);prior=json.loads(previous.read_text());exits=json.loads(Path(m['exits']).read_text());
    evidence=json.loads(Path('docs/evidence/svoned-bifurcation-olufsen.json').read_text())
    if sha(source)!=base.INPUT_HASH or sha(heart_path)!=evidence['local_artifacts_sha256']['svoned-bifurcation-olufsen-heart-80-0.125-v1.json'] or prior.get('status')!='failed' or prior.get('control_status')!='failed' or prior.get('hypothesis_pressure_below_120_pa') is not False:raise ValueError('prior evidence mismatch')
    modes=('20standard','20fine','40standard','40fine');wave=base.table(source);checks={};runs={};data={};stable={}
    for mode in ('20fine','40standard','40fine'):
        item=m['stabilized_failures'][mode];inp=Path(item['input']);d=Path(item['directory']);log=(d/'oned.log').read_text();times=re.findall(r'Time\s*=\s*([0-9.eE+-]+)',log)
        if inp.read_bytes()!=separation.variant(raw,mode) or item['exit_code']!=1 or "ERROR: The area of segment 'seg0' is negative." not in log or 'Completed!' in log:raise ValueError('stabilized failure mismatch')
        stable[mode]={'exit_code':1,'steps':len(times),'last_time_s':float(times[-1]) if times else None,'log_sha256':sha(d/'oned.log'),'input_sha256':sha(inp)}
    for mode in modes:
        item=m['runs'][mode];inp=Path(item['input']);d=Path(item['directory']);
        if inp.read_bytes()!=derive.make(raw,mode) or not isinstance(exits.get(mode),int):raise ValueError('non-stabilized input/exit mismatch')
        n=20 if mode.startswith('20') else 40;steps=8000 if mode.endswith('fine') else 4000;entry={'exit_code':exits[mode],'input_sha256':sha(inp),'log_sha256':sha(d/'oned.log')};valid=exits[mode]==0
        if valid:
            try:
                arr,details=prior_audit.load(d,n,steps,wave);entry.update(details);bal=balance(arr,n);entry['balance']=bal
                valid=all(details['checks'].values()) and bal['window_max_cm3']<.05 and abs(bal['cumulative_residual_cm3'])<.1
                if valid:data[mode]=arr
            except (ValueError,OSError,IndexError,ZeroDivisionError) as error:entry['failure']=str(error);valid=False
        else:entry['failure']='process exit nonzero'
        checks[f'{mode}-qualified']=valid;runs[mode]=entry
    if not all(checks.values()):
        report={'status':'failed','nostab_status':'withheld','checks':checks,'runs':runs,'stabilized_failures':stable,'prior_status':prior['status'],'prior_sha256':sha(previous),'manifest_sha256':sha(manifest),'limitations':'Required native controls did not qualify; refinement and Heart accuracy comparison withheld.'}
    else:
        refinement={}
        for field,scale,limit in [('pressure',.1,50.),('flow',1e-6,1e-6)]:
            for name,a,b,n,ratio in [('space-standard','20standard','40standard',20,2),('space-fine','20fine','40fine',20,2),('time-20','20standard','20fine',20,1),('time-40','40standard','40fine',40,1)]:
                z=max((abs(data[a][field,seg][i][j]-data[b][field,seg][ratio*i][j])*scale,seg,i,j) for seg in range(3) for i in range(n+1) for j in range(101,201));key=f'{name}-{field}';refinement[key]={'max_abs':z[0],'segment':z[1],'node':z[2],'time_s':z[3]*DT};checks[key]=z[0]<limit
        h=json.loads(heart_path.read_text());comparison={}
        if h.get('wall_law')!='olufsen' or h.get('cells')!=80 or h.get('cfl')!=.125:raise ValueError('Heart setup mismatch')
        for field,name,scale,limit in [('pressure_pa','pressure',.1,120.),('flow_m3_s','flow',1e-6,1.8e-5)]:
            values=[]
            for j in range(101,201):
                for seg in range(3):
                    s=h['samples'][j]['segments'][seg]
                    for node in range(41):
                        if node==0:x=s['start'][field]
                        elif node==40:x=s['end'][field]
                        else:k=2*node;x=.5*(s['cells'][k-1][field]+s['cells'][k][field])
                        err=x-data['40fine'][name,seg][node][j]*scale;values.append((abs(err),seg,node,j,err))
            z=max(values);comparison[field]={'max_abs':z[0],'segment':z[1],'node':z[2],'time_s':z[3]*DT,'signed_error':z[4]};checks[f'heart-{field}']=z[0]<limit
        report={'status':'failed','nostab_status':'passed' if all(checks.values()) else 'failed','checks':checks,'runs':runs,'stabilized_failures':stable,'refinement':refinement,'heart_comparison':comparison,'prior_status':prior['status'],'prior_sha256':sha(previous),'manifest_sha256':sha(manifest),'limitations':'Informed non-stabilized input control; prior stabilized and delta-zero failures remain; no clinical validation.'}
    with out.open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:report[k] for k in report if k not in ('runs',)}))
    if report['status']!='passed':raise SystemExit('prior or new checks failed, or comparison withheld; report retained')
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: audit_svoned_bifurcation_nostab.py MANIFEST NEW_REPORT')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
