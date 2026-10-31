#!/usr/bin/env python3
"""Check Heart mesh/time sensitivity against a qualified deep native run."""
import hashlib,json,math,sys
from pathlib import Path
import audit_svoned_bifurcation_native as base
import audit_svoned_bifurcation_advection as common
import audit_svoned_bifurcation_nostab as vessel_balance
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();DT=.01087

def main(args):
    if len(args)!=8:raise SystemExit('usage: audit_svoned_bifurcation_heart160.py INPUT NATIVE_DEEP DEEP_AUDIT H40 H80 H160 H80_COARSE NEW_REPORT')
    p=list(map(Path,args));source,folder,prior_path=p[:3];prior=json.loads(prior_path.read_text());ev=json.loads(Path('docs/evidence/svoned-bifurcation-olufsen.json').read_text());wave=base.table(source)
    if sha(source)!=base.INPUT_HASH or prior.get('status')!='failed' or prior.get('deep_status')!='passed' or not all(prior['checks'].values()):raise ValueError('deep baseline not qualified')
    data,native=common.load(folder,40,32000,wave);record=prior['runs']['deep']
    if native['files_sha256']!=record['files_sha256'] or native['log_sha256']!=record['log_sha256'] or not all(native['checks'].values()) or vessel_balance.balance(data,40)!=record['balance']:raise ValueError('deep native digest mismatch')
    inputs=p[3:7];hs=[json.loads(x.read_text()) for x in inputs];hashes=ev['local_artifacts_sha256']
    for idx,name in [(0,'svoned-bifurcation-olufsen-heart-40-0.125-v1.json'),(1,'svoned-bifurcation-olufsen-heart-80-0.125-v1.json'),(3,'svoned-bifurcation-olufsen-heart-80-0.25-v1.json')]:
        if sha(inputs[idx])!=hashes[name]:raise ValueError('retained Heart digest mismatch')
    checks={};pre={}
    for idx,(n,h) in enumerate(zip((40,80,160,80),hs)):
        cfl=.25 if idx==3 else .125;key=f'{n}-{cfl}';rows=h['samples'];bal=h['sum_absolute_volume_balance_m3'];steps=h['accepted_steps']
        if h.get('wall_law')!='olufsen' or h.get('method')!='wenoz' or h.get('flow_boundary')!='extrapolated' or h.get('drag_multiplier')!=2.75 or h.get('cells')!=n or h.get('cfl')!=cfl or len(rows)!=201:raise ValueError('Heart metadata mismatch')
        mass=spread=symp=symq=inlet=0.;rest=True
        for j,s in enumerate(rows):
            if abs(s['time_s']-j*DT)>2e-12 or len(s['segments'])!=3 or len(s['capacitor_pressure_pa'])!=2:raise ValueError('Heart shape or time mismatch')
            segments=s['segments'];values=list(s['capacitor_pressure_pa'])
            for k,segment in enumerate(segments):
                if len(segment['cells'])!=n:raise ValueError('Heart cell count mismatch')
                for cell in [*segment['cells'],segment['start'],segment['end']]:
                    values.extend(cell[x] for x in ('area_m2','pressure_pa','flow_m3_s'))
                    if cell['area_m2']<=0:raise ValueError('nonpositive Heart area')
                if j==0:
                    a=[2.32352192659501e-4,1.13097335529233e-4,1.13097335529233e-4][k]
                    rest &= all(abs(c['area_m2']-a)<1e-15 and abs(c['pressure_pa']-10000)<1e-7 and abs(c['flow_m3_s'])<1e-18 for c in segment['cells'])
            if not all(math.isfinite(x) for x in values):raise ValueError('nonfinite Heart state')
            if j==0:rest &= all(abs(x-10000)<1e-10 for x in s['capacitor_pressure_pa'])
            else:inlet=max(inlet,abs(segments[0]['start']['flow_m3_s']-base.wave(wave,j*DT)*1e-6))
            f=[segments[0]['end'],segments[1]['start'],segments[2]['start']];mass=max(mass,abs(f[0]['flow_m3_s']-f[1]['flow_m3_s']-f[2]['flow_m3_s']));spread=max(spread,max(x['pressure_pa'] for x in f)-min(x['pressure_pa'] for x in f))
            for a,b in zip(segments[1]['cells'],segments[2]['cells']):symp=max(symp,abs(a['pressure_pa']-b['pressure_pa']));symq=max(symq,abs(a['flow_m3_s']-b['flow_m3_s']))
        checks.update({f'{key}-rest':bool(rest),f'{key}-inlet':inlet<1e-12,f'{key}-junction-flow':mass<1e-12,f'{key}-junction-pressure':spread<1e-3,f'{key}-symmetry-pressure':symp<1e-4,f'{key}-symmetry-flow':symq<1e-10,f'{key}-balance':math.isfinite(bal) and 0<=bal<1e-12 and isinstance(steps,int) and not isinstance(steps,bool) and steps>0})
        pre[key]={'balance_m3':bal,'junction_flow_m3_s':mass,'junction_pressure_pa':spread,'symmetry_pressure_pa':symp,'symmetry_flow_m3_s':symq,'inlet_error_m3_s':inlet,'steps':steps}
    if not all(checks.values()):
        r={'status':'failed','heart_status':'withheld','checks':checks,'heart_checks':pre,'prior_sha256':sha(prior_path),'limitations':'Heart consistency prechecks failed; comparisons withheld.'}
    else:
        spatial={}
        for idx,n in enumerate((40,80)):
            for field,limit in [('pressure_pa',10. if n==40 else 5.),('flow_m3_s',5e-7 if n==40 else 1e-7)]:
                z=max((abs(hs[idx]['samples'][j]['segments'][seg]['cells'][i][field]-.5*(hs[idx+1]['samples'][j]['segments'][seg]['cells'][2*i][field]+hs[idx+1]['samples'][j]['segments'][seg]['cells'][2*i+1][field])),seg,i,j) for j in range(101,201) for seg in range(3) for i in range(n));key=f'{n}-{2*n}-{field}';spatial[key]={'max_abs':z[0],'segment':z[1],'cell':z[2],'time_s':z[3]*DT};checks[key]=z[0]<limit
        temporal={}
        for field,limit in [('pressure_pa',2.),('flow_m3_s',1e-7)]:
            z=max((abs(hs[1]['samples'][j]['segments'][seg]['cells'][i][field]-hs[3]['samples'][j]['segments'][seg]['cells'][i][field]),seg,i,j) for j in range(101,201) for seg in range(3) for i in range(80));temporal[field]={'max_abs':z[0],'segment':z[1],'cell':z[2],'time_s':z[3]*DT};checks[f'time-{field}']=z[0]<limit
        comp={}
        for field,name,scale,limit in [('pressure_pa','pressure',.1,20.),('flow_m3_s','flow',1e-6,1.8e-5)]:
            vals=[]
            for j in range(101,201):
                for seg in range(3):
                    s=hs[2]['samples'][j]['segments'][seg]
                    for node in range(41):
                        if node==0:x=s['start'][field]
                        elif node==40:x=s['end'][field]
                        else:k=4*node;x=.5*(s['cells'][k-1][field]+s['cells'][k][field])
                        err=x-data[name,seg][node][j]*scale;vals.append((abs(err),seg,node,j,err))
            z=max(vals);comp[field]={'max_abs':z[0],'segment':z[1],'node':z[2],'time_s':z[3]*DT,'signed_error':z[4]};checks[f'native-{field}']=z[0]<limit
        r={'status':'failed','heart_status':'passed' if all(checks.values()) else 'failed','checks':checks,'heart_checks':pre,'heart_spatial':spatial,'heart_temporal':temporal,'heart_native':comp,'native_last_time_pressure_change_pa':prior['temporal']['ultra-deep-pressure']['max_abs'],'prior_sha256':sha(prior_path),'heart_sha256':{str(i):sha(x) for i,x in enumerate(inputs)},'limitations':'Informed fixed-output case; native time sensitivity and prior failures retained; no clinical validation.'}
    with p[7].open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in r if k!='heart_checks'}))
    if r['status']!='passed':raise SystemExit('prior failures retained or new checks failed; report written')
if __name__=='__main__':main(sys.argv[1:])
