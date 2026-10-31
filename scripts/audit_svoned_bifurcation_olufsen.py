#!/usr/bin/env python3
"""Audit the Olufsen wall-law intervention against the retained bifurcation."""
import contextlib,hashlib,io,json,math,sys,tempfile
from pathlib import Path
import audit_svoned_bifurcation_native as native_audit
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
SIZES=(20,40,80);FIELDS=('pressure_pa','flow_m3_s');DT=.01087

def main(args):
    if len(args)!=8:raise SystemExit('usage: audit_svoned_bifurcation_olufsen.py UPSTREAM_INPUT NATIVE_DIR NATIVE_AUDIT H20 H40 H80 H80_COARSE NEW_REPORT')
    p=list(map(Path,args));source,folder,baseline=p[:3];a=json.loads(baseline.read_text());pairs=native_audit.table(source)
    if sha(source)!=native_audit.INPUT_HASH or a.get('status')!='qualified' or not all(a['checks'].values()) or a.get('source_sha256')!=sha(source) or a['log_sha256']!=sha(folder/'oned.log'):raise ValueError('native baseline qualification mismatch')
    with tempfile.TemporaryDirectory() as tmp:
        recomputed=Path(tmp)/'native-audit.json'
        with contextlib.redirect_stdout(io.StringIO()):native_audit.main(source,folder,recomputed)
        if json.loads(recomputed.read_text())!=a:raise ValueError('native audit recomputation mismatch')
    raw={}
    for seg in range(3):
        for field in ('pressure','flow','area'):
            f=folder/f'results_bifurcation_RCR_seg{seg}_{field}.dat'
            if sha(f)!=a['native_files_sha256'][f.name]:raise ValueError('native profile digest mismatch')
            data=[[float(x) for x in line.split()] for line in f.read_text().splitlines()]
            if len(data)!=11 or any(len(x)!=201 or not all(math.isfinite(v) for v in x) for x in data):raise ValueError('native profile shape')
            raw[field,seg]=data
    hs=[json.loads(q.read_text()) for q in p[3:7]];checks={};pre={};profiles={};symmetry={}
    for idx,(n,h) in enumerate(zip((*SIZES,80),hs)):
        cfl=.25 if idx==3 else .125;label=f'{n}-{cfl}'
        if h.get('wall_law')!='olufsen' or h.get('method')!='wenoz' or h.get('flow_boundary')!='extrapolated' or h.get('cells')!=n or h.get('cfl')!=cfl or h.get('drag_multiplier')!=2.75:raise ValueError('incorrect Heart setup')
        rows=h['samples'];balance=h['sum_absolute_volume_balance_m3'];steps=h['accepted_steps']
        if len(rows)!=201:raise ValueError('Heart sample count mismatch')
        spread=mass=symp=symq=inlet=0.;initial=True
        for i,s in enumerate(rows):
            if abs(s['time_s']-i*DT)>2e-12 or len(s['segments'])!=3 or len(s['capacitor_pressure_pa'])!=2:raise ValueError('Heart sample time or shape mismatch')
            seg=s['segments'];vals=list(s['capacitor_pressure_pa'])
            for k,v in enumerate(seg):
                if len(v['cells'])!=n:raise ValueError('Heart cell count mismatch')
                for cell in [*v['cells'],v['start'],v['end']]:
                    vals.extend(cell[x] for x in ('area_m2','flow_m3_s','pressure_pa'))
                    if cell['area_m2']<=0:raise ValueError('nonpositive Heart area')
                if i==0:
                    area=[2.32352192659501e-4,1.13097335529233e-4,1.13097335529233e-4][k]
                    initial &= all(abs(c['area_m2']-area)<1e-15 and abs(c['pressure_pa']-10000)<1e-7 and abs(c['flow_m3_s'])<1e-18 for c in v['cells'])
            if not all(math.isfinite(x) for x in vals):raise ValueError('nonfinite Heart state')
            if i==0:initial &= all(abs(x-10000)<1e-10 for x in s['capacitor_pressure_pa'])
            if i>0:inlet=max(inlet,abs(seg[0]['start']['flow_m3_s']-native_audit.wave(pairs,i*DT)*1e-6))
            faces=[seg[0]['end'],seg[1]['start'],seg[2]['start']];mass=max(mass,abs(faces[0]['flow_m3_s']-faces[1]['flow_m3_s']-faces[2]['flow_m3_s']));spread=max(spread,max(f['pressure_pa'] for f in faces)-min(f['pressure_pa'] for f in faces))
            for left,right in zip(seg[1]['cells'],seg[2]['cells']):symp=max(symp,abs(left['pressure_pa']-right['pressure_pa']));symq=max(symq,abs(left['flow_m3_s']-right['flow_m3_s']))
        checks.update({f'{label}-rest':bool(initial),f'{label}-inlet':inlet<1e-12,f'{label}-junction-flow':mass<1e-12,f'{label}-junction-pressure':spread<1e-3,f'{label}-symmetry-pressure':symp<1e-4,f'{label}-symmetry-flow':symq<1e-10,f'{label}-balance':math.isfinite(balance) and 0<=balance<1e-12 and isinstance(steps,int) and not isinstance(steps,bool) and steps>0})
        pre[label]={'junction_flow_m3_s':mass,'junction_pressure_pa':spread,'symmetry_pressure_pa':symp,'symmetry_flow_m3_s':symq,'inlet_error_m3_s':inlet,'absolute_balance_m3':balance,'steps':steps}
        if idx==3:continue
        metrics={}
        for field,native_name,scale in (('pressure_pa','pressure',.1),('flow_m3_s','flow',1e-6)):
            values=[]
            for ti in range(201):
                for seg in range(3):
                    s=rows[ti]['segments'][seg]
                    for node in range(11):
                        if node==0:x=s['start'][field]
                        elif node==10:x=s['end'][field]
                        else:
                            k=node*n//10;x=.5*(s['cells'][k-1][field]+s['cells'][k][field])
                        err=x-scale*raw[native_name,seg][node][ti];values.append((abs(err),ti,seg,node,err))
            def pack(r):
                value,ti,seg,node,signed=max(r);return {'max_abs':value,'time_s':ti*DT,'segment':seg,'node':node,'signed_error':signed}
            metrics[field]={'all':pack(values),'final_cycle':pack([x for x in values if x[1]>=101])}
            checks[f'{label}-native-{field}']=metrics[field]['final_cycle']['max_abs']<(1500 if field=='pressure_pa' else 1.8e-5)
        profiles[str(n)]=metrics
    spatial={}
    for j,n in enumerate((20,40)):
        d={}
        for field in FIELDS:
            q=max((abs(hs[j]['samples'][t]['segments'][seg]['cells'][i][field]-.5*(hs[j+1]['samples'][t]['segments'][seg]['cells'][2*i][field]+hs[j+1]['samples'][t]['segments'][seg]['cells'][2*i+1][field])),t,seg,i) for t in range(201) for seg in range(3) for i in range(n));d[field]={'max_abs':q[0],'time_s':q[1]*DT,'segment':q[2],'cell':q[3]};checks[f'mesh-{n}-{2*n}-{field}']=q[0]<(300 if field=='pressure_pa' else 3.6e-6)
        spatial[f'{n}-{2*n}']=d
    temporal={}
    for field in FIELDS:
        q=max((abs(hs[2]['samples'][t]['segments'][seg]['cells'][i][field]-hs[3]['samples'][t]['segments'][seg]['cells'][i][field]),t,seg,i) for t in range(201) for seg in range(3) for i in range(80));temporal[field]={'max_abs':q[0],'time_s':q[1]*DT,'segment':q[2],'cell':q[3]};checks[f'cfl-{field}']=q[0]<(150 if field=='pressure_pa' else 1.8e-6)
    prior=json.loads(Path('docs/evidence/svoned-bifurcation-rcr.json').read_text());old=prior['comparison']['native_profiles']['80']['pressure_pa']['final_cycle']['max_abs'];checks['pressure-improvement']=profiles['80']['pressure_pa']['final_cycle']['max_abs']<200
    r={'status':'passed' if all(checks.values()) else 'failed','checks':checks,'prior_square_wall_final_cycle_pressure_pa':old,'heart_checks':pre,'native_profiles':profiles,'spatial':spatial,'temporal':temporal,'native_audit_sha256':sha(baseline),'heart_sha256':{f'{n}-{.25 if i==3 else .125}':sha(p[3+i]) for i,n in enumerate((*SIZES,80))},'fixed_scales':{'pressure_pa':16800,'flow_m3_s':9e-5},'limitations':'Published-model-inspired research fixture, different wall/momentum models, no patient or clinical validation.'}
    with p[7].open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','checks','prior_square_wall_final_cycle_pressure_pa','heart_checks','native_profiles','spatial','temporal')}))
    if r['status']!='passed':raise SystemExit('one or more comparison gates failed; report retained')
if __name__=='__main__':main(sys.argv[1:])
