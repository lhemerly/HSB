#!/usr/bin/env python3
"""Audit WENO-Z on retained synthetic cardiovascular pulses."""
import hashlib,json,math,sys
from pathlib import Path
import audit_svoned_pulse
from audit_svoned_pulse_space import max_heart
from audit_svoned_pulse_heart_cfl import same_grid
SIZES=(100,200,400,800);TIMES=tuple(.005*i for i in range(1,21));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def main(manifest,out):
    m=json.loads(manifest.read_text());prev=json.loads(Path('docs/evidence/svoned-pulse-800-refinement.json').read_text());full=json.loads(Path('docs/evidence/svoned-pulse-linear-full-profile.json').read_text());smooth=json.loads(Path('docs/evidence/svoned-pulse-smooth-diagnostic.json').read_text());refs={}
    for key,receipt in [('triangle_small',full),('triangle_800',prev),('smooth',smooth)]:
        ref=Path(m['references'][key]['reference']);ind=Path(m['references'][key]['independent']);hashes=receipt['local_artifacts_sha256']
        if sha(ref)!=hashes[ref.name] or sha(ind)!=hashes[ind.name]:raise ValueError('retained reference digest mismatch')
        a=json.loads(ref.read_text());b=json.loads(ind.read_text())
        if a.get('status')!='qualified' or b.get('status')!='qualified' or not all(a['checks'].values()) or not all(b['checks'].values()) or b.get('reference_sha256')!=sha(ref):raise ValueError('retained reference qualification mismatch')
        refs[key]=a['rows']['deepest']
    for n in SIZES:
        p=Path(m['native'][str(n)]);hashes=(prev if n==800 else full)['local_artifacts_sha256']
        for name in ('oned.log','results_pulse_seg0_pressure.dat','results_pulse_seg0_flow.dat','results_pulse_seg0_area.dat'):
            if sha(p/name)!=hashes[f'{p.name}/{name}']:raise ValueError('native digest mismatch')
    checks={};results={};hashes={}
    for waveform in ('triangle','smooth'):
        files=[Path(m['heart'][waveform][str(n)]) for n in SIZES]+[Path(m['heart'][waveform]['800_coarse'])];hs=[json.loads(p.read_text()) for p in files];hashes[waveform]={str(i):sha(p) for i,p in enumerate(files)}
        accuracy={};native={};offset_small=offset_smooth=0
        for j,(n,h) in enumerate(zip((*SIZES,800),hs)):
            cfl=.125 if j==4 else .0625
            if h.get('flow_boundary')!='extrapolated' or h.get('waveform','triangle')!=waveform or h.get('cfl_limit')!=cfl or h.get('spatial_scheme')!='wenoz':raise ValueError('invalid Heart configuration')
            samples=h['samples'];bal=h['sum_absolute_volume_balance_m3'];steps=h['accepted_steps']
            if len(samples)!=21 or any(len(s['cells'])!=n or abs(s['time_s']-.005*i)>1e-12 for i,s in enumerate(samples)):raise ValueError('invalid Heart sampling')
            vals=[c[k] for s in samples for c in s['cells'] for k in ('area_m2','flow_m3_s','pressure_pa')]+[s[k] for s in samples for k in ('outlet_flow_m3_s','outlet_pressure_pa','capacitor_pressure_pa')]
            if not all(math.isfinite(v) for v in vals) or any(c['area_m2']<=0 for s in samples for c in s['cells']):raise ValueError('invalid Heart state')
            if any(abs(c['flow_m3_s'])>1e-18 or abs(c['area_m2']-1e-4)>1e-16 or abs(c['pressure_pa'])>1e-10 for c in samples[0]['cells']) or abs(samples[0]['capacitor_pressure_pa'])>1e-12:raise ValueError('invalid initial rest')
            checks[f'{waveform}-balance-{n}-{cfl}']=math.isfinite(bal) and 0<=bal<1e-13 and isinstance(steps,int) and not isinstance(steps,bool) and steps>0
            if j==4:continue
            if waveform=='triangle':
                audit=audit_svoned_pulse.audit(Path(m['native'][str(n)]),files[j],n,25600);native[str(n)]=audit
                for k,v in audit['checks'].items():checks[f'{waveform}-native-{n}-{k}']=v
                ref=refs['triangle_800'] if n==800 else refs['triangle_small'];total=800 if n==800 else 700;offset=0 if n==800 else offset_small
            else:ref=refs['smooth'];total=1500;offset=offset_smooth
            if len(ref)!=20 or any(len(row)!=2*total or not all(math.isfinite(v) for v in row) for row in ref):raise ValueError('invalid retained reference profile')
            errors={k:[] for k in ('pressure','flow')}
            for t in range(20):
                for i,c in enumerate(samples[t+1]['cells']):
                    for k,field,col in (('pressure','pressure_pa',offset+i),('flow','flow_m3_s',total+offset+i)):
                        error=c[field]-ref[t][col];errors[k].append((abs(error),i,t,error))
            accuracy[str(n)]={}
            for k,arr in errors.items():
                value,i,t,signed=max(arr);accuracy[str(n)][k]={'max_abs':value,'signed_error':signed,'cell':i,'x_m':.1*(i+.5)/n,'time_s':TIMES[t]};checks[f'{waveform}-reference-{n}-{k}']=value<(.5 if k=='pressure' else 2.5e-8)
            offset_small+=n;offset_smooth+=n
        spatial={}
        for j,n in enumerate((100,200,400)):
            d=max_heart(hs[j]['samples'],hs[j+1]['samples'],n);spatial[f'{n}-{2*n}']=d;checks[f'{waveform}-mesh-{n}-{2*n}-pressure']=d['pressure_max_pa']<.1;checks[f'{waveform}-mesh-{n}-{2*n}-flow']=d['flow_max_m3_s']<1.25e-8
        temporal=same_grid(hs[3]['samples'],hs[4]['samples'],800);checks[f'{waveform}-time-pressure']=temporal['pressure_max_pa']<.025;checks[f'{waveform}-time-flow']=temporal['flow_max_m3_s']<1.25e-8
        results[waveform]={'spatial':spatial,'temporal':temporal,'reference_errors':accuracy,'native':native}
    retained=prev['comparison']['prior_sensitivity_checks']|{'original-sensitivity-400-800-pressure':prev['comparison']['checks']['spatial-heart-pressure']}
    prior=json.loads(Path('docs/evidence/svoned-pulse-flow-boundary.json').read_text())['comparison'];old=prior['results']['triangle']['spatial'];prior_checks={k:v for k,v in prior['checks'].items() if k.startswith('triangle-mesh-')};hyp=all(results['triangle']['spatial'][pair]['pressure_max_pa']<.5*old[pair]['pressure_max_pa'] for pair in ('200-400','400-800'));original_smooth=smooth['comparison']['spatial']['400-800']['pressure_max_pa']
    r={'status':'passed' if all(checks.values()) and all(retained.values()) and all(prior_checks.values()) else 'failed','opt_in_status':'passed' if all(checks.values()) else 'failed','checks':checks,'original_triangle_checks':retained,'prior_extrapolated_checks':prior_checks,'results':results,'old_smooth_400_800_pressure_pa':original_smooth,'triangle_fine_pairs_reduce_by_half':hyp,'prior_extrapolated_triangle_spatial':old,'heart_sha256':hashes,'manifest_sha256':sha(manifest),'limitations':'Informed synthetic fixtures; linearized reference and sampled times; no general or clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'status':r['status'],'opt_in_status':r['opt_in_status'],'failed_checks':[k for k,v in checks.items() if not v],'spatial':{w:results[w]['spatial'] for w in results},'temporal':{w:results[w]['temporal'] for w in results},'reference_errors':{w:results[w]['reference_errors'] for w in results},'triangle_fine_pairs_reduce_by_half':hyp,'prior_extrapolated_triangle_spatial':old}))
    if r['status']!='passed':raise SystemExit('prior or new scientific gates failed; report retained')
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: audit_svoned_pulse_wenoz.py INPUT_MANIFEST NEW_REPORT')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
