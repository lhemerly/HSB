#!/usr/bin/env python3
"""Compare the informed smooth-inlet diagnostic and retain triangle failures."""
import hashlib,json,math,sys
from pathlib import Path
from audit_svoned_pulse_space import max_heart
from audit_svoned_pulse_heart_cfl import same_grid
SIZES=(100,200,400,800);TIMES=tuple(.005*i for i in range(1,21));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def main(args):
    if len(args)!=8:raise SystemExit('usage: audit_svoned_pulse_smooth.py REF INDEPENDENT H100 H200 H400 H800 H800_COARSE NEW_REPORT')
    p=list(map(Path,args));ref=json.loads(p[0].read_text());ind=json.loads(p[1].read_text());total=sum(SIZES)
    if ref.get('status')!='qualified' or not all(ref['checks'].values()) or ind.get('status')!='qualified' or not all(ind['checks'].values()) or ind.get('reference_sha256')!=sha(p[0]) or ref.get('sizes')!=list(SIZES) or ref.get('times_s')!=list(TIMES):raise ValueError('reference or audit qualification mismatch')
    expected={(n,i,t) for n in SIZES for i in (0,n//4,n//2,3*n//4,n-1) for t in TIMES};cases=ind['cases']
    if len(cases)!=400 or {(c['cells'],c['cell'],c['time_s']) for c in cases}!=expected:raise ValueError('independent audit coverage mismatch')
    for c in cases:
        if any(not math.isfinite(c[k]) or c[k]<0 for k in ('pressure_error_pa','flow_error_m3_s')):raise ValueError('invalid audit values')
    if max(c['pressure_error_pa'] for c in cases)!=ind['pressure_max_pa'] or max(c['flow_error_m3_s'] for c in cases)!=ind['flow_max_m3_s'] or ind['pressure_max_pa']>=.002 or ind['flow_max_m3_s']>=2e-11:raise ValueError('invalid independent maxima')
    rows=ref['rows']['deepest']
    if len(rows)!=20 or any(len(r)!=2*total or not all(math.isfinite(v) for v in r) for r in rows):raise ValueError('invalid reference rows')
    hs=[json.loads(q.read_text()) for q in p[2:7]]; checks={};acc={};offset=0
    for index,(n,h) in enumerate(zip((*SIZES,800),hs)):
        expected_cfl=.125 if index==4 else .0625
        if h.get('waveform')!='smooth' or h.get('cfl_limit')!=expected_cfl or h.get('spatial_scheme','maccormack')!='maccormack':raise ValueError('Heart configuration mismatch')
        samples=h['samples']; balance=h['sum_absolute_volume_balance_m3'];steps=h['accepted_steps']
        if len(samples)!=21 or any(len(s['cells'])!=n or abs(s['time_s']-.005*j)>1e-12 for j,s in enumerate(samples)):raise ValueError('Heart shape or time mismatch')
        values=[c[k] for s in samples for c in s['cells'] for k in ('area_m2','pressure_pa','flow_m3_s')]+[s[k] for s in samples for k in ('outlet_flow_m3_s','outlet_pressure_pa','capacitor_pressure_pa')]
        if not all(math.isfinite(x) for x in values) or any(c['area_m2']<=0 for s in samples for c in s['cells']):raise ValueError('invalid Heart state')
        if any(abs(c['flow_m3_s'])>1e-18 or abs(c['area_m2']-1e-4)>1e-16 or abs(c['pressure_pa'])>1e-10 for c in samples[0]['cells']) or abs(samples[0]['capacitor_pressure_pa'])>1e-12:raise ValueError('nonzero initial state')
        checks[f'balance-{n}-{expected_cfl}']=math.isfinite(balance) and 0<=balance<1e-13 and isinstance(steps,int) and not isinstance(steps,bool) and steps>0
        if index==4:continue
        errors={k:[] for k in ('pressure','flow')}
        for j in range(20):
            for i,c in enumerate(samples[j+1]['cells']):
                for k,key,col in (('pressure','pressure_pa',offset+i),('flow','flow_m3_s',total+offset+i)):
                    err=c[key]-rows[j][col];errors[k].append((abs(err),i,j,err))
        acc[str(n)]={}
        for k,vals in errors.items():
            v,i,j,signed=max(vals);acc[str(n)][k]={'max_abs':v,'signed_error':signed,'cell':i,'x_m':.1*(i+.5)/n,'time_s':TIMES[j]};checks[f'reference-{n}-{k}']=v<(.5 if k=='pressure' else 2.5e-8)
        offset+=n
    spatial={}
    for idx,n in enumerate((100,200,400)):
        d=max_heart(hs[idx]['samples'],hs[idx+1]['samples'],n);spatial[f'{n}-{2*n}']=d;checks[f'spatial-{n}-{2*n}-pressure']=d['pressure_max_pa']<.1;checks[f'spatial-{n}-{2*n}-flow']=d['flow_max_m3_s']<1.25e-8
    temporal=same_grid(hs[3]['samples'],hs[4]['samples'],800);checks['time-pressure']=temporal['pressure_max_pa']<.025;checks['time-flow']=temporal['flow_max_m3_s']<1.25e-8
    old=json.loads(Path('docs/evidence/svoned-pulse-800-refinement.json').read_text())['comparison'];old_spatial=old['spatial_400_800']['heart']['pressure_max_pa'];old_checks=old['prior_sensitivity_checks']|{'original-sensitivity-400-800-pressure':old['checks']['spatial-heart-pressure']}
    hypothesis=spatial['400-800']['pressure_max_pa']<.5*old_spatial
    r={'smooth_status':'passed' if all(checks.values()) else 'failed','status':'passed' if all(checks.values()) and all(old_checks.values()) else 'failed','checks':checks,'prior_triangle_checks':old_checks,'spatial':spatial,'temporal_800':temporal,'reference_errors':acc,'triangle_400_800_pressure_pa':old_spatial,'smooth_reduces_fine_pair_by_half':hypothesis,'reference_sha256':sha(p[0]),'independent_sha256':sha(p[1]),'heart_sha256':{str(k):sha(q) for k,q in enumerate(p[2:7])},'limitations':'Informed synthetic waveform-shape comparison, linearized reference, sampled times, no clinical validation.'}
    with p[7].open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','smooth_status','checks','spatial','temporal_800','reference_errors','triangle_400_800_pressure_pa','smooth_reduces_fine_pair_by_half')}))
    if r['status']!='passed':raise SystemExit('retained scientific failure; report written')
if __name__=='__main__':main(sys.argv[1:])
