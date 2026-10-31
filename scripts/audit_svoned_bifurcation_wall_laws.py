#!/usr/bin/env python3
"""Decompose cross-solver pressure differences at the same native areas."""
import hashlib,json,math,sys
from pathlib import Path
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def main(args):
    if len(args)!=5:raise SystemExit('usage: audit_svoned_bifurcation_wall_laws.py NATIVE_DIR NATIVE_AUDIT H80 COMPARISON NEW_REPORT')
    d,ap,hp,cp,out=map(Path,args);a=json.loads(ap.read_text());h=json.loads(hp.read_text());comp=json.loads(cp.read_text());
    if a.get('status')!='qualified' or comp.get('status')!='passed' or comp['native_audit_sha256']!=sha(ap) or comp['heart_sha256']['80-0.125']!=sha(hp):raise ValueError('baseline binding mismatch')
    a0=[2.32352192659501e-4,1.13097335529233e-4,1.13097335529233e-4];radii=[.86,.6,.6];max_law=max_reconstruction=0.;all_rows=[]
    for seg in range(3):
        matrices={}
        for field in ('area','pressure'):
            f=d/f'results_bifurcation_RCR_seg{seg}_{field}.dat'
            if sha(f)!=a['native_files_sha256'][f.name]:raise ValueError('native digest mismatch')
            matrices[field]=[[float(x) for x in line.split()] for line in f.read_text().splitlines()]
        k=(4/3)*(2e7*math.exp(-22.5267*radii[seg])+8.65e5)*.1
        for node in range(11):
            for j in range(201):
                area=matrices['area'][node][j]*1e-4;native=matrices['pressure'][node][j]*.1
                if not math.isfinite(area) or area<=0 or not math.isfinite(native):raise ValueError('invalid native data')
                u=math.sqrt(area/a0[seg]);olufsen=10000+k*(1-1/u);heart_law=10000+k*(u-1);max_law=max(max_law,abs(olufsen-native))
                s=h['samples'][j]['segments'][seg]
                if node==0:heart=s['start']['pressure_pa']
                elif node==10:heart=s['end']['pressure_pa']
                else:
                    i=node*8;heart=.5*(s['cells'][i-1]['pressure_pa']+s['cells'][i]['pressure_pa'])
                observed=heart-native;law=heart_law-native;remaining=heart-heart_law;max_reconstruction=max(max_reconstruction,abs(observed-(law+remaining)))
                all_rows.append({'segment':seg,'node':node,'time_index':j,'time_s':j*.01087,'native_area_m2':area,'native_pressure_pa':native,'heart_pressure_pa':heart,'observed_difference_pa':observed,'same_area_law_difference_pa':law,'remaining_state_and_representation_pa':remaining})
    def extreme(rows,key):return max(rows,key=lambda x:abs(x[key]))
    final=[x for x in all_rows if x['time_index']>=101];peak=extreme(final,'observed_difference_pa');prior=comp['native_profiles']['80']['pressure_pa']['final_cycle']
    checks={'upstream_wall_law':max_law<.01,'decomposition':max_reconstruction<1e-7,'prior_peak':abs(abs(peak['observed_difference_pa'])-prior['max_abs'])<1e-9 and peak['segment']==prior['segment'] and peak['node']==prior['node'] and abs(peak['time_s']-prior['time_s'])<1e-12}
    r={'status':'passed' if all(checks.values()) else 'failed','checks':checks,'upstream_wall_law_max_error_pa':max_law,'decomposition_max_error_pa':max_reconstruction,'final_cycle_peak':peak,'final_cycle_max_same_area_law':extreme(final,'same_area_law_difference_pa'),'all_times_max_same_area_law':extreme(all_rows,'same_area_law_difference_pa'),'comparison_sha256':sha(cp),'heart_sha256':sha(hp),'native_audit_sha256':sha(ap),'limitations':'Algebraic decomposition at native areas, not a causal simulation intervention; cell/nodal representation differs; not clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(r))
    if r['status']!='passed':raise SystemExit('wall-law check failed')
if __name__=='__main__':main(sys.argv[1:])
