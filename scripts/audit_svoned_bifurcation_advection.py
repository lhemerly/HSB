#!/usr/bin/env python3
"""Audit a controlled upstream advective-correction intervention."""
import contextlib,hashlib,io,json,math,re,sys,tempfile
from pathlib import Path
import audit_svoned_bifurcation_native as base
import derive_svoned_bifurcation_refinement as derive
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();DT=.01087

def load(d,n,steps,wave):
    log=(d/'oned.log').read_text();times=re.findall(r'Time\s*=\s*([0-9.eE+-]+)',log);warnings=[x.strip() for x in log.splitlines() if re.search(r'\b(?:nan|failed|not converg|diverg|warning)\b',x,re.I)]
    if len(times)!=steps or abs(float(times[-1])-2.174)>1e-8 or 'Completed!' not in log or warnings:raise ValueError(f'incomplete native solver {d}: {warnings[:2]}')
    numeric_times=[float(x) for x in times];dt=2.174/steps
    if any(not math.isfinite(x) or x<=0 or abs(x-(i+1)*dt)>5.1e-6*(i+1)*dt for i,x in enumerate(numeric_times)) or any(a>=b for a,b in zip(numeric_times,numeric_times[1:])):raise ValueError(f'native time log mismatch {d}')
    arr={};hashes={}
    for seg in range(3):
        for field in ('pressure','flow','area'):
            p=d/f'results_bifurcation_RCR_seg{seg}_{field}.dat';rows=[[float(x) for x in line.split()] for line in p.read_text().splitlines()]
            if len(rows)!=n+1 or any(len(r)!=201 or not all(math.isfinite(x) for x in r) for r in rows) or (field=='area' and any(x<=0 for row in rows for x in row)):raise ValueError(f'invalid native {d} {seg} {field}')
            arr[field,seg]=rows;hashes[p.name]=sha(p)
    inlet=max(abs(arr['flow',0][0][j]-base.wave(wave,j*DT)) for j in range(1,201));mass=max(abs(arr['flow',0][-1][j]-arr['flow',1][0][j]-arr['flow',2][0][j]) for j in range(201));symp=max(abs(x-y) for xrow,yrow in zip(arr['pressure',1],arr['pressure',2]) for x,y in zip(xrow,yrow));symq=max(abs(x-y) for xrow,yrow in zip(arr['flow',1],arr['flow',2]) for x,y in zip(xrow,yrow))
    checks={'inlet':inlet<1e-4,'junction':mass<1e-4,'symmetry_pressure':symp<1e-3,'symmetry_flow':symq<1e-5}
    return arr,{'checks':checks,'inlet_cm3_s':inlet,'junction_cm3_s':mass,'symmetry_pressure_dyn_cm2':symp,'symmetry_flow_cm3_s':symq,'files_sha256':hashes,'log_sha256':sha(d/'oned.log'),'steps':len(times)}

def main(args):
    if len(args)!=11:raise SystemExit('usage: audit_svoned_bifurcation_advection.py INPUT REFINED ORIGINAL_SOURCE PATCHED_SOURCE ORIGINAL_NATIVE_DIR UNMOD10 UNMOD20 MOD10 MOD20 H80 NEW_REPORT')
    p=list(map(Path,args));source,refined,src0,src1,previous=p[:5];dirs=p[5:9];heart_path=p[9];out=p[10]
    if sha(source)!=base.INPUT_HASH or refined.read_bytes()!=derive.derive(source.read_bytes()):raise ValueError('input identity mismatch')
    files0={str(f.relative_to(src0)):sha(f) for f in src0.rglob('*') if f.is_file()};files1={str(f.relative_to(src1)):sha(f) for f in src1.rglob('*') if f.is_file()};changed=[k for k in files0.keys()|files1.keys() if files0.get(k)!=files1.get(k)]
    material='Code/Source/cvOneDMaterialOlufsen.cxx';old=(src0/material).read_bytes();new=(src1/material).read_bytes();needle=b'else if( strcmp( what, "delta") == 0)\n    return delta;';replacement=b'else if( strcmp( what, "delta") == 0)\n    return 0.0;'
    if changed!=[material] or old.count(needle)!=1 or old.replace(needle,replacement,1)!=new:raise ValueError('unexpected patched source difference')
    prior=json.loads(Path('docs/evidence/svoned-bifurcation-olufsen.json').read_text());key='svoned-bifurcation-olufsen-heart-80-0.125-v1.json'
    if sha(heart_path)!=prior['local_artifacts_sha256'][key]:raise ValueError('retained Heart digest mismatch')
    baseline=json.loads(Path('docs/evidence/svoned-bifurcation-rcr.json').read_text())['native_audit']
    for filename,digest in baseline['native_files_sha256'].items():
        if sha(previous/filename)!=digest:raise ValueError('retained native digest mismatch')
    if sha(previous/'oned.log')!=baseline['log_sha256']:raise ValueError('retained native log mismatch')
    wave=base.table(source);results={};data={};checks={}
    for name,d,n,steps in zip(('unmodified10','unmodified20','modified10','modified20'),dirs,(10,20,10,20),(2000,4000,2000,4000)):
        data[name],results[name]=load(d,n,steps,wave)
        for k,v in results[name]['checks'].items():checks[f'{name}-{k}']=v
    with tempfile.TemporaryDirectory() as temp:
        report=Path(temp)/'native.json'
        with contextlib.redirect_stdout(io.StringIO()):base.main(source,dirs[0],report)
        upstream=json.loads(report.read_text());checks['rebuilt_upstream_assertions']=upstream['status']=='qualified' and all(upstream['checks'].values())
    original,_=load(previous,10,2000,wave);replay={}
    for field,tol in [('pressure',.01),('flow',1e-6),('area',1e-8)]:
        value=max(abs(x-y) for seg in range(3) for ra,rb in zip(original[field,seg],data['unmodified10'][field,seg]) for x,y in zip(ra,rb));replay[field]=value;checks[f'rebuilt-{field}']=value<tol
    refinement={};paired={}
    for field,scale,threshold in [('pressure',.1,75.),('flow',1e-6,1e-6)]:
        for kind in ('unmodified','modified'):
            v=max((abs(data[f'{kind}10'][field,seg][i][j]-data[f'{kind}20'][field,seg][2*i][j])*scale,seg,i,j) for seg in range(3) for i in range(11) for j in range(101,201));refinement[f'{kind}-{field}']={'max_abs':v[0],'segment':v[1],'node':v[2],'time_s':v[3]*DT};checks[f'{kind}-refinement-{field}']=v[0]<threshold
        vals=[]
        for seg in range(3):
            for i in range(11):
                for j in range(101,201):
                    coarse=(data['modified10'][field,seg][i][j]-data['unmodified10'][field,seg][i][j])*scale;fine=(data['modified20'][field,seg][2*i][j]-data['unmodified20'][field,seg][2*i][j])*scale;vals.append((abs(coarse-fine),seg,i,j,coarse,fine))
        v=max(vals);paired[field]={'max_abs_difference':v[0],'segment':v[1],'node':v[2],'time_s':v[3]*DT,'coarse_effect':v[4],'fine_effect':v[5]}
        if field=='pressure':checks['paired-effect-pressure-refinement']=v[0]<25.
    paired_maxima={}
    for field,scale in [('pressure',.1),('flow',1e-6)]:
        for n in (10,20):
            values=[]
            for seg in range(3):
                for node in range(n+1):
                    for j in range(101,201):
                        effect=(data[f'modified{n}'][field,seg][node][j]-data[f'unmodified{n}'][field,seg][node][j])*scale;values.append((abs(effect),seg,node,j,effect))
            z=max(values);paired_maxima[f'{n}-{field}']={'max_abs':z[0],'segment':z[1],'node':z[2],'time_s':z[3]*DT,'signed_effect':z[4]}
    h=json.loads(heart_path.read_text());comparison={}
    if h.get('wall_law')!='olufsen' or h.get('cells')!=80 or h.get('cfl')!=.125:raise ValueError('Heart trajectory mismatch')
    for kind in ('unmodified10','modified10'):
        comparison[kind]={}
        for field,name,scale in [('pressure_pa','pressure',.1),('flow_m3_s','flow',1e-6)]:
            vals=[]
            for j,s in enumerate(h['samples']):
                for seg in range(3):
                    x=s['segments'][seg]
                    for node in range(11):
                        if node==0:heart=x['start'][field]
                        elif node==10:heart=x['end'][field]
                        else:k=8*node;heart=.5*(x['cells'][k-1][field]+x['cells'][k][field])
                        error=heart-data[kind][name,seg][node][j]*scale;vals.append((abs(error),seg,node,j,error))
            def pack(v):return {'max_abs':v[0],'segment':v[1],'node':v[2],'time_s':v[3]*DT,'signed_error':v[4]}
            comparison[kind][field]={'all':pack(max(vals)),'final_cycle':pack(max(v for v in vals if v[3]>=101))}
    prior_value=prior['comparison']['native_profiles']['80']['pressure_pa']['final_cycle']['max_abs'];actual=comparison['unmodified10']['pressure_pa']['final_cycle']['max_abs'];checks['prior_heart_comparison_replayed']=abs(actual-prior_value)<1e-9
    hypothesis=comparison['modified10']['pressure_pa']['final_cycle']['max_abs']<120.
    r={'status':'passed' if all(checks.values()) and hypothesis else 'failed','control_status':'passed' if all(checks.values()) else 'failed','checks':checks,'hypothesis_pressure_below_120_pa':hypothesis,'native_runs':results,'rebuilt_native_assertions':upstream['upstream_assertions'],'baseline_replay_errors_cgs':replay,'grid_refinement':refinement,'paired_effect_refinement':paired,'paired_effect_maxima':paired_maxima,'heart_comparison':comparison,'original_source_hashes':files0,'patched_material_sha256':files1[material],'heart_sha256':sha(heart_path),'limitations':'Patched upstream delta changes stabilization and boundary terms as well as advection; combined mesh/time refinement; informed idealized case, no clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','control_status','checks','hypothesis_pressure_below_120_pa','baseline_replay_errors_cgs','grid_refinement','paired_effect_refinement','paired_effect_maxima','heart_comparison')}))
    if r['status']!='passed':raise SystemExit('control or intervention hypothesis failed; report retained')
if __name__=='__main__':main(sys.argv[1:])
