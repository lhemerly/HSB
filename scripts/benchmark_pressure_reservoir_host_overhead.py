#!/usr/bin/env python3
"""Alternating exact-trajectory comparison of frozen and host-optimized fixtures."""
import argparse,json,shutil,statistics,time
from pathlib import Path
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
from benchmark_pressure_reservoir_vulkan_refinement import execute

ROOT=Path('data/direct-flow-validation');FROZEN=ROOT/'pressure-reservoir-vulkan-refinement-v1'
CASES=(('reversed',12,123),('reversed-492',24,492));BACKENDS=('cpu','vulkan')
def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    frozen=json.loads((FROZEN/'results.json').read_text());oldexe=FROZEN/'fixture'
    if not frozen['passed'] or common.sha(oldexe)!=frozen['binary_sha256']:raise RuntimeError('invalid frozen baseline')
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-reservoir-host-overhead-plan.md','scripts/benchmark_pressure_reservoir_host_overhead.py','scripts/audit_pressure_reservoir_host_overhead.py','scripts/benchmark_pressure_reservoir_vulkan_refinement.py','scripts/benchmark_pressure_reservoir_gpu.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel-gpu','--example','pressure_reservoir_gpu_fixture','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build failed')
    exe=out/'candidate';shutil.copy2('target/release/examples/pressure_reservoir_gpu_fixture',exe);shutil.copy2(oldexe,out/'baseline');card=base.card_counters();rows=[];issues=[];inputs={}
    frozenrows={r['name']:r for r in frozen['rows']}
    for case,n,steps in CASES:
        seed=FROZEN/(case+'-cpu')/'initial.f32'; inputs[case]={'seed_sha256':common.sha(seed)}
        for backend in BACKENDS:
            old=frozenrows[case+'-'+backend];prev=FROZEN/(case+'-'+backend);oldreport=json.loads((prev/'report.json').read_text())
            if old['status']!='completed' or any(common.sha(prev/f)!=h for f,h in old['files'].items()) or oldreport!=old['report'] or common.sha(seed)!=old['files']['initial.f32']:raise RuntimeError('bad frozen files')
            for repeat in range(2):
                order=('baseline','candidate') if repeat==0 else ('candidate','baseline')
                for variant in order:
                    directory=out/f'{case}-{backend}-{repeat}-{variant}';directory.mkdir()
                    row=execute(directory,out/variant,case,backend,seed,card,deadline)
                    row.update({'variant':variant,'repeat':repeat,'directory':str(directory.relative_to(out))})
                    if row['status']=='completed':
                        r=row['report'];row['checks']={'history_exact':r['records']==oldreport['records'],'initial_exact':row['files'].get('initial.f32')==old['files']['initial.f32'],
                          'final_exact':row['files'].get('final.f32')==old['files']['final.f32'],'ledger_exact':r['collision_source_accumulated_kg']==oldreport['collision_source_accumulated_kg'],
                          'hardware':backend!='vulkan' or (r['backend']['backend']=='Vulkan' and r['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu') and r['timing']['channel_trials']==2*steps)}
                        row['passed']=all(row['checks'].values())
                    else:row['checks']={'completed':False};row['passed']=False
                    if not row['passed']:issues.append(row['directory'])
                    rows.append(row);print(json.dumps({'run':row['directory'],'passed':row['passed'],'wall_s':row.get('wall_s')}),flush=True)
    timings={}
    for case,_,_ in CASES:
        for backend in BACKENDS:
            timing={variant:[r['wall_s'] for r in rows if r['case']==case and r['backend']==backend and r['variant']==variant and r['status']=='completed'] for variant in ('baseline','candidate')}
            if all(len(x)==2 for x in timing.values()):
                timing['baseline_median_s']=statistics.median(timing['baseline']);timing['candidate_median_s']=statistics.median(timing['candidate']);timing['ratio']=timing['candidate_median_s']/timing['baseline_median_s']
            timings[case+'-'+backend]=timing
    checks={'complete':len(rows)==16 and all(r['passed'] for r in rows),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-reservoir-host-overhead-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,'timings':timings,'inputs':inputs,'source_sha256':hashes,
       'frozen_results_sha256':common.sha(FROZEN/'results.json'),'baseline_binary_sha256':common.sha(out/'baseline'),'candidate_binary_sha256':common.sha(exe),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'timings':timings,'checks':checks}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
