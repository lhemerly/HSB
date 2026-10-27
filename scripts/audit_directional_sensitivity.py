#!/usr/bin/env python3
"""Run and independently audit directional scenario sensitivity from raw transfers."""
import hashlib,json,resource,shutil,subprocess,time
from pathlib import Path

BUNDLE=Path('data/circuit-directional-comparison-v1/bundle')
SELECTION=Path('examples/synthetic-circuit-directional-sensitivity.json')
ROOT=Path('data/circuit-directional-sensitivity-v3')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def raw_mean(run,connection,candidate,direction,period):
    if candidate is not None and candidate['restriction']['kind']=='closed':
        removed=candidate['connection_index']
        if connection==removed:return 0.
        if connection>removed:connection-=1
    trajectory=run['data']['trajectory'];times=trajectory['times_seconds']; start=run['data']['summary']['cycle_start_s'];end=run['data']['summary']['cycle_end_s']
    matches=[i for i,t in enumerate(times) if abs(t-start)<1e-9]; assert len(matches)==1 and abs(times[-1]-end)<1e-9 and abs(end-start-period)<1e-9
    arr=trajectory['directional']['cumulative_'+direction+'_m3'];return (arr[-1][connection]-arr[matches[0]][connection])/(end-start)

def main():
    ROOT.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    manifest_path=BUNDLE/'manifest.json';report_path=BUNDLE/'report.json';manifest=json.loads(manifest_path.read_text());report=json.loads(report_path.read_text())
    inputs={str(p):sha(p) for p in [manifest_path,report_path,BUNDLE/'checksums.json',BUNDLE/'run.json',SELECTION]}
    sources=[Path('docs/circuit-directional-sensitivity-plan.md'),Path('scripts/audit_directional_sensitivity.py'),Path('crates/hemo-research/src/sensitivity.rs'),Path('crates/hemo-research/tests/sensitivity.rs'),Path('crates/hemo-research/tests/bundle.rs'),Path('Cargo.lock')]
    source_hashes={str(p):sha(p) for p in sources}
    for p in sources:
        dest=ROOT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    binary=ROOT/'hemo-research';shutil.copy2('target/release/hemo-research',binary)
    output=ROOT/'analysis.json'; command=[str(binary),'sensitivity',str(BUNDLE),str(SELECTION),str(output)]
    with (ROOT/'stdout').open('x') as out,(ROOT/'stderr').open('x') as err:
        result=subprocess.run(command,stdout=out,stderr=err,timeout=120,check=False)
    usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    assert result.returncode==0
    analysis=json.loads(output.read_text()); assert analysis['provenance']['manifest_sha256']==inputs[str(manifest_path)] and analysis['provenance']['report_sha256']==inputs[str(report_path)] and analysis['provenance']['selection_sha256']==inputs[str(SELECTION)] and analysis['provenance']['executable_sha256']==sha(binary)
    assert analysis['scenario_ids']==[s['id'] for s in manifest['scenarios']]
    pairs=[]
    for ci,candidate in enumerate(manifest['candidates']):
        metrics=analysis['candidates'][ci]['metrics']; assert analysis['candidates'][ci]['candidate_id']==candidate['id']
        for mi,direction,connection in [(0,'forward',8),(1,'reverse',8),(3,'forward',6),(4,'reverse',6)]:
            metric=metrics[mi];assert metric['unit']=='m3/s' and metric['complete'];expected=[]
            for si,scenario in enumerate(report['scenarios']):
                assert scenario['scenario_id']==manifest['scenarios'][si]['id']
                base=scenario['baseline'];run=scenario['candidates'][ci]['outcome'];assert base['status']==run['status']=='passed_numerical_checks'
                b=raw_mean(base,connection,None,direction,manifest['plan']['period_s']);c=raw_mean(run,connection,candidate,direction,manifest['plan']['period_s']);delta=c-b;pair=metric['scenario_pairs'][si]
                assert pair['scenario_id']==scenario['scenario_id'] and abs(pair['baseline']-b)<=1e-12 and abs(pair['candidate']-c)<=1e-12 and abs(pair['difference']-delta)<=1e-12
                expected.append((delta,scenario['scenario_id']));pairs.append({'candidate':candidate['id'],'scenario':scenario['scenario_id'],'direction':direction,'connection_index':connection,'baseline_m3_s':b,'candidate_m3_s':c,'difference_m3_s':delta})
            lo=min(expected,key=lambda x:x[0]);hi=max(expected,key=lambda x:x[0]);envelope=metric['paired_difference_envelope']
            assert abs(envelope['minimum']-lo[0])<=1e-12 and envelope['minimum_scenario_id']==lo[1] and abs(envelope['maximum']-hi[0])<=1e-12 and envelope['maximum_scenario_id']==hi[1]
    assert len(pairs)==24 and all(sha(p)==h for p,h in inputs.items()) and all(sha(p)==h and sha(ROOT/'sources'/p)==h for p,h in source_hashes.items())
    evidence={'schema':'circuit-directional-sensitivity-v1','passed':True,'command':command,'selected_source_sha256':source_hashes,'inputs_sha256':inputs,'binary_sha256':sha(binary),'analysis_sha256':sha(output),'independent_pairs':pairs,'wall_seconds':time.monotonic()-start,'child_max_rss_kib':usage.ru_maxrss,'child_user_cpu_seconds':usage.ru_utime,'child_system_cpu_seconds':usage.ru_stime,'scenario_only_not_probability':True,'clinical_validation':False,'patient_data_loaded':False,'previous_3d_pressure_failures_remain':True}
    with Path('docs/evidence/circuit-directional-sensitivity-v2.json').open('x') as f:json.dump(evidence,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':True,'pair_count':len(pairs),'wall_seconds':evidence['wall_seconds'],'output':str(output)}))
if __name__=='__main__':main()
