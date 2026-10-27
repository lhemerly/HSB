#!/usr/bin/env python3
"""Audit explicit flow ratios against saved integrated circuit transfers."""
import hashlib,json,resource,shutil,subprocess,time
from pathlib import Path

BUNDLE=Path('data/circuit-directional-comparison-v1/bundle')
SELECT=Path('examples/synthetic-circuit-flow-ratio-sensitivity.json')
ROOT=Path('data/circuit-flow-ratio-sensitivity-v1')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def raw_mean(run,index,candidate,period):
    if candidate and candidate['restriction']['kind']=='closed':
        removed=candidate['connection_index']
        if index==removed:return 0.
        if index>removed:index-=1
    d=run['data'];t=d['trajectory']['times_seconds'];summ=d['summary']; start=summ['cycle_start_s'];end=summ['cycle_end_s'];matches=[i for i,v in enumerate(t) if abs(v-start)<1e-9]
    assert len(matches)==1 and abs(t[-1]-end)<1e-9 and abs(end-start-period)<1e-9
    q=d['trajectory']['cumulative_transfer_m3'];return (q[-1][index]-q[matches[0]][index])/(end-start)
def run(binary,bundle,selection,out):
    r=subprocess.run([str(binary),'sensitivity',str(bundle),str(selection),str(out)],capture_output=True,text=True,timeout=120,check=False)
    assert r.returncode==0,(r.returncode,r.stdout,r.stderr)
    return json.loads(out.read_text())
def main():
    ROOT.mkdir(parents=True,exist_ok=False);start=time.monotonic();manifest_path=BUNDLE/'manifest.json';report_path=BUNDLE/'report.json'
    m=json.loads(manifest_path.read_text());r=json.loads(report_path.read_text());selection=json.loads(SELECT.read_text());metric=selection['metrics'][0]
    files=[manifest_path,report_path,BUNDLE/'checksums.json',BUNDLE/'run.json',SELECT]
    inputs={str(p):sha(p) for p in files};sources=[Path(p) for p in ['scripts/audit_circuit_flow_ratio.py','docs/circuit-flow-ratio-sensitivity-plan.md','crates/hemo-research/src/sensitivity.rs','crates/hemo-research/tests/sensitivity.rs','crates/hemo-research/tests/bundle.rs','Cargo.lock']];source_sha={str(p):sha(p) for p in sources}
    for p in sources:
        dest=ROOT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    binary=ROOT/'hemo-research';shutil.copy2('target/release/hemo-research',binary);out=ROOT/'ratio-analysis.json';analysis=run(binary,BUNDLE,SELECT,out)
    assert analysis['provenance']['manifest_sha256']==inputs[str(manifest_path)] and analysis['provenance']['report_sha256']==inputs[str(report_path)] and analysis['provenance']['selection_sha256']==inputs[str(SELECT)] and analysis['provenance']['executable_sha256']==sha(binary)
    pairs=[]
    for ci,candidate in enumerate(m['candidates']):
        assert analysis['candidates'][ci]['candidate_id']==candidate['id'];a=analysis['candidates'][ci]['metrics'][0];assert a['metric']==metric and a['unit']=='1' and a['complete'];expected=[]
        for si,sc in enumerate(r['scenarios']):
            assert sc['scenario_id']==m['scenarios'][si]['id'];base=sc['baseline'];target=sc['candidates'][ci]['outcome'];assert base['status']==target['status']=='passed_numerical_checks'
            bn=raw_mean(base,metric['index'],None,m['plan']['period_s']);bd=raw_mean(base,metric['denominator_index'],None,m['plan']['period_s']);cn=raw_mean(target,metric['index'],candidate,m['plan']['period_s']);cd=raw_mean(target,metric['denominator_index'],candidate,m['plan']['period_s']);assert min(bn,cn)>=0 and min(bd,cd)>metric['minimum_denominator_flow_m3_s']
            b=bn/bd;c=cn/cd;delta=c-b;pair=a['scenario_pairs'][si]
            assert pair['scenario_id']==sc['scenario_id'] and pair['baseline_metric_status']==pair['candidate_metric_status']=='available' and abs(pair['baseline']-b)<=1e-10 and abs(pair['candidate']-c)<=1e-10 and abs(pair['difference']-delta)<=1e-10
            expected.append((delta,sc['scenario_id']));pairs.append({'candidate':candidate['id'],'scenario':sc['scenario_id'],'baseline_numerator_m3_s':bn,'baseline_denominator_m3_s':bd,'candidate_numerator_m3_s':cn,'candidate_denominator_m3_s':cd,'baseline_ratio':b,'candidate_ratio':c,'difference':delta})
        lo=min(expected,key=lambda x:x[0]);hi=max(expected,key=lambda x:x[0]);e=a['paired_difference_envelope'];assert abs(e['minimum']-lo[0])<1e-10 and e['minimum_scenario_id']==lo[1] and abs(e['maximum']-hi[0])<1e-10 and e['maximum_scenario_id']==hi[1]
    assert len(pairs)==6
    replays=[]
    configs=[('net','data/circuit-sensitivity-v2/bundle','examples/synthetic-circuit-sensitivity.json','data/circuit-sensitivity-v2/sensitivity.json'),('directional',str(BUNDLE),'examples/synthetic-circuit-directional-sensitivity.json','data/circuit-directional-sensitivity-v3/analysis.json')]
    for name,bundle,select,old in configs:
        output=ROOT/(name+'-replay.json');new=run(binary,Path(bundle),Path(select),output);prior=json.loads(Path(old).read_text());old_exe=prior['provenance'].pop('executable_sha256');new_exe=new['provenance'].pop('executable_sha256');assert prior==new and new_exe==sha(binary)
        replays.append({'name':name,'prior_sha256':sha(old),'current_sha256':sha(output),'prior_executable_sha256':old_exe,'current_executable_sha256':new_exe,'identical_except_executable_hash':True})
    assert all(sha(p)==h for p,h in inputs.items()) and all(sha(p)==h and sha(ROOT/'sources'/p)==h for p,h in source_sha.items())
    usage=resource.getrusage(resource.RUSAGE_CHILDREN);ev={'schema':'circuit-flow-ratio-sensitivity-v1','passed':True,'input_sha256':inputs,'selected_source_sha256':source_sha,'binary_sha256':sha(binary),'analysis_sha256':sha(out),'independent_pairs':pairs,'prior_replays':replays,'wall_seconds':time.monotonic()-start,'child_max_rss_kib':usage.ru_maxrss,'clinical_validation':False,'patient_data_loaded':False,'scenario_envelope_not_probability':True}
    with Path('docs/evidence/circuit-flow-ratio-sensitivity.json').open('x') as f:json.dump(ev,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':True,'independent_pairs':len(pairs),'wall_seconds':ev['wall_seconds'],'child_max_rss_kib':ev['child_max_rss_kib']}))
if __name__=='__main__':main()
