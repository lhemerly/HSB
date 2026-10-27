#!/usr/bin/env python3
"""Exercise synthetic manifest, integrity verification, replay and archived traces."""
import argparse,csv,hashlib,json,shutil,subprocess,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as prior

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(path):
    with open(path) as f:return np.array([[float(x) for x in row] for row in list(csv.reader(f))[1:]])

def main(out):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();deadline=start+1800
    oldroot=Path('data/circuit-comparison-v2');oldpath=oldroot/'results.json';auditpath=Path('data/circuit-comparison-audit-v1.json')
    old=json.loads(oldpath.read_text());audit=json.loads(auditpath.read_text())
    if not old['passed'] or not audit['passed'] or sha(oldpath)!=audit['results_sha256']:raise RuntimeError('prior comparison audit failed')
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[Path('docs/circuit-manifest-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),script,
           Path('scripts/make_synthetic_shunt_manifest.py'),Path('scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-research'):paths += [p for p in (Path('crates')/name).rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    build=['cargo','+1.99.0','build','--offline','--locked','--release','-p','hemo-research']
    b=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(b.stdout);(out/'build.stderr').write_bytes(b.stderr)
    if b.returncode:raise RuntimeError('build failed')
    exe=out/'hemo-research';shutil.copy2('target/release/hemo-research',exe)
    manifest=out/'synthetic.json';generated=subprocess.run(['python3','scripts/make_synthetic_shunt_manifest.py','--output',str(manifest)],capture_output=True,timeout=30)
    if generated.returncode:raise RuntimeError('fixture generation failed')
    runs=[]
    def run(name,args,expect_success):
        rec=prior.execute([str(exe),*map(str,args)],out/(name+'.stdout'),out/(name+'.stderr'),deadline)
        rec['name']=name;rec['expected_success']=expect_success;rec['as_expected']=(rec['exit_code']==0)==expect_success and rec['resource_passed'];runs.append(rec)
        return rec
    bundle=out/'bundle';replay=out/'replay'
    if not run('run',['run',manifest,bundle],True)['as_expected']:raise RuntimeError('baseline run failed')
    run('verify',['verify',bundle],True);run('replay',['replay',bundle,replay],True);run('verify-replay',['verify',replay],True)
    report=json.loads((bundle/'report.json').read_text());record=json.loads((bundle/'run.json').read_text());checks=json.loads((bundle/'checksums.json').read_text())
    replay_record=json.loads((replay/'run.json').read_text())
    hash_checks={'manifest':sha(bundle/'manifest.json')==checks['manifest_sha256']==record['manifest_sha256']==sha(manifest),
       'report':sha(bundle/'report.json')==checks['report_sha256']==record['report_sha256'],
       'run':sha(bundle/'run.json')==checks['run_sha256'],'binary':sha(exe)==record['executable_sha256'],
       'bitwise_replay':sha(bundle/'report.json')==sha(replay/'report.json') and replay_record['report_bitwise_matches'] is True and replay_record['replay_of_report_sha256']==record['report_sha256']}
    snapshots={p.name:sha(p) for p in bundle.iterdir()};run('existing-destination',['run',manifest,bundle],False)
    hash_checks['existing_destination_unchanged']=snapshots=={p.name:sha(p) for p in bundle.iterdir()}
    for filename in ('manifest.json','report.json','run.json','checksums.json'):
        target=out/('corrupt-'+filename.replace('.','-'));shutil.copytree(bundle,target)
        path=target/filename;data=bytearray(path.read_bytes());data[len(data)//2]^=1;path.write_bytes(data)
        run('verify-corrupt-'+filename.replace('.','-'),['verify',target],False)
    target=out/'missing';shutil.copytree(bundle,target);(target/'report.json').unlink();run('verify-missing',['verify',target],False)
    other=out/'different-binary';shutil.copy2(exe,other)
    with other.open('ab') as f:f.write(b'\0')
    mismatch=prior.execute([str(other),'replay',str(bundle),str(out/'wrong-executable-replay')],out/'wrong-executable.stdout',out/'wrong-executable.stderr',deadline)
    mismatch.update({'name':'wrong-executable','expected_success':False,'as_expected':mismatch['exit_code']!=0 and mismatch['resource_passed'] and not (out/'wrong-executable-replay').exists()});runs.append(mismatch)
    original=json.loads(manifest.read_text())
    for name,content in [('patient',json.dumps({**original,'case_kind':'patient'}).encode()),('malformed',b'{'),('oversized',b' '*(1024*1024+1)),('unknown-field',json.dumps({**original,'unknown':1}).encode())]:
        source=out/(name+'.json');source.write_bytes(content);target=out/(name+'-bundle')
        rec=run('reject-'+name,['run',source,target],False);rec['as_expected']=rec['as_expected'] and not target.exists()
    cases=[('rejected-request',lambda v:v['plan'].__setitem__('cycles',2)),
           ('bad-candidate',lambda v:v['candidates'][0].__setitem__('connection_index',99)),
           ('exhausted',lambda v:v['plan']['integrator'].__setitem__('maximum_attempts',1))]
    failure_checks={}
    for name,edit in cases:
        v=json.loads(json.dumps(original));edit(v);source=out/(name+'.json');source.write_text(json.dumps(v));target=out/(name+'-bundle')
        run(name,['run',source,target],name!='rejected-request');run('verify-'+name,['verify',target],True)
        result=json.loads((target/'report.json').read_text())
        if name=='rejected-request':failure_checks[name]=result['status']=='request_failed'
        elif name=='bad-candidate':failure_checks[name]=all(s['candidates'][0]['outcome']['status']=='failed' and s['candidates'][0]['difference'] is None for s in result['scenarios'])
        else:failure_checks[name]=all(s['baseline']['status']=='failed' and all(c['difference'] is None for c in s['candidates']) for s in result['scenarios'])
    with (oldroot/'comparison'/'summary.csv').open() as f:summary={(r['scenario'],r['candidate'],r['kind'],int(r['index'])):r for r in csv.DictReader(f)}
    oldrows={(r['scenario'],r['candidate']):r for r in old['rows']};rows=[]
    for scenario in report['scenarios']:
        sid=scenario['scenario_id'];items=[('baseline',scenario['baseline'],None)]+[(c['candidate_id'],c['outcome'],c['difference']) for c in scenario['candidates']]
        for cid,oc,difference in items:
            if oc['status']!='passed_numerical_checks':rows.append({'scenario':sid,'candidate':cid,'passed':False,'status':oc['status']});continue
            d=oc['data'];t=d['trajectory'];vol=np.array(t['volumes_m3']);q=np.array(t['cumulative_transfer_m3']);times=np.array(t['times_seconds'])
            path=oldroot/'comparison'/f'{sid}-{cid}.csv'
            if sha(path)!=oldrows[sid,cid]['trace_sha256']:raise RuntimeError('old trace hash')
            reference=read(path);expected_v=reference[:,1:9];expected_q=reference[:,9:]
            volume=float(np.max(np.abs(vol-expected_v)*1e6/(.01+1e-4*np.max(np.abs(expected_v)*1e6,axis=0))))
            local=(q[1:]-q[1])*1e6;local_ref=(expected_q[1:]-expected_q[1])*1e6
            transfer=float(np.max(np.abs(local-local_ref)/(.001+1e-4*np.max(np.abs(local_ref),axis=0))))
            sf=d['summary']['mean_connection_flow_m3_s'];sp=d['summary']['sampled_pressure_range_pa']
            flow=max(abs(sf[i]-float(summary[sid,cid,'flow',i]['low'])) for i in range(len(sf)))
            pressure=max(max(abs(pair[0]-float(summary[sid,cid,'pressure',i]['low'])),abs(pair[1]-float(summary[sid,cid,'pressure',i]['high']))) for i,pair in enumerate(sp))
            delta_ok=cid=='baseline' and difference is None or cid!='baseline' and difference is not None
            if difference is not None:
                delta_ok=delta_ok and all(abs(x-float(summary[sid,cid,'flow',i]['delta_low']))<=1e-12 for i,x in enumerate(difference['mean_connection_flow_m3_s']))
                delta_ok=delta_ok and all(max(abs(x[0]-float(summary[sid,cid,'pressure',i]['delta_low'])),abs(x[1]-float(summary[sid,cid,'pressure',i]['delta_high'])))<=1e-8 for i,x in enumerate(difference['sampled_pressure_range_pa']))
            checks_row={'same_initial':bool(np.array_equal(vol[0],expected_v[0])),'times':bool(np.max(np.abs(times-reference[:,0]))<=1e-10),
                'volumes':volume<=1.,'transfers':transfer<=1.,'flows':flow<=1e-12,'pressures':pressure<=1e-8,'delta':bool(delta_ok),
                'closed_edge':cid!='closed' or sf[8]==0.}
            rows.append({'scenario':sid,'candidate':cid,'passed':all(checks_row.values()),'checks':checks_row,'volume_tolerance_fraction':volume,
                'transfer_tolerance_fraction':transfer,'max_flow_error_m3_s':flow,'max_pressure_error_pa':pressure,'archived_trace_sha256':sha(path)})
            print(json.dumps({'scenario':sid,'candidate':cid,'passed':all(checks_row.values())}),flush=True)
    output_bytes=sum(p.stat().st_size for p in out.rglob('*') if p.is_file());unchanged=all(sha(Path(p))==h for p,h in hashes.items())
    passed=len(rows)==9 and all(r['passed'] for r in rows) and all(r['as_expected'] for r in runs) and all(hash_checks.values()) and all(failure_checks.values()) and unchanged and time.monotonic()<=deadline and output_bytes<=1024**3
    result={'schema':'circuit-manifest-validation-v1','passed':passed,'source_sha256':hashes,'source_unchanged':unchanged,'prior_results_sha256':sha(oldpath),'prior_audit_sha256':sha(auditpath),
       'fixture_source_sha256':sha('data/circuit-integrated-transfers-v1/sources/crates/hemo-solver-0d/examples/synthetic_shunt.rs'),
       'build_command':build,'binary_sha256':sha(exe),'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),
       'fixture_manifest_sha256':sha(manifest),'run_record':record,'replay_record':replay_record,'hash_checks':hash_checks,'failure_checks':failure_checks,
       'runs':runs,'rows':rows,'wall_s':time.monotonic()-start,'output_bytes':output_bytes,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
