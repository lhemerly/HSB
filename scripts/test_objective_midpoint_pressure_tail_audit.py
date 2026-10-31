#!/usr/bin/env python3
"""Exercise independent auditor failure paths on bounded trace mutations."""
import copy
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: test_objective_midpoint_pressure_tail_audit.py TRACE BASELINE PLAN OUTPUT')
    trace, baseline, plan, dest = map(Path, sys.argv[1:])
    data=json.loads(trace.read_bytes())
    auditor=Path(__file__).with_name('audit_objective_midpoint_pressure_tail.py')
    results=[]
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        def run(name, obj, accept):
            src=root/(name+'.json');out=root/(name+'-audit.json')
            src.write_text(json.dumps(obj,allow_nan=False))
            process=subprocess.run([sys.executable,str(auditor),str(src),str(baseline),str(plan),str(out)],capture_output=True,text=True)
            assert (process.returncode==0)==accept,(name,process.returncode,process.stderr[-1000:])
            results.append({'case':name,'expected_acceptance':accept,'exit_code':process.returncode})
            return json.loads(out.read_text()) if accept else None
        incomplete={'completed':False,'failed_case':'pressure-1e-11','failed_steps':16,'phase':'trajectory','error':'synthetic diagnostic failure'}
        failure=run('incomplete',incomplete,True)
        assert not failure['completed'] and not failure['scientific_indicators_passed']
        if not data['completed']:
            results.append({'case':'complete_trace_mutations','skipped':'study did not complete'})
        else:
            good=run('original',data,True);assert good['completed'] and good['audit_integrity']=='passed'
            mutations=[]
            item=copy.deepcopy(data);item['cases'][0]['series'][0]['step_records'][0]['observations'][-1]['pressure_pa'][0]+=1e-3;mutations.append(('pressure_observation',item))
            item=copy.deepcopy(data);item['cases'][0]['series'][0]['step_records'][0]['observations'][0]['candidate_displacement_m'][0][0]+=1e-3;mutations.append(('displacement_observation',item))
            item=copy.deepcopy(data);item['cases'][1]['series'][1]['step_records'][0]['observations'][-1]['pressure_change_pa']+=1e-4;mutations.append(('pressure_change',item))
            item=copy.deepcopy(data);item['cases'][2]['series'][-1]['same_input'][0]['shared_input']['solid_velocity'][0][0]+=1e-3;mutations.append(('shared_input',item))
            item=copy.deepcopy(data);item['cases'][0]['series'][0]['velocity'][0][0]+=1e-3;mutations.append(('replay_endpoint',item))
            item=copy.deepcopy(data);item['cases'][0]['series'][1]['step_records'][0]['time_start_s']+=1.0;mutations.append(('time_origin',item))
            for name,obj in mutations:run(name,obj,False)
    report={'trace_sha256':hashlib.sha256(trace.read_bytes()).hexdigest(),'auditor_sha256':hashlib.sha256(auditor.read_bytes()).hexdigest(),'tests':results}
    dest.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print('auditor mutation checks:',len(results))


if __name__=='__main__':main()
