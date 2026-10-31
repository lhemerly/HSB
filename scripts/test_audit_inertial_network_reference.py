#!/usr/bin/env python3
"""Reject corrupted trajectory/reference artifacts in isolated audit reruns."""
import json,shutil,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    source=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();audit=json.loads((source/'audit.json').read_text());assert audit['audit_integrity']=='passed'
    cases={}
    for tag in ('bad-reference','bad-port','bad-volume','missing-case'):
        root=out/(tag+'-input');root.mkdir();shutil.copyfile(source/'reference.json',root/'reference.json');shutil.copyfile(source/'baseline-case.json',root/'baseline-case.json')
        for n in (16,32,64,128):
            (root/f'case-{n}').mkdir();shutil.copyfile(source/f'case-{n}/case.json',root/f'case-{n}/case.json')
        if tag=='bad-reference':
            p=root/'reference.json';v=json.loads(p.read_text());v['status']='failed';p.write_text(json.dumps(v))
        elif tag=='missing-case':(root/'case-128/case.json').unlink()
        else:
            p=root/'case-32/case.json';v=json.loads(p.read_text());row=v['history'][6]
            if tag=='bad-port':row['report']['endpoint_ports'][0]['outward_flow']+=1e-7
            else:row['compartment_volumes'][0]=0.
            p.write_text(json.dumps(v))
        target=out/(tag+'-audit.json');result=run(out,tag,[sys.executable,str(ROOT/'scripts/audit_inertial_network_reference.py'),str(root),str(target)])
        assert result['exit_code']!=0 and result['stop_reason'] is None and not target.exists(),tag
        cases[tag]={'exit_code':result['exit_code'],'output_created':target.exists(),'stderr_sha256':result['stderr_sha256']}
    result={'schema':'inertial-network-reference-guards-v1','status':'passed','audit_script_sha256':sha(ROOT/'scripts/audit_inertial_network_reference.py'),'source_audit_sha256':sha(source/'audit.json'),'cases':cases}
    with (out/'guards.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
