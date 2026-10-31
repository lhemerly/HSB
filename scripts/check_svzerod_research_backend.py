#!/usr/bin/env python3
"""Run and audit the two pinned synthetic svZeroDSolver backend fixtures."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import svzerod_research_backend as backend
from compare_svzerod_rcr import SOURCE_HASH, REFERENCE_HASH
from run_svzerod_four_chamber import CASE_SHA


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('module',type=Path)
    p.add_argument('thirty_cycle_directory',type=Path);p.add_argument('new_output_directory',type=Path)
    args=p.parse_args();cases=args.source/'tests/cases'
    paths={'rcr':cases/'pulsatileFlow_R_RCR.json','four_chamber':cases/'piecewise_Chamber_and_Valve.json',
           'reference':cases/'results/result_pulsatileFlow_R_RCR.json'}
    for key,expected in [('rcr',SOURCE_HASH),('four_chamber',CASE_SHA),('reference',REFERENCE_HASH)]:
        if backend.digest(paths[key].read_bytes())!=expected:raise ValueError('source hash mismatch: '+key)
    if backend.digest(args.module.read_bytes())!=backend.MODULE_SHA256:raise ValueError('module hash mismatch')
    root=Path(__file__).resolve().parent.parent
    prior=json.loads((root/'docs/evidence/svzerod-four-chamber-30-cycle.json').read_text())
    if backend.digest((args.thirty_cycle_directory/'external-full.csv').read_bytes())!=prior['artifact_sha256']['external-full.csv']:
        raise ValueError('prior four-chamber trajectory mismatch')
    out=args.new_output_directory.resolve();out.mkdir();results={}
    for name in ('rcr','four_chamber'):
        cfg=json.loads(paths[name].read_text());cfg['simulation_parameters']['output_variable_based']=True
        cfg['simulation_parameters']['output_all_cycles']=True
        config=out/(name+'-case.json');config.write_text(json.dumps(cfg,indent=2)+'\n')
        results[name]=backend.run(config,args.module,out/name,unit_declaration='unverified',provenance='pinned synthetic '+name)
    invalid={'simulation_parameters':{'number_of_cardiac_cycles':1,'number_of_time_pts_per_cardiac_cycle':3,
                                     'output_variable_based':True,'output_all_cycles':True}}
    invalid_path=out/'invalid-case.json';invalid_path.write_text(json.dumps(invalid)+'\n')
    results['failure']=backend.run(invalid_path,args.module,out/'failure',unit_declaration='unverified',
                                   provenance='deliberately invalid synthetic model')
    audit=Path(__file__).with_name('audit_svzerod_research_backend.py')
    with (out/'audit.log').open('w') as log:
        process=subprocess.run([sys.executable,str(audit),str(args.source),str(args.module),str(out/'rcr'),
                                str(out/'four_chamber'),str(out/'failure'),str(args.thirty_cycle_directory),
                                str(out/'audit.json')],stdout=log,stderr=subprocess.STDOUT,check=False)
    print(json.dumps({'runs':{k:v['status'] for k,v in results.items()},'audit_exit_code':process.returncode}))
    if process.returncode!=0:raise SystemExit('backend check failed; inspect audit.log')


if __name__=='__main__':main()
