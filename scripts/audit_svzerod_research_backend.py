#!/usr/bin/env python3
"""Audit two real synthetic backend runs against pinned prior references."""
import argparse
import csv
import json
from pathlib import Path

import svzerod_research_backend as backend
from compare_svzerod_rcr import SOURCE_HASH, REFERENCE_HASH
from run_svzerod_four_chamber import CASE_SHA


def file_hash(path):
    return backend.digest(path.read_bytes())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('module',type=Path)
    p.add_argument('rcr_run',type=Path);p.add_argument('four_chamber_run',type=Path)
    p.add_argument('failed_run',type=Path);p.add_argument('thirty_cycle_directory',type=Path)
    p.add_argument('new_report',type=Path);args=p.parse_args()
    root=Path(__file__).resolve().parent.parent;cases=args.source/'tests/cases'
    rcr_source=cases/'pulsatileFlow_R_RCR.json';four_source=cases/'piecewise_Chamber_and_Valve.json'
    reference=cases/'results/result_pulsatileFlow_R_RCR.json'
    for path,expected in ((rcr_source,SOURCE_HASH),(four_source,CASE_SHA),(reference,REFERENCE_HASH),
                          (args.module,backend.MODULE_SHA256)):
        if file_hash(path)!=expected:raise ValueError('pinned input mismatch: '+str(path))
    prior_path=root/'docs/evidence/svzerod-four-chamber-30-cycle.json';prior=json.loads(prior_path.read_text())
    trajectory=args.thirty_cycle_directory/'external-full.csv'
    if file_hash(trajectory)!=prior['artifact_sha256']['external-full.csv']:
        raise ValueError('retained four-chamber reference mismatch')
    runs={name:json.loads((path/'execution.json').read_text()) for name,path in
          [('rcr',args.rcr_run),('four_chamber',args.four_chamber_run),('failure',args.failed_run)]}
    adapter_hash=file_hash(root/'scripts/svzerod_research_backend.py')
    for name,path in [('rcr',args.rcr_run),('four_chamber',args.four_chamber_run),('failure',args.failed_run)]:
        receipt=runs[name]
        if (receipt['input_sha256']!=file_hash(path/'case.json') or receipt['module_sha256']!=backend.MODULE_SHA256
                or receipt['adapter_sha256']!=adapter_hash or receipt['solver_log_sha256']!=file_hash(path/'solver.log')):
            raise ValueError('backend receipt mismatch: '+name)
    for name,path,original in [('rcr',args.rcr_run,rcr_source),('four_chamber',args.four_chamber_run,four_source)]:
        cfg=json.loads(original.read_text());cfg['simulation_parameters']['output_variable_based']=True
        cfg['simulation_parameters']['output_all_cycles']=True
        if json.loads((path/'case.json').read_text())!=cfg:raise ValueError('unexpected case changes: '+name)
        if runs[name]['status']!='passed' or runs[name]['output_sha256']!=file_hash(path/'output.csv'):
            raise ValueError('backend output mismatch: '+name)
        backend.validate_output(path/'output.csv',runs[name]['bounds']['expected_samples'])
    published=json.loads(reference.read_text())
    mapping={'flow:INFLOW:branch0_seg0':'flow_in','flow:branch0_seg0:OUT':'flow_out',
             'pressure:INFLOW:branch0_seg0':'pressure_in','pressure:branch0_seg0:OUT':'pressure_out'}
    errors={k:0. for k in mapping};counts={k:0 for k in mapping};time_error=0.
    with (args.rcr_run/'output.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            name=row['name']
            if name in mapping:
                i=counts[name];key=str(i)
                errors[name]=max(errors[name],abs(float(row['y'])-float(published[mapping[name]][key])))
                time_error=max(time_error,abs(float(row['time'])-float(published['time'][key])))
                counts[name]+=1
    result={'schema':'heart-svzerod-research-backend-audit-v1',
            'scope':'two synthetic external regression checks; not patient or clinical validation',
            'rcr_field_max_absolute_error':errors,'rcr_time_max_absolute_error':time_error,
            'rcr_counts':counts,'four_chamber_output_sha256':runs['four_chamber']['output_sha256'],
            'prior_trajectory_sha256':file_hash(trajectory),'prior_receipt_sha256':file_hash(prior_path),
            'run_receipt_sha256':{name:file_hash(path/'execution.json') for name,path in
                 [('rcr',args.rcr_run),('four_chamber',args.four_chamber_run),('failure',args.failed_run)]},
            'source_case_sha256':{'rcr':SOURCE_HASH,'four_chamber':CASE_SHA},
            'published_rcr_reference_sha256':REFERENCE_HASH,'module_sha256':backend.MODULE_SHA256,
            'adapter_sha256':adapter_hash,'audit_sha256':file_hash(Path(__file__))}
    result['checks']={'rcr_all_fields_and_times':set(counts.values())=={2001} and max(errors.values())<1e-7 and time_error<1e-9,
                      'four_chamber_byte_identical':runs['four_chamber']['output_sha256']==file_hash(trajectory),
                      'failed_run_recorded':runs['failure']['status']=='failed' and runs['failure'].get('exit_code',0)!=0}
    with args.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['checks'],sort_keys=True))
    if not all(result['checks'].values()):raise SystemExit('backend audit failed; see report')


if __name__=='__main__':main()
