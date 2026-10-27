#!/usr/bin/env python3
"""Explicit source-relative periodic admission; never claims physical or clinical validity."""
import argparse,hashlib,json,math,resource,time
from pathlib import Path

import coronary_case_data as case_data

POLICY_SCHEMA='coronary-periodic-source-reference-policy-v1'
GATES=('source_hashes_and_field_correspondence','end_start_velocity','end_start_mean_free_pressure','end_start_port_flow_vector','boundary_mass_balance','half_period_velocity_control')
FILES={'mesh.npz','sample.npz','witness-fields.npz','boundary_diagnostics.npz','conditions.npz','field-contract.json'}
JSON_LIMIT=4*1024*1024

class EvidenceError(ValueError): pass
class PeriodicReferenceRejected(EvidenceError):
    def __init__(self,assessment):
        self.assessment=assessment
        super().__init__('periodic source reference rejected: '+', '.join(assessment['reasons']))

def digest(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read_json(path):
    with Path(path).open('rb') as f:
        data=f.read(JSON_LIMIT+1)
    if len(data)>JSON_LIMIT:raise EvidenceError('evidence size limit')
    try: obj=json.loads(data)
    except (ValueError,UnicodeDecodeError) as e:raise EvidenceError('invalid evidence JSON') from e
    if not isinstance(obj,dict):raise EvidenceError('evidence must be an object')
    return obj,hashlib.sha256(data).hexdigest()

def require(condition,message):
    if not condition:raise EvidenceError(message)
def number(value,name):
    require(type(value) in (int,float) and math.isfinite(value), 'invalid '+name)
    return float(value)
def matching(values,expected):
    require(len(values)==len(expected),'audit metric shape')
    for x,y in zip(values,expected,strict=True):
        a=number(x,'audit metric');b=number(y,'diagnostic metric')
        require(math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-12),'audit metric mismatch')

def assess(policy_path,reference_dir,diagnostic_path,audit_path,time_path,case_dir):
    policy_path=Path(policy_path);reference_dir=Path(reference_dir);diagnostic_path=Path(diagnostic_path);audit_path=Path(audit_path);time_path=Path(time_path);case_dir=Path(case_dir)
    policy,policy_hash=read_json(policy_path);r,diagnostic_hash=read_json(diagnostic_path);a,audit_hash=read_json(audit_path);t,time_hash=read_json(time_path);reference,reference_hash=read_json(reference_dir/'preparation.json');package,package_hash=read_json(case_dir/'preparation.json')
    require(policy.get('schema')==POLICY_SCHEMA and policy.get('source_only') is True,'policy schema')
    for key in ('physical_units_verified','timestamps_verified','clinical_validation'):require(policy.get(key) is False,'unsupported policy claim')
    case=policy.get('case');require(isinstance(case,str) and 0<len(case)<=80,'policy case')
    require(r.get('schema')=='coronary-cycle-closure-v1' and r.get('case')==case and r.get('split')=='training_candidate','diagnostic identity')
    require(a.get('schema')=='coronary-cycle-closure-audit-v1' and a.get('passed') is True and a.get('diagnostic_sha256')==diagnostic_hash,'audit identity')
    require(t.get('schema')=='hemo-coronary-source-time-consistency-v1' and t.get('case')==case,'time evidence identity')
    require(reference.get('case')==case and reference.get('split')=='training_candidate','reference identity')
    require(package.get('schema')==case_data.SCHEMA and package.get('case')==case and package.get('split')=='train','case package identity')
    for key in ('physical_units_verified','timestamps_verified'):
        require(r.get(key) is False and a.get(key) is False and t.get(key) is False and reference.get(key) is False and package.get(key) is False,'unexpected unit or timestamp claim')
    require(r.get('clinical_validation') is False and a.get('clinical_validation') is False and package.get('scientific_acceptance') is False,'unexpected clinical or scientific claim')
    require(r.get('reserved_evaluation_loaded') is False and a.get('reserved_evaluation_loaded') is False and package.get('evaluation_assets_loaded') is False,'evaluation asset flag')
    actual={'reference_manifest_sha256':reference_hash,'diagnostic_sha256':diagnostic_hash,'audit_sha256':audit_hash,'time_evidence_sha256':time_hash}
    for k,v in actual.items():require(policy.get(k)==v,'policy digest mismatch: '+k)
    require(r.get('prepared_manifest_sha256')==actual['reference_manifest_sha256']==t.get('prepared_manifest_sha256'),'reference manifest mismatch')
    package_inputs=package.get('input_sha256');require(isinstance(package_inputs,dict) and actual['reference_manifest_sha256'] in package_inputs.values(),'case package not bound to reference')
    require(r.get('plan_sha256')==policy.get('diagnostic_plan_sha256') and r.get('source_time_record_sha256')==actual['time_evidence_sha256'],'diagnostic plan or time mismatch')
    hashes=policy.get('reference_inputs_sha256');require(isinstance(hashes,dict) and set(hashes)==FILES and hashes==r.get('input_sha256')==a.get('input_sha256'),'reference input digest set')
    manifest_hashes=reference.get('output_sha256');require(isinstance(manifest_hashes,dict),'reference manifest hashes')
    for name,h in hashes.items():require(isinstance(h,str) and len(h)==64 and manifest_hashes.get(name)==h and digest(reference_dir/name)==h,'source artifact digest mismatch: '+name)
    source_steps=r.get('source_steps');require(isinstance(source_steps,list) and len(source_steps)==3 and all(type(x) is int and 0<=x<=2**63-1 for x in source_steps) and source_steps[0]<source_steps[1]<source_steps[2] and 2*source_steps[1]==source_steps[0]+source_steps[2],'source step contract')
    dt=number(t.get('source_timestep'),'source timestep');period=number(t.get('source_period'),'source period');require(dt>0 and period>0 and math.isclose((source_steps[-1]-source_steps[0])*dt,period,rel_tol=1e-12,abs_tol=1e-12),'period interval mismatch')
    tr=t.get('results');require(isinstance(tr,dict) and tr.get('consistent_with_hypothesis') is True,'source-time consistency failed')
    time_error=number(tr.get('normalized_rmse'),'time error');require(0<=time_error<=.01 and number(tr.get('phase_shift_control_normalized_rmse'),'phase control')>=.10 and number(tr.get('double_timestep_control_normalized_rmse'),'timestep control')>=.10,'source-time controls failed')
    require(t.get('first_source_step')==source_steps[0] and t.get('last_source_step')==source_steps[-1],'source-time endpoints mismatch')
    stride=t.get('source_step_stride');count=t.get('samples');require(type(stride) is int and stride>0 and type(count) is int and 3<=count<=4096,'source-time sample grid')
    span=source_steps[-1]-source_steps[0];require(span%stride==0 and span//stride+1==count,'source-time count mismatch')
    package_steps=package.get('source_steps');require(isinstance(package_steps,list) and all(type(x) is int for x in package_steps) and len(package_steps)==count and package_steps==list(range(source_steps[0],source_steps[-1]+1,stride)) and source_steps[1] in package_steps,'case package source steps mismatch')
    full=r.get('full_volume_end_start');half=r.get('half_period_control');boundary=r.get('boundary');require(all(isinstance(x,dict) for x in (full,half,boundary)),'diagnostic metrics')
    vf=number(full.get('velocity_relative_l2'),'velocity');pf=number(full.get('mean_free_pressure_relative_l2'),'pressure');vh=number(half.get('velocity_relative_l2'),'half-period velocity');ph=number(half.get('mean_free_pressure_relative_l2'),'half-period pressure');port=number(boundary.get('endpoint_port_vector_relative_l2'),'port closure');mass=number(boundary.get('rms_net_over_inlet_rms'),'mass balance');require(min(vf,pf,vh,ph,port,mass)>=0,'negative relative metric')
    gates=r.get('gates');require(isinstance(gates,dict) and set(gates)==set(GATES) and all(type(v) is bool for v in gates.values()),'diagnostic gates')
    expected={'source_hashes_and_field_correspondence':gates['source_hashes_and_field_correspondence'],'end_start_velocity':vf<=.01,'end_start_mean_free_pressure':pf<=.01,'end_start_port_flow_vector':port<=.01,'boundary_mass_balance':mass<=.01,'half_period_velocity_control':vh>=.10}
    require(gates==expected,'diagnostic gate values inconsistent')
    failed=[k for k in GATES if not gates[k]];require(r.get('failed_gates')==failed and type(r.get('passed_all_diagnostic_gates')) is bool and r['passed_all_diagnostic_gates']==(not failed),'diagnostic status inconsistent')
    require(a.get('diagnostic_failed_gates')==failed,'audit failure status mismatch')
    lumped=a.get('lumped_half_and_endpoint_relative_l2');require(isinstance(lumped,list) and len(lumped)==2 and all(isinstance(x,list) and len(x)==2 for x in lumped),'audit metric shape');matching(lumped[0],[vh,ph]);matching(lumped[1],[vf,pf]);matching([a.get('boundary_rms_net_over_inlet_rms'),a.get('boundary_endpoint_vector_difference')],[mass,port])
    return {'schema':'coronary-periodic-source-reference-assessment-v1','case':case,'eligible':not failed,'reasons':failed,'gates':expected,'policy_sha256':policy_hash,'reference_manifest_sha256':actual['reference_manifest_sha256'],'case_manifest_sha256':package_hash,'diagnostic_sha256':actual['diagnostic_sha256'],'audit_sha256':actual['audit_sha256'],'time_evidence_sha256':actual['time_evidence_sha256'],'source_steps':package_steps,'purpose':'relative source-unit periodic research only','physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'independent_patient_validation':False,'hashes_authenticate_publisher':False}

def load_periodic_reference(policy_path,reference_dir,diagnostic_path,audit_path,time_path,case_dir):
    assessment=assess(policy_path,reference_dir,diagnostic_path,audit_path,time_path,case_dir)
    if not assessment['eligible']:raise PeriodicReferenceRejected(assessment)
    case=case_data.load_case(case_dir,with_training_targets=True)
    require(case.get('case')==assessment['case'] and case.get('source_sha256',{}).get('preparation.json')==assessment['case_manifest_sha256'],'loaded case identity')
    require(case['geometry']['source_steps'].tolist()==assessment['source_steps'],'loaded case source steps')
    return case,assessment

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['policy','reference','diagnostic','audit','time','case','output']:p.add_argument('--'+name,type=Path,required=True)
    x=p.parse_args();start=time.monotonic()
    parent=x.output.parent.resolve();require(not parent.is_relative_to(x.reference.resolve()) and not parent.is_relative_to(x.case.resolve()),'output must be outside input directories')
    result=assess(x.policy,x.reference,x.diagnostic,x.audit,x.time,x.case);result['wall_seconds']=time.monotonic()-start;result['peak_rss_kib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    with x.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'eligible':result['eligible'],'reasons':result['reasons'],'wall_seconds':result['wall_seconds']}));return 0 if result['eligible'] else 2
if __name__=='__main__':raise SystemExit(main())
