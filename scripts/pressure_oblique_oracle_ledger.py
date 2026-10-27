#!/usr/bin/env python3
"""Account for saved pressure-ghost research runs using their original mass ledger."""
import gzip, hashlib, json, resource, sys, time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import W
from audit_fractional_angle_holdout import geometric_reference, L, G
ROOT=Path(__file__).resolve().parents[1]
RUN_HASH='b3d91159f7e6fbef9dd58b9eb4980b40f959891b13e442b86efeacc4b6e4754b'

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p,width):
    with gzip.open(p,'rb') as f: return np.frombuffer(f.read(),'<f8').reshape(-1,width)
def main(run_dir,out):
    start=time.monotonic(); run_dir=Path(run_dir); out=Path(out)
    assert sha(run_dir/'run.json')==RUN_HASH
    run=json.loads((run_dir/'run.json').read_text()); assert len(run['cases'])==8
    for name in ('scripts/audit_fractional_angle_holdout.py','scripts/audit_sparse_pressure_replay.py'):
        assert sha(ROOT/name)==run['source_sha256'][name]
    prior_path=ROOT/'docs/evidence/pressure-oblique-error-decomposition-results.json'
    prior=json.loads(prior_path.read_text()); assert prior['run_sha256']==RUN_HASH
    old_path=ROOT/'docs/evidence/pressure-ledger-transient-results.json'; old=json.loads(old_path.read_text())
    cases={}
    for name,row in run['cases'].items():
        source=ROOT/row['source']; case=run_dir/name
        assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded']
        for filename,digest in row['input_hashes'].items(): assert sha(source/filename)==digest
        assert sha(run_dir/(name+'.stdout'))==row['stdout_sha256']
        report=json.loads((case/'report.json').read_text()); assert report==json.loads((run_dir/(name+'.stdout')).read_text()) and report['completed']
        for filename in ('terminal.f64.gz','ledger.f64.gz'): assert sha(case/filename)==report['outputs'][filename]
        r=json.loads((source/'report.json').read_text()); idx=np.fromfile(source/'indices.u32','<u4'); nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3); original=np.fromfile(source/'original.u8','u1'); keep=original[idx].astype(bool)
        assert len(idx)==r['fluid_cells'] and keep.sum()==r['original_fluid_cells'] and set(idx[~keep])==set(nodes[:,0])
        initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8'); final=read(case/'terminal.f64.gz',19); ledger=read(case/'ledger.f64.gz',3)
        assert len(idx)==len(initial)==4*len(final) and len(ledger)==report['steps_completed'] and np.isfinite(ledger).all() and np.isfinite(final).all()
        final=np.tile(final,(4,1)); n=int(keep.sum()); h=r['spacing_m']; dt=r['timestep_s']; density=r['density_kg_m3']; scale=density*(h/dt)**2/3; mass_scale=density*h**3
        # The offset is required because source lattice weights were stored in f32.
        weight_offset=float(np.sum(W)-1.)
        p0=(float(initial[keep].sum())/n+weight_offset)*scale; p1=(float(final[keep].sum())/n+weight_offset)*scale
        coeff=scale/(n*mass_scale); ports=(-ledger[:,:2].sum(axis=0)*coeff); collision=float(ledger[:,2].sum()*coeff)
        err=abs(p1-p0-float(ports.sum())-collision); assert err<=1e-7
        initial_mass=float(np.sum(initial[keep]+W)*mass_scale); final_mass=float(np.sum(final[keep]+W)*mass_scale)
        residual=abs(final_mass-initial_mass+float(ledger[:,:2].sum())-float(ledger[:,2].sum()))/initial_mass; assert residual<=1e-8
        full_original,_,_,_,s,_=geometric_reference(r); assert np.array_equal(keep,full_original[idx])
        pref=float(np.mean(G*(L/2-s[idx][keep]))); global_error=p1-pref
        case_result={'original_cells':n,'initial_mean_pa':p0,'terminal_mean_pa':p1,'reference_mean_pa':pref,'terminal_global_error_pa':global_error,'central_region_mean_error_pa':prior['cases'][name]['mean_offset_pa'],'pressure_change_pa':p1-p0,'inlet_contribution_pa':float(ports[0]),'outlet_contribution_pa':float(ports[1]),'net_port_contribution_pa':float(ports.sum()),'collision_contribution_pa':collision,'ledger_identity_error_pa':err,'relative_mass_residual':residual}
        if name.startswith('n16-') and name.endswith('-baseline'):
            factor=int(name.split('-')[1][:-1]); previous=next(x for x in old['rows'] if x['geometry']=='oblique' and x['factor']==factor and x['backend']=='cpu')
            # The previous report used f32 states and omitted the fixed f32-weight offset.
            case_result['earlier_f32_comparison']={'prior_terminal_mean_pa':previous['final_mean_pa'],'weight_offset_pa':weight_offset*scale,'terminal_delta_after_offset_pa':p1-(previous['final_mean_pa']+weight_offset*scale),'inlet_delta_pa':float(ports[0])-previous['cumulative_port_pa'][0],'outlet_delta_pa':float(ports[1])-previous['cumulative_port_pa'][1],'collision_delta_pa':collision-previous['cumulative_collision_pa']}
        cases[name]=case_result
    pairs={}
    keys=['pressure_change_pa','terminal_global_error_pa','central_region_mean_error_pa','inlet_contribution_pa','outlet_contribution_pa','net_port_contribution_pa','collision_contribution_pa']
    for case in ('n8-1x','n16-1x','n16-2x','n16-4x'):
        a=cases[case+'-baseline']; b=cases[case+'-oracle']; pairs[case]={k:b[k]-a[k] for k in keys}
    result={'schema':'pressure-oblique-oracle-ledger-v1','input_run_sha256':RUN_HASH,'prior_decomposition_sha256':sha(prior_path),'earlier_f32_report_sha256':sha(old_path),'plan_sha256':sha(ROOT/'docs/pressure-oblique-oracle-ledger-plan.md'),'script_sha256':sha(__file__),'cases':cases,'paired_oracle_minus_baseline':pairs,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
    assert result['wall_s']<=60 and result['peak_rss_kib']<=1024*1024
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n'); print(json.dumps(pairs,indent=2))
if __name__=='__main__': main(*sys.argv[1:])
