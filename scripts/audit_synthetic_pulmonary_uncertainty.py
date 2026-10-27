#!/usr/bin/env python3
"""Independent terminal-cycle RK4 and raw transfer audit of the fixed toy grid."""
import argparse, hashlib, json, math, resource, time
from pathlib import Path
import numpy as np

PERIOD = 0.8
MMHG_PA = 133.322387415
FACTORS = {'p05': .5, 'p4': 4., 'p10': 10.}
RV = {'r05': .5, 'r1': 1., 'r15': 1.5}
EDGES = [(0,1,.01,True),(1,2,1.,False),(2,3,.02,False),(3,4,.005,True),
         (4,5,.005,True),(5,6,.1,False),(6,7,.005,False),(7,0,.005,True)]
SHUNT = {'baseline': .5, 'partial': 2., 'closed': None}

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def pressure(t, v, rv):
    phase=(t/PERIOD)%1.; atrial=(t/PERIOD-.75)%1.
    def e(p, active, lo, hi):
        return lo+(hi-lo)*(math.sin(math.pi*p/active)**2 if p<active else 0.)
    return [e(phase,.4,.06,2.)*(v[0]-10.),(v[1]-700.)/1.5,(v[2]-2500.)/100.,
            e(atrial,.2,.05,.25)*(v[3]-10.),e(phase,.4,.03,.8*rv)*(v[4]-10.),
            (v[5]-100.)/5.,(v[6]-400.)/25.,e(atrial,.2,.05,.25)*(v[7]-10.)]

def rhs(t, v, pvr, rv, candidate):
    p=pressure(t,v,rv); deriv=[0.]*8
    for i,(a,b,r,valve) in enumerate(EDGES):
        if i==5: r*=pvr
        dp=p[a]-p[b]
        q=dp/(r*1e4 if valve and dp<0 else r)
        deriv[a]-=q; deriv[b]+=q
    if SHUNT[candidate] is not None:
        q=(p[0]-p[4])/SHUNT[candidate]; deriv[0]-=q; deriv[4]+=q
    return deriv

def reference(t0, initial, pvr, rv, candidate, substeps):
    dt=.004/substeps; y=list(initial); out=[y[:]]
    for sample in range(400):
        for k in range(substeps):
            t=t0+(sample*substeps+k)*dt
            k1=rhs(t,y,pvr,rv,candidate)
            k2=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k1)],pvr,rv,candidate)
            k3=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k2)],pvr,rv,candidate)
            k4=rhs(t+dt,[a+dt*b for a,b in zip(y,k3)],pvr,rv,candidate)
            y=[a+dt*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4)]
        out.append(y[:])
    return np.array(out)

def fraction(a,b,absolute,relative):
    a=np.asarray(a); b=np.asarray(b)
    return float(np.max(np.abs(a-b)/(absolute+relative*np.maximum(np.abs(a),np.abs(b)))))

def raw(data, candidate, rv):
    tr=data['trajectory']; times=np.asarray(tr['times_seconds']); vol=np.asarray(tr['volumes_m3'])
    net=np.asarray(tr['cumulative_transfer_m3']); fwd=np.asarray(tr['directional']['cumulative_forward_m3']); rev=np.asarray(tr['directional']['cumulative_reverse_m3'])
    edges=EDGES if candidate=='closed' else EDGES+[(0,4,0.,False)]
    assert times.shape==(402,) and vol.shape==(402,8) and net.shape==fwd.shape==rev.shape==(402,len(edges))
    assert np.allclose(times[1:],np.linspace(398.4,400.,401),rtol=0,atol=1e-10)
    assert all(np.isfinite(x).all() for x in (times,vol,net,fwd,rev))
    delta=np.diff(net,axis=0); tol=1e-13+1e-10*np.sum(abs(delta),axis=1)
    nodes=np.zeros((401,8))
    for i,(a,b,_,_) in enumerate(edges): nodes[:,a]-=delta[:,i];nodes[:,b]+=delta[:,i]
    balance=float(np.max(abs(np.diff(vol,axis=0)-nodes)/tol[:,None]))
    direction=float(max(np.max(np.maximum(-np.diff(fwd,axis=0),0)/tol[:,None]),np.max(np.maximum(-np.diff(rev,axis=0),0)/tol[:,None])))
    periodic=float(np.max(abs(vol[1:202]-vol[201:402])/np.maximum(np.maximum(abs(vol[1:202]),abs(vol[201:402])),1e-6)))
    drift=float(np.max(abs(vol.sum(axis=1)/vol[0].sum()-1)))
    gross=[]
    for q in (net,fwd,rev):
        x=(q[-1]-q[201])/(times[-1]-times[201])
        gross.append(np.append(x,0.) if candidate=='closed' else x)
    sampled=np.array([pressure(t,v*1e6,rv) for t,v in zip(times[201:],vol[201:])])*MMHG_PA
    peaks=sampled[:,[0,4]].max(axis=0)
    ranges=[[float(sampled[:,i].min()),float(sampled[:,i].max())] for i in (0,4)]
    summary=data['summary']
    summary_error=max(fraction(gross[0],summary['mean_connection_flow_m3_s'],1e-14,1e-9),fraction(gross[1],summary['directional']['forward_m3_s'],1e-14,1e-9),fraction(gross[2],summary['directional']['reverse_m3_s'],1e-14,1e-9),fraction(peaks,[summary['sampled_pressure_range_pa'][i][1] for i in (0,4)],1e-6,1e-9))
    relation=float(np.max(abs(net-(fwd-rev))))
    gates={'positive':bool(np.min(vol)>0), 'volume_conservation':drift<=1e-9,'cycle_convergence':periodic<=.005,'node_balance':balance<=1.,'directional_nonnegative':direction<=1.,'net_equals_directional':relation<=1e-12,'summary_reconstructed':summary_error<=1.}
    return {'gates':gates,'cycle_difference':periodic,'volume_drift':drift,'node_balance_fraction':balance,'direction_fraction':direction,'summary_fraction':summary_error,'directional_relation_max_m3':relation,'volume':vol,'means':gross,'peaks':peaks,'ranges':ranges,'times':times}

def main(run_dir, out):
    start=time.monotonic(); out.mkdir(parents=True,exist_ok=False); (out/'references').mkdir()
    run=json.loads((run_dir/'run.json').read_text()); reports={}
    source_ok=all(sha(run_dir/'sources'/p)==h and sha(p)==h for p,h in run['source_sha256'].items())
    binary_ok=sha(run_dir/'hemo-research')==run['binary_sha256']
    artifacts_ok=True
    for precision in ('standard','refined'):
        rr=run['runs'][precision]; bundle=run_dir/(precision+'-bundle')
        artifacts_ok &= rr['exit_code']==0 and rr['verify']['exit_code']==0 and not rr['timed_out'] and not rr['rss_exceeded'] and rr['wall_seconds']<=120 and rr['peak_rss_kib']<=2*1024*1024
        artifacts_ok &= all(sha(bundle/p)==h for p,h in rr['files'].items())
        artifacts_ok &= sha(run_dir/(precision+'.json'))==run['manifest_sha256'][precision]
        reports[precision]=json.loads((bundle/'report.json').read_text())
    rows=[]
    for p_label,pvr in FACTORS.items():
      for r_label,rv in RV.items():
       sid=p_label+'_'+r_label
       scenarios={precision:next(s for s in reports[precision]['scenarios'] if s['scenario_id']==sid) for precision in reports}
       for candidate in SHUNT:
        try:
            record={k:(s['baseline'] if candidate=='baseline' else next(c['outcome'] for c in s['candidates'] if c['candidate_id']==candidate)) for k,s in scenarios.items()}
            assert all(v['status']=='passed_numerical_checks' for v in record.values())
            standard=raw(record['standard']['data'],candidate,rv); refined=raw(record['refined']['data'],candidate,rv)
            reference_start=time.monotonic(); v=standard['volume'][1:]*1e6
            r1=reference(float(standard['times'][1]),v[0],pvr,rv,candidate,8)
            r2=reference(float(standard['times'][1]),v[0],pvr,rv,candidate,16)
            path=out/'references'/(sid+'-'+candidate+'.json')
            path.write_text(json.dumps({'time_s':standard['times'][1:].tolist(),'step_0_0005_ml':r1.tolist(),'step_0_00025_ml':r2.tolist()},separators=(',',':'))+'\n')
            metrics={'volume_refinement_fraction':fraction(standard['volume'][201:],refined['volume'][201:],1e-11,1e-4),
                     'flow_refinement_fraction':max(fraction(a,b,1e-10,.002) for a,b in zip(standard['means'],refined['means'])),
                     'pressure_refinement_fraction':fraction(standard['peaks'],refined['peaks'],1.,.002),
                     'reference_refinement_fraction':fraction(r1,r2,.01,1e-4), 'reference_agreement_fraction':fraction(v,r2,.01,1e-4),
                     'reference_sha256':sha(path),'reference_wall_s':time.monotonic()-reference_start}
            gates={'standard_'+k:v for k,v in standard['gates'].items()};gates.update({'refined_'+k:v for k,v in refined['gates'].items()})
            for name in ('volume_refinement','flow_refinement','pressure_refinement','reference_refinement','reference_agreement'): gates[name]=metrics[name+'_fraction']<=1.
            for precision,values in [('standard',standard),('refined',refined)]:
                metrics[precision+'_raw_checks']={k:v for k,v in values.items() if k in ('cycle_difference','volume_drift','node_balance_fraction','direction_fraction','summary_fraction','directional_relation_max_m3')}
            passed=all(gates.values()) and source_ok and binary_ok and artifacts_ok
            row={'scenario':sid,'candidate':candidate,'passed':passed,'gates':gates,'metrics':metrics}
            if passed:
                net,fwd,rev=standard['means']; ratio=float(net[5]/net[1]) if net[1]>1e-8 and net[5]>=0 else None
                row['observables']={'systemic_ml_s':float(net[1]*1e6),'pulmonary_ml_s':float(net[5]*1e6),'shunt_net_ml_s':float(net[8]*1e6),'shunt_forward_ml_s':float(fwd[8]*1e6),'shunt_reverse_ml_s':float(rev[8]*1e6),'pulmonary_systemic_ratio':ratio,'lv_pressure_range_mmhg':[x/MMHG_PA for x in standard['ranges'][0]],'rv_pressure_range_mmhg':[x/MMHG_PA for x in standard['ranges'][1]]}
            rows.append(row)
            print(json.dumps({'scenario':sid,'candidate':candidate,'passed':passed,'failed_gates':[k for k,v in gates.items() if not v]}),flush=True)
        except (AssertionError,KeyError,ValueError,StopIteration,IndexError) as exc:
            rows.append({'scenario':sid,'candidate':candidate,'passed':False,'error':repr(exc)})
            print(json.dumps(rows[-1]),flush=True)
    comparisons={}
    for p in FACTORS:
     for r in RV:
      sid=p+'_'+r; selected={x['candidate']:x for x in rows if x['scenario']==sid}
      if len(selected)==3 and all(x['passed'] for x in selected.values()):
       comparisons[sid]={}
       for candidate in ('partial','closed'):
        b=selected['baseline']['observables']; c=selected[candidate]['observables']
        comparisons[sid][candidate]={k:(c[k]-b[k] if c[k] is not None and b[k] is not None else None) for k in ('systemic_ml_s','pulmonary_ml_s','shunt_net_ml_s','shunt_forward_ml_s','shunt_reverse_ml_s','pulmonary_systemic_ratio')}
    elapsed=time.monotonic()-start; size=sum(p.stat().st_size for p in run_dir.rglob('*') if p.is_file())+sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    result={'schema':'synthetic-pulmonary-uncertainty-audit-v1','run_sha256':sha(run_dir/'run.json'),'audit_script_sha256':sha(__file__),'source_ok':source_ok,'binary_ok':binary_ok,'bundle_hashes_and_resources_ok':artifacts_ok,'runs':rows,'comparisons':comparisons,'wall_s':elapsed,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'output_bytes':size,'clinical_acceptance':False,'patient_data':False}
    result['passed']=len(rows)==27 and all(x['passed'] for x in rows) and len(comparisons)==9 and source_ok and binary_ok and artifacts_ok and elapsed<=120 and result['peak_rss_kib']<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
    (out/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    return result['passed']

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--run-dir',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    raise SystemExit(0 if main(args.run_dir,args.output) else 2)
