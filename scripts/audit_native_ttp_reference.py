#!/usr/bin/env python3
"""Compare the retained native ionic model with CEPS-distributed equations/data."""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile
import time

import numpy as np

ARCHIVE='3baedc3e3b3da7fc8aee9861cb7879bbc1294834c6282258daad21956fe3670a'
FILES={'tests/data/ode/cellMlModels/TTP06Epi.py':'ff05da33b1439a32629ed4048063c08713ee6ff43f05a72934d0827542dd8d9b',
       'tests/data/ode/TP06EpiRef.dat':'3a8e482091e481abf190e16eaf6feb357471c1cfc1f32902b0edfbf3e17a7f60',
       'tests/ode/TestIonicModels.hpp':'c9b3116b61cbe31ce0788c35988a5cf776d401bdd2baf991b14bfa7219f9bdd1'}
X=[0,1,2,3,10,17,18];G=[4,5,6,7,8,9,11,12,13,14,15,16]


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def metrics(actual,reference):
    error=actual-reference
    return {'maximum_absolute_error_mv':float(abs(error).max()),'relative_l2':float(np.linalg.norm(error)/np.linalg.norm(actual))}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['probe_build','native_build','ceps_archive','ceps_source','new_output']:p.add_argument(name,type=Path)
    a=p.parse_args();assert sha(a.ceps_archive)==ARCHIVE
    with tarfile.open(a.ceps_archive) as tar:
        for name,expected in FILES.items():
            assert sha(a.ceps_source/name)==expected
            matched=[m for m in tar.getmembers() if m.name.endswith('/'+name)];assert len(matched)==1
            assert tar.extractfile(matched[0]).read()==(a.ceps_source/name).read_bytes()
    profile=json.loads((a.probe_build/'build.json').read_bytes());assert profile['schema']=='heart-native-ttp-probe-build-v1' and profile['status']=='completed'
    probe=(a.probe_build/'ttp-probe').resolve();assert sha(probe)==profile['probe_sha256']
    native=json.loads((a.native_build/'build.json').read_bytes());assert sha(a.native_build/'build.json')==profile['native_build_record_sha256']
    spec=importlib.util.spec_from_file_location('verified_ceps_tp06',a.ceps_source/'tests/data/ode/cellMlModels/TTP06Epi.py')
    model=importlib.util.module_from_spec(spec);spec.loader.exec_module(model)
    # Scalar math backend; the verified computeRates body is unmodified.
    for name,value in {'exp':math.exp,'log':math.log,'power':pow,'floor':math.floor,'less':lambda x,y:x<y,'less_equal':lambda x,y:x<=y,'greater_equal':lambda x,y:x>=y,
                       'custom_piecewise':lambda pairs:next(pairs[i+1] for i in range(0,len(pairs),2) if pairs[i])}.items():setattr(model,name,value)
    os.umask(0o077);out=a.new_output.resolve();out.mkdir()
    env={'PATH':'/usr/bin:/bin','LC_ALL':'C','LD_LIBRARY_PATH':native['mpi_prefix_asserted']+'/lib:'+native['vtk_prefix_asserted']+'/lib','OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'}
    if 'HOME' in os.environ:env['HOME']=os.environ['HOME']
    runs=[]
    def execute(name,args):
        start=time.monotonic()
        with (out/(name+'.log')).open('x') as log:r=subprocess.run(['prlimit','--cpu=60','--as=2147483648','--fsize=134217728','--core=0','--',str(probe),*map(str,args)],env=env,stdout=log,stderr=subprocess.STDOUT,timeout=90)
        record={'name':name,'arguments':list(map(str,args)),'exit_code':r.returncode,'elapsed_s':time.monotonic()-start,'log_sha256':sha(out/(name+'.log'))};runs.append(record)
        (out/'execution.json').write_text(json.dumps({'schema':'heart-native-ttp-reference-run-v1','status':'running','probe_sha256':sha(probe),'runs':runs},indent=2)+'\n')
        assert r.returncode==0,name
    traces={}
    for dt,duration in [('1',20),('0.01',500),('0.005',500),('0.0025',500)]:
        name='trace-'+dt;target=out/(name+'.csv');execute(name,['trace',target,dt,duration]);values=np.loadtxt(target,delimiter=',',skiprows=1)
        assert values.shape==(21,20) if dt=='1' else values.shape==(50001,20)
        assert np.isfinite(values).all();traces[dt]=values
        runs[-1]['output_sha256']=sha(target)
    initial,constants=model.initConsts();assert np.array_equal(traces['0.01'][0,1:],initial)
    inputs=[];expected=[]
    for voltage in [-100,-85.23,-40.001,-40,-39.999,0,14,16,30,80]:
        for calcium in [.000126,.001]:
            for stimulus in [-52,0,52]:
                state=list(initial);state[0]=voltage;state[3]=calcium
                c=list(constants);c[5]=0;c[6]=10000;c[7]=1000;c[8]=-stimulus
                rates=np.asarray(model.computeRates(0,state,c));zero=list(state);one=list(state)
                for index in G:zero[index]=0.;one[index]=1.
                r0=np.asarray(model.computeRates(0,zero,c))[G];r1=np.asarray(model.computeRates(0,one,c))[G];lam=r1-r0
                assert np.all(lam<0);steady=-r0/lam
                gate=steady+(np.asarray(state)[G]-steady)*np.exp(lam*.01)
                inputs.append([len(inputs),.01,stimulus,*np.asarray(state)[X],*np.asarray(state)[G]])
                expected.append([*rates[X],*gate])
    np.savetxt(out/'rate-inputs.txt',inputs,fmt='%.17g');execute('rates',['rates',out/'rates.txt',out/'rate-inputs.txt'])
    actual=np.loadtxt(out/'rates.txt');expected=np.asarray(expected);assert np.array_equal(actual[:,0],np.arange(len(expected)))
    diff=abs(actual[:,1:]-expected);allowed=np.r_[np.full(7,1e-12),np.full(12,1e-13)]+np.r_[np.full(7,1e-10),np.full(12,1e-11)]*abs(expected)
    rhs={'samples':len(expected),'components_per_sample':19,'failed_components':int(np.count_nonzero(diff>allowed)),
         'max_state_rate_error':float(diff[:,:7].max()),'max_gate_update_error':float(diff[:,7:].max()),
         'criterion':'state rates: 1e-12 + 1e-10*abs(reference); frozen-state 0.01ms gate updates: 1e-13 + 1e-11*abs(reference)',
         'input_sha256':sha(out/'rate-inputs.txt'),'output_sha256':sha(out/'rates.txt')}
    ref=np.loadtxt(a.ceps_source/'tests/data/ode/TP06EpiRef.dat');assert ref.shape==(50000,2) and np.allclose(ref[:,0],np.arange(1,50001)*.01,rtol=0,atol=1e-8)
    comparisons={}
    for dt,trace in traces.items():
        indices=np.rint(trace[1:,0]*100).astype(int)-1
        early=trace[1:,0]<=100
        prefix=metrics(trace[1:,1][early],ref[indices,1][early])
        comparisons[dt]={'first_100ms':prefix if float(trace[-1,0])>=100 else None,'available_prefix_up_to_100ms':prefix,'prefix_duration_ms':min(100.,float(trace[-1,0])),'full_available_duration':metrics(trace[1:,1],ref[indices,1]),'duration_ms':float(trace[-1,0]),'trace_sha256':sha(out/('trace-'+dt+'.csv'))}
        comparisons[dt]['first_100ms_criterion_passed']=bool(comparisons[dt]['first_100ms']['relative_l2']<.012) if dt!='1' else None
    coarse=np.linalg.norm(traces['0.01'][:,1]-traces['0.005'][:,1]);fine=np.linalg.norm(traces['0.005'][:,1]-traces['0.0025'][:,1]);ratio=float(fine/coarse)
    result={'schema':'heart-native-ttp-ceps-reference-v1','scope':'native model probe versus CEPS-distributed CellML equations and archived voltage; not a CEPS tissue run or propagation/medical validation',
            'ceps_archive_sha256':ARCHIVE,'ceps_files_sha256':FILES,'native_probe_build_record_sha256':sha(a.probe_build/'build.json'),'native_probe_sha256':sha(probe),'native_source':profile['source'],
            'protocol':'epicardium initial state; -52 pA/pF inward pulse on [10,11) ms; native RK4 plus Rush-Larsen gates; reference archived BDF trajectory; no interpolation or timing fit',
            'initial_states_identical':True,'state_rates_and_gate_updates':rhs,'voltage_comparisons':comparisons,
            'temporal_voltage_change':{'l2_coarse_pair':float(coarse),'l2_fine_pair':float(fine),'reduction_ratio':ratio,'predeclared_upper_ratio':.7,'passed':bool(ratio<.7)},
            'reference_criterion':'discrete first-100ms voltage relative L2 < 0.012, informed by upstream CEPS test; not an exact replay of its quadrature/integrator; full duration reported without a new acceptance threshold',
            'limits':'V=15mV removable singularity excluded from sampled-rate gate; neither native nor archived CellML implementation has a regularized exact-point expression here',
            'runs':runs,'auditor_sha256':sha(Path(__file__))}
    (out/'comparison.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    (out/'execution.json').write_text(json.dumps({'schema':'heart-native-ttp-reference-run-v1','status':'completed_unvalidated','probe_sha256':sha(probe),'comparison_sha256':sha(out/'comparison.json'),'runs':runs},indent=2)+'\n')
    print(json.dumps({'rhs_failed_components':rhs['failed_components'],'voltage':{k:v['first_100ms'] for k,v in comparisons.items()},'temporal_reduction':ratio}))


if __name__=='__main__':main()
