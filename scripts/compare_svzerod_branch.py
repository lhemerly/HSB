#!/usr/bin/env python3
"""Compare a synthetic resistive branch and inertial returns with svZeroDSolver."""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from compare_svzerod_chamber_valve import FIXTURE_SHA, MODULE_SHA, digest
from compare_svzerod_asymmetric import values as ab_values

FIELDS=('volume_a','volume_b','volume_c','pressure_a','pressure_b','pressure_c',
        'flow_aj','flow_bj','flow_cj','flow_ba','flow_ca')
NAMES=('Vc:A','Vc:B','Vc:C','pressure:A:V','pressure:JB:B','pressure:JC:C',
       'flow:A:V','flow:J0:RB','flow:J0:RC','flow:LB:Jret','flow:LC:Jret')


def states(t, a, b, q_ba, q_ca):
    c=3.3-a-b
    _,_,pa,_,_,_=ab_values(t,a)
    pb=2*(b-.5);pc=2*(c-.5)
    # Enumerate the two valve directions; both other arms are symmetric.
    for positive,g in ((True,2.),(False,.2)):
        pj=(g*pa+pb+pc/2)/(g+1.5)
        if (pa >= pj) == positive:
            return (a,b,c,pa,pb,pc,(pa-pj)*g,pb-pj,(pc-pj)/2,q_ba,q_ca)
    raise ValueError('no consistent valve branch')


def reference(substeps):
    if substeps%6400: raise ValueError('reference grid')
    h=1/substeps; x=(1.2,1.,0.,0.);out=[]
    def rhs(t,x):
        s=states(t,*x)
        return (-s[6]+s[9]+s[10],-s[7]-s[9],(s[4]-s[3])/.2,(s[5]-s[3])/.3)
    for i in range(3*substeps+1):
        t=i*h
        if i%(substeps//6400)==0:out.append(states(t,*x))
        if i==3*substeps:break
        k1=rhs(t,x)
        k2=rhs(t+h/2,tuple(a+h*b/2 for a,b in zip(x,k1)))
        k3=rhs(t+h/2,tuple(a+h*b/2 for a,b in zip(x,k2)))
        k4=rhs(t+h,tuple(a+h*b for a,b in zip(x,k3)))
        x=tuple(a+h*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(x,k1,k2,k3,k4))
    return out


def configuration(base):
    base['chambers'][0]['activation_function'].update(contract_duration=.12,relax_start=.12,relax_duration=.28)
    c=json.loads(json.dumps(base['chambers'][1]));c['name']='C';base['chambers'].append(c)
    base['valves']=[{'type':'PiecewiseValve','name':'V','params':{'Rmin':.5,'Rmax':5.,'upstream_block':'A','downstream_block':'J0'}}]
    base['vessels']=[{'vessel_id':i,'vessel_name':name,'vessel_length':1.,'zero_d_element_type':'BloodVessel',
                      'zero_d_element_values':{'R_poiseuille':r,'L':l,'C':0.}}
                     for i,(name,r,l) in enumerate([('RB',1.,0.),('RC',2.,0.),('LB',0.,.2),('LC',0.,.3)])]
    base['junctions']=[{'junction_name':name,'junction_type':'NORMAL_JUNCTION','inlet_blocks':a,'outlet_blocks':b}
        for name,a,b in [('J0',[],['RB','RC']),('JB',['RB'],['B']),('JC',['RC'],['C']),
                         ('JBout',['B'],['LB']),('JCout',['C'],['LC']),('Jret',['LB','LC'],['A'])]]
    base['simulation_parameters']['rho_infty']=0.
    p=(.2*.7+1.+.5*1.2)/1.7
    qa=(.7-p)/5;qb=1.-p;qc=(1.2-p)/2
    initial={'Vc:A':1.2,'Vc:B':1.,'Vc:C':1.1}
    links=[('Jret','A',.7,0.),('A','V',.7,qa),('V','J0',p,qa),('J0','RB',p,-qb),('RB','JB',1.,-qb),('JB','B',1.,-qb),
           ('J0','RC',p,-qc),('RC','JC',1.2,-qc),('JC','C',1.2,-qc),('B','JBout',1.,0.),('JBout','LB',1.,0.),('LB','Jret',.7,0.),
           ('C','JCout',1.2,0.),('JCout','LC',1.2,0.),('LC','Jret',.7,0.)]
    for a,b,pressure,flow in links:initial[f'pressure:{a}:{b}']=pressure;initial[f'flow:{a}:{b}']=flow
    base['initial_condition']=initial
    return base


def errors(a,b):
    if not a or len(a)!=len(b): raise ValueError('sample count')
    if any(not math.isfinite(v) for rows in (a,b) for row in rows for v in row): raise ValueError('nonfinite data')
    return {name:max(abs(x[i]-y[i]) for x,y in zip(a,b)) for i,name in enumerate(FIELDS)}


def read_external(path, intervals):
    if path.stat().st_size>128*1024*1024:raise ValueError('external size limit')
    groups=collections.defaultdict(list);csv.field_size_limit(4096)
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['name','time','y']:raise ValueError('external header')
        for r in reader:
            if None in r or any(x is None for x in r.values()):raise ValueError('malformed external output')
            t,y=float(r['time']),float(r['y'])
            if not math.isfinite(t) or not math.isfinite(y):raise ValueError('nonfinite external output')
            groups[r['name']].append((t,y))
    extra=('flow:V:J0','flow:RB:JB','flow:JB:B','flow:RC:JC','flow:JC:C',
           'flow:B:JBout','flow:JBout:LB','flow:C:JCout','flow:JCout:LC','flow:Jret:A')
    for name in NAMES+extra:
        if len(groups[name])!=3*intervals+1:raise ValueError('external variable '+name)
        if any(abs(t-i/intervals)>1e-12 for i,(t,_) in enumerate(groups[name])):raise ValueError('external time')
    result=[];maxbalance=0.
    for i in range(3*intervals+1):
        v=[groups[name][i][1] for name in NAMES];v[7]*=-1;v[8]*=-1;result.append(tuple(v))
        get=lambda name:groups[name][i][1]
        checks=[v[6]+v[7]+v[8],v[6]-get('flow:V:J0'),-v[7]-get('flow:RB:JB'),
                -v[7]-get('flow:JB:B'),-v[8]-get('flow:RC:JC'),-v[8]-get('flow:JC:C'),
                v[9]-get('flow:B:JBout'),v[9]-get('flow:JBout:LB'),
                v[10]-get('flow:C:JCout'),v[10]-get('flow:JCout:LC'),v[9]+v[10]-get('flow:Jret:A')]
        maxbalance=max(maxbalance,*(abs(x) for x in checks))
    return result,maxbalance


def read_heart(text,intervals):
    rows=list(csv.DictReader(text.splitlines()))
    if len(rows)!=3*intervals+1:raise ValueError('Heart sample count')
    result=[]
    for i,row in enumerate(rows):
        t=float(row['time'])
        if not math.isfinite(t) or abs(t-i/intervals)>1e-12:raise ValueError('Heart time')
        result.append(tuple(float(row[name]) for name in FIELDS))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('module',type=Path);p.add_argument('heart',type=Path);p.add_argument('new_output',type=Path)
    args=p.parse_args()
    if args.new_output.exists():raise SystemExit('refusing to overwrite')
    root=Path(__file__).resolve().parent.parent;fixture=root/'crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json'
    if digest(fixture)!=FIXTURE_SHA or digest(args.module)!=MODULE_SHA:raise SystemExit('fixture or solver hash mismatch')
    base=configuration(json.loads(fixture.read_text()));coarse,fine=reference(64_000),reference(128_000)
    result={'schema':'heart-svzerod-branched-chamber-v1','scope':'synthetic branch and inertial returns; not clinical validation',
            'fixture_sha256':FIXTURE_SHA,'external_module_sha256':MODULE_SHA,'heart_binary_sha256':digest(args.heart),
            'script_sha256':digest(Path(__file__)),'reference_substeps_per_cycle':[64_000,128_000],
            'reference_max_errors':errors(coarse,fine),'runs':[]}
    env=dict(os.environ,PYTHONPATH=str(args.module.resolve().parent))
    with tempfile.TemporaryDirectory(prefix='heart-branch-') as tmp:
        tmp=Path(tmp)
        for intervals in (800,1600,3200,6400):
            base['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']=intervals+1
            inp,out=tmp/'case.json',tmp/'external.csv';inp.write_text(json.dumps(base))
            subprocess.run(['python3','-c','import svzerod; svzerod.run_simulation_cli()',str(inp),str(out)],env=env,check=True,timeout=180)
            external,balance=read_external(out,intervals)
            proc=subprocess.run([str(args.heart.resolve()),str(intervals)],capture_output=True,text=True,check=True,timeout=180)
            heart=read_heart(proc.stdout,intervals);expected=fine[::6400//intervals]
            result['runs'].append({'intervals_per_cycle':intervals,'external_config_sha256':digest(inp),'external_csv_sha256':digest(out),
                'heart_stdout_sha256':hashlib.sha256(proc.stdout.encode()).hexdigest(),'heart_vs_reference':errors(heart,expected),
                'external_vs_reference':errors(external,expected),'heart_vs_external':errors(heart,external),'external_flow_balance':balance,
                'heart_volume_error':max(abs(sum(r[:3])-3.3) for r in heart),
                'external_volume_error':max(abs(sum(r[:3])-3.3) for r in external)})
    runs=result['runs'];result['predeclared_checks']={
        'reference_refinement':max(result['reference_max_errors'].values())<1e-8,
        'heart_matches_reference':all(max(r['heart_vs_reference'].values())<2e-7 for r in runs),
        'finest_external_matches_reference':max(runs[-1]['external_vs_reference'].values())<2e-4,
        'volume_conservation':all(max(r['heart_volume_error'],r['external_volume_error'])<1e-8 for r in runs),
        'external_flow_balance':all(r['external_flow_balance']<1e-8 for r in runs)}
    with args.new_output.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['predeclared_checks'],sort_keys=True))
    if not all(result['predeclared_checks'].values()):raise SystemExit('comparison failed; see output')


if __name__=='__main__':main()
