#!/usr/bin/env python3
"""Post-hoc valve-flow quadrature sensitivity; does not change acceptance gates."""
import argparse, csv, hashlib, json, math
from pathlib import Path
import validate_synthetic_shunt as ref

def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def integrate(t0,initial,scenario,candidate):
    dt=.00025; y=initial[:];samples=[]
    edges=ref.EDGES+[(0,4,0.,False)]
    for i in range(3201):
        t=t0+i*dt; _,q=ref.flows(t,y,scenario,candidate);d=[0.]*8
        for (a,b,_,_),flow in zip(edges,q):d[a]-=flow;d[b]+=flow
        samples.append((y[:],d,q))
        if i==3200:break
        k1=ref.rhs(t,y,scenario,candidate)
        k2=ref.rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k1)],scenario,candidate)
        k3=ref.rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k2)],scenario,candidate)
        k4=ref.rhs(t+dt,[a+dt*b for a,b in zip(y,k3)],scenario,candidate)
        y=[a+dt*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4)]
    result=[]
    for stride in (16,8,4,2,1):
        chosen=samples[::stride];h=dt*stride
        change=[sum((a[1][j]+b[1][j])*.5*h for a,b in zip(chosen,chosen[1:])) for j in range(8)]
        residual=[chosen[-1][0][j]-chosen[0][0][j]-change[j] for j in range(8)]
        means=[sum((a[2][j]+b[2][j])*.5*h for a,b in zip(chosen,chosen[1:]))/.8 for j in (1,5,8)]
        result.append({'sample_interval_s':h,'max_node_balance_residual_ml':max(map(abs,residual)),
                       'systemic_pulmonary_shunt_mean_ml_s':means})
    return result,samples[-1][0]

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    source=json.loads((a.input/'results.json').read_text());rows=[]
    for row in source['runs']:
        scenario=row['scenario'];candidate=row['candidate'];path=a.input/f'{scenario}-{candidate}-standard.csv'
        with path.open() as f:raw=[[float(x) for x in line] for line in list(csv.reader(f))[1:]]
        start=raw[-201];end=raw[-1]; initial=[x*1e6 for x in start[1:]]
        values,final=integrate(start[0],initial,scenario,candidate)
        rows.append({'scenario':scenario,'candidate':candidate,'quadrature':values,'reference_final_max_volume_difference_ml':max(abs(a-b*1e6) for a,b in zip(final,end[1:]))})
    report={'schema':'shunt-posthoc-quadrature-v1','purpose':'Post-hoc sampling sensitivity; no change to declared acceptance gates',
       'results_sha256':sha(a.input/'results.json'),'script_sha256':sha(Path(__file__)),'reference_script_sha256':sha(Path(ref.__file__)),
       'runs':rows,'max_4ms_node_residual_ml':max(r['quadrature'][0]['max_node_balance_residual_ml'] for r in rows),
       'max_0_25ms_node_residual_ml':max(r['quadrature'][-1]['max_node_balance_residual_ml'] for r in rows)}
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({'max_4ms_node_residual_ml':report['max_4ms_node_residual_ml'],'max_0_25ms_node_residual_ml':report['max_0_25ms_node_residual_ml']}))
