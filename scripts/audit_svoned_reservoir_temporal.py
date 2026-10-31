#!/usr/bin/env python3
"""Compare common-time states in the synthetic 0D/1D temporal study."""
import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import audit_svoned_reservoir_coupling as pulse

COUNTS=(100,200,400)
SCALES={'reservoir_pressure':D('500'),'inlet_pressure':D('500'),'inlet_flow':D('5'),
        'vessel_volume':D('10'),'outlet_flow':D('5'),'capacitor_pressure':D('500')}


def read(path,expected):
    w,f,s,c=pulse.read(path)
    if not c or c[0].get('windows')!=expected or D(str(c[0].get('flow_tolerance','1e-6')))!=D('1e-6'):raise ValueError('configuration mismatch')
    result=pulse.audit(w,f,s,c)
    if result['status']!='complete' or not all(result['checks'].values()):raise ValueError('individual audit failed')
    return w,result


def samples(w,count,sample_count=100):
    if sample_count<1 or count%sample_count:raise ValueError('invalid sample count')
    out=[]
    with localcontext() as ctx:
        ctx.prec=50;stiffness=D(4)/3*D('1e6')
        for i in range(1,sample_count+1):
            x=w[i*(count//sample_count)-1];n=x['native1'];v=[D(str(y)) for y in n[3]]
            if abs(D(str(n[0]))-D(i)*D('0.2')/D(sample_count))>D('1e-12'):raise ValueError('shared time')
            a=v[::2];volume=D('0.2')*((a[0]+a[-1])/2+sum(a[1:-1]));qout=v[-1]
            pc=stiffness*(1-1/a[-1].sqrt())-D('50')*qout
            out.append({'reservoir_pressure':D(str(x['p1'])),'inlet_pressure':D(str(n[2])),
                        'inlet_flow':D(str(n[1])),'vessel_volume':volume,'outlet_flow':qout,'capacitor_pressure':pc})
    return out


def compare(groups):
    result={}
    for name,scale in SCALES.items():
        def distance(a,b):return max(abs(x[name]-y[name])/scale for x,y in zip(groups[a],groups[b]))
        coarse=distance(100,200);fine=distance(200,400)
        result[name]={'coarse_difference':float(coarse),'fine_difference':float(fine),
                      'limit':0.02,'passes':fine<coarse and fine<D('0.02')}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('log_directory',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();groups={};audits={}
    for count in COUNTS:
        windows,audits[str(count)]=read(a.log_directory/f'svoned-reservoir-temporal-{count}-v1.log',count)
        groups[count]=samples(windows,count)
    result={'comparisons':compare(groups),'individual_audits':audits}
    with a.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['comparisons'],sort_keys=True))
    if not all(v['passes'] for v in result['comparisons'].values()):raise SystemExit('temporal refinement gate failed')

if __name__=='__main__':main()
