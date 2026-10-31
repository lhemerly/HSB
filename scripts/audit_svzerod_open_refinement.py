#!/usr/bin/env python3
"""Compare common-time samples from the predeclared open-pulse study."""
import argparse
from decimal import Decimal as D
import json
from pathlib import Path
import audit_svzerod_multiport_pulse as pulse

CONFIGS={'t800':(20,800,4),'t1600':(20,1600,4),'t3200':(20,3200,4),
         'x20':(20,1600,2),'x40':(40,1600,4),'x80':(80,1600,8)}
SCALES={'flow':D('8e-5'),'capacitor_pressure':D('10000'),'vessel_volume':D('1e-5')}
LIMITS={'flow':D('0.02'),'capacitor_pressure':D('0.01'),'vessel_volume':D('0.01')}


def read(path,expected):
    configs=[];samples=[]
    for line in path.read_text().splitlines():
        for marker,output in [('REFINE_CONFIG ',configs),('REFINE_SAMPLE ',samples)]:
            if marker in line:output.append(json.loads(line.split(marker,1)[1],parse_float=D))
    cells,count,subwindows=CONFIGS[expected]
    if configs!=[{'name':expected,'cells':cells,'windows':count,'subwindows':subwindows}]:raise ValueError('configuration mismatch')
    windows,summary=pulse.read_trace(path)
    audit=pulse.audit(windows,summary,count,subwindows)
    if not all(audit['checks'].values()):raise ValueError(f'{expected} pulse audit failed: {audit["checks"]}')
    if len(samples)!=80:raise ValueError('incomplete common-time samples')
    for i,sample in enumerate(samples,1):
        if sample['index']!=i or abs(D(str(sample['time']))-D(i)/100)>D('1e-12'):raise ValueError('sample time or order')
        w=windows[i*(count//80)-1]
        for name,source in [('flow','q_end'),('capacitor_pressure','pc_end'),('vessel_volume','network_volume_end')]:
            if not D(str(sample[name])).is_finite() or sample[name]!=w[source]:raise ValueError('sample does not match trace')
    return samples,audit


def compare(data):
    results={}
    for arm,names in [('time',('t800','t1600','t3200')),('combined_space_time',('x20','x40','x80'))]:
        results[arm]={}
        for field,scale in SCALES.items():
            def distance(a,b):return max(abs(D(str(x[field]))-D(str(y[field])))/scale for x,y in zip(data[a],data[b]))
            coarse=distance(names[0],names[1]);fine=distance(names[1],names[2])
            results[arm][field]={'coarse_difference':float(coarse),'fine_difference':float(fine),
                                 'limit':float(LIMITS[field]),'passes':fine<coarse and fine<LIMITS[field]}
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('log_directory',type=Path);parser.add_argument('new_report',type=Path)
    args=parser.parse_args();data={};audits={}
    for name in CONFIGS:data[name],audits[name]=read(args.log_directory / f'svzerod-open-refinement-{name}-v1.log',name)
    result={'refinement':compare(data),'pulse_audits':audits}
    with args.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['refinement'],sort_keys=True))
    if not all(x['passes'] for arm in result['refinement'].values() for x in arm.values()):raise SystemExit('refinement failed')


if __name__=='__main__':main()
