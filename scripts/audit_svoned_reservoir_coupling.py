#!/usr/bin/env python3
"""Audit synthetic reservoir / svOneD endpoint trace in cgs units."""
import argparse
from decimal import Decimal as D, localcontext
import json
import math
from pathlib import Path


def read(path):
    windows=[];failures=[];summaries=[];configs=[]
    for line in path.read_text().splitlines():
        for key,output in [('COUPLED_WINDOW ',windows),('COUPLED_FAILURE ',failures),('COUPLED_SUMMARY ',summaries),('COUPLED_CONFIG ',configs)]:
            if key in line:output.append(json.loads(line.split(key,1)[1],parse_float=D))
    if len(failures)>1 or len(summaries)>1 or (failures and summaries):raise ValueError('ambiguous trace')
    if len(configs)>1:raise ValueError('duplicate config')
    return windows,failures,summaries,configs


def audit(windows,failures,summaries,configs=()):
    expected_windows=configs[0].get('windows',100) if configs else 100
    if type(expected_windows) is not int or expected_windows not in (100,200,400):raise ValueError('unsupported window count')
    if len(windows)>expected_windows or (summaries and len(windows)!=expected_windows):raise ValueError('invalid window count')
    if failures and failures[0]['step']!=len(windows)+1:raise ValueError('failure index')
    fixture=configs[0]['fixture_sha256'] if configs else '1a59e532ec9e40400693d38819d3710f22cac86900e8764c644921fa0b3b75d3'
    if fixture not in ('1a59e532ec9e40400693d38819d3710f22cac86900e8764c644921fa0b3b75d3','5d56593ac78b06670d928fced161da42c186e10c651406799e771f89489e05f4','50818bc5bce86308d948914fd330c4989244fd11ddf044e382a59018564485fe'):raise ValueError('unsupported fixture')
    tolerance=D(str(configs[0].get('flow_tolerance','1e-6'))) if configs else D('1e-6')
    if tolerance not in (D('1e-6'),D('1e-8')):raise ValueError('unsupported valve tolerance')
    checks={'time':True,'continuity':True,'reservoir_balance':True,'valve':True,'work':True,
            'vessel_endpoint_balance':True,'rcr_endpoint_balance':True,'waveform':True,'summary':True,'inlet_integral':False,'combined_endpoint_balance':False}
    if not windows:
        checks={name:None for name in checks}
        return {'status':'incomplete','accepted_windows':0,'failure':failures[0] if failures else None,'checks':checks}
    with localcontext() as ctx:
        ctx.prec=50;dt=D('0.2')/D(expected_windows);c0=D('0.001');r=D('1000');rp=D('50');rd=D('50');cr=D('0.001')
        if configs and 'dt' in configs[0] and abs(D(str(configs[0]['dt']))-dt)>D('1e-15'):raise ValueError('window size mismatch')
        pi=D('3.1415926535897932384626433832795028841971693993751')
        if fixture=='1a59e532ec9e40400693d38819d3710f22cac86900e8764c644921fa0b3b75d3':
            stiffness=D(4)/3*(D('1e15')*(-D(20)*(D(1)/pi).sqrt()).exp()+D('1e9'))
        elif fixture in ('5d56593ac78b06670d928fced161da42c186e10c651406799e771f89489e05f4','50818bc5bce86308d948914fd330c4989244fd11ddf044e382a59018564485fe'):stiffness=D(4)/3*D('1e6')
        else:raise ValueError('unsupported fixture')
        def conv(value):
            v=D(str(value))
            if not v.is_finite():raise ValueError('nonfinite value')
            return v
        def unpack(raw):
            if len(raw)!=4 or len(raw[3])!=102:raise ValueError('native state shape')
            t,q,p=map(conv,raw[:3]);vec=list(map(conv,raw[3]))
            if any(a<=0 for a in vec[::2]):raise ValueError('invalid area')
            area=vec[::2];volume=D('0.2')*((area[0]+area[-1])/2+sum(area[1:-1]))
            pout=stiffness*(1-1/area[-1].sqrt());qout=vec[-1];pc=pout-rp*qout
            return t,q,p,vec,volume,qout,pc
        total_in=D(0);distal=D(0);max_v=D(0);max_rcr=D(0);max_valve=D(0);previous=None
        for i,w in enumerate(windows):
            if w['step']!=i+1 or not 1<=w['iterations']<=32:raise ValueError('step or work')
            a=unpack(w['native0']);b=unpack(w['native1']);p0,p1=conv(w['p0']),conv(w['p1']);u0,u1=conv(w['input0']),conv(w['input1'])
            checks['time'] &= abs(a[0]-D(i)*dt)<D('1e-12') and abs(b[0]-D(i+1)*dt)<D('1e-12')
            expected_input=D(str(5*math.sin(math.pi*((i+1)*float(dt))/0.2)**2))
            checks['waveform'] &= abs(u1-expected_input)<D('1e-12') and (i>0 or abs(u0)<D('1e-15'))
            if previous is not None:checks['continuity'] &= a==previous[0] and p0==previous[1] and u0==previous[2]
            qin=(a[1]+b[1])*dt/2;qout=(a[5]+b[5])*dt/2;incoming=(u0+u1)*dt/2;dist=(a[6]+b[6])/2/rd*dt
            reservoir=c0*(p1-p0)-(incoming-qin)
            valve=b[1]-max(D(0),(p1-b[2])/r)
            vessel=b[4]-a[4]-(qin-qout);rcr=cr*(b[6]-a[6])-(qout-dist)
            max_v=max(max_v,abs(vessel));max_rcr=max(max_rcr,abs(rcr));max_valve=max(max_valve,abs(valve))
            checks['reservoir_balance'] &= abs(reservoir)<D('1e-15')
            checks['valve'] &= b[1]>=0 and abs(valve)<=tolerance and abs(valve-conv(w['residual']))<D('1e-10') and (not w['closed'] or b[1]==0)
            checks['vessel_endpoint_balance'] &= abs(vessel)<D('0.001')
            checks['rcr_endpoint_balance'] &= abs(rcr)<D('0.001')
            if i==0:first=(a,p0)
            total_in+=incoming;distal+=dist;previous=(b,p1,u1)
        last,pend,_=previous;initial,pstart=first
        total=c0*(pend-pstart)+last[4]-initial[4]+cr*(last[6]-initial[6])-total_in+distal
        complete=len(windows)==expected_windows and len(summaries)==1 and not failures
        if complete:checks['summary'] &= summaries[0]['windows']==expected_windows and abs(conv(summaries[0]['time'])-last[0])<D('1e-14') and abs(conv(summaries[0]['reservoir_pressure'])-pend)<D('1e-12')
        else:checks['summary']=False
        checks['inlet_integral']=complete and abs(total_in-D('0.5'))<D('1e-10')
        checks['combined_endpoint_balance']=complete and abs(total)<D('0.01')
        return {'status':'complete' if complete else 'incomplete','accepted_windows':len(windows),'failure':failures[0] if failures else None,
                'checks':checks,'cumulative_inlet_cm3':float(total_in),'combined_endpoint_residual_cm3':float(total),
                'max_vessel_endpoint_residual_cm3':float(max_v),'max_rcr_endpoint_residual_cm3':float(max_rcr),'max_valve_residual_cm3_s':float(max_valve)}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('trace',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();r=audit(*read(a.trace))
    with a.new_report.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(r,sort_keys=True))
    if r['status']!='complete' or not all(r['checks'].values()):raise SystemExit('coupling audit failed or incomplete')

if __name__=='__main__':main()
