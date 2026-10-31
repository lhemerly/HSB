#!/usr/bin/env python3
"""Decimal audit of a synthetic 1D vessel and external RCR pulse trace."""
import argparse
from decimal import Decimal, localcontext
import json
from pathlib import Path

D=Decimal


def exact_pc(pc,q0,q1,dt):
    with localcontext() as ctx:
        ctx.prec=50;rd=D('120000000');c=D('1.5e-9');pd=D('500');tau=rd*c
        x=1-(-dt/tau).exp()
        return pd+(pc-pd)*(1-x)+rd*(q0*x+(q1-q0)/dt*(dt-tau*x))


def audit(windows,summary,expected_windows=800,subwindows=4):
    if expected_windows not in (800,1600,3200) or subwindows not in (2,4,8): raise ValueError('unsupported schedule')
    if len(windows)!=expected_windows or summary['windows']!=expected_windows:raise ValueError('incomplete pulse')
    checks={'time':True,'continuity':True,'work':True,'rcr_exact':True,'pressure_relation':True,
            'port_sum':True,'exchange':True,'endpoint_flow':True,'network_balance':True,
            'reported_residuals':True,'inlet_integral':True,'combined_balance':True}
    c=D('1.5e-9');rp=D('8000000');vin_total=D(0);out_total=D(0);distal_total=D(0)
    max_pc=D(0);max_exchange=D(0);max_flow=D(0);max_network=D(0);max_port_sum=D(0)
    first=None;previous=None
    for index,raw in enumerate(windows):
        w={k:D(str(v)) for k,v in raw.items()}
        if any(not v.is_finite() for v in w.values()):raise ValueError('nonfinite pulse')
        if int(w['step'])!=index+1:raise ValueError('step order')
        t0,t1=w['time_start'],w['time_end'];dt=t1-t0
        if dt<=0:raise ValueError('duration')
        q0,qmid,q1=w['q_start'],w['q_mid'],w['q_end'];pc0,pc1=w['pc_start'],w['pc_end']
        exact_mid=exact_pc(pc0,q0,qmid,dt/2);exact_end=exact_pc(exact_mid,qmid,q1,dt/2)
        qvolume=dt*(q0+2*qmid+q1)/4
        vin,vout=w['inlet_volume_in'],w['outlet_volume_out'];aggregate=vin-vout
        exchange=vout-qvolume;flow=w['port_flow_end']-q1
        net_balance=w['network_volume_end']-w['network_volume_start']-aggregate
        pc_error=abs(pc1-exact_end)/max(D(1),abs(exact_end))
        max_pc=max(max_pc,pc_error);max_exchange=max(max_exchange,abs(exchange));max_flow=max(max_flow,abs(flow));max_network=max(max_network,abs(net_balance));max_port_sum=max(max_port_sum,abs(aggregate-w['aggregate_volume_in']))
        checks['time'] &= abs(t0-D(index)*D('0.8')/D(expected_windows))<D('1e-12') and abs(t1-D(index+1)*D('0.8')/D(expected_windows))<D('1e-12')
        checks['work'] &= 1<=w['iterations']<=32 and w['network_steps']==subwindows and 1<=w['network_attempts']<=200
        checks['rcr_exact'] &= pc_error<D('1e-5')
        checks['pressure_relation'] &= abs(w['pressure_end']-(pc1+rp*q1))<D('1e-7')
        checks['port_sum'] &= abs(aggregate-w['aggregate_volume_in'])<D('1e-16')
        checks['exchange'] &= abs(exchange)<=D('1e-14')
        checks['endpoint_flow'] &= abs(flow)<=D('2e-9') and abs(w['port_flow_start']-q0)<=D('2e-9')
        checks['network_balance'] &= abs(net_balance)<=D('1e-13') and abs(w['network_balance'])<=D('1e-13')
        # The report stores the binary64 subtraction, whose rounded value can
        # differ from subtracting the two shortest decimal representations.
        reported_flow_ok=(float(w['port_flow_end'])-float(q1))==float(w['reported_flow_error'])
        checks['reported_residuals'] &= abs(exchange-w['reported_exchange_error'])<D('1e-20') and reported_flow_ok and abs(net_balance-w['network_balance'])<D('1e-18')
        if previous is None:
            first=w;checks['continuity'] &= abs(q0)<D('1e-20') and abs(pc0-D('10000'))<D('1e-9')
        else:
            for a,b,tol in [('time_start','time_end','1e-14'),('q_start','q_end','1e-18'),
                            ('pc_start','pc_end','1e-9'),('network_volume_start','network_volume_end','1e-18')]:
                checks['continuity'] &= abs(w[a]-previous[b])<D(tol)
        vin_total+=vin;out_total+=vout;distal_total+=qvolume-c*(exact_end-pc0);previous=w
    checks['inlet_integral'] &= abs(vin_total-D('3.2e-5'))<D('1e-10') and abs(vin_total-D(str(summary['inlet_volume'])))<D('1e-16')
    combined=previous['network_volume_end']-first['network_volume_start']+c*(previous['pc_end']-first['pc_start'])-vin_total+distal_total
    checks['combined_balance'] &= abs(combined)<D('1e-11')
    return {'checks':checks,'windows':len(windows),'inlet_volume_m3':float(vin_total),'outlet_volume_m3':float(out_total),
            'distal_volume_m3':float(distal_total),'combined_balance_m3':float(combined),
            'maximum_rcr_relative_error':float(max_pc),'maximum_exchange_error_m3':float(max_exchange),
            'maximum_endpoint_flow_error_m3_s':float(max_flow),'maximum_network_balance_m3':float(max_network),
            'maximum_port_sum_error_m3':float(max_port_sum),'final_capacitor_pressure_pa':float(previous['pc_end'])}


def read_trace(path):
    windows=[];summaries=[]
    for line in path.read_text().splitlines():
        if 'PULSE_WINDOW ' in line:windows.append(json.loads(line.split('PULSE_WINDOW ',1)[1],parse_float=Decimal))
        if 'PULSE_SUMMARY ' in line:summaries.append(json.loads(line.split('PULSE_SUMMARY ',1)[1],parse_float=Decimal))
    if len(summaries)!=1:raise ValueError('expected one pulse summary')
    return windows,summaries[0]


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('test_log',type=Path);p.add_argument('new_report',type=Path);p.add_argument('--windows',type=int,default=800);p.add_argument('--subwindows',type=int,default=4)
    args=p.parse_args();result=audit(*read_trace(args.test_log),args.windows,args.subwindows)
    with args.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['checks'],sort_keys=True))
    if not all(result['checks'].values()):raise SystemExit('pulse audit failed')


if __name__=='__main__':main()
