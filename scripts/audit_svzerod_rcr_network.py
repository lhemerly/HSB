#!/usr/bin/env python3
"""Independent decimal audit of two synthetic external-RCR/1D windows."""
import argparse
from decimal import Decimal, localcontext
import json
from pathlib import Path

D=Decimal


def exact_pc(pc,q0,q1,dt):
    with localcontext() as ctx:
        ctx.prec=50
        rp,rd,c,pd=D('8000000'),D('120000000'),D('1.5e-9'),D('500')
        tau=rd*c; x=1-(-dt/tau).exp()
        return pd+(pc-pd)*(1-x)+rd*(q0*x+(q1-q0)/dt*(dt-tau*x))


def audit(windows):
    if len(windows)!=2:raise ValueError('expected two windows')
    c,rp=D('1.5e-9'),D('8000000');metrics=[]
    checks={'time':True,'continuity':True,'rcr_exact':True,'pressure_relation':True,
            'interface_volume':True,'interface_flow':True,'network_balance':True,
            'combined_balance':True,'reported_residuals':True,'work_bounds':True}
    for i,w in enumerate(windows):
        values={k:D(str(v)) for k,v in w.items()}
        if any(not x.is_finite() for x in values.values()):raise ValueError('nonfinite window')
        t0,t1=values['time_start'],values['time_end'];dt=t1-t0
        if dt<=0:raise ValueError('invalid duration')
        q0,q1=values['q_start'],values['q_end'];pc0,pc1=values['pc_start'],values['pc_end']
        exact=exact_pc(pc0,q0,q1,dt);q_volume=(q0+q1)*dt/2
        exchange=values['network_volume_out']-q_volume
        flow=values['port_flow_end']-q1
        net_balance=values['network_volume_end']-values['network_volume_start']+values['network_volume_out']
        distal=q_volume-c*(exact-pc0)
        total=values['network_volume_end']-values['network_volume_start']+c*(pc1-pc0)+distal
        pc_error=abs(pc1-exact)/max(D(1),abs(exact))
        checks['time'] &= abs(t0-D(i)*D('0.0001'))<D('1e-15') and abs(t1-D(i+1)*D('0.0001'))<D('1e-15')
        checks['rcr_exact'] &= pc_error<D('1e-5')
        checks['pressure_relation'] &= abs(values['pressure_end']-(pc1+rp*q1))<D('1e-7')
        checks['interface_volume'] &= abs(exchange)<=D('1e-14')
        checks['interface_flow'] &= abs(flow)<=D('2e-9') and abs(values['port_flow_start']-q0)<=D('2e-9')
        checks['network_balance'] &= abs(net_balance)<=D('1e-13') and abs(values['network_balance'])<=D('1e-13')
        checks['combined_balance'] &= abs(total)<D('1e-13')
        checks['reported_residuals'] &= abs(exchange-values['reported_volume_error'])<D('1e-20') and abs(flow-values['reported_flow_error'])<D('1e-20') and abs(net_balance-values['network_balance'])<D('1e-18') and abs(total-values['reported_combined_balance'])<D('1e-18')
        checks['work_bounds'] &= 1<=values['iterations']<=32 and 1<=values['network_steps']<=100 and 1<=values['network_attempts']<=200
        if i==0:
            checks['continuity'] &= abs(q0)<D('1e-20') and abs(pc0-D('10000'))<D('1e-9')
        else:
            previous=windows[i-1]
            for a,b,tol in [('q_start','q_end','1e-18'),('pc_start','pc_end','1e-9'),
                            ('pressure_start','pressure_end','1e-9'),('network_volume_start','network_volume_end','1e-18')]:
                checks['continuity'] &= abs(values[a]-D(str(previous[b])))<D(tol)
        metrics.append({'time_end':float(t1),'exact_capacitor_pressure':float(exact),
                        'capacitor_relative_error':float(pc_error),'exchange_volume_error':float(exchange),
                        'endpoint_flow_error':float(flow),'network_balance':float(net_balance),
                        'combined_balance':float(total)})
    return {'checks':checks,'windows':metrics}


def read_windows(path):
    result=[]
    for line in path.read_text().splitlines():
        marker='COUPLED_WINDOW '
        if marker in line:result.append(json.loads(line.split(marker,1)[1],parse_float=Decimal))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('test_log',type=Path);p.add_argument('new_report',type=Path)
    args=p.parse_args();result=audit(read_windows(args.test_log))
    with args.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['checks'],sort_keys=True))
    if not all(result['checks'].values()):raise SystemExit('network audit failed')


if __name__=='__main__':main()
