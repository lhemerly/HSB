#!/usr/bin/env python3
"""Independent linearized reference over one vessel wave transit."""
import json,math,resource,sys,time
from pathlib import Path
import numpy as np
np.seterr(over='raise',invalid='raise',divide='raise')
A=9e-6;K=100.;RHO=1060.;MU=.004;L=.01;RP=1e6;R0=5e6;RW=5e6;C0=3.5e-7;C1=7.5e-7;CC=1e-6
CL=2*A/K;INERTANCE=RHO/A;GAMMA=8*math.pi*MU/(RHO*A);C=1/math.sqrt(CL*INERTANCE)
E=1e6;NU=.3;LAME=E*NU/((1+NU)*(1-2*NU));SHEAR=E/(2*(1+NU));WALL_K=(LAME+2*SHEAR)/6;WALL_M=1000/24;G=-1/6
P_SCALE=.5;Q_SCALE=1e-7;U_SCALE=1e-6;PHASE=.015

def rhs(y,n):
    dx=L/n;p0,p1,pc,u,v=y[:5];pressure=y[5:5+n];q=y[5+n:];edges=np.empty(n+1)
    edges[0]=(p0-pressure[0])/RP;edges[1:n]=q;edges[n]=(pressure[-1]-p1)/RP
    direct=(p1-p0)/R0;wall=(p1-pc)/RW;out=np.empty_like(y)
    out[0]=(direct-edges[0])/C0;out[1]=(-direct+edges[n]-wall)/C1;out[2]=(wall-G*v)/CC;out[3]=v;out[4]=(G*pc-WALL_K*u)/WALL_M
    out[5:5+n]=(edges[:-1]-edges[1:])/(CL*dx);out[5+n:]=-(pressure[1:]-pressure[:-1])/(INERTANCE*dx)-GAMMA*q
    return out

def storage(y,n):return C0*y[0]+C1*y[1]+CC*y[2]+G*y[3]+CL*(L/n)*np.sum(y[5:5+n]-.3)
def storage_derivative(y,n):return C0*y[0]+C1*y[1]+CC*y[2]+G*y[3]+CL*(L/n)*np.sum(y[5:5+n])
def sample(y,n,t):
    p0,p1,pc,u,_=y[:5];p=y[5:5+n];q=y[5+n:];return {'time_s':t,'pressures_pa':[float(pc),float(p0),float(p1)],'outward_port_flows_m3_s':[float(-(p0-p[0])/RP),float((p[-1]-p1)/RP)],'wall_displacement_m':float(u),'midpoint_flow_m3_s':float(q[n//2-1])}
def solve(n,divisor=1):
    dx=L/n;per_phase=math.ceil(PHASE/(.5*min(dx/C,RP*CL*dx)))*divisor;dt=PHASE/per_phase;y=np.zeros(5+n+n-1);y[:5]=[.069,.531,.1,0.,0.];y[5:5+n]=.3;initial=storage(y,n);samples=[];drift=0.
    for step in range(1,4*per_phase+1):
        a=rhs(y,n);b=rhs(y+dt*a/2,n);c=rhs(y+dt*b/2,n);d=rhs(y+dt*c,n);y+=(dt/6)*(a+2*b+2*c+d)
        if step%per_phase==0:
            drift=max(drift,abs(storage(y,n)-initial));samples.append(sample(y,n,PHASE*(step//per_phase)))
    return {'cells':n,'steps_per_phase':per_phase,'timestep_s':dt,'storage_drift_m3':float(drift),'samples':samples}
def difference(a,b):
    return {'pressure':max(abs(x-y)/P_SCALE for r,s in zip(a['samples'],b['samples']) for x,y in zip(r['pressures_pa'],s['pressures_pa'])),
            'port_flow':max(abs(x-y)/Q_SCALE for r,s in zip(a['samples'],b['samples']) for x,y in zip(r['outward_port_flows_m3_s'],s['outward_port_flows_m3_s'])),
            'wall_displacement':max(abs(r['wall_displacement_m']-s['wall_displacement_m'])/U_SCALE for r,s in zip(a['samples'],b['samples'])),
            'midpoint_flow':max(abs(r['midpoint_flow_m3_s']-s['midpoint_flow_m3_s'])/Q_SCALE for r,s in zip(a['samples'],b['samples']))}
def main():
    out=Path(sys.argv[1]);begin=time.monotonic();runs=[solve(n) for n in (256,512,1024,2048)];half=solve(2048,2);diff=[difference(a,b) for a,b in zip(runs,runs[1:])];time_difference=difference(runs[-1],half)
    n=32;probe=np.zeros(5+n+n-1);probe[:5]=[.069,.531,.1,0.,0.];probe[5:5+n]=.3;storage_rate=abs(storage_derivative(rhs(probe,n),n))
    equilibrium=np.zeros_like(probe);equilibrium[:5]=[.3,.3,.3,G*.3/WALL_K,0.];equilibrium[5:5+n]=.3;eq=float(np.max(np.abs(rhs(equilibrium,n))))
    checks={f'space_{key}':bool(diff[-1][key]<=.002 and diff[-1][key]<=diff[-2][key]) for key in diff[-1]}
    checks.update({f'time_{key}':bool(value<=1e-5) for key,value in time_difference.items()});checks['storage']=bool(max(x['storage_drift_m3'] for x in [*runs,half])<=1e-12);checks['storage_rate']=bool(storage_rate<=1e-18);checks['equilibrium']=bool(eq<=1e-12);checks['midpoint_transition']=bool(abs(runs[-1]['samples'][1]['midpoint_flow_m3_s']-runs[-1]['samples'][0]['midpoint_flow_m3_s'])>1e-12)
    result={'schema':'inertial-network-wavefront-reference-v1','status':'qualified' if all(checks.values()) else 'failed','checks':checks,'runs':runs,'half_step':half,'spatial_differences':diff,'time_difference':time_difference,'storage_rate_m3_s':float(storage_rate),'equilibrium_max_derivative':eq,'wave_speed_m_s':C,'elapsed_seconds':time.monotonic()-begin,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'limitations':'Linearized constant-coefficient staggered continuum approximation; not nonlinear, anatomical or clinical validation.'}
    text=json.dumps(result,indent=2,allow_nan=False)+'\n'
    with out.open('x') as f:f.write(text)
    print(json.dumps({'status':result['status'],'checks':checks,'spatial_differences':diff,'time_difference':time_difference}),flush=True);return 0 if result['status']=='qualified' else 1
if __name__=='__main__':raise SystemExit(main())
