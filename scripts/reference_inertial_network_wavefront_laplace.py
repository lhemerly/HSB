#!/usr/bin/env python3
"""Wavefront-subtracted Laplace inversion for the inertial cavity and 1D vessel."""
import json,math,resource,sys,time
from pathlib import Path
import numpy as np
np.seterr(over='raise',invalid='raise',divide='raise')
A=9e-6;K=100.;RHO=1060.;MU=.004;L=.01;RP=1e6;R0=5e6;RW=5e6;C0=3.5e-7;C1=7.5e-7;CC=1e-6
E=1e6;NU=.3;LAM=E*NU/((1+NU)*(1-2*NU));MU_S=E/(2*(1+NU));KS=(LAM+2*MU_S)/6;M=1000/24;G=-1/6
C=math.sqrt(K/(2*RHO));TAU=L/C;DRAG=8*math.pi*MU/(RHO*A);Y0=A/(RHO*C);LEFT=.069-.3;RIGHT=.531-.3;CHAMBER=.1-.3
SETTINGS={'normal':(18.4,128,64),'fine':(22.,256,128),'finer':(22.,512,256)};TIMES=[.015,.030,.045,.060];SCALES=np.array([.5,.5,.5,1e-7,1e-7,1e-6,1e-7,1e-12])
def response(s):
    z=(RHO/A)*s+8*math.pi*MU/(A*A);y=(2*A/K)*s;gamma=np.sqrt(z*y);yc=np.sqrt(y/z);h=np.tanh(gamma*L/2)
    plus=yc*h;minus=yc/h;plus=plus/(1+RP*plus);minus=minus/(1+RP*minus);diag=(plus+minus)/2;off=(plus-minus)/2
    conductance=1/R0;wall=1/RW;dynamic=M*s*s+KS
    mat=np.array([[C0*s+conductance+diag,off-conductance,0],[off-conductance,C1*s+conductance+diag+wall,-wall],[0,-wall,CC*s+wall+G*G*s/dynamic]],complex)
    rhs=np.array([C0*LEFT,C1*RIGHT,CC*CHAMBER-G*G*.3/dynamic],complex);p0,p1,pc=np.linalg.solve(mat,rhs)
    f0=diag*p0+off*p1;f1=off*p0+diag*p1;end0=p0-RP*f0;end1=p1-RP*f1
    mid=yc*(end0-end1)/(2*np.sinh(gamma*L/2));u=G*(pc+.3/s)/dynamic
    return np.array([pc,p0,p1,-f0,-f1,u,mid,(f0+f1)/s],complex)
def jumps():
    out=np.zeros(8);out[6]=Y0*(LEFT-RIGHT)/(1+RP*Y0)*math.exp(-DRAG*TAU/4)
    ports=np.zeros(8);coef=2*Y0/(1+RP*Y0)**2*math.exp(-DRAG*TAU/2);ports[3]=coef*RIGHT;ports[4]=coef*LEFT
    return [(TAU/2,out),(TAU,ports)]
def invert(f,t,settings):
    a,n,m=settings;partial=np.real(np.asarray(f(a/(2*t)),dtype=complex))*.5;partials=[partial.copy()]
    for i in range(1,n+m+1):partial=partial+(-1.)**i*np.real(np.asarray(f((a+2j*math.pi*i)/(2*t)),dtype=complex));partials.append(partial.copy())
    weights=np.array([math.comb(m,j)/2.**m for j in range(m+1)]);return math.exp(a/2)/t*np.tensordot(weights,np.asarray(partials[n:n+m+1]),axes=(0,0))
def evaluate(t,settings):
    def residual(s):
        value=response(s).copy()
        for delay,jump in jumps():value-=jump*np.exp(-s*delay)/s
        return value
    value=invert(residual,t,settings)
    for delay,jump in jumps():
        if t>delay:value+=jump
    return {'time_s':t,'pressures_pa':[float(value[0]+.3),float(value[1]+.3),float(value[2]+.3)],'outward_port_flows_m3_s':[float(value[3]),float(value[4])],'wall_displacement_m':float(value[5]),'midpoint_flow_m3_s':float(value[6]),'vessel_excess_m3':float(value[7])}
def difference(a,b):
    return {'pressure':max(abs(x-y)/.5 for u,v in zip(a,b) for x,y in zip(u['pressures_pa'],v['pressures_pa'])),
            'port_flow':max(abs(x-y)/1e-7 for u,v in zip(a,b) for x,y in zip(u['outward_port_flows_m3_s'],v['outward_port_flows_m3_s'])),
            'wall_displacement':max(abs(u['wall_displacement_m']-v['wall_displacement_m'])/1e-6 for u,v in zip(a,b)),
            'midpoint_flow':max(abs(u['midpoint_flow_m3_s']-v['midpoint_flow_m3_s'])/1e-7 for u,v in zip(a,b))}
def main():
    out=Path(sys.argv[1]);begin=time.monotonic();prior=json.loads(Path('/home/luizh/Projects/heart/validation/inertial-network-wavefront-reference-v1/reference.json').read_text());assert prior['status']=='failed' and not prior['checks']['space_midpoint_flow']
    runs={name:[evaluate(t,setting) for t in TIMES] for name,setting in SETTINGS.items()};coarse=difference(runs['normal'],runs['fine']);fine=difference(runs['fine'],runs['finer'])
    errors={}
    for name,f,exact in [('constant',lambda s:1/s,lambda t:1.),('exponential',lambda s:1/(s+50),lambda t:math.exp(-50*t)),('sinusoidal',lambda s:136/(s*s+136**2),lambda t:math.sin(136*t))]:errors[name]=max(abs(float(invert(f,t,SETTINGS['finer']))-exact(t)) for t in TIMES)
    for delay in (TAU/2,TAU):
        for rate in (0.,50.):
            def delayed(t):
                f=lambda s:np.exp(-delay*s)/(s+rate)-np.exp(-delay*s)/s
                return float(invert(f,t,SETTINGS['finer']))+float(t>delay)
            errors[f'delay_{delay:.12f}_{rate:g}']=max(abs(delayed(t)-(math.exp(-rate*(t-delay)) if t>delay else 0.)) for t in TIMES)
    storage=[]
    for x in runs['finer']:
        pc,p0,p1=x['pressures_pa'];storage.append(abs(C0*(p0-.069)+C1*(p1-.531)+CC*(pc-.1)+G*x['wall_displacement_m']+x['vessel_excess_m3']))
    checks={f'inversion_{k}':bool(fine[k]<=1e-5 and fine[k]<=coarse[k]) for k in fine};checks['functions']=bool(max(errors.values())<=1e-5);checks['storage']=bool(max(storage)<=1e-12);checks['midpoint_transition']=bool(abs(runs['finer'][1]['midpoint_flow_m3_s']-runs['finer'][0]['midpoint_flow_m3_s'])>1e-12);checks['prior_staggered_failed']=True
    result={'schema':'inertial-network-wavefront-laplace-v1','status':'qualified' if all(checks.values()) else 'failed','checks':checks,'runs':runs,'coarse_difference':coarse,'fine_difference':fine,'function_errors':errors,'storage_drift_m3':storage,'one_way_delay_s':TAU,'jumps':[{'time_s':t,'values':x.tolist()} for t,x in jumps()],'elapsed_seconds':time.monotonic()-begin,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'limitations':'Linearized exact distributed-vessel transform with numerical inversion; no nonlinear, 3D, anatomical or clinical validation.'}
    text=json.dumps(result,indent=2,allow_nan=False)+'\n';out.write_text(text);print(json.dumps({'status':result['status'],'checks':checks,'fine':fine,'functions':errors,'samples':runs['finer']}),flush=True);return 0 if result['status']=='qualified' else 1
if __name__=='__main__':raise SystemExit(main())
