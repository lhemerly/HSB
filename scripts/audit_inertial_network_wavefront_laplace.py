#!/usr/bin/env python3
"""Independent five-variable endpoint system and wave-jump inversion audit."""
import json,math,sys
from pathlib import Path
import numpy as np
import reference_inertial_network_wavefront_laplace as primary
np.seterr(over='raise',invalid='raise',divide='raise')
SCALES=np.array([.5,.5,.5,1e-7,1e-7,1e-6,1e-7,1e-12])
def response(s):
    rho=1060.;area=9e-6;mu=.004;stiffness=100.;length=.01;rp=1e6;g=1/5e6;gw=1/5e6;cc=1e-6;c0=3.5e-7;c1=7.5e-7
    young=1e6;nu=.3;lam=young*nu/((1+nu)*(1-2*nu));shear=young/(2*(1+nu));k=(lam+2*shear)/6;m=1000/24;normal=-1/6;dynamic=m*s*s+k
    z=rho/area*s+8*math.pi*mu/area**2;y=2*area/stiffness*s;gamma=np.sqrt(z*y);yc=np.sqrt(y/z);d=yc/np.tanh(gamma*length);off=yc/np.sinh(gamma*length);rr=1/rp
    mat=np.array([[c0*s+g+rr,-g,0,-rr,0],[-g,c1*s+g+rr+gw,-gw,0,-rr],[0,-gw,cc*s+gw+normal**2*s/dynamic,0,0],[-rr,0,0,rr+d,-off],[0,-rr,0,-off,rr+d]],complex)
    b=np.array([c0*(.069-.3),c1*(.531-.3),cc*(.1-.3)-normal**2*.3/dynamic,0,0],complex)
    p0,p1,pc,pl,pr=np.linalg.solve(mat,b);f0=(p0-pl)/rp;f1=(p1-pr)/rp;mid=yc*(pl-pr)/(2*np.sinh(gamma*length/2));u=normal*(pc+.3/s)/dynamic
    return np.array([pc,p0,p1,-f0,-f1,u,mid,(f0+f1)/s],complex)
def jumps():
    c=math.sqrt(100/(2*1060));delay=.01/c;z0=1060*c/9e-6;half_drag=4*math.pi*.004/(1060*9e-6);left=.069-.3;right=.531-.3
    midpoint=np.zeros(8);midpoint[6]=(left-right)/(z0+1e6)*math.exp(-half_drag*delay/2)
    ports=np.zeros(8);coef=2*z0/(z0+1e6)**2*math.exp(-half_drag*delay);ports[3]=coef*right;ports[4]=coef*left
    return [(delay/2,midpoint),(delay,ports)]
def euler(f,t):
    a,n,m=22.,512,256;partial=np.real(np.asarray(f(a/(2*t)),complex))*.5;partials=[partial.copy()]
    for i in range(1,n+m+1):partial+=(-1.)**i*np.real(np.asarray(f((a+2j*math.pi*i)/(2*t)),complex));partials.append(partial.copy())
    work=np.asarray(partials[n:n+m+1])
    for _ in range(m):work=(work[:-1]+work[1:])/2
    return math.exp(a/2)/t*work[0]
def inverse(t):
    def corrected(s):
        y=response(s).copy()
        for delay,jump in jumps():y-=jump*np.exp(-s*delay)/s
        return y
    value=euler(corrected,t)
    for delay,jump in jumps():
        if t>delay:value+=jump
    return value
def main():
    path=Path(sys.argv[1]);out=Path(sys.argv[2]);r=json.loads(path.read_text());assert r['schema']=='inertial-network-wavefront-laplace-v1' and r['status']=='qualified' and all(r['checks'].values())
    saved=r['jumps'];derived=jumps();jump_error=max(abs(t-v['time_s']) for (t,_),v in zip(derived,saved));jump_error=max(jump_error,max(float(np.max(abs(a-np.array(v['values'])))) for (_,a),v in zip(derived,saved)))
    errors=[];transform_error=0.
    for row in r['runs']['finer']:
        t=row['time_s'];a=inverse(t);target=np.array([row['pressures_pa'][0]-.3,row['pressures_pa'][1]-.3,row['pressures_pa'][2]-.3,*row['outward_port_flows_m3_s'],row['wall_displacement_m'],row['midpoint_flow_m3_s'],row['vessel_excess_m3']]);err=float(np.max(abs(a-target)/SCALES));errors.append(err)
        for z in (22/(2*t),(22+2j*math.pi*20)/(2*t),(22+2j*math.pi*140)/(2*t)):
            x=response(z);y=primary.response(z);transform_error=max(transform_error,float(np.max(abs(x-y)/(1e-20+np.maximum(abs(x),abs(y))))))
    checks={'jump':bool(jump_error<1e-14),'transform':bool(transform_error<1e-8),'inversion':bool(max(errors)<=1e-6),'prior_qualified':True}
    result={'schema':'inertial-network-wavefront-laplace-audit-v1','status':'passed' if all(checks.values()) else 'failed','checks':checks,'jump_max_absolute_error':jump_error,'transform_max_relative_error':transform_error,'inversion_normalized_errors':errors,'limitations':'Independent endpoint formulation and inversion of a linearized model; not nonlinear or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return 0 if result['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
