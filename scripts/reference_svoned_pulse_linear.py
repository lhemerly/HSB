#!/usr/bin/env python3
"""Qualify a linearized distributed tube/RCR reference by Laplace inversion."""
import json
import math
import sys
from pathlib import Path
import numpy as np

A=1e-4; K=4e5/3; RHO=1060.; MU=.004; L=.1; RP=RD=5e6; C=1e-8; QPEAK=5e-7; RAMP=.05
DRAG=8*math.pi*MU/(RHO*A); SPEED=math.sqrt(K/(2*RHO)); Z0=RHO*SPEED/A
X=np.array([.025,.05,.075]); TIMES=[.005*i for i in range(1,21)]
SETTINGS={'normal':(18.4,128,64),'fine':(22.,256,128),'finer':(22.,512,256),'deep':(22.,1024,512)}


def transfer(s,x):
    z=(RHO/A)*(s+DRAG); y=(2*A/K)*s; g=np.sqrt(z*y); zc=np.sqrt(z/y); zl=RP+RD/(1+s*RD*C);r=zl/zc
    direct=np.exp(-g*x);reflected=np.exp(-g*(2*L-x));den=(1+r)+(1-r)*np.exp(-2*g*L)
    return zc*((1+r)*direct-(1-r)*reflected)/den,((1+r)*direct+(1-r)*reflected)/den


def waveform(s):
    return (QPEAK/RAMP)*(1.-2*np.exp(-RAMP*s)+np.exp(-2*RAMP*s))/(s*s)


def response(s):
    p,q=transfer(s,X); u=waveform(s);return np.concatenate((p*u,q*u))


def invert(f,t,setting):
    a,n,m=setting;partial=np.real(np.asarray(f(a/(2*t)),dtype=complex))*.5;partials=[partial.copy()]
    for i in range(1,n+m+1):
        partial=partial+(-1.)**i*np.real(np.asarray(f((a+2j*math.pi*i)/(2*t)),dtype=complex));partials.append(partial.copy())
    weights=np.array([math.comb(m,j)/2.**m for j in range(m+1)])
    return math.exp(a/2)/t*np.tensordot(weights,np.asarray(partials[n:n+m+1]),axes=(0,0))


def scalar_transfer(s,x):
    # Independently solve inlet flow and outlet load through the unscaled
    # hyperbolic transfer matrix; do not reuse the exponential formula.
    z=(RHO/A)*(s+DRAG);y=(2*A/K)*s;g=np.sqrt(z*y);zc=np.sqrt(z/y);zl=RP+RD/(1+s*RD*C)
    gl=g*L; coeff_q=np.cosh(gl)+(zl/zc)*np.sinh(gl);coeff_p=zl*np.cosh(gl)+zc*np.sinh(gl)
    p0,ql=np.linalg.solve(np.array([[0.,coeff_q],[1.,-coeff_p]],complex),np.array([1.,0.],complex))
    del p0
    rem=g*(L-x);return (zl*np.cosh(rem)+zc*np.sinh(rem))*ql,(np.cosh(rem)+(zl/zc)*np.sinh(rem))*ql


def run():
    runs={name:[invert(response,t,setting).tolist() for t in TIMES] for name,setting in SETTINGS.items()}
    normal=np.asarray(runs['normal']);fine=np.asarray(runs['fine']);finer=np.asarray(runs['finer']);deep=np.asarray(runs['deep'])
    diffs={'normal_fine_pressure_pa':float(np.max(np.abs(normal[:,:3]-fine[:,:3]))),'fine_finer_pressure_pa':float(np.max(np.abs(fine[:,:3]-finer[:,:3]))),
           'normal_fine_flow_m3_s':float(np.max(np.abs(normal[:,3:]-fine[:,3:]))),'fine_finer_flow_m3_s':float(np.max(np.abs(fine[:,3:]-finer[:,3:]))),
           'finer_deep_pressure_pa':float(np.max(np.abs(finer[:,:3]-deep[:,:3]))),'finer_deep_flow_m3_s':float(np.max(np.abs(finer[:,3:]-deep[:,3:])))}
    p_rel=q_rel=inlet_rel=outlet_rel=0.
    for s in (80+0j,300+500j,500+3000j):
        pp,qq=transfer(s,X)
        for i,x in enumerate(X):
            p,q=scalar_transfer(s,x);p_rel=max(p_rel,float(abs(pp[i]-p)/max(1.,abs(p))));q_rel=max(q_rel,float(abs(qq[i]-q)/max(1.,abs(q))))
        _,qin=transfer(s,np.array([0.]));po,qo=transfer(s,np.array([L]));zl=RP+RD/(1+s*RD*C)
        inlet_rel=max(inlet_rel,float(abs(qin[0]-1.)));outlet_rel=max(outlet_rel,float(abs(po[0]-zl*qo[0])/max(1.,abs(po[0]))))
    function_errors={'constant':0.,'exponential':0.,'delayed_triangle_m3_s':0.}
    for t in TIMES:
        function_errors['constant']=max(function_errors['constant'],abs(float(invert(lambda s:1/s,t,SETTINGS['finer']))-1.))
        function_errors['exponential']=max(function_errors['exponential'],abs(float(invert(lambda s:1/(s+50),t,SETTINGS['finer']))-math.exp(-50*t)))
        for x in X:
            delay=x/SPEED; u=t-delay;exact=QPEAK*max(0.,1.-abs((u-RAMP)/RAMP)) if u>=0 else 0.
            value=float(invert(lambda s:waveform(s)*np.exp(-s*delay),t,SETTINGS['finer']))
            function_errors['delayed_triangle_m3_s']=max(function_errors['delayed_triangle_m3_s'],abs(value-exact))
    checks={'finite':bool(np.isfinite(finer).all()),'inversion_pressure':diffs['fine_finer_pressure_pa']<.01,'inversion_flow':diffs['fine_finer_flow_m3_s']<1e-10,
            'deep_pressure':diffs['finer_deep_pressure_pa']<.005 and diffs['finer_deep_pressure_pa']<=diffs['fine_finer_pressure_pa'],
            'deep_flow':diffs['finer_deep_flow_m3_s']<5e-11 and diffs['finer_deep_flow_m3_s']<=diffs['fine_finer_flow_m3_s'],
            'transfer_pressure':p_rel<1e-11,'transfer_flow':q_rel<1e-11,'inlet_transform':inlet_rel<1e-11,'outlet_transform':outlet_rel<1e-11,
            'inverse_constant':function_errors['constant']<1e-5,'inverse_exponential':function_errors['exponential']<1e-5,'inverse_delayed_triangle':function_errors['delayed_triangle_m3_s']<5e-10}
    checks={k:bool(v) for k,v in checks.items()}
    return {'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'x_m':X.tolist(),'times_s':TIMES,'settings':SETTINGS,'wave_speed_m_s':SPEED,'characteristic_impedance_si':Z0,'reference_rows':runs,'differences':diffs,'transfer_errors':{'pressure_relative':p_rel,'flow_relative':q_rel,'inlet_relative':inlet_rel,'outlet_relative':outlet_rel},'inverse_function_errors':function_errors,'limitations':'Linearized equations and numerical inversion; not a nonlinear, anatomical or clinical reference.'}

if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('usage: reference_svoned_pulse_linear.py NEW_REPORT')
    result=run()
    with Path(sys.argv[1]).open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:result[k] for k in ('status','checks','differences','transfer_errors','inverse_function_errors')},sort_keys=True))
    if result['status']!='qualified':raise SystemExit('reference qualification failed; comparison withheld')
