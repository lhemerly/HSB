#!/usr/bin/env python3
"""Check nonlinear reference in the small-amplitude analytic harmonic limit."""
import cmath
import json
import math
import sys
from pathlib import Path
import numpy as np
from objective_nonlinear_staggered import rk4


def main():
    if len(sys.argv)!=2:raise SystemExit('usage: audit_objective_nonlinear_reference_harmonic.py OUTPUT_JSON')
    a0=math.pi*.0002**2;k=100.;rho=1060.;mu=.004;L=.002;R=1e10;period=.008;amplitude=1e-4;pref=.1
    params={'reference_area_m2':a0,'stiffness_pa':k,'density_kg_m3':rho,'viscosity_pa_s':mu,'length_m':L,'resistance_pa_s_m3':R,'reference_pressure_pa':pref}
    C=2*a0/k;I=rho/a0;gamma=8*math.pi*mu/(rho*a0);wave=1/math.sqrt(C*I);omega=2*math.pi/period;s=1j*omega
    wavenumber=cmath.sqrt(C*I*s*(s+gamma));Y=wavenumber/(I*(s+gamma));z=wavenumber*L
    matrix=np.array([[1.,-R*Y],[cmath.cosh(z)+R*Y*cmath.sinh(z),cmath.sinh(z)+R*Y*cmath.cosh(z)]],dtype=complex)
    A,B=np.linalg.solve(matrix,np.array([amplitude,0.],dtype=complex))
    def exact(x):return (A*np.cosh(wavenumber*x)+B*np.sinh(wavenumber*x),-Y*(A*np.sinh(wavenumber*x)+B*np.cosh(wavenumber*x)))
    def pressure(t,_):return np.array([pref+amplitude*math.cos(omega*t),pref])
    def solve(n,divisor=1):
        dx=L/n;xc=(np.arange(n)+.5)*dx;xf=np.arange(1,n)*dx;p0,_=exact(xc);_,q0=exact(xf)
        y=np.r_[2e-9,2e-9,pref+p0.real,q0.real];steps=math.ceil(period/(.4*min(dx/wave,R*C*dx)))*divisor;h=period/steps;source=np.zeros(2)
        for i in range(steps):y=rk4(i*h,y,h,source,source,source,n,params,pressure)
        ep=float(np.max(np.abs(y[2:2+n]-(pref+p0.real))));eq=float(np.max(np.abs(y[2+n:]-q0.real)))
        return {'cells':n,'steps':steps,'pressure_error_pa':ep,'pressure_relative_to_forcing':ep/amplitude,
                'flow_error_m3_s':eq,'flow_relative_to_peak':eq/float(np.max(np.abs(q0)))}
    runs=[solve(n) for n in (128,256,512,1024)];half=solve(1024,2)
    checks={'pressure_decreases':all(a['pressure_error_pa']>b['pressure_error_pa'] for a,b in zip(runs,runs[1:])),
            'flow_decreases':all(a['flow_error_m3_s']>b['flow_error_m3_s'] for a,b in zip(runs,runs[1:])),
            'pressure_finest_below_0_5_percent':runs[-1]['pressure_relative_to_forcing']<.005,
            'flow_finest_below_0_5_percent':runs[-1]['flow_relative_to_peak']<.005,
            'time_refinement_consistent':abs(half['pressure_error_pa']-runs[-1]['pressure_error_pa'])<amplitude*1e-5 and abs(half['flow_relative_to_peak']-runs[-1]['flow_relative_to_peak'])<1e-5}
    result={'status':'passed' if all(checks.values()) else 'failed','checks':checks,'parameters':{**params,'period_s':period,'forcing_amplitude_pa':amplitude},'runs':runs,'half_step':half,
      'scope':'Nonlinear staggered reference checked against the linear analytic harmonic limit at small amplitude. Not a large-amplitude, anatomical or clinical validation.'}
    Path(sys.argv[1]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result,sort_keys=True));return 0 if result['status']=='passed' else 1


if __name__=='__main__':raise SystemExit(main())
