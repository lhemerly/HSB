#!/usr/bin/env python3
"""Qualify the staggered linear vessel approximation against a harmonic solution."""
import cmath
import json
import math
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=2: raise SystemExit('usage: audit_objective_linear_reference_harmonic.py OUTPUT_JSON')
    area0=math.pi*(.0002**2);k=100.;rho=1060.;mu=.004;L=.002;R=1e10;period=.008;amplitude=.2;pref=.1
    capacitance=2*area0/k;inertance=rho/area0;gamma=8*math.pi*mu/(rho*area0);wave=1/math.sqrt(capacitance*inertance);omega=2*math.pi/period
    s=1j*omega;wavenumber=cmath.sqrt(capacitance*inertance*s*(s+gamma));admittance=wavenumber/(inertance*(s+gamma));z=wavenumber*L
    # P(0)+R Q(0)=P_in and P(L)-R Q(L)=P_out, positive Q left to right.
    matrix=np.array([[1.,-R*admittance],[cmath.cosh(z)+R*admittance*cmath.sinh(z),cmath.sinh(z)+R*admittance*cmath.cosh(z)]],dtype=complex)
    coeff=np.linalg.solve(matrix,np.array([amplitude,0.],dtype=complex));A,B=coeff
    def exact(x):
        p=A*np.cosh(wavenumber*x)+B*np.sinh(wavenumber*x)
        q=-admittance*(A*np.sinh(wavenumber*x)+B*np.cosh(wavenumber*x))
        return p,q
    def solve(n,divisor=1):
        dx=L/n;xc=(np.arange(n)+.5)*dx;xf=np.arange(1,n)*dx;p0,_=exact(xc);_,q0=exact(xf)
        y=np.r_[pref+p0.real,q0.real];steps=math.ceil(period/(.4*min(dx/wave,R*capacitance*dx)))*divisor;h=period/steps
        def rhs(t,y):
            p=y[:n];q=y[n:];edges=np.empty(n+1);edges[0]=(pref+amplitude*math.cos(omega*t)-p[0])/R;edges[1:n]=q;edges[n]=(p[-1]-pref)/R
            return np.r_[(edges[:-1]-edges[1:])/(capacitance*dx),-(p[1:]-p[:-1])/(inertance*dx)-gamma*q]
        for i in range(steps):
            t=i*h;a=rhs(t,y);b=rhs(t+h/2,y+h*a/2);c=rhs(t+h/2,y+h*b/2);d=rhs(t+h,y+h*c);y+=h*(a+2*b+2*c+d)/6
        ep=float(np.max(np.abs(y[:n]-(pref+p0.real))));eq=float(np.max(np.abs(y[n:]-q0.real)))
        return {'cells':n,'steps':steps,'pressure_error_pa':ep,'pressure_relative_to_forcing':ep/amplitude,
                'flow_error_m3_s':eq,'flow_relative_to_peak':eq/float(np.max(np.abs(q0)))}
    results=[solve(n) for n in (128,256,512,1024)];half=solve(1024,2)
    checks={'pressure_decreases':all(a['pressure_error_pa']>b['pressure_error_pa'] for a,b in zip(results,results[1:])),
            'flow_decreases':all(a['flow_error_m3_s']>b['flow_error_m3_s'] for a,b in zip(results,results[1:])),
            'pressure_finest_below_0_5_percent':results[-1]['pressure_relative_to_forcing']<.005,
            'flow_finest_below_0_5_percent':results[-1]['flow_relative_to_peak']<.005,
            'time_refinement_consistent':abs(half['pressure_error_pa']-results[-1]['pressure_error_pa'])<amplitude*1e-5 and abs(half['flow_relative_to_peak']-results[-1]['flow_relative_to_peak'])<1e-5}
    report={'status':'passed' if all(checks.values()) else 'failed','checks':checks,'wave_speed_m_s':wave,'parameters':{'reference_area_m2':area0,'stiffness_pa':k,'density_kg_m3':rho,'viscosity_pa_s':mu,'length_m':L,'resistance_pa_s_m3':R,'period_s':period,'reference_pressure_pa':pref},'runs':results,'half_step':half,
            'scope':'Linear constant-coefficient harmonic wave with fixed resistive reservoirs; verifies the reference discretization in this analytic case, not nonlinear FSI or patient validity.'}
    Path(sys.argv[1]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print(json.dumps(report,sort_keys=True))
    return 0 if report['status']=='passed' else 1


if __name__=='__main__':raise SystemExit(main())
