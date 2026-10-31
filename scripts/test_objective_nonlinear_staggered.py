#!/usr/bin/env python3
"""Check nonlinear reference balance, friction and full flux at finite amplitude."""
import json
import math
import sys
from decimal import Decimal, localcontext
from pathlib import Path
import numpy as np
from objective_nonlinear_staggered import stage


def main():
    if len(sys.argv)!=2:raise SystemExit('usage: test_objective_nonlinear_staggered.py OUTPUT_JSON')
    p={'reference_area_m2':math.pi*.0002**2,'stiffness_pa':100.,'density_kg_m3':1060.,'viscosity_pa_s':.004,'length_m':.002,'resistance_pa_s_m3':1e10,'reference_pressure_pa':.1};n=8;dx=p['length_m']/n
    # Uniform resting state must remain stationary.
    y=np.r_[2e-9,2e-9,np.full(n,.1),np.zeros(n-1)];zero=np.zeros(2)
    equilibrium=stage(0.,y,zero,n,p,lambda _t,_v:np.array([.1,.1]));equilibrium_error=float(np.max(np.abs(equilibrium)))
    assert equilibrium_error==0.
    # Uniform flow with matched boundary pressures has only the analytic
    # viscous momentum decay. Equal source rates balance the reservoirs.
    flow=2e-9;y[2+n:]=flow;pressure=lambda _t,_v:np.array([.1+p['resistance_pa_s_m3']*flow,.1-p['resistance_pa_s_m3']*flow])
    friction_result=stage(0.,y,np.array([flow,-flow]),n,p,pressure)
    expected=-8*math.pi*p['viscosity_pa_s']/(p['density_kg_m3']*p['reference_area_m2'])*flow
    friction_error=float(np.max(np.abs(friction_result[2+n:]-expected)))
    assert np.max(np.abs(friction_result[:2+n]))<1e-12 and friction_error<1e-18
    # At finite strain and unequal flows, compare the momentum derivative with
    # an independently evaluated high-precision conservative flux difference.
    pressure_values=np.linspace(-7.9,12.1,n);flows=np.linspace(-1e-9,3e-9,n-1);y=np.r_[2e-9,2e-9,pressure_values,flows]
    left_flow=2e-9;right_flow=-1e-9;pc=np.array([pressure_values[0]+p['resistance_pa_s_m3']*left_flow,pressure_values[-1]-p['resistance_pa_s_m3']*right_flow]);source=np.array([3e-10,-2e-10])
    result=stage(0.,y,source,n,p,lambda _t,_v:pc)
    edges=np.r_[left_flow,flows,right_flow];qcenter=.5*(edges[:-1]+edges[1:]);root=1+(pressure_values-p['reference_pressure_pa'])/p['stiffness_pa'];area=p['reference_area_m2']*root**2
    with localcontext() as context:
        context.prec=60
        D=lambda x:Decimal(str(x))
        a0=D(p['reference_area_m2']);kk=D(p['stiffness_pa']);rr=D(p['density_kg_m3']);pp=D(p['reference_pressure_pa']);vis=D(p['viscosity_pa_s']);dd=D(dx)
        areas=[a0*(Decimal(1)+(D(x)-pp)/kk)**2 for x in pressure_values]
        flux=[D(q)**2/a+kk*a*(a/a0).sqrt()/(Decimal(3)*rr) for q,a in zip(qcenter,areas)]
        expected_q=[]
        for i,q in enumerate(flows):
            face=(areas[i]+areas[i+1])/2
            expected_q.append(float(-(flux[i+1]-flux[i])/dd-D(8*math.pi)*vis/rr*D(q)/face))
    err=float(np.max(np.abs(result[2+n:]-expected_q)));scale=float(np.max(np.abs(expected_q)))
    mass_rate=float(np.sum(result[:2])+dx*np.dot((2*p['reference_area_m2']/p['stiffness_pa'])*root,result[2:2+n]))
    balance_error=abs(mass_rate-float(np.sum(source)))
    assert scale>0 and err/scale<1e-12 and balance_error<1e-20
    report={'equilibrium_max_derivative':equilibrium_error,'friction_max_error_m3_s2':friction_error,
            'finite_strain_max_flux_error_m3_s2':err,'finite_strain_relative_flux_error':err/scale,'mass_rate_error_m3_s':balance_error,
            'sampled_pressure_strain_max':float(np.max(np.abs(root-1))),
            'scope':'Manufactured arithmetic checks for the nonlinear staggered reference; no physical or clinical validation.'}
    Path(sys.argv[1]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n');print('nonlinear reference balance and finite-strain flux checks passed')


if __name__=='__main__':main()
