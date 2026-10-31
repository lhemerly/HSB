"""Independent nonlinear staggered-grid vessel and compartment equations.

The state stores two compartment volumes, cell pressure and interior face flow.
The caller supplies compartment pressure at each stage and source rates.
"""
import math
import numpy as np


def stage(t,y,source,n,params,compartment_pressure):
    length=params['length_m'];a0=params['reference_area_m2'];k=params['stiffness_pa']
    rho=params['density_kg_m3'];mu=params['viscosity_pa_s'];pref=params['reference_pressure_pa'];R=params['resistance_pa_s_m3']
    dx=length/n;vol=y[:2];p=y[2:2+n];interior=y[2+n:];pcomp=compartment_pressure(t,vol)
    root=1+(p-pref)/k
    if not np.isfinite(y).all() or np.any(root<=0):raise ValueError('nonpositive nonlinear tube area')
    area=a0*root*root;edges=np.empty(n+1);edges[0]=(pcomp[0]-p[0])/R;edges[1:n]=interior;edges[n]=(p[-1]-pcomp[1])/R
    qcenter=.5*(edges[:-1]+edges[1:]);convective=qcenter*qcenter/area
    # Difference the pressure flux in factored form to avoid subtracting its
    # large constant reference-state component.
    pressure_delta=(a0/(3*rho))*(p[1:]-p[:-1])*(root[1:]**2+root[1:]*root[:-1]+root[:-1]**2)
    momentum_delta=convective[1:]-convective[:-1]+pressure_delta
    face_area=.5*(area[:-1]+area[1:]);friction=8*math.pi*mu/rho
    derivative=np.empty_like(y);derivative[0]=source[0]-edges[0];derivative[1]=source[1]+edges[-1]
    derivative[2:2+n]=(edges[:-1]-edges[1:])/(dx*(2*a0/k)*root)
    derivative[2+n:]=-momentum_delta/dx-friction*interior/face_area
    if not np.isfinite(derivative).all():raise ValueError('nonfinite nonlinear reference derivative')
    return derivative


def rk4(t,y,h,source0,sourcem,source1,n,params,compartment_pressure):
    a=stage(t,y,source0,n,params,compartment_pressure)
    b=stage(t+h/2,y+h*a/2,sourcem,n,params,compartment_pressure)
    c=stage(t+h/2,y+h*b/2,sourcem,n,params,compartment_pressure)
    d=stage(t+h,y+h*c,source1,n,params,compartment_pressure)
    return y+h*(a+2*b+2*c+d)/6
