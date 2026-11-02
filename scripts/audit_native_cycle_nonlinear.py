#!/usr/bin/env python3
"""Independent nonlinear P1 reference, integrated with SciPy DOP853 and RK45."""
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve
from audit_native_solid_patch import load, sha, source_mesh
from audit_native_passive_solid import geometry, exterior, boundaries, response
from audit_native_transient_solid import audit as field_audit
from native_active_fiber_reference import active_piola, coefficient, fibers_for_case
from vtk_inline_reference import InlineVtk

CACHE={}


def reference(source,case,times,protocol):
    key=sha(source+json.dumps([case['boundaries'],case['young_modulus_pa'],case['poisson_ratio'],case['dynamics']['density_kg_m3'],case['active_fiber_stress'],times.tolist()],sort_keys=True).encode())
    if key in CACHE:return CACHE[key]
    points,cells=source_mesh(source);assert len(points)<=1000
    gradients,volumes=geometry(points,cells);fixed,loads=boundaries(points,cells,case,exterior(points,cells),allow_unloaded=True)
    assert not loads;free=~fixed.ravel();nf=int(free.sum());fibers=fibers_for_case(source,case,cells)
    mass=np.zeros((points.size,points.size));rho=case['dynamics']['density_kg_m3']
    for cell,volume in zip(cells,volumes):
        for a,va in enumerate(cell):
            for b,vb in enumerate(cell):mass[3*va:3*va+3,3*vb:3*vb+3]+=np.eye(3)*rho*volume/20*(1+(a==b))
    factor=cho_factor(mass[np.ix_(free,free)])
    def rhs(time,y):
        u=np.zeros(points.size);u[free]=y[:nf];u=u.reshape(points.shape)
        deformation=np.eye(3)+np.einsum('eai,eaj->eij',u[cells],gradients)
        piola,_,jacobian=response(deformation,case['young_modulus_pa'],case['poisson_ratio'])
        assert np.all(jacobian>0)
        piola+=active_piola(deformation,fibers,coefficient(case,time))
        nodal=volumes[:,None,None]*np.einsum('eij,eaj->eai',piola,gradients)
        internal=np.zeros_like(points);np.add.at(internal,cells.ravel(),nodal.reshape(-1,3))
        acceleration=cho_solve(factor,-internal.ravel()[free],check_finite=False)
        return np.concatenate([y[nf:],acceleration])
    values=[];evaluations={}
    for method in ['DOP853','RK45']:
        result=solve_ivp(rhs,(0.,float(times[-1])),np.zeros(2*nf),method=method,t_eval=times,rtol=protocol['reference_integrator']['relative_tolerance'],atol=np.r_[np.full(nf,1e-15),np.full(nf,1e-12)])
        assert result.success and result.y.shape==(2*nf,len(times))
        u,v=result.y[:nf].T,result.y[nf:].T
        acceleration=np.array([rhs(t,y)[nf:] for t,y in zip(times,result.y.T)])
        values.append([u,v,acceleration]);evaluations[method]=result.nfev
    agreement={name:float(np.linalg.norm(a-b)/np.linalg.norm(a)) for name,a,b in zip(['displacement','velocity','acceleration'],values[0],values[1])}
    assert max(agreement.values())<=protocol['reference_integrator']['cross_method_relative_l2_gate']
    metadata={'methods':['DOP853','RK45'],'scipy_version':scipy.__version__,'evaluations':evaluations,'cross_method_relative_l2':agreement,'array_sha256':sha(b''.join(np.asarray(x,dtype='<f8').tobytes() for x in values[0])),'scope':'Independent finite-strain P1 consistent-mass semidiscrete equations; no native or Heart assembly/integrator calls.'}
    CACHE[key]=(values[0],free,metadata)
    return CACHE[key]


def audit(run,protocol):
    report=field_audit(run,protocol);case=load(run/'case.json');source=(run/'source.vtu').read_bytes()
    interval=protocol['comparison_sample_interval_s'];times=np.arange(1,round(protocol['duration_s']/interval)+1)*interval
    references,free,metadata=reference(source,case,times,protocol)
    record=load(run/'execution.json');selected=[]
    for time in times:
        matches=[item for item in record['results'] if abs(item['time_seconds']-time)<=1e-7*interval]
        assert len(matches)==1;rd=InlineVtk((run/matches[0]['file']).read_bytes())
        selected.append([rd.array('PointData',name).ravel()[free] for name in ['Displacement','Velocity','Acceleration']])
    report['linear_limit_errors']=report.pop('errors')
    report['errors']={name+'_relative_l2':float(np.linalg.norm(np.array([x[i] for x in selected])-ref)/np.linalg.norm(ref)) for i,(name,ref) in enumerate(zip(['displacement','velocity','acceleration'],references))}
    report['nonlinear_reference']=metadata;report['auditor_sha256']=sha(Path(__file__).read_bytes())
    return report
