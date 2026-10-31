#!/usr/bin/env python3
"""Assemble full uncondensed MINI equations via independent factorial moments."""
import json,math,sys
from pathlib import Path
import numpy as np

def moment(exponents):
    return 6*math.prod(math.factorial(int(e)) for e in exponents)/math.factorial(3+sum(exponents))
def audit(d, second=False):
    assert d['schema']=='tetra-stokes-mini-manufactured-v1';points=np.array(d['vertices']);cells=np.array(d['cells'],dtype=int);n=len(points);nc=len(cells);size=4*n+3*nc
    a=np.zeros((size,size));b=np.zeros(size);rho=d['rho'];mu=d['mu'];dt=d['dt'];f=np.array(d['body_force']);old=np.array(d['velocity'] if second else d['initial_velocity']);old_bubbles=np.array(d['bubble_velocity']) if second else np.zeros((nc,3));ub=np.array(d['second_bubble_velocity'] if second else d['bubble_velocity']);u=np.array(d['second_velocity'] if second else d['velocity']);diagnostics=d['second_diagnostics'] if second else d['diagnostics'];weak=np.zeros(n);maxbound=0.
    one=np.ones(4,dtype=int);bubble_int=256*moment(one);bubble_mass_p1=256*moment(one+np.array([1,0,0,0]));bubble_mass=256**2*moment(one*2)
    for ci,ids in enumerate(cells):
        xyz=points[ids];mat=np.column_stack((np.ones(4),xyz));volume=abs(np.linalg.det(mat))/6;g=np.linalg.inv(mat)[1:,:].T;mass=volume*(np.ones((4,4))+np.eye(4))/20;stiff=mu*volume*g@g.T;gradbubble=0.
        for i in range(4):
            for j in range(4):
                exponents=2*one-np.eye(4,dtype=int)[i]-np.eye(4,dtype=int)[j];gradbubble+=256**2*moment(exponents)*np.dot(g[i],g[j])
        bb=4*n+3*ci;diagonal=rho*bubble_mass*volume/dt+mu*gradbubble*volume;coupling=rho*bubble_mass_p1*volume/dt
        for i,I in enumerate(ids):
            for j,J in enumerate(ids):
                for k in range(3):
                    a[3*I+k,3*J+k]+=rho*mass[i,j]/dt+stiff[i,j];a[3*I+k,3*n+J]-=volume*g[i,k]/4;a[3*n+I,3*J+k]+=volume*g[j,k]/4
                    b[3*I+k]+=mass[i,j]*(rho*old[J,k]/dt+f[J,k])
            for k in range(3):
                a[3*I+k,bb+k]+=coupling;a[bb+k,3*I+k]+=coupling;b[3*I+k]+=coupling*old_bubbles[ci,k]
                a[3*n+I,bb+k]-=bubble_int*volume*g[i,k];a[bb+k,3*n+I]+=bubble_int*volume*g[i,k]
                b[bb+k]+=bubble_mass_p1*volume*(rho*old[I,k]/dt+f[I,k])+rho*bubble_mass*volume*old_bubbles[ci,k]/(4*dt)
                a[bb+k,bb+k]+=diagonal/4
        div=float(np.sum(u[ids]*g));bound=abs(div)+256/27*sum(abs(np.dot(ub[ci],g[i])) for i in range(4));maxbound=max(maxbound,bound)
        for i,I in enumerate(ids):weak[I]+=volume*(div/4-bubble_int*np.dot(ub[ci],g[i]))
    fixed=[(3*i+k,d['boundary_velocity'][j][k]) for j,i in enumerate(d['boundary_vertices']) for k in range(3)]+[(3*n+d['gauge'],0.)]
    for i,value in fixed:
        b-=a[:,i]*value;a[:,i]=0.;a[i,:]=0.;a[i,i]=1.;b[i]=value
    scale=np.max(abs(a),axis=1);assert np.all(scale>0);a/=scale[:,None];b/=scale;solution=np.linalg.solve(a,b);actual=np.r_[u.reshape(-1),np.array(d['second_pressure'] if second else d['pressure']),ub.reshape(-1)];diff=float(np.max(abs(solution-actual)));exact_u=np.array(d['exact_velocity']);exact_p=np.array(d['exact_pressure']);pressure=np.array(d['second_pressure'] if second else d['pressure']);
    assert abs(maxbound-diagnostics['maximum_cell_divergence'])<1e-8 and abs(np.max(abs(weak))-diagnostics['maximum_weak_divergence'])<1e-10
    result={'n':d['n'],'uncondensed_dofs':size,'solution_difference':diff,'maximum_weak_divergence_m3_s':float(np.max(abs(weak))),'maximum_cell_divergence_bound_per_s':maxbound,'algebraic_residual':diagnostics['algebraic_residual']}
    if not second:result.update(velocity_error=float(np.linalg.norm(u-exact_u)/np.linalg.norm(exact_u)),pressure_error=float(np.linalg.norm(pressure-exact_p)/np.linalg.norm(exact_p)))
    return result
def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);cases=[audit(json.loads((root/f'case-{n}.json').read_text())) for n in (2,3,4)]
    checks={'independent_solution':all(c['solution_difference']<=1e-8 for c in cases),'weak_divergence':all(c['maximum_weak_divergence_m3_s']<=1e-10 for c in cases),'velocity_refines':all(a['velocity_error']>b['velocity_error'] for a,b in zip(cases,cases[1:])),'pressure_refines':all(a['pressure_error']>b['pressure_error'] for a,b in zip(cases,cases[1:])),'fine_velocity':cases[-1]['velocity_error']<=.30,'fine_pressure':cases[-1]['pressure_error']<=.50,'algebraic_residual':all(c['algebraic_residual']<=1e-10 for c in cases)}
    second=audit(json.loads((root/'case-2.json').read_text()),True);checks['second_uncondensed_solution']=second['solution_difference']<=1e-8;checks['second_weak_divergence']=second['maximum_weak_divergence_m3_s']<=1e-10
    old=json.loads((root/'previous-case-2.json').read_text());control=json.loads((root/'control-2.json').read_text());checks['equal_order_control_exact']=old==control
    result={'schema':'tetra-stokes-mini-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'cases':cases,'second_step_audit':second,'limitations':'One previously observed synthetic step, dense full-system audit; no convection, traction outlets, moving mesh, anatomy or clinical validation.'}
    with out.open('x') as file:json.dump(result,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
