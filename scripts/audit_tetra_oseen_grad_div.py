#!/usr/bin/env python3
"""Assemble full uncondensed MINI equations via independent factorial moments."""
import json,math,sys
from pathlib import Path
import numpy as np
import audit_tetra_oseen_volume as volume_audit

def moment(exponents):
    return 6*math.prod(math.factorial(int(e)) for e in exponents)/math.factorial(3+sum(exponents))
def quadrature():
    x,w=np.polynomial.legendre.leggauss(8);x=(x+1)/2;w=w/2
    a,b,c=np.meshgrid(x,x,x,indexing='ij');wa,wb,wc=np.meshgrid(w,w,w,indexing='ij')
    lam=np.stack(((1-a)*(1-b)*(1-c),a,(1-a)*b,(1-a)*(1-b)*c),axis=-1).reshape(-1,4)
    weight=(wa*wb*wc*(1-a)**2*(1-b)).reshape(-1)
    phi=np.column_stack((lam,256*np.prod(lam,axis=1)))
    return lam,weight,phi
LAM,W,PHI=quadrature()
def audit(d, second=False):
    assert d['schema']=='tetra-oseen-grad-div-v1';points=np.array(d['vertices']);cells=np.array(d['cells'],dtype=int);n=len(points);nc=len(cells);size=4*n+3*nc
    x,y,z=points.T;pi=np.pi;base=np.column_stack((np.sin(pi*x)*np.cos(pi*y)*np.sin(pi*z),-np.cos(pi*x)*np.sin(pi*y)*np.sin(pi*z),np.zeros(n)))
    exact_force=np.array([0.4,-0.2,0.1])+2*((.11-.1)/.1*base+.1*.11*np.column_stack((pi*np.sin(pi*x)*np.cos(pi*x)*np.sin(pi*z)**2,pi*np.sin(pi*y)*np.cos(pi*y)*np.sin(pi*z)**2,np.zeros(n))))+.3*3*pi*pi*.11*base
    assert np.max(abs(np.array(d['initial_velocity'])-.1*base))<1e-13 and np.max(abs(np.array(d['exact_velocity'])-.11*base))<1e-13 and np.max(abs(np.array(d['body_force'])-exact_force))<1e-12
    a=np.zeros((size,size));b=np.zeros(size);rho=d['rho'];mu=d['mu'];dt=d['dt'];f=np.array(d['body_force']);old=np.array(d['velocity'] if second else d['initial_velocity']);old_bubbles=np.array(d['bubble_velocity']) if second else np.zeros((nc,3));ub=np.array(d['second_bubble_velocity'] if second else d['bubble_velocity']);u=np.array(d['second_velocity'] if second else d['velocity']);diagnostics=d['second_diagnostics'] if second else d['diagnostics'];weak=np.zeros(n);maxbound=0.
    one=np.ones(4,dtype=int);bubble_int=256*moment(one);bubble_mass_p1=256*moment(one+np.array([1,0,0,0]));bubble_mass=256**2*moment(one*2)
    for ci,ids in enumerate(cells):
        xyz=points[ids];mat=np.column_stack((np.ones(4),xyz));volume=abs(np.linalg.det(mat))/6;g=np.linalg.inv(mat)[1:,:].T;mass=volume*(np.ones((4,4))+np.eye(4))/20;stiff=mu*volume*g@g.T;gradbubble=0.
        for i in range(4):
            for j in range(4):
                exponents=2*one-np.eye(4,dtype=int)[i]-np.eye(4,dtype=int)[j];gradbubble+=256**2*moment(exponents)*np.dot(g[i],g[j])
        old_coeff=np.vstack((old[ids],old_bubbles[ci]));adv=PHI@old_coeff
        prod=np.prod(LAM,axis=1);gb=256*(prod[:,None]/LAM)@g
        convection=np.empty((5,5))
        for j in range(5):
            derivative=gb if j==4 else np.broadcast_to(g[j],adv.shape)
            convection[:,j]=rho*volume*6*(PHI.T@(W*np.sum(adv*derivative,axis=1)))
        derivatives=np.empty((len(W),5,3));derivatives[:,:4,:]=g[None,:,:];derivatives[:,4,:]=gb
        grad_div=d['grad_div_pa_s']*volume*6*np.einsum('q,qik,qjl->ikjl',W,derivatives,derivatives)
        for i in range(5):
            for k in range(3):
                ri=4*n+3*ci+k if i==4 else 3*ids[i]+k
                for j in range(5):
                    for l in range(3):
                        cj=4*n+3*ci+l if j==4 else 3*ids[j]+l
                        a[ri,cj]+=grad_div[i,k,j,l]
        for i in range(5):
            for j in range(5):
                for k in range(3):
                    ri=4*n+3*ci+k if i==4 else 3*ids[i]+k
                    cj=4*n+3*ci+k if j==4 else 3*ids[j]+k
                    a[ri,cj]+=convection[i,j]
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
    oldmini=json.loads((root/'previous-mini-2.json').read_text());controlmini=json.loads((root/'control-mini-2.json').read_text());checks['mini_control_exact']=oldmini==controlmini
    oldoseen=json.loads((root/'previous-oseen-2.json').read_text());controloseen=json.loads((root/'control-oseen-2.json').read_text());checks['oseen_control_exact']=oldoseen==controloseen
    volume=[]
    for n in (2,3,4):
        d=json.loads((root/f'case-{n}.json').read_text());a=volume_audit.calc(d,8);b=volume_audit.calc(d,12);volume.append({'n':n,'order8':a,'order12':b,'difference':max(abs(a[k]-b[k]) for k in a)})
    checks['volume_quadrature']=all(v['difference']<=1e-8 for v in volume)
    checks['volume_velocity_refines']=all(a['order12']['velocity_volume_relative']>b['order12']['velocity_volume_relative'] for a,b in zip(volume,volume[1:]))
    checks['volume_pressure_refines']=all(a['order12']['pressure_volume_relative']>b['order12']['pressure_volume_relative'] for a,b in zip(volume,volume[1:]))
    checks['volume_fine_velocity']=volume[-1]['order12']['velocity_volume_relative']<=.30;checks['volume_fine_pressure']=volume[-1]['order12']['pressure_volume_relative']<=.50;checks['volume_fine_divergence']=volume[-1]['order12']['divergence_l2_per_s']<=.10
    result={'schema':'tetra-oseen-grad-div-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'cases':cases,'volume':volume,'second_step_audit':second,'limitations':'One manufactured Oseen step, uncondensed quadrature audit; no implicit nonlinear solve, traction outlets, moving mesh, anatomy or clinical validation.'}
    with out.open('x') as file:json.dump(result,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
