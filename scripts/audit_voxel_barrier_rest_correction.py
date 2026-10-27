#!/usr/bin/env python3
"""Independent reconstruction of internal-barrier channel results."""
import json
from pathlib import Path
import numpy as np
DIRECTIONS=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]],dtype=np.int32)
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype=np.float32).astype(np.float64)

def reference(y,t):
    odd=np.arange(1,200,2,dtype=float)
    decay=np.exp(-0.1*np.pi**2*odd**2*t)
    steady=0.001/(2*0.1)*y*(1-y)
    return steady-4*0.001/(0.1*np.pi**3)*(np.sin(np.pi*np.outer(y,odd))@(decay/odd**3))

def mean_reference(t):
    odd=np.arange(1,200,2,dtype=float)
    return 0.001/(12*0.1)-8*0.001/(0.1*np.pi**4)*np.sum(np.exp(-0.1*np.pi**2*odd**2*t)/odd**4)

def audit(path):
    path=Path(path);r=json.loads((path/'report.json').read_text());n=r['n'];ny=2*n;cells=4*ny*4
    assert r['dimensions']==[4,ny,4] and r['steps']==12*n*n*r['divisor'] and r['physical_time_s']==12.
    assert all(x==0 for x in r['transfers_kg']) and all(x==0 for x in r['wall_link_counts'])
    flags=np.fromfile(path/'barriers.u32',dtype='<u4');assert len(flags)==cells
    expected=np.zeros((4,ny,4),dtype=np.uint32)
    for y in range(ny):
        for q,d in enumerate(DIRECTIONS):
            dest=(y+int(d[1]))%ny
            if y//n!=dest//n:expected[:,y,:]|=np.uint32(1<<q)
    assert np.array_equal(flags,expected.ravel())
    init=np.fromfile(path/'initial.f32',dtype='<f4').reshape(cells,19)
    final=np.fromfile(path/'final.f32',dtype='<f4').reshape(cells,19).astype(np.float64)
    data=np.fromfile(path/'fields.f64',dtype='<f8').reshape(cells,4)
    assert np.all(np.isfinite(init)) and np.all(np.isfinite(final)) and np.all(np.isfinite(data))
    distributions=final+W;rho=distributions.sum(axis=1);momentum=distributions@DIRECTIONS
    u=momentum/rho[:,None]
    lattice_acc=np.float32(r['acceleration_m_s2']*r['timestep_s']**2/r['spacing_m'])
    initial_f=init.astype(np.float64)+W; initial_rho=initial_f.sum(axis=1)
    initial_u=(initial_f@DIRECTIONS)/initial_rho[:,None];initial_u[:,0]+=float(lattice_acc)*.5
    initial_u*=r['spacing_m']/r['timestep_s']
    initial_velocity_error=float(np.max(np.abs(initial_u)))
    initial_density_error=float(np.max(np.abs(initial_rho-1)))
    u[:,0]+=float(lattice_acc)*.5;u*=r['spacing_m']/r['timestep_s']
    reconstructed=np.column_stack([u,rho*r['density_kg_m3']])
    err=float(np.max(np.abs(reconstructed-data)));assert err<1e-12,err
    mass0=float(np.sum(init.astype(np.float64)+W));mass=float(np.sum(rho));
    assert abs(mass-r['diagnostics']['final_mass_lattice'])<1e-8
    assert abs(mass0-r['diagnostics']['initial_mass_lattice'])<1e-8
    mass_drift=abs(mass/mass0-1)
    assert r['commit_passed']==(mass_drift<=1e-4 and r['diagnostics']['maximum_mach']<=0.15)
    field=data.reshape(4,ny,4,4);y=(np.arange(n)+.5)/n;ref=reference(y,12.)
    ref=ref*(r['acceleration_m_s2']/0.001)
    ux=field[:,:n,:,0];refgrid=np.broadcast_to(ref[None,:,None],ux.shape)
    l2=float(np.linalg.norm(ux-refgrid)/np.linalg.norm(refgrid))
    mean=float(np.mean(ux));analytical_mean=float(mean_reference(12.)*(r['acceleration_m_s2']/0.001));flow_error=abs(mean/analytical_mean-1.)
    transverse=float(np.max(np.abs(field[:,:,:,1:3])));symmetry=float(np.max(np.abs(field[:,:n,:,0]-field[:,n:,:,0])))
    assert abs(reference(np.array([0.,1.]),12.)).max()<1e-15
    return {'n':n,'divisor':r['divisor'],'backend':r['backend'],'profile_relative_l2':l2,'flow_relative_error':flow_error,'mass_drift':mass_drift,'max_transverse_m_s':transverse,'layer_symmetry_m_s':symmetry,'maximum_field_reconstruction_error':err,'initial_velocity_error_m_s':initial_velocity_error,'initial_relative_density_error':initial_density_error,'profile_reference_norm':float(np.linalg.norm(refgrid)),'mean_reference_m_s':analytical_mean,'profile_m_s':ux.mean(axis=(0,2)).tolist(),'report':r}
