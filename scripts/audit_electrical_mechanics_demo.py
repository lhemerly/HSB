"""Independent numeric audit for the synthetic electrical-to-static-mechanics demo."""
import csv, json, sys, xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
if len(sys.argv) != 4 or not __debug__:
    raise SystemExit('Usage: python3 audit_electrical_mechanics_demo.py SOURCE.vtu ELECTRICAL_RUN MECHANICS_RUN (do not use -O)')
source, electrical_run, mechanics_run = map(Path, sys.argv[1:])
base = str(mechanics_run) + '/'
electrical = electrical_run / 'activation.csv'
def array(el,typ=float): return np.fromstring(el.text,sep=' ',dtype=typ)
root=ET.parse(source).getroot().find('./UnstructuredGrid/Piece')
x=array(root.find('./Points/DataArray')).reshape(-1,3)
cells=array(root.find('./Cells/DataArray[@Name="connectivity"]'),int).reshape(-1,4)
with open(base+'displacement.csv',newline='') as f:
    rows=list(csv.DictReader(f))
u=np.array([[float(r[k]) for k in ('ux_m','uy_m','uz_m')] for r in rows])
with open(base+'tension.csv',newline='') as f: t=np.array([float(r['active_tension_pa']) for r in csv.DictReader(f)])
with open(electrical,newline='') as f: a=np.array([float(r['activation_s']) if r['activation_s'] else np.nan for r in csv.DictReader(f)])
cfg=json.load(open(base+'config.json')); receipt=json.load(open(base+'run.json'))
dt=cfg['sample_time_s']-a[cells]
expected=np.where((dt>=0)&(dt<cfg['pulse_duration_s']),cfg['peak_tension_pa']*np.sin(np.pi*dt/cfg['pulse_duration_s'])**2,0).sum(axis=1)/4
assert np.allclose(t,expected,rtol=1e-13,atol=1e-13)
B=np.transpose(x[cells[:,1:]]-x[cells[:,0,None]],(0,2,1)); inv=np.linalg.inv(B)
F=np.eye(3)+np.einsum('nij,njk->nik',np.transpose(u[cells[:,1:]]-u[cells[:,0,None]],(0,2,1)),inv)
J=np.linalg.det(F); Q=np.transpose(np.linalg.inv(F),(0,2,1)); I=(F*F).sum(axis=(1,2))
E=cfg['young_modulus_pa']; nu=cfg['poisson_ratio']; mu=E/(2*(1+nu)); bulk=E/(3*(1-2*nu))
P=mu*J[:,None,None]**(-2/3)*(F-Q*(I/3)[:,None,None])+bulk*(J-1)[:,None,None]*Q
f=np.array(cfg['fiber']); P+=t[:,None,None]*np.einsum('ni,j->nij',np.einsum('nij,j->ni',F,f),f)
grad=np.concatenate((-inv.sum(axis=1)[:,None,:],inv),axis=1)
forces=np.abs(np.linalg.det(B))[:,None,None]/6*np.einsum('nij,naj->nai',P,grad)
assembled=np.zeros_like(x)
for j in range(4): np.add.at(assembled,cells[:,j],forces[:,j])
fixed=np.logical_and(x>=cfg['clamp_box_min_m'],x<=cfg['clamp_box_max_m']).all(axis=1)
res=np.linalg.norm(assembled[~fixed]); assert res<=receipt['residual_tolerance_n']*1.01,(res,receipt['residual_tolerance_n'])
out=ET.parse(base+'mechanics.vtu').getroot().find('./UnstructuredGrid/Piece')
assert np.array_equal(array(out.find('./Points/DataArray')).reshape(-1,3),x)
assert np.array_equal(array(out.find('./Cells/DataArray[@Name="connectivity"]'),int).reshape(-1,4),cells)
assert np.array_equal(array(out.find('./PointData/DataArray[@Name="displacement_m"]')).reshape(-1,3),u)
assert np.array_equal(array(out.find('./CellData/DataArray[@Name="active_tension_pa"]')),t)
print('independent assembly residual N:',res,'target N:',receipt['residual_tolerance_n'],'minimum J:',J.min(),'max displacement m:',np.linalg.norm(u,axis=1).max())
