#!/usr/bin/env python3
"""Independent scalar Poisson control for the FDA inlet's rasterized walls."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import numpy as np

R=.006; Q=5.20624e-6; RHO=1056.; MU=.0035
PEAK=2*Q/(math.pi*R*R)
ACC=8*MU*Q/(RHO*math.pi*R**4)

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path,n):
    report=json.loads((path/'run.json').read_text());h=4*R/n
    if report['width']!=n or report['radius_m']!=R or report['status']!='completed' or abs(report['spacing_m']-h)>1e-14 or report['nominal_flow_m3_s']!=Q: raise ValueError('unexpected run')
    grid={}
    with (path/'profile.csv').open(newline='') as f:
        r=csv.DictReader(f)
        if r.fieldnames!=['y_m','z_m','velocity_x_m_s']: raise ValueError('invalid header')
        for row in r:
            y,z,v=map(float,(row['y_m'],row['z_m'],row['velocity_x_m_s']))
            if not all(math.isfinite(t) for t in (y,z,v)):raise ValueError('nonfinite field')
            i,j=round((y+2*R)/h-.5),round((z+2*R)/h-.5)
            if not 0<=i<n or not 0<=j<n or abs(y-((i+.5)*h-2*R))>1e-12 or abs(z-((j+.5)*h-2*R))>1e-12 or (i,j) in grid:raise ValueError('bad coordinates')
            grid[i,j]=v
    mask={(i,j) for i in range(n) for j in range(n) if ((i+.5)*h-2*R)**2+((j+.5)*h-2*R)**2<R*R}
    if set(grid)!=mask:raise ValueError('unexpected mask')
    flow=sum(grid.values())*h*h
    if abs(flow-report['model_flow_m3_s'])>1e-12*Q:raise ValueError('field flow mismatch')
    return report,grid,h

def solve(mask,h):
    points=sorted(mask); lookup={x:i for i,x in enumerate(points)}; n=len(points)
    matrix=np.zeros((n,n)); rhs=np.full(n,ACC*RHO*h*h/MU)
    boundary=0
    for i,(y,z) in enumerate(points):
        matrix[i,i]=4.
        for neighbor in ((y-1,z),(y+1,z),(y,z-1),(y,z+1)):
            if neighbor in lookup:matrix[i,lookup[neighbor]]=-1.
            else:matrix[i,i]+=1.;boundary+=1
    solution=np.linalg.solve(matrix,rhs)
    residual=np.max(np.abs(matrix@solution-rhs))/np.max(np.abs(rhs))
    if not np.all(np.isfinite(solution)) or np.min(solution)<=0 or not boundary or residual>1e-10:raise ValueError('invalid independent Poisson solve')
    return solution,residual,boundary

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('n32','n48','n64','n32_long','n48_long','n64_long','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    if a.output.exists():raise ValueError('output exists')
    results={}
    for n,short,long in [(32,a.n32,a.n32_long),(48,a.n48,a.n48_long),(64,a.n64,a.n64_long)]:
        r,g,h=read(short,n);r2,g2,h2=read(long,n)
        if set(g)!=set(g2) or h!=h2:raise ValueError('grid mismatch')
        pts=sorted(g);analytic=[PEAK*(1-(((i+.5)*h-2*R)**2+((j+.5)*h-2*R)**2)/(R*R)) for i,j in pts]
        u,res,links=solve(set(g),h)
        def err(q):return (q/Q-1)*100
        voxel=np.array([g[point] for point in pts]); voxel_long=np.array([g2[point] for point in pts])
        diff_short=float(np.sqrt(np.mean((voxel-u)**2)));diff_long=float(np.sqrt(np.mean((voxel_long-u)**2)))
        results[str(n)]={'nodes':len(g),'voxel_vs_poisson_short_rmse_m_s':diff_short,'voxel_vs_poisson_long_rmse_m_s':diff_long,'area_error_percent':(len(g)*h*h/(math.pi*R*R)-1)*100,'analytic_initial_midpoint_flow_error_percent':err(sum(analytic)*h*h),'halfway_wall_poisson_flow_error_percent':err(float(u.sum())*h*h),'poisson_relative_residual':res,'boundary_links':links,'voxel_short_flow_error_percent':err(r['model_flow_m3_s']),'voxel_long_flow_error_percent':err(r2['model_flow_m3_s']),'short_duration_s':r['time_step_s']*r['total_steps'],'long_duration_s':r2['time_step_s']*r2['total_steps'],'short_run_sha256':sha(short/'run.json'),'short_field_sha256':sha(short/'profile.csv'),'long_run_sha256':sha(long/'run.json'),'long_field_sha256':sha(long/'profile.csv')}
    out={'status':'computed','scope':'post-hoc five-point scalar Poisson model of raster wall; not exact D3Q19 wall or clinical validation','results':results}
    a.output.write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':main()
