#!/usr/bin/env python3
"""Post-hoc raster placement sensitivity for the idealized FDA inlet control."""
import argparse
import json
import math
from pathlib import Path
from audit_fda_inlet_voxel_wall import R,Q,solve

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);a=p.parse_args()
    if a.output.exists():raise ValueError('output exists')
    results={}
    for n in (32,48,64):
        h=4*R/n;rows=[]
        for sy,sz in ((0.,0.),(.25,0.),(.25,.25),(.5,.5)):
            mask={(i,j) for i in range(n) for j in range(n) if ((i+.5-n/2-sy)*h)**2+((j+.5-n/2-sz)*h)**2<R*R}
            values,residual,links=solve(mask,h)
            rows.append({'offset_cells':[sy,sz],'fluid_cells':len(mask),'area_error_percent':100*(len(mask)*h*h/(math.pi*R*R)-1),'poisson_flow_error_percent':100*(float(values.sum())*h*h/Q-1),'poisson_relative_residual':residual,'boundary_links':links})
        results[str(n)]=rows
    a.output.write_text(json.dumps({'status':'computed','scope':'post-hoc scalar Poisson sensitivity to lattice placement, not D3Q19 or clinical validation','results':results},indent=2)+'\n')

if __name__=='__main__':main()
