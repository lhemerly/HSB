#!/usr/bin/env python3
"""Compare FDA PIV inlet profiles with idealized periodic tube simulation output."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile

ARCHIVE_SHA='c33d8d604c072edd0298890274e9b8d625bb39281e2b691c51dac639aaf95d58'
CODES={'243','297','468','763','999'}
R=.006
Q=5.20624e-6
PEAK=2*Q/(math.pi*R*R)

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def profiles(path):
    if sha(path)!=ARCHIVE_SHA: raise ValueError('FDA archive digest mismatch')
    result={}
    with ZipFile(path) as z:
        entries=[x for x in z.infolist() if x.filename.endswith('.txt')]
        if len(entries)!=5 or any(x.file_size>200000 for x in entries): raise ValueError('unexpected archive members')
        for e in entries:
            lines=z.read(e).decode('ascii').splitlines()
            code=[x.split()[1] for x in lines if x.startswith('dataset-code ')]
            if len(code)!=1 or code[0] not in CODES or code[0] in result: raise ValueError('unexpected dataset code')
            for key,value in [('fluid-density',1056.),('fluid-viscosity',.0035),('fluid-volumetric-flow-rate',Q)]:
                vals=[float(x.split()[1]) for x in lines if x.startswith(key+' ')]
                if vals!=[value]: raise ValueError('unexpected physical metadata')
            key='plot-profile-axial-velocity-at-z -0.08800 0'
            if lines.count(key)!=1: raise ValueError('missing or duplicate profile')
            start=lines.index(key); count=int(lines[start+1]); data=[]
            if not 1<=count<=1000: raise ValueError('profile count')
            for line in lines[start+2:start+2+count]:
                r,v=map(float,line.split())
                if not math.isfinite(r) or not math.isfinite(v): raise ValueError('invalid measurement')
                if abs(r)<=.0045: data.append((r,v))
            ascending=all(b[0]>a[0] for a,b in zip(data,data[1:]))
            descending=all(b[0]<a[0] for a,b in zip(data,data[1:]))
            if len(data)<10 or not (ascending or descending): raise ValueError('invalid interior profile')
            result[code[0]]=data
    if set(result)!=CODES: raise ValueError('missing profiles')
    return result

def model(path,n):
    rec=json.loads((path/'run.json').read_text()); h=4*R/n
    if rec['status']!='completed' or rec['width']!=n or rec['relative_final_block_change']>.03 or rec['radius_m']!=R or rec['nominal_flow_m3_s']!=Q or abs(rec['spacing_m']-h)>1e-14 or any(x>.15 for x in rec['max_mach']) or any(x>.002 for x in rec['relative_mass_drift']):
        raise ValueError('run not admitted')
    grid={}
    with (path/'profile.csv').open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['y_m','z_m','velocity_x_m_s']: raise ValueError('unexpected profile header')
        for row in reader:
            y,z,v=map(float,(row['y_m'],row['z_m'],row['velocity_x_m_s']))
            if not all(math.isfinite(x) for x in (y,z,v)): raise ValueError('nonfinite simulated field')
            iy=round((y+2*R)/h-.5);iz=round((z+2*R)/h-.5)
            if not 0<=iy<n or not 0<=iz<n or abs(y-((iy+.5)*h-2*R))>1e-12 or abs(z-((iz+.5)*h-2*R))>1e-12 or (iy,iz) in grid: raise ValueError('invalid lattice coordinate')
            grid[iy,iz]=v
    expected={(i,j) for i in range(n) for j in range(n) if ((i+.5)*h-2*R)**2+((j+.5)*h-2*R)**2<R*R}
    if set(grid)!=expected: raise ValueError('voxel mask differs from intended cylinder')
    recovered=sum(grid.values())*h*h
    if abs(recovered-rec['model_flow_m3_s'])>1e-12*Q: raise ValueError('recorded flow does not match field')
    def sample(y):
        f=(y+2*R)/h-.5; lo=math.floor(f); w=f-lo; z=n//2-1
        try: return (1-w)*(grid[lo,z]+grid[lo,z+1])/2+w*(grid[lo+1,z]+grid[lo+1,z+1])/2
        except KeyError as e: raise ValueError('interpolation outside fluid cells') from e
    return rec,sample

def stats(errors): return {'count':len(errors),'rmse_m_s':math.sqrt(sum(x*x for x in errors)/len(errors)),'bias_m_s':sum(errors)/len(errors),'max_abs_m_s':max(abs(x) for x in errors)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('archive','n32','n48','output'):p.add_argument(name,type=Path)
    p.add_argument('--n64',type=Path)
    a=p.parse_args()
    if a.output.exists():raise ValueError('output exists')
    measurements=profiles(a.archive); results={}
    cases=[(32,a.n32),(48,a.n48)]
    if a.n64 is not None: cases.append((64,a.n64))
    for n,path in cases:
        rec,interpolate=model(path,n); comparison={}; analytic=[]
        for code,profile in sorted(measurements.items()):
            errors=[]
            for radius,observed in profile:
                prediction=interpolate(radius);errors.append(prediction-observed)
                analytic.append(prediction-PEAK*(1-(radius/R)**2))
            comparison[code]=stats(errors)
        results[str(n)]={'run_sha256':sha(path/'run.json'),'profile_sha256':sha(path/'profile.csv'),'relative_final_block_change':rec['relative_final_block_change'],'relative_nominal_flow_error':(rec['model_flow_m3_s']-Q)/Q,'model_vs_analytic':stats(analytic),'experimental_profiles':comparison}
    result={'status':'computed','scope':'idealized steady periodic straight inlet tube versus published profiles; not full nozzle, independent lab assignment, patient or clinical validation','measurement_archive_sha256':ARCHIVE_SHA,'unit_interpretation':'SI interpretation of metadata and profile values; raw file does not explicitly label each column; verify primary documentation before treating as validated','included_axial_station_m':-.088,'included_abs_radial_limit_m':.0045,'profile_codes_sorted':sorted(CODES),'grids':results}
    a.output.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
