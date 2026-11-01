#!/usr/bin/env python3
"""Reintegrate the pinned CEPS-distributed rounded-rate BR77 equations with RK4."""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import types
from pathlib import Path

SOURCE='644c410783ca563ab31205d780e511aa368fe39f8fed8d24c356a08c7a804cb6'
REFERENCE='fa51582c9e574d0dc097d9aec1adddd85a0c57c821849011056ff1b5832ecee3'

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('source','reference','heart','output'): p.add_argument(n,type=Path)
    a=p.parse_args()
    if a.output.exists(): raise ValueError('output exists')
    if sha(a.source)!=SOURCE or sha(a.reference)!=REFERENCE: raise ValueError('upstream source or reference mismatch')
    spec=importlib.util.spec_from_file_location('ceps_br77_source',a.source)
    model=importlib.util.module_from_spec(spec); spec.loader.exec_module(model)
    source=a.source.read_text()
    begin=source.index('def computeRates('); end=source.index('def computeAlgebraic(',begin)
    prefix,body,suffix=source[:begin],source[begin:end],source[end:]
    replacements={'exp(-(states[0]-5.00000)*0.072)':'exp(-(states[0]-5.00000)/13.8900)','exp((states[0]+28.0000)*0.15)':'exp((states[0]+28.0000)/6.67000)','exp((states[0]+50.0000)*0.057)':'exp((states[0]+50.0000)/17.5000)'}
    for old,new in replacements.items():
        if body.count(old)!=1: raise ValueError('unexpected equation layout')
        body=body.replace(old,new)
    variant=types.ModuleType('ceps_exact_exponent_variant')
    exec(compile(prefix+body+suffix,'<three-exponent-control>','exec'),variant.__dict__)
    for module in (model,variant):
        for name,value in {'exp':math.exp,'log':math.log,'power':pow,'floor':math.floor,'greater_equal':lambda x,y:x>=y,'less_equal':lambda x,y:x<=y,'custom_piecewise':lambda x:x[1] if x[0] else x[3]}.items(): setattr(module,name,value)
    def integrate(module,steps):
        initial,constants=module.initConsts()
        constants[5],constants[6],constants[8],constants[9]=0.,1000.,1000.,1000.
        dt=.01/steps; state=list(initial); result=[]
        for i in range(1,50001):
            constants[7]=.5 if 1001<=i<=1100 else 0.
            for _ in range(steps):
                k1=module.computeRates(0.,state,constants)
                k2=module.computeRates(0.,[y+.5*dt*k for y,k in zip(state,k1)],constants)
                k3=module.computeRates(0.,[y+.5*dt*k for y,k in zip(state,k2)],constants)
                k4=module.computeRates(0.,[y+dt*k for y,k in zip(state,k3)],constants)
                state=[y+dt*(x+2*b+2*c+d)/6 for y,x,b,c,d in zip(state,k1,k2,k3,k4)]
            if not all(math.isfinite(y) for y in state): raise ValueError('nonfinite integration')
            result.append(state[0])
        return result
    coarse,fine,exact=integrate(model,2),integrate(model,4),integrate(variant,4)
    with a.reference.open() as f: ref=[line.split() for line in f]
    with a.heart.open(newline='') as f: heart=list(csv.DictReader(f))
    if len(ref)!=50000 or len(heart)!=50000: raise ValueError('unexpected count')
    refs=[]; hearts=[]
    for i,(row,h) in enumerate(zip(ref,heart),start=1):
        t,value=map(float,row)
        if abs(t-i*.01)>1e-8 or abs(float(h['time_ms'])-t)>1e-8 or not math.isfinite(value): raise ValueError('invalid sample')
        refs.append(value); hearts.append(float(h['fine_voltage_mv']))
    def compare(x,y):
        differences=[abs(a-b) for a,b in zip(x,y)]
        idx=max(range(len(differences)),key=differences.__getitem__)
        return {'max_abs_mv':differences[idx],'max_at_ms':(idx+1)*.01,'relative_l2':math.sqrt(sum((a-b)**2 for a,b in zip(x,y))/sum(a*a for a in x))}
    result={'status':'computed','scope':'CEPS-distributed equations integrated independently with RK4; no actual CEPS executable or tissue validation','ceps_source_sha256':SOURCE,'ceps_reference_sha256':REFERENCE,'heart_trajectory_sha256':sha(a.heart),'rk4_0.005_vs_0.0025':compare(coarse,fine),'rounded_rk4_vs_ceps_trace':compare(fine,refs),'heart_fine_vs_rounded_rk4':compare(hearts,fine),'heart_fine_vs_three_exponent_control_rk4':compare(hearts,exact),'rounded_vs_three_exponent_control_rk4':compare(fine,exact)}
    a.output.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__': main()
