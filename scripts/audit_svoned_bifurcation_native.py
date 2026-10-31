#!/usr/bin/env python3
"""Audit exact upstream aortic-bifurcation system-test execution."""
import bisect,hashlib,json,math,re,sys
from pathlib import Path
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
INPUT_HASH='1474ef28a4932b2d243b150bb0411d264bc365447747c7406a27028fb6029048'
EXPECTED=[('pressure',0,0,'mean',123878.022943),('pressure',0,0,'max',168182.372624),('pressure',0,0,'min',89237.6441223),('pressure',1,-1,'mean',123855.677783),('pressure',1,-1,'max',171598.373528),('pressure',1,-1,'min',87624.0897929),('pressure',2,-1,'mean',123855.677783),('pressure',2,-1,'max',171598.373528),('pressure',2,-1,'min',87624.0897929),('flow',0,0,'mean',7.557147487534),('flow',1,-1,'mean',3.839024865141),('flow',1,-1,'max',24.0553490482),('flow',1,-1,'min',-3.35029015773)]
def table(input_path):
    text=input_path.read_text();body=text.split('DATATABLE PULS_FLOW LIST',1)[1].split('ENDDATATABLE',1)[0];pairs=[tuple(map(float,l.split())) for l in body.splitlines() if l.strip()];
    if len(pairs)!=256 or pairs[0][0]!=0 or abs(pairs[-1][0]-1.087)>1e-12 or any(a[0]>=b[0] for a,b in zip(pairs,pairs[1:])):raise ValueError('invalid waveform')
    return pairs
def wave(pairs,t):
    t=t%pairs[-1][0];i=bisect.bisect_right([x[0] for x in pairs],t);i=max(1,min(i,len(pairs)-1));a,b=pairs[i-1],pairs[i];return a[1]+(b[1]-a[1])*(t-a[0])/(b[0]-a[0])
def main(source,d,out):
    if sha(source)!=INPUT_HASH:raise ValueError('upstream input digest mismatch')
    pulse=table(source);log=(d/'oned.log').read_text();files={};hashes={}
    for seg in range(3):
        for field in ('pressure','flow','area'):
            p=d/f'results_bifurcation_RCR_seg{seg}_{field}.dat';rows=[[float(x) for x in line.split()] for line in p.read_text().splitlines()]
            if len(rows)!=11 or any(len(row)!=201 or not all(math.isfinite(x) for x in row) for row in rows):raise ValueError('invalid native fields')
            if field=='area' and any(x<=0 for row in rows for x in row):raise ValueError('nonpositive native area')
            files[field,seg]=rows;hashes[p.name]=sha(p)
    native={};checks={}
    for field,seg,node,op,expected in EXPECTED:
        row=files[field,seg][node][101:201];actual={'mean':lambda:sum(row)/len(row),'max':lambda:max(row),'min':lambda:min(row)}[op]();key=f'{field}-{seg}-{node}-{op}';native[key]={'actual':actual,'expected':expected,'absolute_error':abs(actual-expected)};checks[key]=abs(actual-expected)<=max(1e-8,abs(expected)*1e-7)
    inlet=max(abs(files['flow',0][0][i]-wave(pulse,i*.01087)) for i in range(1,201));junction=max(abs(files['flow',0][-1][i]-files['flow',1][0][i]-files['flow',2][0][i]) for i in range(201));symp=max(abs(a-b) for row1,row2 in zip(files['pressure',1],files['pressure',2]) for a,b in zip(row1,row2));symq=max(abs(a-b) for row1,row2 in zip(files['flow',1],files['flow',2]) for a,b in zip(row1,row2));steps=re.findall(r'Time\s*=\s*([0-9.eE+-]+)',log)
    warnings=[line.strip() for line in log.splitlines() if re.search(r'\b(?:nan|failed|not converg|diverg|warning)\b',line,re.I)]
    checks.update({'inlet':inlet<1e-4,'junction_flow':junction<1e-4,'symmetric_pressure':symp<1e-3,'symmetric_flow':symq<1e-5,'initial':abs(files['pressure',0][0][0]-100000)<1e-6 and abs(files['flow',0][0][0])<1e-12 and abs(files['area',0][0][0]-2.32352192659501)<1e-9,'complete':len(steps)==2000 and abs(float(steps[-1])-2.174)<1e-8 and 'Completed!' in log,'no_warnings':not warnings})
    r={'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'upstream_assertions':native,'inlet_max_error_cm3_s':inlet,'junction_max_error_cm3_s':junction,'symmetry_pressure_dyn_cm2':symp,'symmetry_flow_cm3_s':symq,'warnings':warnings,'waveform_points':len(pulse),'time_steps':len(steps),'source_sha256':sha(source),'native_files_sha256':hashes,'log_sha256':sha(d/'oned.log'),'limitations':'Upstream published-model-inspired example, not patient or clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','checks','inlet_max_error_cm3_s','junction_max_error_cm3_s','symmetry_pressure_dyn_cm2','symmetry_flow_cm3_s','warnings')}))
    if r['status']!='qualified':raise SystemExit('native baseline failed qualification')
if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: audit_svoned_bifurcation_native.py UPSTREAM_INPUT NATIVE_DIR NEW_REPORT')
    main(*map(Path,sys.argv[1:]))
