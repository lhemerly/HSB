#!/usr/bin/env python3
"""Independent scalar reconstruction of the fixed synthetic three-port ledger."""
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

DIR = [(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
       (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
       (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)]
OPP = [0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
def f32(x): return struct.unpack('<f',struct.pack('<f',x))[0]
WEIGHT = [f32(1/3)] + [f32(1/18)]*6 + [f32(1/36)]*12
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read_values(path, fmt):
    data=path.read_bytes()
    if len(data)%4: raise ValueError('truncated '+str(path))
    return [x[0] for x in struct.iter_unpack(fmt,data)]
def at(x,y,z): return (z*6+y)*6+x

def geometry():
    fluid=set(); ports={}
    for z in range(1,4):
        for y in range(1,5):
            for x in range(1,5): fluid.add(at(x,y,z))
            for x,p in [(0,3),(5,7)]: fluid.add(at(x,y,z)); ports[at(x,y,z)]=p
        for x in range(1,5): fluid.add(at(x,0,z));ports[at(x,0,z)]=42
    return sorted(fluid),ports

def audit(case, mode):
    expected, ports=geometry(); indices=read_values(case/'indices.u32','<I')
    if indices != expected: raise ValueError('unexpected fluid index set '+mode)
    summary=json.loads((case/'summary.json').read_text())
    if summary['schema']!='sparse-multiscale-collision-v1' or summary['mode']!=mode or summary['clinical_validation'] or not summary['split_exact'] or len(summary['steps'])!=4:
        raise ValueError('summary '+mode)
    inverse={n:k for k,n in enumerate(indices)}; interior=[k for k,d in enumerate(indices) if d not in ports]
    states=[]
    for i in range(5):
        v=read_values(case/f'step-{i}.f32','<f')
        if len(v)!=len(indices)*19 or any(not math.isfinite(x) for x in v): raise ValueError('state shape/finite')
        states.append(v)
    mass_scale=1060.*0.0005**3; pressure_scale=1060.*(0.0005/(0.12/91.))**2/3.
    def mass(values):
        total=0.
        for k in interior:
            rho=0.
            for q,w in enumerate(WEIGHT):
                pop=values[k*19+q]+w
                if not math.isfinite(pop) or pop<=0: raise ValueError('nonpositive population')
                rho+=pop
            total+=rho
        return total*mass_scale
    masses=[mass(v) for v in states]; initial=masses[0];tol=1e-12*initial
    if abs(initial-summary['initial_interior_mass_kg'])>tol: raise ValueError('initial interior mass')
    collision_terms=[]; max_transfer=0.; max_collision=0.; max_pressure=0.; max_ledger=0.
    previous_circ=summary['initial_circulation_volume_m3']
    for step, record in enumerate(summary['steps']):
        old,new=states[step:step+2]; transfers={3:0.,7:0.,42:0.}; collision=0.
        for k in interior:
            dense=indices[k]; x=dense%6;y=dense//6%6;z=dense//36
            for q,(dx,dy,dz) in enumerate(DIR):
                neighbor=at((x-dx)%6,(y-dy)%6,(z-dz)%5)
                incoming=old[inverse[neighbor]*19+q] if neighbor in inverse else old[k*19+OPP[q]]
                collision+=new[k*19+q]-incoming
                if neighbor in ports:
                    outgoing=old[k*19+OPP[q]]
                    transfers[ports[neighbor]]+=(incoming+WEIGHT[q])-(outgoing+WEIGHT[OPP[q]])
        reconstructed={p:-v*mass_scale for p,v in transfers.items()}
        measured={p['id']:p['outward_mass_kg'] for p in record['port_mass_kg']}
        if set(measured)!=set(reconstructed):raise ValueError('port IDs')
        for port in reconstructed:
            err=abs(reconstructed[port]-measured[port]);max_transfer=max(max_transfer,err)
            if err>tol:raise ValueError('port transfer')
        collision*=mass_scale;err=abs(collision-record['collision_mass_kg']);max_collision=max(max_collision,err)
        if err>tol:raise ValueError('collision mass')
        collision_terms.append(abs(collision))
        targets={p['id']:p['value'] for p in record['pressure_pa']}
        if set(targets)!={3,7,42}:raise ValueError('pressure IDs')
        for dense, port in ports.items():
            k=inverse[dense];rho=sum(new[k*19+q]+WEIGHT[q] for q in range(19))
            err=abs((rho-1.)*pressure_scale-targets[port]);max_pressure=max(max_pressure,err)
            if err>1e-5:raise ValueError('boundary pressure')
        before=record['initial_circulation_volume_m3'];after=record['final_circulation_volume_m3']
        if abs(before-previous_circ)>1e-18:raise ValueError('circulation continuity')
        previous_circ=after
        source_residual=(after-before)-sum(reconstructed.values())/1060.
        ledger=masses[step+1]-masses[step]+1060.*(after-before)-collision
        max_ledger=max(max_ledger,abs(ledger-record['global_mass_residual_kg']))
        if abs(source_residual-record['circulation_source_residual_m3'])*1060.>tol or abs(ledger-record['global_mass_residual_kg'])>tol:
            raise ValueError('coupled accounting')
        if abs(ledger)/(masses[step]+1060.*before)>1e-9 or record['pressure_residual_pa']>1e-5 or record['probe_transfer_max_difference_kg']>1e-13:
            raise ValueError('solver checks')
        if record['network_steps']<=0 or record['network_attempts']<record['network_steps'] or abs(record['end_time_s']-(step+1)*0.12/91.)>1e-15:
            raise ValueError('network progress')
    ratio=sum(collision_terms)/initial
    if abs(ratio-summary['final_relative_collision_source'])>1e-12:raise ValueError('collision-source total')
    capped=summary['capped']
    if capped['status']=='passed':
        if ratio>1e-8:raise ValueError('capped accepted over budget')
    elif capped['status']=='failed':
        k=capped['completed_steps']
        if capped['cause']!='Numerical("sparse multiscale collision budget")' or not 0<=k<4 or sum(collision_terms[:k+1])/initial<=1e-8:
            raise ValueError('capped failure')
    else:raise ValueError('capped status')
    return {'mode':mode,'relative_absolute_collision':ratio,'capped':capped,'max_transfer_error_kg':max_transfer,'max_collision_error_kg':max_collision,'max_cap_pressure_error_pa':max_pressure,'max_ledger_error_kg':max_ledger,
            'input_sha256':{p.name:sha(p) for p in sorted(case.iterdir()) if p.is_file()}}

def main():
    if len(sys.argv)!=3:raise ValueError('usage: audit_sparse_multiscale_collision.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);a=audit(root/'legacy','legacy');b=audit(root/'corrected','corrected')
    for name in ['step-0.f32','indices.u32']:
        if sha(root/'legacy'/name)!=sha(root/'corrected'/name):raise ValueError('initial states differ')
    result={'schema':'sparse-multiscale-collision-audit-v1','status':'passed','legacy':a,'corrected':b,
            'limitations':'Synthetic development fixture, scalar ledger reconstruction only. 0D/1D volume histories are solver-reported, not independently integrated. No GPU, anatomical, physical-accuracy or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print('all saved synthetic population ledgers independently reconstructed')
if __name__=='__main__':main()
