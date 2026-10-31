#!/usr/bin/env python3
"""Compare a modified, explicitly initialized published four-chamber model."""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

from audit_svzerod_four_chamber_startup import CASE_SHA, MODULE_SHA, digest, first_states

CHAMBERS=('right_atrium','right_ventricle','left_atrium','left_ventricle')
VESSELS=('sys_artery','sys_vein','Rpul_artery','Lpul_artery','pul_vein1','pul_vein2')
VALVES=('tricuspid','mitral','aortic','pulmonary')
INLETS=(('pressure:aortic:sys_artery','flow:aortic:sys_artery'),
        ('pressure:J2:sys_vein','flow:J2:sys_vein'),
        ('pressure:J0:Rpul_artery','flow:J0:Rpul_artery'),
        ('pressure:J0:Lpul_artery','flow:J0:Lpul_artery'),
        ('pressure:J0a:pul_vein1','flow:J0a:pul_vein1'),
        ('pressure:J0b:pul_vein2','flow:J0b:pul_vein2'))
FLOW_STATES=('flow:sys_artery:J2','flow:sys_vein:J1','flow:Rpul_artery:J0a',
             'flow:Lpul_artery:J0b','flow:pul_vein1:J3','flow:pul_vein2:J3')


def parse_model(case):
    chambers={v['name']:v for v in case['chambers']};vessels={v['vessel_name']:v for v in case['vessels']}
    valves={v['name']:v for v in case['valves']};period=case['simulation_parameters']['cardiac_period']
    if set(chambers)!=set(CHAMBERS) or set(vessels)!=set(VESSELS)|{'pul_artery'} or set(valves)!=set(VALVES):
        raise ValueError('unexpected published topology')
    expected_junctions={
        'J0':('inlet_vessels',[1],'outlet_vessels',[2,3]),
        'J0a':('inlet_vessels',[2],'outlet_vessels',[6]),
        'J0b':('inlet_vessels',[3],'outlet_vessels',[8]),
        'J1':('inlet_blocks',['sys_vein'],'outlet_blocks',['right_atrium']),
        'J2':('inlet_vessels',[5],'outlet_vessels',[7]),
        'J3':('inlet_blocks',['pul_vein1','pul_vein2'],'outlet_blocks',['left_atrium'])}
    junctions={j['junction_name']:j for j in case['junctions']}
    if set(junctions)!=set(expected_junctions):raise ValueError('unexpected junction set')
    for name,(inlet,upstream,outlet,downstream) in expected_junctions.items():
        j=junctions[name]
        if j['junction_type']!='NORMAL_JUNCTION' or j.get(inlet)!=upstream or j.get(outlet)!=downstream:
            raise ValueError('unexpected junction connectivity: '+name)
    expected_ids={'pul_artery':1,'Rpul_artery':2,'Lpul_artery':3,'sys_artery':5,'pul_vein1':6,'sys_vein':7,'pul_vein2':8}
    if any(vessels[name]['vessel_id']!=identifier for name,identifier in expected_ids.items()):raise ValueError('unexpected vessel ids')
    data=[]
    for name in CHAMBERS:
        c=chambers[name];a=c['activation_function'];v=c['values']
        if c['type']!='LinearElastanceChamber' or a['type']!='piecewise_cosine' or abs(a['contract_start']+a['contract_duration']-a['relax_start'])>1e-12:
            raise ValueError('unsupported chamber law')
        data.append((v['Epass'],v['Epass']+v['Emax'],v['Vrest'],a['contract_start'],a['contract_duration'],a['relax_duration']))
    vd=[]
    for name in VESSELS:
        v=vessels[name]
        if v['zero_d_element_type']!='BloodVessel':raise ValueError('unsupported vessel')
        x=v['zero_d_element_values']
        if x.get('stenosis_coefficient',0.)!=0.:raise ValueError('unsupported vessel stenosis')
        vd.append((x['C'],x['R_poiseuille'],x['L']))
    pulmonary=vessels['pul_artery'];neutral=pulmonary['zero_d_element_values']
    if pulmonary['zero_d_element_type']!='BloodVessel' or any(neutral.get(k,0.)!=0 for k in ('C','R_poiseuille','L','stenosis_coefficient')):
        raise ValueError('pulmonary connector is not ideal')
    vv=[]
    valve_endpoints={'tricuspid':('right_atrium','right_ventricle'),
                     'mitral':('left_atrium','left_ventricle'),
                     'aortic':('left_ventricle','sys_artery'),
                     'pulmonary':('right_ventricle','pul_artery')}
    for name in VALVES:
        v=valves[name];p=v['params']
        if v['type']!='PiecewiseValve' or (p['upstream_block'],p['downstream_block'])!=valve_endpoints[name]:
            raise ValueError('unsupported valve or connection')
        vv.append((p['Rmin'],p['Rmax']))
    if any(not math.isfinite(x) for row in data+vd+vv for x in row) or not math.isfinite(period) or period<=0:
        raise ValueError('nonfinite parameter')
    return {'period':period,'chambers':data,'vessels':vd,'valves':vv}


def initial_state(model, startup):
    volumes=[startup['Vc:'+name] for name in CHAMBERS]
    for (c,r,_),(pressure,flow) in zip(model['vessels'],INLETS):
        volumes.append(c*(startup[pressure]-r*startup[flow]))
    flows=[startup[name] for name in FLOW_STATES]
    if any(not math.isfinite(v) or v<=0 for v in volumes) or any(not math.isfinite(q) for q in flows):
        raise ValueError('invalid reconstructed dynamic state')
    return volumes,flows


def chamber_pressure(t, volume, period, params):
    minimum,maximum,rest,start,contract,relax=params
    phase=t%period-start
    if 0<=phase<contract:activation=.5*(1-math.cos(math.pi*phase/contract))
    elif contract<=phase<contract+relax:activation=.5*(1+math.cos(math.pi*(phase-contract)/relax))
    else:activation=0.
    return (minimum+(maximum-minimum)*activation)*(volume-rest)


def fields(model,t,v,q):
    period=model['period'];vessel=model['vessels'];valve=model['valves']
    p=[chamber_pressure(t,v[i],period,model['chambers'][i]) for i in range(4)]
    p.extend(v[4+i]/vessel[i][0] for i in range(6))
    def valve_flow(delta,r):return delta/(r[0] if delta>=0 else r[1])
    tri=valve_flow(p[0]-p[1],valve[0]);mit=valve_flow(p[2]-p[3],valve[1])
    ao=valve_flow(p[3]-p[4],(valve[2][0]+vessel[0][1],valve[2][1]+vessel[0][1]))
    for g in (1/valve[3][0],1/valve[3][1]):
        pr=(g*p[1]+p[6]/vessel[2][1]+p[7]/vessel[3][1])/(g+1/vessel[2][1]+1/vessel[3][1])
        if (p[1]>=pr)==(g==1/valve[3][0]):break
    else:raise ValueError('pulmonary valve branch')
    pul=g*(p[1]-pr);rpin=(pr-p[6])/vessel[2][1];lpin=(pr-p[7])/vessel[3][1]
    paoin=p[4]+vessel[0][1]*ao;psvin=p[5]+vessel[1][1]*q[0]
    prpvin=p[8]+vessel[4][1]*q[2];plpvin=p[9]+vessel[5][1]*q[3]
    d={'Vc:right_atrium':v[0],'Vc:right_ventricle':v[1],'Vc:left_atrium':v[2],'Vc:left_ventricle':v[3],
       'pressure:right_atrium:tricuspid':p[0],'pressure:tricuspid:right_ventricle':p[1],
       'pressure:right_ventricle:pulmonary':p[1],'pressure:pulmonary:pul_artery':pr,
       'pressure:pul_artery:J0':pr,'pressure:J0:Rpul_artery':pr,'pressure:J0:Lpul_artery':pr,
       'pressure:Rpul_artery:J0a':prpvin,'pressure:J0a:pul_vein1':prpvin,
       'pressure:Lpul_artery:J0b':plpvin,'pressure:J0b:pul_vein2':plpvin,
       'pressure:pul_vein1:J3':p[2],'pressure:pul_vein2:J3':p[2],'pressure:J3:left_atrium':p[2],
       'pressure:left_atrium:mitral':p[2],'pressure:mitral:left_ventricle':p[3],
       'pressure:left_ventricle:aortic':p[3],'pressure:aortic:sys_artery':paoin,
       'pressure:sys_artery:J2':psvin,'pressure:J2:sys_vein':psvin,
       'pressure:sys_vein:J1':p[0],'pressure:J1:right_atrium':p[0],
       'flow:right_atrium:tricuspid':tri,'flow:tricuspid:right_ventricle':tri,
       'flow:right_ventricle:pulmonary':pul,'flow:pulmonary:pul_artery':pul,'flow:pul_artery:J0':pul,
       'flow:J0:Rpul_artery':rpin,'flow:J0:Lpul_artery':lpin,
       'flow:Rpul_artery:J0a':q[2],'flow:J0a:pul_vein1':q[2],
       'flow:Lpul_artery:J0b':q[3],'flow:J0b:pul_vein2':q[3],
       'flow:pul_vein1:J3':q[4],'flow:pul_vein2:J3':q[5],'flow:J3:left_atrium':q[4]+q[5],
       'flow:left_atrium:mitral':mit,'flow:mitral:left_ventricle':mit,
       'flow:left_ventricle:aortic':ao,'flow:aortic:sys_artery':ao,
       'flow:sys_artery:J2':q[0],'flow:J2:sys_vein':q[0],
       'flow:sys_vein:J1':q[1],'flow:J1:right_atrium':q[1]}
    if len(d)!=48 or any(not math.isfinite(x) for x in d.values()):raise ValueError('invalid reconstructed fields')
    return d


def serialize_input(model,v,q):
    nums=[model['period']]+[x for row in model['chambers'] for x in row]+[x for row in model['vessels'] for x in row]+[x for row in model['valves'] for x in row]+v+q
    if len(nums)!=67 or any(not math.isfinite(x) for x in nums):raise ValueError('invalid Heart fixture')
    return ' '.join(format(x,'.17g') for x in nums)+'\n'


def read_heart(path,model,intervals):
    if path.stat().st_size>64*1024*1024:raise ValueError('Heart output limit')
    output=[];raw=[]
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['time']+[f'v{i}' for i in range(10)]+[f'q{i}' for i in range(6)]:raise ValueError('Heart header')
        for i,row in enumerate(reader):
            if i>=3*intervals+1 or None in row or any(x is None for x in row.values()):raise ValueError('Heart row count')
            t=float(row['time']);v=[float(row[f'v{j}']) for j in range(10)];q=[float(row[f'q{j}']) for j in range(6)]
            if not math.isfinite(t) or abs(t-i*model['period']/intervals)>1e-9 or any(not math.isfinite(x) for x in v+q):raise ValueError('Heart time or state')
            output.append(fields(model,t,v,q));raw.append((v,q))
    if len(output)!=3*intervals+1:raise ValueError('Heart sample count')
    return output,raw


def read_external(path,model,intervals,names):
    if path.stat().st_size>96*1024*1024:raise ValueError('external output limit')
    groups=collections.defaultdict(list);csv.field_size_limit(4096)
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=['name','time','y']:raise ValueError('external header')
        for row in reader:
            if None in row or any(x is None for x in row.values()):raise ValueError('external row')
            t,y=float(row['time']),float(row['y'])
            if not math.isfinite(t) or not math.isfinite(y):raise ValueError('external nonfinite')
            groups[row['name']].append((t,y))
    if set(groups)!=set(names):raise ValueError('external variable set')
    for vals in groups.values():
        if len(vals)!=3*intervals+1 or any(abs(t-i*model['period']/intervals)>1e-9 for i,(t,_) in enumerate(vals)):
            raise ValueError('external time grid')
    return [{name:groups[name][i][1] for name in names} for i in range(3*intervals+1)]


def compare(a,b):
    if not a or len(a)!=len(b) or set(a[0])!=set(b[0]):raise ValueError('comparison shape')
    names=set(a[0])
    if any(set(row)!=names or any(not math.isfinite(x) for x in row.values()) for rows in (a,b) for row in rows):
        raise ValueError('comparison fields or nonfinite value')
    output={}
    for name in a[0]:
        scale=max(1.,*(abs(x[name]) for x in b))
        diff=max(abs(x[name]-y[name]) for x,y in zip(a,b))
        output[name]={'max_absolute':diff,'reference_scale':scale,'max_normalized':diff/scale}
    return output


def conservation(rows,model):
    total=[];balance=0.;scale=1.
    pairs=[('flow:right_atrium:tricuspid','flow:tricuspid:right_ventricle'),
           ('flow:right_ventricle:pulmonary','flow:pulmonary:pul_artery'),
           ('flow:pulmonary:pul_artery','flow:pul_artery:J0'),
           ('flow:Rpul_artery:J0a','flow:J0a:pul_vein1'),('flow:Lpul_artery:J0b','flow:J0b:pul_vein2'),
           ('flow:left_atrium:mitral','flow:mitral:left_ventricle'),('flow:left_ventricle:aortic','flow:aortic:sys_artery'),
           ('flow:sys_artery:J2','flow:J2:sys_vein'),('flow:sys_vein:J1','flow:J1:right_atrium')]
    for row in rows:
        volumes=[row['Vc:'+name] for name in CHAMBERS]
        volumes.extend(c*(row[p]-r*row[q]) for (c,r,_),(p,q) in zip(model['vessels'],INLETS))
        total.append(sum(volumes))
        for a,b in pairs:balance=max(balance,abs(row[a]-row[b]));scale=max(scale,abs(row[a]),abs(row[b]))
        for target,parts in [('flow:pul_artery:J0',('flow:J0:Rpul_artery','flow:J0:Lpul_artery')),
                             ('flow:J3:left_atrium',('flow:pul_vein1:J3','flow:pul_vein2:J3'))]:
            balance=max(balance,abs(row[target]-sum(row[k] for k in parts)))
            scale=max(scale,abs(row[target]),*(abs(row[k]) for k in parts))
    return {'initial_total_volume':total[0],'max_volume_drift':max(abs(x-total[0]) for x in total),
            'relative_volume_drift':max(abs(x-total[0]) for x in total)/abs(total[0]),
            'flow_balance_max_abs':balance,'flow_scale':scale,'flow_balance_normalized':balance/scale}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('module',type=Path);p.add_argument('heart',type=Path)
    p.add_argument('startup_csv',type=Path);p.add_argument('new_output_directory',type=Path);args=p.parse_args()
    root=Path(__file__).resolve().parent.parent;casepath=args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    receiptpath=root/'docs/evidence/svzerod-four-chamber-startup.json'
    receipt=json.loads(receiptpath.read_text())
    if digest(casepath)!=CASE_SHA or digest(args.module)!=MODULE_SHA or digest(args.startup_csv)!=receipt['artifact_sha256']['cycle-1.csv']:
        raise SystemExit('case, module or startup hash mismatch')
    case=json.loads(casepath.read_text());model=parse_model(case)
    startup=first_states(args.startup_csv,1,model['period']);initial_volumes,initial_flows=initial_state(model,startup)
    initial_fields=fields(model,0.,initial_volumes,initial_flows)
    if set(initial_fields)!=set(startup):raise SystemExit('field mapping mismatch')
    out=args.new_output_directory.resolve();out.mkdir()
    heart_input=serialize_input(model,initial_volumes,initial_flows);(out/'heart-input.txt').write_text(heart_input)
    env=dict(os.environ,PYTHONPATH=str(args.module.resolve().parent))
    result={'schema':'heart-svzerod-four-chamber-matched-v1','scope':'modified published case with common initialization; not clinical validation',
        'source_case_sha256':CASE_SHA,'external_module_sha256':MODULE_SHA,'startup_csv_sha256':digest(args.startup_csv),
        'startup_receipt_sha256':digest(receiptpath),'heart_binary_sha256':digest(args.heart),'script_sha256':digest(Path(__file__)),
        'modifications':'steady_initial=false; consistent initial conditions; rho_infty=0; 3 cycles; specified time grids; all cycles output',
        'initial_volumes':initial_volumes,'initial_inertial_flows':initial_flows,'runs':[]}
    for mode in ('standard','tight'):
        output=out/f'heart-{mode}.csv'
        with output.open('w') as target,(out/f'heart-{mode}.log').open('w') as log:
            subprocess.run([str(args.heart.resolve()),'2752',mode],input=heart_input,text=True,stdout=target,stderr=log,check=True,timeout=600)
    std,std_raw=read_heart(out/'heart-standard.csv',model,2752);ref,ref_raw=read_heart(out/'heart-tight.csv',model,2752)
    result['heart_refinement']=compare(std,ref)
    result['heart_volume_relative_drift']=max(abs(sum(v)-sum(ref_raw[0][0])) for v,_ in ref_raw)/sum(ref_raw[0][0])
    base=json.loads(json.dumps(case));base['initial_condition']=initial_fields
    base['simulation_parameters'].update(steady_initial=False,output_all_cycles=True,number_of_cardiac_cycles=3,rho_infty=0.)
    initial_error=None
    for intervals in (344,688,1376,2752):
        base['simulation_parameters']['number_of_time_pts_per_cardiac_cycle']=intervals+1
        inp=out/f'external-{intervals}.json';csvpath=out/f'external-{intervals}.csv'
        inp.write_text(json.dumps(base,indent=2)+'\n')
        with (out/f'external-{intervals}.log').open('w') as log:
            subprocess.run([sys.executable,'-c','import svzerod; svzerod.run_simulation_cli()',str(inp),str(csvpath)],
                           env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
        ext=read_external(csvpath,model,intervals,initial_fields.keys());expected=ref[::2752//intervals]
        initial_error=max(x['max_normalized'] for x in compare([ext[0]],[ref[0]]).values())
        result['runs'].append({'intervals_per_cycle':intervals,'initial_max_normalized_difference':initial_error,
            'external_vs_heart':compare(ext,expected),'external_conservation':conservation(ext,model)})
    runs=result['runs'];result['predeclared_checks']={
        'initial_all_fields':all(r['initial_max_normalized_difference']<1e-8 for r in runs),
        'heart_tolerance_refinement':max(v['max_normalized'] for v in result['heart_refinement'].values())<1e-4,
        'finest_external_comparison':max(v['max_normalized'] for v in runs[-1]['external_vs_heart'].values())<.02,
        'volume_conservation':result['heart_volume_relative_drift']<1e-8 and all(r['external_conservation']['relative_volume_drift']<1e-8 for r in runs),
        'external_flow_continuity':all(r['external_conservation']['flow_balance_normalized']<1e-8 for r in runs)}
    result['artifact_sha256']={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()}
    (out/'audit.json').write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(result['predeclared_checks'],sort_keys=True))
    if not all(result['predeclared_checks'].values()):raise SystemExit('comparison failed; see audit')


if __name__=='__main__':main()
