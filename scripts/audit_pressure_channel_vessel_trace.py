#!/usr/bin/env python3
"""Audit recorded substeps and replay of the finer 1D study."""
import hashlib,json,math,struct
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-vessel-trace-v1';HOLD=ROOT/'pressure-reservoir-holdout-v3';PRIOR=ROOT/'pressure-channel-vessel-fine-v1';FAILED=ROOT/'pressure-channel-vessel-refinement-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    run=json.loads((RUN/'results.json').read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text());old=json.loads((PRIOR/'results.json').read_text());failed=json.loads((FAILED/'results.json').read_text());oldrows={x['name']:x for x in old['rows']};hold=json.loads((HOLD/'results.json').read_text());holdrow=next(x for x in hold['rows'] if x['name']=='holdout-24-492');seed=HOLD/'holdout-24-492'/'initial.f32';rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==492);issues=[];ms={};traces={};verdict=[]
    checks={'sources':all(sha(RUN/'sources'/p)==h and sha(p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256'],
      'reference':ref['passed'] and ra['passed'] and sha(REF)==run['reference_sha256']==ra['reference_sha256'] and sha(RA)==run['reference_audit_sha256'],
      'prior':old['passed'] and not failed['passed'] and not failed['gates']['phase_sensitivity'] and sha(FAILED/'results.json')==run['failed_campaign_sha256'] and sha(PRIOR/'results.json')==run['prior_campaign_sha256'] and sha(seed)==run['seed_sha256']==holdrow['initial_sha256'],
      'build':run['build']['exit_code']==0 and run['build']['resource_passed'],'row_count':len(run['rows'])==4}
    peak={'channel_ledger_kg':0.,'global_ledger_kg':0.,'network_ledger_m3':0.,'circuit_ledger_m3':0.,'pressure_pa':0.,'port_resistance_pa':0.,'field_mass_kg':0.,'vessel_volume_m3':0.,'source_relative':0.}
    for row in run['rows']:
        cells=row['cells'];name=row['name'];folder=RUN/name;prior=oldrows[name];oldrep=json.loads((PRIOR/name/'report.json').read_text())
        if not prior['passed'] or sha(PRIOR/name/'report.json')!=prior['report_sha256']:issues.append('prior '+name)
        if row['exit_code'] or not row['resource_passed'] or row['wall_s']>120 or row['peak_rss_kib']>2*1024**2 or not (folder/'report.json').exists():issues.append('run '+name);continue
        if any(sha(folder/f)!=row[k] for f,k in [('initial.f32','initial_sha256'),('final.f32','final_sha256'),('report.json','report_sha256')]) or sha(RUN/(name+'.stdout'))!=row['stdout_sha256'] or sha(RUN/(name+'.stderr'))!=row['stderr_sha256']:issues.append('hash '+name)
        rep=json.loads((folder/'report.json').read_text());records=rep['records'];rho=rep['density_kg_m3'];h=rep['spacing_m'];volumes=rep['initial_circuit_volume_m3'];vessel=rep['initial_vessel_volume_m3'];initial=records[0]['channel_initial_mass_kg'];mass0=initial+rho*(sum(volumes)+vessel);finite=True;pressure=True;probe=True;channel=True;globalmass=True
        for x in records:
            v=x['volume_m3'];p=x['pressure_pa'];dm=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg'];m=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];newcirc=sum(v)+x['final_vessel_volume_m3'];oldcirc=sum(volumes)+vessel;source=newcirc-oldcirc-sum(m)/rho;gm=dm+rho*(newcirc-oldcirc)-c;cm=dm+sum(m)-c;net=x['final_vessel_volume_m3']-vessel-x['network_external_volume_in_m3'];circuit=sum(v)-sum(volumes)+x['network_external_volume_in_m3']-sum(m)/rho
            peak['channel_ledger_kg']=max(peak['channel_ledger_kg'],abs(cm-x['channel_mass_residual_kg']));peak['global_ledger_kg']=max(peak['global_ledger_kg'],abs(gm-x['global_mass_residual_kg']));peak['network_ledger_m3']=max(peak['network_ledger_m3'],abs(net-x['network_volume_balance_error_m3']));peak['circuit_ledger_m3']=max(peak['circuit_ledger_m3'],abs(circuit+net-source));peak['pressure_pa']=max(peak['pressure_pa'],max(abs(p[i]-(v[i]-1e-4)/[3.5e-7,7.5e-7][i]) for i in (0,1)))
            if abs(source-x['circulation_source_residual_m3'])>1e-18:issues.append('source ledger '+name)
            for i,port in enumerate(x['ports']):
                peak['port_resistance_pa']=max(peak['port_resistance_pa'],abs(port['vessel_pressure_pa']-port['compartment_pressure_pa']-1e6*port['outward_flow_m3_s']))
                if port['node']!=i or port['compartment']!=i or port['blocked'] or abs(port['compartment_pressure_pa']-p[i])>1e-12:issues.append('port '+name)
            finite &= all(math.isfinite(vv) and vv>0 for vv in v) and x['channel_maximum_mach']<=.15;pressure &= x['pressure_roundtrip_max_pa']<=1e-5;probe &= x['probe_transfer_max_difference_kg']<=1e-13;channel &= abs(cm)/x['channel_initial_mass_kg']<=1e-8;globalmass &= abs(gm)/mass0<=1e-9;volumes=v;vessel=x['final_vessel_volume_m3']
        source=math.fsum(abs(x['collision_mass_change_kg']) for x in records);relative=source/rep['collision_source_reference_mass_kg'];peak['source_relative']=max(peak['source_relative'],relative)
        for filename,index in [('initial.f32',0),('final.f32',-1)]:
            f=np.fromfile(folder/filename,dtype='<f4').astype('f8').reshape(24,24,24,19)+W;mass=float(f.sum(-1)[:,:,1:-1].sum()*rho*h**3);target=records[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];peak['field_mass_kg']=max(peak['field_mass_kg'],abs(mass-target))
            if not np.all(np.isfinite(f)) or not np.all(f>0):issues.append('field '+name)
        values=rep['final_cells'];peak['vessel_volume_m3']=max(peak['vessel_volume_m3'],abs(math.fsum(x['area_m2'] for x in values)*.01/cells-records[-1]['final_vessel_volume_m3']))
        if len(values)!=cells or any(not math.isfinite(x['area_m2']) or x['area_m2']<=0 or not math.isfinite(x['flow_m3_s']) for x in values):issues.append('cells '+name)
        pe=[];qe=[];ve=[];samples=[]
        for p in rc['samples']:
            x=records[p['step']-1];l,r=x['pressure_pa'];q=[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']];v=[z['outward_flow_m3_s'] for z in x['ports']]
            pe.append(max(abs(l-p['pressure_pa'][0]),abs(r-p['pressure_pa'][1]),abs(l-r-p['pressure_difference_pa']))/rc['pressure_scale_pa']);qe.append(max(abs(z-p['channel_flow_m3_s']) for z in q)/1e-7);ve.append(max(abs(v[i]-p['vessel_outward_flow_m3_s'][i]) for i in (0,1))/1e-7);samples.append(v)
        mm={'pressure_error':max(pe),'channel_flow_error':max(qe),'vessel_flow_error':max(ve),'ports':samples};ms[name]=mm;traces[name]=[[struct.pack('<d',v).hex() for v in (x['network_substeps_s'] or [])] for x in records]
        computed={'steps':len(records)==492 and rep['vessel_cells']==cells and len(values)==cells,'finite_positive':finite,'pressure':pressure,'probe':probe,'channel_mass':channel,'global_mass':globalmass,
          'source':relative<=1e-8 and abs(source-rep['collision_source_accumulated_kg'])<=1e-23,'reference':max(pe+qe+ve)<=.05,'seed':sha(folder/'initial.f32')==holdrow['initial_sha256'],
          'prior_replay':[{k:v for k,v in x.items() if k!='network_substeps_s'} for x in records]==oldrep['records'] and sha(folder/'final.f32')==prior['final_sha256'],
          'fixed_substeps':name=='control' or all(x['network_steps']==10 and x['network_attempts']==10 for x in records),
          'trace_contract':name=='control' or all(isinstance(x['network_substeps_s'],list) and len(x['network_substeps_s'])==10 and all(math.isfinite(v) and 0<v<=.000025 for v in x['network_substeps_s']) and abs(math.fsum(x['network_substeps_s'])-(x['time_s']-(records[i-1]['time_s'] if i else 0.)))<=1e-15 for i,x in enumerate(records))}
        if computed!=row['checks'] or any(abs(mm[k]-row['metrics'][k])>1e-12 for k in ('pressure_error','channel_flow_error','vessel_flow_error')) or row['passed']!=all(computed.values()):issues.append('metric '+name)
        verdict.append(all(computed.values()))
    gates={'complete':len(ms)==4};sensitivity={}
    if len(ms)==4:
        delta=lambda a,b:max(abs(x[i]-y[i])/1e-7 for x,y in zip(ms[a]['ports'],ms[b]['ports']) for i in (0,1))
        coarse=delta('fine128','fine256');fine=delta('fine256','fine512');temporal=delta('control','fine128');sensitivity={'128_to_256':coarse,'256_to_512':fine,'128_time_control':temporal}
        gates.update({'reference_trend':ms['fine128']['vessel_flow_error']>ms['fine256']['vessel_flow_error']>ms['fine512']['vessel_flow_error'],'phase_sensitivity':fine<=.01 and fine<=coarse,'time_control':temporal<=.01,'identical_schedule':traces['fine128']==traces['fine256']==traces['fine512']})
        if gates!=run['gates'] or any(abs(sensitivity[k]-run['sensitivity'][k])>1e-12 for k in sensitivity):issues.append('gates')
    scientific=len(verdict)==4 and all(verdict) and all(gates.values())
    if scientific!=run['passed']:issues.append('verdict')
    checks.update({'no_issues':not issues,'ledgers':peak['channel_ledger_kg']<1e-15 and peak['global_ledger_kg']<1e-15 and peak['network_ledger_m3']<1e-18 and peak['circuit_ledger_m3']<1e-18,
      'pressure':peak['pressure_pa']<1e-10,'ports':peak['port_resistance_pa']<=1e-6,'fields':peak['field_mass_kg']<1e-15 and peak['vessel_volume_m3']<1e-18,'budget':peak['source_relative']<=1e-8})
    result={'schema':'pressure-channel-vessel-trace-audit-v1','passed':all(checks.values()),'scientific_passed':scientific,'checks':checks,'issues':issues,'peak':peak,'metrics':{str(k):v for k,v in ms.items()},'gates':gates,'sensitivity':sensitivity,'campaign_sha256':sha(RUN/'results.json'),'audit_sha256':sha(Path(__file__)),'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-vessel-trace-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'scientific_passed':scientific,'checks':checks,'issues':issues,'peak':peak,'gates':gates,'sensitivity':sensitivity},indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
