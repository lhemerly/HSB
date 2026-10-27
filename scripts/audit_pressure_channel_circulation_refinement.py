#!/usr/bin/env python3
"""Independently audit fields, ledgers and scientific gates, including failures."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-circulation-refinement-v1';HOLD=ROOT/'pressure-reservoir-holdout-v3';PRIOR=ROOT/'pressure-channel-circulation-v5';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    run=json.loads((RUN/'results.json').read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text());hold=json.loads((HOLD/'results.json').read_text());previous=json.loads((PRIOR/'results.json').read_text());oldrow=next(x for x in previous['rows'] if x['name']=='dt-3');oldreport=json.loads((PRIOR/'dt-3'/'report.json').read_text());issues=[];ms={};row_verdict=[]
    checks={'source':all(sha(RUN/'sources'/p)==h and sha(p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256'],
      'reference':ref['passed'] and ra['passed'] and sha(REF)==run['reference_sha256']==ra['reference_sha256'] and sha(RA)==run['reference_audit_sha256'],
      'prior':previous['passed'] and sha(PRIOR/'results.json')==run['prior_campaign_sha256'] and sha(PRIOR/'dt-3'/'report.json')==oldrow['report_sha256'] and hold['passed'],
      'older_failures_preserved':not json.loads((ROOT/'pressure-channel-circulation-linear-reference-v1/results.json').read_text())['passed'] and not json.loads((ROOT/'pressure-channel-circulation-laplace-reference-v1/results.json').read_text())['passed'] and all(not json.loads((ROOT/'pressure-channel-circulation-linear-reference-fine-v1'/f'n{n}'/'results.json').read_text())['passed'] for n in (12,24)),
      'build':run['build']['exit_code']==0 and run['build']['resource_passed'],'row_count':len(run['rows'])==4}
    peak={'channel_ledger_kg':0.,'global_ledger_kg':0.,'source_residual_m3':0.,'network_ledger_m3':0.,'circuit_ledger_m3':0.,'pressure_pa':0.,'port_resistance_pa':0.,'field_mass_kg':0.,'vessel_volume_m3':0.,'source_relative':0.}
    for row in run['rows']:
        n=row['n'];steps=row['steps'];name=row['name'];folder=RUN/name;prev=next(x for x in hold['rows'] if x['name']==f'holdout-{n}-{steps}');prior=HOLD/f'holdout-{n}-{steps}';rc=next(x for x in ref['cases'] if x['n']==n and x['steps']==steps);ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s']
        if row['exit_code'] or not row['resource_passed'] or row['wall_s']>120 or row['peak_rss_kib']>2*1024**2 or not (folder/'report.json').exists():issues.append('run '+name);continue
        if any(sha(folder/f)!=row[k] for f,k in [('initial.f32','initial_sha256'),('final.f32','final_sha256'),('report.json','report_sha256')]) or sha(RUN/(name+'.stdout'))!=row['stdout_sha256'] or sha(RUN/(name+'.stderr'))!=row['stderr_sha256'] or sha(prior/'initial.f32')!=prev['initial_sha256']:issues.append('hash '+name)
        rep=json.loads((folder/'report.json').read_text());records=rep['records'];rho=rep['density_kg_m3'];h=rep['spacing_m'];volumes=rep['initial_circuit_volume_m3'];vessel=rep['initial_vessel_volume_m3'];initial_mass=records[0]['channel_initial_mass_kg'];mass0=initial_mass+rho*(sum(volumes)+vessel)
        finite=True;pressure=True;probe=True;channel=True;globalmass=True
        for x in records:
            v=x['volume_m3'];p=x['pressure_pa'];dm=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg'];m=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];newcirc=sum(v)+x['final_vessel_volume_m3'];oldcirc=sum(volumes)+vessel
            source=newcirc-oldcirc-sum(m)/rho;gm=dm+rho*(newcirc-oldcirc)-c;cm=dm+sum(m)-c;network=x['final_vessel_volume_m3']-vessel-x['network_external_volume_in_m3'];circuit=sum(v)-sum(volumes)+x['network_external_volume_in_m3']-sum(m)/rho
            peak['channel_ledger_kg']=max(peak['channel_ledger_kg'],abs(cm-x['channel_mass_residual_kg']));peak['global_ledger_kg']=max(peak['global_ledger_kg'],abs(gm-x['global_mass_residual_kg']));peak['source_residual_m3']=max(peak['source_residual_m3'],abs(source-x['circulation_source_residual_m3']));peak['network_ledger_m3']=max(peak['network_ledger_m3'],abs(network-x['network_volume_balance_error_m3']));peak['circuit_ledger_m3']=max(peak['circuit_ledger_m3'],abs(circuit+network-source));peak['pressure_pa']=max(peak['pressure_pa'],max(abs(p[i]-(v[i]-1e-4)/[3.5e-7,7.5e-7][i]) for i in (0,1)))
            for i,port in enumerate(x['ports']):
                peak['port_resistance_pa']=max(peak['port_resistance_pa'],abs(port['vessel_pressure_pa']-port['compartment_pressure_pa']-1e6*port['outward_flow_m3_s']))
                if port['node']!=i or port['compartment']!=i or port['blocked'] or abs(port['compartment_pressure_pa']-p[i])>1e-12:issues.append('port '+name)
            finite &= all(math.isfinite(vv) and vv>0 for vv in v) and x['channel_maximum_mach']<=.15;pressure &= x['pressure_roundtrip_max_pa']<=1e-5;probe &= x['probe_transfer_max_difference_kg']<=1e-13;channel &= abs(cm)/x['channel_initial_mass_kg']<=1e-8;globalmass &= abs(gm)/mass0<=1e-9
            volumes=v;vessel=x['final_vessel_volume_m3']
        source=math.fsum(abs(x['collision_mass_change_kg']) for x in records);relative=source/rep['collision_source_reference_mass_kg'];peak['source_relative']=max(peak['source_relative'],relative)
        for filename,index in [('initial.f32',0),('final.f32',-1)]:
            f=np.fromfile(folder/filename,dtype='<f4').astype('f8').reshape(n,n,n,19)+W;mass=float(f.sum(-1)[:,:,1:-1].sum()*rho*h**3);target=records[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];peak['field_mass_kg']=max(peak['field_mass_kg'],abs(mass-target))
            if not np.all(np.isfinite(f)) or not np.all(f>0):issues.append('field '+name)
        cells=rep['final_cells'];peak['vessel_volume_m3']=max(peak['vessel_volume_m3'],abs(math.fsum(x['area_m2'] for x in cells)*.01/16-records[-1]['final_vessel_volume_m3']))
        if len(cells)!=16 or any(not math.isfinite(c['area_m2']) or c['area_m2']<=0 or not math.isfinite(c['flow_m3_s']) for c in cells):issues.append('cells '+name)
        samples=[];pe=[];qe=[];ve=[]
        for p in rc['samples']:
            x=records[p['step']-1];l,r=x['pressure_pa'];q=[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']];v=[z['outward_flow_m3_s'] for z in x['ports']]
            pe.append(max(abs(l-p['pressure_pa'][0]),abs(r-p['pressure_pa'][1]),abs(l-r-p['pressure_difference_pa']))/ps);qe.append(max(abs(z-p['channel_flow_m3_s']) for z in q)/qs);ve.append(max(abs(v[i]-p['vessel_outward_flow_m3_s'][i]) for i in (0,1))/qs)
            samples.append({'pressure_difference_pa':l-r,'channel_outlet':q[1]})
        mm={'pressure_error':max(pe),'channel_flow_error':max(qe),'vessel_flow_error':max(ve),'samples':samples};ms[(n,steps)]=mm
        computed={'steps':len(records)==steps,'finite_positive':finite,'pressure':pressure,'probe':probe,'channel_mass':channel,'global_mass':globalmass,
          'source':relative<=1e-8 and abs(source-rep['collision_source_accumulated_kg'])<=1e-23,'reference':max(pe+qe+ve)<=.05,'seed':sha(folder/'initial.f32')==prev['initial_sha256'],
          'prior_replay':n!=12 or (records==oldreport['records'] and sha(folder/'final.f32')==oldrow['final_sha256'])}
        if computed!=row['checks'] or any(abs(mm[k]-row['metrics'][k])>1e-12 for k in ('pressure_error','channel_flow_error','vessel_flow_error')) or row['passed']!=all(computed.values()):issues.append('metrics '+name)
        row_verdict.append(all(computed.values()))
    gates={'complete':len(ms)==4};differences={}
    if len(ms)==4:
        a=ms[(12,123)];b=ms[(24,492)];ps=next(x['pressure_scale_pa'] for x in ref['cases'] if x['n']==24 and x['steps']==492);last=lambda st:ms[(24,st)]['samples'][-1]
        dp=[abs(last(x)['pressure_difference_pa']-last(y)['pressure_difference_pa'])/ps for x,y in ((492,984),(984,1968))];dq=[abs(last(x)['channel_outlet']-last(y)['channel_outlet'])/1e-7 for x,y in ((492,984),(984,1968))];differences={'pressure':dp,'outlet_flow':dq}
        gates.update({'pressure_refinement':b['pressure_error']<a['pressure_error'],'channel_flow_refinement':b['channel_flow_error']<a['channel_flow_error'],'pressure_sensitivity':dp[1]<=.02 and dp[1]<=dp[0],'flow_sensitivity':dq[1]<=.02 and dq[1]<=dq[0]})
        if gates!=run['gates'] or any(abs(differences[k][i]-run['time_differences'][k][i])>1e-12 for k in differences for i in (0,1)):issues.append('gates')
    scientific_pass=len(row_verdict)==4 and all(row_verdict) and all(gates.values())
    if scientific_pass!=run['passed']:issues.append('campaign verdict')
    checks.update({'no_issues':not issues,'ledgers':peak['channel_ledger_kg']<1e-15 and peak['global_ledger_kg']<1e-15 and peak['source_residual_m3']<1e-18 and peak['network_ledger_m3']<1e-18 and peak['circuit_ledger_m3']<1e-18,
      'pressure':peak['pressure_pa']<1e-10,'port_resistance':peak['port_resistance_pa']<=1e-6,'fields':peak['field_mass_kg']<1e-15 and peak['vessel_volume_m3']<1e-18,'source':peak['source_relative']<=1e-8 and checks['source']})
    result={'schema':'pressure-channel-circulation-refinement-audit-v1','passed':all(checks.values()),'scientific_passed':scientific_pass,'checks':checks,'issues':issues,'peak':peak,'metrics':{f'{n}-{s}':v for (n,s),v in ms.items()},'gates':gates,'time_differences':differences,'campaign_sha256':sha(RUN/'results.json'),'audit_sha256':sha(Path(__file__)),'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-circulation-refinement-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'scientific_passed':scientific_pass,'checks':checks,'issues':issues,'peak':peak,'gates':gates,'time_differences':differences},indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
