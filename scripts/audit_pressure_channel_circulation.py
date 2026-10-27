#!/usr/bin/env python3
"""Reconstruct synthetic 3D/0D/1D ledgers and timestep metrics."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-circulation-v5';BASE=ROOT/'pressure-reservoir-holdout-v3';KEY='holdout-12-123';PHASES=(31,62,92,123)
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def phase(x):return [*x['pressure_pa'],-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s'],*[p['outward_flow_m3_s'] for p in x['ports']]]
def difference(a,b):return max(abs(x-y)/(0.462 if i<2 else 1e-7) for aa,bb in zip(a,b) for i,(x,y) in enumerate(zip(aa,bb)))
def main():
    run=json.loads((RUN/'results.json').read_text());baseline=json.loads((BASE/'results.json').read_text());prior=next(x for x in baseline['rows'] if x['name']==KEY);prev=BASE/KEY;oldreport=json.loads((prev/'report.json').read_text());issues=[];series={}
    checks={'sources':all(sha(RUN/'sources'/p)==h and sha(Path(p))==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256'],
      'baseline':baseline['passed'] and sha(BASE/'results.json')==run['baseline_campaign_sha256'] and sha(prev/'report.json')==run['baseline_report_sha256']==prior['report_sha256'] and sha(prev/'initial.f32')==run['seed_sha256']==prior['initial_sha256'],
      'build':run['build']['exit_code']==0 and run['build']['resource_passed'],'row_count':len(run['rows'])==4}
    peak={'pressure_pa':0.,'global_ledger_kg':0.,'channel_ledger_kg':0.,'source_residual_m3':0.,'network_ledger_m3':0.,'circuit_ledger_m3':0.,'port_resistance_pa':0.,'field_mass_kg':0.,'vessel_field_volume_m3':0.,'collision_source_relative':0.};feedback={}
    for row in run['rows']:
        name=row['name'];folder=RUN/name
        if not row['passed'] or not row['resource_passed'] or row['exit_code']!=0 or row['wall_s']>120 or row['peak_rss_kib']>2*1024**2:issues.append('run '+name);continue
        if sha(folder/'initial.f32')!=row['initial_sha256'] or sha(folder/'final.f32')!=row['final_sha256'] or sha(folder/'report.json')!=row['report_sha256'] or sha(RUN/(name+'.stdout'))!=row['stdout_sha256'] or sha(RUN/(name+'.stderr'))!=row['stderr_sha256']:issues.append('files '+name)
        r=json.loads((folder/'report.json').read_text());rec=r['records'];rho=r['density_kg_m3'];h=r['spacing_m'];n=r['n'];volumes=r['initial_circuit_volume_m3'];vessel=r['initial_vessel_volume_m3'];circ0=sum(volumes)+vessel;mass0=rec[0]['channel_initial_mass_kg']+rho*circ0
        if len(rec)!=123 or rho!=1060. or sha(folder/'initial.f32')!=prior['initial_sha256']:issues.append('contract '+name)
        for x in rec:
            v=x['volume_m3'];p=x['pressure_pa'];dchannel=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg'];m=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];newcirc=sum(v)+x['final_vessel_volume_m3'];oldcirc=sum(volumes)+vessel
            source=(newcirc-oldcirc)-sum(m)/rho;globalmass=dchannel+rho*(newcirc-oldcirc)-c;channelmass=dchannel+sum(m)-c
            network_delta=x['final_vessel_volume_m3']-vessel-x['network_external_volume_in_m3'];circuit_delta=sum(v)-sum(volumes)+x['network_external_volume_in_m3']-sum(m)/rho
            peak['pressure_pa']=max(peak['pressure_pa'],max(abs(p[i]-(v[i]-1e-4)/[3.5e-7,7.5e-7][i]) for i in (0,1)))
            peak['global_ledger_kg']=max(peak['global_ledger_kg'],abs(globalmass-x['global_mass_residual_kg']));peak['channel_ledger_kg']=max(peak['channel_ledger_kg'],abs(channelmass-x['channel_mass_residual_kg']))
            peak['source_residual_m3']=max(peak['source_residual_m3'],abs(source-x['circulation_source_residual_m3']));peak['network_ledger_m3']=max(peak['network_ledger_m3'],abs(network_delta-x['network_volume_balance_error_m3']));peak['circuit_ledger_m3']=max(peak['circuit_ledger_m3'],abs(circuit_delta+x['network_volume_balance_error_m3']-source))
            if abs(globalmass)/mass0>1e-9 or abs(channelmass)/x['channel_initial_mass_kg']>1e-8 or x['pressure_roundtrip_max_pa']>1e-5 or x['probe_transfer_max_difference_kg']>1e-13 or x['channel_maximum_mach']>.15 or any(not math.isfinite(z) or z<=0 for z in v):issues.append('step '+name);break
            if abs(newcirc-x['final_circulation_volume_m3'])>1e-18 or abs(oldcirc-x['initial_circulation_volume_m3'])>1e-18 or abs(sum(v)-x['final_circuit_volume_m3'])>1e-18:issues.append('volume '+name);break
            for i,port in enumerate(x['ports']):
                if port['node']!=i or port['compartment']!=i or port['blocked'] or abs(port['compartment_pressure_pa']-p[i])>1e-12:issues.append('port '+name)
                peak['port_resistance_pa']=max(peak['port_resistance_pa'],abs(port['vessel_pressure_pa']-port['compartment_pressure_pa']-1e6*port['outward_flow_m3_s']))
            volumes=v;vessel=x['final_vessel_volume_m3']
        source=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);rel=source/r['collision_source_reference_mass_kg'];peak['collision_source_relative']=max(peak['collision_source_relative'],rel)
        if rel>1e-8 or abs(source-r['collision_source_accumulated_kg'])>1e-23:issues.append('source '+name)
        for filename,index in (('initial.f32',0),('final.f32',-1)):
            f=np.fromfile(folder/filename,dtype='<f4').astype('f8').reshape(n,n,n,19)+W;density=f.sum(-1);mass=float(density[:,:,1:-1].sum()*rho*h**3);target=rec[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];peak['field_mass_kg']=max(peak['field_mass_kg'],abs(mass-target))
            if not np.all(np.isfinite(f)) or not np.all(f>0):issues.append('field '+name)
        if len(r['final_cells'])!=16 or any(not math.isfinite(x['area_m2']) or x['area_m2']<=0 or not math.isfinite(x['flow_m3_s']) for x in r['final_cells']):issues.append('cells '+name)
        peak['vessel_field_volume_m3']=max(peak['vessel_field_volume_m3'],abs(math.fsum(x['area_m2'] for x in r['final_cells'])*0.01/16-rec[-1]['final_vessel_volume_m3']))
        samples=[phase(rec[k-1]) for k in PHASES];series[row['maximum_step_s']]=samples
        if samples!=row['samples']:issues.append('sample '+name)
        last=rec[-1];original=oldreport['records'][-1];pd=max(abs(last['pressure_pa'][i]-original['pressure_pa'][i]) for i in (0,1));qd=max(abs(last[k]-original[k]) for k in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'));feedback[name]={'pressure_pa':pd,'flow_m3_s':qd}
        if pd<1e-8 or qd<1e-12 or abs(pd-row['feedback']['max_pressure_difference_pa'])>1e-15 or abs(qd-row['feedback']['max_channel_flow_difference_m3_s'])>1e-18:issues.append('feedback '+name)
    gates={'complete':len(series)==4};comparisons={}
    if len(series)==4:
        coarse=difference(series[.0005],series[.00025]);fine=difference(series[.00025],series[.000125]);comparisons={'coarse':coarse,'fine':fine};gates.update({'time_absolute':fine<=.02,'time_nonincreasing':fine<=coarse})
        if gates!=run['gates'] or abs(coarse-run['comparisons']['coarse'])>1e-12 or abs(fine-run['comparisons']['fine'])>1e-12:issues.append('gates')
    checks.update({'no_issues':not issues,'gates':all(gates.values()),'field_mass':peak['field_mass_kg']<1e-15,'pressure':peak['pressure_pa']<1e-10,
      'global_ledger':peak['global_ledger_kg']<1e-15,'channel_ledger':peak['channel_ledger_kg']<1e-15,'source_ledger':peak['source_residual_m3']<1e-18,
      'network_ledger':peak['network_ledger_m3']<1e-18,'vessel_field_volume':peak['vessel_field_volume_m3']<1e-18,'circuit_ledger':peak['circuit_ledger_m3']<1e-18,'resistive_ports':peak['port_resistance_pa']<=1e-6,'collision_source':peak['collision_source_relative']<=1e-8,'campaign':run['passed']})
    result={'schema':'pressure-channel-circulation-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'peak':peak,'gates':gates,'comparisons':comparisons,'feedback':feedback,
      'campaign_sha256':sha(RUN/'results.json'),'audit_sha256':sha(Path(__file__)),'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-circulation-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
