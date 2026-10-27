#!/usr/bin/env python3
"""Independent checkpoint envelope, data and separate-process replay audit."""
import hashlib,json,math,struct
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-circulation-checkpoint-v2';BASE=ROOT/'pressure-channel-circulation-v5';SEED=ROOT/'pressure-reservoir-holdout-v3/holdout-12-123/initial.f32'
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def decode(path,report):
    b=path.read_bytes();assert b[:8]==b'HEMOMC01' and hashlib.sha256(b[:-32]).digest()==b[-32:]
    version,flags=struct.unpack_from('<II',b,8);assert (version,flags)==(1,0)
    indices,clen,nlen,nvol=struct.unpack_from('<2Q3Q',b,48)[:2],*struct.unpack_from('<3Q',b,64)
    assert tuple(indices)==(0,1) and nvol==2 and 88+8*nvol+clen+nlen+32==len(b)
    volume=list(struct.unpack_from('<2d',b,88));assert volume==report['volumes_m3']
    cstart=88+8*nvol;channel=b[cstart:cstart+clen];assert channel[:8]==b'HEMORC01' and hashlib.sha256(channel[:-32]).digest()==channel[-32:]
    step=struct.unpack_from('<Q',channel,32)[0];h,dt,rho=struct.unpack_from('<3d',channel,40);ref,source=struct.unpack_from('<2d',channel,144)
    assert (ref,source)==(report['collision_source_reference_mass_kg'],report['collision_source_accumulated_kg'])
    assert [struct.unpack_from('<d',channel,80)[0],struct.unpack_from('<d',channel,112)[0]]==volume
    network=b[cstart+clen:cstart+clen+nlen];assert nlen==8+16*16
    time=struct.unpack_from('<d',network,0)[0];values=list(struct.iter_unpack('<2d',network[8:]));assert time==report['network_time_s'] and step*dt==report['time_s']
    assert [[x['area_m2'],x['flow_m3_s']] for x in report['final_cells']]==[list(x) for x in values]
    vessel=math.fsum(x[0] for x in values)*.01/16;assert abs(vessel-report['vessel_volume_m3'])<1e-18
    field=channel[168:-32];assert field==(path.parent/'channel.f32').read_bytes()
    density=(np.frombuffer(field,dtype='<f4').astype('f8').reshape(12,12,12,19)+W).sum(-1)
    mass=float(density[:,:,1:-1].sum()*rho*h**3);target=report['records'][-1]['channel_final_mass_kg'];assert abs(mass-target)<1e-15
    return {'fingerprint':b[16:48].hex(),'step':step,'time_s':time,'channel_mass_kg':mass,'vessel_volume_m3':vessel,'bytes':len(b)}
def main():
    run=json.loads((RUN/'results.json').read_text());base=json.loads((BASE/'results.json').read_text());prior=next(r for r in base['rows'] if r['name']=='dt-1');old=json.loads((BASE/'dt-1'/'report.json').read_text());issues=[]
    checks={'sources':all(sha(RUN/'sources'/p)==h and sha(p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256'],
      'baseline':base['passed'] and sha(BASE/'results.json')==run['baseline_campaign_sha256'] and sha(BASE/'dt-1'/'report.json')==run['baseline_report_sha256']==prior['report_sha256'] and sha(SEED)==run['seed_sha256']==base['seed_sha256'],
      'build':run['build']['exit_code']==0 and run['build']['resource_passed'],'runs':len(run['rows'])==3}
    reports={};parsed={}
    for row in run['rows']:
        name=row['name'];folder=RUN/name
        if not row['passed'] or not row['resource_passed'] or row['exit_code']!=0 or row['wall_s']>120 or row['peak_rss_kib']>2*1024**2:issues.append('run '+name);continue
        if any(sha(folder/f)!=h for f,h in row['files'].items()) or sha(RUN/(name+'.stdout'))!=row['stdout_sha256'] or sha(RUN/(name+'.stderr'))!=row['stderr_sha256']:issues.append('hash '+name)
        reports[name]=json.loads((folder/'report.json').read_text())
        try:parsed[name]=decode(folder/'state.bin',reports[name])
        except (AssertionError,ValueError,struct.error,KeyError) as e:issues.append('decode '+name+': '+str(e))
    if len(reports)==3 and len(parsed)==3:
        w=reports['whole'];a=reports['first'];b=reports['resume'];checks.update({'fingerprint':len({x['fingerprint'] for x in parsed.values()})==1,'split_steps':parsed['first']['step']==61 and parsed['resume']['step']==parsed['whole']['step']==123,
          'history':a['records']+b['records']==w['records']==old['records'],'checkpoint':sha(RUN/'resume'/'state.bin')==sha(RUN/'whole'/'state.bin'),
          'field':sha(RUN/'resume'/'channel.f32')==sha(RUN/'whole'/'channel.f32')==prior['final_sha256'],
          'cells':w['final_cells']==b['final_cells']==old['final_cells'],
          'final_state':all(w[k]==b[k] for k in ('time_s','network_time_s','volumes_m3','vessel_volume_m3','collision_source_reference_mass_kg','collision_source_accumulated_kg')),
          'ledger':w['collision_source_accumulated_kg']==old['collision_source_accumulated_kg'] and w['collision_source_reference_mass_kg']==old['collision_source_reference_mass_kg']})
    else:checks['complete']=False
    checks.update({'no_issues':not issues,'campaign':run['passed']})
    result={'schema':'pressure-channel-circulation-checkpoint-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'decoded':parsed,'campaign_sha256':sha(RUN/'results.json'),'audit_sha256':sha(Path(__file__)),'clinical_acceptance':False}
    Path('docs/evidence/pressure-channel-circulation-checkpoint-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
