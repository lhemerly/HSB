#!/usr/bin/env python3
"""Independent scalar reconstruction and exact paired replay check."""
import json, statistics, struct, sys
from pathlib import Path
from sparse_reservoir_limited import sha
O=[0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
W=[struct.unpack('<f',struct.pack('<f',x))[0] for x in ([1/3]+[1/18]*6+[1/36]*12)]
def values(path,fmt):
    data=path.read_bytes();size=struct.calcsize(fmt);assert len(data)%size==0
    return [v[0] for v in struct.iter_unpack(fmt,data)]
def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);dirs=[root/f'{mode}-{i}' for i in range(1,4) for mode in ('two','preview')]
    assert len({sha(p/'final.bin') for p in dirs})==1
    assert len({sha(p/'history.json') for p in dirs})==1
    assert len({sha(p/'initial.f32') for p in dirs})==1
    assert len({sha(p/'pull.u32') for p in dirs})==1
    assert len({sha(p/'ports.u32') for p in dirs})==1
    ref=dirs[0];report=json.loads((ref/'report.json').read_text());g=values(ref/'initial.f32','<f');pull=values(ref/'pull.u32','<I');marker=values(ref/'ports.u32','<I');n=len(marker)
    assert report['cells']==n and len(g)==19*n and len(pull)==19*n and all(i<len(g) for i in pull)
    ports={int(p['port_id']):0.0 for p in report['preview']};counts={p:0 for p in ports}
    for i in range(n):
        if marker[i]!=0xffffffff:continue
        for q in range(19):
            src=pull[19*i+q];pid=marker[src//19]
            if pid!=0xffffffff:
                assert pid in ports
                ports[pid]+=(g[src]+W[q])-(g[19*i+O[q]]+W[O[q]])
                counts[pid]+=1
    massscale=report['density']*report['spacing']**3
    errors={}
    for port in report['preview']:
        pid=int(port['port_id']);mass=-ports[pid]*massscale
        assert counts[pid]>0 and abs(port['mass_kg']-mass)<1e-22
        flow=mass/report['density']/report['timestep'];assert abs(flow-port['nominal_m3_s'])<1e-22
        errors[str(pid)]={'links':counts[pid],'mass_error_kg':abs(port['mass_kg']-mass)}
    history=json.loads((ref/'history.json').read_text());assert len(history)==123 and all(row['probe_difference']==0 for row in history)
    elapsed={mode:[json.loads((root/f'{mode}-{i}'/'report.json').read_text())['solve_seconds'] for i in range(1,4)] for mode in ('two','preview')}
    result={'schema':'sparse-transfer-preview-audit-v1','status':'passed','exact_final_checkpoint_sha256':sha(ref/'final.bin'),'exact_history_sha256':sha(ref/'history.json'),'independent_link_sums':errors,'solve_seconds':elapsed,'median_seconds':{k:statistics.median(v) for k,v in elapsed.items()},'limitations':'Synthetic aligned CPU case only; timings are single-machine observations, not clinical or general boundary validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
