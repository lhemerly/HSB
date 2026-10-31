#!/usr/bin/env python3
"""Independently parse and check fixed compact checkpoint replay envelopes."""
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

FMT='<8sII32sQQQQdd';HEADER=struct.calcsize(FMT)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def f32(x):return struct.unpack('<f',struct.pack('<f',x))[0]
W=[f32(1/3)]+[f32(1/18)]*6+[f32(1/36)]*12
def decode(path,expected_step):
    data=path.read_bytes()
    if len(data)<HEADER+32 or hashlib.sha256(data[:-32]).digest()!=data[-32:]:raise ValueError('checksum/truncation')
    magic,version,flags,fingerprint,count,steps,nvol,nnet,reference,accumulated=struct.unpack_from(FMT,data)
    if magic!=b'HEMOSM01' or version!=1 or flags!=0 or count!=8**3*19 or steps!=expected_step or nvol!=2 or nnet!=8+16*16:
        raise ValueError('checkpoint header')
    if HEADER+count*4+nvol*8+nnet+32!=len(data) or not math.isfinite(reference) or reference<=0 or not math.isfinite(accumulated) or accumulated<0:
        raise ValueError('checkpoint size or ledger')
    pop=struct.unpack_from('<'+'f'*count,data,HEADER)
    if any(not math.isfinite(x) or x+W[i%19]<=0 for i,x in enumerate(pop)):raise ValueError('checkpoint populations')
    at=HEADER+count*4;vol=struct.unpack_from('<'+'d'*nvol,data,at);at+=8*nvol
    if any(not math.isfinite(v) or v<=0 for v in vol):raise ValueError('checkpoint volumes')
    time=struct.unpack_from('<d',data,at)[0];at+=8
    cells=struct.unpack_from('<'+'d'*(16*2),data,at)
    if not math.isfinite(time) or abs(time-steps*.12/91.)>1e-14 or any(not math.isfinite(x) for x in cells) or any(cells[i]<=0 for i in range(0,len(cells),2)):
        raise ValueError('network cells or clock')
    return {'steps':steps,'fingerprint':fingerprint.hex(),'populations':count,'volumes_m3':list(vol),'network_time_s':time,
            'reference_interior_mass_kg':reference,'accumulated_absolute_collision_kg':accumulated,'sha256':sha(path)}
def main():
    if len(sys.argv)!=3:raise ValueError('usage: audit_sparse_multiscale_checkpoint.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);results={}
    for mode in ('legacy','corrected'):
        partial=decode(root/(mode+'.checkpoint'),3);full=decode(root/(mode+'-writer')/'final.bin',8);restored=decode(root/(mode+'-reader')/'final.bin',8)
        if full['sha256']!=restored['sha256'] or full['fingerprint']!=partial['fingerprint'] or partial['reference_interior_mass_kg']!=full['reference_interior_mass_kg'] or partial['accumulated_absolute_collision_kg']>full['accumulated_absolute_collision_kg']:
            raise ValueError('cross-process replay '+mode)
        results[mode]={'partial':partial,'final':full,'cross_process_exact':True}
    if results['legacy']['partial']['fingerprint']==results['corrected']['partial']['fingerprint']:raise ValueError('collision modes not bound')
    result={'schema':'sparse-multiscale-checkpoint-audit-v1','status':'passed','cases':results,
            'limitations':'Synthetic CPU checkpoint mechanism only; digest is not authentication, selected sources are not full dependency closure, and no physiological or clinical validity is established.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print('separate-process envelopes parsed and exact replay verified')
if __name__=='__main__':main()
