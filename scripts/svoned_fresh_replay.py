#!/usr/bin/env python3
"""Synthetic, fixture-specific research probe: fresh-process svOneD trials.

Not a security sandbox or a patient-data or clinical interface.
"""
from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import threading

FIXTURE_SHA256='1a59e532ec9e40400693d38819d3710f22cac86900e8764c644921fa0b3b75d3'
MAX_WINDOWS=32
MAX_LOG=16*1024*1024
WALL_SECONDS=15
CHILD=r'''
import os, resource, sys
resource.setrlimit(resource.RLIMIT_CPU,(10,11))
resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
resource.setrlimit(resource.RLIMIT_FSIZE,(16*1024**2,16*1024**2))
resource.setrlimit(resource.RLIMIT_NOFILE,(64,64))
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
os.execv(sys.argv[1],sys.argv[1:])
'''


def file_digest(path,maximum):
    path=Path(path)
    if path.stat().st_size>maximum:raise ValueError('artifact size limit')
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_log(raw,count,ends):
    if len(raw)>MAX_LOG:raise RuntimeError('solver log limit')
    text=raw.decode('utf-8',errors='strict')
    if 'Error: Newton not converged' in text or 'replay error:' in text:raise RuntimeError('solver did not converge')
    records=[]
    for line in text.splitlines():
        if 'SVONED_REPLAY ' not in line:continue
        x=json.loads(line.split('SVONED_REPLAY ',1)[1])
        i=len(records)
        if i>=count or x['index']!=i or len(x['solution'])!=102:raise RuntimeError('malformed replay output')
        values=x['solution'];bc=x['boundary'];t=x['time']
        if not all(type(v) in (int,float) and math.isfinite(v) for v in values+[bc,t]):raise RuntimeError('nonfinite replay output')
        if any(v<=0 for v in values[::2]):raise RuntimeError('nonpositive area')
        if abs(t-(i+1)*0.002)>1e-12 or abs(values[1]-ends[i])>1e-10:raise RuntimeError('unexpected time or inlet flow')
        records.append((float(t),float(bc),tuple(float(v) for v in values)))
    if len(records)!=count:raise RuntimeError('incomplete replay output')
    return records


@dataclass(frozen=True,eq=False)
class Trial:
    """Opaque candidate; flow is cm3/s, boundary pressure is dyn/cm2."""
    generation:int
    flow_end:float
    result:tuple


class FreshReplay:
    def __init__(self,worker,library,fixture,*,worker_sha256,library_sha256):
        if sys.platform!='linux':raise ValueError('Linux required')
        self._worker=Path(worker).resolve(strict=True);self._library=Path(library).resolve(strict=True)
        self._worker_hash=worker_sha256;self._library_hash=library_sha256
        self._fixture=Path(fixture).read_bytes()
        if len(self._fixture)>1_000_000 or hashlib.sha256(self._fixture).hexdigest()!=FIXTURE_SHA256:raise ValueError('unsupported fixture')
        self._verify_artifacts()
        self._history=[];self._results=[];self._pending=[];self._generation=0
        self._lock=threading.Lock()

    def _verify_artifacts(self):
        if file_digest(self._worker,64*1024*1024)!=self._worker_hash:raise ValueError('worker hash changed')
        if file_digest(self._library,64*1024*1024)!=self._library_hash:raise ValueError('library hash changed')

    @property
    def committed_flows(self):
        with self._lock:return tuple(self._history)

    def trial(self,flow_end):
        with self._lock:
            if type(flow_end) not in (float,int) or not math.isfinite(flow_end) or abs(flow_end)>100:raise ValueError('flow outside research bounds')
            if len(self._history)>=MAX_WINDOWS:raise ValueError('window limit')
            self._verify_artifacts()
            ends=self._history+[float(flow_end)]
            stdin=(str(len(ends))+'\n'+'\n'.join(repr(x) for x in ends)+'\n').encode()
            with tempfile.TemporaryDirectory(prefix='heart-svoned-replay-') as name:
                tmp=Path(name);fixture=tmp/'fixture.in';fixture.write_bytes(self._fixture)
                with (tmp/'solver.log').open('wb') as output:
                    try:
                        result=subprocess.run([sys.executable,'-I','-c',CHILD,str(self._worker),str(self._library),str(fixture)],
                            input=stdin,stdout=output,stderr=subprocess.STDOUT,cwd=tmp,timeout=WALL_SECONDS,
                            env={'PATH':os.defpath,'OMP_NUM_THREADS':'1'},check=False)
                    except subprocess.TimeoutExpired as exc:raise RuntimeError('solver timed out') from exc
                if result.returncode!=0:raise RuntimeError('solver process failed')
                rows=parse_log((tmp/'solver.log').read_bytes(),len(ends),ends)
            if rows[:-1]!=self._results:raise RuntimeError('committed replay diverged')
            t=Trial(self._generation,float(flow_end),rows[-1]);self._pending.append(t)
            return t

    def _take(self,candidate):
        if not isinstance(candidate,Trial) or candidate.generation!=self._generation or not any(x is candidate for x in self._pending):
            raise ValueError('foreign, stale or discarded trial')

    def reject(self,candidate):
        with self._lock:
            self._take(candidate);self._pending=[x for x in self._pending if x is not candidate]

    def commit(self,candidate):
        with self._lock:
            self._take(candidate)
            self._history.append(candidate.flow_end);self._results.append(candidate.result)
            self._generation+=1;self._pending.clear()
