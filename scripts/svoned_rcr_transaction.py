#!/usr/bin/env python3
"""Experimental process-isolated transaction adapter for three synthetic fixtures.

Native units are cgs. Not a security sandbox, clinical interface or patient-data path.
"""
from dataclasses import dataclass
import hashlib
import math
import os
from pathlib import Path
import select
import subprocess
import tempfile
import threading
import time

FIXTURE_SHA256='1a59e532ec9e40400693d38819d3710f22cac86900e8764c644921fa0b3b75d3'
COMPLIANT_FIXTURE_SHA256='5d56593ac78b06670d928fced161da42c186e10c651406799e771f89489e05f4'
NATIVE_TIGHT_FIXTURE_SHA256='50818bc5bce86308d948914fd330c4989244fd11ddf044e382a59018564485fe'
SUPPORTED_FIXTURES=frozenset((FIXTURE_SHA256,COMPLIANT_FIXTURE_SHA256,NATIVE_TIGHT_FIXTURE_SHA256))
MAX_RESPONSE=16384


class OutcomeUnknown(RuntimeError):
    """The worker may have committed before communication failed; discard it."""


def digest(path,limit):
    p=Path(path)
    if not p.is_file() or not 0<p.stat().st_size<=limit:raise ValueError('artifact size')
    return hashlib.sha256(p.read_bytes()).hexdigest()


@dataclass(frozen=True,eq=False)
class Trial:
    time_seconds:float
    flow_cm3_s:float
    pressure_dyn_cm2:float
    vector:tuple


class Transaction:
    def __init__(self,worker,library,fixture,*,worker_sha256,library_sha256,timeout=5.,window_seconds=0.002):
        if not math.isfinite(timeout) or timeout<=0 or timeout>30:raise ValueError('timeout')
        if type(window_seconds) not in (float,int) or window_seconds not in (0.002,0.001,0.0005):raise ValueError('window size')
        self._window_seconds=float(window_seconds)
        worker=Path(worker).resolve(strict=True);library=Path(library).resolve(strict=True)
        if digest(worker,64*1024*1024)!=worker_sha256 or digest(library,64*1024*1024)!=library_sha256:raise ValueError('artifact hash')
        fixture=Path(fixture)
        if fixture.stat().st_size>1_000_000:raise ValueError('fixture size')
        raw=fixture.read_bytes()
        if hashlib.sha256(raw).hexdigest() not in SUPPORTED_FIXTURES:raise ValueError('unsupported fixture')
        self._timeout=timeout;self._lock=threading.Lock();self._buffer=b'';self._pending=None;self._closed=False;self._commits=0
        self._tmp=tempfile.TemporaryDirectory(prefix='heart-svoned-tx-');local=Path(self._tmp.name)/'fixture.in';local.write_bytes(raw)
        try:
            self._child=subprocess.Popen([str(worker),str(library),str(local),repr(self.window_seconds)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,cwd=self._tmp.name,env={'PATH':os.defpath,'OMP_NUM_THREADS':'1'},bufsize=0)
            os.set_blocking(self._child.stdin.fileno(),False);os.set_blocking(self._child.stdout.fileno(),False)
            self._state=self._parse(self._receive(),'READY')
            if self._state[:2]!=(0.,0.):raise RuntimeError('unexpected initial state')
        except Exception:
            self._dispose();raise

    def _dispose(self):
        self._closed=True
        child=getattr(self,'_child',None)
        if child is not None:
            if child.poll() is None:
                try:child.kill()
                except ProcessLookupError:pass
            try:child.wait(timeout=2)
            except subprocess.TimeoutExpired:pass
            if child.stdin:child.stdin.close()
            if child.stdout:child.stdout.close()
        tmp=getattr(self,'_tmp',None)
        if tmp is not None:tmp.cleanup()

    @property
    def window_seconds(self):
        return self._window_seconds

    def close(self):
        with self._lock:
            if not self._closed:self._dispose()

    def __enter__(self):return self
    def __exit__(self,*_):self.close()

    def _alive(self):
        if self._closed:raise RuntimeError('worker closed')
        if self._child.poll() is not None:self._dispose();raise RuntimeError('worker exited')

    def _send(self,command):
        self._alive();raw=(command+'\n').encode('ascii')
        if len(raw)>128:raise ValueError('command size')
        try:
            _,ready,_=select.select([],[self._child.stdin.fileno()],[],self._timeout)
            if not ready or os.write(self._child.stdin.fileno(),raw)!=len(raw):raise RuntimeError('worker write failure')
        except (OSError,ValueError) as exc:raise RuntimeError('worker write failure') from exc

    def _receive(self):
        deadline=time.monotonic()+self._timeout
        while b'\n' not in self._buffer:
            remaining=deadline-time.monotonic()
            if remaining<=0:raise RuntimeError('worker timeout')
            ready,_,_=select.select([self._child.stdout.fileno()],[],[],remaining)
            if not ready:raise RuntimeError('worker timeout')
            part=os.read(self._child.stdout.fileno(),MAX_RESPONSE+1)
            if not part:raise RuntimeError('worker closed protocol')
            self._buffer+=part
            if len(self._buffer)>MAX_RESPONSE:raise RuntimeError('worker response limit')
        line,self._buffer=self._buffer.split(b'\n',1)
        try:return line.decode('ascii')
        except UnicodeError as exc:raise RuntimeError('worker protocol encoding') from exc

    @staticmethod
    def _parse(line,kind):
        pieces=line.split()
        if len(pieces)!=106 or pieces[0]!=kind:raise RuntimeError('worker protocol')
        try:values=tuple(float(x) for x in pieces[1:])
        except ValueError as exc:raise RuntimeError('worker protocol') from exc
        if not all(math.isfinite(x) for x in values) or any(a<=0 for a in values[3::2]):raise RuntimeError('invalid native result')
        return values[:3]+(values[3:],)

    def _exchange(self,command):
        try:self._send(command);return self._receive()
        except Exception:
            self._dispose();raise

    def state(self):
        with self._lock:
            try:
                state=self._parse(self._exchange('STATE'),'STATE')
                if state!=self._state:raise RuntimeError('committed state mismatch')
                return state
            except Exception:
                if not self._closed:self._dispose()
                raise

    def trial(self,flow_end):
        with self._lock:
            if self._pending is not None:raise ValueError('trial already pending')
            if self._commits>=512:raise ValueError('window limit')
            if type(flow_end) not in (int,float) or not math.isfinite(flow_end) or abs(flow_end)>100:raise ValueError('flow bounds')
            try:
                line=self._exchange('TRY '+repr(float(flow_end)))
                if line=='FAIL':raise ArithmeticError('native solver rejected trial')
                candidate=self._parse(line,'TRIAL')
                if abs(candidate[0]-(self._state[0]+self.window_seconds))>1e-12 or candidate[1]!=float(flow_end) or abs(candidate[3][1]-float(flow_end))>1e-10:
                    raise RuntimeError('candidate time or inlet mismatch')
                t=Trial(*candidate);self._pending=t;return t
            except ArithmeticError:raise
            except Exception:
                if not self._closed:self._dispose()
                raise

    def _check_trial(self,t):
        if t is not self._pending or t is None:raise ValueError('stale or foreign trial')

    def reject(self,t):
        with self._lock:
            self._check_trial(t)
            try:
                if self._exchange('REJECT')!='OK':raise RuntimeError('worker protocol')
                self._pending=None
            except Exception:
                if not self._closed:self._dispose()
                raise

    def commit(self,t):
        with self._lock:
            self._check_trial(t)
            try:
                if self._exchange('COMMIT')!='OK':raise RuntimeError('worker protocol')
            except Exception as exc:
                if not self._closed:self._dispose()
                raise OutcomeUnknown('commit acknowledgement missing; worker discarded') from exc
            self._state=(t.time_seconds,t.flow_cm3_s,t.pressure_dyn_cm2,t.vector);self._pending=None;self._commits+=1
