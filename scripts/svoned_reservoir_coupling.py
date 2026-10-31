#!/usr/bin/env python3
"""Synthetic 0D compliant reservoir coupled to the fixture-specific svOneD worker."""
from dataclasses import dataclass
import math
import svoned_rcr_transaction as native

C0=0.001
R=1000.
FLOW_TOL=1e-6
MAX_ITER=32
QMAX=5.


@dataclass(frozen=True)
class Window:
    p0:float
    p1:float
    input0:float
    input1:float
    native0:tuple
    native1:tuple
    iterations:int
    residual:float
    closed:bool


class ReservoirCoupling:
    """Open synthetic system; units are cgs, not a clinical model."""
    def __init__(self,worker,*,flow_tolerance=FLOW_TOL):
        if type(flow_tolerance) not in (int,float) or flow_tolerance not in (1e-6,1e-8):raise ValueError('flow tolerance')
        self._flow_tolerance=float(flow_tolerance)
        self._worker=worker;self._dt=worker.window_seconds;self._pressure=0.;self._input=0.;self._failed=False
        if worker.state()[:2]!=(0.,0.):raise ValueError('native worker must be initial')

    def state(self):
        if self._failed:raise RuntimeError('coupled state unavailable')
        return self._pressure,self._input,self._worker.state()

    def advance(self,input1):
        if self._failed:raise RuntimeError('coupled state unavailable')
        if type(input1) not in (float,int) or not math.isfinite(input1) or not 0<=input1<=5:raise ValueError('input bounds')
        try:
            old=self._worker.state();p0=self._pressure;input0=self._input;q0=old[1]
            if q0<0:raise RuntimeError('invalid inlet flow')
            attempts=0
            def evaluate(q):
                nonlocal attempts
                attempts+=1
                candidate=self._worker.trial(q)
                p1=p0+self._dt/(2*C0)*(input0-q0+input1-q)
                residual=q-max(0.,(p1-candidate.pressure_dyn_cm2)/R)
                if not math.isfinite(p1) or not math.isfinite(residual):
                    self._worker.reject(candidate);raise RuntimeError('nonfinite coupling')
                return candidate,p1,residual
            trial,p1,f0=evaluate(0.)
            if abs(f0)<=self._flow_tolerance:
                closed=True;chosen=trial;residual=f0
            else:
                self._worker.reject(trial)
                if f0>=0:raise RuntimeError('invalid lower bracket')
                trial,p1,fhi=evaluate(QMAX)
                if abs(fhi)<=self._flow_tolerance:
                    closed=False;chosen=trial;residual=fhi
                else:
                    self._worker.reject(trial)
                    if fhi<=0:raise RuntimeError('invalid upper bracket')
                    lo=0.;hi=QMAX;chosen=None;closed=False
                    for _ in range(MAX_ITER-2):
                        mid=(lo+hi)/2
                        trial,p1,residual=evaluate(mid)
                        if abs(residual)<=self._flow_tolerance:
                            chosen=trial;break
                        self._worker.reject(trial)
                        if residual<0:lo=mid
                        else:hi=mid
                    if chosen is None:raise RuntimeError('coupling did not converge')
            result=Window(p0,p1,input0,float(input1),old,
                (chosen.time_seconds,chosen.flow_cm3_s,chosen.pressure_dyn_cm2,chosen.vector),attempts,residual,closed)
            self._worker.commit(chosen)
            self._pressure=p1;self._input=float(input1)
            return result
        except Exception:
            self._failed=True
            raise
