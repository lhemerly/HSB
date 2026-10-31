#!/usr/bin/env python3
"""Qualify smooth-pulse linear cell averages on four synthetic tube grids."""
import hashlib,json,math,sys
from pathlib import Path
import numpy as np
import reference_svoned_pulse_linear as base
import reference_svoned_pulse_linear_cells_deep as deep

SIZES=(100,200,400,800); TIMES=tuple(.005*i for i in range(1,21)); T=.1; PEAK=5e-7
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def waveform(s):
    omega=2*math.pi/T
    return .5*PEAK*(1-np.exp(-s*T))*(1/s-s/(s*s+omega*omega))
def response(s):
    xx=np.concatenate([(.1/n)*(np.arange(n)+.5) for n in SIZES]);dx=np.concatenate([np.full(n,.1/n) for n in SIZES])
    z=base.RHO/base.A*(s+base.DRAG);y=2*base.A/base.K*s;g=np.sqrt(z*y);u=g*dx/2;factor=np.sinh(u)/u;p,q=base.transfer(s,xx)
    return np.concatenate((p*factor*waveform(s),q*factor*waveform(s)))
def main(out):
    e=json.loads(Path('docs/evidence/svoned-pulse-linear-full-profile.json').read_text())['source_sha256']
    for p in (Path(base.__file__),Path(deep.__file__)):
        if sha(p)!=e['scripts/'+p.name]:raise ValueError('prior source hash mismatch')
    settings={'deeper':(22.,2048,1024),'deepest':(22.,4096,2048)}
    data={k:[deep.invert(response,t,v).tolist() for t in TIMES] for k,v in settings.items()}
    a=np.asarray(data['deeper']);b=np.asarray(data['deepest']);count=sum(SIZES)
    dp=float(np.max(np.abs(a[:,:count]-b[:,:count])));dq=float(np.max(np.abs(a[:,count:]-b[:,count:])))
    def quadrature(n,s):
        nodes,weights=np.polynomial.legendre.leggauss(n);ts=(nodes+1)*T/2;flow=PEAK/2*(1-np.cos(2*math.pi*ts/T))
        return T/2*np.sum(weights*flow*np.exp(-s*ts))
    volume=float(quadrature(256,0.).real);points=(80+0j,300+500j,500+3000j)
    transform_errors={str(s):float(abs(waveform(s)-quadrature(256,s))) for s in points}
    quadrature_changes={str(s):float(abs(quadrature(128,s)-quadrature(256,s))) for s in points}
    checks={'finite':bool(np.isfinite(b).all()),'pressure_inversion':dp<.005,'flow_inversion':dq<5e-11,'volume':abs(volume-PEAK*T/2)<1e-20,'transform':max(transform_errors.values())<1e-16,'quadrature_refinement':max(quadrature_changes.values())<1e-16}
    r={'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'sizes':SIZES,'times_s':TIMES,'settings':settings,'pressure_inversion_pa':dp,'flow_inversion_m3_s':dq,'volume_m3':volume,'transform_quadrature_errors':transform_errors,'quadrature_changes':quadrature_changes,'rows':data,'layout':'Each time: pressures on 100,200,400,800 then flows on those grids, ascending cell index.','limitations':'Linearized synthetic model, not clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','checks','pressure_inversion_pa','flow_inversion_m3_s','volume_m3','transform_quadrature_errors')}))
    if r['status']!='qualified':raise SystemExit('reference failed; comparison withheld')
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('usage: reference_svoned_pulse_smooth.py NEW_REPORT')
    main(Path(sys.argv[1]))
