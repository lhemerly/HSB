#!/usr/bin/env python3
"""Check the final rejected fluid Newton search in a synthetic coupled trace."""
import json,math,re,sys
from pathlib import Path

SEARCH=re.compile(r'^SEARCH time=(\S+) solve=(\d+) alpha=(\S+) previous=(\S+) next=(\S+)$')
FAILURE=re.compile(r'^PRESSURE_FAILURE trial=(\d+) error=Numerical\("P2 Newton line search"\)$')

def audit(path):
    rows=[];failure=None
    for line in path.read_text(encoding='utf-8').splitlines():
        match=SEARCH.fullmatch(line)
        if match:
            time,solve,alpha,previous,nxt=match.groups();row={'time_s':float(time),'solve':int(solve),'alpha':float(alpha),'previous':float(previous),'next':float(nxt)}
            if not all(math.isfinite(row[k]) for k in ('time_s','alpha','previous','next')) or row['alpha']<=0 or row['previous']<=0:raise ValueError('invalid trace row')
            rows.append(row)
        else:
            match=FAILURE.fullmatch(line)
            if match:failure=int(match.group(1))
    if not rows or failure is None:raise ValueError('missing failure')
    t=rows[-1]['time_s'];s=rows[-1]['solve'];tail=[]
    for row in reversed(rows):
        if row['time_s']!=t or row['solve']!=s:break
        tail.append(row)
    tail.reverse()
    if len(tail)!=8 or any(abs(b['alpha']-a['alpha']/2)>1e-15 for a,b in zip(tail,tail[1:])) or any(row['next']<row['previous'] for row in tail):
        raise ValueError('unexpected rejected search sequence')
    return {'checks_passed':True,'time_s':t,'pressure_trial':failure,'newton_solve':s,'trials':len(tail),
            'previous_residual_n':tail[0]['previous'],'last_alpha':tail[-1]['alpha'],'last_residual_n':tail[-1]['next'],
            'minimum_trial_residual_n':min(x['next'] for x in tail),'all_trials_rejected':True,
            'scope':'single synthetic failed fluid trial; not full-cycle or clinical validation'}

if __name__=='__main__':
    source,out=map(Path,sys.argv[1:3]);r=audit(source)
    with out.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(r,allow_nan=False))
