#!/usr/bin/env python3
"""Check a continued run against the earlier source-pinned uninterrupted fixture."""
import json,sys
from pathlib import Path

def main():
    current,prior,out=map(Path,sys.argv[1:4]);a=json.loads(current.read_text());b=json.loads(prior.read_text())
    if a['topology']['mode']!='replacement-cauchy-preloaded' or b['topology']['mode']!='replacement-cauchy-preloaded' or a['batch_partition']!=[5,5]:raise ValueError('unexpected fixture')
    keys=('topology','initial','final','usage','held_load_restart','port_traction_offsets')
    checks={k:a[k]==b[k] for k in keys}
    checks['steps']=len(a['steps'])==len(b['steps']) and all(all(k in x and x[k]==v for k,v in y.items()) for x,y in zip(a['steps'],b['steps']))
    if not all(checks.values()):raise ValueError('regression mismatch '+str(checks))
    result={'checks_passed':True,'checks':checks,'scope':'10-step preloaded synthetic cardiac startup compared to the earlier unbatched source-pinned run'}
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
