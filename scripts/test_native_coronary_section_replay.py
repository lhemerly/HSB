#!/usr/bin/env python3
"""Check native example request rejection before loading any VTU."""
import argparse
import copy
import json
import subprocess
from pathlib import Path


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--binary',type=Path,required=True);parser.add_argument('--request',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False); base=json.loads(args.request.read_text());cases=[]
    variants=[]
    bad=copy.deepcopy(base);bad['schema']='bad';variants.append(('schema',bad,'invalid section reference request'))
    bad=copy.deepcopy(base);bad['velocity_to_m_s']=0.;variants.append(('scale',bad,'invalid section reference request'))
    bad=copy.deepcopy(base);bad['sections'][1]['name']=bad['sections'][0]['name'];variants.append(('duplicate-section',bad,'invalid section reference request'))
    bad=copy.deepcopy(base);bad['snapshots'][1]['id']=bad['snapshots'][0]['id'];variants.append(('duplicate-snapshot',bad,'invalid section reference request'))
    bad=copy.deepcopy(base);bad['unknown_field']=True;variants.append(('unknown-field',bad,'unknown field'))
    for name,request,expected in variants:
        path=args.output/(name+'.json');path.write_text(json.dumps(request));out=args.output/(name+'.out.json')
        p=subprocess.run([str(args.binary.resolve()),str(args.output/'absent.vtu'),str(path),str(out)],capture_output=True,text=True,timeout=10)
        assert p.returncode!=0 and expected in p.stderr and not out.exists()
        cases.append({'name':name,'exit_code':p.returncode,'expected_rejection_observed':True})
    target=args.output/'existing.json';target.write_text('existing sentinel\n')
    p=subprocess.run([str(args.binary.resolve()),str(args.output/'absent.vtu'),str(args.request),str(target)],capture_output=True,text=True,timeout=10)
    assert p.returncode!=0 and 'output must not exist' in p.stderr and target.read_text()=='existing sentinel\n'
    cases.append({'name':'existing-output','exit_code':p.returncode,'expected_rejection_observed':True})
    (args.output/'results.json').write_text(json.dumps({'passed':True,'cases':cases},indent=2)+'\n');print(json.dumps({'passed':True,'cases':len(cases)}))


if __name__=='__main__':main()
