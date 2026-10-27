#!/usr/bin/env python3
"""Record reproducible local Rust checks for the synthetic shunt comparison."""
import argparse,hashlib,json,shutil,subprocess,time
from pathlib import Path

def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main(out):
    out.mkdir(parents=True,exist_ok=False)
    paths=[Path('Cargo.toml'),Path('Cargo.lock'),Path(__file__).resolve().relative_to(Path.cwd().resolve())]
    for name in ('hemo-core','hemo-solver-0d'):
        paths += [p for p in (Path('crates')/name).rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        commands.extend([(f'fmt-{version}',['cargo','+'+version,'fmt','--all','--','--check']),
           (f'test-{version}',['cargo','+'+version,'test','-p','hemo-solver-0d','--offline','--locked']),
           (f'clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-solver-0d','--all-targets','--offline','--locked','--','-D','warnings'])])
    commands.append(('workspace-check',['cargo','+1.99.0','check','--workspace','--offline','--locked']))
    rows=[]
    for name,cmd in commands:
        start=time.monotonic();p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
        stdout=out/(name+'.stdout');stderr=out/(name+'.stderr');stdout.write_bytes(p.stdout);stderr.write_bytes(p.stderr)
        rows.append({'name':name,'command':cmd,'exit_code':p.returncode,'wall_s':time.monotonic()-start,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)})
        print(json.dumps({'name':name,'exit_code':p.returncode}),flush=True)
        if p.returncode:break
    passed=len(rows)==len(commands) and all(x['exit_code']==0 for x in rows) and all(sha(Path(p))==h for p,h in hashes.items())
    with (out/'checks.json').open('x') as f:json.dump({'passed':passed,'source_sha256':hashes,'commands':rows},f,indent=2);f.write('\n')
    return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
