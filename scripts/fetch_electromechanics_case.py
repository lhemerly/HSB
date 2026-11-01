#!/usr/bin/env python3
"""Fetch the fixed public native electromechanics case and verify every byte."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import subprocess

ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/'docs/evidence/svmultiphysics-electromechanics-reference.json'


def descriptors():
    raw=MANIFEST.read_bytes();manifest=json.loads(raw)
    assert manifest['repository']=='SimVascular/svMultiPhysics' and manifest['revision']=='100b5ac4ea54e501e7750efb669339c63963fc14'
    assert len(manifest['files'])==11
    for name,item in manifest['files'].items():
        p=PurePosixPath(name)
        assert not p.is_absolute() and '..' not in p.parts and p.as_posix()==name
        assert 0<item['size']<=2_000_000
    assert sum(v['size'] for v in manifest['files'].values())<6_000_000
    return raw,manifest


def verify(root):
    raw,manifest=descriptors()
    for name,item in manifest['files'].items():
        data=(root/name).read_bytes()
        assert len(data)==item['size'] and hashlib.sha256(data).hexdigest()==item['sha256'],name
    return {'case_manifest_sha256':hashlib.sha256(raw).hexdigest(),'files':len(manifest['files']),
            'bytes':sum(v['size'] for v in manifest['files'].values()),'revision':manifest['revision']}


def retain_case(source,target):
    _,manifest=descriptors();target.mkdir()
    for name,item in manifest['files'].items():
        raw=(source/name).read_bytes()
        assert len(raw)==item['size'] and hashlib.sha256(raw).hexdigest()==item['sha256']
        path=target/name;path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('xb') as f:f.write(raw)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('new_output',type=Path);args=p.parse_args()
    _,manifest=descriptors();args.new_output.mkdir(mode=0o700)
    for name,item in manifest['files'].items():
        host='https://media.githubusercontent.com/media/' if item.get('lfs') else 'https://raw.githubusercontent.com/'
        url=host+manifest['repository']+'/'+manifest['revision']+'/'+manifest['upstream_prefix']+name
        target=args.new_output/name;target.parent.mkdir(parents=True,exist_ok=True)
        part=target.with_name(target.name+'.part')
        subprocess.run(['curl','--fail','--location','--max-time','60','--max-filesize',str(item['size']),url,'--output',str(part)],check=True,timeout=65)
        raw=part.read_bytes()
        assert len(raw)==item['size'] and hashlib.sha256(raw).hexdigest()==item['sha256'],name
        part.rename(target)
    print(json.dumps(verify(args.new_output)))


if __name__=='__main__':main()
