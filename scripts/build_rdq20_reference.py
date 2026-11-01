#!/usr/bin/env python3
"""Build the authors' pinned RDQ20-MF model; change only its JSON constructor."""
import argparse
import difflib
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

from verify_upstream_build_source import verify

ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/'docs/evidence/rdq20-reference-source.json'
JSON_HEADER_SHA256='aaf127c04cb31c406e5b04a63f1ae89369fccde6d8fa7cdda1ed4f32dfc5de63'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def adapt_json_reader(original):
    old='#include <boost/property_tree/json_parser.hpp>\n#include <boost/property_tree/ptree.hpp>'
    assert original.count(old)==1
    text=original.replace(old,'#include <nlohmann/json.hpp>\n#include <fstream>')
    old='  boost::property_tree::ptree root;\n  boost::property_tree::read_json(parameters_file, root);'
    assert text.count(old)==1
    text=text.replace(old,'  nlohmann::json root;\n  std::ifstream parameters_input(parameters_file);\n  parameters_input >> root;')
    pattern=r'root.get_child\("([^\"]+)"\)\s*\.get_child\("([^\"]+)"\)\s*\.get_value<double>\(\)'
    text,count=re.subn(pattern,lambda m:'root.at("'+m[1]+'").at("'+m[2]+'").get<double>()',text)
    assert count==16
    marker='void model_RDQ20_MF::solve_time_step'
    assert original.count(marker)==text.count(marker)==1
    assert original[original.index(marker):]==text[text.index(marker):]
    return text


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('svmp_source',type=Path);p.add_argument('json_include',type=Path)
    p.add_argument('new_output',type=Path);args=p.parse_args()
    manifest=json.loads(MANIFEST.read_bytes());source=ROOT/'examples/rdq20-reference'
    for item in manifest['files']:
        raw=(source/item['path']).read_bytes()
        assert len(raw)==item['size'] and hashlib.sha256(raw).hexdigest()==item['sha256']
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==item['git_blob_sha1']
    header_source=verify(ROOT/'docs/evidence/svmultiphysics-build-source-manifest.json',args.svmp_source)
    assert sha(args.json_include/'nlohmann/json.hpp')==JSON_HEADER_SHA256
    os.umask(0o077);out=args.new_output.resolve();out.mkdir()
    (out/'original').mkdir();(out/'effective').mkdir()
    for item in manifest['files']:
        target=out/'original'/item['path'];target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(source/item['path'],target)
        if item['path'].startswith('models_cpp/'):
            shutil.copyfile(target,out/'effective'/target.name)
    original=(out/'original/models_cpp/model_RDQ20_MF.cpp').read_text()
    effective=adapt_json_reader(original)
    (out/'effective/model_RDQ20_MF.cpp').write_text(effective)
    (out/'json-reader-only.patch').write_text(''.join(difflib.unified_diff(original.splitlines(True),effective.splitlines(True),fromfile='original/model_RDQ20_MF.cpp',tofile='effective/model_RDQ20_MF.cpp')))
    shutil.copyfile(ROOT/'scripts/rdq20_point_probe.cpp',out/'point_probe.cpp')
    command=['c++','-std=c++17','-O2','-I',str(out/'effective'),'-I',str(args.svmp_source.resolve()/'Code/ThirdParty/eigen/include/eigen3'),
             '-I',str(args.json_include.resolve()),str(out/'point_probe.cpp'),str(out/'effective/model_RDQ20_MF.cpp'),str(out/'effective/sarcomere.cpp'),'-o',str(out/'point_probe')]
    record={'schema':'heart-rdq20-reference-build-v1','status':'failed','source_manifest_sha256':sha(MANIFEST),
        'source_revision':manifest['revision'],'native_header_source':header_source,'json_header_sha256':JSON_HEADER_SHA256,
        'builder_sha256':sha(Path(__file__)),
        'json_header_source':{'repository':'nlohmann/json','tag':'v3.12.0','path':'single_include/nlohmann/json.hpp','git_blob_sha1':'82d69f7c5d044c9887c96b90c97f5639083ecd14','bytes':953436},
        'effective_model_cpp_sha256':sha(out/'effective/model_RDQ20_MF.cpp'),'bridge_sha256':sha(out/'point_probe.cpp'),
        'json_reader_patch_sha256':sha(out/'json-reader-only.patch'),'numerical_model_functions_byte_identical':True,
        'compiler_version':subprocess.check_output(['c++','--version'],text=True,timeout=10).splitlines()[0],
        'command':command,'scope':'authors C++ local active-stress model with constructor-only JSON parser substitution; shared Eigen dependency, not independent continuum/EP or clinical validation'}
    with (out/'build.log').open('x') as log:
        result=subprocess.run(['prlimit','--cpu=90','--as=4294967296','--fsize=134217728','--core=0','--',*command],stdout=log,stderr=subprocess.STDOUT,timeout=120)
    record['exit_code']=result.returncode;record['build_log_sha256']=sha(out/'build.log')
    if result.returncode==0:
        record['native_header_source_after_build']=verify(ROOT/'docs/evidence/svmultiphysics-build-source-manifest.json',args.svmp_source)
        assert record['native_header_source_after_build']==header_source
        record['effective_source_sha256']={p.name:sha(p) for p in sorted((out/'effective').iterdir()) if p.is_file()}
        record['binary_sha256']=sha(out/'point_probe');record['status']='completed'
    (out/'build.json').write_text(json.dumps(record,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'status':record['status'],'binary_sha256':record.get('binary_sha256')}))
    raise SystemExit(0 if record['status']=='completed' else 1)


if __name__=='__main__':main()
