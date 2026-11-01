#!/usr/bin/env python3
"""Build a local bundle from the already downloaded pinned public pipe case."""
from pathlib import Path
import shutil
import sys
from verify_svmultiphysics_pipe_inputs import ALLOWED, verify

if len(sys.argv) != 3:
    raise SystemExit('usage: build_svmultiphysics_pipe_bundle.py CASE_DIRECTORY NEW_BUNDLE_DIRECTORY')
case, destination = map(Path, sys.argv[1:])
root = Path(__file__).resolve().parent.parent
manifest = root/'docs/evidence/svmultiphysics-pipe-reference.json'
verify(manifest, case, strict=False)
destination.mkdir(mode=0o700, parents=False, exist_ok=False)
(destination/'scripts').mkdir()
for name in sorted(ALLOWED):
    target = destination/'case'/name
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(case/name,target)
shutil.copyfile(manifest,destination/'manifest.json')
shutil.copyfile(root/'docs/licenses/svmultiphysics-LICENSE.txt',destination/'LICENSE-svMultiPhysics.txt')
shutil.copyfile(root/'docs/svmultiphysics-offline-bundle-readme.txt',destination/'README.txt')
for name in ('verify_svmultiphysics_pipe_inputs.py','run_svmultiphysics_pipe_offline.sh','compare_svmultiphysics_upstream_run.py','vtk_inline_reference.py','vtk_stream_reference.py'):
    shutil.copyfile(root/'scripts'/name,destination/'scripts'/name)
print('prepared',verify(destination/'manifest.json',destination/'case'),'verified input files in',destination)
