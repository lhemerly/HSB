#!/usr/bin/env python3
"""Exercise the DICOM workflow through the installed stdio entry point."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import select
import subprocess
import time
import uuid

from analytic_fixture import create


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


class Replay:
    def __init__(self, process, output):
        self.process = process
        self.output = output
        self.events = []
        self.start = time.monotonic()
        self.counter = 0

    def rpc(self, method, params, notify=False):
        self.counter += 1
        message = dict(jsonrpc='2.0', method=method, params=params)
        if not notify:
            message['id'] = self.counter
        self.process.stdin.write((json.dumps(message) + '\n').encode())
        self.process.stdin.flush()
        if notify:
            return
        if not select.select([self.process.stdout], [], [], 120)[0]:
            raise TimeoutError(method)
        response = json.loads(self.process.stdout.readline())
        if response.get('id') != self.counter or 'error' in response:
            raise RuntimeError(response)
        return response['result']

    def tool(self, name, **arguments):
        response = self.rpc('tools/call', dict(name=name, arguments=arguments))
        data = response.get('structuredContent', {}).get('data', response)
        self.events.append(dict(elapsed_s=round(time.monotonic()-self.start, 3), tool=name,
                                arguments=arguments, data=data))
        if response.get('isError'):
            raise RuntimeError(response)
        return data

    def terminal(self, job):
        deadline = time.monotonic() + 1860
        next_update = time.monotonic() + 30
        while True:
            job = self.tool('inspect_dicom_job', job_id=job['job_id'])
            if job['status'] not in ('queued', 'running', 'processing', 'cancel_requested'):
                return job
            if time.monotonic() >= next_update:
                print(f"{job['kind']} {job['job_id']} {job['status']} at {time.monotonic()-self.start:.0f}s", flush=True)
                next_update = time.monotonic() + 30
            if time.monotonic() > deadline:
                raise TimeoutError(job['job_id'])
            time.sleep(1)


def run(args):
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = {**os.environ, 'HEMO_OWNER_ID': str(uuid.uuid4()), 'HEMO_DATA_DIRECTORY': str(out/'store')}
    if args.mode != 'offline':
        for key in ('HEMO_SEGMENTATION_WORKER', 'HEMO_SEGMENTATION_MODEL', 'HEMO_SEGMENTATION_PYTHON'):
            env.pop(key, None)
    if args.mode == 'analytic':
        scan, labels, manifest = create(out/'fixture')
    else:
        scan = args.scan.resolve(strict=True)
    with (out/'stderr.log').open('wb') as err, subprocess.Popen(
            [args.server.resolve(strict=True), '--stdio'], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=err, env=env) as process:
        r = Replay(process, out)
        try:
            r.rpc('initialize', dict(protocolVersion='2025-06-18', capabilities={},
                                     clientInfo=dict(name='HEART DICOM replay', version='1')))
            r.rpc('notifications/initialized', {}, notify=True)
            tools = {t['name'] for t in r.rpc('tools/list', {})['tools']}
            assert {'start_dicom_ingest','start_dicom_reconstruction','export_dicom_preview',
                    'inspect_dicom_job','cancel_dicom_job'} <= tools
            if args.mode == 'unavailable':
                pending = r.tool('start_dicom_ingest', dicom_dir=str(scan))
                canceled = r.tool('cancel_dicom_job', job_id=pending['job_id'])
                if r.terminal(canceled)['status'] != 'canceled':
                    raise RuntimeError('Expected canceled public ingest before retry')
            ingest = r.terminal(r.tool('start_dicom_ingest', dicom_dir=str(scan)))
            options = dict(ingest_job_id=ingest['job_id'])
            if args.mode == 'cached':
                prior = args.prediction.resolve(strict=True)
                labels = prior/'labels.nrrd'
                prediction = json.loads((prior/'prediction.json').read_text())
                source = json.loads((prior/'source.json').read_text())
                hashes = sorted(digest(f) for f in scan.glob('*.dcm'))
                assert hashes and hashes == sorted(source['dicom_source_sha256'])
                assert prediction['labels_sha256'] == digest(labels)
                assert prediction['source_volume_sha256'] == source['source_volume_sha256']
                assert prediction['status'] == 'predicted_unvalidated'
                # The registered grid comes from this exact MCP ingest.
                manifest = out/'cached-manifest.json'
                manifest.write_text(json.dumps(dict(schema='heart-registered-labelmap-v1',
                    series_uid=ingest['details']['grid']['series_uid'], source_sha256=hashes,
                    labelmap_sha256=digest(labels), labels=prediction['label_names'],
                    review_status=prediction['status'],
                    provenance=f"{source['source']['reference']} Model {prediction['model']}. "
                               f"Prediction receipt SHA256 {digest(prior/'prediction.json')}."), indent=2)+'\n')
            if args.mode in ('cached', 'analytic'):
                options.update(labelmap_path=str(labels), manifest_path=str(manifest))
            if args.mode == 'analytic':
                moved = out/'shifted.nrrd'
                moved.write_bytes(labels.read_bytes().replace(b'(4,5,6)', b'(4,5,9)'))
                bad_manifest = json.loads(manifest.read_text())
                bad_manifest['labelmap_sha256'] = digest(moved)
                bad_path = out/'shifted.json'
                bad_path.write_text(json.dumps(bad_manifest))
                rejected = r.terminal(r.tool('start_dicom_reconstruction', ingest_job_id=ingest['job_id'],
                                            labelmap_path=str(moved), manifest_path=str(bad_path)))
                if (rejected.get('diagnostic') or {}).get('code') != 'label_registration_failed':
                    raise RuntimeError('Shifted source registration was accepted')
            job = r.terminal(r.tool('start_dicom_reconstruction', **options))
            expected = 'worker_unavailable' if args.mode == 'unavailable' else 'preview_ready'
            if args.expect_empty:
                if job['status'] != 'failed' or (job.get('diagnostic') or {}).get('code') != 'heart_not_detected':
                    raise RuntimeError(job)
                print(f"offline: heart_not_detected in {time.monotonic()-r.start:.2f} s")
                return
            if job['status'] != expected:
                raise RuntimeError(job)
            if expected == 'preview_ready':
                preview = out/'preview.glb'
                r.tool('export_dicom_preview', job_id=job['job_id'], path=str(preview))
                assert preview.read_bytes()[:4] == b'glTF'
                print(f'{preview} {digest(preview)}')
            print(f"{args.mode}: {job['status']} in {time.monotonic()-r.start:.2f} s")
        finally:
            process.stdin.close()
            (out/'events.json').write_text(json.dumps(r.events, indent=2)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--server', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--mode', choices=['analytic','cached','unavailable','offline'], required=True)
    p.add_argument('--scan', type=Path)
    p.add_argument('--prediction', type=Path)
    p.add_argument('--expect-empty', action='store_true', help='Check a known negative-control offline replay')
    args = p.parse_args()
    if args.mode != 'analytic' and args.scan is None:
        p.error('--scan required for public replay')
    if args.mode == 'cached' and args.prediction is None:
        p.error('--prediction required for cached replay')
    run(args)
