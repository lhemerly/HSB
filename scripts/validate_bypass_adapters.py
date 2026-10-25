#!/usr/bin/env python3
"""Exercise identical synthetic bypasses through release HTTP and official MCP SDK.

Build: cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
Run with the existing requirements-mcp-validation.txt environment. No external
publication or patient data; timing is an observation, not a latency benchmark.
"""
import argparse
import asyncio
import base64
import collections
import copy
import datetime
import hashlib
import http.client
import importlib.metadata
import json
import math
import os
from pathlib import Path
import re
import resource
import secrets
import selectors
import signal
import struct
import subprocess
import time
import uuid

from jsonschema import Draft202012Validator
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from pydantic import AnyUrl
from validate_mcp_workflow import create_args

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / 'crates/hemo-service/tests/fixtures/bypass-parameters.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_mesh(payload, expected_euler):
    assert struct.unpack_from('<4sII', payload) == (b'glTF', 2, len(payload))
    length, kind = struct.unpack_from('<II', payload, 12)
    assert kind == 0x4E4F534A
    doc = json.loads(payload[20:20 + length])
    offset = 20 + length
    size, kind = struct.unpack_from('<II', payload, offset)
    assert kind == 0x004E4942 and offset + 8 + size == len(payload)
    data = payload[offset + 8:]
    primitive = doc['meshes'][0]['primitives'][0]
    assert set(primitive['attributes']) == {'POSITION'}

    def accessor(index):
        item = doc['accessors'][index]
        view = doc['bufferViews'][item['bufferView']]
        fmt = {5126: 'f', 5125: 'I'}[item['componentType']]
        components = {'VEC3': 3, 'SCALAR': 1}[item['type']]
        start = view.get('byteOffset', 0) + item.get('byteOffset', 0)
        stride = view.get('byteStride', 4 * components)
        return [struct.unpack_from('<' + fmt * components, data, start + i * stride)
                for i in range(item['count'])]

    points = accessor(primitive['attributes']['POSITION'])
    indices = [i[0] for i in accessor(primitive['indices'])]
    assert len(indices) % 3 == 0 and all(math.isfinite(x) for p in points for x in p)
    assert set(indices) == set(range(len(points)))
    edges, adjacency = collections.defaultdict(list), collections.defaultdict(set)
    for a, b, c in zip(indices[::3], indices[1::3], indices[2::3]):
        assert len({a, b, c}) == 3
        for x, y in [(a, b), (b, c), (c, a)]:
            edges[min(x, y), max(x, y)].append((x, y))
            adjacency[x].add(y)
            adjacency[y].add(x)
    assert all(len(e) in [1, 2] for e in edges.values())
    assert all(len(e) == 1 or e[0] == e[1][::-1] for e in edges.values())
    pending, seen = [0], set()
    while pending:
        node = pending.pop()
        if node not in seen:
            seen.add(node)
            pending.extend(adjacency[node] - seen)
    assert len(seen) == len(points)
    euler = len(points) - len(edges) + len(indices) // 3
    assert euler == expected_euler
    boundary = [e[0] for e in edges.values() if len(e) == 1]
    assert len(boundary) == 32
    # Compare oriented physical port coordinates between exports, independent of indexing.
    ports = sorted((points[a], points[b]) for a, b in boundary)
    fingerprint = hashlib.sha256(json.dumps([points, indices]).encode()).hexdigest()
    return {'vertices': len(points), 'triangles': len(indices) // 3, 'euler': euler,
            'boundary_edges': len(boundary), 'mesh_sha256': fingerprint}, ports


def check_case(directory, receipt, private, schema, expanded=False):
    path = directory / 'dataset' / (receipt['case_id'] + '.json')
    data = path.read_bytes()
    assert len(data) == receipt['bytes'] and sha(path) == receipt['sha256']
    assert all(s.encode() not in data for s in private)
    case = json.loads(data)
    Draft202012Validator(schema).validate(case)
    assert case['origin'] == 'synthetic_fixture'
    assert len(case['vessels']) == 4 and len(case['interventions']) == (2 if expanded else 1)
    assert case['interventions'][0]['kind'] == 'bypass_graft'
    assert len(case['simulations']) == 1
    assert len(case['simulations'][0]['branch_results']) == 4
    degrees = collections.Counter(n for v in case['vessels']
                                  for n in [v['start_junction'], v['end_junction']])
    assert sorted(degrees.values()) == [1, 1, 3, 3]
    assert len(list((directory / 'dataset').glob('*.json'))) == 1
    assert not list((directory / 'outbox').iterdir())
    assert not list((directory / 'checkpoints').glob('*.json'))
    return case


def http_run(directory, plan, expanded=False):
    directory.mkdir()
    token, owner = secrets.token_hex(32), str(uuid.uuid4())
    env = dict(os.environ, HEMO_API_TOKEN=token, HEMO_OWNER_ID=owner,
               HEMO_BIND_ADDRESS='127.0.0.1:0', HEMO_DATA_DIRECTORY=str(directory))
    process = subprocess.Popen([str(ROOT / 'target/release/hemo-api')], env=env,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    calls, contract = [], None
    try:
        with selectors.DefaultSelector() as selector:
            selector.register(process.stderr, selectors.EVENT_READ)
            assert selector.select(15), 'HTTP startup timeout'
        startup = process.stderr.readline()
        match = re.search(r'listening on 127\.0\.0\.1:(\d+);', startup)
        assert match, 'HTTP startup failed'
        port = int(match[1])

        def request(method, path, body=None, expected=200, headers=None, binary=False, valid=True):
            sent = dict(headers or {}, Authorization='Bearer ' + token)
            template = re.sub(r'/[0-9a-f]{8}-[0-9a-f-]{27}(?=/|$)', '/{id}', path)
            operation = contract['paths'][template][method.lower()] if contract else None
            def validate(schema, value):
                Draft202012Validator(dict(schema, components=contract['components'])).validate(value)
            if isinstance(body, dict):
                if valid:
                    validate(operation['requestBody']['content']['application/json']['schema'], body)
                body = json.dumps(body).encode()
                sent['Content-Type'] = 'application/json'
            start = time.monotonic()
            conn = http.client.HTTPConnection('127.0.0.1', port, timeout=120)
            try:
                conn.request(method, path, body=body, headers=sent)
                response = conn.getresponse()
                data = response.read()
                assert response.status == expected, (path, response.status, data[:300])
                assert response.getheader('X-Hemo-Data-Policy') == 'individual-cases-v1'
            finally:
                conn.close()
            calls.append(dict(method=method, path=path, status=expected, wall_seconds=time.monotonic()-start))
            if binary:
                return data
            value = json.loads(data)
            if operation:
                validate(operation['responses'][str(expected)]['content']['application/json']['schema'], value)
            return value

        contract = request('GET', '/v1/openapi.json')
        assert contract == json.loads((ROOT / 'docs/openapi.json').read_text())
        policy = request('GET', '/v1/data-policy')
        assert policy['publication_unit'] == 'individual_deidentified_case'
        schema = request('GET', '/v1/dataset/schema')
        args = create_args()
        options = {key: args[key] for key in ['mesh_format', 'geometry_units', 'inlet_boundary',
                   'data_origin', 'wall', 'inflow', 'venous_pressure_mmhg', 'proximal_resistance_fraction']}
        clinical = {key: args[key] for key in ['systolic_bp_mmhg', 'diastolic_bp_mmhg',
                    'heart_rate_bpm', 'cardiac_output_l_min', 'cardiac_output_origin']}
        fields = [('options', json.dumps(options).encode()), ('clinical', json.dumps(clinical).encode()),
                  ('mesh', base64.b64decode(args['mesh_base64'])), ('inflow', args['inflow_csv'].encode())]
        body = b''.join(b'--bypass-boundary\r\nContent-Disposition: form-data; name="' + name.encode()
                        + b'"\r\n\r\n' + data + b'\r\n' for name, data in fields) + b'--bypass-boundary--\r\n'
        created = request('POST', '/v1/twins', body, 201, {'Content-Type': 'multipart/form-data; boundary=bypass-boundary',
                          'X-Hemo-Data-Policy-Ack': policy['version']})
        twin = created['twin_id']
        prefix = '/v1/twins/' + twin
        baseline = request('GET', prefix + '/geometry', binary=True)
        before_mesh, before_ports = check_mesh(baseline, 0)
        action = {'kind': 'bypass_graft', 'parameters': plan}
        bad = copy.deepcopy(action)
        bad['parameters']['proximal']['patient_name'] = 'SECRET-SENTINEL'
        error = request('POST', prefix + '/intervene', {'interventions': [bad]}, 400, valid=False)
        assert 'SECRET-SENTINEL' not in json.dumps(error)
        request('POST', prefix + '/intervene', {'interventions': [action,
                {'kind': 'occlude', 'branch_id': 999, 'restriction': {'kind': 'closed'}}]}, 422)
        assert request('GET', prefix)['twin']['revision_id'] == created['revision_id']
        revised = request('POST', prefix + '/intervene', {'interventions': [action]})
        current = request('GET', prefix)['twin']
        assert current['revision_id'] == revised['revision_id'] != created['revision_id']
        assert len(current['branches']) == 4
        if expanded:
            revised = request('POST', prefix + '/intervene', {'interventions': [{
                'kind': 'stent', 'branch_id': 3, 'start_s': 0.2, 'end_s': 0.8,
                'target_radius_mm': 0.8, 'blend_mm': 0,
                'effective_wall': {'young_modulus_pa': 900000, 'thickness_mm': 0.2, 'poisson_ratio': 0.5}}]})
            assert revised['revision_id'] != current['revision_id']
            current = request('GET', prefix)['twin']
            assert len(current['branches']) == 4
        run = request('POST', prefix + '/simulate', {'solver': 'wave1d', 'duration_seconds': 60/70,
                      'sample_interval_seconds': 0.02})
        frames = request('GET', prefix + '/result')
        assert run['revision_id'] == revised['revision_id']
        assert all(len(f['branches']) == 4 for f in frames['frames'])
        payload = request('GET', prefix + '/geometry', binary=True)
        mesh, ports = check_mesh(payload, -2)
        assert ports == before_ports
        (directory / 'baseline.glb').write_bytes(baseline)
        (directory / 'bypass.glb').write_bytes(payload)
        closed = request('DELETE', prefix)
        assert request('DELETE', prefix)['state'] == closed['state']
        receipt = closed['state']['receipt']
        public = request('GET', '/v1/dataset/cases/' + receipt['case_id'], binary=True)
        assert public == (directory / 'dataset' / (receipt['case_id'] + '.json')).read_bytes()
        case = check_case(directory, receipt, [twin, owner, token, revised['revision_id'], 'control_points_mm'], schema, expanded)
        process.send_signal(signal.SIGTERM)
        stdout, stderr = process.communicate(timeout=15)
        assert process.returncode == 0 and not stdout
        assert all(s not in startup + stderr for s in [token, owner])
        return dict(calls=calls, baseline_mesh=before_mesh, mesh=mesh, run=run, receipt=receipt,
                    case=case, branch_status=current['branches'], ports_unchanged=True,
                    batch_rollback=True, strict_fields=True, sigterm_exit_code=process.returncode), schema
    finally:
        if process.poll() is None:
            process.kill()
            process.communicate()


async def mcp_run(directory, plan, case_schema, expanded=False):
    directory.mkdir()
    owner = str(uuid.uuid4())
    params = StdioServerParameters(command=str(ROOT / 'target/release/hemo-mcp'), args=[],
             env={'HEMO_OWNER_ID': owner, 'HEMO_DATA_DIRECTORY': str(directory)})
    calls = []
    with (directory / 'stderr.log').open('w') as stderr:
        async with stdio_client(params, errlog=stderr) as (read, write):
            async with ClientSession(read, write, read_timeout_seconds=datetime.timedelta(seconds=120)) as session:
                initialized = await session.initialize()
                assert 'retains de-identified individual cases' in initialized.instructions
                listing = await session.list_tools()
                schemas = {t.name: t for t in listing.tools}
                frozen = json.loads((ROOT / 'docs/mcp-tools.json').read_text())['tools']
                for tool in frozen:
                    assert schemas[tool['name']].inputSchema == tool['inputSchema']
                    assert schemas[tool['name']].outputSchema == tool['outputSchema']

                async def call(name, arguments, error=False, valid=True):
                    if valid:
                        Draft202012Validator(schemas[name].inputSchema).validate(arguments)
                    start = time.monotonic()
                    result = await session.call_tool(name, arguments)
                    assert result.isError == error, result
                    value = result.structuredContent
                    Draft202012Validator(schemas[name].outputSchema).validate(value)
                    assert json.loads(result.content[0].text) == value
                    assert value['policy']['publication_unit'] == 'individual_deidentified_case'
                    calls.append(dict(tool=name, is_error=error, wall_seconds=time.monotonic()-start))
                    return value['error'] if error else value['data']

                created = await call('create_twin_from_mesh', create_args())
                twin = created['twin_id']
                async def status():
                    resource = await session.read_resource(AnyUrl(f'hemo://twins/{twin}/status'))
                    return json.loads(resource.contents[0].text)
                bad = copy.deepcopy(plan)
                bad['effective_wall']['patient_name'] = 'SECRET-SENTINEL'
                error = await call('apply_intervention', {'twin_id': twin, 'intervention_type': 'bypass_graft',
                                   'parameters': bad}, True, False)
                assert 'SECRET-SENTINEL' not in json.dumps(error)
                bad = copy.deepcopy(plan)
                bad['proximal']['branch_id'] = 999
                await call('apply_intervention', {'twin_id': twin, 'intervention_type': 'bypass_graft',
                           'parameters': bad}, True)
                assert (await status())['twin']['revision_id'] == created['revision_id']
                revised = await call('apply_intervention', {'twin_id': twin, 'intervention_type': 'bypass_graft',
                                     'parameters': plan})
                current = (await status())['twin']
                assert current['revision_id'] == revised['revision_id'] != created['revision_id']
                assert len(current['branches']) == 4
                error = await call('apply_intervention', {'twin_id': twin, 'intervention_type': 'stent',
                                   'parameters': {'centerline_branch_id': 999, 'start_s': 0.3, 'end_s': 0.7,
                                                  'target_radius_mm': 1.8, 'blend_mm': 0}}, True)
                assert error['code'] == 'invalid_input'
                assert (await status())['twin'] == current
                if expanded:
                    revised = await call('apply_intervention', {'twin_id': twin, 'intervention_type': 'stent',
                        'parameters': {'centerline_branch_id': 3, 'start_s': 0.2, 'end_s': 0.8,
                            'target_radius_mm': 0.8, 'blend_mm': 0,
                            'effective_wall': {'young_modulus_pa': 900000, 'thickness_mm': 0.2, 'poisson_ratio': 0.5}}})
                    assert revised['revision_id'] != current['revision_id']
                    current = (await status())['twin']
                    assert len(current['branches']) == 4
                run = await call('run_simulation', {'twin_id': twin, 'compute_3d_fields': False,
                                 'cardiac_cycles': 1, 'sample_interval_seconds': 0.02})
                assert run['run']['revision_id'] == revised['revision_id']
                exported = await call('export_visualization_payload', {'twin_id': twin, 'output_format': 'glb', 'gzip': False})
                assert exported['revision_id'] == revised['revision_id'] and exported['included_fields'] == []
                payload = base64.b64decode(exported['payload_base64'], validate=True)
                assert len(payload) == exported['bytes'] and hashlib.sha256(payload).hexdigest() == exported['sha256']
                mesh, _ = check_mesh(payload, -2)
                (directory / 'bypass.glb').write_bytes(payload)
                closed = await call('destroy_twin', {'twin_id': twin})
                assert (await call('destroy_twin', {'twin_id': twin}))['state'] == closed['state']
                receipt = closed['state']['receipt']
                case = check_case(directory, receipt, [twin, owner, revised['revision_id'], 'control_points_mm'], case_schema, expanded)
    assert not (directory / 'stderr.log').read_text().strip()
    return dict(calls=calls, mesh=mesh, run=run['run'], receipt=receipt, case=case,
                branch_status=current['branches'], strict_fields=True, invalid_plan_rollback=True,
                invalid_post_bypass_action_rejected_without_mutation=True,
                sdk_version=importlib.metadata.version('mcp'), protocol_version=initialized.protocolVersion)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT / 'docs/evidence/bypass-adapter-workflow.json')
    parser.add_argument('--post-bypass-stent', action='store_true')
    args = parser.parse_args()
    paths = [ROOT / 'Cargo.toml', ROOT / 'Cargo.lock', ROOT / 'docs/openapi.json', ROOT / 'docs/mcp-tools.json']
    paths += [p for p in (ROOT / 'crates').rglob('*') if p.is_file() and
              (p.suffix in ['.rs', '.wgsl', '.json', '.stl'] or p.name == 'Cargo.toml')]
    paths += list((ROOT / 'scripts').glob('*.py'))
    paths += [ROOT / 'target/release/hemo-api', ROOT / 'target/release/hemo-mcp']
    hashes = {str(p.relative_to(ROOT)): sha(p) for p in sorted(set(paths))}
    directory = ROOT / 'data/bypass-adapter-validation/runs' / str(uuid.uuid4())
    directory.mkdir(parents=True)
    plan = json.loads(PLAN.read_text())
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()
    http, schema = http_run(directory / 'http', plan, args.post_bypass_stent)
    mcp = asyncio.run(mcp_run(directory / 'mcp', plan, schema, args.post_bypass_stent))
    assert http['mesh'] == mcp['mesh'] and http['branch_status'] == mcp['branch_status']
    http_case, mcp_case = copy.deepcopy(http['case']), copy.deepcopy(mcp['case'])
    http_case.pop('case_id')
    mcp_case.pop('case_id')
    assert http_case == mcp_case, 'adapter scientific outputs differ'
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    assert all(sha(ROOT / p) == h for p, h in hashes.items()), 'source/binary changed during workflow'
    record = dict(schema='hemo-bypass-adapter-workflow-v1', data_kind='synthetic', external_publication=False,
                  post_bypass_stent=args.post_bypass_stent,
                  recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), parameters=plan,
                  source_and_binary_sha256=hashes, local_run_directory=str(directory.relative_to(ROOT)),
                  http=http, mcp=mcp, identical_mesh_branch_status_and_scientific_case=True,
                  process=dict(wall_seconds=time.monotonic()-start, user_cpu_seconds=after.ru_utime-before.ru_utime,
                               system_cpu_seconds=after.ru_stime-before.ru_stime, peak_rss_bytes=after.ru_maxrss*1024),
                  limitations=['Synthetic local adapters, one geometry and explicit flow ramp; not patient validation.',
                               'Adapter agreement reuses the same native engine; not independent physical accuracy.',
                               'No trained 3D fields or public dataset hosting; guided refresh fixes the supplied junction positions.',
                               'Single uncontrolled timing observations, not latency guarantees.'])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(dict(output=str(args.output), http_calls=len(http['calls']), mcp_calls=len(mcp['calls']),
                          mesh=http['mesh'], identical_scientific_case=True), indent=2))


if __name__ == '__main__':
    main()
