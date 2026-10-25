#!/usr/bin/env python3
"""Exercise resection through release HTTP and the official MCP SDK.

Build: cargo build --release -p hemo-api -p hemo-mcp --bins --examples --locked
Use the existing requirements-mcp-validation.txt environment. Synthetic local
cases only; adapter agreement does not establish independent clinical accuracy.
"""
import argparse, asyncio, base64, collections, copy, datetime, hashlib
import http.client, importlib.metadata, json, math, os, re, resource, secrets
import selectors, signal, struct, subprocess, time, uuid
from pathlib import Path
from jsonschema import Draft202012Validator
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from pydantic import AnyUrl
from validate_mcp_workflow import create_args as original_create_args

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / 'crates/hemo-service/tests/fixtures/bypass-parameters.json'
SPECS = {
    'distal': {'cuts': [[{'point_mm':[0,0,25.13], 'normal':[0,0,1]}], [{'point_mm':[0,0,23.17], 'normal':[0,0,1]}]],
               'components':1, 'branches':3, 'sealed':2, 'open_ports':1, 'euler':1, 'annotations':5},
    'middle': {'cuts': [[{'point_mm':[0,0,25.13], 'normal':[0,0,1]}, {'point_mm':[0,0,14.87], 'normal':[0,0,-1]}]],
               'components':2, 'branches':2, 'sealed':4, 'open_ports':0, 'euler':4, 'annotations':3},
    'graft': {'cuts': [[{'point_mm':[6,0,0], 'normal':[1,0,0]}]],
              'components':1, 'branches':5, 'sealed':2, 'open_ports':2, 'euler':0, 'annotations':4},
}
def expected_spec(mode,bypass=False):
    spec=copy.deepcopy(SPECS[mode])
    if bypass:
        spec['branches']+=3;spec['euler']-=2
        spec['components']-=int(mode=='middle')
        spec['annotations']={'distal':10,'middle':7,'graft':5}[mode]
    return spec

def postcut_plan(mode,contact=False):
    plan=json.loads((ROOT/'crates/hemo-service/tests/fixtures/post-resection-bypass-parameters.json').read_text())[mode]
    if contact and mode=='distal':
        plan['proximal']['normalized_s']=0.25
        plan['distal']['normalized_s']=0.75
        plan['control_points_mm']=[[-10,0,13.2925],[-10,0,19.877499999999998]]
    return plan

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def stable_status(status):
    # Real-clock reads refresh the lease; rollback covers anatomy, state,
    # results and checkpoints, not the fractional seconds in that lease.
    return {k:v for k,v in status.items() if k!='expires_in_seconds'}
def create_args(mode):
    args=original_create_args()
    if mode=='distal':
        args['inflow']={'kind':'closed_circulation','circuit':json.loads((ROOT/'crates/hemo-service/tests/fixtures/closed-circuit.json').read_text())}
        args['heart_rate_bpm']=75
        for key in ['inflow_csv','venous_pressure_mmhg','proximal_resistance_fraction']:args.pop(key)
    return args
def expansion_parameters(current):
    # Highest branch ID is the retained graft (or its second cut remnant).
    branch=max(b['branch_id'] for b in current['branches'])
    return {'branch_id':branch,'start_s':.1,'end_s':.9,'target_radius_mm':.8,'blend_mm':0,
            'effective_wall':{'young_modulus_pa':1200000,'thickness_mm':.2,'poisson_ratio':.5}}
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sub(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def groups(adjacency, selected):
    unseen=set(selected);out=[]
    while unseen:
        pending=[min(unseen)];group=[]
        while pending:
            n=pending.pop()
            if n not in unseen:continue
            unseen.remove(n);group.append(n);pending.extend(adjacency[n]&unseen)
        out.append(group)
    return out
def check_mesh(payload, mode, bypass=False):
    spec=expected_spec(mode,bypass);planes=[p for batch in spec['cuts'] for p in batch]
    assert struct.unpack_from('<4sII',payload)==(b'glTF',2,len(payload))
    length,kind=struct.unpack_from('<II',payload,12);assert kind==0x4E4F534A
    doc=json.loads(payload[20:20+length]);offset=20+length
    size,kind=struct.unpack_from('<II',payload,offset);assert kind==0x004E4942 and offset+8+size==len(payload)
    data=payload[offset+8:];primitive=doc['meshes'][0]['primitives'][0]
    assert set(primitive['attributes'])=={'POSITION'}
    def accessor(index):
        item=doc['accessors'][index];view=doc['bufferViews'][item['bufferView']]
        fmt={5126:'f',5125:'I'}[item['componentType']];n={'VEC3':3,'SCALAR':1}[item['type']]
        start=view.get('byteOffset',0)+item.get('byteOffset',0);stride=view.get('byteStride',4*n)
        return [struct.unpack_from('<'+fmt*n,data,start+i*stride) for i in range(item['count'])]
    points=accessor(primitive['attributes']['POSITION']);indices=[x[0] for x in accessor(primitive['indices'])]
    assert len(indices)%3==0 and all(math.isfinite(x) for p in points for x in p)
    assert set(indices)==set(range(len(points)))
    triangles=list(zip(indices[::3],indices[1::3],indices[2::3]));edges=collections.defaultdict(list)
    for f,t in enumerate(triangles):
        assert len(set(t))==3
        for a,b in zip(t,t[1:]+t[:1]):edges[min(a,b),max(a,b)].append((f,a,b))
    adjacency=[set() for _ in triangles]
    for incident in edges.values():
        assert len(incident) in [1,2]
        if len(incident)==2:
            (f,a,b),(g,c,d)=incident;assert (a,b)==(d,c)
            adjacency[f].add(g);adjacency[g].add(f)
    components=groups(adjacency,range(len(triangles)));assert len(components)==spec['components']
    euler=len(points)-len(edges)+len(triangles);assert euler==spec['euler']
    boundary=[incident[0][1:] for incident in edges.values() if len(incident)==1]
    assert len(boundary)==16*spec['open_ports']
    # Export is float32. All points must respect the retained halfspaces within
    # 20 nm, and cut triangles must face their removed side up to rounding.
    cap_faces=set();maximum_outside=0.0
    for plane in planes:
        origin=[x*.001 for x in plane['point_mm']];normal=plane['normal']
        distances=[dot(sub(p,origin),normal) for p in points]
        maximum_outside=max(maximum_outside,max(distances));assert max(distances)<2e-8
        for f,t in enumerate(triangles):
            if all(abs(distances[i])<2e-8 for i in t):
                a,b,c=[points[i] for i in t]
                assert dot(cross(sub(b,a),sub(c,a)),normal)>-1e-20
                cap_faces.add(f)
    caps=groups(adjacency,cap_faces);assert len(caps)==spec['sealed']
    return {'vertices':len(points),'triangles':len(triangles),'components':len(components),'euler':euler,
            'boundary_edges':len(boundary),'cut_cap_patches':len(caps),'maximum_halfspace_excess_m':maximum_outside,
            'mesh_sha256':hashlib.sha256(json.dumps([points,indices]).encode()).hexdigest(),
            'cap_coordinates_sha256':hashlib.sha256(json.dumps(sorted({points[i] for f in cap_faces for i in triangles[f]})).encode()).hexdigest(),
            'port_coordinates_sha256':hashlib.sha256(json.dumps(sorted({points[i] for edge in boundary for i in edge})).encode()).hexdigest()}
def check_status(current,mode,bypass=False):
    spec=expected_spec(mode,bypass);assert len(current['branches'])==spec['branches']
    terminals=current['terminals'];sealed=[t for t in terminals if t['sealed_by_resection']]
    assert len(sealed)==spec['sealed'] and all(t['condition']=='closed' for t in sealed)
    assert len(terminals)==spec['sealed']+spec['open_ports']
    original=[t['condition'] for t in terminals if not t['sealed_by_resection']]
    assert sorted(original)==({'distal':['circuit'],'middle':[],'graft':['flow','rcr']}[mode])
    assert current['model']['outlets']=='sealed_cuts_and_retained_original_conditions'
    assert current['model']['solver']==('coupled0d1d' if mode=='distal' else 'wave1d')
def quantize(x,q,lo,hi):
    x=min(max(x,lo),hi)/q
    return math.copysign(math.floor(abs(x)+.5),x)*q
def check_case(directory,receipt,private,schema,mode,expand=False,bypass=False):
    path=directory/'dataset'/(receipt['case_id']+'.json');data=path.read_bytes()
    assert len(data)==receipt['bytes'] and sha(path)==receipt['sha256']
    assert all(s.encode() not in data for s in private+['point_mm','normal','planes','terminal_id','vertices','triangles'])
    case=json.loads(data);Draft202012Validator(schema).validate(case);spec=expected_spec(mode,bypass)
    assert case['origin']=='synthetic_fixture' and len(case['vessels'])==spec['branches']
    assert len(case['interventions'])==spec['annotations']+int(expand)
    assert {a['kind'] for a in case['interventions']}==({'bypass_graft','resection','stent'} if expand else {'bypass_graft','resection'})
    assert len(case['simulations'])==1 and len(case['simulations'][0]['branch_results'])==spec['branches']
    assert case['simulations'][0]['solver']==('coupled0d1d' if mode=='distal' else 'wave1d')
    degrees=collections.Counter(n for v in case['vessels'] for n in [v['start_junction'],v['end_junction']])
    assert sum(d==1 for d in degrees.values())==spec['sealed']+spec['open_ports']
    adjacency=collections.defaultdict(set)
    for vessel in case['vessels']:
        a,b=vessel['start_junction'],vessel['end_junction'];adjacency[a].add(b);adjacency[b].add(a)
    assert len(groups(adjacency,degrees))==spec['components']
    assert len(list((directory/'dataset').glob('*.json')))==1
    assert not list((directory/'outbox').iterdir()) and not list((directory/'checkpoints').glob('*.json'))
    return case
def check_means(case,frames):
    duration=frames[-1]['time_seconds']-frames[0]['time_seconds'];assert duration>0
    for i,branch in enumerate(sorted(frames[0]['branches'],key=lambda b:b['branch_id'])):
        means=[]
        for key in ['inlet_pressure_pa','outlet_pressure_pa','inlet_flow_m3_s']:
            total=0.0
            for a,b in zip(frames,frames[1:]):
                av=next(x for x in a['branches'] if x['branch_id']==branch['branch_id'])[key]
                bv=next(x for x in b['branches'] if x['branch_id']==branch['branch_id'])[key]
                total+=.5*(b['time_seconds']-a['time_seconds'])*(av+bv)
            means.append(total/duration)
        published=case['simulations'][0]['branch_results'][i];assert published['branch_index']==i
        for field,value in [('mean_inlet_pressure_mmhg',quantize(means[0]/133.322387415,5,-20,300)),
                            ('mean_outlet_pressure_mmhg',quantize(means[1]/133.322387415,5,-20,300)),
                            ('mean_flow_ml_s',quantize(means[2]*1e6,.5,-500,500))]:assert published[field]==value

def http_run(directory,mode,expand=False,bypass=False,contact=False):
    directory.mkdir();token,owner=secrets.token_hex(32),str(uuid.uuid4())
    env=dict(os.environ,HEMO_API_TOKEN=token,HEMO_OWNER_ID=owner,HEMO_BIND_ADDRESS='127.0.0.1:0',HEMO_DATA_DIRECTORY=str(directory))
    process=subprocess.Popen([str(ROOT/'target/release/hemo-api')],env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    calls,contract=[],None
    try:
        with selectors.DefaultSelector() as selector:
            selector.register(process.stderr,selectors.EVENT_READ);assert selector.select(15),'HTTP startup timeout'
        startup=process.stderr.readline();match=re.search(r'listening on 127\.0\.0\.1:(\d+);',startup)
        assert match,'HTTP startup failed';port=int(match[1])
        def request(method,path,body=None,expected=200,headers=None,binary=False,valid=True):
            sent=dict(headers or {},Authorization='Bearer '+token)
            template=re.sub(r'/[0-9a-f]{8}-[0-9a-f-]{27}(?=/|$)','/{id}',path)
            operation=contract['paths'][template][method.lower()] if contract else None
            def validate(schema,value):Draft202012Validator(dict(schema,components=contract['components'])).validate(value)
            if isinstance(body,dict):
                if valid:validate(operation['requestBody']['content']['application/json']['schema'],body)
                body=json.dumps(body).encode();sent['Content-Type']='application/json'
            start=time.monotonic();conn=http.client.HTTPConnection('127.0.0.1',port,timeout=120)
            try:
                conn.request(method,path,body=body,headers=sent);response=conn.getresponse();data=response.read()
                assert response.status==expected,(path,response.status,data[:300])
                assert response.getheader('X-Hemo-Data-Policy')=='individual-cases-v1'
            finally:conn.close()
            calls.append(dict(method=method,path=path,status=expected,wall_seconds=time.monotonic()-start))
            if binary:return data
            value=json.loads(data)
            if operation:validate(operation['responses'][str(expected)]['content']['application/json']['schema'],value)
            return value
        contract=request('GET','/v1/openapi.json');assert contract==json.loads((ROOT/'docs/openapi.json').read_text())
        capabilities=request('GET','/v1/capabilities')
        assert {'bypass_graft','resection'}<=set(capabilities['interventions']) and 'coupled0d1d' in capabilities['solvers']
        policy=request('GET','/v1/data-policy');assert policy['publication_unit']=='individual_deidentified_case'
        schema=request('GET','/v1/dataset/schema');args=create_args(mode)
        options={k:args[k] for k in ['mesh_format','geometry_units','inlet_boundary','data_origin','wall','inflow','venous_pressure_mmhg','proximal_resistance_fraction'] if k in args}
        clinical={k:args[k] for k in ['systolic_bp_mmhg','diastolic_bp_mmhg','heart_rate_bpm','cardiac_output_l_min','cardiac_output_origin']}
        fields=[('options',json.dumps(options).encode()),('clinical',json.dumps(clinical).encode()),('mesh',base64.b64decode(args['mesh_base64']))]
        if 'inflow_csv' in args:fields.append(('inflow',args['inflow_csv'].encode()))
        body=b''.join(b'--cut-boundary\r\nContent-Disposition: form-data; name="'+name.encode()+b'"\r\n\r\n'+data+b'\r\n' for name,data in fields)+b'--cut-boundary--\r\n'
        created=request('POST','/v1/twins',body,201,{'Content-Type':'multipart/form-data; boundary=cut-boundary','X-Hemo-Data-Policy-Ack':policy['version']})
        twin=created['twin_id'];prefix='/v1/twins/'+twin;plan=json.loads(PLAN.read_text())
        request('POST',prefix+'/intervene',{'interventions':[{'kind':'bypass_graft','parameters':plan}]})
        original=request('GET',prefix);stages=[]
        for count in [0,65]:
            request('POST',prefix+'/intervene',{'interventions':[{'kind':'resection','parameters':{'planes':[SPECS[mode]['cuts'][0][0]]*count}}]},422,valid=False)
        bad={'kind':'resection','parameters':{'planes':copy.deepcopy(SPECS[mode]['cuts'][0])}}
        bad['parameters']['planes'][0]['patient_name']='SECRET-SENTINEL'
        error=request('POST',prefix+'/intervene',{'interventions':[bad]},400,valid=False)
        assert 'SECRET-SENTINEL' not in json.dumps(error)
        invalid={'kind':'resection','parameters':{'planes':[{'point_mm':[0,0,25.13],'normal':[0,0,0]}]}}
        request('POST',prefix+'/intervene',{'interventions':[invalid]},422)
        action={'kind':'resection','parameters':{'planes':SPECS[mode]['cuts'][0]}}
        request('POST',prefix+'/intervene',{'interventions':[action,{'kind':'occlude','branch_id':999,'restriction':{'kind':'closed'}}]},422)
        assert stable_status(request('GET',prefix))==stable_status(original)
        for planes in SPECS[mode]['cuts']:
            revised=request('POST',prefix+'/intervene',{'interventions':[{'kind':'resection','parameters':{'planes':planes}}]})
            current=request('GET',prefix)['twin'];assert current['revision_id']==revised['revision_id']
            assert current['latest_run_id'] is None;stages.append(current)
        check_status(current,mode)
        if expand:
            terminals=copy.deepcopy(current['terminals']);parameters=expansion_parameters(current)
            revised=request('POST',prefix+'/intervene',{'interventions':[{'kind':'stent',**parameters}]})
            current=request('GET',prefix)['twin'];assert current['terminals']==terminals and current['latest_run_id'] is None
            stages.append(current)
        if bypass:
            prior_mesh=check_mesh(request('GET',prefix+'/geometry',binary=True),mode)
            revised=request('POST',prefix+'/intervene',{'interventions':[{'kind':'bypass_graft','parameters':postcut_plan(mode,contact)}]})
            current=request('GET',prefix)['twin'];assert current['latest_run_id'] is None
            check_status(current,mode,True);stages.append(current)
        run=request('POST',prefix+'/simulate',{'solver':current['model']['solver'],'duration_seconds':60/args['heart_rate_bpm'],'sample_interval_seconds':.02})
        page=request('GET',prefix+'/result');assert page['next_offset'] is None
        frames=page['frames'];assert run['revision_id']==revised['revision_id'] and all(len(f['branches'])==expected_spec(mode,bypass)['branches'] for f in frames)
        assert abs(run['volume_balance_error_m3'])<1e-15
        if mode=='middle':
            assert run['external_volume_in_m3']==0 and run['distal_volume_out_m3']==0
            delta=sum(b['lumen_volume_m3'] for b in frames[-1]['branches'])-sum(b['lumen_volume_m3'] for b in frames[0]['branches'])
            assert abs(delta)<1e-18
        if mode=='distal':
            delta=frames[-1]['circuit']['total_circulation_volume_m3']-frames[0]['circuit']['total_circulation_volume_m3']
            assert abs(delta)<1e-15 and abs(delta-run['total_circulation_volume_change_m3'])<1e-17
        before_failure=request('GET',prefix)
        invalid_graft=copy.deepcopy(plan);invalid_graft['proximal']['branch_id']=999
        request('POST',prefix+'/intervene',{'interventions':[{'kind':'bypass_graft','parameters':invalid_graft}]},422)
        assert stable_status(request('GET',prefix))==stable_status(before_failure)
        payload=request('GET',prefix+'/geometry',binary=True);mesh=check_mesh(payload,mode,bypass)
        if bypass:
            for field in ['cap_coordinates_sha256','port_coordinates_sha256']:assert mesh[field]==prior_mesh[field]
        (directory/'resection.glb').write_bytes(payload)
        closed=request('DELETE',prefix);assert request('DELETE',prefix)['state']==closed['state'];receipt=closed['state']['receipt']
        public=request('GET','/v1/dataset/cases/'+receipt['case_id'],binary=True)
        assert public==(directory/'dataset'/(receipt['case_id']+'.json')).read_bytes()
        case=check_case(directory,receipt,[twin,owner,token,revised['revision_id'],'control_points_mm'],schema,mode,expand,bypass)
        check_means(case,frames)
        process.send_signal(signal.SIGTERM);stdout,stderr=process.communicate(timeout=15)
        assert process.returncode==0 and not stdout and all(s not in startup+stderr for s in [token,owner])
        return dict(calls=calls,mesh=mesh,mesh_file_sha256=sha(directory/'resection.glb'),run=run,frames=frames,receipt=receipt,case=case,
                    branch_status=current['branches'],terminals=current['terminals'],stages=stages,
                    strict_fields=True,batch_rollback=True,invalid_graft_preserves_run=True,sigterm_exit_code=process.returncode),schema
    finally:
        if process.poll() is None:process.kill();process.communicate()

async def mcp_run(directory,mode,schema,expand=False,bypass=False,contact=False):
    directory.mkdir();owner=str(uuid.uuid4());calls=[]
    params=StdioServerParameters(command=str(ROOT/'target/release/hemo-mcp'),args=[],env={'HEMO_OWNER_ID':owner,'HEMO_DATA_DIRECTORY':str(directory)})
    with (directory/'stderr.log').open('w') as stderr:
        async with stdio_client(params,errlog=stderr) as (read,write):
            async with ClientSession(read,write,read_timeout_seconds=datetime.timedelta(seconds=120)) as session:
                initialized=await session.initialize();assert 'retains de-identified individual cases' in initialized.instructions
                listing=await session.list_tools();schemas={t.name:t for t in listing.tools}
                for tool in json.loads((ROOT/'docs/mcp-tools.json').read_text())['tools']:
                    assert schemas[tool['name']].inputSchema==tool['inputSchema'] and schemas[tool['name']].outputSchema==tool['outputSchema']
                capabilities=json.loads((await session.read_resource(AnyUrl('hemo://capabilities'))).contents[0].text)
                assert {'bypass_graft','resection'}<=set(capabilities['interventions']) and 'coupled0d1d' in capabilities['solvers']
                async def call(name,arguments,error=False,valid=True):
                    if valid:Draft202012Validator(schemas[name].inputSchema).validate(arguments)
                    start=time.monotonic();result=await session.call_tool(name,arguments);assert result.isError==error,result
                    value=result.structuredContent;Draft202012Validator(schemas[name].outputSchema).validate(value)
                    assert json.loads(result.content[0].text)==value and value['policy']['publication_unit']=='individual_deidentified_case'
                    calls.append(dict(tool=name,is_error=error,wall_seconds=time.monotonic()-start))
                    return value['error'] if error else value['data']
                created=await call('create_twin_from_mesh',create_args(mode));twin=created['twin_id'];plan=json.loads(PLAN.read_text())
                async def status():return json.loads((await session.read_resource(AnyUrl(f'hemo://twins/{twin}/status'))).contents[0].text)
                await call('apply_intervention',{'twin_id':twin,'intervention_type':'bypass_graft','parameters':plan})
                original=await status();stages=[]
                for count in [0,65]:
                    await call('apply_intervention',{'twin_id':twin,'intervention_type':'resection','parameters':{'planes':[SPECS[mode]['cuts'][0][0]]*count}},True,False)
                planes=copy.deepcopy(SPECS[mode]['cuts'][0]);planes[0]['patient_name']='SECRET-SENTINEL'
                error=await call('apply_intervention',{'twin_id':twin,'intervention_type':'resection','parameters':{'planes':planes}},True,False)
                assert 'SECRET-SENTINEL' not in json.dumps(error)
                await call('apply_intervention',{'twin_id':twin,'intervention_type':'resection','parameters':{'planes':[{'point_mm':[0,0,25.13],'normal':[0,0,0]}]}},True)
                # The last plane discards everything; no intermediate cut may commit.
                await call('apply_intervention',{'twin_id':twin,'intervention_type':'resection','parameters':{'planes':SPECS[mode]['cuts'][0]+[{'point_mm':[0,0,-1],'normal':[0,0,1]}]}},True)
                assert stable_status(await status())==stable_status(original)
                for planes in SPECS[mode]['cuts']:
                    revised=await call('apply_intervention',{'twin_id':twin,'intervention_type':'resection','parameters':{'planes':planes}})
                    current=(await status())['twin'];assert current['revision_id']==revised['revision_id'] and current['latest_run_id'] is None
                    stages.append(current)
                check_status(current,mode)
                if expand:
                    terminals=copy.deepcopy(current['terminals']);parameters=expansion_parameters(current)
                    parameters['centerline_branch_id']=parameters.pop('branch_id')
                    revised=await call('apply_intervention',{'twin_id':twin,'intervention_type':'stent','parameters':parameters})
                    current=(await status())['twin'];assert current['terminals']==terminals and current['latest_run_id'] is None
                    stages.append(current)
                if bypass:
                    prior_export=await call('export_visualization_payload',{'twin_id':twin,'output_format':'glb','gzip':False})
                    prior_mesh=check_mesh(base64.b64decode(prior_export['payload_base64'],validate=True),mode)
                    revised=await call('apply_intervention',{'twin_id':twin,'intervention_type':'bypass_graft','parameters':postcut_plan(mode,contact)})
                    current=(await status())['twin'];assert current['latest_run_id'] is None
                    check_status(current,mode,True);stages.append(current)
                run=await call('run_simulation',{'twin_id':twin,'cardiac_cycles':1,'compute_3d_fields':False,'sample_interval_seconds':.02})
                assert run['run']['revision_id']==revised['revision_id'] and abs(run['run']['volume_balance_error_m3'])<1e-15
                if mode=='middle':assert run['run']['external_volume_in_m3']==0 and run['run']['distal_volume_out_m3']==0
                if mode=='distal':assert abs(run['run']['total_circulation_volume_change_m3'])<1e-15
                before_failure=await status()
                invalid_graft=copy.deepcopy(plan);invalid_graft['proximal']['branch_id']=999
                error=await call('apply_intervention',{'twin_id':twin,'intervention_type':'bypass_graft','parameters':invalid_graft},True)
                assert error['code']=='invalid_input' and stable_status(await status())==stable_status(before_failure)
                exported=await call('export_visualization_payload',{'twin_id':twin,'output_format':'glb','gzip':False})
                assert exported['revision_id']==revised['revision_id'] and exported['included_fields']==[]
                payload=base64.b64decode(exported['payload_base64'],validate=True)
                assert len(payload)==exported['bytes'] and hashlib.sha256(payload).hexdigest()==exported['sha256']
                mesh=check_mesh(payload,mode,bypass)
                if bypass:
                    for field in ['cap_coordinates_sha256','port_coordinates_sha256']:assert mesh[field]==prior_mesh[field]
                (directory/'resection.glb').write_bytes(payload)
                closed=await call('destroy_twin',{'twin_id':twin});assert (await call('destroy_twin',{'twin_id':twin}))['state']==closed['state']
                receipt=closed['state']['receipt']
                case=check_case(directory,receipt,[twin,owner,revised['revision_id'],'control_points_mm'],schema,mode,expand,bypass)
    assert not (directory/'stderr.log').read_text().strip()
    return dict(calls=calls,mesh=mesh,mesh_file_sha256=sha(directory/'resection.glb'),run=run['run'],receipt=receipt,case=case,
                branch_status=current['branches'],terminals=current['terminals'],stages=stages,strict_fields=True,
                invalid_plan_rollback=True,invalid_graft_preserves_run=True,
                sdk_version=importlib.metadata.version('mcp'),protocol_version=initialized.protocolVersion)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'docs/evidence/resection-adapter-workflow.json')
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--expand',action='store_true')
    modes.add_argument('--bypass',action='store_true')
    modes.add_argument('--bypass-contact',action='store_true')
    args=parser.parse_args()
    args.bypass=args.bypass or args.bypass_contact
    paths=[ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'docs/openapi.json',ROOT/'docs/mcp-tools.json']
    paths.extend(p for p in (ROOT/'crates').rglob('*') if p.is_file() and (p.suffix in ['.rs','.wgsl','.json','.stl'] or p.name=='Cargo.toml'))
    paths.extend((ROOT/'scripts').glob('*.py'));paths.extend([ROOT/'target/release/hemo-api',ROOT/'target/release/hemo-mcp'])
    hashes={str(p.relative_to(ROOT)):sha(p) for p in sorted(set(paths))}
    directory=ROOT/'data/resection-adapter-validation/runs'/str(uuid.uuid4());directory.mkdir(parents=True)
    before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.monotonic();runs=[]
    for mode in SPECS:
        print('Running',mode,flush=True)
        path=directory/mode;path.mkdir()
        http,schema=http_run(path/'http',mode,args.expand,args.bypass,args.bypass_contact);mcp=asyncio.run(mcp_run(path/'mcp',mode,schema,args.expand,args.bypass,args.bypass_contact))
        for key in ['mesh','branch_status','terminals']:assert http[key]==mcp[key],(mode,key)
        h,m=copy.deepcopy(http['case']),copy.deepcopy(mcp['case']);h.pop('case_id');m.pop('case_id')
        assert h==m,(mode,'adapter scientific outputs differ')
        check_means(mcp['case'],http['frames'])
        # Both transports must reach the same numerical solution, not just the
        # same rounded case. Identity/generation fields are session-specific.
        for key in ['solver','frame_count','accepted_steps','attempted_steps','external_volume_in_m3','distal_volume_out_m3','volume_balance_error_m3','total_circulation_volume_change_m3']:
            assert http['run'][key]==mcp['run'][key],(mode,key)
        runs.append(dict(mode=mode,parameters=expected_spec(mode,args.bypass),bypass_plan=postcut_plan(mode,args.bypass_contact) if args.bypass else None,http=http,mcp=mcp))
        print(json.dumps({'mode':mode,'mesh':http['mesh'],'terminals':http['terminals'],'http_calls':len(http['calls']),'mcp_calls':len(mcp['calls'])}),flush=True)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    assert all(sha(ROOT/p)==h for p,h in hashes.items()),'source/binary changed during workflow'
    record=dict(schema='hemo-resection-adapter-workflow-v1',data_kind='synthetic',external_publication=False,bypass_contact_fixture=args.bypass_contact,
        recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),source_and_binary_sha256=hashes,
        local_run_directory=str(directory.relative_to(ROOT)),runs=runs,identical_mesh_terminal_status_runs_and_scientific_cases=True,
        process=dict(wall_seconds=time.monotonic()-start,user_cpu_seconds=after.ru_utime-before.ru_utime,
                     system_cpu_seconds=after.ru_stime-before.ru_stime,peak_rss_bytes=after.ru_maxrss*1024),
        limitations=['Synthetic bypass fixture, repeated distal cut, disconnected middle vessels and graft truncation; not patient validation.',
            'Distal case uses the explicit cardiac circuit; middle/graft cases retain the existing prescribed-inflow fixture and its original clinical inputs.',
            'Independent float32 export topology/halfspace/cap and sampled-mean checks; adapter agreement shares the native engine.',
            'No external dataset hosting, trained 3D fields or latency guarantees.'])
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(record,indent=2)+'\n')
    print('Saved',args.output)

if __name__=='__main__':main()
