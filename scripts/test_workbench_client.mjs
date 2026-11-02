import test from 'node:test';
import assert from 'node:assert/strict';
import vm from 'node:vm';
import {Workbench,pressureSetup,artifactPath,activeExam} from '../crates/hemo-api/src/workbench/client.mjs';
import {bridgeSource,statusLabel} from '../crates/hemo-api/src/workbench/app.mjs';
const A='00000000-0000-4000-8000-000000000001',B='00000000-0000-4000-8000-000000000002',TOKEN='test-only-bearer-credential-aaaaaaaaaaaaaaaaaaaaaaaa';
const response=x=>new Response(JSON.stringify(x),{headers:{'content-type':'application/json'}});
function server(extra){const requests=[];return {requests,fetch:async(path,init)=>{requests.push({path,init});if(extra){const value=await extra(path,init);if(value)return value;}
  if(path==='/v1/exam-policy')return response({version:'private-exams-v3',disclosure:'Test policy'});
  if(path==='/v1/capabilities')return response({exams:{native_static_solid_jobs:true}});
  if(path==='/v1/openapi.json')return response({'x-hemo-limits':{upload_bytes:500000000,export_bytes:500000000}});
  if(path==='/v1/exams'&&init.method==='GET')return response([]);
  if(path===`/v1/exams/${A}`)return response({exam_id:A,source:{kind:'synthetic'},solid_models:[],series:[],artifacts:[]});
  throw Error('Unexpected test route '+path);
}};}
test('credentials stay out of observable state and disconnect stops authenticated requests',async()=>{
 const transport=server(),client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);
 assert.equal(client.state.connected,true);assert.ok(!JSON.stringify(client.state).includes(TOKEN));
 for(const {path,init}of transport.requests){assert.ok(!path.includes(TOKEN));assert.equal(init.credentials,'omit');assert.equal(init.redirect,'error');if(path==='/v1/exams')assert.equal(init.headers.get('Authorization'),`Bearer ${TOKEN}`);else assert.equal(init.headers.get('Authorization'),null);}
 client.disconnect();assert.equal(client.state.connected,false);const before=transport.requests.length;await assert.rejects(()=>client.refreshStudies());assert.equal(transport.requests.length,before);
});
test('a lost upload response is uncertain and never automatically resubmitted',async()=>{
 const transport=server((path,init)=>{if(path==='/v1/exams'&&init.method==='POST')throw Error('owned connection lost');});const client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);
 await assert.rejects(()=>client.uploadExam([new File(['dicom'],'patient-canary.dcm')],{kind:'synthetic'},true),e=>e.uncertain);
 assert.equal(transport.requests.filter(r=>r.init.method==='POST').length,1);assert.equal(client.state.error.uncertain,true);assert.match(client.state.message,/Refresh.*before retrying/);
 assert.ok(!JSON.stringify(client.state).includes(TOKEN));client.disconnect();
});
test('a late response cannot repopulate a disconnected workspace',async()=>{
 let release;const transport=server(path=>path===`/v1/exams/${A}`?new Promise(resolve=>{release=()=>resolve(response({exam_id:A,solid_models:[]}));}):null);
 const client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);const open=client.openStudy(A);await new Promise(resolve=>setImmediate(resolve));client.disconnect();release();await open;
 assert.equal(client.state.exam,null);assert.equal(client.state.connected,false);
});
test('uploads carry the current policy and normalize identifying filenames',async()=>{
 const transport=server((path,init)=>path==='/v1/exams'&&init.method==='POST'?response({exam_id:A,solid_models:[],series:[],artifacts:[],source:{kind:'synthetic'}}):null);
 const client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);
 await assert.rejects(()=>client.uploadExam([new File(['d'],'PRIVATE-NAME.dcm')],{kind:'synthetic'},false));
 await client.uploadExam([new File(['d'],'PRIVATE-NAME.dcm')],{kind:'synthetic'},true,'nominal_cardiac_cycle_bins');
 const req=transport.requests.find(r=>r.init.method==='POST');assert.equal(req.init.headers.get('X-Hemo-Exam-Policy-Ack'),'private-exams-v3');assert.equal(req.init.body.get('dicom').name,'image.dcm');assert.equal(JSON.parse(await req.init.body.get('options').text()).cine_grouping,'nominal_cardiac_cycle_bins');client.disconnect();
});
test('artifact content is rejected when its retained hash is wrong',async()=>{
 const transport=server(path=>path.endsWith('/artifacts/volume.nrrd')?new Response('abc'):null),client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);await client.openStudy(A);
 await assert.rejects(()=>client.artifact({}, {artifact:'volume.nrrd',bytes:3,sha256:'0'.repeat(64)}),/hash/);client.disconnect();
});
test('artifact paths reject arbitrary targets and invalid identities',()=>{
 assert.throws(()=>artifactPath(A,{},'https://example.invalid/private'));assert.throws(()=>artifactPath('../secret',{},'volume.nrrd'));
 assert.equal(artifactPath(A,{model:B,run:A},'native/1-procs/result_002.vtu'),`/v1/exams/${A}/solid-models/${B}/runs/${A}/artifacts/native/1-procs/result_002.vtu`);
});
test('pressure setup keeps the inward sign and rejects missing or invalid assumptions',()=>{
 const input={young:'100000',poisson:'.3',pressure:'2',axis:'2',offset:'0',tolerance:'1e-9',assumptions:'Arbitrary synthetic material and support.'};const setup=pressureSetup(input);
 assert.equal(setup.boundaries[1].condition.outward_pa,-2);assert.deepEqual(setup.boundaries[0].selection.normal,[0,0,1]);
 assert.deepEqual(pressureSetup({...input,target:'interface',adjacentLabel:'2'}).boundaries[1].selection,{type:'surface_interface',adjacent_label:2});
 for(const patch of [{target:'unknown'},{target:'interface',adjacentLabel:''},{target:'interface',adjacentLabel:'2.5'},{target:'interface',adjacentLabel:'NaN'}])assert.throws(()=>pressureSetup({...input,...patch}));
 for(const patch of [{young:''},{poisson:'.5'},{pressure:'0'},{tolerance:'-1'},{assumptions:''},{assumptions:'🫀'.repeat(200)}])assert.throws(()=>pressureSetup({...input,...patch}));
});
test('viewer download bridge allows retained names and sends no credentials',()=>{
 let click;const sent=[];vm.runInNewContext(bridgeSource('owned-channel',['execution.json']),{document:{addEventListener(type,fn){assert.equal(type,'click');click=fn;}},parent:{postMessage(data,target){sent.push({data,target});}}});
 for(const href of ['https://example.invalid/leak','../raw','execution.json'])click({target:{closest(){return {getAttribute(){return href;}};}},preventDefault(){}});
 assert.equal(sent.length,1);assert.deepEqual(JSON.parse(JSON.stringify(sent[0].data)),{type:'heart-artifact-download',channel:'owned-channel',artifact:'execution.json'});
 assert.equal(statusLabel('completed_unvalidated'),'Completed · unvalidated');
});
test('imported setup bytes are preserved so duplicate fields reach backend admission',async()=>{
 const transport=server((path,init)=>path.endsWith('/solid-models')?response({model_id:B}):null),client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);await client.openStudy(A);
 const raw='{"schema":"heart-anatomy-solid-setup-v1","young_modulus_pa":1,"young_modulus_pa":2}';
 await client.prepareModel(new File(['mesh'],'private.vtu'),new File([raw],'setup.json'),true);
 const call=transport.requests.find(r=>r.path.endsWith('/solid-models'));assert.equal(await call.init.body.get('setup').text(),raw);client.disconnect();
});
test('a revoked credential clears the session instead of continuing status polling',async()=>{
 let revoked=false;const transport=server(path=>revoked&&path==='/v1/exams'?new Response(JSON.stringify({code:'unauthorized'}),{status:401}):null);
 const client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);revoked=true;await assert.rejects(()=>client.refreshStudies());assert.equal(client.state.connected,false);assert.equal(client.state.exam,null);assert.equal(client.state.studies.length,0);
});
test('connection works with a single concurrent control-request slot',async()=>{
 let active=0,maximum=0;const base=server(),client=new Workbench({autoPoll:false,fetch:async(...args)=>{active++;maximum=Math.max(maximum,active);try{await new Promise(resolve=>setTimeout(resolve,1));return await base.fetch(...args);}finally{active--;}}});
 await client.connect(TOKEN);assert.equal(client.state.connected,true);assert.equal(maximum,1);client.disconnect();
});
test('generated meshes poll and feed model preparation without a mesh upload',async()=>{
 const M='00000000-0000-4000-8000-000000000003';let exam={exam_id:A,source:{kind:'synthetic'},anatomy:{anatomy_id:B,status:'ready',review:'caller_attested'},meshes:[],solid_models:[]};
 const transport=server(async(path,init)=>{
  if(path===`/v1/exams/${A}`)return response(exam);
  if(path===`/v1/exams/${A}/meshes`){assert.equal(init.headers.get('X-Hemo-Exam-Policy-Ack'),'private-exams-v3');assert.deepEqual(JSON.parse(init.body),{anatomy_id:B});const mesh={mesh_id:M,anatomy_id:B,status:'processing',artifacts:[]};exam.meshes=[mesh];return response(mesh);}
  if(path.endsWith('/solid-models')){assert.equal(init.body.get('mesh'),null);assert.deepEqual(JSON.parse(await init.body.get('options').text()),{anatomy_id:B,mesh_id:M});exam.solid_models=[{model_id:B,anatomy_id:B,source_mesh_id:M,status:'preparing',runs:[]}];return response(exam.solid_models[0]);}
  if(path.endsWith(`/meshes/${M}`)&&init.method==='DELETE'){exam.meshes=[];return response({deleted:true});}
 });const client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);await client.openStudy(A);await client.generateMesh(true);assert.ok(activeExam(client.state.exam));assert.equal(client.mesh.mesh_id,M);exam.meshes[0].status='ready';await client.refresh();assert.ok(!activeExam(client.state.exam));
 await client.prepareModel(null,{schema:'fixture'},true,M);assert.equal(client.model.source_mesh_id,M);
 assert.equal(artifactPath(A,{mesh:M},'meshing.json'),`/v1/exams/${A}/meshes/${M}/artifacts/meshing.json`);assert.throws(()=>artifactPath(A,{mesh:M,model:B},'mesh.vtu'));
 await client.deleteMesh();assert.equal(client.mesh,null);assert.equal(client.model.source_mesh_id,M);client.disconnect();assert.equal(client.state.meshId,null);
});
test('generated mesh from another anatomy cannot prepare the current model',async()=>{
 const transport=server(path=>path===`/v1/exams/${A}`?response({exam_id:A,anatomy:{anatomy_id:A},solid_models:[],meshes:[{mesh_id:B,anatomy_id:B,status:'ready'}]}):null);const client=new Workbench({...transport,autoPoll:false});await client.connect(TOKEN);await client.openStudy(A);await assert.rejects(()=>client.prepareModel(null,{},true,B),/this anatomy revision/);assert.ok(!transport.requests.some(r=>r.path.endsWith('/solid-models')));client.disconnect();
});
