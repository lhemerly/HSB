// Development integration driver: run the actual client module against an Axum
// router through owned stdio IPC. No network listener or browser is simulated.
import fs from 'node:fs/promises';
import readline from 'node:readline';
import assert from 'node:assert/strict';
import {Workbench,activeExam} from '../crates/hemo-api/src/workbench/client.mjs';
const root=process.argv[2],TOKEN='aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa';
const input=readline.createInterface({input:process.stdin});let next=0;const pending=new Map();
input.on('line',line=>{const result=JSON.parse(line),entry=pending.get(result.id);assert.ok(entry);pending.delete(result.id);entry(new Response(Uint8Array.from(result.body),{status:result.status,headers:result.headers}));});
let requests=0;
async function transport(path,init={}){
 const request=new Request('http://heart.test'+path,init),id=++next;
 const body=Array.from(new Uint8Array(await request.arrayBuffer()));requests++;
 const promise=new Promise(resolve=>pending.set(id,resolve));
 process.stdout.write(JSON.stringify({kind:'request',id,path,method:request.method,headers:[...request.headers],body})+'\n');return promise;
}
async function wait(client,check){const start=Date.now();while(!check(client.state)){assert.ok(Date.now()-start<120000,'owned native job deadline');await new Promise(r=>setTimeout(r,30));await client.refresh();}}
async function meshFixture(surface){
 const id=++next,promise=new Promise(resolve=>pending.set(id,resolve));
 process.stdout.write(JSON.stringify({kind:'mesh_fixture',id,surface:Array.from(surface)})+'\n');
 const data=await(await promise).json();return {file:new File([Uint8Array.from(data.mesh)],'fixture.vtu'),setup:data.setup};
}

async function setupFixture(surface){
 const id=++next,promise=new Promise(resolve=>pending.set(id,resolve));
 process.stdout.write(JSON.stringify({kind:'setup_fixture',id,surface:Array.from(surface)})+'\n');return (await(await promise).json()).setup;
}
const served=await transport('/workbench/client.mjs');assert.equal(await served.text(),await fs.readFile(new URL('../crates/hemo-api/src/workbench/client.mjs',import.meta.url),'utf8'));
const client=new Workbench({fetch:transport,autoPoll:false});await client.connect(TOKEN);assert.equal(client.state.studies.length,0);
const names=(await fs.readdir(root+'/fixtures')).filter(n=>n.endsWith('.dcm')).sort();const files=await Promise.all(names.map(async n=>new File([await fs.readFile(root+'/fixtures/'+n)],n)));
await client.uploadExam(files,{kind:'synthetic',reference:'Workbench native protocol control',license:null},true);const examId=client.state.exam.exam_id,series=client.state.exam.series[0].series_id;
await client.preview(series);await wait(client,s=>s.exam.status==='preview_ready');const scan=client.state.exam.artifacts.find(a=>a.artifact==='preview.html');await client.artifact({},scan,{preview:true});
const mask=new File([await fs.readFile(root+'/fixtures/mask.nrrd')],'fixture.nrrd');
const anatomyOptions={series_id:series,label:1,labelmap_scale_to_m:.001,structure:'other',source:{kind:'synthetic',reference:'Single selected voxel',license:null}};
await client.importAnatomy(mask,anatomyOptions,true);await wait(client,s=>s.exam.anatomy.status==='ready');await client.reviewAnatomy({geometry_checked:true,anatomical_label_checked:true,limitations_acknowledged:true});
const anatomyId=client.state.exam.anatomy.anatomy_id,surfaceInfo=client.state.exam.anatomy.artifacts.find(a=>a.artifact==='surface.vtp');
const surface=await client.artifact({anatomy:anatomyId},surfaceInfo);let fixture,generatedMesh=null;
if(client.state.capabilities.exams.native_meshing_jobs){
 fixture={file:null,setup:await setupFixture(surface.bytes)};await client.generateMesh(true);await wait(client,()=>!['processing','cancel_requested'].includes(client.mesh.status));assert.equal(client.mesh.status,'ready');generatedMesh=structuredClone(client.mesh);
 for(const info of generatedMesh.artifacts)await client.artifact({mesh:generatedMesh.mesh_id},info);
 await client.prepareModel(null,fixture.setup,true,generatedMesh.mesh_id);
}else{fixture=await meshFixture(surface.bytes);await client.prepareModel(fixture.file,fixture.setup,true);}
await wait(client,s=>client.model.status==='ready');const modelId=client.model.model_id;
if(generatedMesh){assert.equal(client.model.source_mesh_id,generatedMesh.mesh_id);await client.deleteMesh();assert.equal(client.mesh,null);assert.equal(client.model.status,'ready');}
const snapshots=client.model.artifacts.map(a=>[a.artifact,a.sha256]);
const settings={linear_backend:'fsils',resource_profile:'standard',acknowledge_research_only:true};await client.runModel(settings);await wait(client,()=>!['running','cancel_requested'].includes(client.run.status));assert.equal(client.run.status,'completed_unvalidated');
const runId=client.run.run_id,run=structuredClone(client.run),hashes=[];
for(const info of run.artifacts){await client.artifact({model:modelId,run:runId},info);hashes.push([info.artifact,info.sha256]);}
assert.ok(hashes.some(([name])=>name==='native/1-procs/result_002.vtu'));
await client.prepareModel(new File(['invalid volume'],'bad.vtu'),fixture.setup,true);await wait(client,()=>client.model.status==='failed');assert.equal(client.model.failure,'invalid_model');
assert.ok(!client.model.artifacts.some(a=>a.artifact==='case.json'));await client.deleteModel();assert.equal(client.model.model_id,modelId);
await client.runModel(settings);if(client.run.status==='running')await client.cancelRun();await wait(client,()=>!['running','cancel_requested'].includes(client.run.status));
assert.ok(['cancelled','completed_unvalidated'].includes(client.run.status));const cancellationObserved=client.run.status==='cancelled';client.selectRun(runId);
await client.importAnatomy(mask,anatomyOptions,true);await wait(client,s=>s.exam.anatomy.status==='ready');assert.notEqual(client.state.exam.anatomy.anatomy_id,anatomyId);assert.equal(client.model.anatomy_id,anatomyId);assert.deepEqual(client.model.artifacts.map(a=>[a.artifact,a.sha256]),snapshots);
client.newStudy();await client.uploadExam(files,{kind:'synthetic',reference:'Disposable client control',license:null},true);await client.deleteExam();assert.equal(client.state.studies.length,1);
client.disconnect();await client.connect(TOKEN);await client.openStudy(examId);client.selectRun(runId);assert.equal(client.run.status,'completed_unvalidated');assert.ok(!activeExam(client.state.exam));
assert.ok(!JSON.stringify(client.state).includes(TOKEN));
const evidence={generated_mesh:generatedMesh,generated_mesh_deleted_model_preserved:Boolean(generatedMesh),schema:'heart-workbench-native-protocol-v1',scope:'Actual browser client module -> stdio adapter -> actual Axum router/store -> trusted source-built native solver; no browser or network-listener acceptance',exam_id:examId,anatomy_id:anatomyId,model_id:modelId,run_id:runId,requests,scan_preview_hash_checked:true,anatomy_review_and_model_preparation:true,native_run:run,artifact_hashes:hashes,invalid_model_failure_and_delete:true,anatomy_replacement_preserves_model:true,second_study_deleted:true,reconnect_resumes_study:true,cancellation_observed:cancellationObserved,clinical_validation:false};
client.disconnect();process.stdout.write(JSON.stringify({kind:'done',evidence})+'\n');input.close();process.stdin.pause();
