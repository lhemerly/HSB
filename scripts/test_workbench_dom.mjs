// DOM adapter checks, not a browser renderer. The actual production module and
// event handlers run against a small explicit DOM fixture.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {mount} from '../crates/hemo-api/src/workbench/app.mjs';
const A='00000000-0000-4000-8000-000000000001',B='00000000-0000-4000-8000-000000000002',C='00000000-0000-4000-8000-000000000003';
class Element {
 constructor(tag='div'){Object.assign(this,{tag,children:[],dataset:{},attributes:{},listeners:{},value:'',defaultValue:'',checked:false,disabled:false,hidden:false,files:[],className:'',textContent:''});this.classList={toggle:(name,on)=>{const set=new Set(this.className.split(/\s+/));on?set.add(name):set.delete(name);this.className=[...set].join(' ');}};}
 set innerHTML(_){throw Error('Untrusted HTML must not enter the parent DOM');}
 setAttribute(name,value){this.attributes[name]=String(value);}
 getAttribute(name){return this.attributes[name]??null;}
 addEventListener(name,fn){(this.listeners[name]??=[]).push(fn);}
 async emit(name){for(const fn of this.listeners[name]??[])await fn({target:this,preventDefault(){}});}
 append(...nodes){this.children.push(...nodes);}
 prepend(...nodes){this.children.unshift(...nodes);}
 replaceChildren(...nodes){this.children=nodes;}
 querySelector(name){if(name==='button'||name==='.dialog-close')return this.extraButton??=new Element('button');throw Error(name);}
 querySelectorAll(){return this.members??[];}
 reset(){for(const e of this.members??[]){e.value=e.defaultValue;e.checked=false;e.files=[];}}
 showModal(){this.open=true;}close(){this.open=false;}
}
function documentFixture(){
 const html=fs.readFileSync(new URL('../crates/hemo-api/src/workbench/index.html',import.meta.url),'utf8'),elements=new Map();
 for(const match of html.matchAll(/<([a-z0-9]+)\b([^>]*\bid="([^"]+)"[^>]*)>/g)){
  const e=new Element(match[1]);e.id=match[3];e.value=e.defaultValue=match[2].match(/\bvalue="([^"]*)"/)?.[1]??'';
  if(match[1]==='select'){const options=html.slice(match.index+match[0].length).split('</select>')[0];e.value=e.defaultValue=options.match(/value="([^"]*)"/)?.[1]??'';}
  elements.set(e.id,e);
 }
 for(const match of html.matchAll(/<form\b[^>]*id="([^"]+)"[^>]*>([\s\S]*?)<\/form>/g)){elements.get(match[1]).members=[...match[2].matchAll(/\bid="([^"]+)"/g)].map(m=>elements.get(m[1]));}
 elements.get('pressure-fields').members=['young','poisson','pressure','support-axis','support-offset','support-tolerance','assumptions','pressure-target','pressure-region'].map(n=>elements.get(n));
 elements.get('workbench').dataset.frameNonce='a'.repeat(64);const tabs=['scan','anatomy','model','simulation','results'].map(step=>{const e=new Element('button');e.dataset.step=step;return e;});
 return {elements,body:new Element('body'),getElementById:id=>{assert.ok(elements.has(id),`missing UI element ${id}`);return elements.get(id);},querySelectorAll:selector=>{assert.equal(selector,'[data-step]');return tabs;},createElement:tag=>new Element(tag),tabs};
}
test('actual UI handlers connect, escape study references, review anatomy and submit an inward pressure setup',async()=>{
 const doc=documentFixture(),$=id=>doc.getElementById(id),requests=[];
 const exam={exam_id:A,source:{kind:'synthetic',reference:'<img src=x onerror=PRIVATE-CANARY>'},input_files:24,input_bytes:1000,status:'preview_ready',selected_series:'series-one',series:[{series_id:'series-one',modality:'MR',files:24,matrix:[32,32],temporal_position:1,trigger_time_ms:0}],artifacts:[],solid_models:[],anatomy:{anatomy_id:B,status:'ready',review:'pending',artifacts:[],summary:{selected_voxels:1,surface_vertices:14,closed_surface:true}}};
 const response=x=>new Response(JSON.stringify(x));
 const fetch=async(path,init)=>{requests.push({path,init});
  if(path==='/v1/exam-policy')return response({version:'private-exams-v3',disclosure:'Owned test policy.'});
  if(path==='/v1/openapi.json')return response({'x-hemo-limits':{upload_bytes:500000000,export_bytes:500000000}});
  if(path==='/v1/capabilities')return response({exams:{native_static_solid_jobs:true}});
  if(path==='/v1/exams')return response([{exam_id:A,source:exam.source,input_files:24,model_count:0,processing:false}]);
  if(path===`/v1/exams/${A}`)return response(exam);
  if(path.endsWith('/review')){exam.anatomy.review='caller_attested';return response(exam);}
  if(path.endsWith('/solid-models')){const m={model_id:C,anatomy_id:B,status:'ready',artifacts:[],runs:[]};exam.solid_models.push(m);return response(m);}
  throw Error('unexpected route '+path);
 };
 const original=globalThis.addEventListener;globalThis.addEventListener=()=>{};
 try{
  const ui=mount(doc,{fetch,confirm:()=>false});assert.equal($('workspace').disabled,true);
  $('access-token').value='test-only-credential-aaaaaaaaaaaaaaaa';await $('connect-form').emit('submit');assert.equal($('access-token').value,'');assert.equal($('workspace').disabled,false);
  const item=$('study-list').children[0];assert.equal(item.children[0].textContent,exam.source.reference);await item.emit('click');assert.equal($('study-title').textContent,exam.source.reference);
  assert.match($('series').children.map(x=>x.textContent).join(' '),/temporal 1.*trigger 0 ms/);
  assert.equal($('cine-grouping').value,'exact_timing');
  exam.series[0].cardiac_phase={index:20,count:20,nominal_interval_range_ms:[1034,1111]};await $('refresh-status').emit('click');
  assert.match($('series').children.map(x=>x.textContent).join(' '),/nominal phase 20\/20.*RR 1034–1111 ms/);
  assert.equal($('prepare-model').disabled,true);assert.equal($('review-form').hidden,false);
  $('geometry-checked').checked=$('label-checked').checked=$('review-limitations').checked=true;await $('review-form').emit('submit');assert.equal($('review-form').hidden,true);assert.equal($('prepare-model').disabled,false);
  $('policy-ack').checked=$('model-ack').checked=true;$('volume-mesh').files=[new File(['fixture'],'fixture.vtu')];
  for(const[name,value]of Object.entries({young:'100000',poisson:'.3',pressure:'2','support-axis':'2','support-offset':'0','support-tolerance':'1e-9',assumptions:'Synthetic material and explicit fixed support.'}))$(name).value=value;
  $('pressure-target').value='interface';await $('pressure-target').emit('change');assert.equal($('pressure-region').disabled,false);$('pressure-region').value='2';
  await $('model-form').emit('submit');const request=requests.find(r=>r.path.endsWith('/solid-models'));assert.ok(request);
  const setup=JSON.parse(await request.init.body.get('setup').text());assert.equal(setup.boundaries[1].condition.outward_pa,-2);assert.deepEqual(setup.boundaries[1].selection,{type:'surface_interface',adjacent_label:2});assert.equal(setup.young_modulus_pa,100000);assert.equal(ui.client.model.model_id,C);
  await $('disconnect').emit('click');assert.equal($('workspace').disabled,true);assert.equal($('viewer').srcdoc,'');assert.equal($('study-list').children[0].textContent,'Connect to open your studies.');
 }finally{globalThis.addEventListener=original;}
});
test('actual UI handlers generate and consume a mesh without a volume-file upload',async()=>{
 const doc=documentFixture(),$=id=>doc.getElementById(id),requests=[];let ui;
 let exam={exam_id:A,source:{kind:'synthetic'},status:'preview_ready',series:[],artifacts:[],meshes:[],solid_models:[],anatomy:{anatomy_id:B,status:'ready',review:'caller_attested',artifacts:[],summary:{selected_voxels:1,surface_vertices:4,surface_triangles:4,closed_surface:true}}};
 const response=x=>new Response(JSON.stringify(x),{headers:{'content-type':'application/json'}});
 const fetch=async(path,init)=>{requests.push({path,init});if(path==='/v1/exam-policy')return response({version:'private-exams-v4',disclosure:'Generated-mesh retention control'});if(path==='/v1/capabilities')return response({exams:{native_static_solid_jobs:true,native_meshing_jobs:true}});if(path==='/v1/openapi.json')return response({'x-hemo-limits':{upload_bytes:500000000,export_bytes:500000000}});if(path==='/v1/exams'&&init.method==='GET')return response([{...exam,input_files:1,model_count:exam.solid_models.length}]);if(path===`/v1/exams/${A}`)return response(exam);if(path.endsWith('/meshes')&&init.method==='POST'){assert.equal(init.headers.get('X-Hemo-Exam-Policy-Ack'),'private-exams-v4');exam.meshes=[{mesh_id:C,anatomy_id:B,status:'processing',artifacts:[]}];return response(exam.meshes[0]);}if(path.endsWith('/solid-models')){assert.equal(init.body.get('mesh'),null);assert.deepEqual(JSON.parse(await init.body.get('options').text()),{anatomy_id:B,mesh_id:C});exam.solid_models=[{model_id:A,anatomy_id:B,source_mesh_id:C,status:'ready',runs:[],artifacts:[]}];return response(exam.solid_models[0]);}if(path.endsWith(`/meshes/${C}`)&&init.method==='DELETE'){exam.meshes=[];return response({deleted:true});}throw Error(path);};
 const original=globalThis.addEventListener;globalThis.addEventListener=()=>{};
 try{ui=mount(doc,{fetch,confirm:()=>true});$('access-token').value='test-credential-aaaaaaaaaaaaaaaaaaaaaaaaaaaa';await $('connect-form').emit('submit');await $('study-list').children[0].emit('click');$('policy-ack').checked=true;
 assert.equal($('generate-mesh').disabled,false);assert.equal($('prepare-model').disabled,true);await $('generate-mesh').emit('click');assert.equal($('cancel-mesh').hidden,false);assert.equal($('generate-mesh').disabled,true);
 exam.meshes[0].status='ready';exam.meshes[0].summary={vertices:4,tetrahedra:1};await $('refresh-status').emit('click');assert.equal($('prepare-model').disabled,false);assert.equal($('mesh-file-fields').hidden,true);assert.equal($('volume-mesh').required,false);assert.match($('mesh-summary').textContent,/4 vertices.*1 tetrahedra/);
 $('setup-mode').value='file';await $('setup-mode').emit('change');$('setup-file').files=[new File(['{"schema":"fixture"}'],'setup.json')];$('model-ack').checked=true;await $('model-form').emit('submit');assert.equal(ui.client.model.source_mesh_id,C);await $('delete-mesh').emit('click');assert.equal(ui.client.mesh,null);assert.equal(ui.client.model.source_mesh_id,C);
 }finally{ui?.client.disconnect();globalThis.addEventListener=original;}
});
