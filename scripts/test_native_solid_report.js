// Non-browser execution of the self-contained report script with a bounded
// canvas/DOM stub. Checks data identity and interaction logic, not appearance.
'use strict';
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),assert=require('node:assert/strict');
const root=path.resolve(process.argv[2]);
const direct=fs.existsSync(path.join(root,'index.html'));
const names=direct?['native']:fs.existsSync(path.join(root,'coarse-run'))?['coarse','medium','fine','stiffness','reverse']:fs.existsSync(path.join(root,'n2-run'))?['n2','n4','n8']:['n4','n8','n16'];
for(const name of names){
 const run=direct?root:path.join(root,name+'-run'),html=fs.readFileSync(path.join(run,'index.html'),'utf8');
 const scripts=[...html.matchAll(/<script\b[^>]*>([\s\S]*?)<\/script>/g)].map(x=>x[1]);assert.equal(scripts.length,2);
 const embedded=JSON.parse(scripts[0]),retained=JSON.parse(fs.readFileSync(path.join(run,'displacement.json'),'utf8'));
 assert.deepEqual(embedded,retained);
 const listeners={},elements={};let lines=0;
 const ctx={scale(){},clearRect(){},beginPath(){},stroke(){},fillText(){},moveTo(x,y){assert.ok(Number.isFinite(x)&&Number.isFinite(y));},lineTo(x,y){assert.ok(Number.isFinite(x)&&Number.isFinite(y));lines++;}};
 for(const id of ['data','view','stats','material','identity','scale','scaleValue','fit','reset','topology']) elements[id]={textContent:id==='data'?scripts[0]:'',hidden:id==='topology',value:1,addEventListener(k,f){listeners[id+':'+k]=f;}};
 Object.assign(elements.view,{clientWidth:900,clientHeight:520,getContext(){return ctx;},setPointerCapture(){}});
 vm.runInNewContext(scripts[1],{document:{getElementById(id){assert.ok(elements[id]);return elements[id];}},window:{addEventListener(){}},devicePixelRatio:1,Math,Number,JSON},{timeout:10000});
 assert.ok(lines>0);elements.fit.onclick();assert.match(elements.scaleValue.textContent,/×$/);
 if(embedded.solid_face_complex){assert.equal(elements.topology.hidden,false);assert.match(elements.topology.textContent,/Local stress near boundary singularities is unvalidated/);assert.ok(elements.topology.textContent.includes(String(embedded.boundary_edge_statistics.edges_without_two_boundary_faces)));}
 else assert.equal(elements.topology.hidden,true);
 elements.scale.value=0;listeners['scale:input']();assert.equal(elements.scaleValue.textContent,'0.00×');
 elements.view.onpointerdown({pointerId:1,clientX:10,clientY:20});elements.view.onpointermove({clientX:25,clientY:30});elements.view.onpointerup();
 let prevented=false;listeners['view:wheel']({deltaY:20,preventDefault(){prevented=true;}});assert.ok(prevented);
 elements.reset.onclick();assert.equal(elements.scale.value,1);
 for(const [,href] of html.matchAll(/href="([^"]+)"/g)){assert.ok(!href.includes('..')&&!href.includes('://'));assert.ok(fs.existsSync(path.join(run,href)));}
 console.log(`${name}: embedded data, links and drawing/interaction logic pass`);
}
console.log('This check does not render a browser screenshot or certify visual appearance.');
