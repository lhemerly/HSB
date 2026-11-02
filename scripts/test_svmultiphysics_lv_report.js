// Canvas/DOM stub checks actual LV report data and handlers; no browser render.
'use strict';
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),assert=require('node:assert/strict');
const root=path.resolve(process.argv[2]),html=fs.readFileSync(path.join(root,'index.html'),'utf8'),scripts=[...html.matchAll(/<script\b[^>]*>([\s\S]*?)<\/script>/g)].map(x=>x[1]);
assert.equal(scripts.length,2);const data=JSON.parse(scripts[0]);assert.deepEqual(data,JSON.parse(fs.readFileSync(path.join(root,'deformation.json'),'utf8')));assert.ok([3,5,20].includes(data.frames.length));const count=data.frames.length,pressure=frame=>frame.pressure_pa??frame.scheduled_pressure_pa;
const elements={},listeners={};let lines=0,interval=null,cleared=false;
const ctx={scale(){},clearRect(){},beginPath(){},stroke(){},moveTo(x,y){assert.ok(Number.isFinite(x)&&Number.isFinite(y));},lineTo(x,y){assert.ok(Number.isFinite(x)&&Number.isFinite(y));lines++;}};
for(const id of ['data','view','stats','material','identity','scale','scaleValue','frame','frameValue','fit','reset','play','jacobian','scope'])elements[id]={textContent:id==='data'?scripts[0]:'',value:id==='frame'?5:1,addEventListener(k,f){listeners[id+':'+k]=f;}};
Object.assign(elements.view,{clientWidth:900,clientHeight:520,getContext(){return ctx;},setPointerCapture(){}});
vm.runInNewContext(scripts[1],{document:{getElementById(id){assert.ok(elements[id]);return elements[id];}},window:{addEventListener(){}},devicePixelRatio:1,Math,Number,JSON,setInterval(fn){interval=fn;return 123;},clearInterval(id){assert.equal(id,123);cleared=true;}},{timeout:10000});
assert.ok(lines>0);assert.ok(elements.stats.textContent.includes(data.frames[count-1].scheduled_time_s.toFixed(2)+' s'));assert.ok(elements.stats.textContent.includes(pressure(data.frames[count-1])+' Pa'));
elements.frame.value=1;listeners['frame:input']();assert.equal(elements.frameValue.textContent,'1 / '+count);assert.ok(elements.stats.textContent.includes(data.frames[0].scheduled_time_s.toFixed(2)+' s'));assert.ok(elements.stats.textContent.includes(pressure(data.frames[0])+' Pa'));
elements.play.onclick();assert.equal(elements.play.textContent,'Pause');interval();assert.equal(elements.frameValue.textContent,'2 / '+count);elements.play.onclick();assert.ok(cleared);assert.equal(elements.play.textContent,'Play');
elements.fit.onclick();elements.scale.value=0;listeners['scale:input']();assert.equal(elements.scaleValue.textContent,'0.00×');elements.reset.onclick();assert.equal(elements.scale.value,1);
elements.view.onpointerdown({pointerId:1,clientX:5,clientY:5});elements.view.onpointermove({clientX:20,clientY:15});elements.view.onpointerup();listeners['view:wheel']({deltaY:20,preventDefault(){}});
for(const [,href] of html.matchAll(/href="([^"]+)"/g)){assert.ok(!href.includes('..')&&!href.includes('://'));assert.ok(fs.existsSync(path.join(root,href)));}
if(data.cavity){
 const curve=JSON.parse(fs.readFileSync(path.join(root,'pressure-volume.json'),'utf8'));
 assert.equal(curve.samples.length,count+1);
 const expected=[{time_s:0,cavity_volume_m3:data.cavity.initial_volume_m3,prescribed_pressure_pa:0},...data.frames.map(f=>({time_s:f.scheduled_time_s,cavity_volume_m3:f.cavity_volume_m3,prescribed_pressure_pa:pressure(f)}))];
 assert.deepEqual(curve.samples,expected);
 const rows=fs.readFileSync(path.join(root,'pressure-volume.csv'),'utf8').trim().split('\n').map(line=>line.split(','));
 assert.deepEqual(rows[0],['time_s','cavity_volume_m3','prescribed_pressure_pa']);
 assert.deepEqual(rows.slice(1).map(r=>r.map(Number)),expected.map(s=>[s.time_s,s.cavity_volume_m3,s.prescribed_pressure_pa]));
 elements.frame.value=1;listeners['frame:input']();
 assert.ok(elements.stats.textContent.includes((data.frames[0].cavity_volume_m3*1e6).toFixed(3)+' mL'));
 const plot=html.match(/id="pv-trace" points="([^"]+)"/);assert.ok(plot);
 const pairs=plot[1].split(' ').map(p=>p.split(',').map(Number));assert.equal(pairs.length,count+1);assert.ok(pairs.flat().every(Number.isFinite));
}
console.log('Actual LV embedded data, frame controls, play/pause, scale, rotation, zoom and retained links pass. Browser appearance is unverified.');
