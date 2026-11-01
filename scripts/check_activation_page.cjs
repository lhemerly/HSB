// Logic/data check with DOM/canvas stubs; this does not verify browser appearance.
'use strict';
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const html=fs.readFileSync(process.argv[2],'utf8');
const encoded=html.match(/<script type="application\/json" id="data">([\s\S]*?)<\/script>/)[1];
const data=JSON.parse(encoded), nodes=new Map();
const noop=()=>{};const ctx=new Proxy({}, {get:(o,k)=>o[k]||noop});
function node(id){if(!nodes.has(id))nodes.set(id,{id,value:id==='scale'?'100':id==='field'?'membrane_potential_mv':'0',width:1050,height:id==='trace'?220:440,textContent:'',children:[],appendChild(x){this.children.push(x)},getContext(){return ctx},setPointerCapture:noop});return nodes.get(id)}
node('data').textContent=encoded;let tick;
const context={document:{getElementById:node,createElement:()=>({textContent:'',children:[],appendChild(x){this.children.push(x)}})},setInterval(fn){tick=fn;return 1},clearInterval:noop};
const script=html.match(/<\/script><script>([\s\S]*?)<\/script>/)[1];
vm.runInNewContext(script,context,{timeout:10000});
assert.equal(node('status').children.length,data.frames.length);
if(data.first_step_reference.comparison_applicable===false) assert.ok(node('reference').textContent.includes('do not apply'));
assert.ok(node('notice').textContent.includes('stopping checks remain failed'));
assert.equal(node('frame').max,data.frames.length-1);
for(const key of ['membrane_potential_mv','calcium_umol_l','total_active_tension_pa']){node('field').value=key;node('field').onchange();node('frame').value=data.frames.length-1;node('frame').oninput();assert.ok(node('stats').textContent.includes(data.frames.at(-1).ranges[key][0].toExponential(4)))}
node('view').onpointerdown({clientX:10,clientY:20,pointerId:1});node('view').onpointermove({clientX:80,clientY:40});node('view').onpointerup();
node('scale').value=1000;node('scale').oninput();node('play').onclick();tick();node('play').onclick();
assert.ok(node('native').href.endsWith(`result_${String(data.frames.length).padStart(3,'0')}.vtu`));
console.log(JSON.stringify({frames:data.frames.length,model:data.experiment.model,field_switch_frame_rotate_scale_play_logic:'passed',browser_visual_review:'not_performed'}));
