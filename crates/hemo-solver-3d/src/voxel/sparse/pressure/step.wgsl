struct Params {
    cells:u32,nodes:u32,ports:u32,links:u32,
    boundary_offset:u32,node_offset:u32,link_offset:u32,stride:u32,
    steps:u32,slots:u32,corrected:u32,_pad0:u32,
    omega:f32,offset:f32,_pad1:f32,_pad2:f32,
};
struct Diag { status:atomic<u32>, max_speed:atomic<u32>, step:atomic<u32>, _pad:u32 };
@group(0) @binding(0) var<storage,read> old:array<f32>;
@group(0) @binding(1) var<storage,read_write> next:array<f32>;
@group(0) @binding(2) var<uniform> p:Params;
@group(0) @binding(3) var<storage,read_write> diag:Diag;
@group(0) @binding(4) var<storage,read> topology_data:array<u32>;
@group(0) @binding(5) var<storage,read> targets:array<f32>;
@group(0) @binding(6) var<storage,read_write> ledger:array<f32>;
const C = array<vec3<i32>,19>(vec3<i32>(0,0,0),vec3<i32>(1,0,0),vec3<i32>(-1,0,0),
 vec3<i32>(0,1,0),vec3<i32>(0,-1,0),vec3<i32>(0,0,1),vec3<i32>(0,0,-1),
 vec3<i32>(1,1,0),vec3<i32>(-1,-1,0),vec3<i32>(1,-1,0),vec3<i32>(-1,1,0),
 vec3<i32>(1,0,1),vec3<i32>(-1,0,-1),vec3<i32>(1,0,-1),vec3<i32>(-1,0,1),
 vec3<i32>(0,1,1),vec3<i32>(0,-1,-1),vec3<i32>(0,1,-1),vec3<i32>(0,-1,1));
const W = array<f32,19>(1.0/3.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,
 1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,
 1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0);
fn equilibrium(q:u32,delta:f32,u:vec3<f32>)->f32 {
 let cu=dot(vec3<f32>(C[q]),u);return W[q]*(delta+(1.0+delta)*(3.0*cu+4.5*cu*cu-1.5*dot(u,u)));
}
@compute @workgroup_size(64)
fn interior(@builtin(global_invocation_id) gid:vec3<u32>){
 let i=gid.x;if i>=p.cells{return;}let step=atomicLoad(&diag.step);if step>=p.steps{atomicOr(&diag.status,1u);return;}
 let slot=(step%p.slots)*p.stride;ledger[slot+i]=0.0;
 if topology_data[p.boundary_offset+i]!=0xffffffffu{return;}
 let here=i*19u;var g:array<f32,19>;var delta=p.offset;var momentum=vec3<f32>(0.0);
 for(var q=0u;q<19u;q++){let v=old[topology_data[here+q]];g[q]=v;delta+=v;momentum+=v*vec3<f32>(C[q]);if !(v+W[q]>0.0&&v+W[q]<4.0){atomicOr(&diag.status,2u);}}
 let rho=1.0+delta;let u=momentum/rho;if !(rho>0.05&&rho<4.0&&dot(u,u)<0.25){atomicOr(&diag.status,4u);}
 var collision=0.0;var collision_c=0.0;var correction=0.0;var correction_c=0.0;var after_delta=p.offset;var after_m=vec3<f32>(0.0);
 for(var q=0u;q<19u;q++){
  let v=g[q]-p.omega*(g[q]-equilibrium(q,delta,u));next[here+q]=v;
  let change=v-g[q];let cy=change-collision_c;let ct=collision+cy;collision_c=(ct-collision)-cy;collision=ct;
  if p.corrected!=0u{let y=change-correction_c;let t=correction+y;correction_c=(t-correction)-y;correction=t;}
  after_delta+=v;after_m+=v*vec3<f32>(C[q]);if !(v+W[q]>0.0&&v+W[q]<4.0){atomicOr(&diag.status,8u);}
 }
 if p.corrected!=0u{let previous=next[here];let v=previous-correction;next[here]=v;let change=v-previous;let cy=change-collision_c;let ct=collision+cy;collision_c=(ct-collision)-cy;collision=ct;after_delta+=change;if !(v+W[0]>0.0&&v+W[0]<4.0){atomicOr(&diag.status,16u);}}
 ledger[slot+i]=collision;let after_rho=1.0+after_delta;let after_u=after_m/after_rho;let speed=dot(after_u,after_u);
 if !(after_rho>0.05&&after_rho<4.0&&speed<0.25){atomicOr(&diag.status,32u);}else{atomicMax(&diag.max_speed,bitcast<u32>(speed));}
}
@compute @workgroup_size(64)
fn transfer(@builtin(global_invocation_id) gid:vec3<u32>){
 let i=gid.x;if i>=p.links{return;}let step=atomicLoad(&diag.step);if step>=p.steps{atomicOr(&diag.status,64u);return;}
 let base=p.link_offset+i*3u;let value=old[topology_data[base]]-old[topology_data[base+1u]];
 if !(abs(value)<8.0){atomicOr(&diag.status,128u);}ledger[(step%p.slots)*p.stride+p.cells+i]=value;
}
@compute @workgroup_size(64)
fn boundary(@builtin(global_invocation_id) gid:vec3<u32>){
 let i=gid.x;if i>=p.nodes{return;}let step=atomicLoad(&diag.step);if step>=p.steps{atomicOr(&diag.status,256u);return;}
 let base=p.node_offset+i*4u;let dst=topology_data[base]*19u;let src=topology_data[base+1u]*19u;let port=topology_data[base+2u];var delta=p.offset;var momentum=vec3<f32>(0.0);
 for(var q=0u;q<19u;q++){let v=next[src+q];delta+=v;momentum+=v*vec3<f32>(C[q]);}
 let rho=1.0+delta;let u=momentum/rho;if !(rho>0.05&&rho<4.0&&dot(u,u)<0.25){atomicOr(&diag.status,512u);}
 let cap_fraction=bitcast<f32>(topology_data[base+3u]);var target_delta=targets[step*p.ports+port];
 if cap_fraction!=1.0{target_delta=delta+(target_delta-delta)/cap_fraction;}
 var new_delta=p.offset;var new_m=vec3<f32>(0.0);
 for(var q=0u;q<19u;q++){let v=equilibrium(q,target_delta,u)+next[src+q]-equilibrium(q,delta,u);next[dst+q]=v;new_delta+=v;new_m+=v*vec3<f32>(C[q]);if !(v+W[q]>0.0&&v+W[q]<4.0){atomicOr(&diag.status,1024u);}}
 let new_rho=1.0+new_delta;let new_u=new_m/new_rho;let speed=dot(new_u,new_u);if !(new_rho>0.05&&new_rho<4.0&&speed<0.25){atomicOr(&diag.status,2048u);}else{atomicMax(&diag.max_speed,bitcast<u32>(speed));}
}
@compute @workgroup_size(1)
fn advance_clock(){atomicAdd(&diag.step,1u);}
