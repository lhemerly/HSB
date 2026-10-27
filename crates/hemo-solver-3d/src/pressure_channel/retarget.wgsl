struct Params { plane: u32, offset: f32, left: f32, right: f32 };
struct Diag { status: atomic<u32>, max_speed: atomic<u32>, _pad0: u32, _pad1: u32 };
@group(0) @binding(0) var<storage, read> inner: array<f32>;
@group(0) @binding(1) var<storage, read_write> output: array<f32>;
@group(0) @binding(2) var<uniform> p: Params;
@group(0) @binding(3) var<storage, read_write> diag: Diag;
const C = array<vec3<i32>,19>(vec3<i32>(0,0,0),vec3<i32>(1,0,0),vec3<i32>(-1,0,0),
 vec3<i32>(0,1,0),vec3<i32>(0,-1,0),vec3<i32>(0,0,1),vec3<i32>(0,0,-1),
 vec3<i32>(1,1,0),vec3<i32>(-1,-1,0),vec3<i32>(1,-1,0),vec3<i32>(-1,1,0),
 vec3<i32>(1,0,1),vec3<i32>(-1,0,-1),vec3<i32>(1,0,-1),vec3<i32>(-1,0,1),
 vec3<i32>(0,1,1),vec3<i32>(0,-1,-1),vec3<i32>(0,1,-1),vec3<i32>(0,-1,1));
const W = array<f32,19>(1.0/3.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,
 1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,
 1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0);
fn equilibrium(q:u32,delta:f32,u:vec3<f32>)->f32 {
 let cu=dot(vec3<f32>(C[q]),u);
 return W[q]*(delta+(1.0+delta)*(3.0*cu+4.5*cu*cu-1.5*dot(u,u)));
}
@compute @workgroup_size(64)
fn retarget(@builtin(global_invocation_id) gid:vec3<u32>) {
 let cell=gid.x;
 if cell<2u*p.plane {
  let side=cell/p.plane;let at=cell*19u;var delta=p.offset;var m=vec3<f32>(0.0);
  for (var q=0u;q<19u;q++) {let v=inner[at+q];delta+=v;m+=v*vec3<f32>(C[q]);}
  let rho=1.0+delta;let u=m/rho;
  if !(rho>0.05 && rho<4.0 && dot(u,u)<0.25) {atomicOr(&diag.status,64u);}
  let target_delta=select(p.left,p.right,side==1u);var new_delta=p.offset;var new_m=vec3<f32>(0.0);
  for (var q=0u;q<19u;q++) {
   let value=equilibrium(q,target_delta,u)+inner[at+q]-equilibrium(q,delta,u);
   output[at+q]=value;new_delta+=value;new_m+=value*vec3<f32>(C[q]);
   if !(value+W[q]>0.0 && value+W[q]<4.0) {atomicOr(&diag.status,128u);}
  }
  let new_rho=1.0+new_delta;let new_u=new_m/new_rho;let speed=dot(new_u,new_u);
  if !(new_rho>0.05 && new_rho<4.0 && speed<0.25) {atomicOr(&diag.status,256u);}
  else {atomicMax(&diag.max_speed,bitcast<u32>(speed));}
 }
}
