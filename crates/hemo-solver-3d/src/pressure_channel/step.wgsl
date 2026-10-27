struct Params { nx: u32, ny: u32, nz: u32, groups: u32, steps: u32, collision_mode: u32, _pad1: u32, _pad2: u32, omega: f32, offset: f32, _pad3: f32, _pad4: f32 };
struct Diag { status: atomic<u32>, max_speed: atomic<u32>, step: atomic<u32>, _pad: u32 };
@group(0) @binding(0) var<storage, read> old: array<f32>;
@group(0) @binding(1) var<storage, read_write> next: array<f32>;
@group(0) @binding(2) var<uniform> p: Params;
@group(0) @binding(3) var<storage, read_write> diag: Diag;
@group(0) @binding(4) var<storage, read_write> ledger: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read> schedule: array<vec2<f32>>;
const C = array<vec3<i32>,19>(vec3<i32>(0,0,0),vec3<i32>(1,0,0),vec3<i32>(-1,0,0),
 vec3<i32>(0,1,0),vec3<i32>(0,-1,0),vec3<i32>(0,0,1),vec3<i32>(0,0,-1),
 vec3<i32>(1,1,0),vec3<i32>(-1,-1,0),vec3<i32>(1,-1,0),vec3<i32>(-1,1,0),
 vec3<i32>(1,0,1),vec3<i32>(-1,0,-1),vec3<i32>(1,0,-1),vec3<i32>(-1,0,1),
 vec3<i32>(0,1,1),vec3<i32>(0,-1,-1),vec3<i32>(0,1,-1),vec3<i32>(0,-1,1));
const O = array<u32,19>(0u,2u,1u,4u,3u,6u,5u,8u,7u,10u,9u,12u,11u,14u,13u,16u,15u,18u,17u);
const W = array<f32,19>(1.0/3.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,
 1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,
 1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0);
var<workgroup> lefts: array<f32,64>;
var<workgroup> rights: array<f32,64>;
var<workgroup> collisions: array<f32,64>;
var<workgroup> speeds: array<f32,64>;

fn equilibrium(q:u32, delta:f32, u:vec3<f32>) -> f32 {
    let cu=dot(vec3<f32>(C[q]),u);
    return W[q]*(delta+(1.0+delta)*(3.0*cu+4.5*cu*cu-1.5*dot(u,u)));
}
fn index(x:u32,y:u32,z:u32)->u32 {return (z*p.ny*p.nx+y*p.nx+x)*19u;}
fn wrap(value:u32,c:i32)->u32 {
    if c==1 {if value==0u {return p.nz-1u;} return value-1u;}
    if c== -1 {if value+1u==p.nz {return 0u;} return value+1u;}
    return value;
}
@compute @workgroup_size(64)
fn interior(@builtin(global_invocation_id) gid:vec3<u32>,@builtin(local_invocation_id) lid:vec3<u32>,@builtin(workgroup_id) wid:vec3<u32>) {
    var left=0.0;var right=0.0;var collision=0.0;var peak=0.0;
    let cell=gid.x;let count=p.nx*p.ny*p.nz;
    if cell<count {
        let x=cell%p.nx;let y=(cell/p.nx)%p.ny;let z=cell/(p.nx*p.ny);
        if x>0u && x+1u<p.nx {
            var g:array<f32,19>;var delta=p.offset;var momentum=vec3<f32>(0.0);
            let here=cell*19u;
            for (var q=0u;q<19u;q++) {
                let c=C[q];let sy=i32(y)-c.y;let blocked=sy<0 || sy>=i32(p.ny);
                var src=here+O[q];
                if !blocked {src=index(u32(i32(x)-c.x),u32(sy),wrap(z,c.z))+q;}
                g[q]=old[src];
                if !(g[q]+W[q]>0.0 && g[q]+W[q]<4.0) {atomicOr(&diag.status,1u);}
                delta+=g[q];momentum+=g[q]*vec3<f32>(c);
                if !blocked && x==1u && c.x==1 {left+=old[src]+W[q];}
                if !blocked && x+2u==p.nx && c.x== -1 {right+=old[src]+W[q];}
                let dy=i32(y)+c.y;
                if dy>=0 && dy<i32(p.ny) && x==1u && c.x== -1 {left-=old[here+q]+W[q];}
                if dy>=0 && dy<i32(p.ny) && x+2u==p.nx && c.x==1 {right-=old[here+q]+W[q];}
            }
            let rho=1.0+delta;
            if !(rho>0.05 && rho<4.0) {atomicOr(&diag.status,2u);}
            let u=momentum/rho;
            if !(dot(u,u)<0.25) {atomicOr(&diag.status,4u);}
            var after_delta=p.offset;var after_m=vec3<f32>(0.0);
            var correction_sum=0.0;var compensation=0.0;
            for (var q=0u;q<19u;q++) {
                let v=g[q]-p.omega*(g[q]-equilibrium(q,delta,u));
                next[here+q]=v;collision+=v-g[q];after_delta+=v;after_m+=v*vec3<f32>(C[q]);
                if p.collision_mode==1u {
                    let y=(v-g[q])-compensation;let t=correction_sum+y;
                    compensation=(t-correction_sum)-y;correction_sum=t;
                }
                if !(v+W[q]>0.0 && v+W[q]<4.0) {atomicOr(&diag.status,8u);}
            }
            if p.collision_mode==1u {
                let before=next[here];let corrected=before-correction_sum;next[here]=corrected;
                collision+=corrected-before;after_delta+=corrected-before;
                if !(corrected+W[0]>0.0 && corrected+W[0]<4.0) {atomicOr(&diag.status,8u);}
            }
            let after_rho=1.0+after_delta;let after_u=after_m/after_rho;
            if !(after_rho>0.05 && after_rho<4.0 && dot(after_u,after_u)<0.25) {atomicOr(&diag.status,16u);}
            peak=dot(after_u,after_u);
        }
    }
    lefts[lid.x]=left;rights[lid.x]=right;collisions[lid.x]=collision;speeds[lid.x]=peak;
    workgroupBarrier();var stride=32u;
    while stride>0u {
        if lid.x<stride {lefts[lid.x]+=lefts[lid.x+stride];rights[lid.x]+=rights[lid.x+stride];
            collisions[lid.x]+=collisions[lid.x+stride];speeds[lid.x]=max(speeds[lid.x],speeds[lid.x+stride]);}
        workgroupBarrier();stride/=2u;
    }
    if lid.x==0u {
        let step=atomicLoad(&diag.step);
        if step<p.steps {ledger[step*p.groups+wid.x]=vec4<f32>(lefts[0],rights[0],collisions[0],speeds[0]);}
        else {atomicOr(&diag.status,32u);}
        atomicMax(&diag.max_speed,bitcast<u32>(speeds[0]));
    }
}

@compute @workgroup_size(64)
fn boundary(@builtin(global_invocation_id) gid:vec3<u32>) {
    let cell=gid.x;let plane=p.ny*p.nz;
    if cell<2u*plane {
        let side=cell/plane;let yz=cell%plane;let y=yz%p.ny;let z=yz/p.ny;
        let x=select(0u,p.nx-1u,side==1u);let xi=select(1u,p.nx-2u,side==1u);
        let dst=index(x,y,z);let src=index(xi,y,z);var delta=p.offset;var m=vec3<f32>(0.0);
        for (var q=0u;q<19u;q++) {let v=next[src+q];delta+=v;m+=v*vec3<f32>(C[q]);}
        let rho=1.0+delta;let u=m/rho;
        if !(rho>0.05 && rho<4.0 && dot(u,u)<0.25) {atomicOr(&diag.status,64u);}
        let step=atomicLoad(&diag.step);
        if step>=p.steps {atomicOr(&diag.status,512u);return;}
        let target_delta=select(schedule[step].x,schedule[step].y,side==1u);
        var new_delta=p.offset;var new_m=vec3<f32>(0.0);
        for (var q=0u;q<19u;q++) {
            let value=equilibrium(q,target_delta,u)+next[src+q]-equilibrium(q,delta,u);
            next[dst+q]=value;new_delta+=value;new_m+=value*vec3<f32>(C[q]);
            if !(value+W[q]>0.0 && value+W[q]<4.0) {atomicOr(&diag.status,128u);}
        }
        let new_rho=1.0+new_delta;let new_u=new_m/new_rho;let speed=dot(new_u,new_u);
        if !(new_rho>0.05 && new_rho<4.0 && speed<0.25) {atomicOr(&diag.status,256u);}
        else {atomicMax(&diag.max_speed,bitcast<u32>(speed));}
    }
}

@compute @workgroup_size(1)
fn advance_clock() { atomicAdd(&diag.step,1u); }
