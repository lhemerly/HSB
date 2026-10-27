struct Params {
    nx: u32, ny: u32, nz: u32, wall_y: u32,
    omega: f32, acceleration: f32, _pad0: f32, _pad1: f32,
};
struct Diagnostic { status: atomic<u32>, max_speed_bits: atomic<u32> };
@group(0) @binding(0) var<storage, read> old: array<f32>;
@group(0) @binding(1) var<storage, read_write> next: array<f32>;
@group(0) @binding(2) var<uniform> p: Params;
@group(0) @binding(3) var<storage, read_write> diag: Diagnostic;
@group(0) @binding(4) var<storage, read> sources: array<u32>;
var<workgroup> speeds: array<f32, 64>;

const C = array<vec3<i32>,19>(
  vec3<i32>(0,0,0), vec3<i32>(1,0,0), vec3<i32>(-1,0,0),
  vec3<i32>(0,1,0), vec3<i32>(0,-1,0), vec3<i32>(0,0,1), vec3<i32>(0,0,-1),
  vec3<i32>(1,1,0), vec3<i32>(-1,-1,0), vec3<i32>(1,-1,0), vec3<i32>(-1,1,0),
  vec3<i32>(1,0,1), vec3<i32>(-1,0,-1), vec3<i32>(1,0,-1), vec3<i32>(-1,0,1),
  vec3<i32>(0,1,1), vec3<i32>(0,-1,-1), vec3<i32>(0,1,-1), vec3<i32>(0,-1,1));
const O = array<u32,19>(0u,2u,1u,4u,3u,6u,5u,8u,7u,10u,9u,12u,11u,14u,13u,16u,15u,18u,17u);
const W = array<f32,19>(1.0/3.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,1.0/18.0,
  1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,
  1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0,1.0/36.0);

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>, @builtin(local_invocation_id) lid: vec3<u32>) {
    let index = gid.x;
    var peak = 0.0;
    if index < p.nx {
        var g: array<f32,19>;
        var delta = p._pad0;
        var momentum = vec3<f32>(0.0);
        for (var q=0u; q<19u; q++) {
            let c = C[q];
            g[q]=old[sources[index*19u+q]];
            delta+=g[q];
            momentum+=g[q]*vec3<f32>(c);
        }
        let rho=1.0+delta;
        if !(rho > 0.05 && rho < 4.0) {
            atomicOr(&diag.status,1u);
            for (var q=0u; q<19u; q++) { next[index*19u+q]=g[q]; }
        } else {
            var u=momentum/rho;
            if p.wall_y != 0u { u.x+=0.5*p.acceleration; }
            let speed2=dot(u,u);
            if !(speed2 < 0.25) { atomicOr(&diag.status,2u); }
            var after_delta=p._pad0;
            var after_momentum=vec3<f32>(0.0);
            var correction_sum=0.0; var compensation=0.0;
            for (var q=0u; q<19u; q++) {
                let c=vec3<f32>(C[q]);
                let cu=dot(c,u);
                let eq=W[q]*(delta+rho*(3.0*cu+4.5*cu*cu-1.5*speed2));
                var value=g[q]-p.omega*(g[q]-eq);
                if p.wall_y != 0u {
                    let force=W[q]*(1.0-0.5*p.omega)*rho*p.acceleration*(3.0*(c.x-u.x)+9.0*cu*c.x);
                    value+=force;
                }
                next[index*19u+q]=value;
                if p._pad1 != 0.0 {
                    let y=(value-g[q])-compensation; let t=correction_sum+y;
                    compensation=(t-correction_sum)-y; correction_sum=t;
                }
                after_delta+=value;
                after_momentum+=value*c;
            }
            if p._pad1 != 0.0 {
                let before=next[index*19u]; let corrected=before-correction_sum;
                next[index*19u]=corrected; after_delta+=corrected-before;
            }
            let after_rho=1.0+after_delta;
            if !(after_rho > 0.05 && after_rho < 4.0) { atomicOr(&diag.status,4u); }
            else {
                var after=after_momentum/after_rho;
                if p.wall_y != 0u { after.x+=0.5*p.acceleration; }
                let after_speed2=dot(after,after);
                if !(after_speed2 < 0.25) { atomicOr(&diag.status,8u); }
                else { peak=after_speed2; }
            }
        }
    }
    speeds[lid.x]=peak;
    workgroupBarrier();
    var stride=32u;
    while stride > 0u {
        if lid.x < stride { speeds[lid.x]=max(speeds[lid.x],speeds[lid.x+stride]); }
        workgroupBarrier(); stride/=2u;
    }
    if lid.x==0u { atomicMax(&diag.max_speed_bits,bitcast<u32>(speeds[0])); }
}
