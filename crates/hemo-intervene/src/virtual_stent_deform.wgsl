// Local coordinates, normalized by the largest mesh extent. Each invocation
// reads the immutable baseline and writes a full projected displacement.
// Retained fraction and per-vertex influence are applied in f64 by the host.
struct Capsule { a_radius: vec4<f32>, b_pad: vec4<f32> }
struct Controls {
    counts: vec4<u32>, // vertices, capsules, maximum iterations, unused
    values: vec4<f32>, // blend, tolerance, maximum displacement, hard-min ambiguity
    lower: vec4<f32>,
    upper: vec4<f32>,
}
struct Sample { distance: f32, gradient: vec3<f32>, ambiguous: u32 }
@group(0) @binding(0) var<storage, read> input_vertices: array<vec4<f32>>;
@group(0) @binding(1) var<storage, read_write> output_delta: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> capsules: array<Capsule>;
@group(0) @binding(3) var<uniform> controls: Controls;

fn capsule_sample(p: vec3<f32>, c: Capsule) -> Sample {
    let direction = c.b_pad.xyz - c.a_radius.xyz;
    let h = clamp(dot(p - c.a_radius.xyz, direction) / dot(direction, direction), 0.0, 1.0);
    let offset = p - (c.a_radius.xyz + direction * h);
    let distance = length(offset);
    var gradient = vec3<f32>(0.0);
    if distance > 1e-20 { gradient = offset / distance; }
    return Sample(distance - c.a_radius.w, gradient, 0u);
}
fn field_sample(p: vec3<f32>) -> Sample {
    var result = capsule_sample(p, capsules[0]);
    var second = 1e30;
    for (var i = 1u; i < controls.counts.y; i++) {
        let b = capsule_sample(p, capsules[i]);
        if controls.values.x == 0.0 {
            if b.distance < result.distance {
                second = min(second, result.distance);
                result = b;
            } else { second = min(second, b.distance); }
        } else {
            let h = clamp(0.5 + 0.5 * (b.distance - result.distance) / controls.values.x, 0.0, 1.0);
            result = Sample(b.distance * (1.0 - h) + result.distance * h - controls.values.x * h * (1.0 - h), result.gradient * h + b.gradient * (1.0 - h), 0u);
        }
    }
    if controls.values.x == 0.0 && second - result.distance <= controls.values.w {
        // Adjacent collinear capsules can have the same endpoint gradient.
        // Only distinct directions need f64 minimum ordering. Bound the
        // negligible direction difference against the full displacement cap.
        let direction_tolerance = 0.125 * controls.values.y / controls.values.z;
        for (var i = 0u; i < controls.counts.y; i++) {
            let other = capsule_sample(p, capsules[i]);
            if abs(other.distance - result.distance) <= controls.values.w
                && length(other.gradient - result.gradient) > direction_tolerance {
                result.ambiguous = 1u;
                break;
            }
        }
    }
    return result;
}
@compute @workgroup_size(256)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x;
    if i >= controls.counts.x { return; }
    let vertex = input_vertices[i];
    let p = vertex.xyz;
    output_delta[i] = vec4<f32>(0.0);
    if vertex.w == 0.0 || any(p < controls.lower.xyz) || any(p > controls.upper.xyz) { return; }
    // Conservative skip threshold. The host enforces the exact f64 threshold.
    if field_sample(p).distance >= -0.5 * controls.values.y { return; }
    var current = p;
    for (var iteration = 0u; iteration <= controls.counts.z; iteration++) {
        let sample = field_sample(current);
        // Hard unions have discontinuous gradients at equal capsule minima.
        // Request explicit f64 refinement instead of choosing a different
        // projection solely because of f32 minimum ordering.
        if sample.ambiguous != 0u {
            output_delta[i].w = 2.0;
            return;
        }
        if abs(sample.distance) <= 0.25 * controls.values.y {
            output_delta[i] = vec4<f32>(current - p, 1.0);
            return;
        }
        if iteration == controls.counts.z { break; }
        let gradient_squared = dot(sample.gradient, sample.gradient);
        if gradient_squared < 1e-16 {
            output_delta[i].w = -1.0;
            return;
        }
        current -= sample.gradient * (sample.distance / gradient_squared);
        if length(current - p) > controls.values.z {
            output_delta[i].w = -2.0;
            return;
        }
    }
    output_delta[i].w = -3.0;
}
