//! Synthetic resection topology composed with the existing mesh clip/cap kernel.
#[path = "../tests/common/graft.rs"]
mod common;
use hemo_geom::{
    HalfEdgeMesh, Point3, Vector3,
    centerline::CenterlineNode,
    centerline_refit::refit_clearances,
    csg::{Boolmesh, validate_solid},
    surface_ops::{ClipPlane, cap_boundaries, clip_surface, connected_components},
};
use hemo_intervene::{
    graft::construct_bypass, graft_topology::attach_graft, resection_topology::clip_topology,
};
use serde_json::json;
use std::time::Instant;
fn mesh(s: &HalfEdgeMesh) -> serde_json::Value {
    json!({"vertices_m":s.mesh().vertices(), "triangles":s.mesh().triangles(),
        "boundary_loops":s.boundary_loops()})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let (host, original, plan) = common::fixture();
    let graft = construct_bypass(&host, &original, plan, &Boolmesh, Default::default())?;
    let path = graft
        .graft_samples
        .iter()
        .map(|s| CenterlineNode {
            position_m: s.position_m,
            radius_m: plan.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let source = attach_graft(
        &original,
        [plan.proximal, plan.distal],
        &path,
        Default::default(),
    )?;
    let mut cases = Vec::new();
    for (label, specifications) in [
        ("distal_resection", vec![(2, 0.023, 1.0)]),
        ("middle_slab", vec![(2, 0.025, 1.0), (2, 0.015, -1.0)]),
        ("bypass_middle_removed", vec![(0, 0.006, 1.0)]),
    ] {
        let planes = specifications
            .iter()
            .map(|&(axis, coordinate, sign)| {
                let mut p = Point3::origin();
                p[axis] = coordinate;
                let mut n = Vector3::zeros();
                n[axis] = sign;
                ClipPlane::new(p, n)
            })
            .collect::<hemo_core::Result<Vec<_>>>()?;
        let started = Instant::now();
        let topology = clip_topology(&source.graph, &planes, Default::default())?;
        let topology_seconds = started.elapsed().as_secs_f64();
        let mut wall = graft.surface.clone();
        let mut capped = graft.surface.clone();
        for &plane in &planes {
            wall = clip_surface(&wall, plane, false, Default::default())?;
            capped = clip_surface(&capped, plane, true, Default::default())?;
        }
        let measured = refit_clearances(&wall, &topology.graph, Default::default())?;
        let closed = cap_boundaries(&capped, Default::default())?;
        let validation_work = validate_solid(&closed, 1e-9, 20_000_000)?;
        cases.push(json!({
            "label":label,"planes":planes.iter().map(|p| json!({"point_m":p.point_m(),"normal":p.normal()})).collect::<Vec<_>>(),
            "graph":topology.graph,"measured_graph":measured.graph,
            "correspondence":topology.correspondence,"cut_terminals":topology.cut_terminals,
            "components":topology.components,"diagnostics":topology.diagnostics,"refit":measured.diagnostics,
            "wall_surface":mesh(&wall),"capped_cuts_surface":mesh(&capped),"closed_surface":mesh(&closed),
            "mesh_components":connected_components(&closed).len(),"validation_work":validation_work,
            "topology_seconds":topology_seconds,"composed_seconds":started.elapsed().as_secs_f64(),
            "mapped_intervals":source.graph.branches().iter().map(|b| Ok(json!({"source_branch_id":b.id,
                "mapped":topology.correspondence.map_interval(b.id,0.1,0.9)?}))).collect::<hemo_core::Result<Vec<_>>>()?,
            "port_mapping":source.graph.branches().iter().map(|b| Ok(json!({"source_branch_id":b.id,
                "start":topology.correspondence.retained_port(b.id,false)?,
                "end":topology.correspondence.retained_port(b.id,true)?}))).collect::<hemo_core::Result<Vec<_>>>()?,
        }));
    }
    println!(
        "{}",
        json!({"schema":"hemo-resection-topology-demo-v1","data_kind":"synthetic",
        "external_publication":false,"source":{"surface":mesh(&graft.surface),"graph":source.graph},"cases":cases,
        "limitations":["Explicit graph clipping and composition with existing mesh kernels; no revision, solver boundary assignment, REST or MCP resection integration.",
        "Radii in graph are interpolated; measured_graph uses actual clipped-wall clearances and excludes artificial cut caps.",
        "All connected components are retained. No physiological or clinical validation and no public dataset publication.",
        "Fixture cut planes do not intersect each other inside the retained lumen; general cap-to-terminal correspondence remains to be integrated."]})
    );
    Ok(())
}
