//! Explicit synthetic graft, exported for independent topology/geometry checks.
#[path = "../tests/common/graft.rs"]
mod common;
use hemo_geom::{
    HalfEdgeMesh,
    centerline::CenterlineNode,
    csg::{Boolmesh, Operand},
    surface_ops::{SurfaceOptions, cap_boundaries},
};
use hemo_intervene::{
    graft::{BypassOptions, construct_bypass},
    graft_topology::attach_graft,
};
use hemo_io::export::{
    BufferVisualizationExporter, Compression, ExportFormat, ExportOptions, VertexFields,
    VisualizationExporter,
};
use serde_json::json;
use std::{path::PathBuf, time::Instant};
fn mesh(s: &HalfEdgeMesh) -> serde_json::Value {
    json!({"vertices_m":s.mesh().vertices().iter().map(|p| [p.x,p.y,p.z]).collect::<Vec<_>>(),"triangles":s.mesh().triangles(),"boundary_loops":s.boundary_loops()})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 1 {
        return Err("usage: graft_demo OUTPUT_DIRECTORY".into());
    }
    let directory = PathBuf::from(&args[0]);
    std::fs::create_dir_all(&directory)?;
    let (host, graph, plan) = common::fixture();
    let options = BypassOptions::default();
    let start = Instant::now();
    let result = construct_bypass(&host, &graph, plan, &Boolmesh, options)?;
    let operation_seconds = start.elapsed().as_secs_f64();
    let path = result
        .graft_samples
        .iter()
        .map(|s| CenterlineNode {
            position_m: s.position_m,
            radius_m: plan.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let topology = attach_graft(
        &graph,
        [plan.proximal, plan.distal],
        &path,
        Default::default(),
    )?;
    for (name, surface) in [("baseline.glb", &host), ("bypass.glb", &result.surface)] {
        let payload = BufferVisualizationExporter.export(
            surface.mesh(),
            &VertexFields::default(),
            ExportOptions {
                format: ExportFormat::Glb,
                compression: Compression::None,
                maximum_bytes: 50_000_000,
            },
        )?;
        std::fs::write(directory.join(name), payload.bytes)?;
    }
    let closed = cap_boundaries(&result.surface, SurfaceOptions::default())?;
    let baseline = cap_boundaries(&host, SurfaceOptions::default())?;
    println!(
        "{}",
        json!({
            "schema":"hemo-bypass-geometry-demo-v1","data_kind":"synthetic","clinical_prediction":false,"external_publication":false,
            "input":{"host":mesh(&host),"centerline_nodes":graph.nodes(),"centerline_branches":graph.branches(),
                "proximal":{"branch_id":plan.proximal.branch_id,"normalized_s":plan.proximal.normalized_s},
                "distal":{"branch_id":plan.distal.branch_id,"normalized_s":plan.distal.normalized_s},
                "control_points_m":plan.control_points_m.map(|p| [p.x,p.y,p.z]),"lumen_radius_m":plan.lumen_radius.value},
            "options":{"maximum_chord_m":options.tube.maximum_chord_m,"curve_tolerance_m":options.tube.curve_tolerance_m,"radial_segments":options.tube.radial_segments,"maximum_rings":options.tube.maximum_rings,"tube_validation_tolerance_m":options.tube.validation_tolerance_m,"tube_validation_work":options.tube.maximum_validation_work,
                "boolean_tolerance_m":options.boolean.tolerance_m,"maximum_input_triangles":options.boolean.maximum_input_triangles,"maximum_output_triangles":options.boolean.maximum_output_triangles,"maximum_face_pairs":options.boolean.maximum_face_pairs,"maximum_validation_work":options.boolean.maximum_validation_work,
                "cap_tolerance_m":options.capping.tolerance_m,"maximum_cap_vertices":options.capping.max_vertices,"maximum_cap_triangles":options.capping.max_triangles,"maximum_boundary_vertices":options.capping.max_boundary_vertices,
                "smoothing_rings":options.smoothing.neighbor_rings,"smoothing_iterations":options.smoothing.iterations,"smoothing_relaxation":options.smoothing.relaxation,"smoothing_maximum_displacement_m":options.smoothing.maximum_displacement_m},
            "output":{"surface":mesh(&result.surface),"closed_surface":mesh(&closed),"closed_baseline":mesh(&baseline),"boundary_mapping":result.boundary_mapping,"junction_vertices":result.junction_vertices,
                "graft_samples":result.graft_samples.iter().map(|s| json!({"parameter":s.parameter,"position_m":[s.position_m.x,s.position_m.y,s.position_m.z]})).collect::<Vec<_>>(),
                "face_support_operands":result.face_sources.iter().map(|s| match s.operand {Operand::Left=>"host",Operand::Right=>"graft"}).collect::<Vec<_>>(),
                "baseline_volume_m3":baseline.signed_volume_m3()?,"bypass_volume_m3":closed.signed_volume_m3()?,"boolean":result.boolean,"smoothing":result.smoothing},
            "operation_seconds":operation_seconds,
            "graph_topology":{"graph":topology.graph,"graft_branch_id":topology.graft_branch_id,
                "attachment_nodes":topology.attachment_nodes,"correspondence":topology.correspondence,
                "effective_sites":topology.effective_sites.map(|s|json!({"branch_id":s.branch_id,"normalized_s":s.normalized_s})),
                "example_interval":{"source_branch_id":7,"start_s":0.1,"end_s":0.9,"mapped":topology.correspondence.map_interval(7,0.1,0.9)?},
                "port_mapping":graph.branches().iter().map(|b| Ok(json!({"source_branch_id":b.id,"start_branch_id":topology.correspondence.map_port(b.id,false)?,"end_branch_id":topology.correspondence.map_port(b.id,true)?}))).collect::<hemo_core::Result<Vec<_>>>()?,
                "radius_provenance":"Original host radii and nominal graft interior radii; shared junction radii come from the host. No post-union clearance refresh or cross-sectional area measurement."},
            "limitations":["Geometry and explicit graph correspondence only; material/radius refresh and revision/twin/API bypass integration remain pending.","Source support is not unique material ancestry after coplanar retriangulation.","Single synthetic observation, not a performance distribution or patient validation."]
        })
    );
    Ok(())
}
