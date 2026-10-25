//! Synthetic tagged-lumen bypass geometry, independent of twin/API publication.
#[path = "../tests/common/lumen_bypass.rs"]
mod common;
use hemo_geom::{
    centerline::CenterlineNode, centerline_refit::refit_lumen, csg::Boolmesh, lumen::LumenSurface,
};
use hemo_intervene::{graft::*, graft_topology::*};
use serde_json::{Value, json};
use std::time::Instant;
fn lumen(l: &LumenSurface) -> Value {
    json!({"solid":l.solid().mesh(),"face_roles":l.face_roles(),"patches":l.boundary_patches()})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut cases = Vec::new();
    for (name, copies, cross) in [
        ("one_component_loop", 1, false),
        ("join_two_keep_third", 3, true),
        ("loop_keep_other", 2, false),
    ] {
        let host = common::fixture(copies);
        let plan = common::plan(&host.topology.graph, cross);
        let started = Instant::now();
        let result = construct_lumen_bypass(
            &host.lumen,
            &host.topology.graph,
            plan,
            &Boolmesh,
            Default::default(),
        )?;
        let geometry_seconds = started.elapsed().as_secs_f64();
        let path = result
            .graft_samples
            .iter()
            .map(|s| CenterlineNode {
                position_m: s.position_m,
                radius_m: plan.lumen_radius.value,
            })
            .collect::<Vec<_>>();
        let topology = attach_graft(
            &host.topology.graph,
            [plan.proximal, plan.distal],
            &path,
            Default::default(),
        )?;
        let fitted = refit_lumen(&result.lumen, &topology.graph, Default::default())?;
        if topology.joins_components != result.joins_components {
            return Err("geometry/graph connection mismatch".into());
        }
        cases.push(json!({"name":name,"plan":plan,"before":{"lumen":lumen(&host.lumen),"graph":host.topology.graph},
            "after":{"lumen":lumen(&result.lumen),"graph":fitted.graph},"graft_samples":result.graft_samples.iter().map(|s|json!({"position_m":s.position_m,"tangent":s.tangent})).collect::<Vec<_>>(),
            "graft_branch_id":topology.graft_branch_id,"correspondence":topology.correspondence,
            "face_sources":result.face_sources,"boundaries":result.boundaries,
            "input_components":result.input_components,"output_components":result.output_components,"joins_components":result.joins_components,
            "boolean":result.boolean,"smoothing":result.smoothing,"radius_refit":fitted.diagnostics,"geometry_seconds":geometry_seconds}));
    }
    println!(
        "{}",
        json!({"schema":"hemo-lumen-bypass-geometry-v1","data_kind":"synthetic","external_publication":false,"cases":cases})
    );
    Ok(())
}
