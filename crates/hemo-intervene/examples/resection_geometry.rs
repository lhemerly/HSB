//! Local synthetic evidence for tagged lumen resection and boundary matching.
#[path = "../tests/common/resection.rs"]
mod box_fixture;
#[path = "../tests/common/graft.rs"]
mod graft;
use hemo_geom::{centerline::*, csg::Boolmesh, lumen::*, surface_ops::*, *};
use hemo_intervene::{graft::construct_bypass, graft_topology::attach_graft, resection::*};
use serde_json::{Value, json};
use std::time::Instant;
fn mesh(s: &TriangleMesh) -> Value {
    json!({"vertices_m":s.vertices(),"triangles":s.triangles()})
}
fn lumen(value: &LumenSurface) -> hemo_core::Result<Value> {
    let display = value.display_surface()?;
    Ok(
        json!({"solid":mesh(value.solid().mesh()),"face_roles":value.face_roles(),
        "wall":mesh(&value.wall_mesh()?),"display":mesh(display.mesh()),
        "display_boundary_loops":display.boundary_loops(),"patches":value.boundary_patches()}),
    )
}
fn run(
    label: &str,
    host: &LumenSurface,
    graph: &CenterlineGraph,
    planes: &[ClipPlane],
) -> hemo_core::Result<(ResectionGeometry, Value)> {
    let started = Instant::now();
    let result = resect_lumen(host, graph, planes, Default::default())?;
    let seconds = started.elapsed().as_secs_f64();
    let record = json!({"label":label,"input":{"lumen":lumen(host)?,"graph":graph},
        "planes":planes.iter().map(|p|json!({"point_m":p.point_m(),"normal":p.normal()})).collect::<Vec<_>>(),
        "output":{"lumen":lumen(&result.lumen)?,"graph":result.topology.graph,
            "correspondence":result.topology.correspondence,"components":result.topology.components,
            "cut_terminals":result.topology.cut_terminals,"terminals":result.terminals,
            "plane_ids":result.plane_ids,"diagnostics":result.diagnostics},"operation_seconds":seconds});
    Ok((result, record))
}
fn zplane(z: f64, sign: f64) -> hemo_core::Result<ClipPlane> {
    ClipPlane::new(Point3::new(0.0, 0.0, z), Vector3::z() * sign)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let (surface, graph, plan) = graft::fixture();
    let graft = construct_bypass(&surface, &graph, plan, &Boolmesh, Default::default())?;
    let path = graft
        .graft_samples
        .iter()
        .map(|s| CenterlineNode {
            position_m: s.position_m,
            radius_m: plan.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let graph = attach_graft(
        &graph,
        [plan.proximal, plan.distal],
        &path,
        Default::default(),
    )?
    .graph;
    let graft_lumen = LumenSurface::from_surface(&graft.surface, Default::default())?;
    let mut cases = Vec::new();
    for (label, planes) in [
        ("distal_resection", vec![zplane(0.023, 1.0)?]),
        (
            "middle_slab",
            vec![zplane(0.025, 1.0)?, zplane(0.015, -1.0)?],
        ),
        (
            "bypass_middle_removed",
            vec![ClipPlane::new(Point3::new(0.006, 0.0, 0.0), Vector3::x())?],
        ),
    ] {
        cases.push(run(label, &graft_lumen, &graph, &planes)?.1);
    }
    let (box_surface, box_graph) = box_fixture::fixture();
    let boxed = LumenSurface::from_surface(&box_surface, Default::default())?;
    let planes = [
        zplane(0.025, 1.0)?,
        ClipPlane::new(Point3::new(0.0, 0.0, 0.0255), Vector3::new(1.0, 0.0, 1.0))?,
    ];
    let (first, record) = run("intersecting_planes", &boxed, &box_graph, &planes)?;
    cases.push(record);
    cases.push(
        run(
            "repeated_resection",
            &first.lumen,
            &first.topology.graph,
            &[zplane(0.021, 1.0)?],
        )?
        .1,
    );
    cases.push(
        run(
            "terminal_on_plane_intersection",
            &boxed,
            &box_graph,
            &[
                zplane(0.025, 1.0)?,
                ClipPlane::new(Point3::new(0.0, 0.0, 0.025), Vector3::new(1.0, 0.0, 1.0))?,
            ],
        )?
        .1,
    );
    println!(
        "{}",
        json!({"schema":"hemo-resection-geometry-demo-v1","data_kind":"synthetic","external_publication":false,
        "frozen_graft_source":{"surface":{"vertices_m":graft.surface.mesh().vertices(),"triangles":graft.surface.mesh().triangles(),"boundary_loops":graft.surface.boundary_loops()},"graph":graph},
        "cases":cases,"limitations":["No revision, solver boundary-law, retention annotation or API resection integration yet.",
        "Original ports must each have one connected cap; nested cavity shells and ambiguous terminal-to-cap mappings are rejected.",
        "Matching components and cycle ranks is a necessary consistency check, not a general topological equivalence or clinical accuracy proof.",
        "Reported radii are distances to retained original physical-wall fragments, excluding artificial caps; they are not independently measured cross-sectional areas.",
        "Synthetic local fixtures, including a reused bypass; no patient validation or external dataset publication."]})
    );
    Ok(())
}
